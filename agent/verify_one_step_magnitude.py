"""Audit prepared inputs, direct age errors and fit reuse for the 02_3 magnitude study.

Run after --prepare-only or after fitting has stopped. Add --full to verify
every completed native fit and the final summaries of a finished experiment.
"""

import argparse
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

# The shared verifier sets numerical thread limits before importing NumPy.
from agent import verify_one_step_study as checks
import numpy as np
import pandas as pd
from toolbox import bivariate


def verify_preparation(config, data, cases):
    science = json.loads(json.dumps(config))
    parameters = checks.read_json(data / "parameters.json")
    levels = sorted(config["levels"])
    assert parameters["science"] == science and parameters["selected_levels"] == levels
    assert science["revision"] == "one_step_shapes_v2"
    identity = {"science": science}
    for filename, key in (("one_step_sources.json", "sources"), ("magnitude_sources.json", "magnitude_sources")):
        identity[key] = checks.read_json(data / filename)
    assert "toolbox/one_step_chronology.py" in identity["sources"]
    assert "toolbox/one_step_magnitude.py" in identity["magnitude_sources"]
    for source in (identity["sources"], identity["magnitude_sources"], parameters["implementation_sha256"]):
        for path, sha in source.items():
            assert bivariate.file_digest(ROOT / path) == sha, path
    manifest = checks.read_json(data / "shared_inputs_complete.json")
    assert manifest["identity"] == identity and manifest["n_requested"] == len(cases)
    for path, sha in manifest["sha256"].items():
        assert bivariate.file_digest(data / path) == sha, path
    plan = checks.read_json(data / "case_plan.json")
    assert plan["identity"] == {"science": science, "levels": levels}
    assert plan["sha256"] == bivariate.file_digest(data / "cases.csv") and plan["n_requested"] == len(cases)


def verify_levels(config, data):
    tables = ("calibrated_scales", "calibration_summary", "calibration_draws", "calibration_profiles",
              "calibration_iterations", "shape_envelopes", "chronology_members", "chronology_packages")
    combined = {name: checks.read_csv(data / f"{name}.csv") for name in tables}
    dates, report = {}, {}
    for table in combined.values():
        assert set(table.level) == set(config["levels"])
    for level, target in sorted(config["levels"].items()):
        directory = data / "levels" / f"level_{level}"
        settings = {**config, "main_level": level}
        for name, table in combined.items():
            local = checks.read_csv(directory / f"{name}.csv")
            assert local.level.eq(level).all()
            if "target_rms_years" in local:
                assert local.target_rms_years.eq(target).all()
            if name == "chronology_packages":
                local["package_path"] = directory.relative_to(data).as_posix() + "/" + local.package_path
            subset = table.loc[table.level.eq(level)].reset_index(drop=True)
            pd.testing.assert_frame_equal(local, subset, check_exact=True)
        calibration = checks.verify_calibration(settings, directory)
        draws, replay = checks.verify_dates(settings, directory)
        dates.update(draws)
        report[level] = {"target_rms_years": target, "calibration": calibration, "chronology": replay}
    return dates, report


def verify_shared_cases(config, data, main, cases):
    primary_level = config["main_level"]
    source = checks.read_json(main / "parameters.json")
    target = checks.read_json(data / "parameters.json")
    assert source["selected_levels"] == [primary_level]
    target["science"]["levels"] = {str(primary_level): config["levels"][primary_level]}
    target["selected_levels"] = [primary_level]
    assert target == source
    assert checks.read_json(data / "one_step_sources.json") == checks.read_json(main / "one_step_sources.json")
    main_plan = checks.read_json(main / "case_plan.json")
    assert main_plan["identity"] == {"science": source["science"], "levels": [primary_level]}
    assert main_plan["sha256"] == bivariate.file_digest(main / "cases.csv")
    accurate_and_reference = cases[cases.level.isin([0, primary_level])].set_index("case_id").sort_index()
    reference = checks.read_csv(main / "cases.csv", keep_default_na=False).set_index("case_id").sort_index()
    pd.testing.assert_frame_equal(accurate_and_reference.drop(columns="input_path"),
                                  reference.drop(columns="input_path"), check_exact=True)
    for row in reference.loc[reference.input_status.eq("ok")].itertuples():
        assert bivariate.file_digest(ROOT / row.input_path) == row.input_sha256
    for path in (main / "generated").glob("*"):
        assert bivariate.file_digest(path) == bivariate.file_digest(data / "generated" / path.name), path

    # Compare every array in the saved main age packages with its magnitude counterpart.
    packages = checks.read_csv(main / "chronology_packages.csv")
    level_dir = data / "levels" / f"level_{primary_level}"
    for row in packages.itertuples():
        with np.load(main / row.package_path, allow_pickle=False) as old, np.load(
                level_dir / row.package_path, allow_pickle=False) as new:
            assert set(new.files) == set(old.files)
            for key in old.files:
                assert np.array_equal(old[key], new[key]), (row.package_path, key)
    receipts = {p.stem for p in (data / "fit_reuse").glob("*.json")}
    source_committed = {p.name.removesuffix("_edges.csv") for p in (main / "members").glob("*_edges.csv")}
    reusable = set(reference.index[reference.input_status.eq("ok")]) & source_committed
    assert receipts == reusable, "Expected exact imports for the available accurate and reference-level fits."
    checked = checks.verify_reused_fits(cases, data)
    if receipts:
        assert checked["source_directories"] == [str(main)]
    return {"matched_input_registers": len(reference), "matched_age_packages": len(packages), **checked}


def verify_progress(data, cases):
    committed = {p.name.removesuffix("_edges.csv") for p in (data / "members").glob("*_edges.csv")}
    assert committed.issubset(set(cases.case_id))
    progress = {}
    failures = 0
    for level, subset in cases.groupby("level", sort=True):
        saved = subset[subset.case_id.isin(committed)]
        failed = 0
        for job in saved.to_dict("records"):
            rows = bivariate.read_completed_case(job, data)
            usable = rows.status.eq("ok") & rows.edge_detected.notna()
            failed += int((~usable.groupby(rows.method).all()).sum())
        progress[int(level)] = {"requested_inputs": len(subset), "committed_inputs": len(saved),
                                "pending_inputs": len(subset) - len(saved), "failed_method_cases": failed}
        failures += failed
    pending = len(cases) - len(committed)
    status = checks.read_json(data / "run_status.json")
    assert status["requested_pairs"] == len(cases) and status["completed_pairs"] == len(committed)
    assert status["pending_method_cases"] == pending * len(bivariate.METHODS)
    if not pending or "failed_method_cases" in status:
        assert status["failed_method_cases"] == failures
    if pending:
        assert status["state"] != "complete"
        for name in ("states", "edges", "history_summary", "score_changes", "contrasts"):
            assert not (data / f"{name}.csv").exists(), f"Partial results published as complete: {name}"
    assert not (data / "ensemble_support.csv").exists()
    return {"levels": progress, "pending_inputs": pending, "failed_method_cases": failures}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, help="Override the magnitude entry point's data directory.")
    parser.add_argument("--main-dir", type=Path, help="Override the main reference data directory.")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "data/benchmarks/one_step_magnitude_checks")
    parser.add_argument("--full", action="store_true", help="Require every scientific fit and final summaries.")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run the verification without Python -O.")
    entry = runpy.run_path(str(ROOT / "02_3_check_uncertainty_escalation.py"))
    config = entry["SCIENCE"]
    data = (args.data_dir or entry["DATA_DIR"]).resolve()
    main_dir = args.main_dir or runpy.run_path(str(ROOT / "02_check_causal_pipeline.py"))["DATA_DIR"]
    main_dir = main_dir.resolve()
    cases = checks.read_csv(data / "cases.csv", keep_default_na=False)
    verify_preparation(config, data, cases)
    dates, levels = verify_levels(config, data)
    report = {"levels": levels, "rejection_test": checks.verify_rejection(),
              "inputs": checks.verify_inputs(config, data, cases, dates, "main", levels=config["levels"],
                                            compare_two_step=False),
              "shared_cases": verify_shared_cases(config, data, main_dir, cases),
              "progress": verify_progress(data, cases)}
    if args.full:
        assert report["progress"]["pending_inputs"] == 0, "Fit the remaining inputs before requesting --full."
        report["results"] = checks.verify_full(cases, data, config, accurate_reference=main_dir)
    report.update(state="passed", data_directory=bivariate.relative_path(data))
    path = args.output_dir / ("full.json" if args.full else "prepared.json")
    bivariate.write_json(report, path)
    print(f"Passed {len(cases)} requested inputs, {report['shared_cases']['case_receipts_verified']} fit receipts, "
          f"{report['progress']['pending_inputs']} pending inputs. Report: {path}", flush=True)


if __name__ == "__main__":
    main()
