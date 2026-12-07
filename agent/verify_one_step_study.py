"""Verify one bivariate single-stage experiment from its saved inputs and native outputs.

Select --study main, overlap, or assignment. Use --study integrated to check
the original eleven-pair pilot. Add --full after the selected study has saved
its fits and summaries. Reports are separate for each study.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
for variable in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd

from agent.verify_shape_study import (
    EXPECTED_PAIRS,
    array,
    assert_nested_equal,
    audit_native_schema,
    expect_value_error,
    read_csv,
    read_native,
)
from toolbox import bivariate as study
from toolbox.one_step_chronology import draw_package
from toolbox.shape_chronology import age_grid, analysis_weights, chronology_factor, normalized_templates

CHECKS = ROOT / "data/benchmarks/one_step_shape_checks"
STUDY_SCRIPTS = {
    "main": "02_check_causal_pipeline.py",
    "overlap": "02_9_check_jitter_overlap.py",
    "assignment": "02_10_check_jitter_assignment.py",
}
STUDY_PAIRS = {
    "main": ("CC", "LL", "EE", "JAJA", "JBJB"),
    "overlap": ("JAJA", "JBJB", "JAJB", "JBJA"),
    "assignment": ("CJA", "CJB", "JAC", "JBC"),
    "integrated": tuple(EXPECTED_PAIRS),
}
TWO_STEP_DATA = ROOT / "data/processed/02_check_causal_pipeline/matched_shapes"
INTEGRATED_DATA = ROOT / "data/processed/02_check_causal_pipeline/one_step_shapes_v2"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify_provenance(config, data, cases):
    parameters = read_json(data / "parameters.json")
    science = json.loads(json.dumps(config))
    assert parameters["science"] == science
    assert config["revision"] == "one_step_shapes_v2" and parameters["selected_levels"] == [config["main_level"]]
    for path, digest in parameters["implementation_sha256"].items():
        assert study.file_digest(ROOT / path) == digest, path
    for name, field in [
        ("shared_inputs_complete.json", "sha256"),
        ("calibration_parameters.json", "artifact_sha256"),
    ]:
        for path, digest in read_json(data / name)[field].items():
            assert study.file_digest(data / path) == digest, path
    plan = read_json(data / "case_plan.json")
    assert plan["identity"] == {"science": science, "levels": [config["main_level"]]}
    assert plan["n_requested"] == len(cases)
    assert plan["sha256"] == study.file_digest(data / "cases.csv")
    assert not (data / "imported_files.csv").exists()
    new_sources = read_json(data / "one_step_sources.json")
    assert "toolbox/one_step_chronology.py" in new_sources
    assert read_json(data / "shared_inputs_complete.json")["identity"] == {"science": science, "sources": new_sources}
    for path, sha in new_sources.items():
        assert study.file_digest(ROOT / path) == sha
    # Make a private copy of the plan and change a file that it references.
    # The source data and its guarded case register never receive test writes.
    temporary = ROOT / "tmp"
    temporary.mkdir(exist_ok=True)
    level = config["main_level"]
    with tempfile.TemporaryDirectory(dir=temporary) as folder:
        sandbox = Path(folder)
        sample = cases.copy()
        slot = sample.index[sample.input_status.eq("ok")][0]
        dummy = sandbox / "changed.csv"
        dummy.write_text("altered\n", encoding="utf-8")
        sample.at[slot, "input_path"] = study.relative_path(dummy)
        sample.to_csv(sandbox / "cases.csv", index=False)
        plan = read_json(data / "case_plan.json")
        plan["sha256"] = study.file_digest(sandbox / "cases.csv")
        (sandbox / "case_plan.json").write_text(json.dumps(plan), encoding="utf-8")
        expected_error = expect_value_error(
            lambda: study.prepare_cases(config, data, sandbox, [level]), "stale input"
        )
        old = TWO_STEP_DATA / "parameters.json"
        if old.is_file():
            (sandbox / "parameters.json").write_bytes(old.read_bytes())
            expect_value_error(
                lambda: study.initialize_run(config, sandbox, [level]), "two-step provenance"
            )
    return {
        "source_and_manifest_hashes": True,
        "corrupt_input_guard": expected_error,
        "old_parameter_guard_exercised": old.is_file(),
    }


def verify_calibration(config, data):
    draws = read_csv(data / "calibration_draws.csv")
    summary = read_csv(data / "calibration_summary.csv")
    expected = {"C", "L", "E", "JA", "JB"}
    n = config["calibration_draws"]
    assert len(summary) == len(expected) and set(summary["shape"]) == expected
    assert len(draws) == n * len(expected) and set(draws["shape"]) == expected
    assert summary.phase.eq("calibration").all() and draws.phase.eq("calibration").all()
    assert summary.draw_seed.eq(config["calibration_seed"]).all()
    for row in summary.itertuples(index=False):
        chosen = draws[draws["shape"] == row.shape]
        assert len(chosen) == row.accepted_members == row.requested_members == n
        assert chosen.candidate_index.is_unique and np.array_equal(np.sort(chosen.member), np.arange(n))
        rms = float(np.sqrt(chosen.member_mse_years2.mean()))
        assert abs(rms - row.member_truth_rms_years) < 1e-10
        assert abs(row.relative_error - (rms / row.target_rms_years - 1)) < 1e-12
        assert row.attempted_draws == n + row.order_rejected + row.coverage_rejected
    families = summary["shape"].replace({"JA": "J", "JB": "J"})
    for _, group in summary.groupby(families):
        rms = np.sqrt(np.average(group.member_truth_rms_years**2, weights=group.accepted_members))
        assert abs(rms / group.target_rms_years.iloc[0] - 1) <= config["calibration_fit_tolerance"]
    return {
        "curves_per_setting": n,
        "calibration_rms_years": summary.set_index("shape").member_truth_rms_years.to_dict(),
    }


def verify_dates(config, data):
    age = age_grid(config)
    bounds = (config["analysis_old"], config["analysis_young"])
    weights = analysis_weights(age, bounds)
    profiles = normalized_templates(age, config)
    assert not ((profiles["JA"] > 1e-12) & (profiles["JB"] > 1e-12)).any()
    vectors, roots = chronology_factor(len(age), config["age_corr_kyr"] / config["duration_kyr"])
    packages = read_csv(data / "chronology_packages.csv")
    members = read_csv(data / "chronology_members.csv").set_index(
        ["history", "record", "level", "shape", "member"]
    )
    scales = read_csv(data / "calibrated_scales.csv").set_index(["level", "shape"]).amplitude_kyr
    level = config["main_level"]
    assert scales.loc[level, "JA"] == scales.loc[level, "JB"]
    lookup, seeds = {}, set()
    mse_sums = dict.fromkeys(profiles, 0.0)
    accepted_by_setting = dict.fromkeys(profiles, 0)
    replayed, rejected = 0, 0
    for p in packages.itertuples(index=False):
        key = (p.history, p.record, p.level, p.shape)
        assert key not in lookup and p.record in ("x", "y") and p.level == level
        path = data / p.package_path
        assert study.file_digest(path) == p.package_sha256
        seed = int(
            np.random.SeedSequence(
                [config["chronology_seed"], config["process_seeds"][p.history], int(p.record == "y")]
            ).generate_state(1, dtype=np.uint64)[0]
        )
        with np.load(path, allow_pickle=False) as saved:
            assert {"age_obs", "center_error", "center_seed"}.isdisjoint(saved.files)
            assert int(saved["draw_seed"]) == int(p.draw_seed) == seed
            assert np.array_equal(saved["age_true"], age)
            sd = scales.loc[level, p.shape] * profiles[p.shape]
            assert np.array_equal(saved["age_std"], sd)
            draws, indices = saved["ages"], saved["accepted_candidate_indices"]
        seeds.add(seed)
        rng = np.random.default_rng(seed)
        rows = 0
        sum_mse = 0.0
        for j in range(p.attempted_draws):
            proposal = age + sd * (vectors @ (roots * rng.standard_normal(len(roots))))
            valid = np.all(np.diff(proposal) < 0) and proposal[0] >= bounds[0] and proposal[-1] <= bounds[1]
            if valid:
                assert rows < len(indices) and indices[rows] == j, (key, j)
                np.testing.assert_allclose(draws[rows], proposal, rtol=0, atol=2e-12, err_msg=str(key))
                assert np.array_equal(draws[rows, sd == 0], age[sd == 0])
                member = members.loc[(*key, rows)]
                assert member.candidate_index == j
                rms = 1000 * np.sqrt(np.sum(weights * (draws[rows] - age) ** 2))
                assert abs(member.member_truth_rms_years - rms) < 1e-10
                sum_mse += rms ** 2
                rows += 1
        assert rows == len(draws) == p.accepted_members
        assert p.requested_members == config["n_members"] and p.complete == (rows == p.requested_members)
        assert p.attempted_draws == rows + p.order_rejected + p.coverage_rejected
        if rows:
            assert abs(p.member_truth_rms_years - np.sqrt(sum_mse / rows)) < 1e-10
        else:
            assert pd.isna(p.member_truth_rms_years)
        mse_sums[p.shape] += sum_mse
        accepted_by_setting[p.shape] += rows
        lookup[key] = draws
        replayed += rows
        rejected += p.attempted_draws - rows
    assert len(seeds) == len(config["process_seeds"]) * 2
    assert len(lookup) == len(seeds) * len(profiles) and len(members) == replayed
    return lookup, {
        "independent_history_record_seeds": len(seeds),
        "packages": len(lookup),
        "accepted_curves_replayed": replayed,
        "rejected_proposals_replayed": rejected,
        "experimental_draws_per_setting": accepted_by_setting,
        "experimental_rms_years": {
            shape: np.sqrt(mse_sums[shape] / count) if count else None
            for shape, count in accepted_by_setting.items()
        },
    }


def verify_rejection():
    # A short sequence with large endpoint error exercises both rejection
    # branches even when the production 20-year proposals are all admissible.
    age = np.arange(4.0, -1.0, -1.0)
    sd = np.array([0.8, 0.1, 0.1, 0.1, 0.8])
    outputs = draw_package(age, sd, (np.eye(5), np.ones(5)), 42, 100, 300, (4, 0))
    proposals = age + sd * np.random.default_rng(42).standard_normal((300, 5))
    ordered = (np.diff(proposals, axis=1) < 0).all(axis=1)
    covering = (proposals[:, 0] >= 4) & (proposals[:, -1] <= 0)
    indices = np.flatnonzero(ordered & covering)
    assert np.array_equal(outputs["accepted_candidate_indices"], indices)
    assert np.array_equal(outputs["ages"], proposals[indices])
    diagnostics = outputs["diagnostics"]
    assert 0 < len(indices) < 100 and not diagnostics["complete"]
    assert diagnostics["order_rejected"] == (~ordered).sum() > 0
    assert diagnostics["coverage_rejected"] == (ordered & ~covering).sum() > 0
    return diagnostics


def verify_inputs(config, data, cases, dates, study_name, *, levels=None, compare_two_step=True):
    expected_pairs = {name: (x, y) for name, x, y in config["pairs"]}
    assert expected_pairs == {p: EXPECTED_PAIRS[p] for p in STUDY_PAIRS[study_name]}
    assert len(config["pairs"]) == len(expected_pairs) and cases.case_id.is_unique
    expected_groups = {
        (history, form) for history in range(len(config["process_seeds"])) for form in config["process_forms"]
    }
    assert set(zip(cases.history, cases.process)) == expected_groups
    diagnostics = read_csv(data / "pair_errors.csv").set_index("case_id")
    expected_diagnostics = cases.loc[cases.level.gt(0) & cases.input_status.eq("ok"), "case_id"]
    assert diagnostics.index.is_unique and set(diagnostics.index) == set(expected_diagnostics)
    old = TWO_STEP_DATA / "cases.csv"
    old_inputs = read_csv(old).set_index("case_id").input_sha256 if compare_two_step and old.is_file() else None
    ok, accurate, reused = 0, 0, 0
    levels = [config["main_level"]] if levels is None else list(levels)
    n = config["n_members"]
    for (history, form), group in cases.groupby(["history", "process"]):
        expected = {(0, "accurate", 0)} | {
            (level, p, i) for level in levels for p in expected_pairs for i in range(n)
        }
        assert set(zip(group.level, group.pair, group.member)) == expected and len(group) == len(expected)
        assert group.process_seed.eq(config["process_seeds"][history]).all()
        assert group.estimator_seed.eq(config["process_seeds"][history] + config["method_seed_offset"]).all()
        orig = read_csv(data / "generated" / f"h{history}_{form}.csv")
        age = orig.age.to_numpy()
        mask = (age <= config["analysis_old"] + 1e-10) & (age >= config["analysis_young"] - 1e-10)
        grid = age[mask]
        assert len(age) == 1501 and len(grid) == 1401
        previous = set()
        for row in group.itertuples(index=False):
            level = row.level
            if row.level == 0:
                assert row.case_id == f"h{history}_{form}_accurate" and row.target_rms_years == 0
                assert row.x_shape == row.y_shape == ""
            else:
                assert row.case_id == f"h{history}_{form}_l{level}_{row.pair}_m{row.member:02d}"
                assert row.target_rms_years == config["levels"][level]
                assert (row.x_shape, row.y_shape) == expected_pairs[row.pair]
            if row.input_status != "ok":
                assert row.input_error and not row.input_path and not row.input_sha256 and row.level != 0
                if row.input_status == "chronology_unavailable":
                    assert any(
                        len(dates[(history, r, level, getattr(row, r + "_shape"))]) <= row.member
                        for r in ("x", "y")
                    )
                continue
            file = (ROOT / row.input_path).resolve()
            assert (
                file.parent == (data / "inputs").resolve() and study.file_digest(file) == row.input_sha256
            )
            series = read_csv(file)
            assert (
                list(series.columns) == ["time", "age", "x", "y"] and np.isfinite(series.to_numpy()).all()
            )
            assert np.array_equal(series.age, grid) and np.array_equal(series.time, grid[0] - grid)
            if row.level == 0:
                assert np.array_equal(series[["x", "y"]], orig.loc[mask, ["x", "y"]])
                accurate += 1
            else:
                errors = {}
                for r in ("x", "y"):
                    shape = getattr(row, r + "_shape")
                    clock = dates[history, r, level, shape][row.member]
                    assert np.array_equal(series[r], np.interp(-grid, -clock, orig[r].to_numpy())), (
                        row.case_id,
                        r,
                    )
                    key = level, r, shape, row.member
                    reused += key in previous
                    previous.add(key)
                    errors[r] = (clock[mask] - grid) * 1000
                errors["relative"] = errors["x"] - errors["y"]
                for name, error in errors.items():
                    rms = np.sqrt(np.trapz(error**2, -grid) / (grid[0] - grid[-1]))
                    assert abs(rms - diagnostics.loc[row.case_id, name + "_rms_years"]) < 1e-10
            if old_inputs is not None and row.case_id in old_inputs:
                assert (old_inputs.loc[row.case_id] == row.input_sha256) == (row.level == 0), row.case_id
            ok += 1
    assert len(cases) == len(config["process_seeds"]) * len(config["process_forms"]) * (
        1 + len(levels) * len(expected_pairs) * n
    )
    return {
        "requested": len(cases),
        "accurate_references_requested": len(expected_groups),
        "uncertain_cases_requested": len(cases) - len(expected_groups),
        "shape_pairs": list(expected_pairs),
        "verified_inputs": ok,
        "explicit_failures": len(cases) - ok,
        "exact_zero_error_references": accurate,
        "reused_record_components_checked": reused,
        "contrasted_with_two_step_inputs": old_inputs is not None,
    }


def verify_full(cases, data, config, *, accurate_reference=TWO_STEP_DATA):
    check_shapes = {
        "PCMCI+": {
            name: (2, 2, 1 + config["methods"]["max_lag"])
            for name in ("graph", "val_matrix", "p_matrix", "graph_holm", "p_holm")
        },
        "LKIF": {
            name: (2, 2, config["methods"]["max_lag"])
            for name in ("IF", "nIF", "SEIF", "err_e90", "err_e95", "err_e99", "p", "p_holm")
        },
        "GC": {"var_residuals": (1400, 2)},
        "CCM": {"lag_rho": (100, 31, 2), "rho_null": (100, 2)},
    }
    committed = {p.name.removesuffix("_edges.csv") for p in (data / "members").glob("*_edges.csv")}
    assert committed == set(cases.case_id), f"{len(committed)} commits for {len(cases)} requested cases"
    states = read_csv(data / "states.csv").set_index(["case_id", "method"])
    assert states.index.is_unique and len(states) == len(cases) * len(study.METHODS)
    assert not (data / "ensemble_support.csv").exists(), "A direct-draw experiment has no observed center."
    keys = ["history", "process", "level", "pair", "method", "target_rms_years"]
    outcomes = states.reset_index().groupby(keys)[study.OUTCOMES]
    history = read_csv(data / "history_summary.csv").set_index(keys).sort_index()
    pd.testing.assert_frame_equal(history[study.OUTCOMES], outcomes.mean().sort_index(), check_exact=True)
    assert np.array_equal(history.n_cases, outcomes.size().sort_index())
    contrasts = read_csv(data / "contrasts.csv")
    contrast_keys = ["history", "process", "level", "method", "target_rms_years"]
    expected_contrasts = []
    for name, first, second in [
        ("overlap", ["JAJA", "JBJB"], ["JAJB", "JBJA"]),
        ("assignment", ["CJA", "CJB"], ["JAC", "JBC"]),
    ]:
        if not set(first + second).issubset(set(cases.pair)):
            continue
        values = history.reset_index()
        difference = (values[values.pair.isin(first)].groupby(contrast_keys)[study.OUTCOMES].mean()
                      - values[values.pair.isin(second)].groupby(contrast_keys)[study.OUTCOMES].mean())
        expected_contrasts.append(difference.assign(contrast=name).reset_index())
    assert set([*contrast_keys, "contrast", *study.OUTCOMES]) == set(contrasts)
    if expected_contrasts:
        keys = [*contrast_keys, "contrast"]
        pd.testing.assert_frame_equal(
            contrasts.set_index(keys)[study.OUTCOMES].sort_index(),
            pd.concat(expected_contrasts).set_index(keys)[study.OUTCOMES].sort_index(),
            check_exact=True,
        )
    else:
        assert contrasts.empty
    old_native = accurate_reference / "native"
    accurate_archives = 0
    failures = 0
    for job in cases.to_dict("records"):
        cid = job["case_id"]
        edges = study.read_completed_case(job, data)
        for method, rows in edges.groupby("method"):
            native = read_native(data / "native" / f"{cid}_{method.replace('+','plus')}.json.gz")
            audit_native_schema(native, method)
            if job["level"] == 0 and old_native.is_dir():
                original = read_native(old_native / f"{cid}_{method.replace('+','plus')}.json.gz")
                assert_nested_equal(original["raw"], native["raw"], f"{cid}.{method}.raw")
                assert_nested_equal(original["edges"], native["edges"], f"{cid}.{method}.edges")
                accurate_archives += 1
            source_rows = native["edges"]["data"]
            labels = list(array(source_rows["source"]))
            assert set(labels) == {"x", "y"}
            decisions = {}
            failed = False
            for _, row in rows.iterrows():
                i = labels.index(row.source)
                assert array(source_rows["target"])[i] == row.target
                for field in ("score", "p_value", "edge_detected", "status"):
                    native_value, saved_value = array(source_rows[field])[i], row[field]
                    assert (pd.isna(native_value) and pd.isna(saved_value)) or native_value == saved_value
                usable = row.status == "ok" and pd.notna(row.edge_detected)
                failed |= not usable
                decisions[row.source] = bool(usable and row.edge_detected)
            state = states.loc[cid, method]
            unresolved = bool(rows.unoriented.fillna(False).any())
            correct = (
                not failed
                and not unresolved
                and decisions["x"] == (job["process"] != "independent")
                and not decisions["y"]
            )
            assert (
                state.x_to_y,
                state.y_to_x,
                state.failed,
                state.unresolved,
                state.correct_graph,
                state.pending,
            ) == (decisions["x"], decisions["y"], failed, unresolved, correct, False)
            failures += failed
            if rows.status.eq("ok").all():
                for key, shape in check_shapes[method].items():
                    assert array(native["raw"][key]).shape == shape, (cid, method, key)
    return {
        "complete_cases": len(committed),
        "native_archives_checked": len(states),
        "per_history_method_outcome_groups": len(history),
        "contrast_groups_verified": len(contrasts),
        "directional_rows_checked": 2 * len(states),
        ("accurate_native_raw_and_edges_matching_two_step" if accurate_reference == TWO_STEP_DATA else
         "accurate_native_raw_and_edges_matching_one_step_main"): accurate_archives,
        "failed_method_cases": failures,
        "pending_method_cases": 0,
    }


def verify_reused_fits(cases, data):
    """Compare relocated native archives, lag tables and decisions with the recorded source."""
    jobs = cases.set_index("case_id")
    source_registers = {}
    receipts = sorted((data / "fit_reuse").glob("*.json"))
    for receipt in receipts:
        record = read_json(receipt)
        cid = receipt.stem
        assert record["case_id"] == cid and record["input_sha256"] == jobs.at[cid, "input_sha256"]
        source = ROOT / record["source"]
        if source not in source_registers:
            register = source / "cases.csv"
            assert study.file_digest(register) == read_json(source / "case_plan.json")["sha256"]
            source_registers[source] = read_csv(register, keep_default_na=False).set_index("case_id")
        previous = source_registers[source].loc[cid]
        current = jobs.loc[cid]
        pd.testing.assert_series_equal(previous.drop("input_path"), current.drop("input_path"), check_exact=True)
        assert study.file_digest(ROOT / previous.input_path) == current.input_sha256
        native = [Path("native") / f"{cid}_{method.replace('+', 'plus')}.json.gz" for method in study.METHODS]
        lag = sorted(path.relative_to(data) for path in (data / "lag").glob(f"{cid}_*.csv"))
        source_lag = sorted(path.relative_to(source) for path in (source / "lag").glob(f"{cid}_*.csv"))
        assert source_lag == lag and len(native) + len(lag) == record["evidence_files"]
        digest = hashlib.sha256()
        for relative in [*native, *lag]:
            checksum = study.file_digest(data / relative)
            assert checksum == study.file_digest(source / relative), relative
            digest.update(f"{relative.as_posix()} {checksum}\n".encode())
        assert digest.hexdigest() == record["native_and_lag_sha256"], cid
        member = Path("members") / f"{cid}_edges.csv"
        assert study.file_digest(source / member) == record["original_edges_sha256"]
        assert study.file_digest(data / member) == record["edges_sha256"]
        before = read_csv(source / member, keep_default_na=False)
        after = read_csv(data / member, keep_default_na=False)
        assert before.input_path.eq(previous.input_path).all() and after.input_path.eq(current.input_path).all()
        pd.testing.assert_frame_equal(before.drop(columns="input_path"), after.drop(columns="input_path"),
                                      check_exact=True)
    return {"case_receipts_verified": len(receipts), "source_directories": sorted(map(str, source_registers))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=tuple(STUDY_PAIRS), default="main",
                        help="Study to verify (default: main).")
    parser.add_argument("--data-dir", type=Path, help="Override the selected study's data directory.")
    parser.add_argument("--output-dir", type=Path, help="Defaults to one_step_shape_checks/<study>.")
    parser.add_argument(
        "--full", action="store_true", help="Also inspect all final native archives and decisions."
    )
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run the verification without Python -O.")
    if args.study == "integrated":
        data = (args.data_dir or INTEGRATED_DATA).resolve()
        config = read_json(data / "parameters.json")["science"]
        config["levels"] = {int(k): v for k, v in config["levels"].items()}
    else:
        script = runpy.run_path(str(ROOT / STUDY_SCRIPTS[args.study]))
        data = (args.data_dir or script["DATA_DIR"]).resolve()
        config = script["SCIENCE"]
    cases = read_csv(data / "cases.csv", keep_default_na=False)
    report = {
        "study": args.study,
        "data_directory": str(data),
        "provenance": verify_provenance(config, data, cases),
        "calibration": verify_calibration(config, data),
        "rejection_and_exhaustion_test": verify_rejection(),
    }
    dates, report["chronologies"] = verify_dates(config, data)
    report["inputs"] = verify_inputs(config, data, cases, dates, args.study)
    if args.full:
        report["results"] = verify_full(cases, data, config)
        report["reused_fits"] = verify_reused_fits(cases, data)
    report["state"] = "passed"
    output = args.output_dir or CHECKS / args.study
    path = output / ("full.json" if args.full else "prepared.json")
    study.write_json(report, path)
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
