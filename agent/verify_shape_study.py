"""Independent input, native-output and resume checks for the bivariate redesign.

The default audit reads prepared scientific inputs without fitting estimators.
--native adds two full-setting, same-input comparisons to the frozen 02_8
call contract and exercises two spawned workers. --artifacts checks every
committed case and all serialized native evidence after a production run.
"""

import argparse
import ast
from concurrent.futures import ProcessPoolExecutor
import copy
import gzip
import importlib.util
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
for name in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"]:
    os.environ[name] = "1"
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "data/cache/matplotlib"))

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from toolbox import bivariate as study
from toolbox.causal import prepare_gpdc_null, resample_pair
from toolbox.shape_chronology import analysis_weights, normalized_templates

ARCHIVE = ROOT / "data/archives/pre_shape_rebuild_20261123T183428057823Z"
MAIN_DIR = ROOT / "data/processed/02_check_causal_pipeline/matched_shapes"
CHECK_DIR = ROOT / "data/benchmarks/shape_study_checks/20261123"
EXPECTED_PAIRS = {
    "CC": ("C", "C"), "LL": ("L", "L"), "EE": ("E", "E"),
    "JAJA": ("JA", "JA"), "JBJB": ("JB", "JB"),
    "JAJB": ("JA", "JB"), "JBJA": ("JB", "JA"),
    "CJA": ("C", "JA"), "CJB": ("C", "JB"),
    "JAC": ("JA", "C"), "JBC": ("JB", "C"),
}


def load_config():
    spec = importlib.util.spec_from_file_location("shape_settings_for_verification", ROOT / "02_check_causal_pipeline.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.SCIENCE


def read_csv(path, **kwargs):
    return pd.read_csv(path, float_precision="round_trip", **kwargs)


def read_native(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def array(value):
    result = np.asarray(value["values"], dtype=value["dtype"])
    assert list(result.shape) == value["shape"]
    return result


def assert_nested_equal(first, second, path="result"):
    """Compare every scalar and array element exactly, with NaNs equal."""
    if isinstance(first, dict):
        assert isinstance(second, dict) and set(first) == set(second), path
        return sum(assert_nested_equal(first[key], second[key], f"{path}.{key}") for key in first)
    if isinstance(first, list):
        assert isinstance(second, list) and len(first) == len(second), path
        return sum(assert_nested_equal(a, b, f"{path}[{i}]") for i, (a, b) in enumerate(zip(first, second)))
    if isinstance(first, float) and np.isnan(first):
        assert isinstance(second, float) and np.isnan(second), path
    else:
        assert first == second, f"{path}: {first!r} != {second!r}"
    return 1


def preserved_manifest(paths):
    return {str(path): (path.stat().st_size, path.stat().st_mtime_ns, study.file_digest(path)) for path in paths}


def audit_prepared(config, shared_dir, data_dir):
    """Check scientific construction independently of the runner's summaries."""
    cases = read_csv(data_dir / "cases.csv", keep_default_na=False)
    levels = sorted(int(level) for level in cases.level.unique() if level > 0)
    n_histories, n_forms, n_members = len(config["process_seeds"]), len(config["process_forms"]), config["n_members"]
    assert {name: (x, y) for name, x, y in config["pairs"]} == EXPECTED_PAIRS
    assert len(cases) == n_histories * n_forms * (1 + 11 * len(levels) * n_members)
    assert not cases.case_id.duplicated().any()
    assert int(cases.level.eq(0).sum()) == n_histories * n_forms
    assert set(cases.process) == {"linear", "nonlinear", "independent"}
    for (history, process, level), rows in cases[cases.level > 0].groupby(["history", "process", "level"]):
        assert set(rows.pair) == set(EXPECTED_PAIRS)
        for pair, members in rows.groupby("pair"):
            assert len(members) == n_members and set(members.member) == set(range(n_members))
            assert set(zip(members.x_shape, members.y_shape)) == {EXPECTED_PAIRS[pair]}

    packages = read_csv(shared_dir / "chronology_packages.csv")
    package_members = read_csv(shared_dir / "chronology_members.csv")
    assert len(packages) == n_histories * 2 * len(config["levels"]) * 5
    assert not packages.duplicated(["history", "record", "level", "shape"]).any()
    package_lookup = {}
    package_rms_max_error = 0.0
    for row in packages.itertuples(index=False):
        path = shared_dir / row.package_path
        assert study.file_digest(path) == row.package_sha256
        with np.load(path, allow_pickle=False) as saved:
            age, observed, sd, members = [saved[key].copy() for key in ["age_true", "age_obs", "age_std", "ages"]]
            metadata = json.loads(str(saved["metadata_json"]))
            assert int(saved["center_seed"]) == int(row.center_seed)
            assert int(saved["member_seed"]) == int(row.member_seed)
        assert age.shape == (1501,) and members.shape[1:] == age.shape
        assert members.shape[0] == row.accepted_members
        assert np.all(np.diff(members, axis=1) < 0)
        assert np.all(members[:, 0] >= config["analysis_old"])
        assert np.all(members[:, -1] <= config["analysis_young"])
        assert np.array_equal(members[:, sd == 0], np.tile(age[sd == 0], (len(members), 1)))
        assert np.array_equal(observed[sd == 0], age[sd == 0])
        weights = analysis_weights(age, (config["analysis_old"], config["analysis_young"]))
        rms = np.sqrt(((members - age)**2) @ weights) * 1000
        selected = package_members[(package_members.history == row.history) & (package_members.record == row.record)
            & (package_members.level == row.level) & (package_members['shape'] == row.shape)].sort_values("member")
        assert np.allclose(rms, selected.member_truth_rms_years, rtol=0, atol=1e-11)
        measured = float(np.sqrt(np.mean(rms**2))) if len(rms) else np.nan
        if len(rms):
            package_rms_max_error = max(package_rms_max_error, abs(measured - row.member_truth_rms_years))
            assert abs(measured - row.member_truth_rms_years) < 1e-11
        assert metadata["diagnostics"]["accepted_members"] == len(members)
        package_lookup[(row.history, row.record, row.level, row.shape)] = (age, members)

    template_age = next(iter(package_lookup.values()))[0]
    templates = normalized_templates(template_age, config)
    weights = analysis_weights(template_age, (config["analysis_old"], config["analysis_young"]))
    for template in templates.values():
        assert abs(np.sum(weights * template**2) - 1) < 1e-12
    assert np.allclose(templates["JA"], templates["JB"][::-1], rtol=0, atol=1e-12)
    assert not np.any((templates["JA"] > 1e-12) & (templates["JB"] > 1e-12))
    scales = read_csv(shared_dir / "calibrated_scales.csv")
    for level, rows in scales.groupby("level"):
        indexed = rows.set_index("shape")
        assert indexed.loc["JA", "amplitude_kyr"] == indexed.loc["JB", "amplitude_kyr"]
    calibration = read_csv(shared_dir / "calibration_summary.csv")
    validation = calibration[calibration.phase == "validation"]
    assert len(validation) == 5 * len(config["levels"])
    assert np.allclose(validation.member_truth_rms_years / validation.target_rms_years - 1,
                       validation.relative_error, atol=1e-14, rtol=0)
    assert (validation.relative_error.abs() <= config["calibration_tolerance"]).all()
    assert config["calibration_seed"] != config["validation_seed"]
    metadata = json.loads((shared_dir / "chronology_parameters.json").read_text(encoding="utf-8"))
    assert metadata["production_rms_selection"] is False

    originals, component_cache, checked_inputs, repeated_components = {}, {}, 0, 0
    error_rows = read_csv(data_dir / "pair_errors.csv").set_index("case_id")
    for job in cases.to_dict("records"):
        original_key = (job["history"], job["process"])
        if original_key not in originals:
            original = read_csv(shared_dir / "generated" / f"h{job['history']}_{job['process']}.csv")
            age = original.age.to_numpy()
            mask = (age <= config["analysis_old"] + 1e-10) & (age >= config["analysis_young"] - 1e-10)
            grid = age[mask]
            assert len(age) == 1501 and len(grid) == 1401
            zero = resample_pair(age, original.x, age, original.y, age_grid=grid)["series"]
            assert np.array_equal(zero[["x", "y"]], original.loc[mask, ["x", "y"]])
            originals[original_key] = original, age, mask, grid, zero
        original, age, mask, grid, zero = originals[original_key]
        if job["input_status"] != "ok":
            assert not job["input_path"] and not job["input_sha256"]
            continue
        path = ROOT / job["input_path"]
        assert study.file_digest(path) == job["input_sha256"]
        series = read_csv(path)
        assert list(series.columns) == ["time", "age", "x", "y"] and len(series) == 1401
        assert np.array_equal(series.age, grid)
        assert np.isfinite(series.to_numpy()).all()
        assert np.array_equal(series.time, grid[0] - grid)
        if job["level"] == 0:
            assert np.array_equal(series.to_numpy(), zero.to_numpy())
        else:
            for record in ["x", "y"]:
                _, member_ages = package_lookup[(job["history"], record, job["level"], job[f"{record}_shape"])]
                expected = np.interp(-grid, -member_ages[job["member"]], original[record].to_numpy())
                assert np.array_equal(series[record].to_numpy(), expected)
                key = (job["history"], job["process"], job["level"], job["member"], record, job[f"{record}_shape"])
                if key in component_cache:
                    assert np.array_equal(series[record].to_numpy(), component_cache[key])
                    repeated_components += 1
                else:
                    component_cache[key] = series[record].to_numpy()
            ax = package_lookup[(job["history"], "x", job["level"], job["x_shape"])][1][job["member"]]
            ay = package_lookup[(job["history"], "y", job["level"], job["y_shape"])][1][job["member"]]
            ex, ey = (ax[mask] - grid) * 1000, (ay[mask] - grid) * 1000
            saved = error_rows.loc[job["case_id"]]
            for name, error in [("x", ex), ("y", ey), ("relative", ex - ey)]:
                rms = np.sqrt(np.trapz(error**2, -grid) / (grid[0] - grid[-1]))
                assert abs(float(saved[f"{name}_rms_years"]) - rms) < 1e-10
        checked_inputs += 1
    return cases, {"requested_cases": len(cases), "accurate_references": int(cases.level.eq(0).sum()),
        "verified_inputs": checked_inputs, "explicit_input_failures": int(cases.input_status.ne("ok").sum()),
        "verified_chronology_packages": len(packages), "reused_record_components_checked": repeated_components,
        "zero_error_identity": True, "all_resampled_values_reconstructed_exactly": True,
        "max_package_rms_reconstruction_difference_years": package_rms_max_error,
        "maximum_holdout_relative_rms_error": float(validation.relative_error.abs().max())}


def load_frozen_reference():
    """Execute only constants and the two frozen functions, never archived main()."""
    path = ARCHIVE / "files/02_8_check_memory_sensitivity.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names = {"MAX_LAG", "GC_ORDER", "ALPHA", "GPDC_NULL_SAMPLES", "GPDC_GP_PARAMS",
        "CCM_E", "CCM_TAU", "CCM_EXCLUSION_RADIUS", "CCM_LIBRARY_SIZE", "CCM_SAMPLES",
        "CCM_SURROGATES", "CCM_LAG_STEPS", "CCM_LAG_LIBRARIES", "CCM_LAG_SIGN_THRESHOLD"}
    nodes = [node for node in tree.body if
        (isinstance(node, ast.FunctionDef) and node.name in {"call_method", "native_snapshot"}) or
        (isinstance(node, ast.Assign) and any(isinstance(target, ast.Name) and target.id in names for target in node.targets))]
    namespace = {"np": np, "pd": pd, **{name: getattr(study, name) for name in
        ["run_pcmciplus", "run_lkif", "run_ccm", "run_granger"]}}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), namespace)
    for filename in ["causal.py", "process.py", "observation.py", "evaluation.py"]:
        assert study.file_digest(ROOT / "toolbox" / filename) == study.file_digest(ARCHIVE / "files/toolbox" / filename)
    return namespace


def audit_native_schema(native, method, n_rows=1401):
    edges = native["edges"]
    assert len(array(edges["index"])) == 2
    if method == "CCM" and "lag_rho" in native["raw"]:
        raw = native["raw"]
        assert array(raw["lag_rho"]).shape == (100, 31, 2)
        assert array(raw["rho_null"]).shape == (100, 2)
        assert np.array_equal(array(raw["lag_steps"]), np.arange(-15, 16))
        assert array(raw["lag_library_seeds"]).shape == (100,)
        assert array(raw["library_seeds"]).shape == (101, 2)
        assert array(raw["cuts"]).shape == (100, 2)
        assert native["diagnostics"]["lib_size"] == 300
        assert len(array(raw["lag_profile"]["index"])) == 62
        assert len(array(raw["lag_peaks"]["index"])) == 200
    if method == "GC" and "var_residuals" in native["raw"]:
        raw = native["raw"]
        residuals = array(raw["var_residuals"])
        assert residuals.shape == (n_rows - 1, 2)
        fields = {"params", "resid", "fittedvalues", "normalized_cov_params", "bse", "tvalues", "pvalues",
            "ssr", "scale", "nobs", "df_model", "df_resid", "rsquared", "rsquared_adj", "centered_tss",
            "uncentered_tss", "ess", "mse_model", "mse_resid", "mse_total", "fvalue", "f_pvalue", "llf",
            "aic", "bic", "condition_number", "cov_params", "conf_int", "endog", "exog", "design_rank"}
        for direction, target in [("x_to_y", 1), ("y_to_x", 0)]:
            for kind, columns in [("restricted", 2), ("full", 3)]:
                fit = raw[direction][kind]
                assert fields == set(fit)
                assert array(fit["exog"]).shape == (n_rows - 1, columns)
                assert array(fit["params"]).shape == (columns,)
                assert np.array_equal(array(fit["endog"]) - array(fit["fittedvalues"]), array(fit["resid"]))
            assert np.allclose(array(raw[direction]["full"]["resid"]), residuals[:, target], rtol=0, atol=1e-12)


def audit_artifacts(cases, data_dir, require_complete=True):
    checked = 0
    for job in cases.to_dict("records"):
        rows = study.read_completed_case(job, data_dir)
        if rows is None:
            assert not require_complete, job["case_id"]
            continue
        for method in study.METHODS:
            native = read_native(data_dir / "native" / f"{job['case_id']}_{method.replace('+', 'plus')}.json.gz")
            audit_native_schema(native, method)
            original = native["edges"]["data"]
            source, target = array(original["source"]), array(original["target"])
            for i in range(2):
                edge = rows[(rows.method == method) & (rows.source == source[i]) & (rows.target == target[i])].iloc[0]
                for key in ["score", "p_value", "edge_detected", "status"]:
                    first, second = array(original[key])[i], edge[key]
                    if pd.isna(first):
                        assert pd.isna(second)
                    else:
                        assert first == second, (job["case_id"], method, key)
            checked += 1
    return {"native_archives_checked": checked, "complete_cases_checked": checked // 4}


def expect_value_error(function, label):
    try:
        function()
    except ValueError:
        return label
    raise AssertionError(f"Expected ValueError: {label}")


def audit_resume_guards(config, data_dir, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    checks = []
    changed = copy.deepcopy(config)
    changed["coupling_gain"] += 0.25
    checks.append(expect_value_error(lambda: study.prepare_shared(changed, data_dir), "shared input configuration change rejected"))
    study.initialize_run(config, output_dir / "parameters", [config["main_level"]])
    checks.append(expect_value_error(lambda: study.initialize_run(changed, output_dir / "parameters", [config["main_level"]]), "scientific parameter change rejected"))
    plan_dir = output_dir / "changed_plan"
    plan_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(data_dir / "case_plan.json", plan_dir / "case_plan.json")
    rows = read_csv(data_dir / "cases.csv", keep_default_na=False)
    rows.iloc[:-1].to_csv(plan_dir / "cases.csv", index=False)
    checks.append(expect_value_error(lambda: study.prepare_cases(config, data_dir, plan_dir, [config["main_level"]]), "missing planned case rejected"))
    return checks


def audit_summary_states():
    """Known decision patterns check failure and unresolved denominators."""
    rows = []
    for process in ["linear", "nonlinear", "independent"]:
        truth_forward = process != "independent"
        for method in study.METHODS:
            for level, member in [(0, 0), *[(2, member) for member in range(10)]]:
                for source, target in [("x", "y"), ("y", "x")]:
                    detected = truth_forward if source == "x" else False
                    status = "ok"
                    unresolved = level == 2 and member == 8
                    if level == 2 and member == 7:
                        detected = True if truth_forward else source == "x"
                    if level == 2 and member == 9 and source == "x":
                        detected, status = None, "error"
                    row = {"case_id": f"toy_{process}_{level}_{member}", "history": 0,
                        "process": process, "level": level, "pair": "accurate" if level == 0 else "CC",
                        "member": member, "method": method, "target_rms_years": 0 if level == 0 else 20,
                        "source": source, "target": target, "score": 1.0 if level == 0 else 2.0,
                        "p_value": np.nan if status != "ok" else .01 if detected else .5,
                        "edge_detected": detected, "unoriented": unresolved, "status": status}
                    if method == "CCM":
                        row["raw_edge_detected"] = detected
                    rows.append(row)
    edges = pd.DataFrame(rows)
    for name in ["edge_detected", "unoriented", "raw_edge_detected"]:
        edges[name] = edges[name].astype("boolean")
    tables = study.summarize_results(edges)
    for process in ["linear", "nonlinear", "independent"]:
        for method in study.METHODS:
            states = tables["states"]
            states = states[(states.process == process) & (states.method == method) & (states.level == 2)]
            assert len(states) == 10 and states.correct_graph.sum() == 7
            assert states.unresolved.sum() == 1 and states.failed.sum() == 1 and not states.pending.any()
            assert not states[states.member == 8].correct_graph.item()
            assert states[states.member == 9].state.item() == "failed"
            if process != "independent":
                assert states[states.member == 8].x_to_y.item()
                assert states.x_to_y.mean() == .9 and states.y_to_x.mean() == .1
            history = tables["history_summary"]
            history = history[(history.process == process) & (history.method == method) & (history.level == 2)].iloc[0]
            assert history.n_cases == 10 and history.correct_graph == .7
            assert history.failed == .1 and history.unresolved == .1
            support = tables["ensemble_support"]
            support = support[(support.process == process) & (support.method == method)].iloc[0]
            assert support.n_requested == 10 and support.n_valid == 9 and support.valid_fraction == .9
            assert support.n_scores_x_to_y == 9 and support.n_scores_y_to_x == 10
            assert support.q_x_to_y == (1.0 if process != "independent" else 1/9)
            assert support.q_y_to_x == (1/9 if process != "independent" else 0.0)
            assert np.isclose(support.fraction_unoriented, 1/9)
    return {"synthetic_method_cases": len(tables["states"]), "correct_count_7_of_requested_10": True,
        "unresolved_can_coexist_with_arrow": True, "failed_is_not_absent": True,
        "support_uses_9_paired_usable_of_10_requested": True,
        "scores_retain_usable_partner_when_other_direction_fails": True}


def native_regression(config, cases, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    reference = load_frozen_reference()
    selected = cases[cases.case_id.isin(["h0_linear_accurate", "h0_nonlinear_l2_JAJB_m00"])].copy()
    assert len(selected) == 2 and selected.input_status.eq("ok").all()
    jobs = selected.to_dict("records")
    settings = config["methods"]
    null_file = ROOT / "data/cache/gpdc" / f"null_T1391_n10000_seed{jobs[0]['estimator_seed']}.npz"
    prepare_gpdc_null(null_file, sample_sizes=[1391], sig_samples=10000, seed=int(jobs[0]["estimator_seed"]))
    preserved = preserved_manifest([ROOT / job["input_path"] for job in jobs])
    spawned = output_dir / "spawned"
    study.initialize_run(config, spawned, [config["main_level"]])
    reference_results, comparisons = {}, []
    with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = [pool.submit(study.run_case, job, str(spawned), str(null_file), settings) for job in jobs]
        with threadpool_limits(limits=1):
            for job in jobs:
                series = read_csv(ROOT / job["input_path"])
                for method in study.METHODS:
                    result = reference["call_method"](series, method, int(job["estimator_seed"]), str(null_file))
                    snapshot = reference["native_snapshot"](result)
                    reference_results[(job["case_id"], method)] = snapshot
                    path = output_dir / "frozen_reference" / f"{job['case_id']}_{method.replace('+', 'plus')}.json.gz"
                    path.parent.mkdir(parents=True, exist_ok=True)
                    with gzip.open(path, "wt", encoding="utf-8") as handle:
                        json.dump(snapshot, handle, separators=(",", ":"))
        for future in futures:
            future.result()
    for job in jobs:
        for method in study.METHODS:
            snapshot = read_native(spawned / "native" / f"{job['case_id']}_{method.replace('+', 'plus')}.json.gz")
            count = assert_nested_equal(reference_results[(job["case_id"], method)], snapshot)
            comparisons.append({"case_id": job["case_id"], "method": method, "scalars_compared": count, "exact_equal": True})
    assert preserved_manifest([ROOT / job["input_path"] for job in jobs]) == preserved
    artifact_report = audit_artifacts(selected, spawned)
    imported = output_dir / "imported"
    study.initialize_run(config, imported, sorted(config["levels"]))
    before = preserved_manifest([p for p in spawned.rglob('*') if p.is_file()])
    study.import_completed(selected, spawned, imported)
    imports = read_csv(imported / "imported_files.csv")
    for row in imports.itertuples(index=False):
        assert study.file_digest(imported / row.path) == row.sha256 == study.file_digest(ROOT / row.source)
    assert preserved_manifest([Path(name) for name in before]) == before
    assert study.collect_results(selected, imported).shape[0] == 16
    committed = read_csv(spawned / "members" / f"{jobs[0]['case_id']}_edges.csv", keep_default_na=False)
    guard = output_dir / "pending_commit"
    (guard / "members").mkdir(parents=True, exist_ok=True)
    committed.loc[0, "status"] = "pending"
    committed.to_csv(guard / "members" / f"{jobs[0]['case_id']}_edges.csv", index=False)
    pending_check = expect_value_error(lambda: study.read_completed_case(jobs[0], guard), "pending evidence cannot be committed")
    return {"comparisons": comparisons, "spawn_workers": 2, "artifact_audit": artifact_report,
        "byte_identical_import_files": len(imports), "import_sources_preserved": True,
        "native_inputs_preserved": True, "pending_guard": pending_check}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=MAIN_DIR)
    parser.add_argument("--shared-dir", type=Path, default=MAIN_DIR)
    parser.add_argument("--output-dir", type=Path, default=CHECK_DIR)
    parser.add_argument("--native", action="store_true")
    parser.add_argument("--artifacts", action="store_true")
    parser.add_argument("--guards", action="store_true")
    args = parser.parse_args()
    started = time.perf_counter()
    config = load_config()
    cases, prepared = audit_prepared(config, args.shared_dir, args.data_dir)
    report = {"state": "passed", "prepared": prepared, "native_comparisons_requested": args.native,
              "production_artifact_audit_requested": args.artifacts}
    report["summary_state_checks"] = audit_summary_states()
    if args.guards:
        report["resume_guards"] = audit_resume_guards(config, args.shared_dir, args.output_dir / "guards")
    if args.native:
        report["native_regression"] = native_regression(config, cases, args.output_dir / "native_regression")
    if args.artifacts:
        report["production_artifacts"] = audit_artifacts(cases, args.data_dir)
    report["elapsed_seconds"] = time.perf_counter() - started
    args.output_dir.mkdir(parents=True, exist_ok=True)
    suffix = "full" if args.artifacts else "native" if args.native else "prepared"
    (args.output_dir / f"report_{suffix}.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    multiprocessing.freeze_support()
    main()
