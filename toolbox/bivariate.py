"""Prepared inputs, native evidence and paired summaries for the shape study.

Scientific settings live in the two root scripts. Chronology mathematics and
figure composition are separate; this module keeps the expensive fits reusable.
"""

from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
import ctypes
import gzip
import hashlib
import json
import multiprocessing
import os
import platform
import shutil
import time

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from toolbox.causal import (
    prepare_gpdc_null, resample_pair, run_ccm, run_granger, run_lkif, run_pcmciplus,
)
from toolbox.evaluation import summarize_ensemble
from toolbox.process import generate_process

ROOT = Path(__file__).resolve().parents[1]
METHODS = ["PCMCI+", "LKIF", "CCM", "GC"]
OUTCOMES = ["x_to_y", "y_to_x", "unresolved", "failed", "correct_graph"]


def replace_output(temporary, target):
    """Retry transient Windows reader locks without losing a committed file."""
    deadline = time.monotonic() + 5.0
    while True:
        try:
            Path(temporary).replace(target)
            return
        except PermissionError as error:
            if getattr(error, "winerror", None) not in {5, 32, 33} or time.monotonic() >= deadline:
                raise
            time.sleep(0.05)


def write_json(value, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".partial.json")
    temporary.write_text(json.dumps(value, indent=2), encoding="utf-8")
    replace_output(temporary, path)


def write_table(table, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".partial.csv")
    table.to_csv(temporary, index=False)
    replace_output(temporary, path)


def file_digest(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def relative_path(path):
    return Path(path).resolve().relative_to(ROOT).as_posix()


def initialize_run(config, output_dir, levels):
    """Reject mixing experiments; presentation and worker count are not science."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    modules = ["bivariate.py", "shape_chronology.py", "process.py", "observation.py", "causal.py", "evaluation.py"]
    parameters = {
        "science": config, "selected_levels": list(levels),
        "packages": {name: version(name) for name in ["numpy", "scipy", "pandas", "tigramite",
            "pyEDM", "LK-Info-Flow", "statsmodels", "scikit-learn", "dcor"]},
        "platform": {"system": platform.system(), "machine": platform.machine(), "python": platform.python_version()},
        "implementation_sha256": {f"toolbox/{name}": file_digest(ROOT / "toolbox" / name) for name in modules},
        "input_loading": "CSV float_precision=round_trip; no per-input normalization",
    }
    parameters = json.loads(json.dumps(parameters))
    path = output_dir / "parameters.json"
    if path.exists():
        if json.loads(path.read_text(encoding="utf-8")) != parameters:
            raise ValueError(f"Scientific configuration or implementation changed: {path}. Use a fresh output directory.")
    else:
        write_json(parameters, path)
    return parameters


def prepare_shared(config, shared_dir):
    """Calibrate dates before causal fitting; keep one shared set for all levels."""
    from toolbox.shape_chronology import calibrate_chronologies, generate_chronology_packages

    shared_dir = Path(shared_dir)
    identity = {"science": json.loads(json.dumps(config)),
                "source_sha256": {name: file_digest(ROOT / "toolbox" / name)
                                  for name in ["bivariate.py", "shape_chronology.py", "process.py", "observation.py"]}}
    ready = shared_dir / "shared_inputs_complete.json"
    if ready.exists():
        manifest = json.loads(ready.read_text(encoding="utf-8"))
        if manifest.get("identity") != identity:
            raise ValueError("Shared preparation configuration or implementation changed; use a fresh output directory.")
        for name, digest in manifest["sha256"].items():
            if not (shared_dir / name).is_file() or file_digest(shared_dir / name) != digest:
                raise ValueError(f"Shared scientific input changed: {name}")
        return pd.read_csv(shared_dir / "chronology_packages.csv", float_precision="round_trip")

    scales = calibrate_chronologies(config, shared_dir)
    packages, members = generate_chronology_packages(config, scales, shared_dir)
    duration, dt = config["duration_kyr"], config["dt_kyr"]
    ar_x = np.exp(-1000 * dt / config["memory_x_years"])
    ar_y = np.exp(-1000 * dt / config["memory_y_years"])
    noise = (config["background_x"] * np.sqrt(1 - ar_x ** 2),
             config["background_y"] * np.sqrt(1 - ar_y ** 2))
    checks = []
    generated = shared_dir / "generated"
    for history, seed in enumerate(config["process_seeds"]):
        for process in config["process_forms"]:
            gain = 0.0 if process == "independent" else config["coupling_gain"]
            result = generate_process(
                n_steps=int(round(duration / dt)) + 1, dt=dt, age_start=duration,
                lag=config["true_lag_kyr"], ar_x=ar_x, ar_y=ar_y, coupling=(1 - ar_y) * gain,
                coupling_form="nonlinear" if process == "nonlinear" else "linear",
                noise_std=noise, burn_in=config["burn_in_steps"], rng=seed,
            )
            series = result["series"]
            write_table(series, generated / f"h{history}_{process}.csv")
            write_json(result["truth"], generated / f"h{history}_{process}_truth.json")
            age = series.age.to_numpy()
            selected = (age <= config["analysis_old"] + 1e-10) & (age >= config["analysis_young"] - 1e-10)
            grid = age[selected]
            restored = resample_pair(age, series.x, age, series.y, age_grid=grid)["series"]
            error = float(np.max(np.abs(restored[["x", "y"]].to_numpy() - series.loc[selected, ["x", "y"]].to_numpy())))
            if error != 0.0 or len(grid) != int(round((config["analysis_old"] - config["analysis_young"]) / dt)) + 1:
                raise AssertionError("Zero-error resampling must exactly recover the native analysis input.")
            checks.append({"history": history, "process": process, "n_native": len(age),
                "n_analysis": len(grid), "zero_error_max_abs_difference": error})
    write_table(pd.DataFrame(checks), shared_dir / "preparation_checks.csv")
    paths = [*generated.glob("*"), *[shared_dir / p for p in packages.package_path],
             shared_dir / "chronology_packages.csv", shared_dir / "chronology_members.csv",
             shared_dir / "calibrated_scales.csv", shared_dir / "calibration_summary.csv",
             shared_dir / "preparation_checks.csv"]
    write_json({"identity": identity, "sha256": {p.relative_to(shared_dir).as_posix(): file_digest(p) for p in paths},
                "n_packages": len(packages), "n_members": len(members)}, ready)
    return packages


def prepare_cases(config, shared_dir, output_dir, levels, reference_dir=None):
    """Materialize all requested cases, including explicit preparation failures."""
    shared_dir, output_dir = Path(shared_dir), Path(output_dir)
    plan_path = output_dir / "cases.csv"
    commit_path = output_dir / "case_plan.json"
    plan_identity = {"science": json.loads(json.dumps(config)), "levels": list(levels)}
    expected_ids = {f"h{history}_{process}_accurate"
                    for history in range(len(config["process_seeds"])) for process in config["process_forms"]}
    expected_ids.update(f"h{history}_{process}_l{level}_{pair}_m{member:02d}"
                        for history in range(len(config["process_seeds"])) for process in config["process_forms"]
                        for level in levels for pair, _, _ in config["pairs"] for member in range(config["n_members"]))
    if plan_path.exists() and commit_path.exists():
        commit = json.loads(commit_path.read_text(encoding="utf-8"))
        if commit.get("identity") != plan_identity or commit.get("sha256") != file_digest(plan_path):
            raise ValueError("The committed case plan or its configuration changed.")
        cases = pd.read_csv(plan_path, float_precision="round_trip", keep_default_na=False)
        if len(cases) != len(expected_ids) or set(cases.case_id) != expected_ids:
            raise ValueError("The saved case plan does not contain every requested input exactly once.")
        for job in cases.to_dict("records"):
            if job["input_status"] == "ok" and file_digest(ROOT / job["input_path"]) != job["input_sha256"]:
                raise ValueError(f"Prepared input changed: {job['case_id']}")
        return cases
    packages = pd.read_csv(shared_dir / "chronology_packages.csv", float_precision="round_trip")
    lookup = packages.set_index(["history", "record", "level", "shape"])
    references = {}
    if reference_dir is not None:
        source = pd.read_csv(Path(reference_dir) / "cases.csv", float_precision="round_trip", keep_default_na=False)
        references = {row["case_id"]: row for row in source.to_dict("records")}
    jobs, diagnostics = [], []
    for history, process_seed in enumerate(config["process_seeds"]):
        for process in config["process_forms"]:
            original = pd.read_csv(shared_dir / "generated" / f"h{history}_{process}.csv", float_precision="round_trip")
            age = original.age.to_numpy()
            selected = (age <= config["analysis_old"] + 1e-10) & (age >= config["analysis_young"] - 1e-10)
            grid = age[selected]
            base = original.loc[selected].copy().reset_index(drop=True)
            base["time"] = grid[0] - grid
            settings = [(0, "accurate", "", "", 0)]
            settings.extend((level, pair, x_shape, y_shape, member)
                            for level in levels for pair, x_shape, y_shape in config["pairs"]
                            for member in range(config["n_members"]))
            cache = {}
            for level, pair, x_shape, y_shape, member in settings:
                case_id = f"h{history}_{process}_accurate" if level == 0 else f"h{history}_{process}_l{level}_{pair}_m{member:02d}"
                if case_id in references:
                    job = references[case_id]
                    if job["input_status"] == "ok" and file_digest(ROOT / job["input_path"]) != job["input_sha256"]:
                        raise ValueError(f"Imported input does not match: {case_id}")
                    jobs.append(job)
                    continue
                job = {"case_id": case_id, "history": history, "process_seed": process_seed,
                    "process": process, "level": level, "pair": pair, "x_shape": x_shape, "y_shape": y_shape,
                    "member": member, "estimator_seed": process_seed + config["method_seed_offset"],
                    "target_rms_years": 0.0 if level == 0 else config["levels"][level],
                    "input_status": "ok", "input_error": "", "input_path": "", "input_sha256": ""}
                series = base
                if level > 0:
                    clocks = {}
                    for record, shape in [("x", x_shape), ("y", y_shape)]:
                        key = (record, level, shape)
                        if key not in cache:
                            package = lookup.loc[(history, record, level, shape)]
                            with np.load(shared_dir / package.package_path, allow_pickle=False) as saved:
                                cache[key] = {name: saved[name].copy() for name in ["age_true", "ages"]}
                        clocks[record] = cache[key]
                        if not np.array_equal(clocks[record]["age_true"], age):
                            raise AssertionError("Chronology sites and generated observation sites differ.")
                    if any(len(clocks[record]["ages"]) <= member for record in ["x", "y"]):
                        job.update(input_status="chronology_unavailable", input_error="Requested member was not generated; its observed center is retained.")
                    else:
                        age_x, age_y = clocks["x"]["ages"][member], clocks["y"]["ages"][member]
                        try:
                            sampled = resample_pair(age_x, original.x, age_y, original.y, age_grid=grid)
                        except ValueError as error:
                            job.update(input_status="resampling_error", input_error=str(error))
                        else:
                            series = sampled["series"]
                            error_x, error_y = 1000 * (age_x[selected] - grid), 1000 * (age_y[selected] - grid)
                            integration_time = -grid
                            span = grid[0] - grid[-1]
                            rms = lambda values: float(np.sqrt(np.trapz(values ** 2, integration_time) / span))
                            diagnostics.append({"case_id": case_id, "history": history, "process": process,
                                "level": level, "pair": pair, "member": member,
                                "x_rms_years": rms(error_x), "y_rms_years": rms(error_y),
                                "relative_rms_years": rms(error_x - error_y),
                                "max_interpolation_gap_x_years": 1000 * sampled["diagnostics"]["max_interpolation_gap_kyr"]["x"],
                                "max_interpolation_gap_y_years": 1000 * sampled["diagnostics"]["max_interpolation_gap_kyr"]["y"]})
                if job["input_status"] == "ok":
                    path = output_dir / "inputs" / f"{case_id}.csv"
                    write_table(series, path)
                    loaded = pd.read_csv(path, float_precision="round_trip")
                    if not np.array_equal(loaded.to_numpy(), series.to_numpy()):
                        raise AssertionError("Estimator input CSV must round-trip exactly.")
                    job.update(input_path=relative_path(path), input_sha256=file_digest(path))
                jobs.append(job)
    cases = pd.DataFrame(jobs)
    expected = len(config["process_seeds"]) * len(config["process_forms"]) * (1 + len(levels) * len(config["pairs"]) * config["n_members"])
    if len(cases) != expected or cases.case_id.duplicated().any() or set(cases.case_id) != expected_ids:
        raise AssertionError("Incomplete or duplicate planned cases.")
    if reference_dir is not None:
        old = pd.read_csv(Path(reference_dir) / "pair_errors.csv", float_precision="round_trip")
        diagnostics = [*old.to_dict("records"), *diagnostics]
    write_table(pd.DataFrame(diagnostics), output_dir / "pair_errors.csv")
    write_table(cases, plan_path)
    write_json({"identity": plan_identity, "sha256": file_digest(plan_path), "n_requested": len(cases)}, commit_path)
    return cases


def call_method(series, method, seed, null_file, settings):
    """Thin calls to the unchanged native wrappers; no alternative estimators."""
    if method == "PCMCI+":
        return run_pcmciplus(series, tau_max=settings["max_lag"], pc_alpha=settings["alpha"],
            alpha=settings["alpha"], sig_samples=settings["gpdc_null_samples"], seed=seed,
            gp_params={"optimizer": None}, null_dist_filename=str(null_file))
    if method == "LKIF":
        return run_lkif(series, max_lag=settings["max_lag"], alpha=settings["alpha"])
    if method == "GC":
        return run_granger(series, max_lag=settings["gc_order"], alpha=settings["alpha"])
    if method == "CCM":
        return run_ccm(series, E=settings["ccm_e"], tau=settings["ccm_tau"],
            exclusion_radius=settings["ccm_exclusion_radius"], lib_size=settings["ccm_library_size"],
            sample=settings["ccm_samples"], n_surrogates=settings["ccm_surrogates"], seed=seed,
            alpha=settings["alpha"], lag_steps=settings["ccm_lag_steps"],
            n_libraries=settings["ccm_lag_libraries"], sign_threshold=settings["ccm_sign_threshold"])
    raise ValueError(method)


def native_snapshot(value):
    """Retain complete arrays and all scientifically relevant native GC fits."""
    if value is pd.NA:
        return None
    if isinstance(value, pd.DataFrame):
        return {"columns": list(value.columns), "index": native_snapshot(value.index.to_numpy()),
            "data": {str(column): native_snapshot(value[column].to_numpy()) for column in value.columns}}
    if isinstance(value, np.ndarray):
        return {"dtype": str(value.dtype), "shape": list(value.shape), "values": native_snapshot(value.tolist())}
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        converted = {str(key): native_snapshot(item) for key, item in value.items()}
        if len(converted) != len(value):
            raise ValueError("Native dictionary keys collide after serialization.")
        return converted
    if isinstance(value, (list, tuple, set)):
        return [native_snapshot(item) for item in (sorted(value, key=repr) if isinstance(value, set) else value)]
    if hasattr(value, "model") and hasattr(value, "params"):
        fields = ["params", "resid", "fittedvalues", "normalized_cov_params", "bse", "tvalues",
            "pvalues", "ssr", "scale", "nobs", "df_model", "df_resid", "rsquared", "rsquared_adj",
            "centered_tss", "uncentered_tss", "ess", "mse_model", "mse_resid", "mse_total", "fvalue",
            "f_pvalue", "llf", "aic", "bic", "condition_number"]
        fit = {name: getattr(value, name) for name in fields}
        fit.update(cov_params=value.cov_params(), conf_int=value.conf_int(), endog=value.model.endog,
                   exog=value.model.exog, design_rank=value.model.rank)
        return native_snapshot(fit)
    if value is None or isinstance(value, (str, bool, int, float)):
        return value
    raise TypeError(f"Unserialized native result: {type(value).__name__}")


def empty_edges(method, status, error=""):
    return pd.DataFrame([{"method": method, "source": source, "target": target,
        "score": np.nan, "p_value": np.nan, "edge_detected": None, "unoriented": False,
        "status": status, "error": error} for source, target in [("x", "y"), ("y", "x")]])


def run_case(job, output_dir, null_file, settings):
    """Write native evidence first and commit a case only with all eight rows."""
    output_dir = Path(output_dir)
    series = None
    if job["input_status"] == "ok":
        path = ROOT / job["input_path"]
        if file_digest(path) != job["input_sha256"]:
            raise ValueError(f"Input changed before fitting {job['case_id']}")
        series = pd.read_csv(path, float_precision="round_trip")
    rows = []
    with threadpool_limits(limits=1):
        for method in METHODS:
            started = time.perf_counter()
            if series is None:
                result = {"edges": empty_edges(method, job["input_status"], job["input_error"]),
                          "raw": {}, "diagnostics": {"input_error": job["input_error"]}}
            else:
                try:
                    result = call_method(series, method, int(job["estimator_seed"]), null_file, settings)
                except Exception as error:
                    result = {"edges": empty_edges(method, "error", f"{type(error).__name__}: {error}"),
                              "raw": {}, "diagnostics": {"error": str(error)}}
            edges = result["edges"].copy()
            if "unoriented" not in edges:
                edges["unoriented"] = False
            if (result["diagnostics"].get("undirected_contemporaneous", False)
                    or result["diagnostics"].get("conflicting_contemporaneous", False)):
                edges["unoriented"] = True
            native_path = output_dir / "native" / f"{job['case_id']}_{method.replace('+', 'plus')}.json.gz"
            native_path.parent.mkdir(parents=True, exist_ok=True)
            temporary = native_path.with_suffix(".partial.gz")
            with gzip.open(temporary, "wt", encoding="utf-8") as handle:
                json.dump(native_snapshot(result), handle, separators=(",", ":"))
            replace_output(temporary, native_path)
            if method == "CCM":
                for name, suffix in [("lag_profile", "profile"), ("lag_peaks", "peaks")]:
                    if isinstance(result["raw"].get(name), pd.DataFrame):
                        write_table(result["raw"][name], output_dir / "lag" / f"{job['case_id']}_{suffix}.csv")
            edges["method"] = method
            edges["seconds"] = time.perf_counter() - started
            for name, value in job.items():
                edges[name] = value
            rows.append(edges)
    result = pd.concat(rows, ignore_index=True)
    write_table(result, output_dir / "members" / f"{job['case_id']}_edges.csv")
    return result


def read_completed_case(job, output_dir):
    path = Path(output_dir) / "members" / f"{job['case_id']}_edges.csv"
    if not path.exists():
        return None
    rows = pd.read_csv(path, float_precision="round_trip", keep_default_na=False,
                       na_values=[""], dtype={"edge_detected": "boolean", "unoriented": "boolean", "raw_edge_detected": "boolean"})
    expected = {(method, source, target) for method in METHODS for source, target in [("x", "y"), ("y", "x")]}
    keys = ["method", "source", "target"]
    if len(rows) != 8 or not set([*keys, "status", "edge_detected", "unoriented", *job]).issubset(rows):
        raise ValueError(f"Malformed committed case: {path}")
    if rows.duplicated(keys).any() or set(rows[keys].itertuples(index=False, name=None)) != expected:
        raise ValueError(f"Wrong directional rows: {path}")
    if rows.status.isna().any() or rows.status.isin(["pending", ""]).any():
        raise ValueError(f"Unfinished rows cannot commit a case: {path}")
    for name, value in job.items():
        actual = rows[name].fillna("") if value == "" else rows[name]
        if not actual.eq(value).all():
            raise ValueError(f"Committed case differs in {name}: {path}")
    for method in METHODS:
        if not (Path(output_dir) / "native" / f"{job['case_id']}_{method.replace('+', 'plus')}.json.gz").is_file():
            raise ValueError(f"Committed case is missing native evidence: {path}")
    return rows


def import_completed(cases, reference_dir, output_dir):
    """Byte-identical baseline/level-2 imports after configuration and input checks."""
    reference_dir, output_dir = Path(reference_dir), Path(output_dir)
    old = json.loads((reference_dir / "parameters.json").read_text(encoding="utf-8"))
    new = json.loads((output_dir / "parameters.json").read_text(encoding="utf-8"))
    for key in ["science", "packages", "platform", "implementation_sha256"]:
        if old[key] != new[key]:
            raise ValueError(f"Main-study import differs in {key}")
    imported = []
    for job in cases[cases.level.isin([0, old["science"]["main_level"]])].to_dict("records"):
        if read_completed_case(job, reference_dir) is None:
            raise ValueError(f"Finish main study before escalation: {job['case_id']}")
        paths = [reference_dir / "members" / f"{job['case_id']}_edges.csv",
                 *[reference_dir / "native" / f"{job['case_id']}_{method.replace('+', 'plus')}.json.gz" for method in METHODS],
                 *sorted((reference_dir / "lag").glob(f"{job['case_id']}_*.csv"))]
        for source in paths:
            relative = source.relative_to(reference_dir)
            target = output_dir / relative
            digest = file_digest(source)
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                if file_digest(target) != digest:
                    raise ValueError(f"Imported evidence differs: {target}")
            else:
                shutil.copy2(source, target)
                if file_digest(target) != digest:
                    raise IOError(f"Import copy differs: {target}")
            imported.append({"path": relative.as_posix(), "source": relative_path(source), "sha256": digest})
    write_table(pd.DataFrame(imported), output_dir / "imported_files.csv")


def collect_results(cases, output_dir):
    tables = []
    for job in cases.to_dict("records"):
        rows = read_completed_case(job, output_dir)
        if rows is None:
            rows = pd.concat([empty_edges(method, "pending") for method in METHODS], ignore_index=True)
            for name, value in job.items():
                rows[name] = value
        tables.append(rows)
    edges = pd.concat(tables, ignore_index=True)
    for name in ["edge_detected", "unoriented", "raw_edge_detected"]:
        if name in edges:
            edges[name] = edges[name].astype("boolean")
    return edges


def summarize_results(edges):
    """Keep requested-denominator outcomes and within-history contrasts explicit."""
    states = []
    identity = ["case_id", "history", "process", "level", "pair", "member", "method", "target_rms_years"]
    for _, rows in edges.groupby(["case_id", "method"], sort=False):
        row = {key: rows.iloc[0][key] for key in identity}
        failed = False
        for source, target, direction in [("x", "y", "x_to_y"), ("y", "x", "y_to_x")]:
            edge = rows[(rows.source == source) & (rows.target == target)].iloc[0]
            usable = edge.status == "ok" and pd.notna(edge.edge_detected)
            row[direction] = bool(edge.edge_detected) if usable else False
            row[f"usable_{direction}"] = bool(usable)
            raw = edge.get("raw_edge_detected", pd.NA)
            row[f"raw_{direction}"] = bool(raw) if pd.notna(raw) and edge.status == "ok" else False
            failed = failed or not usable
        row["unresolved"] = bool(rows.unoriented.fillna(False).any())
        row["failed"] = failed
        row["pending"] = bool(rows.status.eq("pending").any())
        truth_forward = row["process"] != "independent"
        row["correct_graph"] = bool(not failed and not row["unresolved"]
                                    and row["x_to_y"] == truth_forward and not row["y_to_x"])
        row["state"] = ("failed" if failed else "unresolved" if row["unresolved"] else
                        "both" if row["x_to_y"] and row["y_to_x"] else "x_only" if row["x_to_y"] else
                        "y_only" if row["y_to_x"] else "neither")
        states.append(row)
    states = pd.DataFrame(states)
    keys = ["history", "process", "level", "pair", "method", "target_rms_years"]
    history = states.groupby(keys, sort=False)[OUTCOMES].mean().reset_index()
    history["n_cases"] = states.groupby(keys, sort=False).size().to_numpy()
    contrasts = []
    for key, rows in history[history.level > 0].groupby(["history", "process", "level", "method", "target_rms_years"], sort=False):
        indexed = rows.set_index("pair")
        for name, first, second in [
            ("overlap", ["JAJA", "JBJB"], ["JAJB", "JBJA"]),
            ("assignment", ["CJA", "CJB"], ["JAC", "JBC"]),
        ]:
            if not set(first + second).issubset(indexed.index):
                continue
            row = dict(zip(["history", "process", "level", "method", "target_rms_years"], key))
            row["contrast"] = name
            row.update((indexed.loc[first, OUTCOMES].mean() - indexed.loc[second, OUTCOMES].mean()).to_dict())
            contrasts.append(row)
    baseline = edges[edges.level == 0][["history", "process", "method", "source", "target", "score", "status"]]
    baseline = baseline.rename(columns={"score": "baseline_score", "status": "baseline_status"})
    changes = edges.merge(baseline, on=["history", "process", "method", "source", "target"], validate="many_to_one")
    usable = (changes.status.eq("ok") & changes.baseline_status.eq("ok")
              & np.isfinite(changes.score) & np.isfinite(changes.baseline_score))
    changes["score_change"] = np.where(usable, changes.score - changes.baseline_score, np.nan)
    changes["score_change_usable"] = usable
    support = []
    for key, rows in edges[edges.level > 0].groupby(["history", "process", "level", "pair"], sort=False):
        reference = edges[(edges.history == key[0]) & (edges.process == key[1]) & (edges.level == 0)]
        summary = summarize_ensemble(rows, n_members=rows.member.nunique(), baseline=reference)
        for name, value in zip(["history", "process", "level", "pair"], key):
            summary[name] = value
        support.append(summary)
    return {"edges": edges, "states": states, "history_summary": history,
        "contrasts": pd.DataFrame(contrasts), "score_changes": changes,
        "ensemble_support": pd.concat(support, ignore_index=True) if support else pd.DataFrame()}


def load_plot_tables(config, shared_dir, output_dir, cases):
    tables = summarize_results(collect_results(cases, output_dir))
    tables["cases"] = cases
    tables["shared_dir"] = str(shared_dir)
    for key, filename in [("chronology", "chronology_packages.csv"), ("chronology_members", "chronology_members.csv"),
                          ("calibration", "calibration_summary.csv"), ("envelopes", "shape_envelopes.csv"),
                          ("preparation_checks", "preparation_checks.csv")]:
        path = Path(shared_dir) / filename
        if path.exists():
            tables[key] = pd.read_csv(path, float_precision="round_trip")
    return tables


def save_summaries(tables, output_dir):
    for name in ["edges", "states", "history_summary", "contrasts", "score_changes", "ensemble_support"]:
        write_table(tables[name], Path(output_dir) / f"{name}.csv")


def available_memory_gib():
    if os.name != "nt":
        return None
    class MemoryStatus(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong),
                    *[(name, ctypes.c_ulonglong) for name in ["total", "available", "page_total", "page_available", "virtual_total", "virtual_available", "extended"]]]
    status = MemoryStatus()
    status.length = ctypes.sizeof(status)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
        return None
    return status.available / 2 ** 30


def run_cases(config, cases, output_dir, n_workers=32):
    output_dir = Path(output_dir)
    jobs = cases.to_dict("records")
    pending = [job for job in jobs if read_completed_case(job, output_dir) is None]
    started = time.perf_counter()
    completed = len(jobs) - len(pending)
    memory = []

    def status(state, error=""):
        sample = available_memory_gib()
        if sample is not None:
            memory.append(sample)
        write_json({"state": state, "pid": os.getpid(), "completed_pairs": completed,
            "requested_pairs": len(jobs), "n_workers": n_workers,
            "elapsed_seconds": time.perf_counter() - started, "updated_utc": datetime.now(timezone.utc).isoformat(),
            "minimum_sampled_available_memory_gib": min(memory) if memory else None, "error": error}, output_dir / "run_status.json")

    null_paths = {}
    settings = config["methods"]
    effective_n = int(round((config["analysis_old"] - config["analysis_young"]) / config["dt_kyr"])) + 1 - 2 * settings["max_lag"]
    for seed in sorted({int(job["estimator_seed"]) for job in pending}):
        path = ROOT / "data/cache/gpdc" / f"null_T{effective_n}_n{settings['gpdc_null_samples']}_seed{seed}.npz"
        prepare_gpdc_null(path, sample_sizes=[effective_n], sig_samples=settings["gpdc_null_samples"], seed=seed)
        null_paths[seed] = str(path)
    print(f"Committed {completed}/{len(jobs)} inputs; fitting {len(pending)} with {n_workers} workers.", flush=True)
    status("running")
    try:
        if pending:
            context = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(max_workers=min(n_workers, len(pending)), mp_context=context) as pool:
                futures = {pool.submit(run_case, job, str(output_dir), null_paths[int(job["estimator_seed"])], settings): job["case_id"] for job in pending}
                for future in as_completed(futures):
                    future.result()
                    completed = completed + 1
                    status("running")
                    if completed % 10 == 0 or completed == len(jobs):
                        print(f"Completed {completed}/{len(jobs)} inputs; elapsed {(time.perf_counter() - started) / 60:.1f} min.", flush=True)
        status("fits_complete")
    except BaseException as error:
        status("interrupted" if isinstance(error, KeyboardInterrupt) else "error", f"{type(error).__name__}: {error}")
        raise


def finish_run(config, shared_dir, output_dir, figure_dir, cases, escalation=False):
    from toolbox.shape_figures import plot_shape_study

    tables = load_plot_tables(config, shared_dir, output_dir, cases)
    save_summaries(tables, output_dir)
    plot_shape_study(tables, data_dir=output_dir, output_dir=figure_dir,
                     main_level=config["main_level"], escalation=escalation)
    path = Path(output_dir) / "run_status.json"
    status = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    pending = int(tables["states"].pending.sum())
    status.update(state="complete" if pending == 0 else "partial", pending_method_cases=pending,
                  failed_method_cases=int(tables["states"].failed.sum()),
                  updated_utc=datetime.now(timezone.utc).isoformat())
    write_json(status, path)
    return tables
