"""Prepare matched bivariate memory settings and fit only the native CCM-LS estimator."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import gzip
from hashlib import sha256
from inspect import getsource
import json
import multiprocessing
from pathlib import Path
import time

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from toolbox import bivariate
from toolbox.one_step_study import _generate_histories, _provenance, prepare_one_step


def read_table(path):
    return pd.read_csv(path, float_precision="round_trip", keep_default_na=False)


def prepare_arm(config, folder, packages, main_dir, *, read_only):
    """Reuse the actual 02 dates and the standard generator for this arm."""
    marker = folder / "memory_inputs.json"
    if read_only and not (marker.exists() and (folder / "case_plan.json").exists()):
        raise FileNotFoundError(f"Prepare this memory setting first: {folder}")
    _provenance(config, folder, create=not read_only)
    source_hashes = dict(zip(packages.package_path, packages.package_sha256, strict=True))
    if marker.exists():
        manifest = json.loads(marker.read_text(encoding="utf-8"))
        if source_hashes != manifest["main_chronologies"]:
            raise ValueError("The main experiment's assigned ages have changed.")
        for name, digest in manifest["sha256"].items():
            if bivariate.file_digest(folder / name) != digest:
                raise ValueError(f"Prepared memory input changed: {folder / name}")
    else:
        for name, digest in source_hashes.items():
            destination = folder / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            temporary = destination.with_suffix(".partial")
            temporary.write_bytes((main_dir / name).read_bytes())
            if bivariate.file_digest(temporary) != digest:
                raise ValueError(f"Main chronology checksum mismatch: {name}")
            bivariate.replace_output(temporary, destination)
        bivariate.write_table(packages, folder / "chronology_packages.csv")
        _generate_histories(config, folder)
        files = [*source_hashes, "chronology_packages.csv", "preparation_checks.csv",
                 *(p.relative_to(folder).as_posix() for p in (folder / "generated").glob("*"))]
        bivariate.write_json({"source": bivariate.relative_path(main_dir),
                              "main_chronologies": source_hashes,
                              "sha256": {name: bivariate.file_digest(folder / name) for name in files}}, marker)
    return bivariate.prepare_cases(config, folder, folder, [config["main_level"]])


def check_innovations(config, folder, memory):
    """Recover the innovations from the saved series and verify the paired seeds."""
    rows = []
    for h, seed in enumerate(config["process_seeds"]):
        unforced = read_table(folder / "generated" / f"h{h}_independent.csv")
        for form in config["process_forms"]:
            stem = folder / "generated" / f"h{h}_{form}"
            truth = json.loads(stem.with_name(stem.name + "_truth.json").read_text(encoding="utf-8"))
            series = read_table(stem.with_suffix(".csv"))
            lag = truth["lag_steps"]
            warmup = truth["burn_in"]
            size = len(series) + lag + warmup
            rng = np.random.default_rng(seed)
            ux, uy = rng.standard_normal(size), rng.standard_normal(size)
            x, y = series.x.to_numpy(), series.y.to_numpy()
            driver = x[:-lag] / truth["driver_std"]
            if form == "nonlinear":
                driver = np.tanh(2 * driver) / truth["coupling_transform_std"]
            sx, sy = truth["noise_std"]
            rx = (x[lag:] - truth["ar_x"] * x[lag-1:-1]) / sx
            ry = (y[lag:] - truth["ar_y"] * y[lag-1:-1] - truth["coupling"] * driver) / sy
            max_error = max(np.abs(rx - ux[-len(rx):]).max(), np.abs(ry - uy[-len(ry):]).max())
            if max_error > 1e-11 or not np.array_equal(series.x, unforced.x):
                raise ValueError(f"Paired innovations differ for {memory}, {form}, run {h + 1}")
            sel = series.age.between(config["analysis_young"], config["analysis_old"])
            rows.append(dict(memory=memory, history=h, process=form, process_seed=seed,
                memory_x_years=config["memory_x_years"], memory_y_years=config["memory_y_years"],
                ar_x=truth["ar_x"], ar_y=truth["ar_y"], coupling_step=truth["coupling"],
                gain=truth["coupling_gain"], innovation_sd_x=sx, innovation_sd_y=sy,
                standardized_innovation_max_error=max_error,
                forced_y_sd=(series.y[sel] - unforced.y[sel]).std(ddof=0),
                unforced_y_sd=unforced.y[sel].std(ddof=0), total_y_sd=series.y[sel].std(ddof=0)))
    return pd.DataFrame(rows)


def _evidence_paths(folder, cid):
    return {
        "native": folder / "native" / f"{cid}_CCM.json.gz",
        "peaks": folder / "lag" / f"{cid}_peaks.csv",
        "profile": folder / "lag" / f"{cid}_profile.csv",
        "edges": folder / "members" / f"{cid}_edges.csv",
    }


def _write_or_compare(frame, path, *, read_only):
    """A saved comparison has one fixed register, including file hashes for old evidence."""
    if path.is_file():
        # CSV serialization also normalizes in-memory NumPy scalar types.
        if frame.to_csv(index=False, lineterminator="\n") != path.read_text(encoding="utf-8"):
            raise ValueError(f"The settings, scientific inputs or source evidence changed: {path}")
    elif read_only:
        raise FileNotFoundError(path)
    else:
        bivariate.write_table(frame, path)


def prepare_sweep(base_config, memory_years, pairs, main_dir, pilot_dir, data_dir, *, read_only=False):
    """Reuse three verified CCM reference arms and materialize just the new paired signals."""
    main_dir, pilot_dir, data_dir = map(Path, (main_dir, pilot_dir, data_dir))
    main_cases = prepare_one_step(base_config, main_dir)
    shapes = {shape for _, x, y in pairs for shape in (x, y)}
    packages = read_table(main_dir / "chronology_packages.csv")
    packages = packages[packages["shape"].isin(shapes)].copy()
    reg, design, originals = [], [], []
    for name, (tx, ty) in memory_years.items():
        config = {**base_config, "pairs": pairs, "memory_x_years": tx, "memory_y_years": ty}
        if name == "reference":
            if (tx, ty) != (base_config["memory_x_years"], base_config["memory_y_years"]):
                raise ValueError("The reference memory must match main 02.")
            folder, origin = main_dir, "main_02"
            cases = main_cases[main_cases.pair.isin(["accurate", *[pair for pair, _, _ in pairs]])]
        elif name in ("short_x", "short_y") and (pilot_dir / name / "case_plan.json").is_file():
            folder, origin = pilot_dir / name, "previous_02_13"
            cases = prepare_arm(config, folder, packages, main_dir, read_only=True)
        else:
            folder, origin = data_dir / name, "new_ccm"
            cases = prepare_arm(config, folder, packages, main_dir, read_only=read_only)
        if origin != "new_ccm":
            for job in cases.to_dict("records"):
                paths = _evidence_paths(folder, job["case_id"])
                rows = bivariate.read_completed_case(job, folder)
                if rows is None:
                    raise FileNotFoundError(f"Missing reference fit: {paths['edges']}")
                ccm = rows[rows.method.eq("CCM")]
                files = ["native", "edges"]
                if ccm.status.eq("ok").all():
                    files.extend(["peaks", "profile"])
                hashes = {f"{key}_sha256": bivariate.file_digest(paths[key]) for key in files}
                originals.append({"memory": name, "case_id": job["case_id"],
                                  "source_directory": bivariate.relative_path(folder),
                                  "input_sha256": job["input_sha256"], **hashes})
        design.append(check_innovations(config, folder, name))
        reg.append(cases.assign(memory=name, memory_x_years=tx, memory_y_years=ty,
                                evidence_source=origin, source_directory=bivariate.relative_path(folder),
                                source_case_id=cases.case_id))
        print(f"Prepared {name} ({tx:g}/{ty:g} years), {len(cases)} X/Y inputs.", flush=True)
    register, design = pd.concat(reg, ignore_index=True), pd.concat(design, ignore_index=True)
    if register.duplicated(["memory", "case_id"]).any():
        raise ValueError("Duplicate X/Y inputs within a memory setting.")
    _write_or_compare(pd.DataFrame(originals), data_dir / "reference_evidence.csv", read_only=read_only)
    _write_or_compare(register, data_dir / "cases.csv", read_only=read_only)
    _write_or_compare(design, data_dir / "process_and_innovation_checks.csv", read_only=read_only)
    return register, design


def _fit_ccm(job, settings, contract):
    """Publish one complete native CCM result with the two directional rows committed last."""
    folder = bivariate.ROOT / job["source_directory"]
    paths = _evidence_paths(folder, job["case_id"])
    if job["input_status"] == "ok":
        path = bivariate.ROOT / job["input_path"]
        if bivariate.file_digest(path) != job["input_sha256"]:
            raise ValueError(f"Estimator input changed: {path}")
        series = pd.read_csv(path, float_precision="round_trip")
        with threadpool_limits(limits=1):
            try:
                result = bivariate.call_method(series, "CCM", int(job["estimator_seed"]), None, settings)
            except (ValueError, RuntimeError, FloatingPointError, ZeroDivisionError, np.linalg.LinAlgError) as error:
                detail = f"{type(error).__name__}: {error}"
                result = {"edges": bivariate.empty_edges("CCM", "error", detail), "diagnostics": {"error": detail}, "raw": {}}
    else:
        detail = job["input_error"]
        result = {"edges": bivariate.empty_edges("CCM", job["input_status"], detail),
                  "diagnostics": {"input_error": detail}, "raw": {}}
    native = paths["native"]
    native.parent.mkdir(parents=True, exist_ok=True)
    staged = native.with_suffix(".partial.gz")
    with gzip.open(staged, "wt", encoding="utf-8", compresslevel=3) as handle:
        json.dump(bivariate.native_snapshot(result), handle, separators=(",", ":"))
    bivariate.replace_output(staged, native)
    edges = result["edges"].copy()
    if "unoriented" not in edges:
        edges["unoriented"] = False
    edges["method"] = "CCM"
    for col, value in job.items():
        edges[col] = value
    edges["native_sha256"] = bivariate.file_digest(native)
    for key in ("peaks", "profile"):
        table = result["raw"].get(f"lag_{key}")
        if isinstance(table, pd.DataFrame):
            bivariate.write_table(table, paths[key])
            edges[f"{key}_sha256"] = bivariate.file_digest(paths[key])
        elif edges.status.eq("ok").all():
            raise ValueError(f"Missing native lag {key} for a successful CCM fit.")
    edges["ccm_contract_sha256"] = contract
    bivariate.write_table(edges, paths["edges"])


def _read_ccm(job, contract):
    folder = bivariate.ROOT / job["source_directory"]
    paths = _evidence_paths(folder, job["case_id"])
    if not paths["edges"].is_file():
        raise FileNotFoundError(paths["edges"])
    edges = pd.read_csv(paths["edges"], float_precision="round_trip", keep_default_na=False, na_values=[""],
                        dtype={"edge_detected": "boolean", "raw_edge_detected": "boolean", "unoriented": "boolean"})
    edges = edges.loc[edges.method.eq("CCM")].copy()
    if (len(edges) != 2 or set(zip(edges.source, edges.target)) != {("x", "y"), ("y", "x")}
            or edges.status.isna().any() or edges.status.isin(["", "pending"]).any()):
        raise ValueError(f"Invalid directional CCM evidence: {paths['edges']}")
    is_new = job["evidence_source"] == "new_ccm"
    for col, value in job.items():
        if col in edges:
            values = edges[col].fillna("") if value == "" else edges[col]
            if not values.eq(value).all():
                raise ValueError(f"CCM edge metadata {col} differs in {paths['edges']}")
        elif is_new:
            raise ValueError(f"Missing CCM edge field {col} in {paths['edges']}")
        else:
            edges[col] = value
    if is_new:
        if not edges.ccm_contract_sha256.eq(contract).all():
            raise ValueError(f"CCM implementation or settings changed for {paths['edges']}")
        files = ["native", *[key for key in ("peaks", "profile") if f"{key}_sha256" in edges]]
        if edges.status.eq("ok").all() and len(files) != 3:
            raise ValueError(f"CCM lag artifacts were not committed: {paths['edges']}")
        for key in files:
            if not edges[f"{key}_sha256"].eq(bivariate.file_digest(paths[key])).all():
                raise ValueError(f"CCM evidence checksum mismatch: {paths[key]}")
    return edges


def _contract(settings):
    keys = [key for key in settings if key.startswith("ccm_") or key == "alpha"]
    spec = {"methods": {key: settings[key] for key in keys},
            "fit_implementation": sha256(getsource(_fit_ccm).encode()).hexdigest(),
            "native_implementation": bivariate.file_digest(Path(bivariate.__file__)),
            "ccm_implementation": bivariate.file_digest(Path(__file__).with_name("causal.py"))}
    return sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest()


def fit_sweep(register, settings, data_dir, workers=32):
    """Fit uncommitted new cases in a single process pool across all memory settings."""
    data_dir = Path(data_dir)
    jobs = register[register.evidence_source.eq("new_ccm")].to_dict("records")
    contract = _contract(settings)
    pending = []
    for job in jobs:
        paths = _evidence_paths(bivariate.ROOT / job["source_directory"], job["case_id"])
        if paths["edges"].is_file():
            _read_ccm(job, contract)
        else:
            pending.append(job)
    reused = len(register) - len(jobs)
    done = len(jobs) - len(pending)
    started = time.perf_counter()
    def progress(state, error=""):
        bivariate.write_json({"state": state, "requested": len(register), "reused": reused,
                              "new_requested": len(jobs), "new_completed": done, "workers": workers,
                              "elapsed_seconds": time.perf_counter() - started,
                              "updated_utc": datetime.now(timezone.utc).isoformat(), "error": error},
                             data_dir / "fit_status.json")
    progress("running")
    print(f"Using {reused} existing CCM fits; {len(pending)} new inputs remain for {workers} workers.", flush=True)
    try:
        if pending:
            with ProcessPoolExecutor(min(workers, len(pending)), mp_context=multiprocessing.get_context("spawn")) as pool:
                futures = [pool.submit(_fit_ccm, job, settings, contract) for job in pending]
                for future in as_completed(futures):
                    future.result()
                    done = done + 1
                    progress("running")
                    if done % 50 == 0 or done == len(jobs):
                        print(f"Completed {done}/{len(jobs)} new CCM fits.", flush=True)
        progress("fits_complete")
    except BaseException as error:
        progress("interrupted", str(error))
        raise


def collect_sweep(register, settings):
    """Read and verify both native directions for every requested memory/input combination."""
    contract = _contract(settings)
    return pd.concat([_read_ccm(job, contract) for job in register.to_dict("records")], ignore_index=True)


