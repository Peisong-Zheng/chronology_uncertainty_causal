"""Run and reuse verified pairwise and conditional fits on the prepared 03 inputs."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import multiprocessing
import os
import platform
import time

import numpy as np
import pandas as pd

from toolbox import bivariate, common_driver_methods
from toolbox.causal import prepare_gpdc_null


COLUMNS = {"pairwise": ("time", "age", "x", "y"), "conditional": ("time", "age", "x", "y", "z")}
KEYS = {"case_id", "history", "process_seed", "scenario", "condition", "shape", "member", "input_path", "method_seed"}


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _input_digest(series, analysis):
    values = np.ascontiguousarray(series[list(COLUMNS[analysis])].to_numpy(dtype="<f8"))
    return hashlib.sha256(values).hexdigest()


def _load_input(path):
    with np.load(path, allow_pickle=False) as saved:
        return pd.DataFrame({name: saved[name] for name in COLUMNS["conditional"]})


def _load_committed(folder, job):
    manifest = json.loads((folder / "commit.json").read_text(encoding="utf-8"))
    if manifest["identity"] != job["identity"] or _digest(manifest["identity"]) != job["fit_id"]:
        raise ValueError(f"Saved method/input identity differs: {folder}")
    analysis = job["identity"]["analysis"]
    expected = {f"{job['fit_id']}_{analysis}_{method.replace('+', 'plus')}.json.gz"
                for method in common_driver_methods.METHODS}
    if set(manifest["sha256"]) != expected | {"edges.csv"}:
        raise ValueError(f"Incomplete native archive manifest: {folder}")
    for name, digest in manifest["sha256"].items():
        if bivariate.file_digest(folder / name) != digest:
            raise ValueError(f"Native or summary bytes changed: {folder / name}")
    edges = pd.read_csv(folder / "edges.csv", float_precision="round_trip",
                        dtype={"edge_detected": "boolean", "unoriented": "boolean"})
    directions = {(m, a, b) for m in common_driver_methods.METHODS for a, b in [("x","y"), ("y","x")]}
    if (len(edges) != len(directions)
            or set(edges[["method", "source", "target"]].itertuples(index=False, name=None)) != directions
            or not edges.analysis.eq(analysis).all() or edges.status.isna().any() or edges.status.eq("pending").any()):
        raise ValueError(f"Incomplete committed directional decisions: {folder}")
    return edges


def _fit_one(job, fit_store, settings):
    final = Path(fit_store) / job["fit_id"]
    if final.exists():
        return _load_committed(final, job)
    meta = job["identity"]
    series = _load_input(job["input_path"])
    if _input_digest(series, meta["analysis"]) != meta["input_sha256"]:
        raise ValueError(f"Input changed after scheduling: {job['input_path']}")
    # Publish the entire mode at once. A concurrent winner or a partial prior
    # attempt cannot leave a mixture of scientific outputs in the visible fit.
    with TemporaryDirectory(prefix="stage_", dir=fit_store) as stage:
        folder = Path(stage) / "fit"
        edges = common_driver_methods.fit_analysis(
            series, meta["analysis"], settings=settings, seed=meta["seed"], null_file=job["null_file"],
            native_dir=folder, fit_id=job["fit_id"])
        paths = [Path(p) for p in edges.native_path.unique()]
        if len(paths) != len(common_driver_methods.METHODS):
            raise ValueError("Missing a native method archive before commit.")
        edges["native_path"] = [str(final / Path(p).name) for p in edges.native_path]
        bivariate.write_table(edges, folder / "edges.csv")
        bivariate.write_json({"identity": meta, "sha256": {p.name: bivariate.file_digest(p)
                              for p in [*paths, folder / "edges.csv"]}}, folder / "commit.json")
        deadline = time.monotonic() + 5
        while True:
            try:
                os.rename(folder, final)
                break
            except OSError as exc:
                if final.is_dir():
                    break
                if getattr(exc, "winerror", None) not in {5, 32, 33} or time.monotonic() >= deadline:
                    raise
                time.sleep(.05)
    return _load_committed(final, job)


def _case_outcomes(edges):
    keys = ["case_id", "analysis", "method"]
    indexed = edges.set_index(keys)
    forward = indexed.loc[indexed.source.eq("x")].copy()
    reverse = indexed.loc[indexed.source.eq("y")].reindex(forward.index)
    if not forward.index.is_unique or len(forward) * 2 != len(edges) or reverse.target.isna().any():
        raise ValueError("Each case and method needs exactly one committed row per X/Y direction.")
    labels = ["history", "process_seed", "scenario", "condition", "shape", "member", "method_seed", "fit_id"]
    result = forward[labels].copy()
    for records, name in [(forward, "x_to_y"), (reverse, "y_to_x")]:
        usable = records.status.eq("ok") & records.edge_detected.notna()
        result[f"usable_{name}"] = usable
        result[name] = records.edge_detected.astype("boolean").where(usable)
    result["failed"] = ~(result.usable_x_to_y & result.usable_y_to_x)
    result["unresolved"] = forward.unoriented.fillna(False) | reverse.unoriented.fillna(False)
    planted = result.scenario.eq("common_driver_plus_direct")
    result["exact"] = (~result.failed & ~result.unresolved & result.x_to_y.eq(planted) & ~result.y_to_x).fillna(False)
    return result.reset_index()


def run_analyses(cases, data_dir, fit_store, settings, *, workers, figures_only=False):
    """Map each requested case to immutable native fits and return its X/Y decisions."""
    cases = pd.DataFrame(cases).copy()
    data_dir, fit_store = Path(data_dir), Path(fit_store).resolve()
    if cases.empty or not KEYS.issubset(cases) or not cases.case_id.is_unique:
        raise ValueError("The case register needs unique inputs and complete scientific identifiers.")
    if not cases.scenario.isin(["common_driver_only", "common_driver_plus_direct"]).all():
        raise ValueError("Unknown target X/Y graph.")
    data_dir.mkdir(parents=True, exist_ok=True)
    fit_store.mkdir(parents=True, exist_ok=True)
    settings = {k: settings[k] for k in ["max_lag", "gpdc_null_samples", "gc_order", "alpha"]}
    contract = {"methods": list(common_driver_methods.METHODS), "settings": settings,
                "packages": {p: version(p) for p in ["numpy", "pandas", "scipy", "tigramite", "dcor",
                             "statsmodels", "scikit-learn", "LK-Info-Flow", "numba", "llvmlite", "threadpoolctl"]},
                "platform": [platform.system(), platform.machine(), platform.python_version()],
                "source_sha256": {name: bivariate.file_digest(Path(__file__).with_name(name)) for name in
                                  ["causal.py", "multivariate.py", "bivariate.py", "common_driver_methods.py"]}}
    bivariate.write_json(contract, data_dir / "fit_contract.json")
    contract_hash = _digest(contract)
    jobs, links, nulls = {}, [], {}
    for row in cases.itertuples(index=False):
        series = _load_input(row.input_path)
        seed = int(row.method_seed)
        size = len(series) - 2 * settings["max_lag"]
        if (size, seed) not in nulls:
            samples = settings["gpdc_null_samples"]
            path = bivariate.ROOT / "data/cache/gpdc" / f"null_T{size}_n{samples}_seed{seed}.npz"
            if figures_only and not path.is_file():
                raise FileNotFoundError(path)
            prepare_gpdc_null(path, sample_sizes=[size], sig_samples=samples, seed=seed)
            nulls[size, seed] = (str(path), bivariate.file_digest(path), bivariate.file_digest(path.with_suffix(".json")))
        null, null_hash, null_metadata = nulls[size, seed]
        for analysis in COLUMNS:
            identity = {"analysis": analysis, "columns": list(COLUMNS[analysis]), "n": len(series), "seed": seed,
                        "input_sha256": _input_digest(series, analysis), "fit_contract_sha256": contract_hash,
                        "gpdc_null_sha256": null_hash, "gpdc_metadata_sha256": null_metadata}
            fit_id = _digest(identity)
            jobs.setdefault(fit_id, {"identity": identity, "fit_id": fit_id, "null_file": null,
                                     "input_path": str(row.input_path)})
            links.append({"case_id": row.case_id, "analysis": analysis, "fit_id": fit_id})
    links = pd.DataFrame(links)
    bivariate.write_table(links, data_dir / "fit_links.csv")
    finished = {}
    todo = []
    for key, job in jobs.items():
        path = fit_store / key
        if path.exists():
            finished[key] = _load_committed(path, job)
        else:
            todo.append(job)
    reused = len(finished)
    start = time.monotonic()

    def status(state, error=""):
        if figures_only:
            return  # Preserve the worker count, elapsed time and reuse totals from the fitting run.
        info = {"state": state, "requested_cases": len(cases), "unique_mode_fits": len(jobs),
                "verified_existing_fits": reused, "committed_mode_fits": len(finished),
                "pending_mode_fits": len(jobs) - len(finished), "workers": int(workers),
                "elapsed_seconds": round(time.monotonic() - start, 2),
                "updated_utc": datetime.now(timezone.utc).isoformat(), "error": error}
        if state == "complete":
            info["failed_case_method_decisions"] = int(outcomes.failed.sum())
        bivariate.write_json(info, data_dir / "run_status.json")

    print(f"{len(cases)} cases, {len(jobs)} distinct pairwise/conditional inputs, "
          f"{reused} verified fits, {len(todo)} to fit.", flush=True)
    status("prepared")
    if figures_only and todo:
        raise RuntimeError(f"Missing {len(todo)} committed fits. Run the experiment before rendering.")
    if todo:
        status("running")
        try:
            with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
                pending = {pool.submit(_fit_one, job, fit_store, settings): job["fit_id"] for job in todo}
                for future in as_completed(pending):
                    finished[pending[future]] = future.result()
                    if (len(finished) - reused) % 8 == 0 or len(finished) == len(jobs):
                        status("running")
                        print(f"Committed {len(finished)}/{len(jobs)} mode fits "
                              f"({time.monotonic()-start:.0f} s).", flush=True)
        except BaseException as exc:
            status("interrupted", f"{type(exc).__name__}: {exc}")
            raise
    native = pd.concat([frame.assign(fit_id=key) for key, frame in finished.items()], ignore_index=True)
    edges = cases.merge(links, on="case_id", validate="one_to_many").merge(native, on=["fit_id", "analysis"])
    if len(edges) != len(cases) * 12:
        raise ValueError("Expected both X/Y directions for each requested method and analysis.")
    outcomes = _case_outcomes(edges)
    bivariate.write_table(edges, data_dir / "case_edges.csv")
    bivariate.write_table(outcomes, data_dir / "case_outcomes.csv")
    status("complete")
    return edges, outcomes
