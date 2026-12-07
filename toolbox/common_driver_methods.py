"""Pairwise and Z-conditioned native fits for the linear common-driver study."""

import gzip
import io
import json
from pathlib import Path
from time import perf_counter
from uuid import uuid4

import pandas as pd
from threadpoolctl import threadpool_limits

from toolbox import bivariate, multivariate
from toolbox.causal import _check_gpdc_null, _gpdc_null_settings


METHODS = ("PCMCI+", "LKIF", "GC")


def _conditional_fit(series, method, settings, seed, null_file):
    alpha = settings["alpha"]
    if method == "PCMCI+":
        return multivariate.run_pcmciplus_multivariate(
            series, tau_max=settings["max_lag"], pc_alpha=alpha, alpha=alpha,
            sig_samples=settings["gpdc_null_samples"], seed=seed,
            gp_params={"optimizer": None}, null_dist_filename=str(null_file),
        )
    if method == "LKIF":
        return multivariate.run_lkif_multivariate(series, max_lag=settings["max_lag"], alpha=alpha)
    if method == "GC":
        return multivariate.run_granger_multivariate(series, order=settings["gc_order"], alpha=alpha)
    raise ValueError(f"Unsupported conditional method: {method}")


def _save_native(result, path):
    """Serialize the complete scientific output before returning any summary rows."""
    temporary = path.with_suffix(f".{uuid4().hex}.partial.gz")
    with temporary.open("wb") as file:
        with gzip.GzipFile(filename="", fileobj=file, mode="wb", compresslevel=1, mtime=0) as packed:
            with io.TextIOWrapper(packed, encoding="utf-8") as handle:
                json.dump(bivariate.native_snapshot(result), handle, separators=(",", ":"))
    bivariate.replace_output(temporary, path)


def fit_analysis(series, analysis, *, settings, seed, null_file, native_dir, fit_id):
    """Fit three methods and return both X/Y directions for each.

    Input rows run forward in time on the analysis grid. Pairwise fits receive
    only the X and Y columns. Conditional fits include Z in the native model
    and store all six native directional decisions. The caller commits the
    returned six-row table after all three scientific archives exist.
    """
    if analysis not in ("pairwise", "conditional"):
        raise ValueError(f"Unknown analysis: {analysis}")
    variables = ["x", "y"] if analysis == "pairwise" else ["x", "y", "z"]
    inputs = series[["time", "age", *variables]]
    # A stale, incomplete or unreadable shared cache is an execution problem.
    # Check it outside the scientific exception handler before any estimator runs.
    null_settings = _gpdc_null_settings([len(inputs) - 2 * settings["max_lag"]],
                                       settings["gpdc_null_samples"], int(seed))
    _check_gpdc_null(Path(null_file), null_settings)
    expected = {(a, b) for a in variables for b in variables if a != b}
    destination = Path(native_dir).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    tables = []
    with threadpool_limits(limits=1):
        for method in METHODS:
            start = perf_counter()
            try:
                if analysis == "pairwise":
                    result = bivariate.call_method(inputs, method, int(seed), null_file, settings)
                else:
                    result = _conditional_fit(inputs, method, settings, int(seed), null_file)
            except (OSError, MemoryError, ImportError):
                raise
            except Exception as exc:
                error = f"{type(exc).__name__}: {exc}"
                rows = [{"method": method, "source": a, "target": b, "status": "error",
                         "score": float("nan"), "p_value": float("nan"), "edge_detected": None,
                         "unoriented": False, "error": error} for a, b in sorted(expected)]
                result = {"edges": pd.DataFrame(rows), "raw": {}, "diagnostics": {"error": error}}
            edges = result["edges"].copy()
            if len(edges) != len(expected) or set(zip(edges.source, edges.target)) != expected:
                raise ValueError(f"Unexpected native direction keys for {analysis}/{method}.")
            if "unoriented" not in edges:
                diag = result["diagnostics"]
                edges["unoriented"] = bool(diag.get("undirected_contemporaneous")
                                           or diag.get("conflicting_contemporaneous"))
            if "error" not in edges:
                edges["error"] = ""
            edges["method"] = method
            edges["analysis"] = analysis
            # The archive retains the untouched native result and the metadata
            # needed to connect it to its inputs and the normalized X/Y table.
            path = destination / f"{fit_id}_{analysis}_{method.replace('+', 'plus')}.json.gz"
            result["fit_identity"] = {"fit_id": fit_id, "analysis": analysis, "method": method,
                                      "seed": int(seed), "variables": variables}
            _save_native(result, path)
            edges["native_path"] = str(path)
            edges["seconds"] = perf_counter() - start
            tables.append(edges.loc[edges.source.isin(["x", "y"]) & edges.target.isin(["x", "y"])])
    return pd.concat(tables, ignore_index=True)
