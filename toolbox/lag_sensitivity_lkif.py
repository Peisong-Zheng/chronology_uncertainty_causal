"""Store the two-step arm's adjusted LKIF fit separately from its five-lag fit."""

import gzip
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import tempfile

import LK_Info_Flow
import pandas as pd

from toolbox import bivariate
from toolbox.causal import run_lkif


def _payload_hash(native):
    encoded = json.dumps(native, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _write_fit(path, case, identity):
    if case["input_status"] == "ok":
        series = pd.read_csv(bivariate.ROOT / case["input_path"], float_precision="round_trip")
        try:
            fit = run_lkif(series, max_lag=identity["max_lag"], np_step=1, alpha=identity["alpha"])
        except Exception as error:
            detail = f"{type(error).__name__}: {error}"
            fit = {"edges": bivariate.empty_edges("LKIF", "error", detail),
                   "diagnostics": {"error": detail}, "raw": {}}
    else:
        fit = {"edges": bivariate.empty_edges("LKIF", case["input_status"], case["input_error"]),
               "diagnostics": {"input_error": case["input_error"]}, "raw": {}}
    native = bivariate.native_snapshot(fit)
    archive = {"provenance": identity, "native_sha256": _payload_hash(native), "native": native}
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".partial.gz", delete=False) as tmp:
        staged = Path(tmp.name)
    try:
        with gzip.open(staged, "wt", encoding="utf-8") as handle:
            json.dump(archive, handle, separators=(",", ":"))
        bivariate.replace_output(staged, path)
    finally:
        staged.unlink(missing_ok=True)


def load_lag_lkif_edges(cases, data_dir, *, max_lag, alpha, fit_missing=False):
    """Verify or create one atomic native archive per requested 40-year input."""
    if cases.empty or cases.case_id.duplicated().any() or set(cases.process) != {"linear_lag2"}:
        raise ValueError("Supply the distinct cases for the two-step delay arm.")
    if max_lag != 2:
        raise ValueError("The adjusted two-step comparison uses LKIF order two.")
    data_dir = Path(data_dir)
    cache = data_dir / f"lkif_order{max_lag}"
    # The package version alone does not distinguish corrected source commits.
    package_dir = Path(LK_Info_Flow.__file__).parent
    scientific_identity = {
        "method": "LKIF", "max_lag": max_lag, "np_step": 1, "alpha": alpha,
        "package_version": version("LK-Info-Flow"),
        "parameters_sha256": bivariate.file_digest(data_dir / "parameters.json"),
        "case_plan_sha256": bivariate.file_digest(data_dir / "case_plan.json"),
        "wrapper_sha256": bivariate.file_digest(bivariate.ROOT / "toolbox" / "causal.py"),
        "package_source_sha256": {name: bivariate.file_digest(package_dir / name)
                                  for name in ("multi_causality_est.py", "utils.py")},
    }
    tables = []
    for case in cases.to_dict("records"):
        if (case["input_status"] == "ok"
                and bivariate.file_digest(bivariate.ROOT / case["input_path"]) != case["input_sha256"]):
            raise ValueError(f"Paired estimator input changed: {case['case_id']}")
        identity = {**scientific_identity, "case": case}
        path = cache / f"{case['case_id']}_LKIF.json.gz"
        if not path.is_file():
            if not fit_missing:
                raise FileNotFoundError(f"Missing adjusted LKIF fit: {path}")
            _write_fit(path, case, identity)
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            archive = json.load(handle)
        native = archive["native"]
        if archive["provenance"] != identity or archive["native_sha256"] != _payload_hash(native):
            raise ValueError(f"Adjusted LKIF archive differs from its input or fit provenance: {path}")
        stored = native["edges"]["data"]
        edges = pd.DataFrame({key: item["values"] for key, item in stored.items()})
        if list(zip(edges.source, edges.target)) != [("x", "y"), ("y", "x")]:
            raise ValueError(f"Unexpected directional rows: {path}")
        if edges.status.eq("ok").any() and native["diagnostics"]["max_lag"] != max_lag:
            raise ValueError(f"Unexpected native LKIF order: {path}")
        tables.append(edges.assign(**case, method="LKIF", unoriented=False))
    return pd.concat(tables, ignore_index=True)
