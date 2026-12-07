"""Fit GC(2) on saved magnitude inputs and commit the full native evidence per case."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib.metadata import version
import json
import multiprocessing
from pathlib import Path
import platform
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd
from statsmodels.tools.sm_exceptions import InfeasibleTestError
from threadpoolctl import threadpool_limits

from toolbox import bivariate
from toolbox.causal import run_granger


ORDER = 2
CONTRACT = "gc2_fit_contract.json"
CASE_FIELDS = ["case_id", "history", "process_seed", "process", "level", "pair", "member",
               "target_rms_years", "input_status", "input_error", "input_path", "input_sha256"]


def _encoded(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")


def _contract(cases, source_dir, alpha):
    if not 0 < alpha < 1 or cases.empty or cases.case_id.duplicated().any():
        raise ValueError("GC(2) needs distinct requested cases and a valid significance level.")
    jobs = cases[CASE_FIELDS].fillna("").sort_values("case_id").to_dict("records")
    for job in jobs:
        if Path(job["case_id"]).name != job["case_id"]:
            raise ValueError("A case ID cannot contain a path.")
        if job["input_status"] == "ok":
            path = (bivariate.ROOT / job["input_path"]).resolve()
            if path.parent != (source_dir / "inputs").resolve() or path.stem != job["case_id"]:
                raise ValueError(f"Input outside the magnitude case register: {job['case_id']}")
    identity = {
        "schema": 1, "method": "GC", "order": ORDER, "alpha": alpha, "order_selection": None,
        "test": "statsmodels ssr_ftest", "load_float_precision": "round_trip",
        "source_dir": bivariate.relative_path(source_dir),
        "source_sha256": {n: bivariate.file_digest(source_dir / n)
                          for n in ("parameters.json", "cases.csv", "case_plan.json")},
        "requested_cases_sha256": sha256(_encoded(jobs)).hexdigest(),
        "implementation_sha256": {p.name: bivariate.file_digest(p) for p in
                                  (Path(__file__), Path(bivariate.__file__), Path(__file__).with_name("causal.py"))},
        "packages": {n: version(n) for n in ("statsmodels", "numpy", "scipy", "pandas")},
        "platform": [platform.system(), platform.machine(), platform.python_version()],
    }
    return identity, jobs


def _check_input(job):
    path = bivariate.ROOT / job["input_path"]
    if job["input_status"] == "ok" and bivariate.file_digest(path) != job["input_sha256"]:
        raise ValueError(f"Input bytes differ from the committed case register: {job['case_id']}")
    return path


def _archive_path(output_dir, job):
    return output_dir / "native" / (job["case_id"] + "_GC2.zip")


def _decision(result, job, alpha):
    edges = result["edges"].set_index(["source", "target"], verify_integrity=True)
    if set(edges.index) != {("x", "y"), ("y", "x")}:
        raise ValueError(f"Incomplete native Granger directions: {job['case_id']}")
    diagnostics = result["diagnostics"]
    if "selected_order" in diagnostics:
        if (diagnostics["selected_order"] != ORDER or diagnostics["order_selection"] is not None
                or diagnostics["alpha"] != alpha
                or any(fit["df_num"] != ORDER for fit in diagnostics["fits"].values())):
            raise ValueError(f"Unexpected native Granger order or test: {job['case_id']}")
    row = {**job, "order": ORDER, "method": "GC", "failed": False, "unresolved": False,
           "whiteness_p": diagnostics.get("residual_whiteness_p"),
           "whiteness_status": diagnostics.get("residual_whiteness_status", "unavailable"),
           "error": diagnostics.get("error", diagnostics.get("input_error", ""))}
    for src, target in edges.index:
        edge = edges.loc[(src, target)]
        direction = f"{src}_to_{target}"
        usable = edge.status == "ok" and pd.notna(edge.edge_detected)
        row[f"usable_{direction}"] = usable
        row[f"status_{direction}"] = edge.status
        row[direction] = bool(edge.edge_detected) if usable else False
        row[f"score_{direction}"] = float(edge.score) if np.isfinite(edge.score) else None
        row[f"p_{direction}"] = float(edge.p_value) if np.isfinite(edge.p_value) else None
        row["failed"] |= not usable
        if usable and (edge.p_kind != "native_joint_F" or edge.selected_order != ORDER
                       or row[direction] != (edge.p_value < alpha)):
            raise ValueError(f"Unexpected native Granger decision: {job['case_id']} {direction}")
    row["correct_graph"] = (not row["failed"] and not row["y_to_x"]
                            and row["x_to_y"] == (job["process"] != "independent"))
    return row


def _fit_job(args):
    job, output_dir, identity_sha, alpha = args
    path = _check_input(job)
    if job["input_status"] == "ok":
        data = pd.read_csv(path, float_precision="round_trip")
        try:
            with threadpool_limits(1):
                result = run_granger(data, max_lag=ORDER, alpha=alpha)
        except (ValueError, np.linalg.LinAlgError, FloatingPointError, ZeroDivisionError, InfeasibleTestError) as error:
            detail = f"{type(error).__name__}: {error}"
            result = {"edges": bivariate.empty_edges("GC", "error", detail),
                      "diagnostics": {"error": detail}, "raw": {}}
    else:
        result = {"edges": bivariate.empty_edges("GC", job["input_status"], job["input_error"]),
                  "diagnostics": {"input_error": job["input_error"]}, "raw": {}}
    decision = _decision(result, job, alpha)
    native = _encoded(bivariate.native_snapshot(result))
    archive_path = _archive_path(output_dir, job)
    receipt = {"fit_contract_sha256": identity_sha, "case": job, "decision": decision,
               "native_sha256": sha256(native).hexdigest()}
    with tempfile.NamedTemporaryFile(dir=archive_path.parent, suffix=".partial", delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        with ZipFile(temporary, "w", ZIP_DEFLATED, compresslevel=1) as archive:
            archive.writestr("native.json", native)
            archive.writestr("receipt.json", _encoded(receipt))
        bivariate.replace_output(temporary, archive_path)
    finally:
        temporary.unlink(missing_ok=True)


def _read_decisions(jobs, output_dir, identity_sha):
    rows = []
    for job in jobs:
        _check_input(job)
        path = _archive_path(output_dir, job)
        with ZipFile(path) as archive:
            receipt = json.loads(archive.read("receipt.json"))
            if (receipt["fit_contract_sha256"] != identity_sha or receipt["case"] != job
                    or receipt["native_sha256"] != sha256(archive.read("native.json")).hexdigest()):
                raise ValueError(f"GC(2) source, case or native evidence mismatch: {path}")
        rows.append({**receipt["decision"], "native_archive": bivariate.relative_path(path)})
    return pd.DataFrame(rows)


def read_second_order(cases, output_dir, alpha):
    """Verify the provenance and complete native evidence. Missing cases remain uncommitted."""
    output_dir = Path(output_dir)
    saved = json.loads((output_dir / CONTRACT).read_text(encoding="utf-8"))
    identity, jobs = _contract(cases, bivariate.ROOT / saved["source_dir"], alpha)
    if identity != saved:
        raise ValueError("The saved GC(2) fit contract differs from the requested experiment.")
    return _read_decisions(jobs, output_dir, sha256(_encoded(identity)).hexdigest())


def fit_second_order(cases, source_dir, output_dir, workers, alpha):
    """Run only uncommitted order-two fits, then read every requested decision from disk."""
    source_dir, output_dir = Path(source_dir).resolve(), Path(output_dir).resolve()
    if workers < 1 or output_dir.is_relative_to(source_dir):
        raise ValueError("Use positive workers and a separate GC sensitivity output directory.")
    identity, jobs = _contract(cases, source_dir, alpha)
    marker = output_dir / CONTRACT
    if marker.exists():
        if json.loads(marker.read_text(encoding="utf-8")) != identity:
            raise ValueError(f"GC(2) contract changed. Use a fresh output directory: {output_dir}")
    else:
        if any((output_dir / "native").glob("*.zip")):
            raise ValueError(f"Missing GC(2) contract for existing native archives: {output_dir}")
        bivariate.write_json(identity, marker)
    (output_dir / "native").mkdir(exist_ok=True)
    identity_sha = sha256(_encoded(identity)).hexdigest()
    pending = [(job, output_dir, identity_sha, alpha) for job in jobs
               if not _archive_path(output_dir, job).is_file()]
    if workers == 1 or len(pending) < 2:
        for args in pending:
            _fit_job(args)
    elif pending:
        with ProcessPoolExecutor(min(workers, len(pending)), mp_context=multiprocessing.get_context("spawn")) as pool:
            for _ in pool.map(_fit_job, pending, chunksize=1):
                pass
    return _read_decisions(jobs, output_dir, identity_sha)
