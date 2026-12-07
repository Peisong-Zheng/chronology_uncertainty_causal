"""Read the main experiment's committed linear evidence for the 20-year panel."""

import gzip
import json
from pathlib import Path

import pandas as pd

from toolbox import bivariate
from toolbox.one_step_study import _provenance


def load_main_reference_edges(cases_a, main_config, main_dir):
    """Match the one-step arm to main 02 by actual input, seed and draw identity."""
    folder = Path(main_dir)
    required = ("parameters.json", "one_step_sources.json", "case_plan.json", "cases.csv")
    if not all((folder / name).is_file() for name in required):
        raise FileNotFoundError("Run 02_check_causal_pipeline.py to prepare and fit the main reference.")
    _provenance(main_config, folder, create=False)
    plan = json.loads((folder / "case_plan.json").read_text(encoding="utf-8"))
    register = folder / "cases.csv"
    identity = {"science": json.loads(json.dumps(main_config)), "levels": [main_config["main_level"]]}
    if plan["identity"] != identity or plan["sha256"] != bivariate.file_digest(register):
        raise ValueError("Main 02 case register or settings differ from its scientific commit.")
    main = pd.read_csv(register, float_precision="round_trip", keep_default_na=False)
    if main.case_id.duplicated().any() or len(main) != plan["n_requested"]:
        raise ValueError("Incomplete or duplicated main 02 case register.")
    keys = ["history", "level", "pair", "member"]
    reference = main.loc[main.process.eq("linear") & main.pair.isin(["accurate", "CC", "JAJA"])]
    if (set(cases_a.process) != {"linear_lag1"} or cases_a.case_id.duplicated().any()
            or cases_a.duplicated(keys).any() or reference.duplicated(keys).any()
            or set(cases_a[keys].itertuples(index=False, name=None))
            != set(reference[keys].itertuples(index=False, name=None))):
        raise ValueError("The one-step arm must contain each matching main linear run and draw exactly once.")
    reference = reference.set_index(keys, drop=False)
    tables = []
    source_dir = bivariate.relative_path(folder)
    order_fields = {"GC": ("gc_order", "selected_order"), "LKIF": ("max_lag", "max_lag")}
    for job in cases_a.to_dict("records"):
        old = reference.loc[tuple(job[k] for k in keys)].to_dict()
        for field in old.keys() - {"case_id", "process", "input_path"}:
            if old[field] != job[field]:
                raise ValueError(f"Main input differs in {field}: {job['case_id']}")
        if job["input_status"] == "ok":
            for path in (old["input_path"], job["input_path"]):
                if bivariate.file_digest(bivariate.ROOT / path) != job["input_sha256"]:
                    raise ValueError(f"File differs from its committed input hash: {path}")
        rows = bivariate.read_completed_case(old, folder)
        if rows is None:
            raise FileNotFoundError(f"Run 02_check_causal_pipeline.py to finish main case {old['case_id']}.")
        rows["fit_order"] = pd.array([pd.NA] * len(rows), dtype="Int64")
        for method, (setting, native_field) in order_fields.items():
            ok = rows.method.eq(method) & rows.status.eq("ok")
            if ok.any():
                with gzip.open(folder / "native" / f"{old['case_id']}_{method}.json.gz", "rt", encoding="utf-8") as f:
                    diagnostics = json.load(f)["diagnostics"]
                order = diagnostics[native_field]
                if (order != main_config["methods"][setting]
                        or (method == "GC" and (diagnostics["order_selection"] is not None
                                                or not rows.loc[ok, "selected_order"].eq(order).all()))):
                    raise ValueError(f"Unexpected native {method} order in main case {old['case_id']}.")
                rows.loc[ok, "fit_order"] = order
        rows["source_case_id"] = old["case_id"]
        rows["source_directory"] = source_dir
        for key, value in job.items():
            rows[key] = value
        tables.append(rows)
    return pd.concat(tables, ignore_index=True)
