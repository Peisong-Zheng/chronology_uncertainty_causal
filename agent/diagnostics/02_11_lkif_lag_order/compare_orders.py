"""Refit LKIF at common orders 2 through 5 on the committed 02_11 inputs."""

import gzip
from importlib import import_module
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
study = import_module("02_11_check_causal_lag_sensitivity")

import numpy as np
import pandas as pd
from toolbox import bivariate
from toolbox.causal import run_lkif
from toolbox.lag_sensitivity_main import load_main_reference_edges


def main():
    cases = study.prepare_lag_cases(study.SCIENCE, study.DATA_DIR, study.core.SCIENCE,
                                    study.core.DATA_DIR, read_only=True)
    steps = dict(zip(study.SCIENCE["process_forms"], study.TRUE_LAG_STEPS, strict=True))
    # The 20-year reference is shared with main 02 even on a fresh preparation.
    reference = load_main_reference_edges(cases.loc[cases.process.eq("linear_lag1")],
                                          study.core.SCIENCE, study.core.DATA_DIR)
    main_ids = reference[["case_id", "source_case_id"]].drop_duplicates().set_index("case_id").source_case_id
    original_order = study.SCIENCE["methods"]["max_lag"]
    orders = range(max(steps.values()), original_order + 1)
    decisions = []
    for case in cases.itertuples():
        if case.input_status != "ok":
            raise ValueError(f"The diagnostic requires the committed usable inputs: {case.case_id}")
        series = pd.read_csv(ROOT / case.input_path, float_precision="round_trip")
        native_dir, source_id = ((study.core.DATA_DIR, main_ids.at[case.case_id]) if steps[case.process] == 1
                                 else (study.DATA_DIR, case.case_id))
        with gzip.open(native_dir / "native" / f"{source_id}_LKIF.json.gz", "rt", encoding="utf-8") as f:
            native = json.load(f)
        for order in orders:
            fit = run_lkif(series, max_lag=order, np_step=1, alpha=study.SCIENCE["methods"]["alpha"])
            edges = fit["edges"].set_index("source")
            if not edges.status.eq("ok").all():
                raise ValueError(f"Unusable LKIF output for order {order}: {case.case_id}")
            if order == original_order:
                for name in ("nIF", "p", "p_holm"):
                    np.testing.assert_allclose(fit["raw"][name], native["raw"][name]["values"],
                                               rtol=1e-10, atol=1e-12)
                assert edges.loc[["x", "y"], "edge_detected"].tolist() == native["edges"]["data"]["edge_detected"]["values"]
            forward = bool(edges.at["x", "edge_detected"])
            reverse = bool(edges.at["y", "edge_detected"])
            step = steps[case.process]
            decisions.append({
                "case_id": case.case_id, "history": case.history, "member": case.member, "pair": case.pair,
                "true_lag_years": 1000 * study.SCIENCE["dt_kyr"] * step, "max_lag": order,
                "x_to_y": forward, "y_to_x": reverse, "exact": forward and not reverse,
                "forward_p_true_lag": fit["raw"]["p"][1, 0, step-1],
                "forward_holm_p_true_lag": fit["raw"]["p_holm"][1, 0, step-1],
                "forward_min_holm_p": edges.at["x", "p_value"],
                "reverse_min_holm_p": edges.at["y", "p_value"],
            })
    table = pd.DataFrame(decisions)
    counts = table.groupby(["pair", "true_lag_years", "max_lag"], as_index=False).agg(
        n_requested=("case_id", "size"), n_forward=("x_to_y", "sum"),
        n_reverse=("y_to_x", "sum"), n_exact=("exact", "sum"))
    bivariate.write_table(table, HERE / "decisions.csv")
    bivariate.write_table(counts, HERE / "recovery_by_order.csv")


if __name__ == "__main__":
    main()
