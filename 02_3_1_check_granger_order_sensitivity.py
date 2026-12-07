"""Explain the Granger curves in 02_3 and compare one and two predictive lags.

The order-one reference comes from the completed magnitude study. Order two
uses the same observations, age draws, analysis grid and nominal F-test level.
Run this script to fit or resume. Use --figures-only to read committed fits.
"""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent
STUDY = Path(__file__).stem
SOURCE_DIR = ROOT / "data/processed/02_3_check_uncertainty_escalation/one_step_magnitude"
DATA_DIR = ROOT / "data/processed" / STUDY
FIGURE_DIR = ROOT / "figures" / STUDY
NOTES_DIR = ROOT / "agent/figure_notes" / STUDY
N_WORKERS = 32
ORDERS = (1, 2)  # Compare 20 years with the joint 20- and 40-year history.

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "data/cache/matplotlib"))


def check_pairing(register, reference, second):
    import pandas as pd

    keys = ["history", "process", "level", "pair", "member", "target_rms_years", "input_sha256"]
    expected = register.set_index("case_id", verify_integrity=True)[keys].sort_index()
    for order, table in zip(ORDERS, (reference, second)):
        actual = table.set_index("case_id", verify_integrity=True).sort_index()
        pd.testing.assert_frame_equal(expected, actual[keys], check_dtype=False)
        if not table.order.eq(order).all():
            raise ValueError(f"Expected fixed-order GC({order}) for every input.")
        usable = table.usable_x_to_y & table.usable_y_to_x & ~table.failed & ~table.unresolved
        exact = usable & (table.x_to_y == table.process.ne("independent")) & ~table.y_to_x
        if not exact.eq(table.correct_graph).all():
            raise ValueError(f"The published exact-recovery definition failed for GC({order}).")


def save_summaries(both, alpha):
    from toolbox.bivariate import write_table

    both = both.assign(
        shape=both.pair.replace({"JAJA": "J", "JBJB": "J", "CC": "C", "LL": "L", "EE": "E"}),
        whiteness_available=both.whiteness_p.notna(),
        whiteness_rejected=both.whiteness_p.lt(alpha),
        any_arrow=both.x_to_y | both.y_to_x,
    )
    counts = dict(
        requested=("case_id", "size"), exact=("correct_graph", "sum"),
        x_to_y=("x_to_y", "sum"), y_to_x=("y_to_x", "sum"), any_arrow=("any_arrow", "sum"),
        usable_x_to_y=("usable_x_to_y", "sum"), usable_y_to_x=("usable_y_to_x", "sum"),
        failed=("failed", "sum"), unresolved=("unresolved", "sum"),
        whiteness_available=("whiteness_available", "sum"), whiteness_rejected=("whiteness_rejected", "sum"),
        median_score_x_to_y=("score_x_to_y", "median"), median_score_y_to_x=("score_y_to_x", "median"),
    )
    keys = ["process", "target_rms_years"]
    write_table(both.groupby(keys + ["shape", "order"]).agg(**counts).reset_index(),
                NOTES_DIR / "counts_by_shape_and_order.csv")
    write_table(both.groupby(keys + ["pair", "history", "order"]).agg(**counts).reset_index(),
                NOTES_DIR / "counts_by_run_pair_and_order.csv")
    paired = both.pivot(index=[*keys, "shape", "case_id"], columns="order", values="correct_graph")
    changes = paired.assign(both_exact=paired[1] & paired[2], only_gc1=paired[1] & ~paired[2],
                            only_gc2=~paired[1] & paired[2], neither_exact=~paired[1] & ~paired[2])
    switches = changes.groupby(level=[*keys, "shape"])[["both_exact", "only_gc1", "only_gc2", "neither_exact"]].sum()
    write_table(switches.reset_index(), NOTES_DIR / "paired_exact_recovery_counts.csv")


def main(*, figures_only=False):
    import pandas as pd
    from toolbox.bivariate import file_digest, relative_path, write_json, write_table
    from toolbox.granger_order_reference import read_reference
    from toolbox.granger_order_fits import fit_second_order, read_second_order
    from toolbox.granger_order_figures import plot_order_sensitivity

    print("Reading the committed GC(1) evidence and checking the 02_3 input register.", flush=True)
    cases, reference, science = read_reference(SOURCE_DIR)
    alpha = science["methods"]["alpha"]
    if science["methods"]["gc_order"] != ORDERS[0]:
        raise ValueError("The reference settings must specify GC(1).")
    receipt = {"source_directory": relative_path(SOURCE_DIR), "source_sha256": {
        name: file_digest(SOURCE_DIR / name)
        for name in ("parameters.json", "case_plan.json", "cases.csv", "edges.csv", "states.csv")},
        "orders": list(ORDERS), "alpha": alpha, "grid_step_years": 1000 * science["dt_kyr"],
        "requested_inputs": len(cases)}
    receipt_path = DATA_DIR / "source_receipt.json"
    if receipt_path.exists():
        if json.loads(receipt_path.read_text(encoding="utf-8")) != receipt:
            raise ValueError("02_3 inputs or results differ from the source of this sensitivity run.")
    elif figures_only:
        raise FileNotFoundError("Run this script once to create the paired GC fits before redrawing.")
    else:
        write_json(receipt, receipt_path)
    if figures_only:
        second = read_second_order(cases, DATA_DIR, alpha)
    else:
        second = fit_second_order(cases, SOURCE_DIR, DATA_DIR, N_WORKERS, alpha)
    check_pairing(cases, reference, second)
    both = pd.concat([reference, second], ignore_index=True)
    both.attrs["alpha"] = alpha
    both.attrs["n_grid"] = 1 + round((science["analysis_old"] - science["analysis_young"]) / science["dt_kyr"])
    if not figures_only:
        write_table(both, DATA_DIR / "case_decisions.csv")
    save_summaries(both, alpha)
    names = plot_order_sensitivity(both, output_dir=FIGURE_DIR, notes_dir=NOTES_DIR, data_dir=DATA_DIR)
    write_json(dict.fromkeys(names, "complete"), NOTES_DIR / "figure_status.json")
    if not figures_only:
        write_json({"state": "complete", "requested_inputs": len(cases), "reference_cases": len(reference),
                    "second_order_cases": len(second), "failed_order_one": int(reference.failed.sum()),
                    "failed_order_two": int(second.failed.sum()), "workers": N_WORKERS,
                    "updated_utc": datetime.now(timezone.utc).isoformat()}, DATA_DIR / "run_status.json")
    print(f"{len(names)} figures, {len(cases)} matched inputs and {len(both)} Granger decisions.", flush=True)
    return names


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures-only", action="store_true", help="Redraw without fitting a model.")
    main(**vars(parser.parse_args()))
