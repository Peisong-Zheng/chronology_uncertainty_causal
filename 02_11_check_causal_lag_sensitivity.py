"""Compare 20- and 40-year X-to-Y delays on the same 20-year observation grid.

The linear systems share X, process innovations, initial conditions and dating
draws. Each delay has its own accurate-date baseline. Both have a C/C and a
JA/JA comparison at the main study's 20-year per-record RMS error target.
Figure 01 reads the original decisions from main 02 for the 20-year panel.
For the 40-year panel, GC and LKIF include two lagged steps of each record.
PCMCI+ and CCM-LS use the main settings. The original common-order pilot is
retained as a separate comparison.

Run normally to prepare, fit and plot. Use --prepare-only to inspect the inputs
or --figures-only to redraw saved evidence. An interrupted fit resumes by case.
"""

import argparse
import gzip
from importlib import import_module
import json
from pathlib import Path

# Use the main experiment's thread limits before importing numerical libraries.
core = import_module("02_check_causal_pipeline")
import pandas as pd
from toolbox import bivariate
from toolbox.lag_sensitivity import prepare_lag_cases
from toolbox.lag_sensitivity_lkif import load_lag_lkif_edges
from toolbox.lag_sensitivity_main import load_main_reference_edges


TRUE_LAG_STEPS = [1, 2]
GC_ORDER = 2
LONG_DELAY_LKIF_ORDER = 2
SHAPE_PAIRS = [("CC", "C", "C"), ("JAJA", "JA", "JA")]
# The inherited true_lag_kyr identifies the original 02 reference. The paired
# generator uses true_lag_steps to select the delay for each simulated arm.
SCIENCE = {
    **core.SCIENCE,
    "revision": "paired_linear_lags_v1",
    "true_lag_steps": TRUE_LAG_STEPS,
    "process_forms": [f"linear_lag{lag}" for lag in TRUE_LAG_STEPS],
    "pairs": SHAPE_PAIRS,
    "methods": {**core.SCIENCE["methods"], "gc_order": GC_ORDER},
}
STUDY = Path(__file__).stem
DATA_DIR = core.PROCESSED / STUDY / "paired_lags"
FIGURE_DIR = core.ROOT / "figures" / STUDY
NOTES_DIR = core.ROOT / "agent" / "figure_notes" / STUDY
METHOD_ORDERS = {
    "linear_lag1": {"GC": core.SCIENCE["methods"]["gc_order"], "LKIF": core.SCIENCE["methods"]["max_lag"]},
    "linear_lag2": {"GC": GC_ORDER, "LKIF": LONG_DELAY_LKIF_ORDER},
}


def check_gc_fits(edges):
    """Confirm the actual fitted order and joint test in every successful GC fit."""
    for cid, rows in edges.loc[edges.method.eq("GC") & edges.status.eq("ok")].groupby("case_id"):
        with gzip.open(DATA_DIR / "native" / f"{cid}_GC.json.gz", "rt", encoding="utf-8") as handle:
            diagnostics = json.load(handle)["diagnostics"]
        if (diagnostics["order_selection"] is not None or diagnostics["selected_order"] != GC_ORDER
                or not rows.selected_order.eq(GC_ORDER).all()
                or any(diagnostics["fits"][direction]["df_num"] != GC_ORDER
                       for direction in ("x_to_y", "y_to_x"))):
            raise ValueError(f"Expected the fixed joint GC({GC_ORDER}) test in both directions: {cid}")


def recovery_states(cases, *, fit_missing):
    """Assemble the plotted decisions without altering either original pilot's evidence."""
    short = cases.loc[cases.process.eq("linear_lag1")]
    long = cases.loc[cases.process.eq("linear_lag2")]
    main_edges = load_main_reference_edges(short, core.SCIENCE, core.DATA_DIR)
    if not all((DATA_DIR / "members" / f"{cid}_edges.csv").is_file() for cid in long.case_id):
        if not fit_missing:
            raise FileNotFoundError("The 40-year fits are incomplete. Run this script to resume them.")
        # The native batch also retains the five-lag LKIF control. Only the long arm enters the pool.
        bivariate.run_cases(SCIENCE, long, DATA_DIR, core.N_WORKERS)
    existing = bivariate.collect_results(long, DATA_DIR)
    check_gc_fits(existing)
    longer = existing.loc[existing.method.ne("LKIF")].copy()
    longer["fit_order"] = longer.selected_order.where(longer.method.eq("GC")).astype("Int64")
    longer["source_directory"] = bivariate.relative_path(DATA_DIR)
    longer["source_case_id"] = longer.case_id

    order = METHOD_ORDERS["linear_lag2"]["LKIF"]
    adjusted = load_lag_lkif_edges(long, DATA_DIR, max_lag=order,
                                   alpha=SCIENCE["methods"]["alpha"], fit_missing=fit_missing)
    adjusted["fit_order"] = order
    adjusted["source_directory"] = bivariate.relative_path(DATA_DIR / f"lkif_order{order}")
    adjusted["source_case_id"] = adjusted.case_id
    edges = pd.concat([main_edges, longer, adjusted], ignore_index=True)
    states = bivariate.summarize_results(edges)["states"]
    keys = ["case_id", "method"]
    source = edges[keys + ["source_case_id", "source_directory", "input_sha256", "fit_order"]].drop_duplicates()
    return states.merge(source, on=keys, how="left", validate="one_to_one")


def update_recovery(cases, *, fit_missing):
    from toolbox.lag_sensitivity_figures import render_lag_recovery

    states = recovery_states(cases, fit_missing=fit_missing)
    stem = render_lag_recovery(SCIENCE, DATA_DIR, FIGURE_DIR, NOTES_DIR, cases,
                               states=states, method_orders=METHOD_ORDERS)
    bivariate.write_table(states, NOTES_DIR / "recovery_by_case_and_source.csv")
    print(f"{stem}: {len(states)} method decisions, {int(states.failed.sum())} failed.", flush=True)


def main(*, prepare_only=False, figures_only=False):
    from toolbox.lag_sensitivity_figures import render_lag_sensitivity

    cases = prepare_lag_cases(SCIENCE, DATA_DIR, core.SCIENCE, core.DATA_DIR, read_only=figures_only)
    render_lag_sensitivity(SCIENCE, DATA_DIR, FIGURE_DIR, NOTES_DIR, cases)
    if not prepare_only:
        update_recovery(cases, fit_missing=not figures_only)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prepare-only", action="store_true", help="Prepare paired inputs without fitting.")
    mode.add_argument("--figures-only", action="store_true", help="Redraw from prepared inputs and saved fits.")
    main(**vars(parser.parse_args()))
