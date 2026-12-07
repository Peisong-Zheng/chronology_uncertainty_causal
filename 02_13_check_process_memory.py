"""Does long process memory explain the high CCM-LS recovery in main 02?

Shorten the memory of the driver X, the response Y, or both. Each branch uses
100%, 60%, 40%, 20% and 10% of the original memory for the variable(s) changed.
The 500/200-year reference is fitted once and shown in all three comparisons.
Every setting includes accurate dates and two one-step re-datings (C/C, JA/JA)
on the same underlying signal. Examine raw CCM skill and the two directional
lag decisions alongside exact recovery of the known graph.
Figure 02 compares all runs. Figure 03 shows the run 2 recovery curves with
pointwise intervals for repeated re-dating at each Y memory.

Run normally to prepare, fit and plot. Use --prepare-only to generate inputs
or --figures-only to render from committed evidence.
"""

import argparse
from importlib import import_module
from pathlib import Path

core = import_module("02_check_causal_pipeline")  # Set the numerical thread limits first.
from toolbox import bivariate
from toolbox.process_memory_sweep import collect_sweep, fit_sweep, prepare_sweep


# Entries give the X and Y e-folding times in years. Names short_x and short_y
# identify the two matching endpoint fits from the original three-setting pilot.
MEMORY_YEARS = {
    "reference": (500, 200),
    "x_300": (300, 200), "x_200": (200, 200), "short_x": (100, 200), "x_50": (50, 200),
    "y_120": (500, 120), "y_80": (500, 80), "short_y": (500, 40), "y_20": (500, 20),
    "both_300_120": (300, 120), "both_200_80": (200, 80),
    "both_100_40": (100, 40), "both_50_20": (50, 20),
}
SHAPE_PAIRS = [("CC", "C", "C"), ("JAJA", "JA", "JA")]
STUDY = Path(__file__).stem
DATA_DIR = core.PROCESSED / STUDY / "ccm_memory_sweep"
PILOT_DIR = core.PROCESSED / STUDY / "one_step"
FIGURE_DIR = core.ROOT / "figures" / STUDY
NOTES_DIR = core.ROOT / "agent" / "figure_notes" / STUDY


def main(*, prepare_only=False, figures_only=False):
    register, _ = prepare_sweep(core.SCIENCE, MEMORY_YEARS, SHAPE_PAIRS,
                                     core.DATA_DIR, PILOT_DIR, DATA_DIR, read_only=figures_only)
    print(f"Prepared {len(register)} CCM inputs across {len(MEMORY_YEARS)} memory settings.", flush=True)
    if prepare_only:
        return
    settings = core.SCIENCE["methods"]
    if not figures_only:
        fit_sweep(register, settings, DATA_DIR, workers=core.N_WORKERS)
    edges = collect_sweep(register, settings)
    keys = ["memory", "case_id", "source", "target"]
    if len(edges) != 2 * len(register) or edges.duplicated(keys).any() or edges.status.eq("pending").any():
        raise ValueError("Each requested input needs a committed decision for both CCM directions.")
    bivariate.write_table(edges, DATA_DIR / "ccm_case_evidence.csv")
    from toolbox.process_memory_sweep_figures import plot_memory_sweep
    plot_memory_sweep(edges, DATA_DIR, FIGURE_DIR, NOTES_DIR,
                      reference=MEMORY_YEARS["reference"], sign_threshold=settings["ccm_sign_threshold"])
    failed = edges.status.ne("ok") | edges.edge_detected.isna()
    n_failed = len(edges.loc[failed, ["memory", "case_id"]].drop_duplicates())
    bivariate.write_json({"state": "complete", "requested_ccm_fits": len(register),
                          "committed_directional_rows": len(edges), "failed_ccm_fits": n_failed,
                          "pending_ccm_fits": 0}, DATA_DIR / "summary_status.json")
    print(f"Saved {len(edges)} directional decisions, {n_failed} failed input fits.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--prepare-only", action="store_true")
    options.add_argument("--figures-only", action="store_true")
    main(**vars(parser.parse_args()))
