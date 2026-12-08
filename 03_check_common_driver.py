"""Does a dated common driver help identify the direct X–Y relation?

Run with no arguments to prepare, fit and plot. --prepare-only writes the
fixed inputs and design figure. --figures-only verifies and reads saved fits.
"""

import argparse
from importlib import import_module
from pathlib import Path

core = import_module("02_check_causal_pipeline")  # Set Windows worker thread limits before NumPy.
from toolbox.common_driver_inputs import prepare_inputs
from toolbox.common_driver_model import plot_common_driver_networks, plot_date_assignments, plot_system_design


MODEL = dict(duration_kyr=core.SCIENCE["duration_kyr"], dt_kyr=core.SCIENCE["dt_kyr"],
             memory_z_years=500, memory_x_years=200, memory_y_years=200,
             common_gain=2, direct_gain=1, burn_in_steps=250)
ASSIGNMENTS = [("accurate", "accurate", ()), ("z_only", "C", ("z",)),
               ("xy_only", "C", ("x", "y")), ("all_three", "C", ("x", "y", "z"))]
STUDY = Path(__file__).stem
DATA = core.PROCESSED / STUDY / "one_step"
FITS = DATA / "fits"
FIGURES = core.ROOT / "figures" / STUDY
NOTES = core.ROOT / "agent" / "figure_notes" / STUDY


def main(*, prepare_only=False, figures_only=False):
    cases, _, _, records = prepare_inputs(core.SCIENCE, MODEL, ASSIGNMENTS, core.DATA_DIR, DATA)
    plot_system_design(records, MODEL, DATA, FIGURES, NOTES)
    plot_date_assignments(ASSIGNMENTS, DATA, FIGURES, NOTES,
                          bounds=(core.SCIENCE["analysis_old"], core.SCIENCE["analysis_young"]),
                          target=core.SCIENCE["levels"][core.MAIN_LEVEL])
    plot_common_driver_networks(MODEL, DATA, FIGURES, NOTES)
    if prepare_only:
        return
    from toolbox.common_driver_jobs import run_analyses
    _, outcomes = run_analyses(cases, DATA, FITS, core.SCIENCE["methods"],
                               workers=core.N_WORKERS, figures_only=figures_only)
    from toolbox.common_driver_figures import plot_main_results
    plot_main_results(outcomes, DATA, FIGURES, NOTES)


def cli(entry, doc):
    parser = argparse.ArgumentParser(description=doc)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--prepare-only", action="store_true")
    options.add_argument("--figures-only", action="store_true")
    entry(**vars(parser.parse_args()))


if __name__ == "__main__":
    cli(main, __doc__)
