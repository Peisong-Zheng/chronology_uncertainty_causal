"""Compare causal recovery at four magnitudes of single-step chronology uncertainty.

Run normally for fitting, --prepare-only to prepare inputs and import matching
main fits, or --figures-only to redraw without starting any estimator.
"""

import argparse
from datetime import datetime, timezone
from importlib import import_module
import json
from pathlib import Path

# The main entry point sets numerical thread limits before importing the scientific stack.
core = import_module("02_check_causal_pipeline")

import pandas as pd

from toolbox import bivariate
from toolbox.one_step_experiments import reuse_identical_fits
from toolbox.one_step_magnitude import load_magnitude_cases, prepare_magnitude

RUN_CAUSAL = True
PREPARE_ONLY = False
N_WORKERS = core.N_WORKERS
RMS_LEVELS_YEARS = {1: 10.0, 2: core.RMS_LEVELS_YEARS[core.MAIN_LEVEL], 3: 40.0, 4: 80.0}
SCIENCE = {**core.SCIENCE, "levels": RMS_LEVELS_YEARS}
STUDY = Path(__file__).stem
DATA_DIR = core.PROCESSED / STUDY / "one_step_magnitude"
FIGURE_DIR = core.ROOT / "figures" / STUDY
NOTES_DIR = core.ROOT / "agent/figure_notes" / STUDY


def present(cases, *, save_results):
    from toolbox.one_step_magnitude_figures import render_magnitude
    from toolbox.shape_figures import _check_states

    committed = sum((DATA_DIR / "members" / f"{cid}_edges.csv").is_file() for cid in cases.case_id)
    pending = len(cases) - committed
    states = None
    if not pending:
        summaries = bivariate.summarize_results(bivariate.collect_results(cases, DATA_DIR))
        states = summaries["states"]
        _check_states(states, cases)
        if save_results:
            for name in ("edges", "states", "history_summary", "score_changes"):
                bivariate.write_table(summaries[name], DATA_DIR / f"{name}.csv")
            # Only like-for-like pairs are included; the cross-assignment contrasts live in 02_9/02_10.
            columns = ["history", "process", "level", "method", "target_rms_years", "contrast", *bivariate.OUTCOMES]
            bivariate.write_table(summaries["contrasts"].reindex(columns=columns), DATA_DIR / "contrasts.csv")
    names = render_magnitude(SCIENCE, DATA_DIR, FIGURE_DIR, NOTES_DIR, cases, states=states)
    if save_results:
        status_file = DATA_DIR / "run_status.json"
        status = json.loads(status_file.read_text(encoding="utf8")) if status_file.is_file() else {}
        status.update(state="prepared" if pending else "complete", completed_pairs=committed,
                      requested_pairs=len(cases), pending_method_cases=pending * len(bivariate.METHODS),
                      n_workers=N_WORKERS, updated_utc=datetime.now(timezone.utc).isoformat())
        if states is not None:
            status["failed_method_cases"] = int(states.failed.sum())
        bivariate.write_json(status, status_file)
    print(f"Rendered {len(names)} figures. {committed}/{len(cases)} X/Y inputs have causal fits; {pending} remain.",
          flush=True)
    return names


def main(*, prepare_only=False, figures_only=False):
    if figures_only:
        return present(load_magnitude_cases(SCIENCE, DATA_DIR), save_results=False)
    cases = prepare_magnitude(SCIENCE, DATA_DIR)
    reuse_identical_fits(cases, DATA_DIR, [core.DATA_DIR], shared_levels=[core.MAIN_LEVEL])
    if RUN_CAUSAL and not (prepare_only or PREPARE_ONLY):
        bivariate.run_cases(SCIENCE, cases, DATA_DIR, N_WORKERS)
    return present(cases, save_results=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prepare-only", action="store_true",
                      help="Prepare and verify inputs, reuse identical main fits, and draw the available figures.")
    mode.add_argument("--figures-only", action="store_true", help="Redraw from saved inputs and fits.")
    main(**vars(parser.parse_args()))
