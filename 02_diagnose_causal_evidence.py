"""Explain the main shape comparison using its saved causal fits.

Compare PCMCI+ recovery across runs, measure how re-dating shifts evidence for
each arrow, and inspect which CCM detections survive the lag check and why.
"""

import argparse
from importlib import import_module
from pathlib import Path

core = import_module("02_check_causal_pipeline")
from toolbox import bivariate
from toolbox.one_step_figures import plot_one_step
from toolbox.one_step_study import _provenance

STUDY = Path(__file__).stem
FIGURE_DIR = core.ROOT / "figures" / STUDY
NOTES_DIR = core.ROOT / "agent/figure_notes" / STUDY


def main():
    folder = core.DATA_DIR
    if not all((folder / name).is_file() for name in ("case_plan.json", "cases.csv")):
        raise SystemExit("Run 02_check_causal_pipeline.py first to prepare the main comparison.")
    _provenance(core.SCIENCE, folder)
    cases = bivariate.prepare_cases(core.SCIENCE, folder, folder, [core.MAIN_LEVEL])
    tables = {"cases": cases}
    if all((folder / "members" / f"{cid}_edges.csv").is_file() for cid in cases.case_id):
        tables.update(bivariate.summarize_results(bivariate.collect_results(cases, folder)))
    names = plot_one_step(tables, study="diagnostics", data_dir=folder, output_dir=FIGURE_DIR,
                          main_level=core.MAIN_LEVEL, metadata_dir=NOTES_DIR)
    print(f"Rendered {len(names)} diagnostics from the main comparison.", flush=True)
    return names


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures-only", action="store_true", help="Redraw saved evidence (the default).")
    parser.parse_args()
    main()
