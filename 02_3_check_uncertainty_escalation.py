"""The same 11 bivariate shape conditions across matched uncertainty magnitudes.

Run the main 02 experiment first. Its accurate and main-level results are
copied exactly; only the other levels need causal fits. Shared dates and all
method settings have one source in 02_check_causal_pipeline.py.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
for name in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"]:
    os.environ[name] = "1"
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "data/cache/matplotlib"))

import importlib.util

from toolbox.bivariate import (
    finish_run, import_completed, initialize_run, load_plot_tables, prepare_cases,
    prepare_shared, run_cases,
)

RUN_CAUSAL = True
PREPARE_ONLY = False
N_WORKERS = 32
LEVELS = [1, 2, 3, 4]         # Same geometry and pairing at every magnitude.

spec = importlib.util.spec_from_file_location("shape_main_settings", ROOT / "02_check_causal_pipeline.py")
main_study = importlib.util.module_from_spec(spec)
spec.loader.exec_module(main_study)
SCIENCE = main_study.SCIENCE
SHARED_DIR = main_study.DATA_DIR
DATA_DIR = ROOT / "data/processed/02_3_check_uncertainty_escalation/matched_shapes"
FIGURE_DIR = ROOT / "figures/02_3_check_uncertainty_escalation"


def main():
    initialize_run(SCIENCE, DATA_DIR, LEVELS)
    prepare_shared(SCIENCE, SHARED_DIR)
    cases = prepare_cases(SCIENCE, SHARED_DIR, DATA_DIR, LEVELS, reference_dir=SHARED_DIR)
    print(f"Escalation: {len(cases)} inputs across {LEVELS}; baseline and level {SCIENCE['main_level']} reused.", flush=True)
    if PREPARE_ONLY:
        from toolbox.shape_figures import plot_chronology_checks
        tables = load_plot_tables(SCIENCE, SHARED_DIR, DATA_DIR, cases)
        plot_chronology_checks(tables, data_dir=DATA_DIR, output_dir=FIGURE_DIR)
        print("Escalation inputs prepared; no causal fits requested.", flush=True)
        return
    import_completed(cases, SHARED_DIR, DATA_DIR)
    if RUN_CAUSAL:
        run_cases(SCIENCE, cases, DATA_DIR, N_WORKERS)
    finish_run(SCIENCE, SHARED_DIR, DATA_DIR, FIGURE_DIR, cases, escalation=True)


if __name__ == "__main__":
    main()
