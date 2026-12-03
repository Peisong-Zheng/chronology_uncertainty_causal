"""Bivariate chronology-shape experiment at one matched error magnitude.

Edit the scientific settings below, then run this file. Set RUN_CAUSAL=False
to redraw saved evidence, or PREPARE_ONLY=True to inspect dates before fitting.
The independent escalation script imports this configuration and exact results.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
for name in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"]:
    os.environ[name] = "1"
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "data/cache/matplotlib"))

import numpy as np

from toolbox.bivariate import (
    finish_run, initialize_run, load_plot_tables, prepare_cases, prepare_shared, run_cases,
)

RUN_CAUSAL = True
PREPARE_ONLY = False
N_WORKERS = 32                # Previously measured Windows setting; one thread per worker.
MAIN_LEVEL = 2
PROCESS_SEEDS = [20261009, 20261301, 20261302]  # Three independent paired history/chronology blocks.
N_AGE_MEMBERS = 10            # Within-center uncertainty members, not independent histories.
RMS_LEVELS_YEARS = {1: 10.0, 2: 20.0, 3: 40.0, 4: 80.0}

# Columns are label, X shape, Y shape. A/B change J window positions only.
SHAPE_PAIRS = [
    ("CC", "C", "C"), ("LL", "L", "L"), ("EE", "E", "E"),
    ("JAJA", "JA", "JA"), ("JBJB", "JB", "JB"),
    ("JAJB", "JA", "JB"), ("JBJA", "JB", "JA"),
    ("CJA", "C", "JA"), ("CJB", "C", "JB"),
    ("JAC", "JA", "C"), ("JBC", "JB", "C"),
]

# Per-level targets are population RMS member errors relative to truth, after
# order/coverage conditioning. They are NOT per-layer peak proposal SDs.
SCIENCE = {
    "revision": "matched_chronology_shapes_v1", "main_level": MAIN_LEVEL,
    "process_seeds": PROCESS_SEEDS, "process_forms": ["linear", "nonlinear", "independent"],
    "n_members": N_AGE_MEMBERS, "levels": RMS_LEVELS_YEARS, "pairs": SHAPE_PAIRS,
    "duration_kyr": 30.0, "dt_kyr": 0.020, "analysis_old": 29.0, "analysis_young": 1.0,
    "true_lag_kyr": 0.020, "memory_x_years": 500.0, "memory_y_years": 200.0,
    "coupling_gain": 4.0, "background_x": float(1 / np.sqrt(1 - 0.95 ** 2)),
    "background_y": float(1 / np.sqrt(1 - 0.8 ** 2)), "burn_in_steps": 125,
    "measurement_noise": 0.0, "sampling": "all_native_20_year_observations",
    "age_corr_kyr": 0.5, "exp_shape": 2.0,
    "j_width_kyr": 2.8, "j_a_fractions": [0.15, 0.45, 0.75],
    "j_b_fractions": [0.25, 0.55, 0.85],
    "chronology_seed": 20261123, "max_chronology_draws": 20000,
    "calibration_seed": 20261124, "calibration_centers": 256, "calibration_members": 4,
    "validation_seed": 20261125, "validation_centers": 256, "validation_members": 4,
    "calibration_fit_tolerance": 0.01, "calibration_tolerance": 0.05,
    "calibration_max_iterations": 6, "method_seed_offset": 300,
    "methods": {
        "max_lag": 5, "alpha": 0.05, "gpdc_null_samples": 10000,
        "gc_order": 1, "ccm_e": 3, "ccm_tau": -1, "ccm_exclusion_radius": 10,
        "ccm_library_size": 300, "ccm_samples": 10, "ccm_surrogates": 100,
        "ccm_lag_steps": list(range(-15, 16)), "ccm_lag_libraries": 100,
        "ccm_sign_threshold": 0.90,
    },
}

DATA_DIR = ROOT / "data/processed/02_check_causal_pipeline/matched_shapes"
FIGURE_DIR = ROOT / "figures/02_check_causal_pipeline"


def main():
    initialize_run(SCIENCE, DATA_DIR, [MAIN_LEVEL])
    prepare_shared(SCIENCE, DATA_DIR)
    cases = prepare_cases(SCIENCE, DATA_DIR, DATA_DIR, [MAIN_LEVEL])
    print(f"Main level {MAIN_LEVEL}: {len(cases)} inputs; target member RMS {RMS_LEVELS_YEARS[MAIN_LEVEL]:g} years.", flush=True)
    if PREPARE_ONLY:
        from toolbox.shape_figures import plot_chronology_checks
        tables = load_plot_tables(SCIENCE, DATA_DIR, DATA_DIR, cases)
        plot_chronology_checks(tables, data_dir=DATA_DIR, output_dir=FIGURE_DIR)
        print("Chronology preparation complete; no causal fits requested.", flush=True)
        return
    if RUN_CAUSAL:
        run_cases(SCIENCE, cases, DATA_DIR, N_WORKERS)
    finish_run(SCIENCE, DATA_DIR, DATA_DIR, FIGURE_DIR, cases)


if __name__ == "__main__":
    main()
