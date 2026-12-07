"""Compare four shapes of uncertainty when X and Y have the same shape and placement.

Figure 00 shows the simulated equations and their known responses. Figures
01–06 show the chronology design and inputs. Figure 07 reports exact recovery.
Figure 08 traces a simulated X/Y pair through repeated dating and causal analysis.
Figure 09 shows the changing innovations across simulation runs. Figure 10 follows
independent X and Y date draws within one fixed run under linear age uncertainty.
Run this file to fit the main experiment. --prepare-only prepares and plots
the inputs. --figures-only redraws the available evidence from disk.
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

from toolbox.one_step_experiments import run_cli, run_study

RUN_CAUSAL = True
PREPARE_ONLY = False
N_WORKERS = 32                # Previously measured Windows setting; one thread per worker.
MAIN_LEVEL = 2
PROCESS_SEEDS = [20261009, 20261301, 20261302]
N_AGE_MEMBERS = 10            # Independent chronology draws for each fixed history and record.
RMS_LEVELS_YEARS = {MAIN_LEVEL: 20.0}

# Columns are label, X shape, Y shape. A/B change J window positions only.
SHAPE_PAIRS = [
    ("CC", "C", "C"), ("LL", "L", "L"), ("EE", "E", "E"),
    ("JAJA", "JA", "JA"), ("JBJB", "JB", "JB"),
]

# Calibrate RMS across the analysis interval and across accepted direct draws.
SCIENCE = {
    "revision": "one_step_shapes_v2", "main_level": MAIN_LEVEL,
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
    "calibration_seed": 20261124, "calibration_draws": 1024,
    "calibration_fit_tolerance": 0.01,
    "calibration_max_iterations": 6, "method_seed_offset": 300,
    "methods": {
        "max_lag": 5, "alpha": 0.05, "gpdc_null_samples": 10000,
        "gc_order": 1, "ccm_e": 3, "ccm_tau": -1, "ccm_exclusion_radius": 10,
        "ccm_library_size": 300, "ccm_samples": 10, "ccm_surrogates": 100,
        "ccm_lag_steps": list(range(-15, 16)), "ccm_lag_libraries": 100,
        "ccm_sign_threshold": 0.90,
    },
}

PROCESSED = ROOT / "data/processed"
DATA_DIR = PROCESSED / "02_check_causal_pipeline/shape_comparison"
FIGURE_DIR = ROOT / "figures/02_check_causal_pipeline"
NOTES_DIR = ROOT / "agent/figure_notes/02_check_causal_pipeline"
# Optional evidence sources. Each study also runs directly on a fresh checkout.
FIT_SOURCES = [PROCESSED / "02_check_causal_pipeline/one_step_shapes_v2", DATA_DIR,
               PROCESSED / "02_9_check_jitter_overlap/one_step",
               PROCESSED / "02_10_check_jitter_assignment/one_step"]


def main(prepare_only=False):
    return run_study(SCIENCE, DATA_DIR, FIGURE_DIR, NOTES_DIR, N_WORKERS,
                     sources=FIT_SOURCES, prepare_only=prepare_only or PREPARE_ONLY, fit=RUN_CAUSAL)


if __name__ == "__main__":
    run_cli(__doc__, main, SCIENCE, DATA_DIR, FIGURE_DIR, NOTES_DIR)
