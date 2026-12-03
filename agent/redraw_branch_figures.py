"""Redraw the fifteen memory/common-driver figures from committed data only."""

from pathlib import Path
import importlib
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLBACKEND", "Agg")

import pandas as pd


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def load_analysis(name):
    analysis = importlib.import_module(name)

    def forbidden(*args, **kwargs):
        raise RuntimeError("Scientific fitting, generation and result writes are disabled during redraw.")

    for symbol in ["main", "run_case", "prepare_inputs", "write_table", "write_json",
                   "run_pcmciplus", "run_lkif", "run_ccm", "run_granger",
                   "generate_process", "draw_age_ensemble", "simulate_observations"]:
        if hasattr(analysis, symbol):
            setattr(analysis, symbol, forbidden)
    return analysis


def main():
    memory = load_analysis("02_8_check_memory_sensitivity")
    data = memory.DATA_DIR
    tables = {name: read(data / f"{name}.csv") for name in
              ["scenario_summary", "ccm_lag_summary", "paired_score_changes"]}
    memory.plot_results(tables, read(data / "process_diagnostics.csv"),
                        output_dir=memory.FIGURE_DIR, data_dir=data)
    print("Redrew four memory-sensitivity figures.", flush=True)

    for name in ["03_check_common_driver", "03_1_check_process_chronology_cross",
                 "03_2_check_driver_error_models"]:
        analysis = load_analysis(name)
        data = analysis.DATA_DIR
        analysis.plot_results(read(data / "member_results.csv"),
                              read(data / "cases.csv").to_dict("records"),
                              read(data / "process_diagnostics.csv"),
                              read(data / "clock_diagnostics.csv"),
                              data, analysis.FIGURE_DIR)
        print(f"Redrew saved figures: {name}", flush=True)


if __name__ == "__main__":
    main()
