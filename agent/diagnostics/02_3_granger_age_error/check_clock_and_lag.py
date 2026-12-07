"""Post hoc Granger checks for the C/C curves in magnitude Figures 04 and 05."""

from pathlib import Path
import json
import os
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd

from toolbox.causal import resample_pair, run_granger


def fit(series, order, alpha, case, design, shift_years=None):
    result = run_granger(series, max_lag=order, alpha=alpha)
    edges = result["edges"].set_index("source")
    if not edges.status.eq("ok").all():
        raise ValueError(f"Unusable GC fit for {case.case_id} ({design}, order {order}).")
    return dict(case_id=case.case_id, process=case.process, run=case.history + 1,
                draw=case.member + 1 if case.level else None, target_rms_years=case.target_rms_years,
                design=design, rigid_shift_years=shift_years, order=order,
                forward=edges.at["x", "edge_detected"], reverse=edges.at["y", "edge_detected"],
                forward_score=edges.at["x", "score"], reverse_score=edges.at["y", "score"],
                forward_p=edges.at["x", "p_value"], reverse_p=edges.at["y", "p_value"],
                whiteness_p=result["diagnostics"]["residual_whiteness_p"])


def main():
    data = ROOT / "data/processed/02_3_check_uncertainty_escalation/one_step_magnitude"
    science = json.loads((data / "parameters.json").read_text(encoding="utf-8"))["science"]
    alpha = science["methods"]["alpha"]
    grid_step = 1000 * science["dt_kyr"]
    cases = pd.read_csv(data / "cases.csv").query("pair in ['CC','accurate'] and process != 'independent'")
    packages = pd.read_csv(data / "chronology_packages.csv")
    dates = {}
    for row in packages[packages["shape"].eq("C")].itertuples():
        with np.load(data / row.package_path, allow_pickle=False) as file:
            dates[row.history, row.level, row.record] = file["ages"]
    rows = []
    for (history, process), block in cases.groupby(["history", "process"]):
        signal = pd.read_csv(data / "generated" / f"h{history}_{process}.csv", float_precision="round_trip")
        age = signal.age.to_numpy()
        grid = age[(age >= science["analysis_young"] - 1e-10) & (age <= science["analysis_old"] + 1e-10)]
        for case in block.itertuples():
            if case.input_status != "ok":
                raise ValueError(f"Missing prepared input {case.case_id}.")
            saved = pd.read_csv(ROOT / case.input_path, float_precision="round_trip")
            for order in (1, 2):
                rows.append(fit(saved, order, alpha, case, "original_dates"))
            if case.level == 0:
                # Equal rigid displacements preserve the X/Y age difference exactly.
                for shift in (0, grid_step / 4, grid_step / 2, grid_step):
                    clock = age + shift / 1000
                    series = resample_pair(clock, signal.x, clock, signal.y, age_grid=grid)["series"]
                    rows.append(fit(series, 1, alpha, case, "shared_rigid_shift", shift))
                continue
            for record in ("x", "y"):
                clock = dates[history, case.level, record][case.member]
                series = resample_pair(clock, signal.x, clock, signal.y, age_grid=grid)["series"]
                np.testing.assert_array_equal(series[record], saved[record])
                rows.append(fit(series, 1, alpha, case, f"both_use_{record}_dates"))
    checks = pd.DataFrame(rows)
    original = checks.query("design == 'original_dates' and order == 1").set_index("case_id")
    edges = pd.read_csv(data / "edges.csv", float_precision="round_trip").query("method == 'GC'")
    for source, direction in (("x", "forward"), ("y", "reverse")):
        saved = edges[edges.source.eq(source)].set_index("case_id").loc[original.index]
        np.testing.assert_array_equal(original[direction], saved.edge_detected)
        np.testing.assert_allclose(original[direction + "_p"], saved.p_value, atol=1e-10, rtol=1e-7)
        np.testing.assert_allclose(original[direction + "_score"], saved.score, atol=1e-12)
    checks.to_csv(HERE / "clock_and_lag_checks.csv", index=False)
    print(checks.groupby(["process", "design", "order", "target_rms_years", "rigid_shift_years"],
                         dropna=False).reverse.agg(["sum", "count"]).to_string())


if __name__ == "__main__":
    main()
