"""Decompose the signed one-lag Y-to-X association by relative dating offset.

Use the saved accurate and C/C inputs in the two coupled 02_3 systems. At each
previous grid time, linearly interpolate the true ages on each assigned age
axis. This gives the same effective true ages as the interpolation weights
used for the corresponding X and Y observations. A positive difference
(true age of X minus true age of Y) means Y sampled a later physical time.

Within each input, regress X[t] and Y[t-1] separately on an intercept and
X[t-1]. The time-wise product of the two residuals, divided by their RMS
product, averages to the signed reverse partial correlation. Each group's
contribution is its sum of products divided by the total number of time
pairs in that input. Contributions add to the complete-input correlation.
Empty groups contribute zero. Group means weight each complete input equally.
The three groups are descriptive partitions of a single fit.
"""

from functools import lru_cache
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f


ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "data/processed/02_3_check_uncertainty_escalation/one_step_magnitude"
OUTPUT = Path(__file__).with_name("reverse_contributions.csv")


def main():
    read_options = {"float_precision": "round_trip"}
    cases = pd.read_csv(DATA / "cases.csv", **read_options)
    cases = cases.loc[cases.process.isin(["linear", "nonlinear"]) & cases.pair.isin(["accurate", "CC"])]
    edges = pd.read_csv(DATA / "edges.csv", **read_options)
    reverse = edges.loc[edges.method.eq("GC") & edges.source.eq("y") & edges.target.eq("x")].set_index("case_id")
    packages = pd.read_csv(DATA / "chronology_packages.csv", **read_options).query("shape == 'C'")
    package_paths = packages.set_index(["history", "record", "level"]).package_path
    params = json.loads((DATA / "parameters.json").read_text(encoding="utf-8"))["science"]
    step_years = 1000 * params["dt_kyr"]
    if not cases.input_status.eq("ok").all() or not reverse.loc[cases.case_id, "status"].eq("ok").all():
        raise ValueError("This diagnostic requires complete usable inputs and reverse-direction tests.")

    @lru_cache(maxsize=None)
    def clocks(run, record, level):
        with np.load(DATA / package_paths.loc[(run, record, level)]) as package:
            return package["ages"], package["age_true"]

    records = []
    for case in cases.itertuples():
        frame = pd.read_csv(ROOT / case.input_path, **read_options)
        x, y, grid = frame[["x", "y", "age"]].to_numpy().T
        true_offset = np.zeros(len(x) - 1)
        if case.level:
            effective = {}
            for record in ["x", "y"]:
                dates, true_ages = clocks(case.history, record, case.level)
                effective[record] = np.interp(-grid[:-1], -dates[case.member], true_ages)
            true_offset = 1000 * (effective["x"] - effective["y"])

        past_x = x[:-1] - x[:-1].mean()
        target = x[1:] - x[1:].mean()
        source = y[:-1] - y[:-1].mean()
        own_ss = past_x @ past_x
        target -= past_x * (past_x @ target / own_ss)
        source -= past_x * (past_x @ source / own_ss)
        products = target * source / np.sqrt(np.mean(target**2) * np.mean(source**2))
        partial_r = products.mean()
        df = products.size - 3
        p_value = f.sf(df * partial_r**2 / (1 - partial_r**2), 1, df)
        edge = reverse.loc[case.case_id]
        np.testing.assert_allclose(p_value, edge.p_value, rtol=1e-8, atol=2e-10)
        np.testing.assert_allclose(-np.log1p(-partial_r**2), edge.score, rtol=1e-8, atol=2e-12)

        groups = {
            "Y truly earlier by more than one step": true_offset < -step_years,
            "Within one step": np.abs(true_offset) <= step_years,
            "Y truly later by more than one step": true_offset > step_years,
        }
        contributions = []
        for group, mask in groups.items():
            contribution = products[mask].sum() / products.size
            contributions.append(contribution)
            records.append({
                "process": case.process, "chronology": case.pair, "target_rms_years": case.target_rms_years,
                "one_step_years": step_years, "previous_grid_time_group": group,
                "n_time_pairs_in_group": int(mask.sum()), "fraction": mask.mean(),
                "contribution": contribution, "partial_r": partial_r,
            })
        np.testing.assert_allclose(sum(contributions), partial_r, atol=1e-13)

    keys = ["process", "target_rms_years", "chronology", "one_step_years", "previous_grid_time_group"]
    summary = pd.DataFrame(records).groupby(keys, as_index=False).agg(
        n_inputs=("partial_r", "size"), n_time_pairs_in_group=("n_time_pairs_in_group", "sum"),
        mean_case_time_fraction=("fraction", "mean"), mean_case_contribution=("contribution", "mean"),
        mean_case_reverse_partial_r=("partial_r", "mean"))
    summary.to_csv(OUTPUT, index=False)
    print(f"Verified {len(cases)} saved reverse tests and wrote {len(summary)} time-group summaries.")


if __name__ == "__main__":
    main()
