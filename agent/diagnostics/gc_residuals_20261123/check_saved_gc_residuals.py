"""Describe residual structure in saved 03 conditional GC fits, without refitting."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "data/processed/03_check_common_driver"
OUTPUT = ROOT / "data/benchmarks/gc_residuals_20261123"
LAGS = range(1, 11)
STEP_YEARS = 20
VARIABLES = ["x", "y", "z"]


def file_fingerprint(path):
    stat = path.stat()
    return {
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def saved_array(payload):
    values = np.asarray(payload["values"], dtype=payload["dtype"])
    assert list(values.shape) == payload["shape"]
    return values


def saved_frame(payload):
    assert payload["columns"] == VARIABLES
    return np.column_stack([saved_array(payload["data"][v]) for v in VARIABLES])


def summarize(cases, group_columns, metrics):
    rows = []
    for group, subset in cases.groupby(group_columns, sort=True):
        if not isinstance(group, tuple):
            group = (group,)
        row = dict(zip(group_columns, group))
        row.update(
            n_cases=len(subset),
            n_histories=subset["process_seed"].nunique(),
            correct_xy=int(subset["correct_xy"].sum()),
            unresolved=int(subset["unresolved"].sum()),
            failed=int(subset["failed"].sum()),
            joint_whiteness_rejected=int(subset["joint_whiteness_rejected"].sum()),
        )
        for metric in metrics:
            values = subset[metric]
            row[metric + "_median"] = values.median()
            row[metric + "_q25"] = values.quantile(0.25)
            row[metric + "_q75"] = values.quantile(0.75)
            row[metric + "_min"] = values.min()
            row[metric + "_max"] = values.max()
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    states_path = SOURCE / "xy_case_states.csv"
    states = pd.read_csv(states_path, float_precision="round_trip")
    states = states.loc[(states.analysis == "conditional") & (states.method == "GC")]
    assert len(states) == 192 and states.case_id.is_unique
    assert set(states.process_seed) == {20261009, 20261301, 20261302}
    assert set(states.structure) == {"h0_common_driver", "h1_direct"}
    native_paths = [SOURCE / "native" / (case + "_conditional_GC.json.gz") for case in states.case_id]
    input_paths = [states_path, SOURCE / "cases.csv", SOURCE / "parameters.json"] + native_paths
    before = {str(p.relative_to(ROOT)): file_fingerprint(p) for p in input_paths}
    case_rows = []
    lag_rows = []
    max_reconstruction_difference = 0.0
    max_directional_difference = 0.0

    for state, path in zip(states.to_dict("records"), native_paths):
        native = json.loads(gzip.decompress(path.read_bytes()))
        var = native["raw"]["var"]
        assert var["names"] == VARIABLES
        assert native["diagnostics"]["variables"] == VARIABLES
        assert var["nobs"] == 1400 and var["k_ar"] == 1
        residuals = saved_frame(var["resid"])
        fitted = saved_frame(var["fittedvalues"])
        endog = saved_array(var["endog"])
        assert residuals.shape == (1400, 3) and endog.shape == (1401, 3)
        assert np.array_equal(saved_array(var["resid"]["index"]), np.arange(1, 1401))
        assert np.array_equal(saved_array(var["fittedvalues"]["index"]), np.arange(1, 1401))
        assert np.isfinite(residuals).all() and np.isfinite(fitted).all() and np.isfinite(endog).all()
        assert np.all(residuals.std(axis=0) > 0)
        reconstruction_difference = np.max(np.abs(endog[1:] - fitted - residuals))
        max_reconstruction_difference = max(max_reconstruction_difference, float(reconstruction_difference))
        np.testing.assert_allclose(endog[1:] - fitted, residuals, rtol=1e-12, atol=1e-12)

        # The reported GC test uses saved single-equation OLS fits. Check their
        # residuals against the same target column of the saved multivariate VAR.
        for direction, result in native["raw"]["directions"].items():
            target = direction.split("_to_")[1]
            directional_residuals = saved_array(result["full"]["resid"])
            target_residuals = residuals[:, VARIABLES.index(target)]
            assert directional_residuals.shape == (1400,) and np.isfinite(directional_residuals).all()
            difference = np.max(np.abs(directional_residuals - target_residuals))
            max_directional_difference = max(max_directional_difference, float(difference))
            np.testing.assert_allclose(directional_residuals, target_residuals, rtol=1e-10, atol=1e-11)

        metadata = {name: state[name] for name in ["case_id", "structure", "process_seed", "condition", "member"]}
        row = dict(metadata)
        row.update({name: state[name] for name in ["state", "usable", "unresolved", "correct_xy", "failed", "pending"]})
        if row["failed"] or row["pending"] or not row["usable"]:
            row["outcome"] = "unusable"
        elif row["unresolved"]:
            row["outcome"] = "unresolved"
        elif row["correct_xy"]:
            row["outcome"] = "correct"
        else:
            row["outcome"] = "incorrect"
        whiteness = native["raw"]["whiteness"]
        assert whiteness["lags"] == 10 and whiteness["adjusted"]
        row["joint_whiteness_p"] = whiteness["pvalue"]
        row["joint_whiteness_rejected"] = whiteness["pvalue"] < 0.05
        row["var_stable"] = var["is_stable"]
        row["n_residual_rows"] = len(residuals)

        xy_crosslag = []
        z_crosslag = []
        for source_index, source in enumerate(VARIABLES):
            for target_index, target in enumerate(VARIABLES):
                correlations = []
                for lag in LAGS:
                    # Positive lag: the source residual precedes the target.
                    # Pearson correlation uses centering/scaling of the overlap.
                    correlation = float(np.corrcoef(residuals[:-lag, source_index], residuals[lag:, target_index])[0, 1])
                    assert np.isfinite(correlation)
                    correlations.append(correlation)
                    lag_rows.append(dict(metadata, source=source, target=target, lag_steps=lag,
                                         lag_years=STEP_YEARS * lag, n_overlap=1400 - lag,
                                         residual_correlation=correlation))
                if source == target:
                    row[target + "_acf_lag1"] = correlations[0]
                    row[target + "_max_abs_acf"] = float(np.max(np.abs(correlations)))
                    row[target + "_max_abs_acf_lag_steps"] = int(np.argmax(np.abs(correlations)) + 1)
                elif source != "z" and target != "z":
                    xy_crosslag.extend(np.abs(correlations))
                else:
                    z_crosslag.extend(np.abs(correlations))
        row["xy_max_abs_crosslag"] = float(np.max(xy_crosslag))
        row["z_involving_max_abs_crosslag"] = float(np.max(z_crosslag))
        case_rows.append(row)

    cases = pd.DataFrame(case_rows)
    correlations = pd.DataFrame(lag_rows)
    metrics = [v + suffix for v in VARIABLES for suffix in ["_acf_lag1", "_max_abs_acf"]]
    metrics = metrics + ["xy_max_abs_crosslag", "z_involving_max_abs_crosslag"]
    after = {str(p.relative_to(ROOT)): file_fingerprint(p) for p in input_paths}
    assert before == after, "A source file changed while reading the saved evidence."

    OUTPUT.mkdir(parents=True, exist_ok=True)
    cases.to_csv(OUTPUT / "case_metrics.csv", index=False)
    correlations.to_csv(OUTPUT / "lag_correlations.csv", index=False)
    summarize(cases, ["structure", "condition"], metrics).to_csv(OUTPUT / "condition_summary.csv", index=False)
    summarize(cases, ["structure", "process_seed", "condition"], metrics).to_csv(OUTPUT / "history_summary.csv", index=False)
    summarize(cases, ["structure", "condition", "outcome"], metrics).to_csv(OUTPUT / "outcome_summary.csv", index=False)
    validation = {
        "source": str(SOURCE.relative_to(ROOT)),
        "n_cases": len(cases),
        "n_lag_correlations": len(correlations),
        "n_source_files_unchanged": len(input_paths),
        "source_manifest_sha256": hashlib.sha256(json.dumps(before, sort_keys=True).encode()).hexdigest(),
        "max_abs_endog_minus_fitted_minus_resid": max_reconstruction_difference,
        "max_abs_directional_OLS_minus_VAR_residual": max_directional_difference,
        "n_directional_residual_vectors_checked": 6 * len(cases),
        "source_hash_size_mtime_preserved": True,
        "new_causal_fits": 0,
        "new_p_values": 0,
        "lag_correlation_definition": "Pearson corr(source residual[t-lag], target residual[t]), overlapping rows",
    }
    (OUTPUT / "validation.json").write_text(json.dumps(validation, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(validation, indent=2))
    print(cases.groupby("condition").agg(n=("case_id", "size"), rejected=("joint_whiteness_rejected", "sum"), correct_xy=("correct_xy", "sum")).to_string())


if __name__ == "__main__":
    main()
