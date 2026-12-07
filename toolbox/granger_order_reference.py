"""Read the committed one-step Granger benchmark for the 02_3 order comparison."""

import csv
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from toolbox.bivariate import ROOT, METHODS
from toolbox.one_step_magnitude import load_magnitude_cases
from toolbox.one_step_magnitude_figures import FAMILIES, _outcome_counts


DIRECTIONS = (("x", "y", "x_to_y"), ("y", "x", "y_to_x"))
IDENTITY = ["case_id", "history", "process", "level", "pair", "member", "target_rms_years"]


def _case_reference(case, folder, science, package_version):
    """Check each directional commit against the native edges and saved SSR-F fit."""
    cid = case["case_id"]
    with (folder / "members" / f"{cid}_edges.csv").open(encoding="utf-8", newline="") as handle:
        commit = list(csv.DictReader(handle))
    expected = {(method, source, target) for method in METHODS for source, target, _ in DIRECTIONS}
    if len(commit) != len(expected) or {(r["method"], r["source"], r["target"]) for r in commit} != expected:
        raise ValueError(f"Incomplete directional commit for {cid}")
    with gzip.open(folder / "native" / f"{cid}_GC.json.gz", "rt", encoding="utf-8") as handle:
        native = json.load(handle)
    entries = native["edges"]["data"]
    if len(entries["source"]["values"]) != 2 or set(zip(entries["source"]["values"],
            entries["target"]["values"])) != {("x", "y"), ("y", "x")}:
        raise ValueError(f"Invalid native directional evidence for {cid}")
    diagnostics = native["diagnostics"]
    result = {key: case[key] for key in [*IDENTITY, "process_seed", "input_path", "input_status",
                                        "input_error", "input_sha256"]}
    result.update(order=1, method="GC", native_archive=(folder / "native" / f"{cid}_GC.json.gz").relative_to(ROOT).as_posix(),
                  failed=False, unresolved=False,
                  whiteness_p=diagnostics.get("residual_whiteness_p"),
                  whiteness_status=diagnostics.get("residual_whiteness_status", "unavailable"))
    alpha = science["methods"]["alpha"]
    rows = {r["source"]: r for r in commit if r["method"] == "GC"}
    for source, target, direction in DIRECTIONS:
        row = rows[source]
        for key in ("case_id", "input_path", "input_sha256", "input_status", "process", "pair"):
            if row[key] != str(case[key]):
                raise ValueError(f"Committed {key} differs for {cid}")
        for key in ("history", "level", "member", "process_seed", "estimator_seed", "target_rms_years"):
            if float(row[key]) != case[key]:
                raise ValueError(f"Committed {key} differs for {cid}")
        idx = entries["source"]["values"].index(source)
        status = row["status"]
        native_status = entries["status"]["values"][idx]
        if status in ("", "pending") or status != native_status:
            raise ValueError(f"Missing or inconsistent fit status for {cid}, {direction}")
        usable = status == "ok"
        result["usable_" + direction] = usable
        result["status_" + direction] = status
        result["failed"] |= not usable
        result["unresolved"] |= row["unoriented"] == "True"
        result[direction] = False
        result["p_" + direction] = np.nan
        result["score_" + direction] = np.nan
        if not usable:
            continue
        score, p = float(row["score"]), float(row["p_value"])
        fit = diagnostics["fits"][direction]
        f_value, native_p, df_denom, df_num = native["raw"][direction]["tests"]["ssr_ftest"]
        if (diagnostics["selected_order"] != 1 or diagnostics["max_lag"] != 1
                or diagnostics["order_selection"] is not None or diagnostics["alpha"] != alpha
                or diagnostics["package_version"] != package_version or float(row["selected_order"]) != 1
                or entries["selected_order"]["values"][idx] != 1
                or row["p_kind"] != "native_joint_F" or row["score_name"] != "log_residual_variance_ratio"
                or entries["score"]["values"][idx] != score or entries["p_value"]["values"][idx] != p
                or native_p != p or not 0 <= p <= 1 or not np.isfinite(score)
                or df_num != fit["df_num"] or df_num != 1 or df_denom != fit["df_denom"]
                or df_denom != fit["nobs"] - 3 or f_value != fit["f_statistic"]
                or not np.isclose(score, np.log(fit["ssr_restricted"] / fit["ssr_full"]),
                                  rtol=1e-12, atol=1e-15)
                or row["edge_detected"] != str(p < alpha)
                or entries["edge_detected"]["values"][idx] != (p < alpha)):
            raise ValueError(f"Native GC(1) test differs from its commit for {cid}, {source} to {target}")
        result[direction] = p < alpha
        result["p_" + direction] = p
        result["score_" + direction] = score
    if not result["failed"]:
        white_p = result["whiteness_p"]
        if (result["whiteness_status"] == "ok" and (white_p is None or not 0 <= white_p <= 1)
                or result["whiteness_status"] not in {"ok", "singular_residual_covariance"}):
            raise ValueError(f"Invalid native VAR whiteness diagnostic for {cid}")
    result["correct_graph"] = (not result["failed"] and not result["unresolved"] and not result["y_to_x"]
                               and result["x_to_y"] == (case["process"] != "independent"))
    return result


def read_reference(source_dir):
    """Return verified magnitude cases, one GC(1) row per case, and scientific settings."""
    folder = Path(source_dir).resolve()
    # load_magnitude_cases also supports preparation. Require its ready files before calling.
    for filename in ("cases.csv", "case_plan.json", "shared_inputs_complete.json", "states.csv"):
        if not (folder / filename).is_file():
            raise FileNotFoundError(f"Finish the original 02_3 magnitude study first: {folder / filename}")
    params = json.loads((folder / "parameters.json").read_text(encoding="utf-8"))
    science = dict(params["science"])
    science["levels"] = {int(k): v for k, v in science["levels"].items()}
    if science["methods"]["gc_order"] != 1:
        raise ValueError("The original 02_3 baseline must be a fixed first-order Granger model.")
    cases = load_magnitude_cases(science, folder)
    for history, process in cases[["history", "process"]].drop_duplicates().itertuples(index=False):
        truth = json.loads((folder / "generated" / f"h{history}_{process}_truth.json").read_text(encoding="utf-8"))
        if truth["edges"] != ([] if process == "independent" else [["x", "y"]]):
            raise ValueError(f"Unexpected causal graph for run {history}, {process}")
    result = pd.DataFrame([_case_reference(case, folder, science, params["packages"]["statsmodels"])
                           for case in cases.to_dict("records")])

    states = pd.read_csv(folder / "states.csv", float_precision="round_trip").query("method == 'GC'")
    fields = [*IDENTITY[1:], "x_to_y", "y_to_x", "usable_x_to_y", "usable_y_to_x", "failed",
              "unresolved", "correct_graph"]
    pd.testing.assert_frame_equal(states.set_index("case_id")[fields].sort_index(),
                                  result.set_index("case_id")[fields].sort_index(), check_exact=True)
    # Check the actual table graphed in original panels 04c–06c when it has been published.
    plotted_path = ROOT / "agent/figure_notes" / folder.parent.name / "pooled_outcome_counts.csv"
    if plotted_path.is_file():
        counts = _outcome_counts(result.assign(method="GC", condition=result.pair.map(FAMILIES)),
                                 ["process", "method", "level", "target_rms_years", "condition"])
        plotted = pd.read_csv(plotted_path, float_precision="round_trip").query("method == 'GC'")
        keys = ["process", "method", "level", "target_rms_years", "condition"]
        pd.testing.assert_frame_equal(counts.set_index(keys).sort_index(), plotted.set_index(keys).sort_index(),
                                      check_exact=True)
    return cases, result, science
