"""Test how concentrating a fixed dating error into shorter intervals affects causal recovery.

Three widths share the same three jitter centers and 20-year whole-record RMS target.
Each width is tested at matched placements JA/JA and JB/JB. Accurate dates, constant
uncertainty and the original width use the committed evidence from main 02.
"""

import argparse
from importlib import import_module
from pathlib import Path

core = import_module("02_check_causal_pipeline")  # Set single-thread libraries before importing NumPy.
import numpy as np
import pandas as pd

from toolbox import bivariate
from toolbox.one_step_study import prepare_one_step
from toolbox.shape_chronology import analysis_weights


WIDTHS_KYR = (1.4, 2.8, 4.2)
JITTER_PAIRS = [("JAJA", "JA", "JA"), ("JBJB", "JB", "JB")]
MAIN_WIDTH = core.SCIENCE["j_width_kyr"]
STUDY = Path(__file__).stem
DATA_DIR = core.PROCESSED / STUDY
FIGURE_DIR = core.ROOT / "figures" / STUDY
NOTES_DIR = core.ROOT / "agent" / "figure_notes" / STUDY


def prepare_arms(figures_only):
    """Resolve the original controls and prepare only the two additional window widths."""
    if MAIN_WIDTH not in WIDTHS_KYR or len(set(WIDTHS_KYR)) != len(WIDTHS_KYR):
        raise ValueError("Use distinct widths including the main study width.")
    arms = {}
    for width in (MAIN_WIDTH, *(w for w in WIDTHS_KYR if w != MAIN_WIDTH)):
        config = {**core.SCIENCE, "j_width_kyr": width, "pairs": JITTER_PAIRS}
        folder = DATA_DIR / f"width_{width:g}_kyr"
        if width == MAIN_WIDTH:
            config, folder = core.SCIENCE, core.DATA_DIR
        if (figures_only or width == MAIN_WIDTH) and not all(
            (folder / name).is_file() for name in ("cases.csv", "case_plan.json", "shared_inputs_complete.json")
        ):
            raise FileNotFoundError(f"Prepare the single-stage inputs in {folder} first.")
        # Existing cases are read only after checking package provenance, the register and actual inputs.
        cases = prepare_one_step(config, folder)
        accurate = cases.loc[cases.pair.eq("accurate"), ["case_id", "input_sha256", "estimator_seed"]]
        if width == MAIN_WIDTH:
            main_accurate = accurate.reset_index(drop=True)
            selected = cases.loc[cases.pair.isin(["accurate", "CC", "JAJA", "JBJB"])]
            for job in selected.to_dict("records"):
                if bivariate.read_completed_case(job, folder) is None:
                    raise FileNotFoundError(f"Complete main 02 before using its reference {job['case_id']}.")
        else:
            if not main_accurate.equals(accurate.reset_index(drop=True)):
                raise ValueError(f"Simulated records or method seeds differ at width {width}.")
            selected = cases.loc[cases.level.gt(0)]
        arms[width] = (config, folder, selected)
    return arms


def check_chronologies(arms):
    """Measure error concentration directly on unique X/Y date curves, counted once across system forms."""
    draws, calibrations = [], []
    for width, (config, folder, cases) in arms.items():
        old, young = config["analysis_old"], config["analysis_young"]
        target = config["levels"][config["main_level"]]
        calibration = pd.read_csv(folder / "calibration_summary.csv", float_precision="round_trip")
        jitter = calibration[calibration["shape"].isin(["JA", "JB"])]
        rms = np.sqrt(np.mean(jitter.member_truth_rms_years**2))
        if len(jitter) != 2 or abs(rms / target - 1) > config["calibration_fit_tolerance"]:
            raise ValueError(f"Jitter calibration differs from the declared target at width {width}.")
        calibrations.append(jitter.assign(width_kyr=width, pooled_calibration_rms_years=rms))
        packages = pd.read_csv(folder / "chronology_packages.csv", float_precision="round_trip")
        package_paths = packages.set_index(["history", "shape", "record"]).package_path
        pair_settings = cases.loc[cases.level.gt(0), ["pair", "x_shape"]].drop_duplicates()
        for pair, shape in pair_settings.itertuples(index=False, name=None):
            for history in sorted(cases.history.unique()):
                with np.load(folder / package_paths.loc[history, shape, "x"]) as x, \
                        np.load(folder / package_paths.loc[history, shape, "y"]) as y:
                    age = x["age_true"]
                    if not np.array_equal(age, y["age_true"]) or x["draw_seed"] == y["draw_seed"]:
                        raise ValueError(f"Expected a shared true-age grid and independent X/Y streams for {pair}.")
                    weights = analysis_weights(age, (old, young))
                    if shape == "C":
                        # C has positive uncertainty throughout the analysis interval.
                        exposure = 1.0
                    else:
                        fractions = config["j_a_fractions"] if shape == "JA" else config["j_b_fractions"]
                        centers = young + (old - young) * np.asarray(fractions)
                        inside = (np.abs(age[:, None] - centers) <= width / 2 + 1e-10).any(axis=1)
                        exposure = len(centers) * width / (old - young)
                        if np.any(x["ages"][:, ~inside] != age[~inside]) or np.any(y["ages"][:, ~inside] != age[~inside]):
                            raise ValueError(f"Chronology changes outside the prescribed jitter windows at width {width}.")
                    x_error = 1000 * (x["ages"] - age)
                    y_error = 1000 * (y["ages"] - age)
                    for member in range(min(len(x_error), len(y_error))):
                        gap = x_error[member] - y_error[member]
                        gap_mse = gap**2 @ weights
                        draws.append(dict(pair=pair, shape=shape, history=history, member=member,
                            width_kyr=width if shape != "C" else np.nan, window_fraction=exposure,
                            x_seed=int(x["draw_seed"]), y_seed=int(y["draw_seed"]),
                            x_candidate=int(x["accepted_candidate_indices"][member]),
                            y_candidate=int(y["accepted_candidate_indices"][member]),
                            x_mse_years2=x_error[member]**2 @ weights, y_mse_years2=y_error[member]**2 @ weights,
                            gap_mse_years2=gap_mse, exposed_gap_mse_years2=gap_mse / exposure,
                            fraction_gap_above_lag=(np.abs(gap) > 1000 * config["true_lag_kyr"]) @ weights))
    draws = pd.DataFrame(draws)
    if draws.groupby("history")[["x_seed", "y_seed"]].nunique().ne(1).any().any():
        raise ValueError("Each record must reuse its standardized proposal stream across widths and placements.")
    bivariate.write_table(pd.concat(calibrations), NOTES_DIR / "calibration_by_width.csv")
    bivariate.write_table(draws, NOTES_DIR / "relative_timing_by_draw.csv")
    draws["condition"] = [f"J {width:g}" if shape != "C" else "C/C"
                          for width, shape in zip(draws.width_kyr, draws["shape"])]
    groups = draws.groupby("condition", as_index=False)
    pooled = groups.agg(n_pairs=("member", "size"), x_mse=("x_mse_years2", "mean"),
                        y_mse=("y_mse_years2", "mean"), relative_mse=("gap_mse_years2", "mean"),
                        exposed_mse=("exposed_gap_mse_years2", "mean"),
                        fraction_gap_above_lag=("fraction_gap_above_lag", "mean"))
    for source, dest in [("x_mse", "x_rms_years"), ("y_mse", "y_rms_years"),
                         ("relative_mse", "relative_rms_years"), ("exposed_mse", "exposed_rms_years")]:
        pooled[dest] = np.sqrt(pooled.pop(source))
    bivariate.write_table(pooled, NOTES_DIR / "relative_timing_summary.csv")
    return pooled.set_index("condition")


def timing_figure(arms, pooled):
    import matplotlib.pyplot as plt
    from toolbox.shape_figure_export import export_figure

    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.9), gridspec_kw={"width_ratios": [1.55, 1, 1]})
    fig.subplots_adjust(left=.065, right=.98, bottom=.22, top=.86, wspace=.42)
    colors = ["#28788A", "#B16638", "#554B78"]
    for width, color in zip(WIDTHS_KYR, colors, strict=True):
        config, folder, _ = arms[width]
        envelope = pd.read_csv(folder / "shape_envelopes.csv", float_precision="round_trip")
        show = envelope["shape"].eq("JA") & envelope.age_kyr.between(config["analysis_young"], config["analysis_old"])
        axes[0].plot(envelope.loc[show, "age_kyr"], envelope.loc[show, "proposal_sd_years"],
                     lw=1.8, color=color, label=f"{width:g} kyr")
    axes[0].set(xlim=(config["analysis_old"], config["analysis_young"]), xlabel="True age (kyr BP)",
                ylabel="Dating uncertainty (SD, years)")
    axes[0].legend(loc="upper center", ncol=3, frameon=False, fontsize=9,
                   bbox_to_anchor=(.5, 1.17), handlelength=1.25, columnspacing=1.1)
    positions = np.arange(len(WIDTHS_KYR) + 1)
    labels = ["C/C"] + [f"{width:g}" for width in WIDTHS_KYR]
    conditions = ["C/C"] + [f"J {width:g}" for width in WIDTHS_KYR]
    for ax, column, factor, ylabel in zip(axes[1:], ["exposed_rms_years", "fraction_gap_above_lag"], [1, 100],
            ["X–Y age gap in affected\nintervals (RMS, years)", "Time with an X–Y age gap\nabove the true lag (%)"], strict=True):
        values = factor * pooled.loc[conditions, column].to_numpy()
        bars = ax.bar(positions, values, width=.67, color=["#65696C", *colors])
        ax.bar_label(bars, fmt="%.1f", padding=3, fontsize=9)
        ax.set(xticks=positions, xticklabels=labels, xlabel="Constant or J width (kyr)", ylabel=ylabel,
               ylim=(0, values.max() * 1.2))
    for ax in axes:
        ax.spines[["right", "top"]].set_visible(False)
    lead = "At a fixed whole-record RMS target, narrower windows concentrate larger X–Y age gaps into less of the record."
    coverages = [100 * len(config["j_a_fractions"]) * w / (config["analysis_old"] - config["analysis_young"])
                 for w in WIDTHS_KYR]
    target = config["levels"][config["main_level"]]
    lag_years = 1000 * config["true_lag_kyr"]
    desc = ("Panel (a) shows the calibrated standard deviation at each age for placement A. Placement B moves "
            f"the same three windows to other ages. Narrow, original and wide windows cover {coverages[0]:g}%, "
            f"{coverages[1]:g}% and {coverages[2]:g}% of the analysis interval. Both records have a target "
            f"of {target:g} years RMS age error. Panel (b) measures "
            "the RMS gap between the dates X and Y assign to the same true year, within the three windows for J "
            "and across the full interval for constant uncertainty (C/C). Panel (c) gives the percentage of "
            f"the full interval for which that gap exceeds the true {lag_years:g}-year delay. J bars pool JA/JA "
            f"and JB/JB. Each placement uses {config['n_members']} paired draws per run in "
            f"{len(config['process_seeds'])} runs, with independently assigned X and Y dates.")
    export_figure(fig, axes, FIGURE_DIR, "00_how_window_width_redistributes_error", lead, lead+" "+desc, DATA_DIR, NOTES_DIR)


def label_width_cases(frame, width, folder):
    """Keep both the unique study ID and the original case ID in its native evidence directory."""
    frame = frame.copy()
    is_jitter = frame.pair.isin(["JAJA", "JBJB"])
    frame["source_case_id"] = frame.case_id
    frame["source_directory"] = bivariate.relative_path(folder)
    frame["width_kyr"] = np.where(is_jitter, width, np.nan)
    frame["placement"] = frame.x_shape.where(is_jitter, "")
    frame["condition"] = frame.pair.where(~is_jitter, f"J {width:g}")
    frame.loc[is_jitter, "case_id"] = f"w{width:g}_" + frame.loc[is_jitter, "case_id"]
    return frame


def recovery_figure(arms):
    import matplotlib.pyplot as plt
    from toolbox.one_step_magnitude_figures import _outcome_counts
    from toolbox.shape_figure_export import export_figure
    from toolbox.shape_result_figures import _matrix

    blocks = []
    for width, (_, folder, cases) in arms.items():
        edges = bivariate.collect_results(cases, folder)
        if edges.status.eq("pending").any():
            raise FileNotFoundError(f"Complete the outstanding native fits in {folder} before plotting recovery.")
        edges = label_width_cases(edges, width, folder)
        is_jitter = edges.placement.isin(["JA", "JB"])
        # Group each width and placement separately when constructing decisions.
        edges["shape_pair"] = edges.pair
        edges.loc[is_jitter, "pair"] = f"w{width:g}_" + edges.loc[is_jitter, "pair"]
        blocks.append(edges)
    edges = pd.concat(blocks, ignore_index=True)
    identity = ["case_id", "source_case_id", "source_directory", "input_sha256", "width_kyr", "placement", "condition", "shape_pair"]
    states = bivariate.summarize_results(edges)["states"].drop(columns="pair").merge(
        edges[identity].drop_duplicates(), on="case_id", validate="many_to_one").rename(columns={"shape_pair": "pair"})
    bivariate.write_table(states, DATA_DIR / "states.csv")
    grouped = ["process", "method", "condition"]
    counts = _outcome_counts(states, grouped)
    bivariate.write_table(counts, NOTES_DIR / "exact_recovery_by_width.csv")
    bivariate.write_table(_outcome_counts(states, grouped + ["placement", "history"]),
                          NOTES_DIR / "directional_outcomes_by_placement_and_run.csv")
    methods = ["PCMCI+", "LKIF", "GC", "CCM"]
    conditions = ["accurate", "CC", *[f"J {w:g}" for w in WIDTHS_KYR]]
    labels = ["Accurate dates", "Constant (C/C)", *[f"J width {w:g} kyr" for w in WIDTHS_KYR]]
    fig, axes = plt.subplots(1, 3, figsize=(12.9, 4.4))
    fig.subplots_adjust(left=.115, right=.995, bottom=.15, top=.86, wspace=.17)
    for i, (ax, process, title) in enumerate(zip(axes, ["linear", "nonlinear", "independent"],
            ["Linear X → Y", "Nonlinear X → Y", "Independent X and Y"], strict=True)):
        data = counts.loc[counts.process.eq(process)]
        correct = data.pivot(index="condition", columns="method", values="n_correct_graph").loc[conditions,methods]
        total = data.pivot(index="condition", columns="method", values="n_requested").loc[conditions,methods]
        _matrix(ax, correct.to_numpy(int), total.to_numpy(int), ["PCMCI+", "LKIF", "GC", "CCM-LS"],
                labels if i == 0 else [""] * len(labels), plt.get_cmap("coolwarm"), auto_contrast=True)
        ax.axhline(1.5, color="black", linewidth=1)
        ax.set_title(title, fontsize=12, pad=11)
    lead = "Exact recovery is compared across three widths of localized uncertainty, accurate dates and constant uncertainty."
    config = core.SCIENCE
    target = config["levels"][config["main_level"]]
    desc = ("Each cell counts exact recoveries divided by all requested X/Y pairs. In (a) and (b) success requires "
            "X → Y alone. In (c) success requires neither arrow. A failed fit or unresolved link also prevents "
            "exact recovery. The scale runs from blue (0%) to red (100%). Accurate dates contribute one case per "
            f"run. Constant uncertainty contributes {config['n_members']} draws per run. Each J row pools {config['n_members']} draws "
            "per placement and run at JA/JA and JB/JB. The widths reuse each record's sequence of proposed "
            "fluctuations. X and Y have independent dates and a common "
            f"{target:g}-year RMS target per record. The {len(config['process_seeds'])} independent runs per "
            f"system are shared throughout. The {MAIN_WIDTH:g}-kyr row and the accurate and constant controls "
            "use the original main 02 evidence.")
    export_figure(fig, axes, FIGURE_DIR, "01_exact_recovery_by_window_width", lead, lead+" "+desc, DATA_DIR, NOTES_DIR)
    return states


def main(prepare_only=False, figures_only=False):
    arms = prepare_arms(figures_only)
    timing_figure(arms, check_chronologies(arms))
    registers = [label_width_cases(cases, width, folder)
                 for width, (_, folder, cases) in arms.items()]
    register = pd.concat(registers, ignore_index=True)
    if register.case_id.duplicated().any():
        raise ValueError("Each requested case must belong to exactly one width or reference.")
    bivariate.write_table(register, DATA_DIR / "requested_cases.csv")
    if prepare_only:
        print(f"Prepared {len(register)} inputs including {len(arms[MAIN_WIDTH][2])} main references.", flush=True)
        return
    if not figures_only:
        for width, (config, folder, cases) in arms.items():
            if width != MAIN_WIDTH and any(
                not (folder / "members" / f"{cid}_edges.csv").is_file() for cid in cases.case_id
            ):
                bivariate.run_cases(config, cases, folder, core.N_WORKERS)
    states = recovery_figure(arms)
    if (states.duplicated(["case_id", "method"]).any() or len(states) != len(bivariate.METHODS) * len(register)
            or set(states.case_id) != set(register.case_id)):
        raise ValueError("The decision table must cover every requested case and method.")
    bivariate.write_json({"state": "complete", "requested_inputs": len(register),
                          "reused_main_inputs": len(arms[MAIN_WIDTH][2]), "method_cases": len(states),
                          "pending_method_cases": int(states.pending.sum()),
                          "failed_method_cases": int(states.failed.sum())}, DATA_DIR / "run_status.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prepare-only", action="store_true", help="Prepare and check chronology inputs.")
    mode.add_argument("--figures-only", action="store_true", help="Redraw from committed evidence.")
    main(**vars(parser.parse_args()))
