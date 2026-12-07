"""Figures for decisions about direct X–Y effects in a known common-driver system."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from toolbox.bivariate import write_table
from toolbox.shape_figure_export import export_figure


SYSTEMS = {"common_driver_only": "Common driver only",
           "common_driver_plus_direct": "Common driver + direct X → Y"}
METHODS = {"PCMCI+": "PCMCI+", "LKIF": "Liang–Kleeman", "GC": "Granger"}
CONDITIONS = {"accurate": "Accurate dates", "z_only": "Re-date Z only",
              "xy_only": "Re-date X and Y", "all_three": "Re-date X, Y and Z"}
SHAPES = {"C": "Constant", "L": "Linear", "E": "Exponential", "JA": "Localized (JA)"}
COLORS = {"C": "#303E53", "L": "#147A82", "E": "#AF542D", "JA": "#8056A2"}
TEAL = "#11747A"
RATES = LinearSegmentedColormap.from_list("decision_rates", ["#F8FAF9", "#A7CECB", "#075860"])
ERRORS = LinearSegmentedColormap.from_list("decision_errors", ["#FBFAF7", "#EDC39C", "#8A3E21"])


def _counts(outcomes, setting, notes):
    """Count requested decisions, including unusable cases, for every method and run."""
    keys = ["scenario", "method", "analysis", setting]
    rows = outcomes.copy()
    if rows.duplicated(keys + ["history", "member"]).any():
        raise ValueError("A method and analysis must have one X/Y decision per requested case.")
    if set(rows.scenario) != set(SYSTEMS) or set(rows.method) != set(METHODS):
        raise ValueError("Expected both common-driver systems and the three paired methods.")
    if rows.failed.isna().any():
        raise ValueError("Missing fit status for an X/Y decision.")
    for col in ["x_to_y", "y_to_x", "unresolved"]:
        if rows.loc[~rows.failed, col].isna().any():
            raise ValueError(f"Missing {col} on a successful X/Y fit.")
        rows[col] = rows[col].astype("boolean").fillna(False)
    direct = rows.scenario.eq("common_driver_plus_direct")
    if rows.exact.isna().any():
        raise ValueError("Missing X/Y exact-recovery decision.")
    usable_forward = rows["usable_x_to_y"] if "usable_x_to_y" in rows else ~rows.failed
    rows["missed_forward"] = direct & usable_forward & ~rows.x_to_y
    columns = ["exact", "x_to_y", "y_to_x", "missed_forward", "unresolved", "failed"]
    grouping = rows.groupby(keys + ["history"], sort=False)
    by_run = grouping[columns].sum().astype(int)
    by_run["requested"] = grouping.size()
    totals = by_run.groupby(level=keys).sum()
    write_table(by_run.reset_index(), Path(notes) / "xy_outcome_counts_by_run.csv")
    write_table(totals.reset_index(), Path(notes) / "xy_outcome_counts.csv")
    return totals


def _design_denominators(outcomes):
    return (f"The accurate-date reference has one decision in each of {outcomes.history.nunique()} "
            "independent runs per system. Each re-dated count includes every requested draw of those "
            "same runs.")


def _matrix(ax, counts, denominators, palette):
    """A cell reports its numerator and denominator; color compares their ratio."""
    counts, denominators = np.broadcast_arrays(counts, denominators)
    values = counts / denominators
    ax.imshow(values, cmap=palette, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    for (i, j), value in np.ndenumerate(values):
        ax.text(j, i, f"{counts[i, j]}/{denominators[i, j]}", ha="center", va="center",
                fontsize=9, color="white" if value >= .75 else "#172328")
    ax.set_xticks(np.arange(.5, values.shape[1] - 1), minor=True)
    ax.set_yticks(np.arange(.5, values.shape[0] - 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.spines[:].set_visible(False)
    ax.tick_params(which="both", length=0, labelsize=9)


def plot_main_results(outcomes, data_dir, figure_dir, notes_dir):
    """Compare X/Y decisions with and without Z, then show which conditional decisions fail."""
    totals = _counts(outcomes, "condition", notes_dir)
    if set(outcomes.analysis) != {"pairwise", "conditional"} or set(outcomes.condition) != set(CONDITIONS):
        raise ValueError("The main comparison needs both analyses and all four dating assignments.")
    cases = outcomes[["scenario", "condition", "history", "member", "analysis", "method"]]
    if not cases.groupby(["scenario", "condition", "history", "member"], dropna=False).size().eq(6).all():
        raise ValueError("Each case must have both analyses from each method.")

    # Change only Z on identical X/Y inputs. Each accurate baseline is shared
    # by all re-datings of that one run, so losses and gains are paired counts.
    matched = []
    for before, after in [("accurate", "z_only"), ("xy_only", "all_three")]:
        keys = ["scenario", "method", "analysis", "history"]
        if before == "xy_only":
            keys.append("member")
        start = outcomes.loc[outcomes.condition.eq(before), keys + ["exact"]]
        end = outcomes.loc[outcomes.condition.eq(after)]
        paired = end.merge(start.rename(columns={"exact": "baseline_exact"}), on=keys,
                           how="left", validate="many_to_one")
        if paired.baseline_exact.isna().any() or len(paired) != len(end):
            raise ValueError("A Z comparison lacks its matching X/Y baseline.")
        paired["loss"] = paired.baseline_exact & ~paired.exact
        paired["gain"] = ~paired.baseline_exact & paired.exact
        if paired.loc[paired.analysis.eq("pairwise"), ["loss", "gain"]].any().any():
            raise ValueError("Changing only Z altered a pairwise X/Y decision.")
        counts = paired.groupby(["scenario", "method", "analysis", "history"]).agg(
            requested=("member", "size"), lost_exact=("loss", "sum"), gained_exact=("gain", "sum"))
        matched.append(counts.reset_index().assign(before=before, after=after))
    write_table(pd.concat(matched, ignore_index=True), Path(notes_dir) / "paired_z_changes_by_run.csv")

    y = np.arange(len(CONDITIONS))
    fig, axes = plt.subplots(3, 2, figsize=(9.2, 7.3), sharex=True)
    fig.subplots_adjust(left=.23, right=.965, top=.875, bottom=.11, hspace=.33, wspace=.16)
    for i, (method, method_name) in enumerate(METHODS.items()):
        for j, (scenario, system_name) in enumerate(SYSTEMS.items()):
            ax = axes[i, j]
            cell = totals.loc[(scenario, method)]
            pair = cell.loc["pairwise"].loc[list(CONDITIONS)]
            adjusted = cell.loc["conditional"].loc[list(CONDITIONS)]
            if not pair.requested.equals(adjusted.requested):
                raise ValueError("Pairwise and conditional denominators must agree.")
            a, b = 100 * pair.exact / pair.requested, 100 * adjusted.exact / adjusted.requested
            ax.hlines(y, a, b, color="#8A999E", lw=1.6, zorder=1)
            ax.scatter(a, y, s=85, edgecolor="#364A56", facecolor="white", linewidth=1.4, zorder=2)
            ax.scatter(b, y, s=27, edgecolor=TEAL, facecolor=TEAL, zorder=3)
            labels = [f"{name}  ({n})" for name, n in zip(CONDITIONS.values(), pair.requested, strict=True)]
            ax.set_yticks(y, labels if j == 0 else [])
            ax.set_ylim(len(y) - .58, -.4)
            ax.set(xlim=(-5, 105), xticks=[0, 25, 50, 75, 100])
            ax.grid(axis="x", color="#DFE5E6", linewidth=.7)
            ax.set_axisbelow(True)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.tick_params(axis="y", length=0, labelsize=9)
            if i == 0:
                ax.set_title(system_name, fontsize=12, pad=10)
            if j == 0:
                ax.set_ylabel(method_name, fontsize=11.5, labelpad=11)
    handles = [Line2D([], [], ls="", marker="o", ms=8, mec="#364A56", mfc="white", label="X and Y alone"),
               Line2D([], [], ls="", marker="o", ms=5.5, color=TEAL, label="Include Z")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.57, 1.0), frameon=False, ncols=2)
    fig.supxlabel("Correct X–Y decision (% of requested cases)", x=.59, y=.035, fontsize=11)
    title = "The same records can yield a different X–Y decision when the common driver is included."
    caption = (title + " Each line connects the two analyses of the same inputs. Correct means neither X–Y "
               "arrow on the left and X → Y alone on the right, with usable, resolved evidence in both "
               "directions. Each row names the records assigned uncertain dates. Numbers in parentheses give the "
               "requested cases per marker. X and Y have identical inputs in the accurate and Z-only rows "
               "within a run, and in the X/Y-only and all-three rows within a draw. " + _design_denominators(outcomes))
    export_figure(fig, axes, figure_dir, "02_xy_recovery_with_and_without_z", title, caption, data_dir, notes_dir)

    fig, axes = plt.subplots(3, 2, figsize=(9.2, 7.3))
    fig.subplots_adjust(left=.19, right=.98, top=.91, bottom=.085, hspace=.50, wspace=.14)
    failures = totals.xs("conditional", level="analysis").failed.sum() > 0
    for i, (method, method_name) in enumerate(METHODS.items()):
        for j, (scenario, system_name) in enumerate(SYSTEMS.items()):
            ax = axes[i, j]
            group = totals.loc[(scenario, method, "conditional")].loc[list(CONDITIONS)]
            metrics = ["x_to_y" if j == 0 else "missed_forward", "y_to_x", "unresolved"]
            labels = ["False X → Y" if j == 0 else "Missed X → Y", "False Y → X", "Unresolved"]
            if failures:
                metrics.append("failed")
                labels.append("Failed fit")
            _matrix(ax, group[metrics].to_numpy(), group.requested.to_numpy()[:, None], ERRORS)
            ax.set_xticks(range(len(labels)), labels)
            ax.set_yticks(y, list(CONDITIONS.values()) if j == 0 else [])
            if i == 0:
                ax.set_title(system_name, fontsize=12, pad=10)
            if j == 0:
                ax.set_ylabel(method_name, fontsize=11.5, labelpad=12)
    title = "A wrong arrow, a missed direct effect and an unresolved direction have different meanings."
    caption = (title + " All panels include Z. Each cell counts the specified outcome out of all requested "
               "cases. Darker cells indicate larger fractions. X → Y is false in the common-driver-only "
               "system. In the direct-effect system, a missed X → Y is a usable forward test that did not "
               "retain it. Y → X is false in both systems. An unresolved X–Y direction can coexist with a "
               "detected arrow, so the columns can overlap. " + _design_denominators(outcomes))
    export_figure(fig, axes, figure_dir, "03_wrong_arrows_and_unresolved_decisions",
                  title, caption, data_dir, notes_dir)


def plot_shape_design(diagnostics, data_dir, figure_dir, notes_dir, *, envelopes,
                      target_rms_years=20, analysis_bounds=(29, 1)):
    """Show the prescribed Z uncertainty envelopes and audit the realized RMS before fitting."""
    z = diagnostics.loc[diagnostics.record.eq("z") & diagnostics["shape"].isin(SHAPES)].copy()
    if z.duplicated(["shape", "history", "member"]).any() or set(z["shape"]) != set(SHAPES):
        raise ValueError("Use one experimental RMS value per unique Z chronology draw.")
    if not np.all(np.isfinite(z.rms_years)) or z.rms_years.lt(0).any():
        raise ValueError("Invalid realized Z RMS age error.")
    old, young = analysis_bounds
    curves = envelopes.loc[envelopes.age_kyr.between(young-1e-8, old+1e-8)]
    if set(SHAPES).difference(curves["shape"]) or curves.duplicated(["shape", "age_kyr"]).any():
        raise ValueError("Expected one prescribed SD curve per Z shape at the selected target.")
    fig, (ax, check) = plt.subplots(1, 2, figsize=(10, 3.65), gridspec_kw={"width_ratios": [1.45, 1]})
    fig.subplots_adjust(left=.075, right=.98, top=.78, bottom=.18, wspace=.26)
    ax.set_title("Where Z has uncertain dates", fontsize=12)
    check.set_title("Realized error in Z", fontsize=12)
    pooled = []
    for i, (shape, name) in enumerate(SHAPES.items()):
        curve = curves.loc[curves["shape"].eq(shape)].sort_values("age_kyr", ascending=False)
        ax.plot(curve.age_kyr, curve.proposal_sd_years, color=COLORS[shape], lw=1.75, label=f"{name} ({shape})"
                if shape != "JA" else name)
        draws = z.loc[z["shape"].eq(shape)].sort_values(["history", "member"])
        rms = float(np.sqrt((draws.rms_years**2).mean()))
        offsets = np.linspace(-.19, .19, len(draws)) if len(draws) > 1 else np.zeros(len(draws))
        check.scatter(i + offsets, draws.rms_years, s=11, color=COLORS[shape], alpha=.6, lw=0)
        check.scatter(i, rms, marker="D", s=57, facecolor="white", edgecolor="#202427", lw=1.25, zorder=3)
        pooled.append({"shape": shape, "n_z_draws": len(draws), "realized_rms_years": rms,
                       "target_rms_years": target_rms_years})
    write_table(pd.DataFrame(pooled), Path(notes_dir) / "z_rms_by_shape.csv")
    ax.set(xlim=(old, young), ylim=(0, None), xlabel="Age (kyr BP)", ylabel="Prescribed age SD (years)")
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, 1),
               frameon=False, ncols=4, fontsize=9, columnspacing=1.7, handlelength=2)
    check.axhline(target_rms_years, color="#364A56", lw=1, ls="--", zorder=0)
    check.set(xticks=range(len(SHAPES)), xticklabels=list(SHAPES), xlabel="Shape of uncertainty in Z",
              ylabel="RMS age error (years)", ylim=(0, None))
    check.legend(handles=[Line2D([], [], marker="D", mfc="white", mec="#202427", ls="", ms=6,
                                 label="Pooled RMS"),
                          Line2D([], [], color="#364A56", ls="--", lw=1, label="Target")],
                 loc="lower center", frameon=False, ncols=2, fontsize=8, handlelength=1.5)
    for axis in (ax, check):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#DFE5E6", lw=.65)
        axis.set_axisbelow(True)
    title = "The four shapes move Z's dating uncertainty to different ages at a common target magnitude."
    caption = (title + " At left, the curves give the prescribed standard deviation of the age perturbation "
               "before checking the proposed dates for order and coverage. Older ages are on the left. At "
               "right, each small dot gives the RMS age error of one accepted Z chronology over the analysis "
               "interval. The diamonds pool the squared errors across time and all accepted draws of that "
               f"shape before taking the square root. The dashed line marks the {target_rms_years:g}-year "
               "target. X and Y keep their accurate ages in both systems.")
    export_figure(fig, [ax, check], figure_dir, "00_z_uncertainty_shapes_and_realized_rms",
                  title, caption, data_dir, notes_dir)


def plot_shape_results(outcomes, diagnostics, data_dir, figure_dir, notes_dir, *, envelopes,
                       target_rms_years=20, analysis_bounds=(29, 1)):
    """Render the matched-magnitude design and the conditional X/Y decisions."""
    plot_shape_design(diagnostics, data_dir, figure_dir, notes_dir, envelopes=envelopes,
                      target_rms_years=target_rms_years, analysis_bounds=analysis_bounds)
    shapes = ["accurate", *SHAPES]
    totals = _counts(outcomes, "shape", notes_dir)
    if set(outcomes["shape"]) != set(shapes):
        raise ValueError("The Z shape comparison needs an accurate reference and C, L, E and JA.")
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 4.9))
    fig.subplots_adjust(left=.14, right=.975, top=.85, bottom=.12, hspace=.52, wspace=.13)
    for j, (scenario, system_name) in enumerate(SYSTEMS.items()):
        group = totals.xs((scenario, "conditional"), level=["scenario", "analysis"])
        for i, metric in enumerate(["exact", "x_to_y"]):
            ax = axes[i, j]
            counts = group[metric].unstack("shape").loc[list(METHODS), shapes].to_numpy()
            ns = group.requested.unstack("shape").loc[list(METHODS), shapes].to_numpy()
            _matrix(ax, counts, ns, ERRORS if i == 1 and j == 0 else RATES)
            ax.set_xticks(range(len(shapes)), ["Accurate", *SHAPES])
            ax.set_yticks(range(len(METHODS)), list(METHODS.values()) if j == 0 else [])
            ax.axvline(.5, color="white", lw=3)
            ax.set_title(("Correct X–Y decision" if i == 0 else
                          ("False X → Y detected" if j == 0 else "True X → Y detected")), fontsize=11)
        axes[0, j].text(.5, 1.46, system_name, transform=axes[0, j].transAxes,
                        ha="center", va="bottom", fontsize=12, fontweight="bold")
    title = "Changing the shape of uncertainty in Z tests whether the direct X–Y decision depends on which ages are uncertain."
    caption = (title + " X and Y keep their accurate dates. Every fit includes Z. The upper panels count "
               "complete, resolved X–Y decisions matching the generating system. The lower panels count "
               "detection of X → Y even if there is also reverse or unresolved evidence. This direction "
               "is false in the left column and true in the right. Each cell gives cases over requested "
               "inputs. Darker cells indicate larger fractions. " + _design_denominators(outcomes))
    export_figure(fig, axes, figure_dir, "01_xy_decisions_by_shape_of_z_uncertainty",
                  title, caption, data_dir, notes_dir)
