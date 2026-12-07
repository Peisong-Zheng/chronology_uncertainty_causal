"""Follow Granger's directional evidence from the magnitude study to a two-lag test."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from scipy.stats import f

from toolbox.shape_figure_export import export_figure


BLUE, RUST, GRAY = "#176683", "#A34B26", "#757E80"
SYSTEMS = {"linear": "Linear", "nonlinear": "Nonlinear", "independent": "Independent"}
PAIR_GROUP = {"accurate": "accurate", "CC": "C", "LL": "L", "EE": "E",
              "JAJA": "J", "JBJB": "J"}
SHAPES = {"C": "Constant", "L": "Linear", "E": "Exponential", "J": "Localized jitter"}


def _trim(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#E5E8E9", lw=.6)
    ax.set_axisbelow(True)


def _constant_outcomes(data, targets, alpha, n_grid):
    first = data.loc[(data.order == 1) & data.process.ne("independent")
                     & data.pair.isin(["accurate", "CC"])].copy()
    first["both"] = first.x_to_y & first.y_to_x & ~first.failed & ~first.unresolved
    first["other"] = ~(first.both | first.correct_graph)
    # One restricted coefficient and an intercept plus both lagged variables in the full model.
    df = n_grid - 1 - 3
    cutoff = np.log1p(f.isf(alpha, 1, df) / df)
    for arrow in ("x_to_y", "y_to_x"):
        usable = first.loc[~first.failed & ~first.unresolved & np.isfinite(first["score_" + arrow])]
        if not np.array_equal(usable["score_" + arrow].gt(cutoff), usable[arrow]):
            raise ValueError("The score threshold does not reproduce saved Granger detections.")
    x = np.arange(len(targets))
    fig, axes = plt.subplots(2, 2, sharex=True, sharey="row", figsize=(10, 7))
    fig.subplots_adjust(left=.11, right=.985, top=.87, bottom=.12, wspace=.14, hspace=.42)
    categories = [("correct_graph", BLUE, "X → Y alone (exact)"), ("both", RUST, "Both arrows")]
    if first.other.any():
        categories.append(("other", GRAY, "Other outcome"))
    score_limits = []
    for col, process in enumerate(("linear", "nonlinear")):
        bars, scores = axes[:, col]
        group = first[first.process.eq(process)].groupby("target_rms_years")
        n = group.size().loc[targets].to_numpy()
        base = np.zeros(len(targets))
        bars.set_title(f"{SYSTEMS[process]} system · X drives Y", fontsize=13)
        for category, color, _ in categories:
            counts = group[category].sum().loc[targets].to_numpy(dtype=int)
            height = 100 * counts / n
            bars.bar(x, height, bottom=base, width=.62, color=color)
            for i in np.flatnonzero(counts):
                # Tiny segments at the top of a bar have their count just above it.
                inside = height[i] >= 10
                if inside or np.isclose(base[i] + height[i], 100):
                    y = base[i] + height[i]/2 if inside else 104
                    bars.text(i, y, str(counts[i]), ha="center", va="center", fontsize=9,
                              color="white" if inside else color, fontweight="bold")
            base += height
        bars.set(ylim=(0, 110), yticks=[0, 25, 50, 75, 100])
        for arrow, color, marker in (("x_to_y", BLUE, "o"), ("y_to_x", RUST, "s")):
            quantiles = group["score_" + arrow].quantile([.25, .5, .75]).unstack().loc[targets]
            score_limits.extend(quantiles.to_numpy().ravel())
            scores.plot(x, quantiles[.5], marker=marker, markersize=5, color=color, lw=1.75)
            scores.vlines(x, quantiles[.25], quantiles[.75], color=color, lw=1)
        scores.axhline(cutoff, color="#404A4C", ls="--", lw=1)
        scores.set_yscale("log")
        scores.set_xticks(x, ["Accurate", *[f"{t:g}" for t in targets[1:]]])
        bars.tick_params(labelbottom=True)
        for ax in (bars, scores):
            _trim(ax)
    positive = [value for value in score_limits if np.isfinite(value) and value > 0]
    if positive:
        axes[1, 0].set_ylim(min(min(positive), cutoff)*.62, max(max(positive), cutoff)*1.5)
    fig.legend(handles=[Patch(color=c, label=l) for _, c, l in categories], loc="upper center",
               bbox_to_anchor=(.545, .986), ncol=len(categories), frameon=False)
    fig.legend(handles=[Line2D([], [], color=BLUE, marker="o", label="X → Y score"),
                        Line2D([], [], color=RUST, marker="s", label="Y → X score"),
                        Line2D([], [], color="#404A4C", ls="--", label="Detection threshold")],
               loc="center", bbox_to_anchor=(.545, .505), ncol=3, frameon=False)
    axes[0, 0].set_ylabel("Requested cases (%)")
    axes[1, 0].set_ylabel("Granger score (log scale)")
    fig.supxlabel("Target RMS age error per record (years)", x=.55, y=.022, fontsize=11)
    lead = "Under constant uncertainty, adding a reverse arrow costs the one-lag Granger test an exact recovery."
    caption = ("The upper panels split the cases in magnitude Figures 04c and 05c into graph outcomes for "
               "the accurate reference and C/C. Blue gives exact recovery of X → Y alone. Orange counts "
               "complete cases in which Granger also reported the false Y → X arrow. Numbers on the bars count "
               "inputs, and each bar totals 100% of requested inputs. The lower panels show the two "
               "directional scores from those fits. Each point is a median and the vertical segment is the "
               "middle half of finite scores. The score is the log ratio of the restricted to unrestricted "
               f"residual sums of squares. The dashed line marks the individual score cutoff of {cutoff:.5f} "
               f"for the one-lag F test at nominal p = {alpha:g}.")
    return fig, axes, lead, caption


def _reverse_by_shape(summary, targets):
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.65), sharey=True)
    fig.subplots_adjust(left=.16, right=.94, bottom=.26, top=.81, wspace=.16)
    cmap = LinearSegmentedColormap.from_list("reverse_frequency", ["#FFFCF8", "#E9AA80", "#833918"])
    for ax, process in zip(axes, ("linear", "nonlinear")):
        one = summary.loc[(process, 1)]
        accurate = one.loc[("accurate", 0.)]
        ax.set_title(f"{SYSTEMS[process]} system · X drives Y\n"
                     f"Accurate dates: {int(accurate.reverse)}/{int(accurate.n)} false arrows",
                     fontsize=11.5, linespacing=1.5, pad=10)
        perturbed = one.loc[list(SHAPES)]
        counts = perturbed.reverse.unstack().loc[list(SHAPES), targets[1:]].to_numpy()
        totals = perturbed.n.unstack().loc[list(SHAPES), targets[1:]].to_numpy()
        percent = 100 * counts / totals
        matrix = ax.imshow(percent, cmap=cmap, vmin=0, vmax=100, aspect="auto")
        for row, col in np.ndindex(counts.shape):
            ax.text(col, row, f"{counts[row,col]:.0f}/{totals[row,col]:.0f}",
                    color="white" if percent[row,col] >= 69 else "#17272D",
                    fontsize=11.2, ha="center", va="center")
        ax.set_xticks(range(len(targets)-1), [f"{t:g}" for t in targets[1:]])
        ax.set_yticks(range(len(SHAPES)), [f"{name} ({key})" for key, name in SHAPES.items()])
        ax.tick_params(length=0, pad=7)
        ax.set(xlabel="Target RMS age error per record (years)")
        ax.set_xticks(np.arange(.5, len(targets)-1.5 + .1, 1), minor=True)
        ax.set_yticks(np.arange(.5, len(SHAPES)-1, 1), minor=True)
        ax.grid(which="minor", color="#D4C6BA", lw=.7)
        ax.tick_params(which="minor", length=0)
        for spine in ax.spines.values():
            spine.set_edgecolor("#C1B6AC")
    cax = fig.add_axes((.377, .092, .33, .031))
    fig.colorbar(matrix, cax=cax, orientation="horizontal", ticks=[0, 25, 50, 75, 100],
                 label="Inputs reporting the false Y → X arrow (%)")
    lead = "The frequency of false reverse arrows under the one-lag model depends on the shape of uncertainty."
    caption = ("Read across one row to follow that shape through the four age-error targets in magnitude "
               "Figures 04c and 05c. Each cell divides the number of inputs reporting Y → X by all "
               "requested inputs for the system, target and shape. In both systems the true direction is "
               "X → Y. A reverse arrow counts even when the true arrow was also detected. The jitter row "
               "pools the two matching placements JA/JA and JB/JB. The accurate-date reference for each "
               "system appears above its panel.")
    return fig, axes, lead, caption


def _recovery_by_order(summary, targets):
    fig, axes = plt.subplots(3, 4, figsize=(13.6, 7.2), sharex=True, sharey=True)
    fig.subplots_adjust(left=.139, right=.987, bottom=.13, top=.87, wspace=.14, hspace=.30)
    x = np.arange(len(targets))
    styles = [(1, BLUE, "o", "-", -.045), (2, RUST, "s", "--", .045)]
    for row, (process, system) in enumerate(SYSTEMS.items()):
        truth = "No true arrow" if process == "independent" else "X drives Y"
        axes[row, 0].annotate(f"{system}\n{truth}", xy=(-.23, .5), xycoords="axes fraction",
                              ha="right", va="center", fontsize=10.2, fontweight="bold", annotation_clip=False)
        for col, (shape, label) in enumerate(SHAPES.items()):
            ax = axes[row, col]
            for order, color, marker, style, dx in styles:
                one = summary.loc[(process, order)]
                reference = one.loc[("accurate", 0.)]
                curve = one.loc[shape].loc[targets[1:]]
                ax.plot(x[1:]+dx, 100 * curve.exact/curve.n, marker=marker, color=color,
                        ls=style, ms=4.5, lw=1.65)
                ax.plot(x[0]+dx, 100*reference.exact/reference.n, marker=marker, color=color,
                        linestyle="none", ms=4.5)
            ax.axvline(.5, color="#B3BCBF", ls=":", lw=.85)
            ax.set(ylim=(-5, 106), yticks=[0, 50, 100], xlim=(-.38, x[-1]+.29))
            ax.set_xticks(x, ["Acc.", *[f"{t:g}" for t in targets[1:]]])
            if row == 0:
                ax.set_title(f"{label} ({shape})", fontsize=12)
            _trim(ax)
    fig.legend(handles=[Line2D([], [], color=c, ls=s, marker=m,
                               label="GC(1) · one previous step" if p == 1 else "GC(2) · two previous steps")
                        for p, c, m, s, _ in styles], loc="upper center", bbox_to_anchor=(.55, .995),
               ncol=2, frameon=False, columnspacing=2.7)
    fig.supylabel("Exact recovery (% of requested inputs)", x=.007, fontsize=11)
    fig.supxlabel("Target RMS age error per record (years)", x=.55, y=.025, fontsize=11)
    lead = "The same dated records can yield different recovery curves when Granger uses two past time steps."
    caption = ("Read across a row to compare shapes of uncertainty in one simulated system. Every panel "
               "compares the two fixed orders on identical inputs. GC(1) includes the preceding 20-year step. "
               "GC(2) includes both 20 and 40 years of history and jointly tests the two source lags, "
               "conditioning on both lags of the target. The separate points at Acc. give each order’s own "
               "accurate-date reference, repeated across the row. Small horizontal offsets separate overlapping "
               "symbols. Exact recovery requires X → Y alone in the two coupled systems and no cross-variable "
               "arrow in the independent system. Failed or unresolved cases stay in the denominator and do "
               "not count as exact. Jitter combines JA/JA and JB/JB.")
    return fig, axes, lead, caption


def plot_order_sensitivity(cases, *, output_dir, notes_dir, data_dir):
    """Export three figure pairs from one registered decision per input and fixed order."""
    if cases.duplicated(["order", "case_id"]).any() or not cases.groupby("case_id").order.nunique().eq(2).all():
        raise ValueError("The figures require both fixed orders on the same requested inputs.")
    if set(cases.order) != {1, 2} or set(cases.pair) != set(PAIR_GROUP):
        raise ValueError("Expected orders one and two and the five main X/Y shape pairs plus accurate dates.")
    grouped = cases.assign(shape=cases.pair.map(PAIR_GROUP)).groupby(
        ["process", "order", "shape", "target_rms_years"], sort=True)
    summary = grouped.agg(n=("case_id", "size"), exact=("correct_graph", "sum"), reverse=("y_to_x", "sum"))
    targets = np.sort(cases.target_rms_years.unique())
    strata = summary.loc[("linear", 1)]
    sample = (f"Each system has {int(strata.loc[('accurate', 0.), 'n'])} accurate-date runs. "
              f"Each perturbed level includes {int(strata.loc[('C', targets[1]), 'n'])} inputs per "
              f"non-jitter shape and {int(strata.loc[('J', targets[1]), 'n'])} across both jitter placements.")
    plots = [
        ("00_why_exact_recovery_rises_under_constant_uncertainty",
         _constant_outcomes(cases, targets, cases.attrs["alpha"], cases.attrs["n_grid"])),
        ("01_false_reverse_arrows_by_uncertainty_shape", _reverse_by_shape(summary, targets)),
        ("02_exact_recovery_with_one_or_two_lags", _recovery_by_order(summary, targets)),
    ]
    names = []
    for stem, (fig, axes, lead, body) in plots:
        details = sample if not stem.startswith("00_") else (
            f"Accurate dates have {int(strata.loc[('accurate', 0.), 'n'])} runs per system. "
            f"Each C/C target contains {int(strata.loc[('C', targets[1]), 'n'])} requested inputs per system.")
        names.append(export_figure(fig, axes, Path(output_dir), stem, lead, f"{lead} {body} {details}",
                                   data_dir, Path(notes_dir)))
    return names
