"""Causal outcomes across completed magnitude levels of the bivariate study."""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


METHODS = {"PCMCI+": "PCMCI+", "LKIF": "Liang–Kleeman", "GC": "Granger", "CCM": "CCM with lag screen"}
SYSTEMS = {
    "linear": "Linear response · X drives Y",
    "nonlinear": "Saturating response · X drives Y",
    "independent": "Independent records · no link",
}
PAIR_FAMILIES = {
    "accurate": "accurate", "CC": "constant", "LL": "linear_with_age", "EE": "exponential_with_age",
    "JAJA": "aligned", "JBJB": "aligned", "JAJB": "separate", "JBJA": "separate",
    "CJA": "local_on_y", "CJB": "local_on_y", "JAC": "local_on_x", "JBC": "local_on_x",
}
# Label, colour, marker and line style. The symbols also distinguish coincident lines.
STYLES = {
    "constant": ("Constant", "#216881", "o", "-"),
    "linear_with_age": ("Linear rise with age", "#1C785D", "s", "--"),
    "exponential_with_age": ("Exponential rise with age", "#705491", "^", "-."),
    "aligned": ("Localized in matching intervals", "#A9501F", "D", ":"),
    "separate": ("Localized in separate intervals", "#176683", "o", "-"),
    "local_on_y": ("Constant on X · localized on Y", "#176683", "o", "-"),
    "local_on_x": ("Localized on X · constant on Y", "#A34B26", "s", "--"),
}
OUTCOMES = ["x_to_y", "y_to_x", "unresolved", "failed", "correct_graph"]
COUNTS = OUTCOMES + ["usable_x_to_y", "usable_y_to_x", "usable_both", "both_arrows"]
KEYS = ["process", "method", "level", "target_rms_years", "condition"]


def _frequency_table(states):
    """Count all requested cases, keeping matched history contrasts identifiable."""
    if states["pending"].any() or states.duplicated(["case_id", "method"]).any():
        raise ValueError("Magnitude outcomes require one completed decision per requested method and case.")
    frame = states.copy()
    frame["condition"] = frame["pair"].map(PAIR_FAMILIES)
    if frame["condition"].isna().any():
        raise ValueError("Unknown X/Y shape pair in magnitude outcomes.")
    frame["usable_both"] = frame["usable_x_to_y"] & frame["usable_y_to_x"]
    frame["both_arrows"] = frame["x_to_y"] & frame["y_to_x"]
    metrics = {"n_requested": ("case_id", "size")}
    metrics.update({f"n_{field}": (field, "sum") for field in COUNTS})
    by_history = frame.groupby(KEYS + ["history"], as_index=False, observed=True).agg(**metrics)
    pooled = frame.groupby(KEYS, as_index=False, observed=True).agg(**metrics)
    pooled["history"] = "all"
    result = pd.concat([by_history, pooled], ignore_index=True)
    index = ["history", "process", "method", "level", "target_rms_years"]
    for first, second, contrast in [
        ("aligned", "separate", "aligned_minus_separate"),
        ("local_on_y", "local_on_x", "local_on_y_minus_local_on_x"),
    ]:
        a = result[result.condition == first].set_index(index)
        b = result[result.condition == second].set_index(index)
        if not a.index.equals(b.index):
            b = b.reindex(a.index)
        if b["n_requested"].isna().any():
            raise ValueError(f"Missing comparison partner for {contrast}.")
        differences = pd.DataFrame(index=a.index)
        for field in OUTCOMES:
            numerator = f"n_{field}"
            differences[f"delta_{field}_pp"] = 100 * (
                a[numerator] / a["n_requested"] - b[numerator] / b["n_requested"]
            )
        select = result.condition == first
        result.loc[select, "contrast"] = contrast
        indices = pd.MultiIndex.from_frame(result.loc[select, index])
        for column in differences:
            result.loc[select, column] = differences[column].reindex(indices).to_numpy()
    return result


def _panel(ax, pooled, process, method, conditions, metric, targets):
    from matplotlib.transforms import ScaledTranslation

    rows = pooled.loc[(pooled.process == process) & (pooled.method == method)]
    baseline = rows.loc[rows.condition == "accurate"].iloc[0]
    baseline_pct = 100 * baseline["n_" + metric] / baseline.n_requested
    ax.plot([0], [baseline_pct], marker="D", color="black", ms=5, clip_on=False, zorder=6)
    # Only the symbols move a few display points. Lines retain the actual target-year coordinates.
    offsets = np.linspace(-5, 5, len(conditions))
    for dx, condition in zip(offsets, conditions):
        row = rows.loc[rows.condition == condition].set_index("target_rms_years").loc[targets]
        percent = 100 * row["n_" + metric] / row.n_requested
        _, color, marker, linestyle = STYLES[condition]
        ax.plot([0, *targets], [baseline_pct, *percent], lw=1.6, color=color, ls=linestyle)
        shifted = ax.transData + ScaledTranslation(dx / 72, 0, ax.figure.dpi_scale_trans)
        ax.plot(targets, percent, ls="none", marker=marker, ms=4.4, color=color,
                mec="white", mew=.38, transform=shifted, zorder=5, clip_on=False)
    ax.set_xticks([0, *targets], ["0", *[f"{v:g}" for v in targets]])
    ax.set_xlim(-.055 * targets[-1], 1.065 * targets[-1])
    ax.set_ylim(-6, 106)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DFE3E4", lw=.7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9)


def _legend(fig, conditions, y, columns):
    handles = [Line2D([], [], color="black", marker="D", ls="none", ms=5, label="Accurate dates")]
    for cond in conditions:
        label, color, marker, style = STYLES[cond]
        handles.append(Line2D([], [], color=color, marker=marker, ls=style, label=label, ms=5))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, y),
               frameon=False, ncol=columns, fontsize=9, handlelength=2.4, columnspacing=1.5)


def _denominators(pooled, conditions):
    text = []
    for condition, label in conditions:
        counts = pooled.loc[pooled.condition == condition, "n_requested"]
        nmin, nmax = int(counts.min()), int(counts.max())
        amount = str(nmin) if nmin == nmax else f"{nmin}–{nmax}"
        text.append(f"{amount} {label}")
    return "  ·  ".join(text)


def plot_magnitude_results(tables, *, data_dir, output_dir, metadata_dir, export):
    """Render absolute frequencies once the caller has verified complete planned coverage."""
    from toolbox.shape_figure_export import figure_metadata_directory

    counts = _frequency_table(tables["states"])
    sidecars = figure_metadata_directory(data_dir, metadata_dir)
    sidecars.mkdir(parents=True, exist_ok=True)
    counts.to_csv(sidecars / "magnitude_outcome_counts.csv", index=False)
    pooled = counts.loc[counts.history == "all"]
    targets = sorted(pooled.loc[pooled.level > 0, "target_rms_years"].unique())
    n_histories = tables["states"].history.nunique()
    direction = (
        "Frequencies use all requested inputs. Each chronology realization within a history shares its "
        "generating process and observed age estimate with the other members for that record, "
        "shape of uncertainty and window placement. "
        f"The experiment has {n_histories} independent history/observed-age blocks. "
        "The zero-year diamond is the accurate-age reference. Points lie at the tested target errors. "
        "The symbols are offset slightly to separate coincident lines. "
        "Joining lines guide the eye between tested levels."
    )
    conditions = ["constant", "linear_with_age", "exponential_with_age", "aligned"]
    denominator_line = _denominators(pooled, [
        ("accurate", "accurate"), ("constant", "per distributed shape"), ("aligned", "for matching localized windows"),
    ])
    out = []
    for number, (process, truth) in enumerate(SYSTEMS.items(), 5):
        independent = process == "independent"
        heading = "Do independent records still appear unconnected?" if independent else (
            "Does the one-way link survive larger dating errors?"
        )
        response = "No arrow in either direction" if independent else "X → Y only"
        fig, axes = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(11.2, 7.3))
        fig.subplots_adjust(left=.1, right=.972, top=.72, bottom=.18, hspace=.48, wspace=.17)
        fig.suptitle(heading, fontsize=18, fontweight="bold", y=.985)
        fig.text(.5, .904, f"{truth}   |   Correct decision = {response}, with no unresolved link",
                 ha="center", fontsize=11.5)
        _legend(fig, conditions, .866, 3)
        for ax, method in zip(axes.flat, METHODS):
            _panel(ax, pooled, process, method, conditions, "correct_graph", targets)
            ax.set_title(METHODS[method], fontweight="bold", fontsize=12)
        fig.supylabel("Correct decisions (% of requested inputs)", x=.025, y=.45, fontsize=12)
        fig.supxlabel("Overall dating-error target (years RMS)", y=.083, fontsize=12)
        fig.text(.5, .023, f"Requested inputs per system and method   |   {denominator_line}",
                 ha="center", fontsize=9.5)
        title = f"Dating-error magnitude and correct decisions for the {process} system"
        caption = (
            f"{truth}. Each panel shows a method applied to the same shape of uncertainty in X and Y. For the localized shape, "
            "the two matching placements are pooled. Exact recovery requires the correct set of arrows, "
            f"no unresolved evidence and usable decisions in both directions. {direction}"
        )
        stem = f"{number:02d}_{process}_shape_response"
        out.append(export(fig, axes, output_dir, stem, title, caption, data_dir, metadata_dir))

    comparisons = [
        ("08_overlap_across_levels", ["aligned", "separate"], "correct_graph",
         "Do shared well-dated intervals help as dating error grows?",
         "Both records have the localized shape of uncertainty. The shape pairs differ in where their windows fall.",
         "Correct decisions (% of requested inputs)",
         "The two placements with coincident windows and the two placements with disjoint windows are each "
         "pooled. Overlap refers to window locations. The age errors in X and Y remain independent. "
         "A correct decision has only X to Y in the coupled systems or neither arrow in the independent "
         "system, with both directions usable and no unresolved evidence."),
        ("09_assignment_across_levels", ["local_on_y", "local_on_x"], "y_to_x",
         "Does the placement of local errors produce a false Y → X arrow?",
         "Y never drives X in these systems. A larger fraction means more false Y → X arrows.",
         "False Y → X arrows (% of requested inputs)",
         "One group of shape pairs assigns the constant shape to X and the localized shape to Y. The other "
         "group exchanges those assignments. Each group pools both placements of the localized shape. "
         "A Y-to-X arrow may coexist with a true forward arrow or an unresolved link. The sidecar provides "
         "the number with both arrows and the number with an unresolved link."),
    ]
    for stem, families, metric, heading, subtitle, ylabel, detail in comparisons:
        fig, axes = plt.subplots(3, 4, sharex=True, sharey=True, figsize=(14.5, 8))
        fig.subplots_adjust(left=.216, right=.975, top=.75, bottom=.15, hspace=.44, wspace=.16)
        fig.suptitle(heading, y=.983, fontsize=18, fontweight="bold")
        fig.text(.5, .916, subtitle, ha="center", fontsize=11.5)
        _legend(fig, families, .885, 3)
        for row, process in enumerate(SYSTEMS):
            for column, method in enumerate(METHODS):
                ax = axes[row, column]
                _panel(ax, pooled, process, method, families, metric, targets)
                if row == 0:
                    ax.set_title(METHODS[method], fontsize=12, fontweight="bold")
                if column == 0:
                    label, truth = SYSTEMS[process].split(" · ")
                    ax.text(-.27, .5, f"{label}\n{truth}", transform=ax.transAxes, va="center", ha="right",
                            fontsize=10.5, fontweight="bold")
        fig.supylabel(ylabel, x=.008, y=.45, fontsize=12)
        fig.supxlabel("Overall dating-error target (years RMS)", y=.07, fontsize=12)
        denominator_line = _denominators(pooled, [("accurate", "accurate"), (families[0], "per group of shape pairs")])
        fig.text(.5, .016, f"Requested inputs per system and method   |   {denominator_line}",
                 ha="center", fontsize=9.5)
        out.append(export(fig, axes, output_dir, stem, heading, f"{detail} {direction}", data_dir, metadata_dir))
    return out

