"""CCM reconstruction and direction recovery along the process-memory sweeps."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from toolbox.bivariate import write_table
from toolbox.shape_figure_export import export_figure


MEMORY = ["memory_x_years", "memory_y_years"]
GROUP = [*MEMORY, "process", "pair"]
SYSTEM_NAMES = {"linear": "Linear X → Y", "nonlinear": "Nonlinear X → Y",
                "independent": "Independent X and Y"}
# Concentric symbols keep coincident results visible. Accurate dates form the outer ring.
DATES = {
    "accurate": ("Accurate dates", "#202124", "-", "o", 9.0),
    "CC": ("Constant (C/C)", "#137E82", "--", "s", 5.9),
    "JAJA": ("Localized (JA/JA)", "#B44B2D", ":", "D", 3.4),
}
BRANCHES = ("x", "y", "both")


def _directional_decisions(edges):
    keys = [*MEMORY, "process", "pair", "history", "member", "case_id"]
    if set(edges["method"]) != {"CCM"}:
        raise ValueError("Memory figures require CCM evidence only.")
    if edges["status"].eq("pending").any():
        raise ValueError("Complete the requested CCM fits before plotting their outcomes.")
    if set(edges["pair"]) != set(DATES) or set(edges["process"]) != set(SYSTEM_NAMES):
        raise ValueError("Expected accurate dates, C/C and JA/JA in all three process forms.")
    directions = {}
    for source, target, name in [("x", "y", "forward"), ("y", "x", "reverse")]:
        rows = edges.loc[edges.source.eq(source) & edges.target.eq(target)].set_index(keys)
        if not rows.index.is_unique:
            raise ValueError("More than one native CCM result for a case and direction.")
        ok = rows.status.eq("ok")
        usable = ok & rows.edge_detected.notna()
        # A usable forward direction can coexist with unresolved reverse timing.
        values = pd.DataFrame({
            "usable": usable,
            "detected": usable & rows.edge_detected.astype("boolean").fillna(False),
            "raw_pass": ok & rows.raw_edge_detected.astype("boolean").fillna(False),
            "unresolved": ok & rows.unoriented.astype("boolean").fillna(False),
            "rho": rows.score.where(ok & np.isfinite(rows.score)),
            "future_fraction": rows.lag_future_fraction.where(ok),
        })
        directions[name] = values.add_prefix(name + "_")
    if (len(edges) != 2 * len(directions["forward"])
            or not directions["forward"].index.difference(directions["reverse"].index).empty
            or len(directions["forward"]) != len(directions["reverse"])):
        raise ValueError("Each requested CCM input must have both directional rows.")
    cases = directions["forward"].join(directions["reverse"], validate="one_to_one").reset_index()
    cases["failed"] = ~(cases.forward_usable & cases.reverse_usable)
    cases["unresolved"] = cases.forward_unresolved | cases.reverse_unresolved
    cases["any_arrow"] = cases.forward_detected | cases.reverse_detected
    cases["exact"] = (~cases.failed & ~cases.unresolved & ~cases.reverse_detected
                      & cases.forward_detected.eq(cases.process.ne("independent")))
    return cases


def _summarize(cases, groups):
    flags = ["exact", "failed", "unresolved", "any_arrow", "forward_raw_pass", "reverse_raw_pass",
             "forward_detected", "reverse_detected", "forward_unresolved", "reverse_unresolved"]
    by = cases.groupby(groups, sort=True)
    counts = by[flags].sum().astype(int).add_prefix("n_")
    counts["n_requested"] = by.size()
    for flag in flags:
        counts[flag + "_pct"] = 100 * counts["n_" + flag] / counts.n_requested
    counts["forward_rho_mean"] = by.forward_rho.mean()
    counts["forward_rho_n"] = by.forward_rho.count()
    counts["reverse_rho_mean"] = by.reverse_rho.mean()
    counts["reverse_rho_n"] = by.reverse_rho.count()
    counts["reverse_future_fraction_mean"] = by.reverse_future_fraction.mean()
    counts["reverse_future_fraction_n"] = by.reverse_future_fraction.count()
    return counts.reset_index()


def _branch_conditions(frame, branch, reference):
    tx, ty = reference
    fraction_x, fraction_y = frame.memory_x_years / tx, frame.memory_y_years / ty
    if branch == "x":
        selected, fraction = np.isclose(fraction_y, 1), fraction_x
    elif branch == "y":
        selected, fraction = np.isclose(fraction_x, 1), fraction_y
    else:
        selected, fraction = np.isclose(fraction_x, fraction_y), fraction_x
    return frame.loc[selected].assign(fraction=fraction[selected]).sort_values("fraction")


def _style_axis(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=9, colors="black")
    ax.grid(axis="y", color="#DCE1E4", linewidth=.6)
    ax.set_axisbelow(True)


def _lines(ax, rows, metric):
    for pair, (_, color, ls, marker, size) in DATES.items():
        subset = rows.loc[rows.pair.eq(pair)].sort_values("fraction")
        fill = color if pair == "JAJA" else "none"
        ax.plot(100 * subset.fraction, subset[metric], color=color, linestyle=ls, lw=1.7,
                marker=marker, markersize=size, markeredgewidth=1.35, markerfacecolor=fill,
                solid_capstyle="round", clip_on=False, zorder=3)


def _memory_ticks(ax, rows, branch, labels):
    grid = rows.drop_duplicates(MEMORY).sort_values("fraction")
    ticks = 100 * grid.fraction.to_numpy()
    if branch == "both":
        names = [f"{x:g}/{y:g}" for x, y in grid[MEMORY].itertuples(index=False, name=None)]
        xlabel = "X / Y memory (years)"
    else:
        names = [f"{n:g}" for n in grid[f"memory_{branch}_years"]]
        xlabel = f"{branch.upper()} memory (years)"
    ax.set_xticks(ticks, names if labels else [""] * len(ticks))
    ax.set_xlim(ticks.min() - 4, ticks.max() + 4)
    if labels:
        if branch == "both":
            ax.tick_params(axis="x", labelrotation=30)
        ax.set_xlabel(xlabel)


def _legend(fig):
    handles = [Line2D([], [], color=color, ls=ls, marker=marker, markersize=size,
                      markerfacecolor=color if pair == "JAJA" else "none", markeredgewidth=1.4,
                      linewidth=1.7, label=label)
               for pair, (label, color, ls, marker, size) in DATES.items()]
    fig.legend(handles=handles, loc="upper center", frameon=False, ncols=3,
               bbox_to_anchor=(.53, .995), handlelength=3, columnspacing=2.5)


def _titles(axes, reference):
    tx, ty = reference
    for ax, title in zip(axes, (f"Vary X · Y fixed at {ty:g} yr",
                               f"Vary Y · X fixed at {tx:g} yr", "Vary X and Y together"),
                         strict=True):
        ax.set_title(title, fontsize=12, pad=10)


def _percent_axis(ax):
    ax.set_ylim(-5, 105)
    ax.set_yticks([0, 25, 50, 75, 100])


def _recovery(summary, reference, data, figures, notes, sampling):
    fig, axes = plt.subplots(2, 3, figsize=(12.4, 6.1))
    fig.subplots_adjust(left=.105, right=.98, bottom=.16, top=.84, hspace=.31, wspace=.26)
    _titles(axes[0], reference)
    for row, process in enumerate(("linear", "nonlinear")):
        for col, branch in enumerate(BRANCHES):
            ax = axes[row, col]
            rows = _branch_conditions(summary.loc[summary.process.eq(process)], branch, reference)
            _style_axis(ax)
            _lines(ax, rows, "exact_pct")
            _percent_axis(ax)
            _memory_ticks(ax, rows, branch, row == 1)
        axes[row, 0].set_ylabel(process.capitalize() + " system\nX → Y alone (%)", labelpad=5)
    _legend(fig)
    independent = summary.loc[summary.process.eq("independent")]
    requested = independent.n_requested.sum()
    correct = independent.n_exact.sum()
    null_result = (f" In the independent control the empty graph was recovered for {correct}/{requested} "
                   "inputs across all memory settings and dating conditions.")
    if correct < requested:
        worst = independent.loc[independent.exact_pct.idxmin()]
        date_name = {"accurate": "accurate dates", "CC": "C/C", "JAJA": "JA/JA"}[worst.pair]
        null_result += (f" The lowest recovery was {worst.n_exact}/{worst.n_requested} at "
                        f"X/Y memory {worst.memory_x_years:g}/{worst.memory_y_years:g} years "
                        f"with {date_name}.")
    linear_cc = summary.loc[summary.process.eq("linear") & summary.pair.eq("CC")]
    shortest = [_branch_conditions(linear_cc, branch, reference).iloc[0] for branch in BRANCHES]
    baseline = _branch_conditions(linear_cc, "y", reference).iloc[-1]
    ratios = [f"{int(r.n_exact)}/{int(r.n_requested)}" for r in [baseline, *shortest]]
    title = (f"With constant uncertainty, linear X → Y recovery is {ratios[0]} at reference memory, "
             f"{ratios[1]} with the shortest X memory, {ratios[2]} with the shortest Y memory "
             f"and {ratios[3]} when both are shortest.")
    caption = (title + " An analysis counts when X → Y is the only detected arrow and neither direction "
               "has unresolved or failed evidence. In the last column "
               "each tick gives X memory followed by Y memory. The rightmost points in all columns reuse "
               "the same reference. Lines join tested settings and concentric symbols show coincident values. "
               + sampling + null_result)
    export_figure(fig, axes, figures, "00_exact_recovery_along_memory_sweeps",
                  title, caption, data, notes)


def _mechanism(summary, reference, threshold, data, figures, notes, sampling):
    fig, axes = plt.subplots(2, 3, figsize=(12.4, 6.1))
    fig.subplots_adjust(left=.105, right=.98, bottom=.16, top=.84, hspace=.31, wspace=.26)
    _titles(axes[0], reference)
    linear = summary.loc[summary.process.eq("linear")]
    scores = linear.forward_rho_mean.dropna()
    rho_min = min(0., np.floor(scores.min() * 4) / 4) if not scores.empty else -1.
    for row, metric in enumerate(("forward_rho_mean", "reverse_unresolved_pct")):
        for col, branch in enumerate(BRANCHES):
            ax = axes[row, col]
            rows = _branch_conditions(linear, branch, reference)
            _style_axis(ax)
            _lines(ax, rows, metric)
            if metric == "forward_rho_mean":
                ax.set_ylim(rho_min - .035, 1.035)
                ax.set_yticks(np.arange(rho_min, 1.01, .25))
            else:
                _percent_axis(ax)
            _memory_ticks(ax, rows, branch, row == 1)
    axes[0, 0].set_ylabel("X reconstructed from Y\nMean CCM skill (ρ)")
    axes[1, 0].set_ylabel("Y → X timing\nUnresolved (%)")
    _legend(fig)
    y_sweep = _branch_conditions(linear.loc[linear.pair.eq("CC")], "y", reference)
    first, last = y_sweep.iloc[-1], y_sweep.iloc[0]
    title = (f"In the linear system under C/C, shortening Y memory from {first.memory_y_years:g} "
             f"to {last.memory_y_years:g} years changes forward CCM skill from {first.forward_rho_mean:.2f} "
             f"to {last.forward_rho_mean:.2f} and unresolved reverse tests from "
             f"{int(first.n_reverse_unresolved)}/{int(first.n_requested)} to "
             f"{int(last.n_reverse_unresolved)}/{int(last.n_requested)}.")
    caption = (title + " In the upper row, ρ is the zero-lag correlation between X and its "
               "reconstruction from the observed states of Y. The mean includes every finite, successful "
               "score, including scores below the surrogate-test threshold. In the lower row, the "
               "denominator is all requested analyses. A reverse test is unresolved if its raw evidence "
               "passes the surrogate test and the lag scan cannot classify its timing. For each input, "
               f"a stable future peak in the reverse test (mean curve and at least {threshold:.0%} of the "
               "sampled-library peaks) excludes Y → X. The plotted percentage counts unresolved inputs. "
               + sampling)
    export_figure(fig, axes, figures, "01_forward_reconstruction_and_reverse_timing",
                  title, caption, data, notes)


def _run_comparison(per_run, reference, data, figures, notes, sampling):
    runs = sorted(per_run.history.unique())
    fig, axes = plt.subplots(2, len(runs), figsize=(3.7 * len(runs) + .6, 5.9), squeeze=False)
    fig.subplots_adjust(left=.105, right=.982, bottom=.12, top=.84, hspace=.26, wspace=.23)
    subset = _branch_conditions(per_run, "y", reference)
    for row, process in enumerate(["linear", "nonlinear"]):
        for col, run in enumerate(runs):
            ax = axes[row, col]
            rows = subset.loc[subset.process.eq(process) & subset.history.eq(run)]
            _style_axis(ax)
            _lines(ax, rows, "exact_pct")
            _percent_axis(ax)
            _memory_ticks(ax, rows, "y", row == 1)
            if row == 0:
                ax.set_title(f"Run {run + 1}", pad=10)
        axes[row, 0].set_ylabel(SYSTEM_NAMES[process] + "\nExact recovery (%)")
    _legend(fig)
    title = "Re-dating is compared against the accurate-date decision within each run as Y memory changes."
    caption = (title + f" X memory stays at {reference[0]:g} years. In each panel the black circle records "
               "one decision on accurate dates, so it is either 0% or 100%. The two colored curves give the "
               "percentage of re-datings of those same climate values that recover X → Y alone. A colored "
               "point below an accurate 100% indicates losses. A colored point above an accurate 0% "
               "indicates that some re-datings recovered the direction. The runs use different background "
               "fluctuations. Within a run, memory settings share the standardized disturbances and the "
               "assigned dates. " + sampling)
    export_figure(fig, axes, figures, "02_redating_within_each_run_as_y_memory_changes",
                  title, caption, data, notes)


def _run2_recovery_intervals(per_run, reference, target_rms, data, figures, notes):
    # Figure 02 panels b and e use history 1 (run 2) along the Y-memory branch.
    subset = _branch_conditions(per_run.loc[per_run.history.eq(1)], "y", reference)
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(6.5, 6.0))
    fig.subplots_adjust(left=.14, right=.97, top=.86, bottom=.10, hspace=.34)
    for ax, process in zip(axes, ("linear", "nonlinear"), strict=True):
        rows = subset.loc[subset.process.eq(process)]
        _style_axis(ax)
        # At coincident intervals, the wider teal stroke and caps remain visible
        # behind the narrower rust stroke. All curves stay on their memory ticks.
        for pair, width, cap, alpha in [("CC", 3, 5.5, .55), ("JAJA", 1.2, 3, .9)]:
            group = rows.loc[rows.pair.eq(pair)].sort_values("fraction")
            x = 100 * group.fraction
            low, high = proportion_confint(group.n_exact.to_numpy(), group.n_requested.to_numpy(),
                                          alpha=.05, method="wilson")
            color = DATES[pair][1]
            ax.vlines(x, 100 * low, 100 * high, color=color, linewidth=width, alpha=alpha, zorder=2)
            for end in (low, high):
                ax.plot(x, 100 * end, linestyle="none", marker="_", markersize=2 * cap,
                        markeredgewidth=width * .7, color=color, alpha=alpha, zorder=2)
        _lines(ax, rows, "exact_pct")
        _percent_axis(ax)
        _memory_ticks(ax, rows, "y", ax is axes[-1])
        ax.set_ylabel("Exact recovery (%)")
        ax.set_title(SYSTEM_NAMES[process], fontsize=12)
    _legend(fig)
    title = "The curves show how often CCM-LS recovers X → Y alone as Y memory changes."
    denominators = subset.loc[subset.pair.isin(["CC", "JAJA"])
                              & subset.process.isin(["linear", "nonlinear"]), "n_requested"].unique()
    draws = f"the {denominators[0]} re-datings" if len(denominators) == 1 else "the re-datings"
    caption = (title + f" X memory is fixed at {reference[0]:g} years. At each Y memory, the black circle "
               "shows the single decision on accurate dates. Each colored marker gives the percentage of "
               + draws + " of that same simulated record pair that recover X → Y with the reverse direction "
               "excluded. Both records have constant uncertainty (C/C) or localized uncertainty in the "
               f"same intervals (JA/JA), targeting {target_rms:g} years RMS per record. The bars span the "
               "pointwise 95% Wilson intervals for repeated re-dating. When every draw recovers the graph, "
               "the marker is at 100% and the bar extends downward. When none does, it extends upward from 0%.")
    export_figure(fig, axes, figures, "03_run2_individual_redating_draws", title, caption, data, notes)


def plot_memory_sweep(edges, data_dir, figure_dir, notes_dir, *, reference=(500, 200), sign_threshold=.90):
    """Summarize native directional decisions and plot recovery across memory settings and runs."""
    data, figures, notes = (Path(p) for p in (data_dir, figure_dir, notes_dir))
    cases = _directional_decisions(edges)
    summary = _summarize(cases, GROUP)
    per_run = _summarize(cases, GROUP + ["history"])
    accurate = per_run.loc[per_run.pair.eq("accurate")].copy()
    if not accurate.n_requested.eq(1).all():
        raise ValueError("Each memory setting must have one accurate-date reference per run and system.")
    keys = [*MEMORY, "process", "history"]
    accurate = accurate[keys + ["n_exact"]].rename(columns={"n_exact": "accurate_exact"})
    changes = per_run.loc[per_run.pair.ne("accurate")].merge(accurate, on=keys, how="left", validate="many_to_one")
    if changes.accurate_exact.isna().any():
        raise ValueError("A re-dated set lacks its matched accurate-date reference.")
    changes["exact_change_pp"] = changes.exact_pct - 100 * changes.accurate_exact
    changes["exact_to_inexact"] = (changes.n_requested - changes.n_exact) * changes.accurate_exact
    changes["inexact_to_exact"] = changes.n_exact * (1 - changes.accurate_exact)
    write_table(summary, notes / "ccm_outcomes_by_memory.csv")
    null_columns = [*MEMORY, "pair", "n_requested", "n_exact", "n_any_arrow", "n_forward_detected",
                    "n_reverse_detected", "n_unresolved", "n_failed"]
    write_table(summary.loc[summary.process.eq("independent"), null_columns],
                notes / "independent_control_by_memory.csv")
    write_table(per_run, notes / "ccm_outcomes_by_memory_and_run.csv")
    write_table(changes[keys + ["pair", "accurate_exact", "n_requested", "n_exact", "exact_change_pp",
                                "exact_to_inexact", "inexact_to_exact"]],
                notes / "paired_redating_changes_by_run.csv")
    targets = edges.loc[edges.pair.ne("accurate"), "target_rms_years"].unique()
    if len(targets) != 1 or not np.isfinite(targets[0]):
        raise ValueError("The memory experiment requires one shared RMS target for re-dating.")
    sampling = (f"Each system has {cases.history.nunique()} independent runs. C/C assigns constant uncertainty "
                "to both records. JA/JA assigns localized uncertainty to the same three intervals in both. "
                f"Each targets {targets[0]:g} years RMS per record with independently drawn X and Y dates.")
    counts = changes.n_requested.unique()
    if len(counts) == 1:
        sampling += f" Each re-dated curve uses {counts[0]} draws per run and setting."
    _recovery(summary, reference, data, figures, notes, sampling)
    _mechanism(summary, reference, sign_threshold, data, figures, notes, sampling)
    _run_comparison(per_run, reference, data, figures, notes, sampling)
    if cases.history.eq(1).any():
        _run2_recovery_intervals(per_run, reference, targets[0], data, figures, notes)
    return summary
