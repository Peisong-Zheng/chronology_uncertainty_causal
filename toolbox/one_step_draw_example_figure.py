"""Illustrate direct draws of paired chronologies using a saved linear-system run."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
import numpy as np

from toolbox.shape_input_figures import COLORS, INK, RUST, TEAL, _package, _trim


def draw_example_figure(cases, packages, envelopes, data_dir, settings):
    level = settings["main_level"]
    run = int(cases.history.min())
    old, young = settings["analysis_old"], settings["analysis_young"]
    records = cases.loc[cases.history.eq(run) & cases.process.eq("linear") &
                        cases.level.eq(level) & cases.pair.eq("LL")].sort_values("member")
    requested = len(records)
    # Show at most ten examples so the draw numbers remain readable in larger experiments.
    shown = records.iloc[:10]
    envelope = envelopes.loc[envelopes.level.eq(level) & envelopes["shape"].eq("L")]
    fields = ("age_true", "ages")
    age, x_dates = _package(packages, Path(data_dir), run, "x", level, "L", fields=fields)
    y_age, y_dates = _package(packages, Path(data_dir), run, "y", level, "L", fields=fields)
    if not np.array_equal(age, y_age):
        raise ValueError("This illustration requires matching true ages for X and Y.")
    inside = (age >= young - 1e-9) & (age <= old + 1e-9)
    # Fix the example by its true age before reading any of the sampled shifts.
    sample = np.flatnonzero(inside)[np.argmin(np.abs(age[inside] - 20))]
    true_kyr = age[sample]
    true_years = 1000 * true_kyr
    usable = shown.loc[shown.input_status.eq("ok"), "member"].to_numpy(dtype=int)
    age_label = f"{true_years:,.0f}"
    example_age = ""

    fig = plt.figure(figsize=(11.6, 6.2))
    grid = fig.add_gridspec(2, 2, width_ratios=(1.25, 1), left=.082, right=.97,
                            bottom=.19, top=.925, wspace=.32, hspace=.53)
    shape_ax = fig.add_subplot(grid[0, 0])
    shift_ax = fig.add_subplot(grid[1, 0], sharex=shape_ax)
    pair_ax = fig.add_subplot(grid[:, 1])
    for ax in (shape_ax, shift_ax, pair_ax):
        _trim(ax)
    age_ticks = sorted({young, true_kyr, (young + old) / 2, old}, reverse=True)
    for ax in (shape_ax, shift_ax):
        ax.set_xticks(age_ticks)
        ax.set_xlim(old, young)
        ax.axvline(true_kyr, color="#62686B", lw=1, ls=":", zorder=1)

    shape_ax.set_title("Set the size of possible age shifts", loc="left", fontsize=12, pad=7)
    shape_ax.plot(envelope.age_kyr, envelope.proposal_sd_years, color=COLORS["L"], lw=2)
    shape_ax.set(ylim=(0, None), ylabel="Local standard\ndeviation (years)")
    shape_ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    shape_ax.text(.98, .88, "Linear shape for both records", transform=shape_ax.transAxes,
                  ha="right", va="top", fontsize=9.5)
    shape_ax.set_xlabel("True age (kyr BP)")

    shift_ax.set_title("Draw independent age shifts for X and Y", loc="left", fontsize=12, pad=7)
    shift_ax.axhline(0, lw=.7, color="#777C80")
    shift_ax.set(xlabel="True age (kyr BP)", ylabel="Assigned age minus\ntrue age (years)")
    pair_ax.set_title("Pair the dates by draw number", loc="left", fontsize=12, pad=7)
    pair_ax.axvline(true_years, color="#62686B", ls=":", lw=1.2, label="True age")
    pair_ax.set(xlabel=f"Assigned age of the {age_label} yr BP sample (yr BP)", ylabel="Draw number")
    pair_ax.set_yticks(shown.member + 1)
    pair_ax.set_ylim(len(shown) + .6, .4)
    pair_ax.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
    pair_ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    pair_ax.grid(axis="y", color="#DFE3E5", linewidth=.55)

    if usable.size:
        first = usable[0]
        pair_ax.axhspan(first + .68, first + 1.32, color="#EDF3F5", zorder=0)
        for name, dates, color, marker in [("X", x_dates, TEAL, "o"), ("Y", y_dates, RUST, "^")]:
            shift = 1000 * (dates[first] - age)
            shift_ax.plot(age[inside], shift[inside], lw=1.35, color=color, label=f"{name}, draw {first + 1}")
            shift_ax.scatter(true_kyr, shift[sample], color=color, marker=marker, edgecolors="white",
                             linewidths=.7, s=53, zorder=3)
            pair_ax.scatter(1000 * dates[usable, sample], usable + 1, label=name, color=color,
                            marker=marker, edgecolors="white", linewidths=.65, s=57, zorder=3)
        shift_ax.legend(loc="upper right", frameon=False, fontsize=9)
        example_age = (f" In draw {first + 1}, a sample truly {age_label} years old is assigned "
                       f"{1000 * x_dates[first, sample]:,.0f} yr BP in X and "
                       f"{1000 * y_dates[first, sample]:,.0f} yr BP in Y.")
    else:
        shift_ax.text(.5, .5, "No usable paired draw", ha="center", transform=shift_ax.transAxes)
    pair_ax.invert_xaxis()
    pair_ax.legend(loc="upper center", bbox_to_anchor=(.5, -.14), ncol=3, frameon=False, fontsize=9.5)

    counts = (f"All {requested} requested pairs are shown." if len(usable) == requested else
              f"The panel displays the first {len(shown)} of {requested} requested draw numbers. "
              f"{len(usable)} of those rows have both dated records available.")
    title = "Each chronology draw gives the same simulated X and Y values a new pair of age scales."
    caption = (f"The example uses run {run + 1} of the linear X → Y system and the L/L shape pair. "
               "In (a), the linear shape sets the standard deviation of proposed age shifts at each age. "
               "For each record, draw a smooth Gaussian curve with unit standard deviation and multiply by "
               "the local standard deviation in (a). Panel (b) shows the resulting shifts for one paired "
               "draw. Add each shift directly to the true age. Positive shifts assign older ages. Keep each "
               f"whole chronology that preserves sample order and covers {old:g}–{young:g} kyr BP. "
               "The dotted lines in (a) and (b) mark the sample examined in (c)."
               f"{example_age} In (c), each row pairs the same numbered accepted X and Y draws. "
               f"Each complete row supplies one full pair of time series for causal analysis. {counts}")
    return ("10_how_ten_chronology_draws_are_generated", fig, [shape_ax, shift_ax, pair_ax],
            title, caption)
