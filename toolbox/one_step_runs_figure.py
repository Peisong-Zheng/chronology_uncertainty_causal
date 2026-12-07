"""Show the innovations and simulated values in independent runs of the linear system."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from toolbox.shape_input_figures import RUST, TEAL, _trim


def runs_figure(cases, data_dir, settings):
    """Compare the same interval of the first three accurately dated linear runs."""
    references = cases.loc[cases.process.eq("linear") & cases.level.eq(0)].sort_values("history")
    if references.empty or references.history.duplicated().any():
        raise ValueError("The figure needs one accurate-date reference per linear system run.")
    examples = references.head(3)
    n_examples = len(examples)
    source = Path(data_dir) / "generated"
    midpoint = (settings["analysis_old"] + settings["analysis_young"]) / 2
    half_width = min(.5, (settings["analysis_old"] - settings["analysis_young"]) / 2)
    old, young = midpoint + half_width, midpoint - half_width
    fig, axes = plt.subplots(2, n_examples, figsize=(4.05 * n_examples + .5, 5.5),
                             sharex=True, sharey="row", squeeze=False)
    fig.subplots_adjust(left=.078, right=.985, bottom=.21, top=.89, wspace=.15, hspace=.30)
    for column, row in enumerate(examples.itertuples()):
        stem = f"h{row.history}_linear"
        truth = json.loads((source / f"{stem}_truth.json").read_text(encoding="utf-8"))
        if truth["coupling_form"] != "linear" or truth["edges"] != [["x", "y"]]:
            raise ValueError("The saved system must have a linear X to Y link.")
        series = pd.read_csv(source / f"{stem}.csv", float_precision="round_trip")
        age, x, y = series[["age", "x", "y"]].to_numpy().T
        steps = np.flatnonzero((age <= old + 1e-10) & (age >= young - 1e-10))
        lag = truth["lag_steps"]
        steps = steps[steps >= lag]
        if len(steps) < 2:
            raise ValueError("The selected interval must have two or more complete linear updates.")
        # The innovation is the part of each saved value left after the known update terms.
        u = x[steps] - truth["ar_x"] * x[steps - 1]
        v = (y[steps] - truth["ar_y"] * y[steps - 1]
             - truth["coupling"] * x[steps - lag] / truth["driver_std"])
        noise, signal = axes[:, column]
        noise.set_title(f"Run {row.history + 1}", fontsize=14, fontweight="bold", pad=10)
        noise.scatter(age[steps], u, s=16, color=TEAL, zorder=2)
        noise.scatter(age[steps], v, s=22, marker="^", facecolors="none", edgecolors=RUST,
                      linewidths=1, zorder=3)
        signal.plot(age[steps], x[steps], color=TEAL, linewidth=1.75)
        signal.plot(age[steps], y[steps], color=RUST, linewidth=1.75, linestyle="--")
        for ax in (noise, signal):
            ax.axhline(0, color="#B1BBBF", linewidth=.7, zorder=0)
            ax.set_xlim(old, young)
            _trim(ax)
    axes[0, 0].set_ylabel("Random innovation\n(model units)", fontsize=11)
    axes[1, 0].set_ylabel("Simulated value\n(model units)", fontsize=11)
    fig.supxlabel("True age (kyr BP)", y=.11, fontsize=11)
    fig.legend(handles=[
        Line2D([], [], color=TEAL, marker="o", markersize=4, label="X (driver)"),
        Line2D([], [], color=RUST, linestyle="--", marker="^", markerfacecolor="none",
               markersize=5, label="Y (response)"),
    ], loc="lower center", bbox_to_anchor=(.53, .013), frameon=False, ncol=2, fontsize=11)

    title = "Each simulation run draws new background fluctuations for the same linear system."
    seeds = ", ".join(str(seed) for seed in examples.process_seed)
    caption = (f"Each column follows one run over the same {old:g}–{young:g} kyr BP interval on its true "
               f"chronology. The upper row shows the random amount added to X and to Y at each "
               f"{1000 * truth['dt']:g}-year step. These independent Gaussian innovations have mean zero and "
               f"fixed standard deviations of {truth['noise_std'][0]:.3f} for X and {truth['noise_std'][1]:.3f} "
               f"for Y. The seeds for the columns, from left to right, are {seeds}. Each plotted innovation "
               "is recovered from the saved record by subtracting its known memory and forcing terms. "
               "The lower row shows the resulting X and Y values. Within each column, this one pair of "
               f"simulated records supplies the values for all {settings['n_members']} chronology draws per shape pair. "
               "Figure 10 follows those date draws in the first run.")
    return "09_how_three_simulation_runs_are_generated", fig, axes, title, caption
