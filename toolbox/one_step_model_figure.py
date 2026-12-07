"""Show the simulated causal links and equilibrium responses before re-dating."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from toolbox.shape_input_figures import RUST, TEAL, _trim


def model_truth_figure(data_dir):
    """Draw the three systems using the truth metadata saved by generate_process."""
    data_dir = Path(data_dir)
    science = json.loads((data_dir / "parameters.json").read_text(encoding="utf-8"))["science"]
    systems = {}
    for name in ("linear", "nonlinear", "independent"):
        # Every run contributes the same mechanism to this schematic.
        truth_files = [data_dir / "generated" / f"h{run}_{name}_truth.json"
                       for run in range(len(science["process_seeds"]))]
        runs = [json.loads(path.read_text(encoding="utf-8")) for path in truth_files]
        if any(truth != runs[0] for truth in runs[1:]):
            raise ValueError(f"The saved {name} runs use different generating models.")
        truth = runs[0]
        expected_edges = [] if name == "independent" else [["x", "y"]]
        expected_form = "nonlinear" if name == "nonlinear" else "linear"
        if truth["edges"] != expected_edges or truth["coupling_form"] != expected_form:
            raise ValueError(f"The saved truth differs from the plotted {name} model.")
        systems[name] = truth

    reference = systems["linear"]
    shared = ("dt", "lag_steps", "lag", "ar_x", "ar_y", "driver_std",
              "x_ar_decay_time", "y_intrinsic_ar_decay_time")
    if any(truth[key] != reference[key] for truth in systems.values() for key in shared):
        raise ValueError("The system diagram requires common time steps, delays, memories and driver scale.")

    fig, axes = plt.subplots(2, 3, figsize=(12.2, 5.5), height_ratios=[.62, 1])
    z = np.linspace(-3, 3, 301)
    limit = 0.0
    for column, (name, truth) in enumerate(systems.items()):
        scheme, curve = axes[:, column]
        scheme.set(xlim=(0, 1), ylim=(0, 1))
        scheme.set_axis_off()
        scheme.set_title(name.capitalize(), fontsize=14, fontweight="bold")
        for x, label, color in ((.18, "X", TEAL), (.82, "Y", RUST)):
            scheme.text(x, .56, label, ha="center", va="center", fontsize=16,
                        bbox=dict(boxstyle="circle,pad=.40", fc="white", ec=color, lw=2.0))
        if truth["edges"]:
            scheme.annotate("", xy=(.73, .56), xytext=(.27, .56),
                            arrowprops=dict(arrowstyle="-|>", color="black", lw=1.7, mutation_scale=14))
            scheme.text(.5, .76, f"{1000 * truth['lag']:g}-year delay", ha="center", fontsize=10)
        else:
            scheme.text(.5, .56, "No X–Y link", va="center", ha="center", fontsize=10)
        scheme.text(.5, .12, rf"$c={truth['coupling']:.4g},\quad K={truth['coupling_gain']:g}$",
                    ha="center", fontsize=11)

        driver = z
        formula = r"$g(X)=z$"
        if name == "nonlinear":
            scale = truth["coupling_transform_std"]
            driver = np.tanh(2 * z) / scale
            formula = rf"$g(X)=\tanh(2z)/{scale:.3f}$"
        response = truth["coupling_gain"] * driver
        limit = max(limit, np.max(np.abs(response)))
        curve.axhline(0, color="#CCCCCC", lw=.8, zorder=0)
        curve.axvline(0, color="#CCCCCC", lw=.8, zorder=0)
        curve.plot(z, response, color=TEAL if truth["edges"] else "#414141", lw=2.4)
        curve.set_title(formula if truth["edges"] else "No forced response", fontsize=12, pad=8)
        curve.set(xlim=(-3, 3), xticks=np.arange(-3, 4), xlabel=r"Held driver  $z=X/S_X$")
        _trim(curve)
    for ax in axes[1]:
        ax.set_ylim(-1.10 * limit, 1.10 * limit)
    axes[1, 0].set_ylabel("Equilibrium mean of Y (model units)")
    fig.subplots_adjust(left=.076, right=.986, top=.92, bottom=.22, wspace=.23, hspace=.38)
    fig.text(.52, .042,
             r"$X_t=a_X X_{t-1}+u_t$" + "       " +
             r"$Y_t=a_Y Y_{t-1}+c\,g(X_{t-L})+v_t$" + "       " +
             r"$K=c/(1-a_Y)$" + "       " + r"$\overline{Y}=K\,g(X)$",
             ha="center", va="center", fontsize=12)

    summary = "X drives Y in the linear and nonlinear systems, while the independent system has no link between X and Y."
    caption = (f"{summary} Panels (a–c) show the prescribed links before any ages are perturbed. "
               f"Each step spans {1000*reference['dt']:g} years. The delay L in the coupled systems is "
               f"{reference['lag_steps']} step{'s' if reference['lag_steps'] != 1 else ''}. "
               f"At each step X retains {100*reference['ar_x']:.1f}% of its previous value and Y retains "
               f"{100*reference['ar_y']:.1f}%, giving intrinsic memory times of "
               f"{1000*reference['x_ar_decay_time']:g} and {1000*reference['y_intrinsic_ar_decay_time']:g} years. "
               "The terms u and v are independent, zero-mean Gaussian disturbances. "
               "Panels (d–f) show the long-run mean of Y when X is held at a fixed value. The horizontal axis "
               "gives this X value in units of its theoretical standard deviation. "
               "The per-step coupling c and Y’s memory determine the long-run gain K. The response rises "
               "linearly in (d), levels off at large positive and negative X in (e), and stays at zero in (f).")
    return "00_model_truth", fig, axes, summary, caption
