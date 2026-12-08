"""Paired linear common-driver systems and their design figure.

The recurrence, innovation order and warm-up indexing reproduce the archived
03_check_common_driver.py generator. The schematic follows its Figure 00.
"""

import numpy as np
import pandas as pd
from scipy.linalg import solve_discrete_lyapunov


STRUCTURES = ("common_driver_only", "common_driver_plus_direct")
SYSTEM_LABELS = {
    "common_driver_only": "Common driver only",
    "common_driver_plus_direct": "Common driver and direct X → Y",
}


def generate_common_driver(process_seed, structure, settings):
    """Generate a native series and its VAR(1) truth in Z, X, Y matrix order."""
    if structure not in STRUCTURES:
        raise ValueError(f"Unknown common-driver structure: {structure!r}")
    dt = settings["dt_kyr"]
    duration = settings["duration_kyr"]
    memories = np.array([settings[f"memory_{v}_years"] for v in ("z", "x", "y")])
    az, ax, ay = np.exp(-dt * 1000 / memories)
    common = settings["common_gain"]
    direct = settings["direct_gain"] if structure == "common_driver_plus_direct" else 0.0
    transition = np.array([[az, 0, 0],
                           [(1 - ax) * common, ax, 0],
                           [(1 - ay) * common, (1 - ay) * direct, ay]])
    innovation_sd = np.sqrt(1 - np.array([az, ax, ay])**2)
    covariance = solve_discrete_lyapunov(transition, np.diag(innovation_sd**2))
    n_steps = int(round(duration / dt)) + 1
    start = settings["burn_in_steps"] + 1
    innovations = np.random.default_rng(process_seed).normal(size=(start + n_steps, 3))
    values = np.zeros_like(innovations)
    for step in range(1, len(values)):
        z, x, y = values[step - 1]
        values[step, 0] = az * z + innovation_sd[0] * innovations[step, 0]
        values[step, 1] = ax * x + (1 - ax) * common * z + innovation_sd[1] * innovations[step, 1]
        values[step, 2] = ay * y + (1 - ay) * (common * z + direct * x) + innovation_sd[2] * innovations[step, 2]
    values = values[start:]
    time = np.arange(n_steps) * dt
    series = pd.DataFrame({"time": time, "age": duration - time,
                           "x": values[:, 1], "y": values[:, 2], "z": values[:, 0]})
    others = [0, 2]
    conditional_x_variance = covariance[1, 1] - covariance[1, others] @ np.linalg.solve(
        covariance[np.ix_(others, others)], covariance[others, 1])
    truth = {
        "structure": structure, "process_seed": int(process_seed), "order": ["z", "x", "y"],
        "transition": transition.tolist(), "innovation_sd": innovation_sd.tolist(),
        "stationary_covariance": covariance.tolist(), "eigenvalues": np.linalg.eigvals(transition).tolist(),
        "edges": [["z", "x"], ["z", "y"]] + ([["x", "y"]] if direct else []),
        "conditional_x_variance": float(conditional_x_variance),
        "conditional_direct_signal_ratio": float(((1 - ay) * direct)**2 * conditional_x_variance / innovation_sd[2]**2),
        "memory_years": memories.tolist(), "direct_delay_years": dt * 1000,
        "value_units": "fixed unforced background SD = 1",
    }
    return series, truth


def plot_system_design(records, settings, data_dir, figure_dir, notes_dir):
    """Draw the known graphs above the corresponding accurately dated records from one run."""
    import matplotlib.pyplot as plt
    from toolbox.shape_figure_export import export_figure

    fig, axes = plt.subplots(2, 2, figsize=(9.4, 5.8), sharey="row",
                             gridspec_kw={"height_ratios": [1.05, 1]})
    fig.subplots_adjust(left=.09, right=.98, bottom=.10, top=.92, wspace=.16, hspace=.23)
    positions = {"z": (.5, .75), "x": (.20, .24), "y": (.80, .24)}
    colors = {"z": "#555555", "x": "#0072B2", "y": "#D55E00"}
    delay = 1000 * settings["dt_kyr"]
    for column, structure in enumerate(STRUCTURES):
        graph, traces = axes[:, column]
        graph.set(xlim=(0, 1), ylim=(0, 1))
        graph.set_axis_off()
        graph.set_title(SYSTEM_LABELS[structure], fontsize=12)
        links = [("z", "x"), ("z", "y")]
        if structure == "common_driver_plus_direct":
            links.append(("x", "y"))
            graph.text(.50, .28, f"K = {settings['direct_gain']:g},  {delay:g} yr",
                       color=colors["x"], ha="center", va="bottom", fontsize=9)
        else:
            graph.text(.50, .24, "No direct X–Y link", ha="center", va="center", fontsize=10)
        for source, target in links:
            graph.annotate("", xy=positions[target], xytext=positions[source],
                           arrowprops={"arrowstyle": "-|>", "color": colors[source], "lw": 1.9,
                                       "shrinkA": 16, "shrinkB": 16, "mutation_scale": 12})
        for x in (.24, .76):
            graph.text(x, .55, f"K = {settings['common_gain']:g}\n{delay:g} yr",
                       ha="center", va="center", fontsize=9)
        for name, (x, y) in positions.items():
            graph.scatter(x, y, s=800, facecolor="white", edgecolor="#333333", lw=1.4, zorder=3)
            graph.text(x, y, name.upper(), fontsize=13, fontweight="bold", ha="center", va="center")
            label_y = y + .16 if name == "z" else y - .16
            graph.text(x, label_y, f"Memory = {settings[f'memory_{name}_years']:g} yr",
                       ha="center", va="center", fontsize=9)
        series = records[structure]
        window = series.loc[series.age.between(13, 17)]
        for name, color in colors.items():
            traces.plot(window.age, window[name], color=color, lw=1.0, label=name.upper())
        traces.set(xlim=(17, 13), xlabel="Age (kyr BP)", xticks=[17, 16, 15, 14, 13])
        traces.spines[["top", "right"]].set_visible(False)
    axes[1, 0].set_ylabel("Value (background SD units)")
    axes[1, 1].legend(frameon=False, ncols=3, loc="upper right", handlelength=1.5)
    title = "Z drives X and Y in both systems, and the second system also contains a direct X → Y link."
    caption = (title + " In panels a and b, each arrow acts after one sampling step. K gives the equilibrium "
               "response along that link to a sustained unit input with the other input held fixed. Memory "
               "gives the time for each variable's unforced response to decay by a factor of e. Panels c and "
               "d show the same 17–13 kyr BP window on accurate dates and a common vertical scale. Each system "
               "uses the same random innovations in this run, so their Z and X trajectories coincide. Adding "
               "the X → Y link changes the Y trajectory.")
    return export_figure(fig, axes, figure_dir, "00_system_design", title, caption, data_dir, notes_dir)


def plot_date_assignments(assignments, data_dir, figure_dir, notes_dir, *, bounds, target):
    """Show which records are re-dated and the actual first draw shared across assignments."""
    import matplotlib.pyplot as plt
    from toolbox.shape_figure_export import export_figure

    fig, (design, shifts) = plt.subplots(1, 2, figsize=(9.8, 3.5),
                                         gridspec_kw={"width_ratios": [1, 2.1]})
    fig.subplots_adjust(left=.15, right=.98, top=.81, bottom=.19, wspace=.40)
    names = {"accurate": "Accurate dates", "z_only": "Z only", "xy_only": "X and Y only",
             "all_three": "X, Y and Z"}
    colors = {"x": "#0072B2", "y": "#D55E00", "z": "#555555"}
    for i, (condition, _, affected) in enumerate(assignments):
        for j, record in enumerate(colors):
            design.scatter(j, i, s=105, facecolor=colors[record] if record in affected else "white",
                           edgecolor=colors[record] if record in affected else "#89959A", linewidth=1.4)
    design.set(xticks=range(3), xticklabels=["X", "Y", "Z"], yticks=range(len(assignments)),
               yticklabels=[names[key] for key, _, _ in assignments],
               xlim=(-.55, 2.55), ylim=(len(assignments)-.55, -.45))
    design.set_title("Filled circle = re-dated", fontsize=11, pad=9)
    design.spines[:].set_visible(False)
    design.tick_params(length=0)
    shifts.axhline(0, color="#A3ACAB", lw=.7)
    for record, color in colors.items():
        with np.load(data_dir / "chronologies" / f"h0_{record}_C.npz", allow_pickle=False) as clock:
            age = clock["age_true"]
            shifts.plot(age, 1000 * (clock["ages"][0] - age), lw=1.1, color=color, label=record.upper())
    shifts.set(xlim=bounds, xlabel="True age (kyr BP)", ylabel="Assigned age − true age (years)")
    shifts.set_title("One draw of the three age errors", fontsize=11, pad=9)
    shifts.legend(frameon=False, ncols=3, loc="upper right", fontsize=9)
    shifts.spines[["top", "right"]].set_visible(False)
    title = "Each comparison changes the dates assigned to a different set of records."
    caption = (title + " At left, filled circles use an uncertain chronology and open circles retain "
               "the true ages. At right, the first draw from the first simulation run illustrates "
               f"independent X, Y and Z age errors with constant uncertainty and a {target:g}-year "
               "RMS target per record. Positive errors place samples too far in the past. Within each "
               "draw both systems and every applicable assignment use the same curve for a given record.")
    export_figure(fig, [design, shifts], figure_dir, "01_which_records_are_redated",
                  title, caption, data_dir, notes_dir)


def plot_common_driver_networks(settings, data_dir, figure_dir, notes_dir):
    """Show the two prescribed networks side by side for the manuscript."""
    import matplotlib.pyplot as plt
    from toolbox.shape_figure_export import export_figure

    fig, axes = plt.subplots(1, 2, figsize=(9.4, 2.25))
    fig.subplots_adjust(left=.05, right=.99, bottom=.05, top=.94, wspace=.12)
    positions = {"z": (.5, .83), "x": (.20, .19), "y": (.80, .19)}
    delay = 1000 * settings["dt_kyr"]
    for graph, structure in zip(axes, STRUCTURES, strict=True):
        graph.set(xlim=(0, 1), ylim=(0, 1))
        graph.set_axis_off()
        # Each edge carries its source, target, label position and long-run gain.
        edges = [("z", "x", (.24, .53), settings["common_gain"]),
                 ("z", "y", (.76, .53), settings["common_gain"])]
        if structure == "common_driver_plus_direct":
            edges.append(("x", "y", (.50, .32), settings["direct_gain"]))
        else:
            graph.text(.50, .19, "No direct X–Y link", ha="center", va="center", fontsize=10)
        for source, target, (x, y), gain in edges:
            color = "#555555" if source == "z" else "#0072B2"
            graph.annotate("", xy=positions[target], xytext=positions[source],
                           arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.9,
                                       "shrinkA": 16, "shrinkB": 16, "mutation_scale": 12})
            separator = "\n" if source == "z" else ", "
            graph.text(x, y, f"K = {gain:g}{separator}{delay:g} yr", color=color,
                       ha="center", va="center", fontsize=9)
        for name, (x, y) in positions.items():
            graph.scatter(x, y, s=800, facecolor="white", edgecolor="#333333", lw=1.4, zorder=3)
            graph.text(x, y, name.upper(), fontsize=13, fontweight="bold", ha="center", va="center")

    title = "Both networks share a forcing from Z, and only the second has a direct X → Y link."
    caption = (f"{title} In (a), Z drives both X and Y. In (b), Y also receives input from X. "
               f"Each arrow acts after one model step ({delay:g} years). K gives the equilibrium "
               "response along that link to a sustained unit input with the other input held fixed.")
    return export_figure(fig, axes, figure_dir, "04_common_driver_networks",
                         title, caption, data_dir, notes_dir)
