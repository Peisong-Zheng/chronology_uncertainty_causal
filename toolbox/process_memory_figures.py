"""Display the memory intervention, its own accurate controls and directional evidence."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from toolbox.bivariate import write_table
from toolbox.shape_figure_export import export_figure


MEMORIES = ["reference", "short_y", "short_x"]
MEMORY_LABELS = ["Reference", "Short Y", "Short X"]
METHODS = ["PCMCI+", "LKIF", "GC", "CCM"]
METHOD_LABELS = ["PCMCI+", "Liang–Kleeman", "Granger", "CCM-LS"]
SYSTEMS = ["linear", "nonlinear", "independent"]
SYSTEM_LABELS = ["Linear X → Y", "Nonlinear X → Y", "Independent X and Y"]
DATES = ["accurate", "CC", "JAJA"]
DATE_LABELS = ["Accurate", "C/C", "JA/JA"]


def plot_design(design, data, figures, notes):
    settings = design.drop_duplicates("memory").set_index("memory")
    years = np.arange(0, 1010, 10)
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.2), sharey=True, layout="constrained")
    for ax, var in zip(axes, ["x", "y"], strict=True):
        for arm, label, color in [("reference", "Reference", "#25465f"),
                                  ("short_" + var, "Short " + var.upper(), "#b35028")]:
            tau = settings.loc[arm, "memory_" + var + "_years"]
            ax.plot(years, 100 * np.exp(-years / tau), color=color, linewidth=2.3,
                    label=f"{label} ({tau:g} yr)")
        ax.set(xlabel="Years after a disturbance", xlim=(0, 1000), ylim=(0, 102),
               title=f"Intrinsic memory of {var.upper()}")
        ax.legend(frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Initial disturbance remaining (%)")
    title = "The experiment shortens the memory of one climate record at a time."
    caption = (title + " The curves show how an initial disturbance decays when subsequent inputs are held "
        "fixed. The reference X and Y memories are 500 and 200 years. Short X changes only X to 100 years. "
        "Short Y changes only Y to 40 years. The physical delay remains 20 years. Fixing the long-run gain "
        "requires a different per-step coupling when Y memory changes. Each setting receives the same "
        "standardized random disturbances and the same assigned ages within a run.")
    export_figure(fig, axes, figures, "00_shortening_driver_or_response_memory", title, caption, data, notes)


def _draw_matrix(ax, values, labels, *, diverging=False):
    cmap = "RdBu_r" if diverging else "Blues"
    lo = -100 if diverging else 0
    ax.imshow(values, cmap=cmap, vmin=lo, vmax=100, aspect="auto", interpolation="nearest")
    for (r, c), value in np.ndenumerate(values):
        dark = abs(value) >= 62 if diverging else value >= 65
        ax.text(c, r, labels[r, c], ha="center", va="center", fontsize=9,
                color="white" if dark else "#17242b")
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)


def plot_results(states, edges, design, data, figures, notes):
    design = design.drop_duplicates("memory").set_index("memory")
    memory_legend = " X/Y memory times (years) are " + ", ".join(
        f"{label} {design.at[arm, 'memory_x_years']:g}/{design.at[arm, 'memory_y_years']:g}"
        for arm, label in zip(MEMORIES, MEMORY_LABELS, strict=True)) + "."
    # Count observed arrows only when a direction has usable evidence. Failures
    # remain in the requested denominator and keep their own indicator.
    states = states.copy()
    null = states.process.eq("independent")
    states["forward_error"] = np.where(null, states.usable_x_to_y & states.x_to_y,
                                       states.usable_x_to_y & ~states.x_to_y)
    metrics = ["correct_graph", "forward_error", "y_to_x", "unresolved", "failed"]
    group = ["memory", "process", "method", "history", "pair"]
    totals = states.groupby(group)[metrics].sum()
    totals["requested"] = states.groupby(group).size()
    totals = totals.reset_index()
    write_table(totals, notes / "outcomes_by_run.csv")
    fractions = totals.copy()
    fractions[metrics] = fractions[metrics].div(fractions.requested, axis=0)
    by_run = fractions.merge(fractions.loc[fractions.pair.eq("accurate"), group[:-1] + metrics],
                             on=group[:-1], validate="many_to_one", suffixes=("", "_accurate"))
    changes = by_run.loc[by_run.pair.ne("accurate")].copy()
    for metric in metrics:
        changes[metric] = 100 * (changes[metric] - changes[metric + "_accurate"])
    write_table(changes[group + metrics], notes / "change_from_accurate_by_run_pp.csv")
    group = ["process", "method", "memory", "pair"]
    pooled = totals.groupby(group)[metrics + ["requested"]].sum()
    write_table(pooled.reset_index(), notes / "requested_outcomes.csv")
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 6.6), layout="constrained")
    rows = [(method, arm) for method in METHODS for arm in MEMORIES]
    for col, (ax, system, label) in enumerate(zip(axes, SYSTEMS, SYSTEM_LABELS, strict=True)):
        counts = pooled.loc[system].reindex(pd.MultiIndex.from_tuples(
            [(method, arm, pair) for method, arm in rows for pair in DATES],
            names=["method", "memory", "pair"]))
        values = (100 * counts.correct_graph / counts.requested).to_numpy().reshape(-1, 3)
        text = np.array([f"{n}/{m}" for n, m in zip(counts.correct_graph, counts.requested, strict=True)])
        _draw_matrix(ax, values, text.reshape(-1, 3))
        ax.set_title(label)
        ax.set_xticks(range(3), DATE_LABELS)
        ax.set_yticks(range(len(rows)), [f"{m}   {a}" for m in METHOD_LABELS for a in MEMORY_LABELS]
                      if col == 0 else [])
        for pos in (2.5, 5.5, 8.5):
            ax.axhline(pos, color="white", lw=2.5)
    title = "Each memory setting has its own accurate-date reference for exact recovery."
    caption = (title + " Cells give correct graphs divided by requested analyses. Darker blue indicates "
        "higher recovery. Coupled systems require X → Y alone. Independent records require neither "
        "arrow. In all systems, failures or unresolved evidence preclude exact recovery. Accurate "
        "dates contribute one input per independent run. C/C and JA/JA each contribute ten paired "
        "re-datings per run at a target of 20 years RMS per record. C is constant uncertainty. JA "
        "concentrates uncertainty at the same three ages in both records, with independent age errors.")
    export_figure(fig, axes, figures, "01_exact_recovery_against_accurate_dates", title, caption + memory_legend, data, notes)

    averaged = changes.groupby(group)[metrics].mean()
    direction_metrics = ["forward_error", "y_to_x", "unresolved"]
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 6.6), layout="constrained")
    for col, (ax, system, label) in enumerate(zip(axes, SYSTEMS, SYSTEM_LABELS, strict=True)):
        values = np.array([[averaged.loc[(system, method, arm, pair), metric]
                            for pair in DATES[1:] for metric in direction_metrics] for method, arm in rows])
        text = np.array([f"{v:+.0f}" if abs(v) >= .5 else "0" for v in values.flat]).reshape(values.shape)
        _draw_matrix(ax, values, text, diverging=True)
        forward = "False\nX → Y" if system == "independent" else "Missed\nX → Y"
        ax.set_xticks(np.arange(6), [forward, "False\nY → X", "Unresolved"] * 2)
        ax.tick_params(axis="x", labelsize=8)
        for index, name in [(1, "C/C"), (4, "JA/JA")]:
            ax.text(index, -.1, name, ha="center", va="top", transform=ax.get_xaxis_transform())
        ax.set_yticks(range(len(rows)), [f"{m}   {a}" for m in METHOD_LABELS for a in MEMORY_LABELS]
                      if col == 0 else [])
        ax.set_title(label)
        ax.axvline(2.5, color="black", lw=.7)
        for pos in (2.5, 5.5, 8.5):
            ax.axhline(pos, color="#888888", lw=.6)
    title = "Re-dating can remove a true arrow, add a false arrow or leave a direction unresolved."
    caption = (title + " Each number is the percentage-point change relative to the accurate dates "
        "of the same memory setting and independent run, averaged over the three runs. Red positive "
        "values indicate more of the specified outcome after re-dating. Blue negative values indicate "
        "less. In the independent system either arrow is false. A missed true arrow requires a usable "
        "forward fit without an X → Y detection. Arrows and unresolved evidence may coexist. All "
        "requested inputs remain in the denominator. C/C and JA/JA use 20 years RMS per record.")
    export_figure(fig, axes, figures, "02_direction_changes_from_accurate_dates", title, caption + memory_legend, data, notes)

    ccm = edges.loc[edges.method.eq("CCM")].copy()
    ok = ccm.status.eq("ok")
    for key, column in [("raw", "raw_edge_detected"), ("retained", "edge_detected"),
                        ("unresolved", "unoriented")]:
        ccm[key] = ok & ccm[column].astype("boolean").fillna(False)
    ccm["failed"] = ~ok | ccm.edge_detected.isna()
    keys = ["memory", "process", "history", "pair", "source"]
    stages = ccm.groupby(keys)[["raw", "retained", "unresolved", "failed"]].sum()
    stages["requested"] = ccm.groupby(keys).size()
    write_table(stages.reset_index(), notes / "ccm_stages_by_run_and_direction.csv")
    counts = stages.groupby(["process", "memory", "pair", "source"]).sum()
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 5.1), layout="constrained")
    for col, (ax, system, label) in enumerate(zip(axes, SYSTEMS, SYSTEM_LABELS, strict=True)):
        values = np.array([[100 * counts.loc[(system, arm, pair, source), metric]
                            / counts.loc[(system, arm, pair, source), "requested"]
                            for source in ("x", "y") for metric in ("raw", "retained", "unresolved")]
                           for arm in MEMORIES for pair in DATES])
        text = np.array([f"{v:.0f}" for v in values.flat]).reshape(values.shape)
        _draw_matrix(ax, values, text)
        ax.set_title(label)
        ax.set_xticks(range(6), ["Raw", "Kept", "Unresolved"] * 2)
        ax.tick_params(axis="x", labelsize=8)
        ax.set_yticks(range(9), [f"{a}   {p}" for a in MEMORY_LABELS for p in DATE_LABELS]
                      if col == 0 else [])
        ax.axvline(2.5, color="#929292", lw=.8)
        for x, direction in [(1, "X → Y"), (4, "Y → X")]:
            ax.text(x, -.09, direction, ha="center", va="top", transform=ax.get_xaxis_transform())
        for pos in (2.5, 5.5):
            ax.axhline(pos, color="white", lw=2.5)
    title = "The CCM timing screen separates raw reconstruction evidence from a retained arrow."
    caption = (title + " Each cell is a percentage of requested analyses. Raw means the zero-lag "
        "reconstruction passed the surrogate test. Kept means the timing screen supported the arrow. "
        "Unresolved means the timing screen could not resolve that direction. A stable peak on the incompatible "
        "side can reject an arrow that passed the raw test. Each accurate row contains three runs. "
        "Each re-dated row contains ten draws in each of those same three runs.")
    export_figure(fig, axes, figures, "03_ccm_raw_and_lag_screened_directions", title, caption + memory_legend, data, notes)
