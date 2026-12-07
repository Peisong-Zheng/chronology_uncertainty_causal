"""Draw the main experiment from simulated records to exact graph recovery."""

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


def workflow_figure(cases, settings):
    """Describe requested inputs even when causal fitting has not finished."""
    runs = len(settings["process_seeds"])
    systems = settings["process_forms"]
    draws = settings["n_members"]
    pairs = settings["pairs"]
    references = runs * len(systems)
    perturbed = references * len(pairs) * draws
    per_pair = runs * draws
    localized_pairs = sum(x == y and x in {"JA", "JB"} for _, x, y in pairs)
    target = {int(k): v for k, v in settings["levels"].items()}[settings["main_level"]]
    years = settings["dt_kyr"] * 1000
    old, young = settings["analysis_old"], settings["analysis_young"]
    pair_names = "   ·   ".join(f"{x}/{y}" for _, x, y in pairs)
    system_names = {"linear": "Linear X → Y", "nonlinear": "Nonlinear X → Y",
                    "independent": "Independent X and Y"}

    fig, ax = plt.subplots(figsize=(10.6, 6.65))
    fig.subplots_adjust(left=.055, right=.99, bottom=.02, top=.965)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    ink = "#172D39"
    connector = "#435764"

    def box(left, bottom, width, height, heading, lines, color="#566C78", fill="#F2F5F6"):
        ax.add_patch(FancyBboxPatch((left, bottom), width, height,
                                    boxstyle="round,pad=0.004,rounding_size=0.012",
                                    edgecolor=color, facecolor=fill, linewidth=1.15))
        center = left + width / 2
        ax.text(center, bottom + height - .024, heading, fontsize=14, color=color,
                fontweight="bold", ha="center", va="top")
        ax.text(center, bottom + (height - .060) / 2, lines, fontsize=11.4, color=ink,
                linespacing=1.38, ha="center", va="center")

    def down(x, start, end):
        ax.annotate("", xy=(x, end), xytext=(x, start),
                    arrowprops=dict(arrowstyle="-|>", color=connector, lw=1.25,
                                    mutation_scale=12, shrinkA=0, shrinkB=1))

    box(.12, .842, .76, .15, f"Simulate {runs} independent runs of each system",
        "    ·    ".join(system_names[s] for s in systems)
        + "\nEach run draws a new sequence of background fluctuations.")

    left_x, right_x = .189, .695
    ax.plot([.5, .5], [.838, .807], color=connector, lw=1.25)
    ax.plot([left_x, right_x], [.807, .807], color=connector, lw=1.25)
    down(left_x, .807, .777)
    down(right_x, .807, .777)
    box(.012, .552, .354, .216, "Keep the true dates",
        "One accurate X/Y pair\nper system and run.\n"
        f"{len(systems)} systems × {runs} runs = {references} inputs",
        color="#37567B", fill="#EFF4FA")
    box(.407, .552, .576, .216, "Change the dates, keep the values",
        f"{target:g} years RMS per record     |     {pair_names}\nFor each pair, draw one age curve for X and one for Y\n"
        f"independently. Repeat {draws} times per run.\n"
        f"{references} system runs × {len(pairs)} pairs × {draws} draws = {perturbed} inputs",
        color="#136864", fill="#EEF7F4")

    for x in (left_x, right_x):
        ax.plot([x, x], [.548, .511], color=connector, lw=1.25)
    ax.plot([left_x, right_x], [.511, .511], color=connector, lw=1.25)
    down(.5, .511, .478)
    box(.08, .311, .84, .159, f"Compare all {references + perturbed} requested X/Y inputs on the same grid",
        f"Interpolate to {years:g}-year spacing from {old:g} to {young:g} kyr BP.\n"
        "Test both directions with PCMCI+, Liang–Kleeman, Granger and CCM-LS.")
    down(.5, .307, .252)
    box(.08, .043, .84, .201, "Count cases that recover the known relationship",
        "Only X → Y for the linear and nonlinear systems. Neither arrow for the independent system.\n"
        "Requested cases per method and system in Figure 07\n"
        f"{runs} with accurate dates      {per_pair} per shape pair      {localized_pairs * per_pair} across both localized placements")

    title = "Changing the dates repeatedly tests how often each method recovers the known relationship."
    caption = (f"Each of the {runs} runs generates X and Y anew. Within a run number, the systems share the "
               "same background fluctuations. A draw assigns a full set of dates to each record by adding "
               f"one smooth error curve directly to its true ages. X and Y use independent curves with a "
               f"target root-mean-square error of {target:g} years per record. X draw 1 is paired with Y "
               f"draw 1, and so on through draw {draws}. The same dates are reused across systems for a "
               "given run and shape pair. C, L, E and J denote constant, linear, exponential and localized "
               "shapes of uncertainty. A and B place the localized intervals at different ages. Figure 07 "
               "pools JA/JA and JB/JB. A case counts as exact recovery only if both directions match the "
               "known system and the method reports neither an unresolved link nor a failed fit.")
    total = references + perturbed
    ready = int(cases.input_status.eq("ok").sum())
    if ready != total or len(cases) != total:
        caption += f" The input register contains {len(cases)} of {total} requested cases, with {ready} usable inputs."
    return "08_experiment_workflow", fig, [ax], title, caption
