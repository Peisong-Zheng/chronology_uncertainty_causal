"""Read saved model records and chronologies to illustrate the dating experiment."""

from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SHAPES = ["C", "L", "E", "JA", "JB"]
NAMES = {"C": "Constant", "L": "Linear", "E": "Exponential",
         "JA": "Localized A", "JB": "Localized B"}
COLORS = {"C": "#216881", "L": "#1C785D", "E": "#705491",
          "JA": "#AE611F", "JB": "#485EA0"}
PLACEMENT_LINES = {"JA": "-", "JB": "--"}
TEAL, RUST, INK = "#176780", "#A9501F", "#182A30"
PAIR_ORDER = ["CC", "LL", "EE", "JAJA", "JBJB", "JAJB", "JBJA", "CJA", "CJB", "JAC", "JBC"]
LEVEL_COLORS = ["#98BACC", "#6097B0", "#296F8C", "#073E55"]
RECORD_COLORS = {"x": TEAL, "y": RUST}
AGE_TICKS = [29, 22, 15, 8, 1]


def _read(path):
    return pd.read_csv(path, float_precision="round_trip")


def _trim(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", length=3)
    ax.set_axisbelow(True)


def _age(ax):
    _trim(ax)
    ax.set_xlim(29, 1)
    ax.set_xticks(AGE_TICKS)


def _heading(fig, title):
    fig.suptitle(title, fontsize=15, fontweight="semibold", y=.99, gid="figure-heading")


def _handle(color, text, *, marker=None, style="-"):
    return Line2D([], [], color=color, ls=style, marker=marker, markersize=5,
                  linewidth=1.6, label=text)


def _keys(fig, handles, y, columns=None):
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, y),
               ncol=columns or len(handles), frameon=False, columnspacing=1.3)


def _shape_curves(envelopes, main_level, escalation, *, direct=False):
    levels = sorted(envelopes.level.unique()) if escalation else [main_level]
    frame = envelopes[envelopes.level.isin(levels) & envelopes.age_kyr.between(1-1e-9, 29+1e-9)]
    targets = frame.groupby("level").target_rms_years.first().to_dict()
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 6.4), sharex=True, sharey=True)
    names = ["Constant throughout the record", "Uncertainty rises linearly with age",
             "Uncertainty rises exponentially with age", "Uncertainty confined to three intervals"]
    for ax, shape, title in zip(axes.flat, ["C", "L", "E", "JA"], names):
        for index, level in enumerate(levels):
            group = frame[(frame["shape"] == shape) & (frame.level == level)]
            color = LEVEL_COLORS[index % len(LEVEL_COLORS)] if escalation else COLORS[shape]
            ax.plot(group.age_kyr, group.proposal_sd_years, color=color, lw=2.1)
        if not escalation and shape == "JA":
            other = frame[frame["shape"] == "JB"]
            ax.plot(other.age_kyr, other.proposal_sd_years, color=COLORS["JB"], lw=2.1, ls=PLACEMENT_LINES["JB"])
            ax.legend(handles=[_handle(COLORS[s], f"Placement {s[-1]}", style=PLACEMENT_LINES[s])
                               for s in ("JA", "JB")],
                      frameon=False, loc="upper right", fontsize=9)
        _age(ax)
        ax.set_ylim(0, frame.proposal_sd_years.max()*(1.32 if not escalation else 1.10))
        ax.set_title(title, loc="left")
    for ax in axes[:, 0]:
        ax.set_ylabel("Dating-error SD (years)" if direct else "Dating uncertainty at age\n(one-layer SD, years)")
    for ax in axes[-1]:
        ax.set_xlabel("Age (kyr BP)")
    if escalation:
        _heading(fig, "The four levels change error magnitude while keeping the windows in place")
        _keys(fig, [_handle(LEVEL_COLORS[i % len(LEVEL_COLORS)], f"{targets[level]:g} year target")
                    for i, level in enumerate(levels)], .93)
        top = .79
        stem = "00_how_error_is_increased"
        title = "How error magnitude increases"
        caption = ("The four panels show the constant, linear, exponential and localized shapes of uncertainty. "
                   "Each line gives the standard deviation of one dating-error layer along the record. "
                   "The four legend values are the intended overall root-mean-square (RMS) age errors of final chronologies, "
                   "including uncertainty in the observed dates and in members drawn around them. "
                   "The three local windows shown use placement A. Placement B shifts the same windows to different ages. "
                   "All eleven ordered X/Y shape pairs recur at every level. The plotted curves are model inputs.")
    else:
        target = targets[main_level]
        _heading(fig, f"Where can dating errors occur at the same {target:g}-year overall target?")
        fig.text(.5, .923,
                 "The four shapes of uncertainty differ in how uncertainty is distributed along the age axis.",
                 ha="center", va="center", color=INK, fontsize=10.5, gid="figure-heading")
        top = .81
        stem = "00_where_dating_error_falls"
        title = "Where uncertainty falls along each record"
        construction = ("Each curve shows the local standard deviation used to draw a smooth age displacement directly "
                        "from the true chronology. " if direct else
                        "Each curve shows the local standard deviation used for one of the two dating layers. ")
        caption = (f"The experiment matches the overall calendar-age error of accepted chronologies to a {target:g}-year "
                   "root-mean-square (RMS) target. " + construction +
                   "The four panels share a vertical scale and show the constant (C), linear (L), exponential (E) "
                   "and localized (J) shapes of uncertainty. For J, uncertainty is zero outside three windows. "
                   "Placements A and B put the same three windows at different ages. "
                   "Older ages are at left throughout.")
    fig.subplots_adjust(left=.10, right=.985, bottom=.09, top=top, hspace=.38, wspace=.20)
    return stem, fig, axes, title, caption


def _pair_matrix(left, tested):
    for i, x in enumerate(SHAPES):
        for j, y in enumerate(SHAPES):
            used = ((tested.x_shape == x) & (tested.y_shape == y)).any()
            left.add_patch(Rectangle((j-.5, i-.5), 1, 1, facecolor="#9DC7B7" if used else "white",
                                     edgecolor="#BACBC4", lw=.65))
            if used:
                left.text(j, i, f"{x}–{y}", ha="center", va="center", color="#173D32",
                          fontsize=10, fontweight="semibold")
    left.set(xlim=(-.5, 4.5), ylim=(4.5, -.5), xticks=range(5), yticks=range(5))
    left.set_xticklabels(SHAPES)
    left.set_yticklabels([NAMES[s] for s in SHAPES])
    left.set_xlabel("Shape of uncertainty in Y")
    left.set_ylabel("Shape of uncertainty in X")
    left.set_aspect("equal")
    left.spines[:].set_visible(False)
    left.tick_params(length=0)


def _study_pair_design(cases, main_level):
    """Show the registered main pairs and the assignments in the other active 02 experiments."""
    main_rows = cases.loc[cases.level.eq(main_level)]
    main = set(main_rows[["x_shape", "y_shape"]].itertuples(index=False, name=None))
    # Reading entry-point settings also works before a sensitivity experiment has been run.
    magnitude = import_module("02_3_check_uncertainty_escalation").SCIENCE
    overlap = import_module("02_9_check_jitter_overlap").SCIENCE
    assignment = import_module("02_10_check_jitter_assignment").SCIENCE

    def pairs(settings):
        return {(x, y) for _, x, y in settings["pairs"]}

    if pairs(magnitude) != main:
        raise ValueError("The main and magnitude experiments must have identical pairs to share a figure key.")
    groups = [
        (main, "o", TEAL, "Shape and magnitude of uncertainty"),
        (pairs(overlap), "D", RUST, "Jitter at the same or different ages"),
        (pairs(assignment), "s", "#63508D", "Jitter in X or Y, constant uncertainty in the other"),
    ]
    used = set.union(*(group[0] for group in groups))
    if any(x not in SHAPES or y not in SHAPES for x, y in used):
        raise ValueError("An experiment contains a shape missing from the X/Y axes.")

    fig, ax = plt.subplots(figsize=(8.7, 4.6))
    fig.subplots_adjust(left=.15, right=.57, bottom=.14, top=.95)
    for row, x in enumerate(SHAPES):
        for col, y in enumerate(SHAPES):
            pair = (x, y)
            ax.add_patch(Rectangle((col-.5, row-.5), 1, 1, lw=.7, ec="#BCCBCC",
                                   fc="#EDF3F2" if pair in used else "white"))
            if pair in used:
                ax.text(col, row-.14, f"{x}/{y}", ha="center", va="center",
                        fontsize=11.5, color=INK, fontweight="semibold")
                symbols = [(marker, color) for members, marker, color, _ in groups if pair in members]
                for i, (marker, color) in enumerate(symbols):
                    offset = .22 * (i - (len(symbols)-1)/2)
                    ax.plot(col+offset, row+.19, marker=marker, ms=6.6, color=color, ls="none")
    ax.set(xlim=(-.5, len(SHAPES)-.5), ylim=(len(SHAPES)-.5, -.5), aspect="equal",
           xticks=range(len(SHAPES)), xticklabels=SHAPES, yticks=range(len(SHAPES)),
           yticklabels=["Constant (C)", "Linear (L)", "Exponential (E)", "Jitter (JA)", "Jitter (JB)"],
           xlabel="Shape of uncertainty in Y", ylabel="Shape of uncertainty in X")
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=5)

    handles = [_handle(color, label, marker=marker, style="none")
               for _, marker, color, label in groups]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.03, .5),
              frameon=False, fontsize=10, markerscale=1.3,
              handlelength=1, handletextpad=.55, labelspacing=.7)

    targets = sorted(magnitude["levels"].values())
    levels = ", ".join(f"{v:g}" for v in targets[:-1]) + f" and {targets[-1]:g}"
    title = (f"The experiments compare {len(used)} pairs of uncertainty shapes against a shared reference "
             "in which both records are accurately dated.")
    caption = ("Rows give the shape of uncertainty in X and columns give the shape in Y. "
               "Circles mark the five pairs used to compare shapes at a target root-mean-square (RMS) age error of "
               f"{main_rows.target_rms_years.iat[0]:g} years per record. The same pairs are used to compare error "
               f"magnitudes of {levels} years RMS. JA and JB place three intervals of jitter at different ages. "
               "Diamonds compare pairs whose jitter intervals line up (JA/JA and JB/JB) with pairs whose intervals "
               "fall at different ages (JA/JB and JB/JA). Squares show which record has jitter when the other "
               "has constant uncertainty. A cell with two symbols enters both comparisons.")
    return "01_which_records_are_paired", fig, [ax], title, caption


def _sensitivity_design(envelopes, main_level, study):
    """Draw the four actual X/Y assignments for one localized-uncertainty comparison."""
    if study == "overlap":
        columns = [("Jitter in the same intervals", [("JA", "JA"), ("JB", "JB")]),
                   ("Jitter in different intervals", [("JA", "JB"), ("JB", "JA")])]
        stem = "00_jitter_placements"
        title = "The three intervals affected by jitter can line up in X and Y or fall at different ages."
        caption = ("In the left panel both records use placement A (JA/JA) or both use placement B "
                   "(JB/JB). In the right panel X uses A and Y uses B (JA/JB), or the placements are "
                   "reversed (JB/JA). At ages outside the colored peaks, dates are accurate. Even when "
                   "the peaks line up, the two records draw their age shifts independently.")
    elif study == "assignment":
        columns = [("Jitter in Y", [("C", "JA"), ("C", "JB")]),
                   ("Jitter in X", [("JA", "C"), ("JB", "C")])]
        stem = "00_record_assignment_design"
        title = "Swapping the shapes between X and Y changes which record has jitter in three intervals."
        caption = ("In the left panel X has constant uncertainty (C) and Y has localized jitter in "
                   "placement A (C/JA) or B (C/JB). In the right panel the same shapes are exchanged "
                   "between records (JA/C and JB/C). A horizontal colored line denotes dating uncertainty "
                   "throughout the record. Peaks denote the three intervals with jitter. The two records "
                   "draw their age shifts independently.")
    else:
        raise ValueError(f"Unknown sensitivity design: {study}")
    frame = envelopes[envelopes.level.eq(main_level) & envelopes.age_kyr.between(1-1e-9, 29+1e-9)]
    shapes = {shape for _, column in columns for pair in column for shape in pair}
    frame = frame[frame["shape"].isin(shapes)]
    groups = {shape: row.sort_values("age_kyr") for shape, row in frame.groupby("shape")}
    scale = frame.proposal_sd_years.max()
    if groups.keys() != shapes or not np.isfinite(scale) or scale <= 0 or frame.target_rms_years.nunique() != 1:
        raise ValueError("The sensitivity design needs complete, calibrated uncertainty envelopes.")
    target = frame.target_rms_years.iloc[0]
    fig, axes = plt.subplots(1, 2, figsize=(10.7, 4.0), sharex=True)
    positions = [3.20, 2.33, 1.07, .20]
    for ax, (heading, pairs) in zip(axes, columns):
        tick_labels = []
        row_shapes = [*pairs[0], *pairs[1]]
        for baseline, record, shape in zip(positions, ("X", "Y", "X", "Y"), row_shapes, strict=True):
            row = groups[shape]
            ages = row.age_kyr.to_numpy()
            sd = row.proposal_sd_years.to_numpy()
            trace = baseline + .68 * sd / scale
            ax.hlines(baseline, 1, 29, color="#5B6A68", lw=.8)
            ax.fill_between(ages, baseline, trace, color=COLORS[shape], alpha=.23, linewidth=0)
            ax.plot(ages, np.where(sd > 0, trace, np.nan), color=COLORS[shape],
                    ls=PLACEMENT_LINES.get(shape, "-"), lw=1.8)
            tick_labels.append(f"{record} · {shape}")
        ax.set(xticks=[], yticks=positions, yticklabels=tick_labels, xlim=(29, 1), ylim=(-.05, 3.95))
        ax.tick_params(length=0)
        ax.spines[:].set_visible(False)
        ax.set_title(heading, loc="left", fontweight="semibold", pad=13)
    fig.subplots_adjust(left=.10, right=.98, bottom=.07, top=.83, wspace=.34)
    caption += (f" Within each panel the upper two rows show one X/Y pair and the lower two rows show the other. "
                f"Time runs from older at left to younger at right. Height above each baseline gives the size of "
                f"the possible age error. Every perturbed record has the same {target:g}-year root-mean-square "
                f"target. Each run of each system also has a reference with accurate dates in both records.")
    return stem, fig, axes, title, caption


def _pair_design(cases, envelopes, main_level):
    tested = cases.loc[cases.level.eq(main_level), ["x_shape", "y_shape"]].drop_duplicates()
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.5), gridspec_kw={"width_ratios": [1.05, 1.2]})
    left, right = axes
    _pair_matrix(left, tested)
    for pos, s2 in zip([3.65, 2.55, 1.0, -.1], ["JA", "JA", "JA", "JB"]):
        frame = envelopes[(envelopes.level == main_level) & (envelopes["shape"] == s2)].sort_values("age_kyr")
        ages = frame.age_kyr.to_numpy()
        sd = frame.proposal_sd_years.to_numpy()
        top = pos + .73*sd/sd.max()
        right.hlines(pos, 1, 29, color="#46534D", lw=.8)
        right.fill_between(ages, pos, top, color=COLORS[s2], alpha=.22, linewidth=0)
        right.plot(ages, np.where(sd > 0, top, np.nan), color=COLORS[s2], ls=PLACEMENT_LINES[s2], lw=1.9)
    right.text(29, 4.70, "Same uncertain intervals", color=INK, fontweight="bold")
    right.text(29, 2.04, "Different uncertain intervals", color=INK, fontweight="bold")
    right.set(yticks=[3.65, 2.55, 1, -.1], yticklabels=["X · A", "Y · A", "X · A", "Y · B"], ylim=(-.38, 5.1))
    right.set_xlim(29, 1)
    right.set_xticks([])
    right.spines[:].set_visible(False)
    right.tick_params(axis="y", length=0)
    _heading(fig, "Which shapes of uncertainty do we assign to X and Y?")
    fig.subplots_adjust(left=.15, right=.98, bottom=.14, top=.78, wspace=.35)
    caption = (f"In (a), the {len(tested)} green cells name the tested X/Y shape pairs. White cells are untested. The four shapes of uncertainty "
               "are constant (C), linear (L), exponential (E) and localized (J). JA and JB denote two placements of "
               "the three J windows, giving five rows and columns. On the diagonal both records receive the same "
               "shape and window placement. The four J/J pairs compare matching and separate windows. The C/J and "
               "J/C pairs exchange the shapes assigned to X and Y. Panel (b) shows how the three windows line up "
               "in X and Y for A/A and A/B. As in Figure 00d, placement A is ochre with a solid outline and "
               "placement B is indigo with a dashed outline. In this design, 70% of the interval has accurate dates in both records when "
               "windows coincide, compared with 40% when separated. These are geometric properties of zero background "
               "uncertainty. The random X and Y date errors are independent even in coincident windows. Every method also "
               "receives one accurate-date reference per run of each system.")
    return "01_which_records_are_paired", fig, axes, "The ordered X/Y shape pairs", caption


def _magnitude_summary(calibration, packages):
    rows = []
    for (level, shape), group in packages.groupby(["level", "shape"]):
        hold = calibration[(calibration.level == level) & (calibration["shape"] == shape)
                           & (calibration.phase == "validation")].iloc[0]
        row = {"level": level, "shape": shape, "target": hold.target_rms_years,
               "held_out": hold.member_truth_rms_years, "mc_se": hold.rms_mc_standard_error_years,
               "center": np.sqrt(np.mean(group.observed_rms_years ** 2)),
               "realized": np.sqrt(np.average(group.member_truth_rms_years ** 2, weights=group.accepted_members)),
               "held_out_accepted_pct": 100*hold.acceptance_rate,
               "accepted_pct": 100*group.accepted_members.sum()/group.attempted_draws.sum(),
               "min_package_accepted_pct": 100*group.acceptance_rate.min(),
               "n_packages": len(group), "n_members": group.accepted_members.sum(),
               "n_requested": group.requested_members.sum(), "n_attempts": group.attempted_draws.sum()}
        rows.append(row)
    return pd.DataFrame(rows)


def _matching_main(summary, packages, main_level):
    values = summary[summary.level == main_level].set_index("shape").loc[SHAPES]
    chosen = packages[packages.level == main_level]
    target = values.target.iloc[0]
    fig, axes = plt.subplots(1, 2, figsize=(11.1, 4.7), sharex=True, sharey=True)
    for i, shape in enumerate(SHAPES):
        row = values.loc[shape]
        axes[0].errorbar(row.held_out, i, xerr=row.mc_se, marker="o", capsize=3, color=TEAL)
        block = chosen[chosen["shape"] == shape]
        axes[1].scatter(block.member_truth_rms_years, i + np.linspace(-.10, .10, len(block)),
                        color="#91B6C2", s=26, zorder=2)
        axes[1].scatter(row.realized, i, marker="D", s=42, color=RUST, zorder=3)
    for ax in axes:
        _trim(ax)
        ax.axvline(target, color=INK, ls="--", lw=1.3, zorder=1)
        ax.set_xlabel("RMS age error (years)")
        ax.set(yticks=range(5), yticklabels=[NAMES[s] for s in SHAPES], ylim=(4.5, -.5), xlim=(0, None))
    axes[0].set_title("Independent calibration check", loc="left")
    axes[1].set_title("Chronologies used in the experiment", loc="left")
    _keys(fig, [_handle(INK, f"{target:g}-year target", style="--"),
                _handle(TEAL, "Held-out error ± 1 MC SE", marker="o", style="none"),
                _handle("#91B6C2", "One record in one history", marker="o", style="none"),
                _handle(RUST, "Pooled experiment", marker="D", style="none")], .90)
    _heading(fig, f"How closely does each shape of uncertainty meet the {target:g}-year target?")
    fig.subplots_adjust(left=.14, right=.98, bottom=.17, top=.70, wspace=.14)
    n = int(values.n_members.sum())
    attempts = int(values.n_attempts.sum())
    caption = (f"Dating error is measured from true ages across 29–1 kyr BP, retaining time offsets. The left panel "
               "uses a separate validation pool of 256 uncertain centers per row, with four members each. The localized "
               "shape appears twice, once per window placement. Error bars "
               "give one center-based Monte Carlo standard error. The right panel shows the actual X and Y chronologies "
               "from three simulation histories. Each point pools one record's members around one observed center. "
               "Diamonds pool squared age errors over all accepted members in each row before taking the square root. "
               f"Across the five rows {n} of {attempts} production proposals were accepted. "
               "Chronologies are shared across the physical systems and are counted here once.")
    return "02_are_shapes_matched", fig, axes, "Comparable overall age error in the main experiment", caption


def _number_grid(ax, grid, decimals, cmap, low, high):
    vals = grid.to_numpy(float)
    image = ax.imshow(vals, vmin=low, vmax=high, aspect="auto", cmap=cmap)
    for (i, j), value in np.ndenumerate(vals):
        rgb = image.cmap(image.norm(value))[:3]
        lum = .299*rgb[0]+.587*rgb[1]+.114*rgb[2]
        ax.text(j, i, f"{value:.{decimals}f}", ha="center", va="center",
                color="white" if lum < .52 else INK, fontsize=10)
    ax.set_xticks(range(grid.shape[1]), [f"{x:g}" for x in grid.columns])
    ax.set_yticks(range(grid.shape[0]), grid.index)
    ax.set_xlabel("Target RMS age error (years)")
    ax.tick_params(length=0)
    return image


def _matching_levels(summary):
    fig, axes = plt.subplots(1, 3, figsize=(13.1, 4.0))
    specs = [("held_out", "Held-out RMS (years)", 1, "Blues"), ("realized", "Experiment RMS (years)", 1, "Blues"),
             ("accepted_pct", "Accepted experiment draws (%)", 1, "Greens")]
    for ax, (metric, title, precision, cmap) in zip(axes, specs):
        grid = summary.pivot(index="shape", columns="target", values=metric).loc[SHAPES].rename(index=NAMES)
        _number_grid(ax, grid, precision, cmap, 0, 100 if metric == "accepted_pct" else summary.target.max()*1.02)
        ax.set_title(title)
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    _heading(fig, "Did the independently validated and simulated chronologies reach each target?")
    fig.subplots_adjust(left=.106, right=.988, bottom=.17, top=.77, wspace=.15)
    caption = ("Numbers give total member-to-truth RMS on the fixed 29–1 kyr interval, or the percentage of attempted "
               "production chronologies that met the ordering and coverage requirements. Validation uses independent "
               "centers and members. Production pools squared errors across accepted members of both records and all "
               "simulation histories before taking the square root. The columns give population targets. A finite "
               "production sample can fall above or below its target. The five rows cover four shapes of uncertainty, "
               "with separate rows for placements A and B of the localized shape. Each cell in the last panel pools all "
               "draws for that row and target. "
               "These are dating-input checks.")
    return "01_are_the_four_targets_met", fig, axes, "Validation, realized error and chronology acceptance", caption


def _package(packages, directory, history, record, level, shape, *, fields=("age_true", "age_obs", "ages")):
    group = packages[(packages.history == history) & (packages.record == record)
                     & (packages.level == level) & (packages["shape"] == shape)]
    if len(group) != 1:
        raise ValueError(f"Expected one fixed chronology package for {history}/{record}/{level}/{shape}.")
    path = directory / group.iloc[0].package_path
    with np.load(path, allow_pickle=False) as saved:
        return tuple(saved[field] for field in fields)


def _layers(packages, shared, level):
    history = packages.history.min()
    target = packages.loc[packages.level == level, "target_rms_years"].iloc[0]
    fig, axes = plt.subplots(5, 2, figsize=(11.9, 11.6), sharex=True, sharey=True)
    for i, shape in enumerate(SHAPES):
        for j, record in enumerate(["x", "y"]):
            ax = axes[i, j]
            true, center, members = _package(packages, shared, history, record, level, shape)
            within = (true >= 1-1e-9) & (true <= 29+1e-9)
            ages = true[within]
            error = (members[:, within]-ages)*1000
            ax.axhline(0, color="#435055", lw=.65)
            ax.plot(ages, error.T, color="#A4BAC1", lw=.85, alpha=.68)
            ax.plot(ages, (center[within]-ages)*1000, color=INK, ls=":", lw=1.6)
            ax.plot(ages, error[0], color=RUST, lw=1.5)
            _age(ax)
            ax.set_title(f"{record.upper()} · {NAMES[shape]}", loc="left")
            if j == 0:
                ax.set_ylabel("Age error (years)\nPositive = too old")
            if i == 4:
                ax.set_xlabel("True age (kyr BP)")
    _heading(fig, f"How possible chronologies change the dates of X and Y at the {target:g}-year target")
    _keys(fig, [_handle(INK, "Uncertain observed dates", style=":"),
                _handle("#8FA9B3", "Possible chronologies"), _handle(RUST, "First accepted chronology")], .957)
    fig.subplots_adjust(left=.09, right=.986, bottom=.06, top=.890, hspace=.56, wspace=.13)
    caption = (f"One fixed simulation history (block {history}). In each panel, the dotted line gives the age assigned "
               "to the observed record minus its true age. The ensemble is drawn around these uncertain dates. "
               "The first accepted chronology is highlighted. Zero means the age is accurate and positive values "
               f"date a sample too old. All panels have the same vertical scale. The target of {target:g} years describes "
               "overall population RMS error. A specific sample can be displaced farther. X and Y have independent "
               "date errors even when their local windows occupy the same ages.")
    return "03_chronology_layers", fig, axes, "From uncertain observed dates to possible chronologies", caption


def _input_path(case):
    path = Path(case.input_path)
    return path if path.is_absolute() else ROOT/path


def _example_case(cases, history, level, pair):
    group = cases[(cases.history == history) & (cases.process == "linear")
                  & (cases.level == level) & (cases.pair == pair)]
    if pair != "accurate":
        group = group[group.member == 0]
    if len(group) != 1:
        raise ValueError(f"Expected one fixed record example for {history}/{level}/{pair}.")
    return group.iloc[0]


def _identity(cases, shared, metadata_dir):
    rows = []
    for case in cases[cases.pair == "accurate"].itertuples():
        input_frame = _read(_input_path(case))
        original = _read(shared/"generated"/f"h{case.history}_{case.process}.csv")
        age = original.age.to_numpy()
        in_window = (age >= input_frame.age.min()-1e-9) & (age <= input_frame.age.max()+1e-9)
        for record in ["x", "y"]:
            values = original.loc[in_window, record].to_numpy()
            cropped = input_frame[record].to_numpy()
            same = len(values) == len(cropped)
            rows.append({"history": case.history, "process": case.process, "record": record, "same_length": same,
                         "exact_values": bool(same and np.array_equal(values, cropped)),
                         "maximum_absolute_difference": np.max(np.abs(values-cropped)) if same else np.nan})
    identity = pd.DataFrame(rows)
    identity.to_csv(metadata_dir/"zero_error_identity.csv", index=False)
    return identity


def _redating(cases, packages, shared, main_level, identity):
    history = cases.history.min()
    case = _example_case(cases, history, main_level, "CC")
    raw = _read(shared/"generated"/f"h{history}_linear.csv")
    accurate = _read(_input_path(_example_case(cases, history, 0, "accurate")))
    redated = _read(_input_path(case))
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.0), sharex=True, sharey="col")
    for j, record in enumerate(["x", "y"]):
        true, members = _package(packages, shared, history, record, main_level, "C", fields=("age_true", "ages"))
        if not np.allclose(raw.age, true, rtol=0, atol=1e-10):
            raise ValueError("Fixed record and chronology have different native ages.")
        zoom = (true >= 12.20) & (true <= 12.8)
        old = true[zoom]
        assigned = members[0, zoom]
        values = raw.loc[zoom, record].to_numpy()
        top, low = axes[:, j]
        for a, b, v in zip(old, assigned, values):
            top.plot([a, b], [v, v], color="#64747A", lw=1.1, zorder=1)
        top.scatter(old, values, marker="o", facecolors="white", edgecolors=INK, s=27, zorder=3)
        top.scatter(assigned, values, marker="x", color=RUST, s=32, lw=1.4, zorder=4)
        top.set_title(f"{record.upper()} observations · each value keeps its height")
        in_window = accurate.age.between(12.20, 12.8)
        low.plot(accurate.loc[in_window, "age"], accurate.loc[in_window, record],
                 color=INK, marker="o", markersize=3.0, lw=1.2)
        low.plot(redated.loc[in_window, "age"], redated.loc[in_window, record],
                 color=RUST, marker="s", markersize=3.0, lw=1.4, ls="--")
        low.set_title(f"{record.upper()} values on the common 20-year grid")
        for ax in axes[:, j]:
            _trim(ax)
            ax.set_xlim(12.64, 12.36)
            ax.set_ylabel(f"{record.upper()} (model units)")
        low.set_xlabel("Age (kyr BP)")
    _heading(fig, "Moving the dates changes the signal supplied to each method")
    handles = [_handle(INK, "True observation age", marker="o", style="none"),
               _handle(RUST, "Reassigned age", marker="x", style="none"),
               _handle(INK, "Accurate-age input", marker="o"),
               _handle(RUST, "Re-dated input", marker="s", style="--")]
    _keys(fig, handles, .93)
    fig.subplots_adjust(left=.092, right=.98, bottom=.09, top=.77, hspace=.40, wspace=.20)
    exact = int(identity.exact_values.sum())
    caption = (f"Linear system, simulation history {history}, constant uncertainty in both records, member 0 and a "
               f"{case.target_rms_years:g}-year RMS target. The fixed 12.64–12.36 kyr close-up is centered in the original "
               "15–10 kyr viewing interval. Horizontal lines connect the same observed value at its true and assigned ages. "
               "Below, linear interpolation places the re-dated observations back on the common grid used for causal analysis. "
               "Thus the physical observations are fixed but values at common grid dates can change. The analysis uses "
               f"29–1 kyr BP. At accurate ages, {exact} of {len(identity)} saved record comparisons match the native values "
               "exactly across this full interval.")
    return "04_what_redating_does_to_a_record", fig, axes, "How changing age labels affects the estimator input", caption


def _relative_summary(pair_errors):
    metrics = ["x_rms_years", "y_rms_years", "relative_rms_years",
               "max_interpolation_gap_x_years", "max_interpolation_gap_y_years"]
    keys = ["history", "level", "pair", "member"]
    if not pair_errors.groupby(keys)[metrics].nunique(dropna=False).eq(1).all().all():
        raise ValueError("Age diagnostics differ between systems sharing the same chronology.")
    unique = pair_errors.drop_duplicates(keys)
    rows = []
    for (history, level, pair), group in unique.groupby(keys[:3], sort=False):
        row = {"history": history, "level": level, "pair": pair, "n_members": len(group)}
        for metric in metrics[:3]:
            row[metric] = np.sqrt(np.mean(group[metric].to_numpy()**2))
        for metric in metrics[3:]:
            row[metric] = group[metric].max()
        rows.append(row)
    return pd.DataFrame(rows, columns=[*keys[:3], "n_members", *metrics])


def _pair_labels(cases, pair_order=PAIR_ORDER):
    shapes = cases.loc[cases.level > 0, ["pair", "x_shape", "y_shape"]].drop_duplicates().set_index("pair")
    if shapes.index.has_duplicates:
        raise ValueError("An ordered-pair label maps to more than one X/Y assignment.")
    return [NAMES[shapes.loc[p, "x_shape"]]+" / "+NAMES[shapes.loc[p, "y_shape"]] for p in pair_order]


def _relative_figure(summary, cases, main_level, escalation):
    titles = ["Age difference between X and Y", "Longest interval between dated samples"]
    metrics = ["relative_rms_years", "largest_gap"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 6.2), sharey=True)
    labels = _pair_labels(cases)
    group = summary.copy()
    group["largest_gap"] = group[["max_interpolation_gap_x_years", "max_interpolation_gap_y_years"]].max(axis=1)
    levels = cases[cases.level > 0].groupby("level").target_rms_years.first()
    if escalation:
        rows = []
        for (level, pair), part in group.groupby(["level", "pair"]):
            rows.append({"target": levels.loc[level], "pair": pair,
                         "relative_rms_years": np.sqrt(np.average(part.relative_rms_years**2, weights=part.n_members)),
                         "largest_gap": part.largest_gap.max()})
        values = pd.DataFrame(rows)
        for ax, metric, title, cmap in zip(axes, metrics, titles, ["Blues", "Oranges"]):
            grid = values.pivot(index="pair", columns="target", values=metric).loc[PAIR_ORDER]
            grid.index = labels
            _number_grid(ax, grid, 1, cmap, 0, grid.to_numpy().max())
            ax.set_title(title+" (years)")
        _heading(fig, "How far apart are the dates assigned to the two records?")
        stem = "03_relative_timing_across_levels"
        title = "Relative timing and sampling gaps across the four levels"
        caption = ("Rows give the ordered X/Y shape pairs, and columns give the error target for each record. "
                   "Left, the age difference between X and Y for observations from the same true date, summarized by "
                   "RMS across time and members. Right, the largest spacing between adjacent re-dated observations, "
                   "across both records and all members and histories within a cell. The native spacing is 20 years. "
                   "Values come from prepared inputs and are independent of whether causal fitting has finished.")
    else:
        selected = group[group.level == main_level]
        for i, pair in enumerate(PAIR_ORDER):
            part = selected[selected.pair == pair]
            if part.empty:
                raise ValueError(f"No paired timing inputs for {pair}.")
            pooled = np.sqrt(np.average(part.relative_rms_years**2, weights=part.n_members))
            axes[0].scatter(part.relative_rms_years, np.full(len(part), i)+np.linspace(-.09, .09, len(part)),
                            color="#82A5B0", s=20, alpha=.8)
            axes[0].scatter(pooled, i, marker="D", s=29, color=TEAL)
            for rec, dy, c in [("x", -.09, TEAL), ("y", .09, RUST)]:
                axes[1].scatter(part[f"max_interpolation_gap_{rec}_years"].max(), i+dy, color=c, s=30)
        axes[0].set(yticks=range(len(labels)), yticklabels=labels, ylim=(len(labels)-.5, -.5))
        for ax, title in zip(axes, titles):
            _trim(ax)
            ax.set_xlim(left=0)
            ax.set_title(title, loc="left")
            ax.grid(axis="x", color="#E2E9EB", lw=.65)
        axes[0].set_xlabel("Inter-record RMS age difference (years)")
        axes[1].set_xlabel("Maximum spacing (years)")
        axes[1].axvline(20, color=INK, ls=":", lw=1.3)
        _keys(fig, [_handle("#82A5B0", "One history", marker="o", style="none"),
                    _handle(TEAL, "Pooled RMS", marker="D", style="none"),
                    _handle(TEAL, "X spacing", marker="o", style="none"),
                    _handle(RUST, "Y spacing", marker="o", style="none"),
                    _handle(INK, "Native 20-year spacing", style=":")], .92)
        stem = "05_how_far_records_drift_apart"
        title = "The same event can have different assigned ages in X and Y"
        caption = (f"Rows show uncertainty in X followed by Y at the {levels.loc[main_level]:g}-year per-record RMS target. "
                   "In the first panel, dots give the RMS difference between dates assigned to the same true observations "
                   "in X and Y for one history. Diamonds pool the squared errors across all histories and members. "
                   "In the second panel each point gives the largest adjacent sample gap for that record, across all "
                   "members and histories in the pair. Both diagnostics count a shared pair of chronologies once even "
                   "when several generating systems use it. Spacings are summarized from saved input diagnostics and "
                   "are not estimates of causal delay.")
        _heading(fig, title)
    axes[0].set_ylabel("Shape pair (X / Y)")
    fig.subplots_adjust(left=.215, right=.985, bottom=.12, top=.80 if not escalation else .84, wspace=.13)
    return stem, fig, axes, title, caption


def _record_levels(cases, packages, shared):
    levels = cases.loc[cases.level > 0].groupby("level").target_rms_years.first()
    history = cases.history.min()
    accurate = _read(_input_path(_example_case(cases, history, 0, "accurate")))
    close = accurate.age.between(12.20, 12.80)
    fig, axes = plt.subplots(len(levels), 2, figsize=(11.9, 2.0*len(levels)+1.3),
                             squeeze=False, sharex="col", sharey="col")
    for i, (level, target) in enumerate(levels.items()):
        left, right = axes[i]
        case = _example_case(cases, history, level, "CC")
        for record in ["x", "y"]:
            true, _, members = _package(packages, shared, history, record, level, "C")
            within = (true >= 1-1e-9) & (true <= 29+1e-9)
            left.plot(true[within], (members[0, within]-true[within])*1000,
                      color=RECORD_COLORS[record], lw=1.3, ls="-" if record == "x" else "--")
        left.axhline(0, color=INK, lw=.6, zorder=0)
        left.set_ylabel("Age error (years)")
        left.set_title(f"{target:g}-year target · assigned ages", loc="left")
        _age(left)
        altered = _read(_input_path(case))
        right.plot(accurate.loc[close, "age"], accurate.loc[close, "x"], color=INK, lw=1.4)
        right.plot(altered.loc[close, "age"], altered.loc[close, "x"], color=TEAL, lw=1.5, ls="--")
        right.set_xlim(12.64, 12.36)
        right.set_title(f"{target:g}-year target · same X record", loc="left")
        right.set_ylabel("X (model units)")
        _trim(right)
    axes[-1, 0].set_xlabel("True age (kyr BP)")
    axes[-1, 1].set_xlabel("Age on the analysis grid (kyr BP)")
    _heading(fig, "What do larger age errors do to the same climate record?")
    _keys(fig, [_handle(TEAL, "Date error in X"), _handle(RUST, "Date error in Y", style="--"),
                _handle(INK, "X at accurate dates"), _handle(TEAL, "X after re-dating", style="--")], .944)
    fig.subplots_adjust(left=.09, right=.985, bottom=.07, top=.85, wspace=.24, hspace=.63)
    caption = (f"All rows use the same simulated linear system, history {history}, constant uncertainty in both "
               "records and the first accepted chronology at each level. Left, positive error means that a sample "
               "is dated too old. Right, the same fixed 12.64–12.36 kyr BP section of X is shown on the 20-year "
               "analysis grid before and after re-dating. Axes share scales down each column. The physical X values "
               "at observation sites have not changed. Row differences reflect their timing and interpolation. "
               "Curves are prepared inputs and illustrate one case per level.")
    return "02_one_record_at_four_error_levels", fig, axes, "Fixed records under increasing dating uncertainty", caption


def plot_shape_inputs(tables, *, data_dir, output_dir, main_level=2, escalation=False,
                      metadata_dir=None, export=None):
    """Draw input figures directly from saved ages, archive values and preparation diagnostics."""
    if export is None:
        from toolbox.shape_figure_export import export_figure as export
    data_dir = Path(data_dir)
    shared = Path(tables.get("shared_dir", data_dir))
    if not shared.is_absolute():
        shared = ROOT/shared
    if metadata_dir is None:
        metadata_dir = ROOT/"agent"/"figure_notes"/data_dir.parent.name
    metadata_dir = Path(metadata_dir)
    metadata_dir.mkdir(parents=True, exist_ok=True)
    inputs = {}
    for key, filename, location in [
        ("cases", "cases.csv", data_dir), ("chronology", "chronology_packages.csv", shared),
        ("calibration", "calibration_summary.csv", shared), ("envelopes", "shape_envelopes.csv", shared),
            ("pair_errors", "pair_errors.csv", data_dir)]:
        value = tables.get(key)
        if value is None and (location/filename).exists():
            value = _read(location/filename)
        inputs[key] = value
    cases, packages, calibration, envelopes, pairs = (inputs[k] for k in
                                                      ["cases", "chronology", "calibration", "envelopes", "pair_errors"])
    status = {}

    def draw(stem, uses, fn, *args):
        absent = [key for key in uses if inputs[key] is None or inputs[key].empty]
        if absent:
            status[stem] = "not generated: unavailable "+", ".join(absent)
            return
        try:
            actual, fig, axes, title, caption = fn(*args)
        except FileNotFoundError as error:
            status[stem] = f"not generated: fixed input unavailable ({error.filename})"
            return
        if actual != stem:
            raise ValueError(f"Unexpected stem {actual}, expected {stem}.")
        export(fig, axes, output_dir, stem, title, caption, data_dir, metadata_dir)
        status[stem] = "complete"
    magnitude = None
    if calibration is not None and packages is not None and not calibration.empty and not packages.empty:
        magnitude = _magnitude_summary(calibration, packages)
        chosen = magnitude if escalation else magnitude[magnitude.level == main_level]
        chosen.to_csv(metadata_dir/"chronology_magnitude_summary.csv", index=False)
    relative = None
    if pairs is not None and not pairs.empty:
        relative = _relative_summary(pairs)
        relative.to_csv(metadata_dir/"pair_mismatch_summary.csv", index=False)
    identity = None
    if cases is not None and not cases.empty:
        example_levels = cases.level.unique() if escalation else [main_level]
        fixed = cases[(cases.history == cases.history.min()) & (cases.process == "linear") &
                      (cases.pair.eq("accurate") | (cases.pair.eq("CC") & cases.level.isin(example_levels) &
                                                    cases.member.eq(0)))].copy()
        fixed["available"] = [_input_path(case).is_file() for case in fixed.itertuples()]
        fixed[["case_id", "history", "level", "pair", "member", "input_path", "available"]].to_csv(
            metadata_dir / "record_example_availability.csv", index=False)
        try:
            identity = _identity(cases, shared, metadata_dir)
        except FileNotFoundError:
            # Missing examples are reported below instead of being replaced by a favorable history.
            pass
    if escalation:
        draw("00_how_error_is_increased", ["envelopes"], _shape_curves, envelopes, main_level, True)
        draw("01_are_the_four_targets_met", ["calibration", "chronology"], _matching_levels, magnitude)
        draw("02_one_record_at_four_error_levels", [
             "cases", "chronology"], _record_levels, cases, packages, shared)
        draw("03_relative_timing_across_levels", ["cases", "pair_errors"],
             _relative_figure, relative, cases, main_level, True)
    else:
        draw("00_where_dating_error_falls", ["envelopes"], _shape_curves, envelopes, main_level, False)
        draw("01_which_records_are_paired", ["cases", "envelopes"], _pair_design, cases, envelopes, main_level)
        draw("02_are_shapes_matched", ["calibration", "chronology"],
             _matching_main, magnitude, packages, main_level)
        draw("03_chronology_layers", ["chronology"], _layers, packages, shared, main_level)
        if identity is None:
            status["04_what_redating_does_to_a_record"] = "not generated: accurate-date input unavailable"
        else:
            draw("04_what_redating_does_to_a_record", ["cases", "chronology"],
                 _redating, cases, packages, shared, main_level, identity)
        draw("05_how_far_records_drift_apart", ["cases", "pair_errors"],
             _relative_figure, relative, cases, main_level, False)
    return status
