"""Draw the causal-outcome figures from saved matched-shape cases."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from toolbox.shape_figure_export import export_figure, figure_metadata_directory


PROCESSES = ("linear", "nonlinear", "independent")
METHODS = ("PCMCI+", "LKIF", "GC", "CCM")
METHOD_NAMES = ("PCMCI+", "Liang–Kleeman", "Granger", "CCM-LS")
TRUTHS = ("Linear · X drives Y", "Nonlinear · X drives Y", "Independent · no link")
FAMILY = {
    "accurate": "accurate", "CC": "constant", "LL": "linear", "EE": "exponential",
    "JAJA": "aligned", "JBJB": "aligned", "JAJB": "separate", "JBJA": "separate",
    "CJA": "local_y", "CJB": "local_y", "JAC": "local_x", "JBC": "local_x",
}
OUTCOMES = ["x_to_y", "y_to_x", "unresolved", "failed", "correct_graph"]
BLUE, RUST = "#176683", "#A34B26"
BLUE_MAP = LinearSegmentedColormap.from_list("recovery", ["#FFFFFF", "#CEE8EF", "#12647F"])
FALSE_MAP = LinearSegmentedColormap.from_list("false_arrow", ["#FFFFFF", "#F2CDB8", "#95441D"])
UNKNOWN_MAP = LinearSegmentedColormap.from_list("unknown", ["#FFFFFF", "#D8CEDF", "#654E79"])


def _header(fig, title, detail):
    fig.text(.5, .986, title, ha="center", va="top", fontsize=17.5, fontweight="bold", gid="figure-heading")
    fig.text(.5, .922, detail, ha="center", va="top", fontsize=11.2, gid="figure-heading")


def _counts(rows):
    grouped = rows.groupby(["process", "method", "family"], sort=False)
    counts = grouped[OUTCOMES].sum().astype(int)
    counts["requested"] = grouped.size()
    return counts


def _truth_axes(axes):
    for ax, title in zip(axes, TRUTHS):
        ax.set_title(title, fontsize=12.2, fontweight="bold", pad=12)


def _matrix(ax, counts, totals, xlabels, ylabels, cmap, *, font=10, auto_contrast=False):
    fractions = np.asarray(counts) / np.asarray(totals)
    palettes = cmap if isinstance(cmap, list) else [cmap] * len(xlabels)
    colors = np.stack([palette(fractions[:, col]) for col, palette in enumerate(palettes)], axis=1)
    if auto_contrast:
        # Choose whichever of black and white gives higher contrast against each cell.
        rgb = colors[..., :3]
        linear_rgb = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
        luminance = linear_rgb @ [.2126, .7152, .0722]
        text_colors = np.where(luminance + .05 < np.sqrt(.05 * 1.05), "white", "black")
    else:
        text_colors = np.where(fractions > .78, "white", "#151515")
    ax.imshow(colors, aspect="auto", interpolation="nearest")
    for (r, c), text_color in np.ndenumerate(text_colors):
        text = f"{counts[r, c]:d}/{totals[r, c]:d}"
        ax.text(c, r, text, ha="center", va="center", fontsize=font, color=text_color)
    ax.set_xticks(range(len(xlabels)), xlabels, fontsize=10)
    ax.set_yticks(range(len(ylabels)), ylabels, fontsize=10.5)
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(-.5, len(xlabels), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ylabels), 1), minor=True)
    ax.grid(which="minor", color="#BECAD0", lw=.6)
    ax.tick_params(which="minor", bottom=False, left=False, top=False)
    ax.spines[:].set_visible(False)


def _shape_recovery(counts, magnitude, repetition, *, jitter_label="Same local windows"):
    title = "Does the shape of uncertainty affect recovery of the known relationship?"
    fig, axes = plt.subplots(1, 3, figsize=(14.3, 6.3))
    _header(fig, title, f"Cells show correct / requested. Success means exactly the known relationship, with no unresolved link.  "
                         f"Dating-error target {magnitude:g} years.")
    families = ["accurate", "constant", "linear", "exponential", "aligned"]
    labels = ["Accurate dates", "Constant", "Linear rise with age", "Exponential rise", jitter_label]
    _truth_axes(axes)
    for pos, (process, ax) in enumerate(zip(PROCESSES, axes)):
        numerator = np.array([[counts.loc[(process, m, f), "correct_graph"] for m in METHODS] for f in families])
        denominator = np.array([[counts.loc[(process, m, f), "requested"] for m in METHODS] for f in families])
        _matrix(ax, numerator, denominator, ["PCMCI+", "Liang–\nKleeman", "Granger", "CCM-LS"],
                labels if pos == 0 else [""] * len(labels), plt.get_cmap("coolwarm"), auto_contrast=True)
        ax.axhline(.5, color="black", lw=1)
    fig.subplots_adjust(left=.155, right=.993, top=.74, bottom=.20, wspace=.20)
    fig.text(.57, .03, repetition, ha="center", fontsize=10.8)
    example = counts.loc[("linear", "PCMCI+", "constant")]
    caption = ("Read each cell as exact recoveries divided by all cases requested for that method, row and "
               "simulated system. All three panels use the same color scale from blue (0% exact recovery) "
               "through light gray (50%) to red (100%). In (a) and (b), only X → Y is correct. In (c), the two records are independent, so "
               "neither arrow should appear. A fit failure or any unresolved link keeps the case in the denominator "
               "and out of the numerator. For example, with constant dating uncertainty in (a), PCMCI+ detects "
               f"X → Y in {int(example.x_to_y)}/{int(example.requested)} cases and recovers the exact graph in "
               f"{int(example.correct_graph)}/{int(example.requested)}. Accurate dates give one case per run. "
               "The last row combines the A/A and B/B window placements.")
    return fig, axes, title, caption


def _native_scores(changes, level, magnitude, notes, *, standalone=False):
    title = "How does revising the dates change the evidence for each direction?"
    fig, axes = plt.subplots(3, 4, figsize=(15.9, 8.75), sharex="col")
    _header(fig, title, "Each value is the method’s score minus its score with accurate dates in the same run. "
                         "A positive value means a higher score.")
    units = ("Peak GPDC", "Peak absolute\nnormalized flow", "Log residual\nvariance ratio", "Reconstruction ρ\nat zero shift")
    shape_labels = ["Constant (C/C)", "Jitter\n(JA/JA, JB/JB)"] if standalone else ["Constant", "Same windows"]
    if standalone:
        units = ("Change in peak GPDC", "Change in peak absolute\nnormalized flow",
                 "Change in log residual\nvariance ratio", "Change in reconstruction ρ\nat zero shift")
    keys = ["process", "method", "family", "source"]
    dat = changes.loc[changes.level.eq(level)].copy()
    dat["family"] = dat.pair.map(FAMILY)
    good = dat.score_change_usable.eq(True) & np.isfinite(dat.score_change)
    dat["usable_change"] = dat.score_change.where(good)
    stats = dat.groupby(keys).usable_change
    summary = stats.quantile([.25, .5, .75]).unstack().rename(columns={.25: "q25", .5: "median", .75: "q75"})
    summary["usable"] = stats.count()
    summary["requested"] = stats.size()
    summary.to_csv(notes / "native_score_change_quartiles.csv")
    for col, method in enumerate(METHODS):
        for row, process in enumerate(PROCESSES):
            ax = axes[row, col]
            for y, family in enumerate(["constant", "aligned"]):
                for source, d, color, marker in [("x", -.14, BLUE, "o"), ("y", .14, RUST, "s")]:
                    vals = summary.loc[(process, method, family, source)]
                    if int(vals.usable):
                        ax.hlines(y + d, vals.q25, vals.q75, color=color, lw=2.5)
                        ax.plot(vals["median"], y + d, marker=marker, ms=5.7, mec="white", mew=.45, color=color)
                    else:
                        ax.text(.51, y + d, "unavailable", transform=ax.get_yaxis_transform(),
                                ha="left", va="center", fontsize=8, color=color)
            ax.axvline(0, lw=1, color="black", zorder=0)
            ax.set_ylim(1.50, -.50)
            ax.set_yticks([0, 1], shape_labels if col == 0 else ["", ""])
            ax.tick_params(axis="y", length=0, pad=4)
            ax.tick_params(axis="x", labelsize=9)
            ax.locator_params(axis="x", nbins=4)
            ax.ticklabel_format(axis="x", useOffset=False)
            ax.spines[["top", "right", "left"]].set_visible(False)
            if not row:
                ax.set_title(["PCMCI+", "Liang–Kleeman", "Granger", "Raw CCM"][col],
                             fontweight="bold", fontsize=12, pad=9)
            if row == 2:
                ax.set_xlabel(units[col], fontsize=10)
            if col == 0:
                ax.set_ylabel(TRUTHS[row].replace(" · ", "\n"), fontsize=10, fontweight="bold")
    handles = [Line2D([], [], color=BLUE, lw=2, marker="o", label="Evidence for X → Y"),
               Line2D([], [], color=RUST, lw=2, marker="s", label="Evidence for Y → X")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.51, .886), ncol=2, frameon=False)
    fig.subplots_adjust(left=.137, right=.979, bottom=.105, top=.78, wspace=.32, hspace=.34)
    if standalone:
        caption = (f"Both records receive constant uncertainty (C/C) or jitter at matching placements "
                   f"(JA/JA and JB/JB pooled), each at {magnitude:g} years RMS per record. For each direction, "
                   "subtract the accurate-date score from the score for the same simulated signals after "
                   "re-dating. A point left of zero means the score fell and a point right of zero means it rose. "
                   "The dot or square marks the median and the horizontal line spans the middle half of finite, "
                   "usable changes, including scores from tests without a detection. Scores use each method’s "
                   "own units. CCM shows reconstruction correlation at zero shift, before the lag check. "
                   "Main Figure 07 counts exact graph recoveries. Here a score can change even when the reported "
                   "arrow stays the same. The accompanying table lists all four shapes and the usable counts.")
        return fig, axes, title, caption
    caption = (f"Both records have constant uncertainty or have local uncertainty at the same ages, at a target of "
               f"{magnitude:g} years. Each score is compared with the accurate-date score in the same run. Dots give the median change and line segments span the middle "
               "half of finite, usable case-level changes, including nonsignificant scores. A positive change means "
               "the score increased after re-dating. Axes within each method "
               "share a scale; units differ between methods. CCM here is the raw zero-shift correlation rather than the "
               "maximum over the lag scan. The complete seven-arrangement quantiles and usable/requested counts "
               "are in native_score_change_quartiles.csv.")
    return fig, axes, title, caption


def _ccm_stage_counts(edges, level, notes):
    rows = edges.loc[edges.method.eq("CCM") & (edges.level.eq(level) | edges.pair.eq("accurate"))].copy()
    raw_ok = rows.status.eq("ok") & rows.raw_edge_detected.notna()
    screened_ok = raw_ok & rows.edge_detected.notna() & rows.lag_status.ne("failed").fillna(True)
    rows["raw_retained"] = raw_ok & rows.raw_edge_detected.eq(True).fillna(False)
    rows["raw_unavailable"] = ~raw_ok
    rows["raw_nonsignificant"] = raw_ok & ~rows.raw_retained
    rows["retained"] = screened_ok & rows.edge_detected.eq(True).fillna(False)
    rows["unavailable"] = ~screened_ok
    rows["nonsignificant"] = screened_ok & rows.raw_nonsignificant
    dropped = screened_ok & rows.raw_retained & ~rows.retained
    rows["rejected"] = dropped & rows.lag_status.eq("incompatible")
    rows["unresolved"] = dropped & ~rows.rejected & (rows.lag_status.eq("unresolved") | rows.unoriented.eq(True))
    fields = ["retained", "rejected", "nonsignificant", "unresolved", "unavailable"]
    if (rows.retained & ~rows.raw_retained).any() or not rows[fields].sum(axis=1).eq(1).all():
        raise ValueError("Invalid CCM raw or screened state in the saved directional cases.")
    rows["requested"] = 1
    fields = ["requested", "raw_retained", "raw_nonsignificant", "raw_unavailable"] + fields
    rows.groupby(["process", "pair", "source"])[fields].sum().to_csv(notes / "ccm_states_by_pair.csv")
    rows["dating"] = np.where(rows.pair.eq("accurate"), "accurate", "changed")
    return rows.groupby(["process", "dating", "source"])[fields].sum()


def _ccm_stages(edges, level, magnitude, notes, *, standalone=False):
    counts = _ccm_stage_counts(edges, level, notes)
    title = "Which CCM arrows survive the timing check?"
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 5.65))
    _header(fig, title, f"The first row counts arrows detected by raw CCM. The next rows show the screened result. "
                         f"Changed dates include all pairs at {magnitude:g} years.")
    _truth_axes(axes)
    labels = ["Detected before timing check", "Retained after timing check", "Rejected by timing", "No raw detection", "Timing unresolved", "Decision unavailable"]
    directions = ["X → Y", "Y → X"] * 2 if standalone else [
        "Accurate\nX → Y", "Accurate\nY → X", "Changed\nX → Y", "Changed\nY → X"]
    for pos, (process, ax) in enumerate(zip(PROCESSES, axes)):
        cols = [(process, d, s) for d in ["accurate", "changed"] for s in ["x", "y"]]
        selected = counts.loc[cols]
        nums = selected[["raw_retained", "retained", "rejected", "nonsignificant", "unresolved", "unavailable"]].to_numpy(int).T
        totals = np.broadcast_to(selected.requested.to_numpy(int), nums.shape)
        _matrix(ax, nums, totals, directions,
                labels if pos == 0 else [""] * len(labels), BLUE_MAP, font=9.7)
        if standalone:
            ax.set_title(TRUTHS[pos], fontsize=12.2, fontweight="bold", pad=34)
            for x, label in ((.25, "Accurate dates"), (.75, "Re-dated records")):
                ax.text(x, 1.025, label, transform=ax.transAxes, ha="center", va="bottom",
                        color="black", fontsize=10.5)
        ax.axvline(1.5, color="black", lw=1)
        ax.axhline(.5, color="black", lw=1)
    fig.subplots_adjust(left=.201, right=.992, top=.715, bottom=.142, wspace=.17)
    if standalone:
        fig.supxlabel("Causal direction tested by CCM", x=.596, y=.025, fontsize=12)
        caption = ("The two headings above each panel refer to the dates used for X and Y. Under each "
                   "heading the two columns test X → Y and Y → X separately. Each denominator counts all "
                   "requested tests of that direction in that system. Accurate dates contribute one pair per run. "
                   "Re-dated records pool C/C, L/L, E/E, JA/JA and JB/JB. Read down a column. The first row "
                   "counts detections at zero shift against cut-and-swap surrogates. The next five rows allocate "
                   "every requested test to one final outcome. An initial detection can pass the lag check, "
                   "fail its timing requirement or have unresolved timing. The separate table gives the counts "
                   "for each X/Y shape pair.")
        return fig, axes, title, caption
    caption = ("Counts use every requested test of the indicated direction. Accurate dates have one input per "
               "run. Changed dates pool all eleven uncertain arrangements. Raw CCM is tested against the "
               "cut-and-swap surrogates at zero shift. The lag screen can retain, reject or leave unresolved an "
               "initially significant relationship. A raw nonsignificant relationship cannot be promoted. "
               "The first and second rows describe successive stages of the same cases. The full stage breakdown, "
               "including nonsignificance and unavailable raw tests for each arrangement, is in ccm_states_by_pair.csv.")
    return fig, axes, title, caption


def _load_lag_examples(cases, data_dir, level, notes, changed):
    history = cases.history.min()
    sample = cases.loc[cases.history.eq(history) & (cases.pair.eq("accurate") |
                   (cases.level.eq(level) & cases.pair.isin(changed) & cases.member.eq(0)))]
    if sample.duplicated(["process", "pair"]).any():
        raise ValueError("Fixed CCM lag examples must have one case per system and X/Y shape pair.")
    if set(zip(sample.process, sample.pair)) != {(p, d) for p in PROCESSES for d in ("accurate", *changed)}:
        raise ValueError("The case register is missing a requested CCM lag example.")
    profiles = {p: {} for p in PROCESSES}
    available = []
    for case in sample.itertuples():
        path = Path(data_dir) / "lag" / f"{case.case_id}_profile.csv"
        present = path.is_file()
        available.append({"case_id": case.case_id, "available": present})
        if present:
            curve = pd.read_csv(path, float_precision="round_trip")
            if curve.duplicated(["source", "lag_steps"]).any() or set(curve.source) != {"x", "y"}:
                raise ValueError(f"Invalid directions or duplicate shifts in {path}.")
            profiles[case.process][case.pair] = curve.sort_values("lag_steps")
    availability = pd.DataFrame(available)
    availability.to_csv(notes / "lag_profile_availability.csv", index=False)
    return int(history), profiles, int((~availability.available).sum())


def _lag_profiles_by_condition(cases, data_dir, level, magnitude, notes):
    conditions = {"accurate": "Accurate dates", "CC": "Constant\nC/C",
                  "JAJA": "Jitter at A\nJA/JA", "JBJB": "Jitter at B\nJB/JB"}
    history, profiles, missing = _load_lag_examples(cases, data_dir, level, notes, ["CC", "JAJA", "JBJB"])
    fig, axes = plt.subplots(len(conditions), len(PROCESSES), figsize=(12.6, 8.45),
                             sharex=True, sharey=True)
    fig.subplots_adjust(left=.148, right=.988, top=.875, bottom=.093, hspace=.31, wspace=.15)
    _truth_axes(axes[0])
    directions = [("x", BLUE, "-", "o", "Test X → Y"), ("y", RUST, "--", "s", "Test Y → X")]
    for row, (condition, label) in enumerate(conditions.items()):
        axes[row, 0].annotate(label, xy=(-.18, .5), xycoords="axes fraction", ha="right",
                              va="center", fontsize=11, fontweight="bold", annotation_clip=False)
        for ax, process in zip(axes[row], PROCESSES):
            ax.axvline(0, color="#78848A", lw=.8, ls=":", zorder=0)
            ax.axhline(0, color="#CDD4D7", lw=.65, zorder=0)
            ax.spines[["right", "top"]].set_visible(False)
            profile = profiles[process].get(condition)
            if profile is None:
                ax.text(.5, .5, "Profile unavailable", ha="center", va="center", transform=ax.transAxes)
                continue
            for source, color, style, marker, _ in directions:
                part = profile.loc[profile.source.eq(source)]
                shift = part.lag_kyr * 1000
                skill = part.rho_mean
                ax.plot(shift, skill, lw=1.9, ls=style, color=color)
                peaks = skill.eq(skill.max()) & np.isfinite(skill)
                ax.scatter(shift[peaks], skill[peaks], color=color, marker=marker, edgecolor="white",
                           linewidth=.55, s=36, zorder=3)
    # Show weak control profiles on the same correlation scale as the coupled systems.
    low, high = axes[0, 0].get_ylim()
    axes[0, 0].set_ylim(min(-.12, low), max(1.03, high))
    axes[0, 0].set_yticks([0, .5, 1])
    fig.supxlabel("Time shift of the proposed cause (years)", x=.568, y=.016, fontsize=12)
    fig.supylabel("CCM reconstruction skill (correlation)", x=.012, fontsize=12)
    handles = [Line2D([], [], color=c, ls=s, lw=1.9, marker=m, markersize=5.5, label=label)
               for _, c, s, m, label in directions]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.568, .987),
               ncol=2, frameon=False, handlelength=3, columnspacing=3, fontsize=11)
    summary = "Each row shows how CCM reconstructs X and Y across time shifts under one dating condition."
    caption = (f"Columns show the three simulated systems. All rows use run {history + 1}. The top row uses "
               f"accurate dates. The other rows use draw 1 at a target RMS age error of {magnitude:g} years per "
               "record. C/C applies constant uncertainty to X and Y. JA/JA and JB/JB place jitter in the same "
               "three intervals in both records, using placement A or B. The two records draw their date shifts "
               "independently. The blue solid curve tests X → Y by reconstructing X from Y. The orange dashed "
               "curve tests Y → X by reconstructing Y from X. Each value is the mean reconstruction correlation "
               "across paired CCM reference libraries at that shift. Circles and squares mark the highest plotted "
               "mean on each curve. Left of the dotted zero line, the reconstructed variable is shifted earlier. "
               "The final CCM decision also uses the zero-shift surrogate test and the peak shifts of individual "
               "libraries (Figure 02). The peak shift can differ from the 20-year physical delay specified "
               "in the coupled systems.")
    if missing:
        caption += f" Saved profiles were unavailable for {missing} selected inputs."
    return fig, axes, summary, caption


def _lag_profiles(cases, data_dir, level, magnitude, notes, localized_pairs=("JAJA", "JAJB")):
    title = "Does CCM reconstruct the proposed cause better at earlier or later times?"
    fig, axes = plt.subplots(1, 3, figsize=(14.3, 5.7), sharey=True)
    _header(fig, title, "Left of zero, CCM looks for earlier values of the proposed cause. "
                         "The dot marks the best shift for the constant-error example.")
    changed = ["CC", *localized_pairs]
    history, examples, missing = _load_lag_examples(cases, data_dir, level, notes, changed)
    _truth_axes(axes)
    for ax, process in zip(axes, PROCESSES):
        profiles = examples[process]
        for src, color, marker in [("x", BLUE, "o"), ("y", RUST, "s")]:
            curves = {}
            for family, profile in profiles.items():
                part = profile.loc[profile.source.eq(src)].set_index("lag_steps").sort_index()
                if not part.index.is_unique:
                    raise ValueError(f"Duplicate lag shift in {process}, {family}, {src}.")
                curves[family] = part.rho_mean.rename(family)
            if not curves:
                continue
            ref = next(iter(profiles.values()))
            shifts = (ref.loc[ref.source.eq(src)].set_index("lag_steps").lag_kyr.sort_index() * 1000)
            timing = pd.concat(curves.values(), axis=1)
            ages = shifts.reindex(timing.index)
            if ages.isna().any():
                raise ValueError("Lag examples must use common physical shifts.")
            if all(k in timing for k in changed):
                sample_lines = timing[changed]
                ax.fill_between(ages, sample_lines.min(axis=1, skipna=False),
                                sample_lines.max(axis=1, skipna=False), color=color, alpha=.20, linewidth=0)
            if "CC" in timing:
                curve = timing["CC"]
                ax.plot(ages, curve, lw=1.8, color=color)
                if np.isfinite(curve).any():
                    top = curve.eq(curve.max())
                    ax.scatter(ages[top], curve[top], marker=marker, color=color, edgecolor="white", linewidth=.6, s=30, zorder=4)
            if "accurate" in timing:
                ax.plot(ages, timing["accurate"], color=color, lw=1.4, ls=(0, (4, 3)))
        ax.axvline(0, color="black", lw=.8, zorder=0)
        ax.axhline(0, color="#B0B9BE", lw=.65, zorder=0)
        ax.set_xlabel("Time shift of proposed cause (years)")
        ax.spines[["right", "top"]].set_visible(False)
    # Common axes keep the low skill of the independent control visible in context.
    visible_lines = [line.get_ydata() for ax in axes for line in ax.lines if len(line.get_ydata()) > 2]
    finite = [float(y) for line in visible_lines for y in line if np.isfinite(y)]
    axes[0].set_ylim(min([-.12, *finite]) - .03, max([1.0, *finite]) + .03)
    axes[0].set_ylabel("Reconstruction skill (correlation)")
    keys = [Line2D([], [], color=BLUE, lw=2, label="Test X → Y"), Line2D([], [], color=RUST, lw=2, label="Test Y → X"),
            Line2D([], [], color="black", lw=1.5, ls="--", label="Accurate dates"),
            Line2D([], [], color="black", lw=1.7, label="Constant in both records"),
            Patch(facecolor="#CBD6D9", label="Range across 3 X/Y shape pairs")]
    fig.legend(handles=keys, loc="upper center", bbox_to_anchor=(.51, .86), ncol=5, frameon=False)
    fig.subplots_adjust(left=.065, right=.985, top=.702, bottom=.135, wspace=.23)
    if missing:
        fig.text(.50, .015, f"{missing} selected case profiles unavailable", ha="center", fontsize=10)
    placement_examples = "A–A and A–B" if localized_pairs == ("JAJA", "JAJB") else "JA–JA and JB–JB"
    caption = (f"Run {int(history) + 1}, the first chronology draw and the accurate reference are selected "
               f"before inspecting results. Solid lines show the constant–constant example at the {magnitude:g}-year "
               "target, dashed lines the accurate reference, and shading the pointwise range across the constant and "
               f"two localized examples ({placement_examples}). Shading describes three selected inputs. Each line averages the "
               "paired-library skills at a given shift. Markers identify the best shift for the constant-error curves. "
               "Left of zero, CCM tests an earlier value of the proposed cause. A negative interior peak supports temporal compatibility with "
               "the tested direction. Each decision also requires the raw surrogate test and the library-level screen. "
               "The peak of the plotted average does not estimate the known 20-year physical response delay. "
               f"Selected profiles missing: {missing}.")
    return fig, axes, title, caption


def _bars(counts, magnitude, assignment, *, standalone=False):
    if assignment:
        families = ("local_y", "local_x")
        choices = ("Local errors in Y, constant in X", "Local errors in X, constant in Y")
        metric = "y_to_x"
        title = "Does swapping the shapes of uncertainty between X and Y produce a false reverse arrow?"
        xlabel = "Scenarios reporting Y → X (%)"
        detail = "Y never drives X in these simulations. A longer bar means more false reverse arrows."
        groups = ("C–JA and C–JB are pooled for local errors in Y; JA–C and JB–C" if standalone else
                  "C–A and C–B are pooled for local errors in Y; A–C and B–C")
        caption = ("In each arrangement one record has constant uncertainty, and the other has three localized error "
                   f"windows. The true coupling stays fixed. {groups} "
                   "are pooled for local errors in X. A retained Y → X arrow counts even when the method also retains "
                   "X → Y or leaves another relation unresolved. Physical roles, memory and signal composition differ "
                   "between X and Y.")
    else:
        families = ("aligned", "separate")
        choices = ("Jitter in the same three intervals in X and Y\nJA–JA or JB–JB",
                   "Jitter in different intervals in X and Y\nJA–JB or JB–JA")
        metric = "correct_graph"
        title = "Is the known relationship easier to recover when the uncertain intervals coincide?"
        xlabel = "Scenarios with the correct relationship (%)"
        detail = "Each record has three local error windows. Here we change their positions in one record."
        design = ("Figure 00 shows the two placements, JA and JB. Read X first and Y second in each pair. " if standalone else
                  "Placements A and B in Figure 00d are labeled JA and JB in Figure 01a. "
                  "Read X first and Y second in each pair. Figure 01b shows both arrangements. ")
        caption = ("Jitter (J) is the localized shape of uncertainty. Dates can shift within three intervals and "
                   f"are accurate everywhere else. {design}For the blue bars (JA–JA or JB–JB), the three uncertain intervals line up. "
                   "Both records have accurate dates over 70% of the time span. For the orange bars "
                   "(JA–JB or JB–JA), different intervals are uncertain in X and Y, leaving only 40% "
                   "accurately dated in both. The date shifts are independent even where the intervals line up. "
                   f"Each record has a {magnitude:g}-year RMS age-error target. Bar labels give exact recoveries "
                   "divided by all cases tested. Success requires X → Y alone in (a) and (b), or no link in (c), "
                   "with no unresolved link or failed fit.")
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 6))
    _header(fig, title, detail + f"  Overall error target {magnitude:g} years.")
    _truth_axes(axes)
    for col, (process, ax) in enumerate(zip(PROCESSES, axes)):
        for mi, m in enumerate(METHODS):
            for f, offset, color in zip(families, (-.15, .15), (BLUE, RUST)):
                row = counts.loc[(process, m, f)]
                good, total = int(row[metric]), int(row.requested)
                freq = 100 * good / total
                y = mi + offset
                ax.barh(y, freq, .235, color=color, zorder=2)
                if not good:
                    ax.scatter(0, y, s=10, color=color, zorder=3, clip_on=False)
                ax.text(freq + 1.6, y, f"{good}/{total}", ha="left", va="center", fontsize=9.8, color=color)
        ax.set_xlim(0, 121)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_ylim(3.55, -.55)
        ax.set_yticks(range(4), METHOD_NAMES if col == 0 else [""] * 4)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#DADFE1", lw=.6)
        ax.tick_params(axis="y", length=0, pad=8, labelsize=11)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_bounds(0, 100)
    handles = [Line2D([], [], color=c, lw=7, label=s) for c, s in zip([BLUE, RUST], choices)]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.53, .857 if assignment else .90),
               frameon=False, ncol=2, fontsize=11)
    fig.supxlabel(xlabel, x=.55, y=.045, fontsize=12)
    fig.subplots_adjust(left=.115, right=.995, top=.70, bottom=.16, wspace=.18)
    if assignment:
        caption += " Labels give the number of cases with the indicated outcome divided by the number requested."
    return fig, axes, title, caption


def _direction_diagnosis(counts, magnitude):
    title = "What happens to the two arrows when the shapes of uncertainty switch records?"
    fig, axes = plt.subplots(1, 3, figsize=(14.7, 6.9))
    _header(fig, title, f"Cells show cases / requested at the {magnitude:g}-year target. "
                         "A dating scenario can have both a reported arrow and unresolved evidence.")
    failure_column = counts.loc[counts.index.get_level_values("family").isin(["local_y", "local_x"]), "failed"].any()
    fields = ["x_to_y", "y_to_x", "unresolved"]
    xlabels = ["X → Y\nreported", "Y → X\nreported", "Link\nunresolved"]
    if failure_column:
        fields.append("failed")
        xlabels.append("Decision\nunavailable")
    keys = [(m, f) for m in METHODS for f in ["local_y", "local_x"]]
    ylabels = [f"{display}  ·  local in {record}" for display in METHOD_NAMES for record in ["Y", "X"]]
    _truth_axes(axes)
    for col, (process, ax) in enumerate(zip(PROCESSES, axes)):
        selected = counts.loc[[(process, m, f) for m, f in keys]]
        nums = selected[fields].to_numpy(int)
        totals = np.broadcast_to(selected.requested.to_numpy(int)[:, None], nums.shape)
        palettes = [FALSE_MAP if process == "independent" else BLUE_MAP, FALSE_MAP, UNKNOWN_MAP]
        if failure_column:
            palettes.append(UNKNOWN_MAP)
        _matrix(ax, nums, totals, xlabels, ylabels if col == 0 else [""] * len(keys), palettes, font=9.6)
        for boundary in (1.5, 3.5, 5.5):
            ax.axhline(boundary, color="#49585F", lw=.95)
    handles = [Line2D([], [], color=color, lw=7, label=label) for color, label in
               [(BLUE, "True arrow"), (RUST, "False arrow"), ("#654E79", "Unresolved or unavailable")]]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.56, .855), ncol=3, frameon=False)
    fig.subplots_adjust(left=.175, right=.99, top=.728, bottom=.16, wspace=.16)
    if not failure_column:
        fig.text(.58, .015, "All requested cases in these two arrangements returned a decision.",
                 ha="center", fontsize=10.5)
    caption = ("Moving localized errors between records can change several decisions at once. Darker shading means "
               "the indicated event occurred more often. X → Y is true only in the coupled systems, Y → X is false "
               "throughout, and a retained arrow may coexist with unresolved evidence. The columns therefore "
               "overlap. An unavailable decision includes failure or missing usable input. The separate "
               "all_pair_outcome_counts.csv lists these components, exact recovery and requested counts for every "
               "individual dating pair, including accurate references.")
    return fig, axes, title, caption


def _history_lines(states, magnitude, *, study=None):
    title = "Does the dating effect repeat across independent runs of each system?"
    contrasts = {
        "diagnostics": ("PCMCI+", "constant", "aligned", "PCMCI+ · change the shape", ["Constant\nin both", "Same local\nwindows"]),
        "overlap": ("PCMCI+", "separate", "aligned", "PCMCI+ · align the windows", ["Different\nwindows", "Same\nwindows"]),
        "assignment": ("GC", "local_y", "local_x", "Granger · move the local errors", ["Local errors\nin Y", "Local errors\nin X"]),
    }
    if study is None:
        tests = list(contrasts.values())
        fig, axes = plt.subplots(3, 3, figsize=(12.8, 9.7))
        _header(fig, title, f"Each line follows one simulation run through two assignments of the shapes of uncertainty at the {magnitude:g}-year target.")
    else:
        tests = [contrasts[study]]
        fig, axes = plt.subplots(1, 3, figsize=(11.8, 4.2), sharey=True)
        _truth_axes(axes)
    histories = sorted(states.history.unique())
    standard_colors = [BLUE, RUST, "#795991", "#357856", "#795C26", "#495664"]
    colors = [standard_colors[i % len(standard_colors)] for i in range(len(histories))]
    markers = ("o", "s", "^", "D", "v", "P")
    by_history = states.groupby(["process", "method", "family", "history"]).correct_graph.mean()
    for row, process in enumerate(PROCESSES):
        for col, (method, left, right, heading, labels) in enumerate(tests):
            ax = axes[row, col] if study is None else axes[row]
            if study == "diagnostics":
                labels = ["Constant\nC/C", "Jitter\nJA/JA + JB/JB"]
            for i, h in enumerate(histories):
                values = [100 * by_history.loc[(process, method, f, h)] for f in (left, right)]
                offset = (i - (len(histories) - 1) / 2) * .10 / max(len(histories) - 1, 1)
                ax.plot([offset, 1 + offset], values, lw=1.5, color=colors[i], marker=markers[i % len(markers)],
                        ms=5, alpha=.9)
            ax.set(ylim=(-7, 107), xlim=(-.18, 1.18), yticks=[0, 50, 100])
            ax.set_xticks([0, 1], labels, fontsize=9.5)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#DADFE1", lw=.6)
            ax.spines[["top", "right"]].set_visible(False)
            if study is None and not row:
                ax.set_title(heading, fontsize=11.4, fontweight="bold", pad=13)
            if study is None and col == 0:
                ax.set_ylabel(TRUTHS[row].replace(" · ", "\n"), fontweight="bold", fontsize=10.4)
    keys = [Line2D([], [], color=c, marker=markers[i % len(markers)], label=f"Run {int(h) + 1}")
            for i, (h, c) in enumerate(zip(histories, colors))]
    if study is not None:
        fig.legend(handles=keys, frameon=False, loc="upper center", bbox_to_anchor=(.52, .99), ncol=min(6, len(keys)))
        name = "Granger" if study == "assignment" else "PCMCI+"
        axes[0].set_ylabel(f"{name} exact recoveries (%)")
        fig.subplots_adjust(top=.77, left=.09, right=.98, bottom=.15, wspace=.23)
        pairs = {
            "diagnostics": "From left to right, compare CC with both matching jitter placements pooled (JA–JA and JB–JB).",
            "overlap": "At left the two records have jitter at different ages (JA–JB and JB–JA). At right the jitter occurs at the same ages (JA–JA and JB–JB).",
            "assignment": "At left Y receives jitter (C–JA and C–JB). At right X receives jitter (JA–C and JB–C).",
        }
        caption = (f"{pairs[study]} Each point gives the percentage of all requested chronology draws in that run "
                   "for which the method recovered the complete relationship: X → Y alone in the coupled systems, "
                   "or neither arrow in the independent system, with both directions resolved and usable. "
                   "Lines connect the two percentages from the same run. The small horizontal offsets separate overlapping points.")
        if study == "diagnostics":
            caption = ("A run generates a new pair of simulated X and Y signals from the same equations with "
                       "new background fluctuations. Each line follows one such pair through both dating conditions. "
                       "At left, the percentage uses its C/C draws. At right, the percentage pools its JA/JA "
                       "and JB/JB draws. Each draw changes the dates assigned to both records while keeping their "
                       "original observations. Exact recovery requires only X → Y for the coupled systems or no "
                       "arrows for the independent system, with both directions usable and resolved. Small "
                       "horizontal offsets separate overlapping points.")
        return fig, axes, title, caption
    fig.legend(handles=keys, frameon=False, loc="upper center", bbox_to_anchor=(.52, .899), ncol=min(6, len(keys)))
    fig.supylabel("Correct decisions (%)", x=.009, fontsize=11.5)
    fig.subplots_adjust(top=.805, left=.116, right=.982, bottom=.069, wspace=.32, hspace=.61)
    caption = ("These three method-specific comparisons revisit the effects in Figures 06–08. Points are fractions of "
               "requested cases with the complete known graph, including absence of unresolved or failed evidence. "
               "In each run, the constant–constant group has one chronology ensemble per record and the "
               "localized arrangements pool two placements. Horizontally offset endpoints reveal runs that share "
               "the same rate. Results of other methods and all individual pairs remain in all_pair_outcome_counts.csv.")
    return fig, axes, title, caption


def _write_pair_counts(states, notes):
    keys = ["history", "process", "method", "pair", "target_rms_years"]
    individual = states.groupby(keys)
    detail = individual[OUTCOMES].sum().astype(int)
    detail["requested"] = individual.size()
    detail.to_csv(notes / "all_pair_outcome_counts.csv")


def plot_main_results(tables, *, data_dir, output_dir, level, metadata_dir=None, export=export_figure,
                      sampling_description=None):
    """Render the three planned comparisons and their diagnostics from saved decisions."""
    notes = figure_metadata_directory(data_dir, metadata_dir)
    notes.mkdir(parents=True, exist_ok=True)
    results = tables["states"]
    states = results.loc[results.level.eq(level) | results.pair.eq("accurate")].copy()
    states["family"] = states.pair.map(FAMILY)
    levels = states.loc[states.level.eq(level), "target_rms_years"].unique()
    if len(levels) != 1 or states.family.isna().any():
        raise ValueError("Result figures need one matched target and known pair assignments.")
    magnitude = float(levels[0])
    history_count = states.history.nunique()
    description = sampling_description or (
        f" The experiment contains {history_count} independent simulation-history/observed-age blocks. "
        "Chronology members within a block share the simulated climate history. Percentages describe "
        "these requested dating scenarios.")
    counts = _counts(states)
    _write_pair_counts(states, notes)
    exports = []
    def save(stem, artwork, sampling_note=description):
        fig, axes, title, caption = artwork
        exports.append(export(fig, axes, output_dir, stem, title, caption + sampling_note, data_dir, notes))
    members = states.loc[states.pair.eq("CC")].groupby(["process", "method", "history"]).size()
    repetition = f"{history_count} independent runs per system. "
    if members.nunique() == 1:
        repetition += f"{int(members.iloc[0])} chronologies per run and placement. "
    repetition += "The local-window row combines two placements."
    save("06_shape_recovery", _shape_recovery(counts, magnitude, repetition))
    window_note = f" Each bar combines two shape pairs across {history_count} independent runs of each system"
    per_pair = states.loc[states.family.isin(["aligned", "separate"])].groupby(["process", "method", "history", "pair"]).size()
    if per_pair.nunique() == 1:
        window_note += f", with {int(per_pair.iloc[0])} chronology draws per run and shape pair"
    save("07_window_overlap", _bars(counts, magnitude, False), sampling_note=window_note + ".")
    save("08_record_assignment", _bars(counts, magnitude, True))
    save("09_direction_diagnosis", _direction_diagnosis(counts, magnitude))
    save("10_history_variation", _history_lines(states, magnitude))
    save("11_native_score_changes", _native_scores(tables["score_changes"], level, magnitude, notes))
    save("12_ccm_decision_stages", _ccm_stages(tables["edges"], level, magnitude, notes))
    if "cases" in tables:
        save("13_ccm_lag_profiles", _lag_profiles(tables["cases"], data_dir, level, magnitude, notes))
    return exports


def plot_scoped_results(tables, *, study, data_dir, output_dir, level, metadata_dir=None, export=export_figure):
    """Draw results for one single-stage comparison from its registered cases."""
    families = {
        "main": ("constant", "linear", "exponential", "aligned"),
        "diagnostics": ("constant", "linear", "exponential", "aligned"),
        "overlap": ("aligned", "separate"),
        "assignment": ("local_y", "local_x"),
    }[study]
    expected = {pair for pair, family in FAMILY.items() if family in families} | {"accurate"}
    cases = tables["cases"]
    cases = cases.loc[(cases.level.eq(level) | cases.pair.eq("accurate")) & cases.pair.isin(expected)]
    if set(cases.pair) != expected or cases.case_id.duplicated().any():
        raise ValueError(f"Incomplete or duplicated case register for the {study} comparison.")
    states = tables["states"].loc[tables["states"].case_id.isin(cases.case_id)].copy()
    if set(states.case_id) != set(cases.case_id) or set(states.pair) != expected:
        raise ValueError(f"Saved decisions do not cover all requested {study} inputs.")
    states["family"] = states.pair.map(FAMILY)
    targets = states.loc[states.level.eq(level), "target_rms_years"].unique()
    if len(targets) != 1 or not np.isfinite(targets[0]):
        raise ValueError("Each result comparison needs a single matched RMS target.")
    magnitude = float(targets[0])
    notes = figure_metadata_directory(data_dir, metadata_dir)
    notes.mkdir(parents=True, exist_ok=True)
    _write_pair_counts(states, notes)
    counts = _counts(states)
    runs = states.history.nunique()
    members = cases.loc[cases.pair.ne("accurate")].groupby(["history", "pair", "process"]).size()
    sample = f"The comparison uses {runs} independent runs of each system"
    if members.nunique() == 1:
        sample += f" and {int(members.iloc[0])} chronology draws per run and X/Y shape pair"
    sample += "."
    exports = []

    def save(stem, summary, artwork, *, caption_gives_target=False):
        fig, axes, _, caption = artwork
        for artist in list(fig.texts):
            if artist.get_gid() == "figure-heading":
                artist.remove()
        target_note = "" if caption_gives_target else f" Each perturbed record has a {magnitude:g}-year RMS age-error target."
        exports.append(export(fig, axes, output_dir, stem, summary, f"{summary} {caption} {sample}{target_note}", data_dir, notes))

    if study == "main":
        save("07_shape_recovery", "Each cell counts how often a method recovered exactly the simulated relationship between X and Y.",
             _shape_recovery(counts, magnitude, f"{runs} independent runs per system. The jitter row combines JA–JA and JB–JB.",
                             jitter_label="Localized jitter (J)"))
    elif study == "overlap":
        save("01_window_overlap", "The bars compare recovery of the known relationship when jitter affects the same or different ages in X and Y.",
             _bars(counts, magnitude, False, standalone=True), caption_gives_target=True)
        save("02_run_variation", "Each line shows how PCMCI+ recovery changed in one run when the three jitter intervals were moved to the same ages in X and Y.",
             _history_lines(states, magnitude, study=study))
    elif study == "assignment":
        save("01_record_assignment", "The bars compare false Y → X detections when jitter is assigned to Y or to X.",
             _bars(counts, magnitude, True, standalone=True))
        save("02_direction_diagnosis", "The cells count X → Y arrows, Y → X arrows and unresolved links when jitter is assigned to Y or to X.",
             _direction_diagnosis(counts, magnitude))
        save("03_run_variation", "Each line shows how often Granger recovered the complete relationship in one run when jitter was assigned first to Y and then to X.",
             _history_lines(states, magnitude, study=study))
    else:
        changes = tables["score_changes"].loc[tables["score_changes"].case_id.isin(cases.case_id)]
        edges = tables["edges"].loc[tables["edges"].case_id.isin(cases.case_id)]
        for table in (edges, changes):
            if (set(table.case_id) != set(cases.case_id) or set(table.pair) != expected
                    or table.duplicated(["case_id", "method", "source"]).any()
                    or not table.groupby("case_id").size().eq(2 * len(METHODS)).all()):
                raise ValueError("Method diagnostics require both directional rows for every requested method and case.")
        save("00_pcmciplus_recovery_by_run_constant_vs_jitter", "Each line compares PCMCI+ recovery under constant uncertainty and localized jitter for the same simulated X and Y.",
             _history_lines(states, magnitude, study=study))
        save("01_directional_scores_redated_minus_accurate", "Re-dating can weaken or strengthen a method’s score for either causal direction.",
             _native_scores(changes, level, magnitude, notes, standalone=True), caption_gives_target=True)
        save("02_ccm_detections_before_and_after_lag_check", "The timing check determines which initial CCM detections persist with accurate dates and with re-dated records.",
             _ccm_stages(edges, level, magnitude, notes, standalone=True))
        fig, axes, summary, caption = _lag_profiles_by_condition(cases, data_dir, level, magnitude, notes)
        exports.append(export(fig, axes, output_dir, "03_ccm_reconstruction_skill_across_time_shifts",
                              summary, f"{summary} {caption}", data_dir, notes))
    return exports
