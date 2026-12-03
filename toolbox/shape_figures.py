"""Question-led figures for the matched-magnitude bivariate experiments.

Read saved scientific tables only. Export numbered plot-only PDFs and matching
captioned PNGs to a flat figure directory; write supporting metadata under agent.
"""

from pathlib import Path
import json

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from toolbox.plotting import add_panel_labels, _publication_fonts, _save_captioned_png


ROOT = Path(__file__).resolve().parents[1]
PROCESSES = ["linear", "nonlinear", "independent"]
METHODS = ["PCMCI+", "LKIF", "GC", "CCM"]
METHOD_LABELS = {"PCMCI+": "PCMCI+", "LKIF": "LKIF", "GC": "GC", "CCM": "CCM-LS"}
METHOD_COLORS = {"PCMCI+": "#0072B2", "LKIF": "#D55E00", "GC": "#009E73", "CCM": "#CC79A7"}
PAIRS = ["CC", "LL", "EE", "JAJA", "JBJB", "JAJB", "JBJA", "CJA", "CJB", "JAC", "JBC"]
PAIR_LABELS = {"accurate": "Accurate", "CC": "C-C", "LL": "L-L", "EE": "E-E",
               "JAJA": "A-A", "JBJB": "B-B", "JAJB": "A-B", "JBJA": "B-A",
               "CJA": "C-A", "CJB": "C-B", "JAC": "A-C", "JBC": "B-C"}
FAMILIES = {"accurate": "Accurate", "CC": "C-C", "LL": "L-L", "EE": "E-E",
            "JAJA": "J aligned", "JBJB": "J aligned", "JAJB": "J separated", "JBJA": "J separated",
            "CJA": "C-J", "CJB": "C-J", "JAC": "J-C", "JBC": "J-C"}
FAMILY_COLORS = {"C-C": "#333333", "L-L": "#0072B2", "E-E": "#D55E00",
                 "J aligned": "#009E73", "J separated": "#009E73", "C-J": "#CC79A7", "J-C": "#E69F00"}
SHAPE_COLORS = {"C": "#333333", "L": "#0072B2", "E": "#D55E00", "JA": "#009E73", "JB": "#CC79A7"}
METRICS = ["x_to_y", "y_to_x", "unresolved", "failed", "correct_graph"]
METRIC_LABELS = {"x_to_y": "X → Y retained", "y_to_x": "Y → X retained",
                 "unresolved": "Unresolved evidence", "failed": "Unavailable decision",
                 "correct_graph": "Exact graph recovery"}
CONTRAST_LABELS = {"overlap": "J aligned − J separated", "assignment": "C-J − J-C"}

COMMON_FIGURE_STEMS = {
    "supplement/00_shape_design": "00_shape_design",
    "checks/00_calibration_validation": "01_calibration_validation",
    "checks/01_chronology_magnitude_acceptance": "02_chronology_magnitude_acceptance",
    "checks/03_chronology_layers": "03_chronology_layers",
    "checks/02_fixed_input_examples": "04_fixed_input_examples",
    "checks/05_pair_mismatch": "05_pair_mismatch",
}
MAIN_FIGURE_STEMS = {
    "paper/01_shape_outcomes": "06_shape_outcomes",
    "supplement/01_all_pair_states": "07_all_pair_states",
    "supplement/02_native_score_changes": "08_native_score_changes",
    "supplement/03_ccm_stages": "09_ccm_stages",
    "checks/04_ccm_lag_profiles": "10_ccm_lag_profiles",
    "paper/02_paired_arrangements": "11_paired_arrangements",
    "supplement/04_x_to_y_contrasts": "12_x_to_y_contrasts",
    "supplement/05_y_to_x_contrasts": "13_y_to_x_contrasts",
    "supplement/06_unresolved_contrasts": "14_unresolved_contrasts",
}
ESCALATION_FIGURE_STEMS = {
    "paper/01_recovery_vs_magnitude": "06_recovery_vs_magnitude",
    "supplement/01_x_to_y_vs_magnitude": "07_x_to_y_vs_magnitude",
    "supplement/02_y_to_x_vs_magnitude": "08_y_to_x_vs_magnitude",
    "supplement/03_unresolved_vs_magnitude": "09_unresolved_vs_magnitude",
    "supplement/04_failed_vs_magnitude": "10_failed_vs_magnitude",
    "supplement/05_assignment_recovery": "11_assignment_recovery",
    "paper/02_arrangement_vs_magnitude": "12_arrangement_vs_magnitude",
    "supplement/06_x_to_y_contrasts": "13_x_to_y_contrasts",
    "supplement/07_y_to_x_contrasts": "14_y_to_x_contrasts",
    "supplement/08_unresolved_contrasts": "15_unresolved_contrasts",
}
FIGURE_STEMS = {**COMMON_FIGURE_STEMS, **MAIN_FIGURE_STEMS, **ESCALATION_FIGURE_STEMS}


def figure_metadata_directory(data_dir, metadata_dir=None):
    """Resolve presentation outputs independently of scientific input files."""
    if metadata_dir is not None:
        return Path(metadata_dir)
    data_dir = Path(data_dir)
    script_stem = data_dir.parent.name if data_dir.name == "matched_shapes" else data_dir.name
    return ROOT / "agent" / "figure_notes" / script_stem


def _project_path(path):
    path = Path(path).resolve()
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return path.as_posix()


def _require(frame, columns, name):
    missing = set(columns) - set(frame.columns)
    if missing:
        raise ValueError(f"{name} lacks columns: {sorted(missing)}")


def _export(fig, axes, output_dir, tier, name, title, caption, data_dir, metadata_dir=None):
    """Use the existing raster-caption implementation without changing old exports."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata_dir = figure_metadata_directory(data_dir, metadata_dir)
    metadata_dir.mkdir(parents=True, exist_ok=True)
    stem = FIGURE_STEMS[f"{tier}/{name}"]
    add_panel_labels(axes, x=-0.12, y=1.025)
    _publication_fonts(fig)
    entry = {"title": title, "caption": caption + f" Source tables: {_project_path(data_dir)}.",
             "tier": tier, "pdf": f"{stem}.pdf", "png": f"{stem}.png",
             "figure_directory": _project_path(output_dir)}
    with mpl.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
        fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight", pad_inches=.13, facecolor="white")
    _save_captioned_png(fig, output_dir / f"{stem}.png", entry)
    plt.close(fig)
    registry_path = metadata_dir / "captions.json"
    registry = json.loads(registry_path.read_text(encoding="utf-8")) if registry_path.exists() else {}
    registry[stem] = entry
    registry_path.write_text(json.dumps(registry, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    lines = ["# Matched-shape figure captions", "", "PDFs contain plots only. PNGs include the captions below.", ""]
    for key, value in sorted(registry.items()):
        lines.extend([f"## {key}: {value['title']}", "", value["caption"], ""])
    (metadata_dir / "captions.md").write_text("\n".join(lines), encoding="utf-8")
    return stem


def _record_status(metadata_dir, status):
    metadata_dir = Path(metadata_dir)
    metadata_dir.mkdir(parents=True, exist_ok=True)
    path = metadata_dir / "figure_status.json"
    existing = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    existing.update({FIGURE_STEMS.get(name, name): value for name, value in status.items()})
    path.write_text(json.dumps(existing, indent=2) + "\n", encoding="utf-8")


def _style_axis(ax, *, fraction=True):
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="0.91", linewidth=.65)
    if fraction:
        ax.set_ylim(-3, 103)
        ax.set_yticks([0, 25, 50, 75, 100])


def _method_legend(fig):
    handles = [Line2D([], [], color=METHOD_COLORS[m], marker="o", ls="none", label=METHOD_LABELS[m]) for m in METHODS]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(.5, 1.0))


def _description(states, level=None):
    uncertain = states[(states.level > 0) & (states.pair != "accurate")]
    if level is not None:
        uncertain = uncertain[uncertain.level == level]
    histories = uncertain.history.nunique()
    block_label = "block" if histories == 1 else "blocks"
    sizes = uncertain.groupby(["history", "process", "level", "pair", "method"]).size()
    counts = str(int(sizes.iloc[0])) if len(sizes) and sizes.nunique() == 1 else "the requested number of"
    magnitudes = sorted(uncertain.target_rms_years.unique())
    targets = ", ".join(f"{value:g}" for value in magnitudes)
    magnitude_label = "Target chronology-error RMS is" if len(magnitudes) == 1 else "Target chronology-error RMS levels are"
    return (f"{magnitude_label} {targets} years; these are population targets, not exact errors of each member. "
            f"Each uncertain condition at a given level contains {histories} simulation-history/chronology-center {block_label} and "
            f"{counts} requested members per block. Accurate-age references contain one input per history and system. "
            "Member repetitions share their history and observed center. Proportions use requested inputs, including failures; "
            "they are descriptive frequencies, not calibrated probabilities of causal correctness.")


def _family_history(summary):
    _require(summary, ["history", "process", "level", "pair", "method", "target_rms_years"] + METRICS, "history_summary")
    selected = summary.copy()
    selected["family"] = selected.pair.map(FAMILIES)
    if selected.family.isna().any():
        raise ValueError("Unknown pairing in history summary.")
    keys = ["history", "process", "level", "method", "family", "target_rms_years"]
    return selected.groupby(keys, as_index=False, dropna=False)[METRICS].mean()


def _shape_outcomes(tables, data_dir, output_dir, level, metadata_dir=None):
    summary = _family_history(tables["history_summary"])
    selected = summary[(summary.level == level) | (summary.family == "Accurate")]
    families = ["Accurate", "C-C", "L-L", "E-E", "J aligned"]
    metrics = ["x_to_y", "y_to_x", "unresolved"]
    fig, axes = plt.subplots(3, 3, figsize=(14.4, 10.4), squeeze=False)
    for row, process in enumerate(PROCESSES):
        for column, metric in enumerate(metrics):
            ax = axes[row, column]
            for mi, method in enumerate(METHODS):
                for fi, family in enumerate(families):
                    values = selected[(selected.process == process) & (selected.method == method) &
                                      (selected.family == family)][metric].to_numpy(float) * 100
                    if not len(values) or not np.all(np.isfinite(values)):
                        raise ValueError(f"Incomplete shape outcome: {process}, {method}, {family}, {metric}.")
                    x = fi + (mi - 1.5) * .15
                    color = METHOD_COLORS[method]
                    ax.vlines(x, values.min(), values.max(), color=color, lw=1.2, alpha=.65)
                    ax.scatter(x + np.linspace(-.025, .025, len(values)), values, color=color, s=11, alpha=.4)
                    ax.scatter(x, values.mean(), color=color, s=34, edgecolors="white", linewidths=.45, zorder=4)
            ax.set_xticks(range(5), ["Accurate", "C-C", "L-L", "E-E", "J-J\naligned"])
            ax.set_title(f"{process.capitalize()} · {METRIC_LABELS[metric]}")
            ax.set_ylabel("Requested inputs (%)")
            _style_axis(ax)
    _method_legend(fig)
    fig.tight_layout(rect=(0, 0, 1, .95), h_pad=2.4, w_pad=2.0)
    caption = (f"Matched-magnitude shape effects at level {level}. Rows show linear, nonlinear and independent systems; "
               "columns show retained X-to-Y arrows, retained Y-to-X arrows and any unresolved evidence. "
               "Only X-to-Y is physically present in the coupled systems; neither direction is present in the independent system. "
               "An unresolved link can coexist with a retained arrow, so columns do not form mutually exclusive categories. "
               "Large points are equal-weight means across history blocks, small points are the block proportions, and bars span their range, not a confidence interval. "
               "Aligned J averages the A-A and B-B placements within each block before comparing histories. "
               "Methods retain their specified decision rules; CCM-LS includes the lag screen. " + _description(tables["states"], level))
    return _export(fig, axes, output_dir, "paper", "01_shape_outcomes", "Shape effects at matched overall chronology error", caption, data_dir, metadata_dir)


def _contrast_points(tables, data_dir, output_dir, level, metric, name, tier, metadata_dir=None):
    contrasts = tables["contrasts"]
    _require(contrasts, ["history", "process", "level", "method", "contrast", metric], "contrasts")
    selected = contrasts[contrasts.level == level]
    fig, axes = plt.subplots(2, 3, figsize=(13.4, 7.7), squeeze=False)
    finite = pd.to_numeric(selected[metric], errors="coerce").to_numpy(float) * 100
    extent = max(12, np.ceil(np.nanmax(np.abs(finite)) / 10) * 10 + 5)
    extent = min(105, extent)
    for row, contrast in enumerate(["overlap", "assignment"]):
        for column, process in enumerate(PROCESSES):
            ax = axes[row, column]
            for mi, method in enumerate(METHODS):
                values = selected[(selected.process == process) & (selected.method == method) &
                                  (selected.contrast == contrast)][metric].to_numpy(float) * 100
                if not len(values) or not np.all(np.isfinite(values)):
                    raise ValueError(f"Incomplete paired contrast: {process}, {method}, {contrast}, {metric}.")
                color = METHOD_COLORS[method]
                ax.scatter(mi + np.linspace(-.08, .08, len(values)), values, color=color, alpha=.5, s=27)
                ax.plot([mi-.19, mi+.19], [values.mean(), values.mean()], color=color, lw=2.7)
            ax.axhline(0, color=".3", lw=.9)
            ax.set_ylim(-extent, extent)
            ax.set_xticks(range(4), [METHOD_LABELS[m] for m in METHODS])
            ax.set_title(f"{process.capitalize()} · {CONTRAST_LABELS[contrast]}")
            ax.set_ylabel(f"{METRIC_LABELS[metric]}\nchange (percentage points)")
            _style_axis(ax, fraction=False)
    fig.tight_layout(h_pad=2.3, w_pad=2)
    caption = (f"Paired arrangement contrasts at level {level}, using {METRIC_LABELS[metric].lower()}. "
               "Top row: mean(A-A, B-B) minus mean(A-B, B-A), where A/B are positions of the same J envelope. "
               "Bottom row: mean(C-A, C-B) minus mean(A-C, B-C), with the physical X-to-Y direction held fixed. "
               "Each point is a contrast within one history/chronology block; the short horizontal line is their arithmetic mean. "
               "Positive values favor the first listed arrangement for this metric; an increase in unresolved or false-direction evidence is not an improvement. "
               "No confidence interval or member-independent significance test is implied. X and Y have different memories and signal composition, "
               "so assignment differences do not isolate a universal causal-role effect. Exact graph recovery requires the known directed graph and no unresolved or failed decision. "
               + _description(tables["states"], level))
    return _export(fig, axes, output_dir, tier, name, f"Paired arrangement contrasts: {METRIC_LABELS[metric].lower()}", caption, data_dir, metadata_dir)


def _all_pair_states(tables, data_dir, output_dir, level, metadata_dir=None):
    states = tables["states"]
    chosen = states[(states.level == level) | (states.pair == "accurate")]
    pairs = ["accurate"] + PAIRS
    fig, axes = plt.subplots(3, 4, figsize=(18.2, 13.0), squeeze=False)
    image = None
    for row, process in enumerate(PROCESSES):
        for column, method in enumerate(METHODS):
            ax = axes[row, column]
            cells = chosen[(chosen.process == process) & (chosen.method == method)].groupby("pair")[METRICS].mean().reindex(pairs)
            if cells.isna().any().any():
                raise ValueError(f"Incomplete all-pair heatmap: {process}, {method}.")
            values = cells.to_numpy(float) * 100
            image = ax.imshow(values, vmin=0, vmax=100, cmap="Blues", aspect="auto")
            for y in range(len(pairs)):
                for x in range(len(METRICS)):
                    value = values[y, x]
                    ax.text(x, y, f"{value:.0f}", ha="center", va="center", fontsize=8,
                            color="white" if value > 65 else "#111111")
            ax.set_xticks(range(5), ["X→Y", "Y→X", "Unres.", "Unavail.", "Exact"], rotation=35, ha="right")
            ax.set_yticks(range(len(pairs)), [PAIR_LABELS[p] for p in pairs])
            ax.set_title(f"{process.capitalize()} · {METHOD_LABELS[method]}")
            ax.tick_params(length=0)
    fig.subplots_adjust(left=.06, right=.92, top=.96, bottom=.07, wspace=.34, hspace=.40)
    bar = fig.add_axes([.94, .18, .012, .64])
    fig.colorbar(image, cax=bar, label="Requested inputs (%)")
    caption = (f"Complete decision components for the accurate reference and all eleven level-{level} pairings. "
               "Cell labels are percentages, rounded only for display; underlying tables retain exact counts and fractions. "
               "A/B denote the two J-envelope placements. X-to-Y and Y-to-X columns count retained arrows independently of unresolved evidence. "
               "Unresolved counts any unresolved link; unavailable counts inputs without a complete usable decision. "
               "Exact recovery requires only X-to-Y in coupled systems, neither direction in independent systems, and no unresolved or unavailable decision. "
               "The columns overlap and must not be summed. Blue intensity represents the numerical fraction, not desirability. "
               + _description(states, level))
    return _export(fig, axes, output_dir, "supplement", "01_all_pair_states", "All pairings and decision components", caption, data_dir, metadata_dir)


def _native_score_changes(tables, data_dir, output_dir, level, metadata_dir=None):
    changes = tables["score_changes"]
    _require(changes, ["process", "level", "pair", "method", "source", "target", "score_change"], "score_changes")
    changes = changes[changes.level == level].copy()
    changes["family"] = changes.pair.map(FAMILIES)
    families = ["C-C", "L-L", "E-E", "J aligned", "J separated", "C-J", "J-C"]
    fig, axes = plt.subplots(3, 4, figsize=(18.2, 11.2), squeeze=False)
    for row, process in enumerate(PROCESSES):
        for column, method in enumerate(METHODS):
            ax = axes[row, column]
            for fi, family in enumerate(families):
                for source, color, offset in [("x", "#0072B2", -.12), ("y", "#D55E00", .12)]:
                    rows = changes[(changes.process == process) & (changes.method == method) &
                                   (changes.family == family) & (changes.source == source)]
                    values = pd.to_numeric(rows.score_change, errors="coerce").to_numpy(float)
                    usable = np.isfinite(values)
                    for field in ["score", "baseline_score"]:
                        if field in rows:
                            usable = usable & np.isfinite(pd.to_numeric(rows[field], errors="coerce").to_numpy(float))
                    for field in ["status", "baseline_status"]:
                        if field in rows:
                            usable = usable & rows[field].eq("ok").to_numpy()
                    values = values[usable]
                    if len(values):
                        lo, mid, hi = np.percentile(values, [25, 50, 75])
                        ax.errorbar(fi + offset, mid, yerr=[[mid-lo], [hi-mid]], fmt="o", markersize=4.5,
                                    capsize=2, color=color, lw=1.1)
                    else:
                        ax.plot(fi + offset, 0, marker="x", color=".4", markersize=5)
            ax.axhline(0, color=".3", lw=.9)
            ax.set_xticks(range(7), ["C-C", "L-L", "E-E", "J aligned", "J separated", "C-J", "J-C"], rotation=40, ha="right")
            ax.set_title(f"{process.capitalize()} · {'Raw CCM' if method == 'CCM' else METHOD_LABELS[method]}")
            ax.set_ylabel("Change in Tp=0 ρ" if method == "CCM" else "Change in native score")
            _style_axis(ax, fraction=False)
    handles = [Line2D([], [], marker="o", color=c, ls="none", label=l) for l, c in [("X → Y", "#0072B2"), ("Y → X", "#D55E00")]]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .95), h_pad=2.4, w_pad=2.1)
    caption = (f"Native-score changes at level {level}, each relative to the same history/system's accurate-age reference. "
               "Points and bars show medians and interquartile ranges across finite paired member changes, not confidence intervals. "
               "Both component scores must be successful and finite; nonsignificant but successful scores remain included. "
               "A grey cross at zero indicates no usable score changes, not a zero effect. A/B placements are pooled within each labeled J family. "
               "Score magnitudes and panel scales differ across methods and must not be compared as common physical causal strengths. "
               "CCM shows the original Tp=0 reconstruction rho, not the maximum lagged skill or a screened score. "
               + _description(tables["states"], level))
    return _export(fig, axes, output_dir, "supplement", "02_native_score_changes", "Within-method native-score changes", caption, data_dir, metadata_dir)


def _ccm_state(row, screened):
    raw = row.get("raw_edge_detected", pd.NA)
    edge = row.get("edge_detected", pd.NA)
    if row.get("status") != "ok" or pd.isna(raw):
        return "Unavailable"
    if not screened:
        return "Retained" if bool(raw) else "Nonsignificant"
    if pd.isna(edge) or row.get("lag_status") == "failed":
        return "Unavailable"
    if not bool(raw):
        if bool(edge):
            raise ValueError("A CCM lag screen cannot upgrade a raw nonsignificant arrow.")
        return "Nonsignificant"
    if bool(edge):
        return "Retained"
    if row.get("lag_status") == "incompatible":
        return "Lag rejected"
    if row.get("lag_status") == "unresolved" or (pd.notna(row.get("unoriented")) and bool(row.get("unoriented"))):
        return "Unresolved"
    raise ValueError(f"Unrecognized CCM stage state for {row.get('case_id')}.")


def _ccm_stages(tables, data_dir, output_dir, level, metadata_dir=None):
    edges = tables["edges"]
    _require(edges, ["raw_edge_detected", "edge_detected", "status", "lag_status", "unoriented"], "CCM edges")
    selected = edges[(edges.method == "CCM") & (edges.level == level)].copy()
    colors = {"Retained": "#0072B2", "Nonsignificant": "#D9D9D9", "Lag rejected": "#D55E00", "Unresolved": "#E6B94C", "Unavailable": "#555555"}
    order = list(colors)
    fig, axes = plt.subplots(3, 2, figsize=(15.3, 10.9), squeeze=False)
    for row, process in enumerate(PROCESSES):
        for column, source in enumerate(["x", "y"]):
            ax = axes[row, column]
            for pi, pair in enumerate(PAIRS):
                records = selected[(selected.process == process) & (selected.source == source) & (selected.pair == pair)]
                if records.empty:
                    raise ValueError(f"Missing requested CCM rows: {process}, {source}, {pair}.")
                for screened, offset in [(False, -.19), (True, .19)]:
                    states = records.apply(lambda item: _ccm_state(item, screened), axis=1)
                    bottom = 0
                    for state in order:
                        fraction = 100 * (states == state).mean()
                        ax.bar(pi + offset, fraction, width=.35, bottom=bottom, color=colors[state],
                               edgecolor="white", linewidth=.25, hatch="///" if not screened else None)
                        bottom = bottom + fraction
            ax.set_xticks(range(len(PAIRS)), [PAIR_LABELS[p] for p in PAIRS], rotation=40, ha="right")
            ax.set_title(f"{process.capitalize()} · {'X → Y' if source == 'x' else 'Y → X'}")
            ax.set_ylabel("Requested directional inputs (%)")
            _style_axis(ax)
    handles = [Patch(facecolor=c, label=s) for s, c in colors.items()]
    handles = handles + [Patch(facecolor="white", edgecolor=".3", hatch="///", label="Raw CCM (left)"), Patch(facecolor="white", edgecolor=".3", label="CCM-LS (right)")]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .91), h_pad=2.2, w_pad=2)
    caption = (f"CCM decision stages at level {level}. Each pair has a hatched raw Tp=0 bar on the left and a solid CCM-LS bar on the right. "
               "Raw significance is determined by the existing cut-and-swap surrogate test. The lag screen can retain, reject or leave unresolved a raw significant arrow; "
               "it cannot upgrade a raw nonsignificant arrow. Unavailable includes failed or missing usable directional decisions. "
               "Fractions sum to 100% within each requested-direction bar. A/B specify J-envelope locations, not shared age errors. "
               + _description(tables["states"], level))
    return _export(fig, axes, output_dir, "supplement", "03_ccm_stages", "Raw CCM and CCM-LS decisions", caption, data_dir, metadata_dir)


def _magnitude_curves(tables, data_dir, output_dir, metric, tier, name, families=None, metadata_dir=None):
    history = _family_history(tables["history_summary"])
    if families is None:
        families = ["C-C", "L-L", "E-E", "J aligned", "J separated"]
    fig, axes = plt.subplots(3, 4, figsize=(17.5, 10.9), squeeze=False)
    for row, process in enumerate(PROCESSES):
        for column, method in enumerate(METHODS):
            ax = axes[row, column]
            base = history[(history.process == process) & (history.method == method) & (history.family == "Accurate")]
            if base.empty:
                raise ValueError("Magnitude curves require the saved accurate reference.")
            baseline = 100 * base[metric].mean()
            for family in families:
                data = history[(history.process == process) & (history.method == method) & (history.family == family)]
                grouped = data.groupby("target_rms_years")[metric].agg(["mean", "min", "max"]).sort_index()
                x = np.r_[0, grouped.index.to_numpy(float)]
                y = np.r_[baseline, grouped["mean"].to_numpy(float) * 100]
                color = FAMILY_COLORS[family]
                linestyle = "--" if family in ["J separated", "J-C"] else "-"
                ax.plot(x, y, color=color, ls=linestyle, marker="o", ms=3.5, lw=1.4)
                ax.fill_between(grouped.index, grouped["min"] * 100, grouped["max"] * 100, color=color, alpha=.075, lw=0)
            ax.set_title(f"{process.capitalize()} · {METHOD_LABELS[method]}")
            ax.set_xlabel("Target chronology-error RMS (years)")
            ax.set_ylabel(f"{METRIC_LABELS[metric]} (%)")
            ax.set_xticks(sorted(history.target_rms_years.unique()))
            _style_axis(ax)
    handles = [Line2D([], [], color=FAMILY_COLORS[f], ls="--" if f in ["J separated", "J-C"] else "-", marker="o", label=f) for f in families]
    fig.legend(handles=handles, loc="upper center", ncol=len(families), frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .95), h_pad=2, w_pad=2)
    caption = (f"{METRIC_LABELS[metric]} across the common chronology-error magnitude axis. Curves are equal-weight averages of history-level requested-input proportions. "
               "Light envelopes span the observed history-level range, not confidence intervals. J aligned averages A-A/B-B and J separated averages A-B/B-A within each history. "
               "The zero-error point is the same accurate reference reused across curves; it is not an additional independent input for each level or shape. "
               "The horizontal axis is the predefined target RMS, not each individual curve's achieved error; calibration and achieved-error diagnostics are supplied separately. "
               "Exact graph recovery excludes unresolved and unavailable inputs. Component retention and unresolved frequencies remain available in supplementary figures. "
               "CCM-LS denotes the complete raw significance plus lag-screen decision. " + _description(tables["states"]))
    return _export(fig, axes, output_dir, tier, name, f"{METRIC_LABELS[metric]} across chronology-error levels", caption, data_dir, metadata_dir)


def _contrast_curves(tables, data_dir, output_dir, metric, tier, name, metadata_dir=None):
    contrasts = tables["contrasts"]
    _require(contrasts, ["target_rms_years", metric], "contrasts")
    fig, axes = plt.subplots(2, 3, figsize=(13.7, 7.7), squeeze=False)
    values = contrasts[metric].to_numpy(float) * 100
    extent = min(105, max(12, np.ceil(np.nanmax(np.abs(values)) / 10) * 10 + 5))
    for row, contrast in enumerate(["overlap", "assignment"]):
        for column, process in enumerate(PROCESSES):
            ax = axes[row, column]
            for method in METHODS:
                selected = contrasts[(contrasts.contrast == contrast) & (contrasts.process == process) & (contrasts.method == method)]
                summary = selected.groupby("target_rms_years")[metric].agg(["mean", "min", "max"]).sort_index()
                x = summary.index.to_numpy(float)
                ax.plot(np.r_[0, x], np.r_[0, summary["mean"].to_numpy(float)*100], color=METHOD_COLORS[method], marker="o", ms=4, lw=1.6)
                ax.fill_between(x, summary["min"]*100, summary["max"]*100, color=METHOD_COLORS[method], alpha=.1, lw=0)
            ax.axhline(0, color=".3", lw=.9)
            ax.set_ylim(-extent, extent)
            ax.set_title(f"{process.capitalize()} · {CONTRAST_LABELS[contrast]}")
            ax.set_xlabel("Target chronology-error RMS (years)")
            ax.set_ylabel(f"{METRIC_LABELS[metric]}\nchange (percentage points)")
            _style_axis(ax, fraction=False)
    _method_legend(fig)
    fig.tight_layout(rect=(0, 0, 1, .94), h_pad=2.3, w_pad=2)
    caption = (f"Within-history arrangement contrasts in {METRIC_LABELS[metric].lower()} across error levels. "
               "The overlap contrast is mean(A-A, B-B) minus mean(A-B, B-A); the assignment contrast is mean(C-A, C-B) minus mean(A-C, B-C). "
               "Lines average paired history contrasts; light envelopes show their range, not confidence intervals. "
               "The zero-error contrast is identically zero because both sides use the same accurate input, not because independent zero-error replicates were fitted. "
               "A positive value means more of the plotted outcome in the first arrangement; this is beneficial only for outcomes whose increase is desirable. "
               "X/Y memories remain different, so assignment results are conditional on this generating system. "
               "The horizontal axis is target RMS; achieved errors are audited separately. " + _description(tables["states"]))
    return _export(fig, axes, output_dir, tier, name, f"Arrangement contrasts across magnitude: {METRIC_LABELS[metric].lower()}", caption, data_dir, metadata_dir)


def plot_shape_study(tables, *, data_dir, output_dir, main_level=2, escalation=False, metadata_dir=None):
    """Plot complete saved results; no estimator or chronology generator is called."""
    metadata_dir = figure_metadata_directory(data_dir, metadata_dir)
    required = ["edges", "states", "history_summary", "contrasts", "score_changes"]
    for key in required:
        if key not in tables or not isinstance(tables[key], pd.DataFrame):
            raise ValueError(f"plot_shape_study requires the saved {key} table.")
    _require(tables["states"], ["history", "process", "level", "pair", "method"] + METRICS, "states")
    state_values = tables["states"][METRICS].to_numpy(float)
    if not np.all(np.isfinite(state_values)) or not np.all(np.isin(state_values, [0, 1])):
        raise ValueError("Complete case states require explicit boolean outcomes, including failed cases; missing decisions must not disappear from denominators.")
    if "case_id" in tables["states"] and tables["states"].duplicated(["case_id", "method"]).any():
        raise ValueError("Duplicate case/method states cannot be pooled in figures.")
    exports = []
    status = {}
    if escalation:
        exports.append(_magnitude_curves(tables, data_dir, output_dir, "correct_graph", "paper", "01_recovery_vs_magnitude", metadata_dir=metadata_dir))
        exports.append(_contrast_curves(tables, data_dir, output_dir, "correct_graph", "paper", "02_arrangement_vs_magnitude", metadata_dir))
        for index, metric in enumerate(["x_to_y", "y_to_x", "unresolved", "failed"], 1):
            exports.append(_magnitude_curves(tables, data_dir, output_dir, metric, "supplement", f"{index:02d}_{metric}_vs_magnitude", metadata_dir=metadata_dir))
        exports.append(_magnitude_curves(tables, data_dir, output_dir, "correct_graph", "supplement", "05_assignment_recovery", ["C-C", "C-J", "J-C", "J aligned"], metadata_dir))
        for index, metric in enumerate(["x_to_y", "y_to_x", "unresolved"], 6):
            exports.append(_contrast_curves(tables, data_dir, output_dir, metric, "supplement", f"{index:02d}_{metric}_contrasts", metadata_dir))
    else:
        exports.append(_shape_outcomes(tables, data_dir, output_dir, main_level, metadata_dir))
        exports.append(_contrast_points(tables, data_dir, output_dir, main_level, "correct_graph", "02_paired_arrangements", "paper", metadata_dir))
        exports.append(_all_pair_states(tables, data_dir, output_dir, main_level, metadata_dir))
        exports.append(_native_score_changes(tables, data_dir, output_dir, main_level, metadata_dir))
        exports.append(_ccm_stages(tables, data_dir, output_dir, main_level, metadata_dir))
        for index, metric in enumerate(["x_to_y", "y_to_x", "unresolved"], 4):
            exports.append(_contrast_points(tables, data_dir, output_dir, main_level, metric, f"{index:02d}_{metric}_contrasts", "supplement", metadata_dir))
        if "cases" in tables:
            name, availability = _lag_examples(tables, data_dir, output_dir, main_level, metadata_dir)
            if name:
                exports.append(name)
            status[FIGURE_STEMS["checks/04_ccm_lag_profiles"]] = availability
    for name in exports:
        status.setdefault(name, "complete")
    _record_status(metadata_dir, status)
    return exports


def _workspace_path(value):
    path = Path(value)
    return path if path.is_absolute() else ROOT / path


def _fixed_example_cases(cases, level):
    _require(cases, ["history", "process", "level", "pair", "member", "case_id"], "cases")
    history = cases.history.min()
    selected = cases[(cases.history == history) & ((cases.pair == "accurate") |
                     ((cases.level == level) & cases.pair.isin(["CC", "JAJA", "JAJB"]) & (cases.member == 0)))]
    if selected.duplicated(["process", "pair"]).any():
        raise ValueError("Fixed examples must select only one case for each process/pair.")
    return history, selected


def _record_examples(tables, data_dir, output_dir, level, metadata_dir=None):
    cases = tables["cases"]
    _require(cases, ["input_path"], "cases")
    history, selected = _fixed_example_cases(cases, level)
    shared_dir = _workspace_path(tables.get("shared_dir", data_dir))
    colors = {"accurate": "#222222", "CC": "#0072B2", "JAJA": "#009E73", "JAJB": "#CC79A7"}
    labels = {"accurate": "Accurate", "CC": "C-C", "JAJA": "J A-A", "JAJB": "J A-B"}
    fig, axes = plt.subplots(3, 2, figsize=(15.5, 10.3), squeeze=False)
    availability, identity = [], []
    for row, process in enumerate(PROCESSES):
        original_path = shared_dir / "generated" / f"h{history}_{process}.csv"
        original = pd.read_csv(original_path, float_precision="round_trip") if original_path.exists() else None
        for item in selected[selected.process == process].to_dict("records"):
            path = _workspace_path(item["input_path"])
            availability.append({"case_id": item["case_id"], "input_path": str(path), "available": path.exists()})
            if not path.exists():
                continue
            series = pd.read_csv(path, float_precision="round_trip")
            _require(series, ["age", "x", "y"], str(path))
            for column, record in enumerate(["x", "y"]):
                axes[row, column].plot(series.age, series[record], color=colors[item["pair"]],
                                       lw=1.1 if item["pair"] != "accurate" else 1.8,
                                       alpha=.85, ls="--" if item["pair"] == "JAJB" else "-",
                                       zorder=4 if item["pair"] == "accurate" else 3)
            if item["pair"] == "accurate" and original is not None:
                cropped = original[(original.age >= series.age.min() - 1e-9) & (original.age <= series.age.max() + 1e-9)]
                same_length = len(cropped) == len(series)
                for record in ["x", "y"]:
                    difference = cropped[record].to_numpy(float) - series[record].to_numpy(float) if same_length else np.array([np.nan])
                    identity.append({"history": history, "process": process, "record": record,
                                     "same_length": same_length, "exact_values": bool(same_length and np.array_equal(cropped[record].to_numpy(), series[record].to_numpy())),
                                     "maximum_absolute_difference": float(np.max(np.abs(difference)))})
        for column, record in enumerate(["x", "y"]):
            ax = axes[row, column]
            ax.set_xlim(15, 10)
            ax.set_xlabel("Age (kyr BP)")
            ax.set_ylabel(f"{record.upper()} (model units)")
            ax.set_title(f"{process.capitalize()} · {record.upper()}")
            _style_axis(ax, fraction=False)
    handles = [Line2D([], [], color=colors[p], lw=1.5, ls="--" if p == "JAJB" else "-", label=labels[p]) for p in colors]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .95), h_pad=2.1, w_pad=2)
    check_dir = figure_metadata_directory(data_dir, metadata_dir)
    check_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(availability).to_csv(check_dir / "record_example_availability.csv", index=False)
    pd.DataFrame(identity).to_csv(check_dir / "zero_error_identity.csv", index=False)
    missing = sum(not row["available"] for row in availability)
    caption = (f"Fixed input examples from history {history}, member 0 at level {level}, with each system's accurate reference. "
               "The 15-10 kyr BP viewing interval and C-C, J A-A and J A-B cases were selected before inspecting causal outcomes; "
               "analysis still uses the full 29-1 kyr interval. Proxy values are unchanged at observation sites, and only their age coordinates and common-grid interpolation differ. "
               "X drives Y after one native 20-year step in the linear and nonlinear systems; the independent system has no cross-variable coupling. "
               "The same original 20-year observations are used in all cases, without preliminary thinning or measurement noise. "
               "The accompanying zero_error_identity.csv compares the saved accurate inputs with the cropped generated data. "
               f"Generated records are read from {shared_dir.resolve().relative_to(ROOT).as_posix()}; case selection and input-file paths are recorded in the source directory's cases.csv. "
               f"Missing saved example inputs: {missing}; no substitute case is chosen.")
    name = _export(fig, axes, output_dir, "checks", "02_fixed_input_examples", "Fixed generated and chronology-perturbed input examples", caption, data_dir, metadata_dir)
    state = "complete" if missing == 0 else f"incomplete: {missing} saved inputs unavailable"
    return name, state


def _lag_examples(tables, data_dir, output_dir, level, metadata_dir=None):
    history, selected = _fixed_example_cases(tables["cases"], level)
    colors = {"accurate": "#222222", "CC": "#0072B2", "JAJA": "#009E73", "JAJB": "#CC79A7"}
    labels = {"accurate": "Accurate", "CC": "C-C", "JAJA": "J A-A", "JAJB": "J A-B"}
    fig, axes = plt.subplots(3, 2, figsize=(14.6, 11.7), squeeze=False)
    availability = []
    for row, process in enumerate(PROCESSES):
        for item in selected[selected.process == process].to_dict("records"):
            path = Path(data_dir) / "lag" / f"{item['case_id']}_profile.csv"
            availability.append({"case_id": item["case_id"], "available": path.exists(), "path": str(path)})
            if not path.exists():
                continue
            profile = pd.read_csv(path, float_precision="round_trip")
            _require(profile, ["source", "target", "lag_kyr", "rho_mean"], str(path))
            for column, source in enumerate(["x", "y"]):
                curve = profile[profile.source == source].sort_values("lag_kyr")
                ax = axes[row, column]
                ax.plot(curve.lag_kyr * 1000, curve.rho_mean, color=colors[item["pair"]], lw=1.7,
                        ls="--" if item["pair"] == "JAJB" else "-")
        for column, source in enumerate(["x", "y"]):
            ax = axes[row, column]
            ax.axvline(0, color=".35", ls=":", lw=.9)
            ax.set_xlabel("Target shift (years; negative = past)")
            ax.set_ylabel("Cross-map ρ (library mean)")
            ax.set_title(f"{process.capitalize()} · {'X → Y' if source == 'x' else 'Y → X'}")
            ax.set_xlim(-300, 300)
            finite_values = np.concatenate([np.asarray(line.get_ydata(), dtype=float) for line in ax.lines])
            finite_values = finite_values[np.isfinite(finite_values)]
            lower = min(-.15, float(finite_values.min()) - .03) if len(finite_values) else -.15
            ax.set_ylim(lower, 1.03)
            ax.set_xticks(np.arange(-300, 301, 100))
            _style_axis(ax, fraction=False)
    handles = [Line2D([], [], color=colors[p], lw=1.5, ls="--" if p == "JAJB" else "-", label=labels[p]) for p in colors]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .95), h_pad=2.2, w_pad=2.1)
    folder = figure_metadata_directory(data_dir, metadata_dir)
    folder.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(availability).to_csv(folder / "lag_profile_availability.csv", index=False)
    missing = sum(not row["available"] for row in availability)
    caption = (f"Saved CCM lag profiles for fixed history {history}, member 0 and level {level}, plus accurate references. "
               "The same C-C, J A-A and J A-B cases are used in the record examples; selection does not depend on recovery or peak shape. "
               "Each line is the native mean across paired random reference libraries at each common-anchor target shift. "
               "X-to-Y denotes reconstruction of X from Y's embedding. Negative interior peaks are temporally compatible with that direction; "
               "the full CCM-LS rule additionally considers library-wise peak classifications and original significance. "
               "A curve maximum is neither the reported native Tp=0 score nor an estimate guaranteed to equal the imposed 20-year physical delay. "
               f"Missing saved profiles: {missing}; blank lines are not replaced by other cases.")
    name = _export(fig, axes, output_dir, "checks", "04_ccm_lag_profiles", "Fixed-case CCM lag profiles", caption, data_dir, metadata_dir)
    state = "complete" if missing == 0 else f"incomplete: {missing} saved profiles unavailable"
    return name, state


def _chronology_curve_examples(packages, shared_dir, data_dir, output_dir, level, metadata_dir=None):
    _require(packages, ["history", "record", "level", "shape", "package_path"], "chronology packages")
    history = packages.history.min()
    selected = packages[(packages.history == history) & (packages.level == level)]
    shapes = ["C", "L", "E", "JA", "JB"]
    fig, axes = plt.subplots(5, 2, figsize=(14.5, 15.4), squeeze=False)
    largest = 0.0
    missing = []
    for row, shape in enumerate(shapes):
        for column, record in enumerate(["x", "y"]):
            ax = axes[row, column]
            package = selected[(selected["shape"] == shape) & (selected.record == record)]
            if len(package) != 1:
                missing.append(f"{record}/{shape}")
            else:
                path = Path(package.iloc[0].package_path)
                path = path if path.is_absolute() else shared_dir / path
                if not path.exists():
                    missing.append(f"{record}/{shape}")
                else:
                    with np.load(path, allow_pickle=False) as saved:
                        age = saved["age_true"]
                        center_error = (saved["age_obs"] - age) * 1000
                        member_error = (saved["ages"] - age[None, :]) * 1000
                    mask = (age >= 1 - 1e-9) & (age <= 29 + 1e-9)
                    largest = max(largest, np.max(np.abs(center_error[mask])), np.max(np.abs(member_error[:, mask])))
                    for curve in member_error:
                        ax.plot(age, curve, color=".70", lw=.65, alpha=.75)
                    ax.plot(age, center_error, color="black", ls=":", lw=1.5)
                    ax.plot(age, member_error[0], color=SHAPE_COLORS[shape], lw=1.35)
            ax.axhline(0, color=".5", lw=.6)
            ax.set_xlim(29, 1)
            ax.set_xlabel("Age (kyr BP)")
            ax.set_ylabel("Age error (years)")
            ax.set_title(f"{record.upper()} · {shape}")
            _style_axis(ax, fraction=False)
    extent = max(10, np.ceil(largest / 10) * 10)
    for ax in axes.ravel():
        ax.set_ylim(-extent, extent)
    handles = [Line2D([], [], color="black", ls=":", label="Observed center"),
               Line2D([], [], color=".7", lw=.8, label="All members"),
               Line2D([], [], color="#0072B2", lw=1.4, label="First member (shape color)")]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .965), h_pad=2.0, w_pad=2.0)
    caption = (f"Chronology-layer examples for fixed history block {history} at level {level}. "
               "Columns show independently generated X and Y packages; rows show C, L, E and the two J placements. "
               "The dotted black curve is the simulated uncertain observed center relative to the true ages. "
               "Grey curves are ordered accepted members generated around that center; the first accepted member is highlighted in the shape color. "
               "Members are not generated around the secretly known true ages. Positive error assigns an observation an older BP age. "
               "All panels share a vertical scale; concentration at matched overall magnitude produces larger local errors. "
               "Only the 29-1 kyr analysis interval is shown; generation and acceptance use the full support. "
               f"Missing fixed packages: {', '.join(missing) if missing else 'none'}.")
    name = _export(fig, axes, output_dir, "checks", "03_chronology_layers", "Observed centers and ordered chronology members", caption, data_dir, metadata_dir)
    return name, "complete" if not missing else f"incomplete: {len(missing)} packages unavailable"


def _calibration_checks(calibration, data_dir, output_dir, metadata_dir=None):
    _require(calibration, ["phase", "level", "shape", "target_rms_years", "member_truth_rms_years", "acceptance_rate"], "calibration_summary")
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8))
    levels = sorted(calibration.level.unique())
    for si, shape in enumerate(["C", "L", "E", "JA", "JB"]):
        for phase, marker, displacement in [("calibration", "x", -.025), ("validation", "o", .025)]:
            for li, level in enumerate(levels):
                frame = calibration[(calibration["shape"] == shape) & (calibration.phase == phase) & (calibration.level == level)]
                if len(frame) != 1:
                    raise ValueError(f"Expected one calibration summary: {shape}, {phase}, {level}.")
                row = frame.iloc[0]
                x = li + (si-2) * .14 + displacement
                ratio = row.member_truth_rms_years / row.target_rms_years
                error = row.get("rms_mc_standard_error_years", 0) / row.target_rms_years
                axes[0].errorbar(x, ratio, yerr=error, fmt=marker, color=SHAPE_COLORS[shape], markersize=4.5, capsize=1.5, lw=.7)
                axes[1].scatter(x, row.acceptance_rate * 100, marker=marker, color=SHAPE_COLORS[shape], s=22)
    axes[0].axhline(1, color=".3", ls="--", lw=.9)
    axes[0].set_ylabel("Achieved / target member-error RMS")
    axes[0].set_title("Calibration and independent validation")
    axes[1].set_ylabel("Accepted / attempted (%)")
    axes[1].set_ylim(-3, 103)
    axes[1].set_title("Whole-curve acceptance")
    labels = [f"L{level}\n{calibration.loc[calibration.level == level, 'target_rms_years'].iloc[0]:g} yr" for level in levels]
    for ax in axes:
        ax.set_xticks(range(len(levels)), labels)
        ax.set_xlabel("Level and target RMS")
        _style_axis(ax, fraction=False)
    handles = [Line2D([], [], marker="o", ls="none", color=SHAPE_COLORS[s], label=s) for s in SHAPE_COLORS]
    handles = handles + [Line2D([], [], marker="x", color=".3", ls="none", label="Calibration"),
                Line2D([], [], marker="o", color=".3", ls="none", label="Validation")]
    fig.legend(handles=handles, loc="upper center", ncol=7, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, .90), w_pad=2.3)
    caption = ("Chronology-only magnitude calibration and independent validation, before fitting any causal method. "
               "The left panel divides achieved population member-to-truth RMS by the predefined target, after the uncertain-center/member layers and whole-curve order/coverage rejection. "
               "Crosses show calibration draws and circles show separate validation draws. JA/JB share an amplitude calibrated jointly, while their validation is shown separately. Error bars are one reported Monte Carlo standard error, not a confidence interval for a causal result. "
               "The right panel shows acceptance rates for the same draws. These relatively large calibration ensembles are distinct from the smaller production history/center blocks; "
               "individual production members and production package means need not equal the target exactly. "
               "No accepted chronology is rescaled, recentered on truth or selected based on causal results.")
    return _export(fig, axes, output_dir, "checks", "00_calibration_validation", "Chronology magnitude calibration and holdout validation", caption, data_dir, metadata_dir)


def _pair_mismatch_checks(pair_errors, data_dir, output_dir, level, metadata_dir=None):
    """Inspect finite-realization pair mismatch without counting reused clocks twice."""
    metrics = ["x_rms_years", "y_rms_years", "relative_rms_years",
               "max_interpolation_gap_x_years", "max_interpolation_gap_y_years"]
    keys = ["history", "level", "pair", "member"]
    _require(pair_errors, keys + metrics, "pair_errors")
    selected = pair_errors[pair_errors.level == level].copy()
    if selected.empty:
        raise ValueError(f"No pair-error diagnostics at level {level}.")
    consistency = selected.groupby(keys)[metrics].nunique(dropna=False)
    if not consistency.eq(1).all().all():
        raise ValueError("Age-error diagnostics differ across process forms that should reuse the same chronology packages.")
    unique = selected.drop_duplicates(keys).sort_values(keys)
    if not np.isfinite(unique[metrics].to_numpy(float)).all():
        raise ValueError("Pair mismatch checks require finite saved input diagnostics.")
    rows = []
    for key, group in unique.groupby(["history", "level", "pair"], sort=False):
        row = dict(zip(["history", "level", "pair"], key))
        row["n_members"] = len(group)
        for column in ["x_rms_years", "y_rms_years", "relative_rms_years"]:
            row[column] = float(np.sqrt(np.mean(group[column].to_numpy(float) ** 2)))
        for column in ["max_interpolation_gap_x_years", "max_interpolation_gap_y_years"]:
            row[column] = float(group[column].max())
        rows.append(row)
    summary = pd.DataFrame(rows)
    fig, axes = plt.subplots(1, 2, figsize=(15.0, 5.1))
    for index, pair in enumerate(PAIRS):
        frame = summary[summary.pair == pair].sort_values("history")
        if frame.empty:
            raise ValueError(f"Missing pair mismatch diagnostics for {pair}.")
        offsets = np.linspace(-.08, .08, len(frame))
        values = frame.relative_rms_years.to_numpy(float)
        axes[0].scatter(index + offsets, values, color="#0072B2", alpha=.65, s=28)
        pooled = np.sqrt(np.mean(values ** 2))
        axes[0].plot([index-.19, index+.19], [pooled, pooled], color="#222222", lw=2.3)
        for record, color, displacement in [("x", "#0072B2", -.16), ("y", "#D55E00", .16)]:
            values = frame[f"max_interpolation_gap_{record}_years"].to_numpy(float)
            axes[1].scatter(index + displacement + offsets*.4, values, color=color, alpha=.65, s=23)
    for ax in axes:
        ax.set_xticks(range(len(PAIRS)), [PAIR_LABELS[p] for p in PAIRS], rotation=35, ha="right")
        ax.set_xlabel("X-Y shape pairing (A/B are J placements)")
        _style_axis(ax, fraction=False)
    axes[0].set_title("Achieved relative age error")
    axes[0].set_ylabel("Inter-record error RMS (years)")
    axes[0].legend(handles=[Line2D([], [], marker="o", ls="none", color="#0072B2", label="History block"),
                            Line2D([], [], color="#222222", lw=2.3, label="Pooled RMS")], frameon=False, loc="best")
    axes[1].set_title("Largest interpolation gap within each block")
    axes[1].set_ylabel("Maximum gap across members (years)")
    axes[1].legend(handles=[Line2D([], [], marker="o", ls="none", color=c, label=r) for r,c in [("X", "#0072B2"), ("Y", "#D55E00")]], frameon=False, loc="best")
    fig.tight_layout(w_pad=2.5)
    folder = figure_metadata_directory(data_dir, metadata_dir)
    folder.mkdir(parents=True, exist_ok=True)
    summary.to_csv(folder / "pair_mismatch_summary.csv", index=False)
    histories = unique.history.nunique()
    member_counts = summary.n_members.unique()
    members = str(int(member_counts[0])) if len(member_counts) == 1 else "the requested"
    caption = (f"Finite-realization pair diagnostics at level {level}. Each point represents one of {histories} history/chronology blocks, "
               f"combining {members} members. Repeated process-form rows are checked for exact agreement and counted only once, "
               "because the linear, nonlinear and independent systems reuse the same age packages. "
               "In panel a, each block's relative RMS is the square root of the mean squared member-wise inter-record error RMS. "
               "Black marks pool the blocks by the same root-mean-square operation, not by averaging their RMS values. "
               "Per-record population calibration and balanced A/B assignments do not force equal realized inter-record error in a small set of packages; "
               "these differences must remain visible when interpreting overlap and assignment contrasts. "
               "Panel b shows the largest saved interpolation gap across members separately for X and Y in each block. "
               "These are descriptive summaries of shared chronology draws, not independent-member error rates. "
               f"The complete plotted values are saved in {_project_path(figure_metadata_directory(data_dir) / 'pair_mismatch_summary.csv')}.")
    return _export(fig, axes, output_dir, "checks", "05_pair_mismatch", "Realized inter-record age mismatch and interpolation gaps", caption, data_dir, metadata_dir)


def plot_chronology_checks(tables, *, data_dir, output_dir, main_level=2, metadata_dir=None):
    """Plot available preparation tables and explicitly record absent check inputs."""
    metadata_dir = figure_metadata_directory(data_dir, metadata_dir)
    exports = []
    status = {}
    shared_dir = _workspace_path(tables.get("shared_dir", data_dir))
    calibration = tables.get("calibration")
    if calibration is None and (shared_dir / "calibration_summary.csv").exists():
        calibration = pd.read_csv(shared_dir / "calibration_summary.csv", float_precision="round_trip")
    if isinstance(calibration, pd.DataFrame) and not calibration.empty:
        exports.append(_calibration_checks(calibration, shared_dir, output_dir, metadata_dir))
    else:
        status["checks/00_calibration_validation"] = "not generated: calibration summary unavailable"
    envelopes = tables.get("envelopes")
    if isinstance(envelopes, pd.DataFrame) and not envelopes.empty:
        age_column = next((c for c in ["age", "age_kyr"] if c in envelopes), None)
        sd_column = next((c for c in ["sd_years", "age_std_years", "proposal_sd_years"] if c in envelopes), None)
        if age_column is None or sd_column is None or "shape" not in envelopes:
            raise ValueError("Envelope checks require age, shape and SD in years.")
        selected = envelopes[envelopes.level == main_level] if "level" in envelopes else envelopes
        fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.2))
        for ax, shapes in zip(axes, [["C", "L", "E"], ["JA", "JB"]]):
            for shape in shapes:
                frame = selected[selected["shape"] == shape].sort_values(age_column, ascending=False)
                ax.plot(frame[age_column], frame[sd_column], label=shape, color=SHAPE_COLORS[shape], lw=1.8)
            ax.invert_xaxis()
            ax.set_xlabel("Age (kyr BP)")
            ax.set_ylabel("Proposal SD (years)")
            ax.legend(frameon=False, loc="upper right")
            ax.set_ylim(0, selected[sd_column].max() * 1.08)
            _style_axis(ax, fraction=False)
        axes[0].set_title("Distributed and age-dependent shapes")
        axes[1].set_title("Two placements of localized uncertainty")
        fig.tight_layout(w_pad=2.5)
        caption = (f"Uncertainty-envelope design at level {main_level}. C is constant; L and E increase toward older ages; "
                   "JA and JB have identical localized peak geometry at different predefined positions. All levels use these fixed geometries, changing only amplitudes. "
                   "The displayed SD is the proposal envelope, not a hard error bound or the achieved RMS of an individual chronology. "
                   "Magnitude matching is evaluated separately after the two chronology layers and order/coverage conditions. "
                   "Aligned envelopes do not imply shared X/Y age-error realizations. Older ages are on the left.")
        exports.append(_export(fig, axes, output_dir, "supplement", "00_shape_design", "Chronology-error shapes and J placements", caption, shared_dir, metadata_dir))
    else:
        status["supplement/00_shape_design"] = "not generated: envelopes table unavailable"

    packages = tables.get("chronology")
    if packages is None:
        packages = tables.get("packages")
    if isinstance(packages, pd.DataFrame) and not packages.empty:
        _require(packages, ["shape", "level", "target_rms_years", "observed_rms_years", "member_truth_rms_years", "accepted_members", "attempted_draws"], "chronology packages")
        fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.5))
        levels = sorted(packages.level.unique())
        for si, shape in enumerate(["C", "L", "E", "JA", "JB"]):
            for li, level in enumerate(levels):
                rows = packages[(packages["shape"] == shape) & (packages.level == level)]
                if rows.empty:
                    continue
                offset = (si - 2) * .12
                for ax, column in zip(axes[:2], ["observed_rms_years", "member_truth_rms_years"]):
                    values = rows[column].to_numpy(float)
                    ax.scatter(li + offset + np.linspace(-.025, .025, len(values)), values, color=SHAPE_COLORS[shape], s=17, alpha=.6)
                    pooled_rms = np.sqrt(np.mean(values ** 2))
                    ax.plot([li+offset-.035, li+offset+.035], [pooled_rms]*2, color=SHAPE_COLORS[shape], lw=2)
                rates = rows.accepted_members.to_numpy(float) / rows.attempted_draws.to_numpy(float)
                axes[2].scatter(li + offset + np.linspace(-.025, .025, len(rates)), rates * 100, color=SHAPE_COLORS[shape], s=17, alpha=.6)
        labels = [f"L{level}\n{packages.loc[packages.level == level, 'target_rms_years'].iloc[0]:g} yr" for level in levels]
        for ax in axes:
            ax.set_xticks(range(len(levels)), labels)
            ax.set_xlabel("Level and target RMS")
            _style_axis(ax, fraction=False)
        axes[0].set_title("Observed centers relative to truth")
        axes[1].set_title("Members relative to truth")
        axes[2].set_title("Whole-curve acceptance")
        axes[0].set_ylabel("Whole-record error RMS (years)")
        axes[1].set_ylabel("Package member error RMS (years)")
        axes[2].set_ylabel("Accepted / attempted (%)")
        axes[2].set_ylim(-3, 103)
        targets = [packages.loc[packages.level == level, "target_rms_years"].iloc[0] for level in levels]
        axes[1].plot(range(len(levels)), targets, marker="_", color="black", ls="--", lw=.9)
        handles = [Line2D([], [], marker="o", ls="none", color=SHAPE_COLORS[s], label=s) for s in SHAPE_COLORS]
        fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False)
        fig.tight_layout(rect=(0, 0, 1, .91), w_pad=2)
        caption = ("Preparation diagnostics for chronology packages from each record/history block, paired across shapes and levels. "
                   "Points show observed-center RMS, package member-to-truth RMS and whole-curve acceptance; short marks combine package errors as the square root of the mean squared package RMS, with equal package weights. "
                   "The dashed black line in the member panel is the predefined target, not an expected center-error line. "
                   "X/Y packages are independent within a history; standard Gaussian streams are reused across shapes and levels, and accepted packages are reused across process forms and pair assignments. "
                   "RMS summaries use the fixed analysis interval and retain mean timing offsets. "
                   "Order and coverage rejection can change achieved magnitudes and shape, so proposal normalization alone is insufficient to establish matching. "
                   "These diagnostics do not use causal outcomes to select or repair chronologies.")
        exports.append(_export(fig, axes, output_dir, "checks", "01_chronology_magnitude_acceptance", "Achieved chronology errors and acceptance", caption, shared_dir, metadata_dir))
        if "package_path" in packages:
            name, state = _chronology_curve_examples(packages, shared_dir, shared_dir, output_dir, main_level, metadata_dir)
            exports.append(name)
            status[name] = state
    else:
        status["checks/01_chronology_magnitude_acceptance"] = "not generated: chronology package table unavailable"
    if "cases" in tables and "input_path" in tables["cases"]:
        name, state = _record_examples(tables, data_dir, output_dir, main_level, metadata_dir)
        exports.append(name)
        status[name] = state
    else:
        status["checks/02_fixed_input_examples"] = "not generated: case input paths unavailable"
    pair_errors = tables.get("pair_errors")
    if pair_errors is None and (Path(data_dir) / "pair_errors.csv").exists():
        pair_errors = pd.read_csv(Path(data_dir) / "pair_errors.csv", float_precision="round_trip")
    if isinstance(pair_errors, pd.DataFrame) and not pair_errors.empty:
        exports.append(_pair_mismatch_checks(pair_errors, data_dir, output_dir, main_level, metadata_dir))
    else:
        status["checks/05_pair_mismatch"] = "not generated: pair-error table unavailable"
    for name in exports:
        status.setdefault(name, "complete")
    _record_status(metadata_dir, status)
    return exports
