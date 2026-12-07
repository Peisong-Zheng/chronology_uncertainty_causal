"""Explain Granger recovery under constant age uncertainty using the saved 02_3 fits."""

import gzip
import json
from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import f

OUTPUT = Path(__file__).resolve().parent
ROOT = OUTPUT.parents[2]
sys.path.insert(0, str(ROOT))
from toolbox.plotting import _save_captioned_png, add_panel_labels

DATA = ROOT / "data/processed/02_3_check_uncertainty_escalation/one_step_magnitude"
SYSTEMS = {"linear": "Linear system", "nonlinear": "Nonlinear system"}
DIRECTIONS = [("x", "True X → Y", "#176683", "o"), ("y", "False Y → X", "#A34B26", "s")]


def main():
    rows = pd.read_csv(DATA / "edges.csv", float_precision="round_trip")
    rows = rows[rows.method.eq("GC") & rows.process.isin(SYSTEMS) & rows.pair.isin(["accurate", "CC"])]
    if not rows.status.eq("ok").all() or not rows.selected_order.eq(1).all():
        raise ValueError("This diagnostic requires successful fixed-order-one Granger fits throughout.")
    example = DATA / "native" / f"{rows.case_id.iat[0]}_GC.json.gz"
    with gzip.open(example, "rt", encoding="utf-8") as handle:
        diagnostics = json.load(handle)["diagnostics"]
    alpha = diagnostics["alpha"]
    fit = diagnostics["fits"]["x_to_y"]
    df1, df2 = fit["df_num"], fit["df_denom"]
    threshold = np.log1p(df1 * f.isf(alpha, df1, df2) / df2)
    # Check the common degrees of freedom and the plotted score threshold against every saved test.
    p_values = f.sf(np.expm1(rows.score) * df2 / df1, df1, df2)
    np.testing.assert_allclose(p_values, rows.p_value, rtol=1e-7, atol=1e-11)
    np.testing.assert_array_equal(rows.score.gt(threshold), rows.edge_detected)
    scores = rows.groupby(["process", "source", "target_rms_years"]).score
    detected = rows.groupby(["process", "source", "target_rms_years"]).edge_detected
    summary = scores.quantile([.25, .50, .75]).unstack()
    summary["percent"] = 100 * detected.mean()
    summary["n"] = detected.count()
    targets = np.sort(rows.target_rms_years.unique())
    x = np.arange(len(targets))
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 6.3), sharex=True, sharey="row")
    fig.subplots_adjust(left=.108, right=.98, top=.84, bottom=.135, wspace=.13, hspace=.20)
    for col, (system, title) in enumerate(SYSTEMS.items()):
        rates, evidence = axes[:, col]
        rates.set_title(title, fontsize=13)
        for source, label, color, marker in DIRECTIONS:
            z = summary.loc[system, source].reindex(targets)
            rates.plot(x, z.percent, marker=marker, label=label, color=color, lw=1.8)
            evidence.plot(x, z[.5], marker=marker, color=color, lw=1.8, zorder=3)
            evidence.vlines(x, z[.25], z[.75], color=color, lw=1.2, alpha=.7)
        evidence.axhline(threshold, color="#555555", lw=1, ls="--")
        rates.set(yticks=[0, 25, 50, 75, 100], ylim=(-6, 106))
        evidence.set(yscale="log", xticks=x, xticklabels=["Accurate" if t == 0 else f"{t:g}" for t in targets])
        for ax in (rates, evidence):
            ax.grid(axis="y", color="#E4E4E4", lw=.6)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
    axes[1, 0].set_ylim(.7 * summary[.25].min(), 1.6 * summary[.75].max())
    axes[0, 0].set_ylabel("Cases reporting arrow (%)")
    axes[1, 0].set_ylabel("Granger score\n(logarithmic axis)")
    fig.supxlabel("Target RMS age error per record (years)", x=.55, y=.033, fontsize=11)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    handles.append(plt.Line2D([], [], ls="--", lw=1, color="#555555"))
    fig.legend(handles, [*labels, f"Nominal p = {alpha:g} threshold (bottom row)"],
               loc="upper center", ncol=3, frameon=False, fontsize=10)
    add_panel_labels(axes, x=-.08, y=1.02)
    count_by_target = summary.loc["linear", "x"].n
    lead = "With constant age uncertainty, the true Granger arrow stays detectable as false reverse detections decline at larger errors."
    caption = (f"{lead} Panels (a) and (b) show each direction separately for the same C/C age draws in "
               "the two simulations. Exact recovery requires X → Y alone. The accurate-date reference "
               f"has {count_by_target.loc[0]} runs per system. Each perturbed level has "
               f"{count_by_target.loc[targets[1]]} requested inputs per system. In (c) and (d), points give "
               "the median of the saved log residual-variance ratios, and vertical segments span the middle "
               "half of case scores. The dashed line gives the score corresponding to the nominal "
               f"order-one SSR F-test cutoff ({threshold:.5f}). Each individual score above this line "
               "produces an arrow. The summaries describe the sampled inputs from three runs.")
    stem = OUTPUT / "cc_directional_detections_and_scores"
    with mpl.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
        fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight", pad_inches=.13)
    _save_captioned_png(fig, stem.with_suffix(".png"), {"title": lead, "caption": caption})
    plt.close(fig)


if __name__ == "__main__":
    main()
