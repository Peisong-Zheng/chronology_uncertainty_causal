"""Summarize the paired one- and two-step linear delay experiment."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from toolbox.bivariate import write_table
from toolbox.one_step_magnitude_figures import _outcome_counts
from toolbox.shape_chronology import analysis_weights
from toolbox.shape_figure_export import export_figure
from toolbox.shape_figures import _check_states
from toolbox.shape_input_figures import _trim
from toolbox.shape_result_figures import _matrix


PAIR_LABELS = {"accurate": "Accurate dates", "CC": "Constant (C/C)", "JAJA": "Jitter (JA/JA)"}
METHODS = ["PCMCI+", "LKIF", "GC", "CCM"]


def _timing(cases, config, folder, lag_steps):
    packages = pd.read_csv(folder / "chronology_packages.csv", float_precision="round_trip")
    dates = {}
    for p in packages.itertuples():
        with np.load(folder / p.package_path, allow_pickle=False) as data:
            dates[p.history, p.level, p.record, p.shape] = data["age_true"], data["ages"]
    old, young = config["analysis_old"], config["analysis_young"]
    rows = []
    for c in cases.itertuples():
        steps = lag_steps[c.process]
        lag = steps * config["dt_kyr"]
        gap_mse = reversed_fraction = np.nan
        if c.input_status == "ok":
            if c.pair == "accurate":
                gap_mse = reversed_fraction = 0.0
            else:
                age, x_dates = dates[c.history, c.level, "x", c.x_shape]
                y_age, y_dates = dates[c.history, c.level, "y", c.y_shape]
                if not np.array_equal(age, y_age):
                    raise ValueError("X and Y must share the same true ages.")
                x, y = x_dates[c.member], y_dates[c.member]
                gap_mse = ((1000 * (x - y))**2) @ analysis_weights(age, (old, young))
                # Ages decrease in physical time. Y observed at an older age than X reverses the link.
                apparent_elapsed = x[:-steps] - y[steps:]
                weights = analysis_weights(age[:-steps], (old, young + lag))
                reversed_fraction = (apparent_elapsed < 0) @ weights
        rows.append({"case_id": c.case_id, "history": c.history, "pair": c.pair, "member": c.member,
                     "lag_years": 1000 * lag, "input_status": c.input_status,
                     "same_year_gap_mse_years2": gap_mse, "reversed_fraction": reversed_fraction})
    timing = pd.DataFrame(rows)
    paired = timing.pivot(index=["history", "pair", "member"], columns="lag_years",
                          values="same_year_gap_mse_years2")
    if not np.allclose(paired.iloc[:, 0], paired.iloc[:, 1], rtol=0, atol=0, equal_nan=True):
        raise ValueError("Same-year age differences must match for each draw across the two delay settings.")
    return timing


def _timing_plot(timing, lags):
    pooled = timing.groupby(["lag_years", "pair"]).agg(
        n_requested=("case_id", "size"), n_available=("reversed_fraction", "count"),
        same_year_gap_mse_years2=("same_year_gap_mse_years2", "mean"),
        reversal_pct=("reversed_fraction", "mean"))
    pooled["same_year_gap_rms_years"] = np.sqrt(pooled.pop("same_year_gap_mse_years2"))
    pooled["reversal_pct"] *= 100

    fig, (gap_ax, order_ax) = plt.subplots(1, 2, figsize=(9.35, 3.7), sharey=True)
    fig.subplots_adjust(left=.19, right=.97, bottom=.23, top=.80, wspace=.24)
    y = np.arange(len(PAIR_LABELS))
    shapes = list(PAIR_LABELS)
    gap = pooled.loc[lags[0]].loc[shapes, "same_year_gap_rms_years"]
    gap_ax.scatter(gap, y, color="#355E87", s=54, zorder=3)
    for row, value in enumerate(gap):
        if np.isfinite(value):
            gap_ax.annotate(f"{value:.1f}", (value, row), xytext=(7, 0),
                            textcoords="offset points", va="center", fontsize=11)
    for lag, offset, marker, color in zip(lags, [-.15, .15], ["o", "s"], ["#355E87", "#AE6246"], strict=True):
        values = pooled.loc[lag].loc[shapes, "reversal_pct"]
        order_ax.scatter(values, y + offset, s=46, marker=marker, color=color,
                         label=f"{lag:g}-year lag", zorder=3)
        for row, value in enumerate(values):
            if np.isfinite(value):
                order_ax.annotate(f"{value:.1f}%", (value, row + offset), xytext=(7, 0),
                                  textcoords="offset points", va="center", fontsize=10)
    gap_ax.set(yticks=y, yticklabels=list(PAIR_LABELS.values()), ylim=(len(y) - .5, -.5))
    for ax, maximum in [(gap_ax, gap.max()), (order_ax, pooled.reversal_pct.max())]:
        ax.set_xlim(-.05 * max(1, maximum), 1.30 * max(1, maximum))
        _trim(ax)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", linewidth=.65, color="#DFE3E6")
    gap_ax.set_xlabel("Age gap for same-year samples\n(RMS, years)", fontsize=12)
    order_ax.set_xlabel("Time when the effect appears\nearlier than the cause (%)", fontsize=12)
    order_ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.02), ncol=2,
                    handlelength=1, columnspacing=.9)
    return fig, [gap_ax, order_ax], pooled.reset_index()


def _recovery_plot(counts, lags):
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.15))
    fig.subplots_adjust(left=.18, right=.985, top=.83, bottom=.21, wspace=.14)
    for i, (ax, lag) in enumerate(zip(axes, lags, strict=True)):
        subset = counts[counts.lag_years.eq(lag)]
        exact = subset.pivot(index="pair", columns="method", values="n_correct_graph")
        total = subset.pivot(index="pair", columns="method", values="n_requested")
        exact = exact.loc[list(PAIR_LABELS), METHODS]
        total = total.loc[list(PAIR_LABELS), METHODS]
        orders = subset[["method", "fit_order"]].drop_duplicates().set_index("method").fit_order
        ticks = ["PCMCI+", f"LKIF({orders['LKIF']:.0f})", f"GC({orders['GC']:.0f})", "CCM-LS"]
        labels = list(PAIR_LABELS.values()) if i == 0 else [""] * len(PAIR_LABELS)
        _matrix(ax, exact.to_numpy(int), total.to_numpy(int), ticks, labels,
                plt.get_cmap("coolwarm"), font=12, auto_contrast=True)
        ax.set_title(f"True lag of {lag:g} years", fontsize=12.5, pad=10)
        ax.axhline(.5, color="#42484B", linewidth=1)
    return fig, axes


def _study_delays(config, cases):
    lag_steps = dict(zip(config["process_forms"], config["true_lag_steps"], strict=True))
    lag_years = {form: 1000 * steps * config["dt_kyr"] for form, steps in lag_steps.items()}
    if (len(set(lag_years.values())) != 2 or set(cases.pair) != set(PAIR_LABELS)
            or cases.case_id.duplicated().any() or set(cases.process) != set(lag_years)):
        raise ValueError("The delay figures require two paired linear systems and all three chronology settings.")
    keys = ["history", "pair", "member"]
    groups = cases.groupby(keys).process
    if cases.duplicated(keys + ["process"]).any() or not groups.nunique().eq(len(lag_steps)).all():
        raise ValueError("Each requested run, shape pair and draw must occur once at both delays.")
    return lag_steps, lag_years


def render_lag_sensitivity(config, data_dir, figure_dir, notes_dir, cases, *, states=None, method_orders=None):
    """Draw the chronology check and, when available, the configured recovery comparison."""
    folder, notes = Path(data_dir), Path(notes_dir)
    lag_steps, lag_years = _study_delays(config, cases)
    lags = sorted(lag_years.values())
    timing = _timing(cases, config, folder, lag_steps)
    write_table(timing, notes / "timing_by_draw.csv")
    fig, axes, pooled = _timing_plot(timing, lags)
    write_table(pooled, notes / "timing_by_pair.csv")
    summary = "The same dating errors can change the apparent order of the driver and its delayed response."
    target, = cases.loc[cases.pair.ne("accurate"), "target_rms_years"].unique()
    desc = (f"The records are sampled every {1000 * config['dt_kyr']:g} years. Perturbed records each have a "
            f"target root-mean-square (RMS) age error of {target:g} years. Panel (a) compares the assigned X "
            "and Y ages of samples from the same true year. "
            "Each point pools squared age differences over the analysis interval and the available chronology draws "
            "before taking the square root. Both delays use the same assigned dates. Panel (b) pairs each X "
            "sample with the Y sample it directly affects after the prescribed delay. A reversal occurs "
            "when the assigned Y age is older than the assigned X age. The percentage weights each pair by time "
            "on the true grid, keeps both samples within the analysis interval and averages across available draws. "
            "C/C has constant uncertainty throughout both records. JA/JA has jitter in the same three intervals "
            "in both records, with independent age shifts.")
    stems = [export_figure(fig, axes, figure_dir, "00_timing_and_order", summary, summary + " " + desc, folder, notes)]
    if states is not None:
        stems.append(render_lag_recovery(config, folder, figure_dir, notes, cases,
                                         states=states, method_orders=method_orders))
    return stems


def render_lag_recovery(config, data_dir, figure_dir, notes_dir, cases, *, states, method_orders):
    """Redraw recovery from the selected evidence, checking the orders shown under each panel."""
    folder, notes = Path(data_dir), Path(notes_dir)
    _, lag_years = _study_delays(config, cases)
    lags = sorted(lag_years.values())
    _check_states(states, cases)
    identity = ["case_id", "history", "process", "pair", "member"]
    registered = states[identity].drop_duplicates().merge(cases[identity], how="outer", indicator=True)
    if not registered["_merge"].eq("both").all():
        raise ValueError("Decision histories, delays, pairs and draw numbers must match the input register.")
    if method_orders is None or set(method_orders) != set(lag_years) or "fit_order" not in states:
        raise ValueError("Recovery panels require declared and verified LKIF and GC orders for both delays.")
    order_rows = []
    for process, orders in method_orders.items():
        for method in ("LKIF", "GC"):
            selected = states.loc[states.process.eq(process) & states.method.eq(method)]
            used = selected.fit_order.dropna()
            if (selected.empty or selected.loc[~selected.failed, "fit_order"].isna().any()
                    or not used.eq(orders[method]).all()):
                raise ValueError(f"The fitted {method} order differs from the requested order in {process}.")
            order_rows.append({"lag_years": lag_years[process], "method": method, "fit_order": orders[method]})
    states = states.assign(lag_years=states.process.map(lag_years))
    groups = ["lag_years", "pair", "method"]
    order_table = pd.DataFrame(order_rows)
    order_keys = ["lag_years", "method"]
    counts = _outcome_counts(states, groups).merge(order_table, on=order_keys, how="left", validate="many_to_one")
    run_counts = _outcome_counts(states, groups + ["history"]).merge(
        order_table, on=order_keys, how="left", validate="many_to_one")
    write_table(counts, notes / "outcomes_by_pair.csv")
    write_table(run_counts, notes / "outcomes_by_run.csv")

    # Within-draw changes use the same process innovations and chronology for both true delays.
    paired = states.pivot(index=["method", "pair", "history", "member"], columns="lag_years", values="correct_graph")
    paired.columns = [f"exact_at_{lag:g}_years" for lag in paired.columns]
    write_table(paired.reset_index(), notes / "paired_exact_recovery.csv")
    fig, axes = _recovery_plot(counts, lags)
    summary = "The panels compare recovery of X → Y at two true delays using the method settings shown."
    runs = cases.history.nunique()
    target, = cases.loc[cases.pair.ne("accurate"), "target_rms_years"].unique()
    desc = ("Panel (a) reuses the linear-system results from the main shape comparison. Both panels use "
            "placement A alone for jitter (JA/JA). The main shape comparison pools placements A and B in its "
            "jitter row. The two panels share process innovations and assigned dates. The numbers in parentheses "
            "give the number of lagged time steps included by Liang–Kleeman information flow (LKIF) and Granger "
            "causality (GC). In panel (b), GC includes the two-step delay and the LKIF order follows the lag-order "
            "sensitivity check. Differences between panels for these methods reflect both delay and model order. "
            f"Each cell counts complete recoveries of X → Y alone out of all requested cases, including failed or "
            f"unresolved cases in the denominator. Accurate dates contribute one case per run ({runs} runs). "
            f"Each perturbed row uses {config['n_members']} chronology draws per run at {target:g} years RMS age "
            "error per record.")
    return export_figure(fig, axes, figure_dir, "01_exact_recovery_by_delay", summary, summary + " " + desc,
                         folder, notes)
