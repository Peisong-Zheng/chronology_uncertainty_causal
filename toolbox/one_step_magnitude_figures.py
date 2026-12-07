"""Draw the chronology checks and causal recovery curves for the one-step magnitude study."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd

from toolbox import bivariate
from toolbox.shape_figure_export import export_figure, project_path
from toolbox.shape_figures import _check_states, _coverage, _write_status
from toolbox.shape_input_figures import LEVEL_COLORS, SHAPES, TEAL, _handle, _keys, _read, _shape_curves, _trim
from toolbox.shape_magnitude_figures import METHODS, STYLES, SYSTEMS, _panel


SHAPE_LABELS = ["Constant (C)", "Linear (L)", "Exponential (E)", "Jitter (JA)", "Jitter (JB)"]
PAIRS = {"CC": "C", "LL": "L", "EE": "E", "JAJA": "JA", "JBJB": "JB"}
FAMILIES = {"accurate": "accurate", "CC": "constant", "LL": "linear_with_age",
            "EE": "exponential_with_age", "JAJA": "aligned", "JBJB": "aligned"}
RESPONSE_STEMS = {process: f"{i:02d}_{process}_shape_response" for i, process in enumerate(SYSTEMS, 4)}


def _rms_table(packages, pairs, cases):
    """Pool squared age errors, counting dates shared by the three systems once."""
    keys = ["level", "history", "pair", "member"]
    measures = ["x_rms_years", "y_rms_years", "relative_rms_years"]
    usable = cases[(cases.level > 0) & cases.input_status.eq("ok")]
    if pairs.case_id.duplicated().any() or set(pairs.case_id) != set(usable.case_id):
        raise ValueError("Timing measurements do not cover every usable X/Y input exactly once.")
    if pairs.groupby(keys)[measures].nunique().gt(1).any().any():
        raise ValueError("Matching systems disagree on their assigned ages.")
    unique = pairs.drop_duplicates(keys).copy()
    unique["shape"] = unique.pair.map(PAIRS)
    unique["gap_mse"] = unique.relative_rms_years**2
    group = ["level", "shape"]
    gap = unique.groupby(group).agg(n_dated_pairs=("gap_mse", "size"), mean_gap_mse=("gap_mse", "mean"))
    p = packages.copy()
    p["sum_mse"] = (p.member_truth_rms_years**2 * p.accepted_members).where(p.accepted_members.gt(0), 0)
    pooled = p.groupby(group).agg(target_rms_years=("target_rms_years", "first"), n_requested=("requested_members", "sum"),
                                  n_dated_records=("accepted_members", "sum"), sum_mse=("sum_mse", "sum")).join(gap)
    pooled["record_rms_years"] = np.sqrt(pooled.sum_mse / pooled.n_dated_records.replace(0, np.nan))
    pooled["gap_rms_years"] = np.sqrt(pooled.mean_gap_mse)
    pooled["gap_reference_years"] = np.sqrt(2) * pooled.target_rms_years
    pooled["n_dated_pairs"] = pooled.n_dated_pairs.fillna(0).astype(int)
    return pooled.drop(columns=["sum_mse", "mean_gap_mse"]).reset_index()


def _measured_errors(pooled, targets):
    fig, axes = plt.subplots(1, 2, figsize=(10.9, 4.35))
    fig.subplots_adjust(left=.133, right=.99, bottom=.19, top=.88, wspace=.48)
    for ax, value, title, reference in zip(axes, ["record_rms_years", "gap_rms_years"],
            ["Assigned versus true age", "Difference between X and Y dates"], [targets, np.sqrt(2)*targets]):
        frame = pooled.pivot(index="shape", columns="target_rms_years", values=value).loc[SHAPES, targets]
        numbers = np.vstack([frame.to_numpy(), reference])
        stripes = np.tile([0, 1, 0, 1, 0, 2], (len(targets), 1)).T
        ax.imshow(stripes, cmap=ListedColormap(["white", "#F1F5F5", "#DFE9EA"]), vmin=0, vmax=2, aspect="auto")
        for (i, j), number in np.ndenumerate(numbers):
            ax.text(j, i, f"{number:.1f}" if np.isfinite(number) else "—",
                    ha="center", va="center", fontweight="bold" if i == len(SHAPES) else "normal")
        ax.set_xticks(range(len(targets)), [f"{t:g}" for t in targets])
        ax.set_yticks(range(len(SHAPES)+1), SHAPE_LABELS+["Reference"])
        ax.set_xlabel("Target age error per record (years RMS)", labelpad=8)
        ax.set_title(title+" (years RMS)", fontsize=11)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    return fig, axes


def _example_offsets(packages, folder, config, notes, levels):
    run = packages.history.min()
    selected = packages.loc[(packages.history == run) & packages.record.eq("x")].set_index(["shape", "level"])
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 6.4), sharex=True, sharey=True)
    fig.subplots_adjust(left=.102, right=.982, bottom=.10, top=.86, wspace=.18, hspace=.36)
    examples = []
    for ax, shape, name in zip(axes.flat, SHAPES[:4], SHAPE_LABELS[:4]):
        ax.axhline(0, ls="--", lw=.9, color="#4B5053")
        # Larger errors below smaller ones so coincident curves remain visible.
        for i, (level, target) in reversed(list(enumerate(levels))):
            package = selected.loc[(shape, level)]
            with np.load(folder / package.package_path, allow_pickle=False) as stored:
                ages = stored["ages"]
                candidate = np.nan
                if len(ages):
                    truth = stored["age_true"]
                    visible = ((truth >= config["analysis_young"] - 1e-9)
                               & (truth <= config["analysis_old"] + 1e-9))
                    candidate = int(stored["accepted_candidate_indices"][0])
                    ax.plot(truth[visible], 1000*(ages[0, visible] - truth[visible]), lw=1.5,
                            color=LEVEL_COLORS[i % len(LEVEL_COLORS)])
                examples.append(dict(history=run, record="x", level=level, target_rms_years=target, shape=shape,
                                     member=0, candidate_index=candidate, available=bool(len(ages)),
                                     package_path=package.package_path))
        ax.set(xlim=(config["analysis_old"], config["analysis_young"]), title=name)
        _trim(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("Assigned age minus true age (years)")
    for ax in axes[-1]:
        ax.set_xlabel("True age (kyr BP)")
    _keys(fig, [_handle(LEVEL_COLORS[i % len(LEVEL_COLORS)], f"{target:g} years RMS")
                for i, (_, target) in enumerate(levels)], .995)
    table = pd.DataFrame(examples)
    bivariate.write_table(table, notes/"example_age_draws.csv")
    caption = (f"The panels follow record X in run {int(run)+1}. Each line is its first accepted draw at that "
               "target and shape of uncertainty. Positive values put samples at older ages. Jitter is shown "
               "at placement A. The generator proposes the same random fluctuations across levels and rejects "
               "entire age curves that break sample order or fail to cover the analysis interval. Different levels "
               "can therefore accept different proposals as their first draw.")
    if not table.available.all():
        caption += f" No accepted example was available for {int((~table.available).sum())} combinations."
    return fig, axes, caption


def _fit_progress(coverage):
    fig, ax = plt.subplots(figsize=(8.0, 3.6))
    fig.subplots_adjust(left=.17, right=.86, top=.94, bottom=.19)
    y = np.arange(len(coverage))
    percent = 100 * coverage.committed / coverage.requested
    ax.barh(y, 100, color="#E6EBEC", height=.57)
    ax.barh(y, percent, color=TEAL, height=.57)
    for i, row in enumerate(coverage.itertuples(index=False)):
        ax.text(103, i, f"{row.committed}/{row.requested}", va="center", clip_on=False)
    ax.set(yticks=y, yticklabels=["Accurate dates" if t == 0 else f"{t:g} years RMS" for t in coverage.target_rms_years],
           xlim=(0, 100), ylim=(len(y)-.4, -.6), xlabel="Requested X/Y inputs with saved causal results (%)")
    _trim(ax)
    return fig, [ax]


def _outcome_counts(states, group):
    fields = ["correct_graph", "x_to_y", "y_to_x", "unresolved", "failed", "usable_x_to_y", "usable_y_to_x"]
    metrics = {f"n_{field}": (field, "sum") for field in fields}
    return states.groupby(group, as_index=False).agg(n_requested=("case_id", "size"), **metrics)


def render_magnitude(config, data_dir, figure_dir, notes_dir, cases, *, states=None):
    """Render checks immediately. Redraw full recovery curves after every target has committed."""
    folder, out, notes = map(Path, (data_dir, figure_dir, notes_dir))
    levels = sorted(((int(k), float(v)) for k, v in config["levels"].items()), key=lambda item: item[1])
    targets = np.array([v for _, v in levels])
    expected = {(level, shape) for level, _ in levels for shape in SHAPES}
    if {(key, x, y) for key, x, y in config["pairs"]} != {(key, shape, shape) for key, shape in PAIRS.items()}:
        raise ValueError("The magnitude comparison requires the five matching X/Y shape pairs.")
    notes.mkdir(parents=True, exist_ok=True)
    catalog = notes / "captions.json"
    if catalog.exists() and any(entry["source_directory"] != project_path(folder)
                                for entry in json.loads(catalog.read_text(encoding="utf-8")).values()):
        raise ValueError(f"Archive the previous figure study before redrawing in {out} and {notes}.")
    if any(out.glob("00_how_error_is_increased.*")):
        raise ValueError(f"Archive the previous two-step figures before redrawing in {out}.")
    envelopes, packages, pairs = (_read(folder / name) for name in
                                  ("shape_envelopes.csv", "chronology_packages.csv", "pair_errors.csv"))
    if (set(packages[["level", "shape"]].itertuples(index=False, name=None)) != expected
            or "draw_seed" not in packages or "center_seed" in packages):
        raise ValueError("The figure register must contain direct chronology draws across the requested levels.")
    coverage = _coverage(cases, folder)
    pending = int(coverage.pending.sum())
    if states is not None:
        if pending:
            raise ValueError("Complete outcome states were supplied while requested cases still await fits.")
        _check_states(states, cases)
    elif not pending:
        states = bivariate.summarize_results(bivariate.collect_results(cases, folder))["states"]
        _check_states(states, cases)
    status = {}

    def save(stem, plot, summary, caption):
        fig, axes = plot
        export_figure(fig, axes, out, stem, summary, summary+" "+caption, folder, notes)
        status[stem] = "complete"

    _, fig, axes, _, _ = _shape_curves(envelopes, config["main_level"], True, direct=True)
    for text in list(fig.texts):
        if text.get_gid() == "figure-heading":
            text.remove()
    save("00_shapes_across_levels", (fig, axes), "The experiment increases age error while keeping its shape fixed.",
         "Each curve gives the local standard deviation of a smooth age shift added directly to the true age. "
         "The legend gives the target root-mean-square (RMS) age error over the whole analysis interval. X and Y "
         "receive independently drawn shifts with the same shape. The jitter panel shows placement A. Placement B "
         "uses the same three intervals shifted to different ages. The accurately dated reference has zero age error.")
    pooled = _rms_table(packages, pairs, cases)
    bivariate.write_table(pooled, notes/"achieved_record_and_pair_rms.csv")
    save("01_measured_age_errors", _measured_errors(pooled, targets),
         "The assigned dates show how closely each shape reaches its target and how far the two records drift apart.",
         "In (a) each accepted shift is measured against the sample’s true age. In (b) the difference is between "
         "the X and Y dates of samples from the same true age. Each cell pools squared differences over age and "
         "draws before taking the square root. The three simulated systems share dates within a run, so shared "
         "chronologies count once. The reference in (a) is the target. The reference in (b) is the target times "
         "the square root of two, as expected for independent, centered errors of equal RMS. A dash denotes "
         "absence of usable dates in that cell.")
    fig, axes, caption = _example_offsets(packages, folder, config, notes, levels)
    save("02_direct_age_shifts", (fig, axes), "Individual chronology draws move samples to younger or older ages.", caption)
    coverage = coverage.drop(columns="imported")  # The historical two-stage import manifest does not apply.
    bivariate.write_table(coverage, notes/"fit_coverage_by_level.csv")
    save("03_fit_availability", _fit_progress(coverage), "The bars show which error levels have saved causal results.",
         "Each row counts X/Y inputs with a committed decision record for all four methods, divided by the "
         f"number requested at that target. A recorded fit failure also counts as committed. {pending:,} of "
         f"{len(cases):,} requested pairs await fitting. Recovery curves use the complete run at all levels.")

    if states is None:
        for stem in RESPONSE_STEMS.values():
            status[stem] = f"not generated: awaiting {pending} requested X/Y fits"
    else:
        keys = ["process", "method", "level", "target_rms_years"]
        individual = _outcome_counts(states, keys+["pair", "history"])
        bivariate.write_table(individual, notes/"outcomes_by_pair_and_run.csv")
        families = states.assign(condition=states.pair.map(FAMILIES))
        if families.condition.isna().any():
            raise ValueError("Unknown X/Y pair in magnitude outcomes.")
        counts = _outcome_counts(families, keys+["condition"])
        bivariate.write_table(counts, notes/"pooled_outcome_counts.csv")
        conditions = ["constant", "linear_with_age", "exponential_with_age", "aligned"]
        for process, stem in RESPONSE_STEMS.items():
            fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.25), sharex=True, sharey=True)
            fig.subplots_adjust(left=.10, right=.97, top=.86, bottom=.11, wspace=.14, hspace=.29)
            for ax, (method, label) in zip(axes.flat, METHODS.items()):
                _panel(ax, counts, process, method, conditions, "correct_graph", targets)
                ax.set_title("CCM-LS" if method == "CCM" else label)
            handles = [_handle("black", "Accurate dates", marker="D", style="none")]
            for condition, label in zip(conditions, ["Constant (C)", "Linear (L)", "Exponential (E)", "Jitter (J)"]):
                _, color, marker, style = STYLES[condition]
                handles.append(_handle(color, label, marker=marker, style=style))
            _keys(fig, handles, .995)
            fig.supxlabel("Target age error per record (years RMS)", y=.024, fontsize=11)
            fig.supylabel("Exact recovery (% of requested cases)", x=.015, fontsize=11)
            truth = "neither cross-variable arrow" if process == "independent" else "X → Y alone"
            summary = f"The curves show how often each method recovered the known relationship in the {process} system."
            save(stem, (fig, axes), summary, f"Exact recovery requires {truth}, two usable direction checks and "
                 "no unresolved link. Each percentage uses all requested cases, including failures. The black point "
                 "summarizes accurate dates. Colored points represent the four shapes of uncertainty at each target. "
                 "Jitter combines the two matching placements JA/JA and JB/JB. Both records have the same shape and "
                 "independent date shifts. Markers have small horizontal offsets so overlapping results remain visible.")
    _write_status(notes, out, status, pending=0, escalation=False)
    return [stem for stem, state in status.items() if state == "complete"]
