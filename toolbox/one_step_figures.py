"""Present the main one-step experiment, its two sensitivity tests, and method diagnostics."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from toolbox.bivariate import file_digest
from toolbox.one_step_model_figure import model_truth_figure
from toolbox.one_step_record_figure import record_comparison
from toolbox.one_step_workflow_figure import workflow_figure
from toolbox.shape_chronology import analysis_weights
from toolbox.shape_figure_export import ROOT, export_figure, project_path
from toolbox.shape_figures import _check_states, _coverage, _write_status
from toolbox.shape_input_figures import (
    INK, NAMES, PAIR_ORDER, RUST, SHAPES, TEAL, _age, _handle, _identity, _keys,
    _package, _pair_design, _pair_labels, _relative_summary, _study_pair_design,
    _sensitivity_design, _shape_curves, _trim,
)
from toolbox.shape_result_figures import plot_main_results


# The shared plot builders also serve the historical two-step experiment.
# Only the current one-step edition moves their headings below the PNG.
SHARED_CAPTION_LEADS = {
    "00_where_dating_error_falls": "The shape of uncertainty describes how the size of the possible age error varies from younger to older samples.",
    "01_which_records_are_paired": "The experiment tests eleven shape pairs, with one shape of uncertainty assigned to X and one to Y.",
    "06_shape_recovery": "Each cell counts how often a method recovered exactly the simulated relationship between X and Y.",
    "07_window_overlap": "The bars show how often a method recovered the true X–Y relationship when jitter affected the same or different parts of the two records.",
    "08_record_assignment": "The bars compare false Y → X detections when localized dating uncertainty is assigned to Y or to X.",
    "09_direction_diagnosis": "Each row shows how often a method reports either direction or leaves a link unresolved when the shapes of uncertainty are exchanged between X and Y.",
    "10_history_variation": "Each line compares recovery of the known relationship under two assignments of the shapes of uncertainty in the same simulation run.",
    "11_native_score_changes": "The points show how re-dating changes each method’s score for each causal direction relative to accurate dates.",
    "12_ccm_decision_stages": "CCM’s timing check determines which initially detected arrows are retained.",
    "13_ccm_lag_profiles": "The curves show how well CCM reconstructs the proposed cause at earlier and later times in one run of each system.",
}


def _export_one_step(fig, axes, output_dir, stem, title, caption, data_dir, notes):
    for artist in list(fig.texts):
        if artist.get_gid() == "figure-heading":
            artist.remove()
    summary = title if title.endswith(".") else SHARED_CAPTION_LEADS.get(stem, title)
    if not caption.startswith(summary):
        caption = f"{summary} {caption}"
    return export_figure(fig, axes, output_dir, stem, summary, caption, data_dir, notes)


def _verify_preparation(data_dir, settings):
    manifest = json.loads((data_dir / "shared_inputs_complete.json").read_text(encoding="utf-8"))
    if manifest["identity"]["science"] != settings:
        raise ValueError("The figure settings differ from the committed preparation.")
    hashes = manifest["sha256"]
    required = {"chronology_packages.csv", "shape_envelopes.csv", "preparation_checks.csv"}
    if not required.issubset(hashes):
        raise ValueError("The preparation manifest is missing a required figure input.")
    for name, expected in hashes.items():
        if file_digest(data_dir / name) != expected:
            raise ValueError(f"Committed figure input changed: {name}")
    case_plan = json.loads((data_dir / "case_plan.json").read_text(encoding="utf-8"))
    if case_plan["identity"]["science"] != settings or file_digest(data_dir / "cases.csv") != case_plan["sha256"]:
        raise ValueError("The case register used for figures differs from its preparation commit.")


def _magnitude(packages, level, notes):
    selected = packages.loc[packages.level == level]
    if selected.target_rms_years.isna().any() or selected.target_rms_years.nunique() != 1:
        raise ValueError("The age-error comparison requires a common RMS target across all experimental draws.")
    target = selected.target_rms_years.iloc[0]
    rows = []
    for shape in SHAPES:
        block = selected.loc[selected["shape"] == shape]
        if block.empty or block.duplicated(["history", "record"]).any():
            raise ValueError(f"Invalid production packages for {shape}.")
        usable = block[block.accepted_members > 0]
        pooled = (np.sqrt(np.average(usable.member_truth_rms_years**2, weights=usable.accepted_members))
                  if len(usable) else np.nan)
        rows.append({"shape": shape, "target_years": target, "experiment_rms_years": pooled,
                     "experiment_records": len(block), "experiment_requested": int(block.requested_members.sum()),
                     "experiment_accepted": int(block.accepted_members.sum()), "experiment_attempted": int(block.attempted_draws.sum())})
    table = pd.DataFrame(rows)
    table.to_csv(notes / "chronology_magnitude_summary.csv", index=False)
    fig, ax = plt.subplots(figsize=(7.7, 4.2))
    achieved = table.experiment_rms_years.dropna()
    x_min, x_max = .90 * target, 1.10 * target
    if not achieved.empty:
        x_min = max(0, min(x_min, achieved.min() - .03 * target))
        x_max = max(x_max, achieved.max() + .07 * target)
    ax.axvline(target, color=INK, lw=1.35, ls="--", zorder=1)
    for i, value in enumerate(table.experiment_rms_years):
        if pd.notna(value):
            ax.scatter(value, i, color=RUST, marker="D", s=42, zorder=3)
            left_of_target = value < target
            ax.annotate(f"{value:.2f}", (value, i), xytext=(-8 if left_of_target else 8, 0),
                        textcoords="offset points", ha="right" if left_of_target else "left",
                        va="center", fontsize=10)
        else:
            ax.text(.02, i, "No accepted draws", transform=ax.get_yaxis_transform(), va="center")
    ax.set(yticks=range(len(SHAPES)), yticklabels=[NAMES[s] for s in SHAPES], ylim=(len(SHAPES)-.5, -.5),
           ylabel="Shape of uncertainty", xlabel="RMS difference between assigned and true ages (years)",
           xlim=(x_min, x_max))
    _trim(ax)
    ax.grid(axis="x", color="#DEE6E8", lw=.6)
    ax.tick_params(axis="y", length=0)
    _keys(fig, [_handle(INK, f"{target:g}-year target", style="--"),
                _handle(RUST, "Dates used in the causal experiment", marker="D", style="none")], .925)
    fig.subplots_adjust(left=.19, right=.965, top=.78, bottom=.15)
    runs = selected.history.nunique()
    sample = "The companion table gives the number of accepted and requested draws for each row."
    if (selected.accepted_members.nunique() == 1 and set(selected.record) == {"x", "y"}
            and table.experiment_records.eq(2 * runs).all()):
        draws = int(selected.accepted_members.iloc[0])
        sample = (f"The experiment uses {runs} independent runs of each system. In each run we draw "
                  f"{draws} chronologies for X and {draws} for Y, giving {2 * runs * draws} distinct chronologies per row.")
    summary = (f"Across the shapes of uncertainty, the dates used in the causal experiment have RMS errors of "
               f"{achieved.min():.2f} to {achieved.max():.2f} years."
               if len(achieved) == len(SHAPES) else
               "The diamonds compare the RMS age error in the experiment across the shapes of uncertainty.")
    caption = (f"The rows show four shapes of uncertainty, with the localized shape shown twice for window "
               f"placements A and B. The dashed line marks the {target:g}-year target per record. Each diamond "
               "summarizes the differences between assigned and true sample ages, squared and averaged over "
               f"29–1 kyr BP and across the age curves before taking the square root. {sample} "
               "The linear, nonlinear and independent systems use the same dates for matching runs, "
               "so each chronology counts once.")
    return "02_are_shapes_matched", fig, [ax], summary, caption


def _direct_offsets(packages, shared, level):
    selected = packages.loc[packages.level == level]
    history = selected.history.min()
    fig, axes = plt.subplots(len(SHAPES), 2, figsize=(11.9, 11), sharex=True, sharey=True)
    for i, shape in enumerate(SHAPES):
        for j, (record, color) in enumerate([("x", TEAL), ("y", RUST)]):
            ax = axes[i, j]
            age, dates = _package(selected, shared, history, record, level, shape, fields=("age_true", "ages"))
            within = (age >= 1-1e-9) & (age <= 29+1e-9)
            displacement = (dates[:,within] - age[within]) * 1000
            ax.axhline(0, color=INK, lw=.75, ls="--")
            if len(dates):
                ax.plot(age[within], displacement[1:].T, color="#B9C6CA", lw=.72)
                ax.plot(age[within], displacement[0], color=color, lw=1.55)
            else:
                ax.text(.5, .5, "No accepted chronology", ha="center", transform=ax.transAxes)
            _age(ax)
            ax.set_title(f"{record.upper()} · {NAMES[shape]}", loc="left")
            if j == 0:
                ax.set_ylabel("Age shift (years)\nPositive = too old")
            if i == len(SHAPES)-1:
                ax.set_xlabel("True age (kyr BP)")
    _keys(fig, [_handle(INK, "Accurate ages", style="--"), _handle(TEAL, "First X draw"),
                _handle(RUST, "First Y draw"), _handle("#9DAFB5", "Other draws")], .957)
    fig.subplots_adjust(left=.101, right=.982, bottom=.06, top=.89, hspace=.55, wspace=.115)
    caption = (f"All accepted offset curves are shown for run {int(history) + 1}. Each curve "
               "is a single smooth displacement added directly to the true dates. A positive value dates the "
               "sample too old. X and Y use independent random streams. Within a record, paired shape comparisons "
               "use the same sequence of proposed random curves; shape-specific rejection can change which "
               "proposals are accepted. Local peaks A and B occupy different windows. All panels use the same scale.")
    summary = "Each curve shows how far one draw shifts the samples in X or Y from their true ages."
    return "03_direct_age_offsets", fig, axes, summary, caption


def _relative_timing(pairs, cases, packages, shared, level, settings, notes):
    """Measure how far apart X and Y date observations taken at the same true age."""
    all_history = _relative_summary(pairs)
    history = all_history.loc[all_history.level == level].copy()
    requested = cases.loc[cases.level == level, ["history", "pair", "member"]].drop_duplicates()
    usable = pairs.loc[pairs.level == level, ["history","pair","member"]].drop_duplicates()
    lag_years = 1000 * settings["true_lag_kyr"]
    arrays = {}
    shape_lookup = cases.loc[cases.level == level, ["pair","x_shape","y_shape"]].drop_duplicates().set_index("pair")
    for p in packages.loc[packages.level == level].itertuples():
        with np.load(shared / p.package_path, allow_pickle=False) as z:
            arrays[(p.history, p.record, p.shape)] = (z["age_true"], z["ages"])
    fractions = []
    for (h,pair), group in usable.groupby(["history", "pair"]):
        shapes = shape_lookup.loc[pair]
        age, x = arrays[h, "x", shapes.x_shape]
        y_age, y = arrays[h, "y", shapes.y_shape]
        if not np.array_equal(age, y_age):
            raise ValueError(f"Different original ages in {pair}, history {h}.")
        indices = group.member.to_numpy(int)
        weights = analysis_weights(age, (settings["analysis_old"], settings["analysis_young"]))
        offset = 1000*(x[indices] - y[indices])
        fraction = ((np.abs(offset) > lag_years) @ weights).mean()
        fractions.append({"history": h, "pair": pair, "fraction_beyond_true_lag": fraction})
    expected = requested.groupby(["history", "pair"]).size().rename("requested_pairs").reset_index()
    result = expected.merge(history, on=["history","pair"], how="left", validate="one_to_one").merge(
        pd.DataFrame(fractions, columns=["history","pair","fraction_beyond_true_lag"]),
        on=["history","pair"], how="left", validate="one_to_one")
    result["n_members"] = pd.to_numeric(result.n_members).fillna(0).astype(int)
    result.to_csv(notes / "pair_mismatch_summary.csv", index=False)
    targets = cases.loc[cases.level == level, "target_rms_years"].unique()
    if len(targets) != 1 or not np.isfinite(targets[0]) or targets[0] <= 0:
        raise ValueError("The relative timing comparison requires one positive per-record RMS target.")
    target = targets[0]
    reference = np.sqrt(2) * target
    fig, (gap_ax, time_ax) = plt.subplots(1, 2, figsize=(10.8, 4.6), sharey=True)
    gap_ax.axvline(reference, color="#434B56", ls="--", lw=1.3,
                   label=f"Expected RMS gap ({reference:.1f} years)")
    pooled_values = []
    pair_order = [pair for pair in PAIR_ORDER if pair in shape_lookup.index]
    for i, pair in enumerate(pair_order):
        block = result[(result.pair == pair) & (result.n_members > 0)]
        if block.empty:
            for ax in (gap_ax, time_ax):
                ax.text(.03, i, "Unavailable", va="center", transform=ax.get_yaxis_transform())
            continue
        pooled = np.sqrt(np.average(block.relative_rms_years**2, weights=block.n_members))
        percent = 100 * np.average(block.fraction_beyond_true_lag, weights=block.n_members)
        pooled_values.append(pooled)
        gap_ax.scatter(pooled, i, s=65, color="#355E87", zorder=3)
        left = pooled < reference
        gap_ax.annotate(f"{pooled:.2f}", (pooled, i), xytext=(-9 if left else 9, 0),
                        textcoords="offset points", ha="right" if left else "left",
                        va="center", fontsize=12)
        time_ax.barh(i, percent, height=.44, color="#AE6246", zorder=2)
        inside = percent > 85
        time_ax.annotate(f"{percent:.1f}%", (percent, i), xytext=(-6 if inside else 6, 0),
                         textcoords="offset points", ha="right" if inside else "left",
                         va="center", fontsize=12, color="white" if inside else INK)
    deviation = max((abs(v - reference) for v in pooled_values), default=0)
    half_width = max(.12 * reference, 1.6 * deviation)
    gap_ax.set(yticks=range(len(pair_order)), yticklabels=_pair_labels(cases, pair_order),
               ylim=(len(pair_order)-.5, -.5), xlim=(max(0, reference-half_width), reference+half_width))
    gap_ax.set_ylabel("Shape of uncertainty in X / Y", fontsize=13, labelpad=9)
    gap_ax.set_xlabel("X–Y age gap (RMS, years)", fontsize=13, labelpad=8)
    gap_ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.01), frameon=False, fontsize=11)
    time_ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100])
    time_ax.set_xlabel(f"Time with an X–Y age gap\nover {lag_years:g} years (%)", fontsize=13, labelpad=8)
    for ax in (gap_ax, time_ax):
        _trim(ax)
        ax.tick_params(labelsize=12)
        ax.tick_params(axis="y", length=0, pad=6)
        ax.grid(axis="x", color="#E2E4E7", lw=.7)
    fig.subplots_adjust(left=.25, right=.975, top=.87, bottom=.20, wspace=.24)
    summary = ("The two panels show how far apart X and Y date samples from the same year "
               "and how often that gap exceeds the causal lag.")
    caption = ("Rows give the shape of uncertainty in X and Y. Localized A and B place three intervals "
               "of jitter at different ages. Panel (a) shows the root-mean-square (RMS) difference between "
               f"assigned ages. With independent age errors of {target:g} years RMS per record, the expected "
               f"gap is √({target:g}² + {target:g}²) ≈ {reference:.1f} years (dashed line). "
               f"Panel (b) shows the percentage of the {settings['analysis_old']:g}–{settings['analysis_young']:g} kyr BP "
               f"interval for which the absolute age gap is greater than {lag_years:g} years, the true X-to-Y lag "
               "in the coupled systems. We calculate this percentage for each paired chronology draw and average "
               "over draws and runs. The three simulated systems share these dates, so each draw counts once.")
    return "05_how_far_records_drift_apart", fig, [gap_ax, time_ax], summary, caption


def _figure_study(cases, settings, level, study):
    """Identify the comparison from its committed ordered assignments."""
    matching = {"CC", "LL", "EE", "JAJA", "JBJB"}
    overlap = {"JAJA", "JBJB", "JAJB", "JBJA"}
    assignment = {"CJA", "CJB", "JAC", "JBC"}
    cases_at_level = cases.loc[cases.level.eq(level), ["pair", "x_shape", "y_shape"]]
    assignments = set(cases_at_level.itertuples(index=False, name=None))
    if assignments != set(map(tuple, settings["pairs"])):
        raise ValueError("The case assignments differ from the ordered X/Y shape pairs in the settings.")
    if any(x not in SHAPES or y not in SHAPES or key != x+y for key, x, y in assignments):
        raise ValueError("An X/Y pair name disagrees with its assigned shapes.")
    if set(cases.loc[cases.level.eq(0), "pair"]) != {"accurate"}:
        raise ValueError("Each study requires its accurate-date reference.")
    pairs = {key for key, _, _ in assignments}
    studies = {"main": matching, "overlap": overlap, "assignment": assignment,
               "integrated": matching | overlap | assignment}
    if study is None:
        study = next((key for key, expected in studies.items() if pairs == expected), None)
    if study == "diagnostics" and pairs == matching:
        return study
    if study not in studies or pairs != studies[study]:
        raise ValueError(f"The requested figure study {study!r} does not match the prepared pairs {sorted(pairs)}.")
    return study


def plot_one_step(tables, *, data_dir, output_dir, main_level, metadata_dir=None, study=None):
    """Export one comparison's design and results, or the main data's diagnostic figures."""
    data_dir, output_dir = Path(data_dir), Path(output_dir)
    settings = json.loads((data_dir / "parameters.json").read_text(encoding="utf-8"))["science"]
    _verify_preparation(data_dir, settings)
    notes = (Path(metadata_dir) if metadata_dir is not None
             else ROOT / "agent" / "figure_notes" / output_dir.name)
    notes.mkdir(parents=True, exist_ok=True)
    catalog = notes / "captions.json"
    old = {}
    if catalog.is_file():
        old = json.loads(catalog.read_text(encoding="utf-8"))
        if any(entry.get("source_directory") != project_path(data_dir) for entry in old.values()):
            raise ValueError(f"The caption folder contains figures for another scientific run: {notes}")
    if (output_dir / "03_chronology_layers.pdf").is_file() or (output_dir / "03_chronology_layers.png").is_file():
        raise ValueError(f"Archive the previous two-step figures before publishing in {output_dir}.")
    inputs = {}
    for key, filename in [("cases","cases"), ("chronology","chronology_packages"),
                          ("envelopes","shape_envelopes"),
                          ("pair_errors","pair_errors")]:
        provided = tables.get(key)
        inputs[key] = (provided if provided is not None else
                       pd.read_csv(data_dir / f"{filename}.csv", float_precision="round_trip", keep_default_na=False))
    cases, packages = inputs["cases"], inputs["chronology"]
    if "draw_seed" not in packages or "center_seed" in packages:
        raise ValueError("One-step figures require directly perturbed chronologies.")
    if set(cases.loc[cases.level > 0, "level"]) != {main_level}:
        raise ValueError("One-step main figures require one nonzero error level.")
    study = _figure_study(cases, settings, main_level, study)
    first = {"main": "00_model_truth", "integrated": "00_where_dating_error_falls",
             "overlap": "00_jitter_placements", "assignment": "00_record_assignment_design",
             "diagnostics": "00_pcmciplus_recovery_by_run_constant_vs_jitter"}[study]
    initial_figs = {p.stem for suffix in ("pdf", "png") for p in output_dir.glob(f"00_*.{suffix}")}
    initial_figs.update(name for name in old if name.startswith("00_"))
    # Recognize earlier figure names only after verifying their scientific run.
    allowed_first = {first}
    if study == "main" and "00_where_dating_error_falls" in old:
        allowed_first.add("00_where_dating_error_falls")
    if study == "diagnostics" and "00_run_variation" in old:
        allowed_first.add("00_run_variation")
    if initial_figs - allowed_first:
        raise ValueError(f"Archive the previous figure study before writing new plots in {output_dir} or {notes}.")
    requested = cases.loc[cases.level.eq(main_level) & cases.input_status.eq("ok")]
    pairs = inputs["pair_errors"]
    keys = ["case_id", "history", "process", "level", "pair", "member"]
    if pairs.case_id.duplicated().any() or set(requested[keys].itertuples(index=False, name=None)) != set(
            pairs[keys].itertuples(index=False, name=None)):
        raise ValueError("The timing diagnostics and committed, usable case register disagree.")
    status = {}
    superseded = set()

    def save(artwork, *, fixed_stem=False):
        name, fig, axes, title, caption = artwork
        if study == "main" and not fixed_stem:
            if not title.endswith("."):
                title = SHARED_CAPTION_LEADS.get(name, title)
            numbered = f"{len(status):02d}_{name.split('_', 1)[1]}"
            if numbered != name:
                superseded.add(name)
                name = numbered
        _export_one_step(fig, axes, output_dir, name, title, caption, data_dir, notes)
        status[name] = "complete"
        return name

    if study in {"main", "integrated"}:
        if study == "main":
            save(model_truth_figure(data_dir))
        save(_shape_curves(inputs["envelopes"], main_level, False, direct=True))
        if study == "main":
            save(_study_pair_design(cases, main_level))
        else:
            save(_pair_design(cases, inputs["envelopes"], main_level))
        save(_magnitude(packages, main_level, notes))
        save(_direct_offsets(packages, data_dir, main_level))
        identity = _identity(cases, data_dir, notes)
        if not identity.exact_values.all():
            raise ValueError("The zero-error interpolation differs from the simulated observations.")
        run = cases.history.min()
        example = packages.loc[(packages.history == run) & (packages.level == main_level)
                               & packages["shape"].eq("C")].copy()
        example["signal_path"] = f"generated/h{run}_linear.csv"
        example[["history", "record", "level", "shape", "target_rms_years", "signal_path", "package_path",
                 "requested_members", "accepted_members"]].to_csv(notes / "record_example_availability.csv", index=False)
        record_stem = save(record_comparison(example, data_dir, settings["analysis_old"], settings["analysis_young"]))
        if (example.accepted_members < example.requested_members).any():
            status[record_stem] = "partial: some requested chronology draws were unavailable"
        save(_relative_timing(inputs["pair_errors"], cases, packages, data_dir, main_level, settings, notes))
    elif study in {"overlap", "assignment"}:
        save(_sensitivity_design(inputs["envelopes"], main_level, study))

    coverage = _coverage(cases, data_dir)
    pending = int(coverage.pending.sum())
    result_start = {"main": 7, "integrated": 6, "overlap": 1, "assignment": 1, "diagnostics": 0}[study]
    if study == "main" and (pending or "states" in tables):
        superseded.add("06_shape_recovery")
    if pending:
        status["causal_outcomes"] = f"awaiting {pending} of {len(cases)} requested input pairs"
        for name in old:
            if name[:2].isdigit() and int(name[:2]) >= result_start:
                status[name] = "not generated: awaiting all requested causal results"
    elif "states" in tables:
        _check_states(tables["states"], cases)
        if study == "integrated":
            runs = cases.history.nunique()
            target = cases.loc[cases.level.eq(main_level), "target_rms_years"].iat[0]
            description = (f" The dating-error target is {target:g} years RMS per perturbed record. "
                           f"The experiment uses {runs} independent runs of each system. Pooled A/B counts include two "
                           "window placements evaluated on the same runs with paired chronology draws.")
            names = plot_main_results({**tables, "cases": cases}, level=main_level, data_dir=data_dir,
                                      output_dir=output_dir, metadata_dir=notes, sampling_description=description,
                                      export=_export_one_step)
        else:
            from toolbox.shape_result_figures import plot_scoped_results
            names = plot_scoped_results({**tables, "cases": cases}, study=study, level=main_level,
                                        data_dir=data_dir, output_dir=output_dir, metadata_dir=notes,
                                        export=_export_one_step)
        status.update(dict.fromkeys(names, "complete"))
        if study == "diagnostics":
            superseded.update({"00_run_variation", "01_native_score_changes",
                               "02_ccm_decision_stages", "03_ccm_lag_profiles"})
        if study in {"integrated", "diagnostics"}:
            lag_stem = (next(name for name in names if name.endswith("_ccm_lag_profiles"))
                        if study == "integrated" else "03_ccm_reconstruction_skill_across_time_shifts")
            lag = pd.read_csv(notes / "lag_profile_availability.csv")
            if not lag.available.all():
                status[lag_stem] = f"partial: {int((~lag.available).sum())} example profiles unavailable"
    else:
        # An input-only redraw after fitting must keep already available outcome figures in the catalogue.
        previous = notes / "figure_status.json"
        if previous.is_file():
            existing = json.loads(previous.read_text(encoding="utf-8"))
            status.update({k: v for k,v in existing.items() if k[:2].isdigit() and int(k[:2]) >= result_start})
    if study == "main":
        from toolbox.one_step_runs_figure import runs_figure
        from toolbox.one_step_draw_example_figure import draw_example_figure

        # These input figures also belong to a preparation-only run where 07 is pending.
        save(workflow_figure(cases, settings), fixed_stem=True)
        save(runs_figure(cases, data_dir, settings), fixed_stem=True)
        save(draw_example_figure(cases, packages, inputs["envelopes"], data_dir, settings), fixed_stem=True)
    # Retire explicitly named outcomes above, since each study numbers its results independently.
    _write_status(notes, output_dir, status, pending=0, escalation=False, superseded=superseded)
    return [stem for stem, state in status.items() if state.startswith(("complete","partial"))]
