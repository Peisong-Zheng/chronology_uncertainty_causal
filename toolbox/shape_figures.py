"""Figure workflow for the bivariate main and magnitude experiments.

Both public entry points draw from prepared inputs and committed causal evidence.
"""

import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from toolbox.shape_figure_export import export_figure, figure_metadata_directory, write_catalog


METHODS = {"PCMCI+", "LKIF", "GC", "CCM"}
OUTCOMES = ["x_to_y", "y_to_x", "unresolved", "failed", "correct_graph"]


def _coverage(cases, data_dir, *, verify_commits=False):
    """Count requested, prepared and committed pairs separately at every target."""
    folder = Path(data_dir)
    if cases.case_id.isna().any() or cases.case_id.duplicated().any():
        raise ValueError("Every requested input needs a distinct case ID.")
    files = {p.name.removesuffix("_edges.csv") for p in (folder / "members").glob("*_edges.csv")}
    if verify_commits:
        from toolbox.bivariate import read_completed_case
        for job in cases.loc[cases.case_id.isin(files)].to_dict("records"):
            if read_completed_case(job, folder) is None:
                raise ValueError(f"Case commit disappeared during redraw: {job['case_id']}")
    index = folder / "imported_files.csv"
    imported = set()
    if index.is_file():
        paths = pd.read_csv(index, usecols=["path"]).path
        imported = {p[len("members/"):-len("_edges.csv")] for p in paths
                    if p.startswith("members/") and p.endswith("_edges.csv")}
    frame = cases[["case_id", "target_rms_years", "input_status"]].copy()
    frame["prepared"] = frame.input_status.eq("ok")
    frame["committed"] = frame.case_id.isin(files)
    frame["imported"] = frame.case_id.isin(imported & files)
    coverage = frame.groupby("target_rms_years", sort=True).agg(
        requested=("case_id", "size"), prepared=("prepared", "sum"),
        committed=("committed", "sum"), imported=("imported", "sum")).reset_index()
    coverage["pending"] = coverage.requested - coverage.committed
    return coverage


def _coverage_figure(coverage, data_dir, output_dir, notes):
    notes.mkdir(parents=True, exist_ok=True)
    coverage.to_csv(notes / "fit_coverage_by_level.csv", index=False)
    n = len(coverage)
    fig, ax = plt.subplots(figsize=(10.8, 2.6 + .54*n))
    fig.subplots_adjust(left=.06, right=.98, top=.78, bottom=.13)
    ax.set(xlim=(0, 10), ylim=(-.25, n+.76))
    ax.axis("off")
    fig.suptitle("Which dating-error levels have causal results?", x=.06, ha="left",
                 fontsize=18, weight="bold", y=.98)
    fig.text(.06, .869, "Counts refer to pairs of records. Each fitted pair has a decision record for all four methods.",
             fontsize=10.5)
    for x, label, align in [(.18, "Overall dating error", "left"), (4.65, "Inputs prepared", "center"),
                            (8.12, "Causal results available", "center")]:
        ax.text(x, n+.42, label, ha=align, va="center", weight="bold", fontsize=11.5)
    for row, item in enumerate(coverage.itertuples(index=False)):
        y = n-row-1
        level = "Accurate dates" if item.target_rms_years == 0 else f"{item.target_rms_years:g} years RMS"
        ax.text(.18, y+.45, level, fontsize=12, va="center")
        for x, count, fitted in [(3.04, item.prepared, False), (6.51, item.committed, True)]:
            color = "#D7EEE6" if count == item.requested else "#FCF0DC" if count else "#F3F1EC"
            ax.add_patch(Rectangle((x, y+.06), 3.22, .78, color=color, linewidth=0))
            label = f"{count:,} / {item.requested:,}"
            if fitted and count == 0:
                label += "   pending"
            elif fitted and item.imported == count:
                label += "   from 02"
            ax.text(x+1.61, y+.45, label, ha="center", va="center", fontsize=11)
    pending = int(coverage.pending.sum())
    footer = (f"{pending:,} requested pairs still await causal fits." if pending else
              "Causal results are available for every requested pair.")
    fig.text(.06, .044, footer, fontsize=11, weight="bold")
    cap = ("Each row gives the number of prepared inputs or committed results divided by all requested pairs "
           "at that target. A committed pair has an eight-row directional decision table for the four methods. "
           "The import manifest identifies results reused from the main experiment. These counts describe "
           "fit availability. Directional accuracy is evaluated separately.")
    return export_figure(fig, [ax], output_dir, "04_which_levels_have_results", "Causal results available at each dating-error target",
                         cap, data_dir, notes)


def _check_states(states, cases):
    """Protect requested denominators before any scientific outcomes are pooled."""
    required = {"case_id", "method", "pending", *OUTCOMES}
    if required.difference(states.columns):
        raise ValueError(f"Missing per-case decision fields: {sorted(required.difference(states.columns))}")
    if states.duplicated(["case_id", "method"]).any() or set(states.method.unique()) != METHODS:
        raise ValueError("Expected one row per case and method for all four causal methods.")
    if set(states.case_id) != set(cases.case_id) or not states.groupby("case_id").size().eq(len(METHODS)).all():
        raise ValueError("The saved decision table does not cover the requested case register.")
    values = states[OUTCOMES + ["pending"]]
    if values.isna().any().any() or not np.isin(values.to_numpy(), [0, 1]).all():
        raise ValueError("All outcome, failure and pending flags must be explicit.")
    if states.pending.any():
        raise ValueError("Pending decisions in a table requested for complete-result figures.")


def _write_status(notes, output_dir, status, *, pending, escalation, superseded=()):
    notes.mkdir(parents=True, exist_ok=True)
    catalog = notes / "captions.json"
    if catalog.is_file():
        entries = json.loads(catalog.read_text(encoding="utf-8"))
        retired = []
        for name in list(entries):
            prefix = name.split("_", 1)[0]
            if Path(name).name != name or len(prefix) != 2 or not prefix.isdecimal():
                continue
            if (name in superseded or status.get(name, "").startswith("not generated")
                    or (pending and int(prefix) >= (5 if escalation else 6))):
                retired.append(name)
        if retired:
            archive = notes / "previous_exports" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
            archive.mkdir(parents=True)
            write_catalog(archive, {name: entries.pop(name) for name in retired})
            for name in retired:
                for suffix in (".pdf", ".png"):
                    path = Path(output_dir) / (name + suffix)
                    if path.is_file():
                        path.rename(archive / path.name)
                if not status.get(name, "").startswith("not generated"):
                    status.pop(name, None)
            write_catalog(notes, entries)
    (notes / "figure_status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")


def plot_chronology_checks(tables, *, data_dir, output_dir, main_level=2, metadata_dir=None, escalation=None):
    """Preparation-only route. Magnitude plots show the levels in this experiment."""
    from toolbox.shape_input_figures import plot_shape_inputs

    notes = figure_metadata_directory(data_dir, metadata_dir)
    if escalation is None:
        escalation = tables["cases"].loc[tables["cases"].level.gt(0), "level"].nunique() > 1
    status = plot_shape_inputs(tables, data_dir=data_dir, output_dir=output_dir, main_level=main_level,
                               escalation=escalation, metadata_dir=notes, export=export_figure)
    coverage = _coverage(tables["cases"], data_dir)
    if escalation:
        name = _coverage_figure(coverage, data_dir, output_dir, notes)
        status[name] = "complete"
    drawn = [name for name, state in status.items() if state == "complete"]
    previous = notes / "figure_status.json"
    if previous.exists():
        status = {**json.loads(previous.read_text(encoding="utf-8")), **status}
    pending = int(coverage.pending.sum())
    if pending:
        status["causal_outcomes"] = f"awaiting {pending} of {len(tables['cases'])} requested input pairs"
    else:
        status.pop("causal_outcomes", None)
    _write_status(notes, output_dir, status, pending=pending, escalation=escalation)
    return drawn


def plot_shape_study(tables, *, data_dir, output_dir, main_level=2, escalation=False, metadata_dir=None):
    """Redraw both the input sequence and all available scientific results."""
    from toolbox.shape_input_figures import plot_shape_inputs

    notes = figure_metadata_directory(data_dir, metadata_dir)
    cases = tables["cases"]
    coverage = tables.get("fit_coverage")
    if coverage is None:
        coverage = _coverage(cases, data_dir)
    status = plot_shape_inputs(tables, data_dir=data_dir, output_dir=output_dir, main_level=main_level,
                               escalation=escalation, metadata_dir=notes, export=export_figure)
    if escalation:
        name = _coverage_figure(coverage, data_dir, output_dir, notes)
        status[name] = "complete"
    if coverage.pending.sum():
        status["causal_outcomes"] = f"awaiting {int(coverage.pending.sum())} of {len(cases)} requested input pairs"
    else:
        _check_states(tables["states"], cases)
        if escalation:
            from toolbox.shape_magnitude_figures import plot_magnitude_results
            names = plot_magnitude_results(tables, data_dir=data_dir, output_dir=output_dir,
                                           metadata_dir=notes, export=export_figure)
        else:
            from toolbox.shape_result_figures import plot_main_results
            names = plot_main_results(tables, level=main_level, data_dir=data_dir, output_dir=output_dir,
                                      metadata_dir=notes, export=export_figure)
        status.update(dict.fromkeys(names, "complete"))
        availability = notes / "lag_profile_availability.csv"
        if "13_ccm_lag_profiles" in status and availability.exists():
            missing = (~pd.read_csv(availability).available).sum()
            if missing:
                status["13_ccm_lag_profiles"] = f"partial: {missing} example profiles unavailable"
    _write_status(notes, output_dir, status, pending=coverage.pending.sum(), escalation=escalation)
    return [name for name, state in status.items() if state.startswith(("complete", "partial"))]


def redraw_saved_figures(*, data_dir, shared_dir, output_dir, main_level, escalation=False, metadata_dir=None):
    """Read scientific files without generating dates, refitting, or writing run status or summaries."""
    data_dir, shared_dir = Path(data_dir), Path(shared_dir)
    cases = pd.read_csv(data_dir / "cases.csv", float_precision="round_trip", keep_default_na=False)
    tables = {"cases": cases, "shared_dir": str(shared_dir)}
    tables["fit_coverage"] = _coverage(cases, data_dir, verify_commits=True)
    names = {"chronology": "chronology_packages", "chronology_members": "chronology_members",
             "calibration": "calibration_summary", "envelopes": "shape_envelopes",
             "preparation_checks": "preparation_checks"}
    for key, stem in names.items():
        tables[key] = pd.read_csv(shared_dir / (stem + ".csv"), float_precision="round_trip")
    tables["pair_errors"] = pd.read_csv(data_dir / "pair_errors.csv", float_precision="round_trip")
    if not tables["fit_coverage"].pending.sum():
        # A run can be stopped between the final case commit and the summary export.
        # Reconstruct the same scientific tables in memory if those exports are incomplete.
        result_keys = ["edges", "states", "history_summary", "contrasts", "score_changes"]
        if all((data_dir / (k + ".csv")).is_file() for k in result_keys):
            results = {k: pd.read_csv(data_dir / (k + ".csv"), float_precision="round_trip")
                       for k in result_keys}
        else:
            results = {}
        if ("states" not in results or len(results["states"]) != len(cases)*len(METHODS)
                or results["states"].pending.any()):
            from toolbox.bivariate import collect_results, summarize_results
            results = summarize_results(collect_results(cases, data_dir))
        tables.update(results)
    return plot_shape_study(tables, data_dir=data_dir, output_dir=output_dir, main_level=main_level,
                            escalation=escalation, metadata_dir=metadata_dir)
