"""Prepare the single-stage bivariate experiment and present its saved evidence."""

from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
import pandas as pd

from toolbox import bivariate
from toolbox.causal import resample_pair
from toolbox.process import generate_process


def _provenance(config, folder, *, create=False):
    """Bind new scientific source files in addition to the shared native-fit contract."""
    paths = [Path(__file__), Path(__file__).with_name("one_step_chronology.py")]
    stamp = {f"toolbox/{p.name}": bivariate.file_digest(p) for p in paths}
    if config.get("revision") != "one_step_shapes_v2":
        raise ValueError("A single-stage configuration is required.")
    parameters = folder / "parameters.json"
    marker = folder / "one_step_sources.json"
    if not create and not (parameters.is_file() and marker.is_file()):
        raise FileNotFoundError(f"No prepared single-stage experiment in {folder}")
    # The common guard checks packages, settings and the implementation of the estimators.
    bivariate.initialize_run(config, folder, [config["main_level"]])
    if marker.exists():
        if json.loads(marker.read_text(encoding="utf-8")) != stamp:
            raise ValueError("The one-step scientific implementation changed; choose a fresh data directory.")
    elif (folder / "cases.csv").exists() or (folder / "shared_inputs_complete.json").exists():
        raise ValueError("Missing single-stage provenance for existing scientific inputs.")
    else:
        bivariate.write_json(stamp, marker)


def _generate_histories(config, folder):
    dt = config["dt_kyr"]
    ar_x, ar_y = [np.exp(-1000 * dt / config[key]) for key in ("memory_x_years", "memory_y_years")]
    noise = (config["background_x"] * np.sqrt(1 - ar_x**2), config["background_y"] * np.sqrt(1 - ar_y**2))
    n_native = int(round(config["duration_kyr"] / dt)) + 1
    n_analysis = int(round((config["analysis_old"] - config["analysis_young"]) / dt)) + 1
    checks = []
    for history, seed in enumerate(config["process_seeds"]):
        for process in config["process_forms"]:
            gain = 0.0 if process == "independent" else config["coupling_gain"]
            model = generate_process(n_steps=n_native, dt=dt, age_start=config["duration_kyr"],
                lag=config["true_lag_kyr"], ar_x=ar_x, ar_y=ar_y, coupling=(1-ar_y)*gain,
                coupling_form="nonlinear" if process == "nonlinear" else "linear",
                noise_std=noise, burn_in=config["burn_in_steps"], rng=seed)
            raw = model["series"]
            bivariate.write_table(raw, folder / "generated" / f"h{history}_{process}.csv")
            bivariate.write_json(model["truth"], folder / "generated" / f"h{history}_{process}_truth.json")
            age = raw.age.to_numpy()
            select = (age <= config["analysis_old"] + 1e-10) & (age >= config["analysis_young"] - 1e-10)
            recovered = resample_pair(age, raw.x, age, raw.y, age_grid=age[select])["series"]
            if len(recovered) != n_analysis or not np.array_equal(recovered[["x", "y"]], raw.loc[select, ["x", "y"]]):
                raise ValueError("Native values must be exactly recovered on the fixed accurate-date grid.")
            checks.append(dict(history=history, process=process, n_native=len(raw),
                               n_analysis=n_analysis, zero_error_max_abs_difference=0.0))
    bivariate.write_table(pd.DataFrame(checks), folder / "preparation_checks.csv")


def prepare_one_step(config, data_dir):
    from toolbox.one_step_chronology import calibrate_chronologies, generate_chronology_packages

    folder = Path(data_dir)
    _provenance(config, folder, create=True)
    ready = folder / "shared_inputs_complete.json"
    identity = {"science": json.loads(json.dumps(config)),
                "sources": json.loads((folder / "one_step_sources.json").read_text(encoding="utf-8"))}
    if ready.exists():
        manifest = json.loads(ready.read_text(encoding="utf-8"))
        if identity != manifest["identity"]:
            raise ValueError("The prepared chronologies belong to a different study.")
        for name, checksum in manifest["sha256"].items():
            if bivariate.file_digest(folder / name) != checksum:
                raise ValueError(f"Single-stage input changed: {name}")
    else:
        scales = calibrate_chronologies(config, folder)
        packages, members = generate_chronology_packages(config, scales, folder)
        _generate_histories(config, folder)
        files = [*folder.glob("calibrat*"), *folder.glob("chronology_*"), folder / "shape_envelopes.csv",
                 folder / "preparation_checks.csv", *(folder / "generated").glob("*"),
                 *(folder / p for p in packages.package_path)]
        hashes = {p.relative_to(folder).as_posix(): bivariate.file_digest(p) for p in files if p.is_file()}
        bivariate.write_json({"identity": identity, "n_packages": len(packages), "n_members": len(members),
                              "sha256": hashes}, ready)
    cases = bivariate.prepare_cases(config, folder, folder, [config["main_level"]])
    # The historical case writer also serves 02_3. Supply the direct-draw reason for missing curves.
    absent = (cases.input_status == "chronology_unavailable") & cases.input_error.str.contains("observed center", na=False)
    if absent.any():
        cases.loc[absent, "input_error"] = "No accepted direct chronology draw for the requested index."
        bivariate.write_table(cases, folder / "cases.csv")
        plan = json.loads((folder / "case_plan.json").read_text(encoding="utf-8"))
        plan["sha256"] = bivariate.file_digest(folder / "cases.csv")
        bivariate.write_json(plan, folder / "case_plan.json")
    return cases


def render_one_step(config, data_dir, figure_dir, notes_dir, *, cases=None, save_results=False):
    from toolbox.one_step_figures import plot_one_step
    from toolbox.shape_figures import _check_states

    folder = Path(data_dir)
    _provenance(config, folder)
    if cases is None:
        if not (folder / "case_plan.json").exists():
            raise FileNotFoundError("Prepare the one-step case register before redrawing.")
        cases = bivariate.prepare_cases(config, folder, folder, [config["main_level"]])
    tables = {"cases": cases, "shared_dir": str(folder)}
    for key, stem in [("envelopes", "shape_envelopes"),
                      ("chronology", "chronology_packages"), ("chronology_members", "chronology_members"),
                      ("preparation_checks", "preparation_checks"), ("pair_errors", "pair_errors")]:
        tables[key] = pd.read_csv(folder / (stem + ".csv"), float_precision="round_trip")
    commit_count = sum((folder / "members" / f"{case_id}_edges.csv").is_file() for case_id in cases.case_id)
    if commit_count == len(cases):
        results = bivariate.summarize_results(bivariate.collect_results(cases, folder))
        # These direct perturbations sample independent dates for a fixed simulated signal.
        # A within-center age-model support statistic would describe a different experiment.
        results.pop("ensemble_support")
        _check_states(results["states"], cases)
        tables.update(results)
        if save_results:
            for name, frame in results.items():
                bivariate.write_table(frame, folder / (name + ".csv"))
    names = plot_one_step(tables, data_dir=folder, output_dir=figure_dir, main_level=config["main_level"],
                          metadata_dir=notes_dir)
    if save_results:
        status_file = folder / "run_status.json"
        status = json.loads(status_file.read_text(encoding="utf-8")) if status_file.exists() else {}
        status.update(state="complete" if commit_count == len(cases) else "partial",
                      completed_pairs=commit_count, requested_pairs=len(cases),
                      pending_method_cases=(len(cases)-commit_count)*len(bivariate.METHODS),
                      updated_utc=datetime.now(timezone.utc).isoformat())
        if "states" in tables:
            status["failed_method_cases"] = int(tables["states"].failed.sum())
        bivariate.write_json(status, status_file)
    print(f"Rendered {len(names)} figures; {commit_count}/{len(cases)} committed input pairs.", flush=True)
    return names
