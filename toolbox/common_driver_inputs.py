"""Prepare one-step dated common-driver inputs before fitting any causal model."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from toolbox import bivariate
from toolbox.common_driver_model import STRUCTURES, generate_common_driver
from toolbox.one_step_chronology import _identity, calibrate_chronologies, draw_package
from toolbox.shape_chronology import (
    _seed, age_grid, analysis_weights, chronology_factor, normalized_templates,
)


def _save_arrays(path, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        with np.load(path, allow_pickle=False) as existing:
            if set(existing.files) != set(arrays) or any(
                    not np.array_equal(existing[name], value) for name, value in arrays.items()):
                raise ValueError(f"Existing scientific arrays differ at {path}. Choose a fresh output folder.")
        return
    temporary = path.with_suffix(".partial.npz")
    np.savez_compressed(temporary, **arrays)
    bivariate.replace_output(temporary, path)


def _calibration(science, source, folder):
    fingerprint, _ = _identity(science)
    marker = source / "calibration_parameters.json"
    if marker.exists():
        saved = json.loads(marker.read_text(encoding="utf-8"))
        if saved.get("fingerprint") == fingerprint and saved.get("complete"):
            source_used = source
        else:
            source_used = folder / "calibration"
    else:
        source_used = folder / "calibration"
    scales = calibrate_chronologies(science, source_used)
    profiles = pd.read_csv(source_used / "shape_envelopes.csv", float_precision="round_trip")
    return scales, profiles, source_used


def prepare_inputs(science, model, assignments, source, folder):
    """Make a fixed-grid input for each scenario, run and requested date assignment.

    Each assignment is (condition, shape, re-dated records). An empty tuple of
    records denotes the single accurate reference for that run and system.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    scales, profiles, calibration_dir = _calibration(science, Path(source), folder)
    level = science["main_level"]
    target = science["levels"][level]
    age = age_grid(science)
    bounds = (science["analysis_old"], science["analysis_young"])
    weights = analysis_weights(age, bounds)
    cropped = weights > 0
    grid = age[cropped]
    time = grid[0] - grid
    templates = normalized_templates(age, science)
    factor = chronology_factor(len(age), science["age_corr_kyr"] / science["duration_kyr"])
    requested = sorted({(record, shape) for _, shape, records in assignments for record in records})
    rows, ages, example = [], [], {}
    for history, seed in enumerate(science["process_seeds"]):
        curves = {}
        for record, shape in requested:
            stream = _seed(science["chronology_seed"], seed, ("x", "y", "z").index(record))
            sd = scales[level, shape] * templates[shape]
            package = draw_package(age, sd, factor, stream, science["n_members"],
                                   science["max_chronology_draws"], bounds)
            diag = package["diagnostics"]
            if not diag["complete"]:
                error = dict(history=history, record=record, shape=shape, stream=int(stream), **diag)
                bivariate.write_json(error, folder / "chronology_failure.json")
                raise ValueError(f"Insufficient ordered covering draws: {error}")
            curves[record, shape] = package["ages"]
            _save_arrays(folder / "chronologies" / f"h{history}_{record}_{shape}.npz",
                         age_true=age, age_std=sd, ages=package["ages"],
                         accepted_candidate_indices=package["accepted_candidate_indices"],
                         draw_seed=np.uint64(stream))
            error_years = 1000 * (package["ages"] - age)
            mean_squared_errors = (error_years ** 2) @ weights
            for member, mse in enumerate(mean_squared_errors):
                ages.append(dict(history=history, process_seed=seed, record=record, shape=shape,
                                 member=member, rms_years=np.sqrt(mse), target_rms_years=target,
                                 draw_seed=int(stream), candidate_index=int(package["accepted_candidate_indices"][member]),
                                 **diag))
        generated = {}
        for scenario in STRUCTURES:
            values, truth = generate_common_driver(seed, scenario, model)
            if not np.array_equal(age, values.age):
                raise ValueError("Generated process and chronology use different native ages.")
            generated[scenario] = values
            if history == 0:
                example[scenario] = values
            _save_arrays(folder / "generated" / f"h{history}_{scenario}.npz",
                         **{name: values[name].to_numpy() for name in values})
            bivariate.write_json(truth, folder / "generated" / f"h{history}_{scenario}_truth.json")
            accurate = {name: values[name].to_numpy()[cropped] for name in ("x", "y", "z")}
            dated = {}
            for (record, shape), members in curves.items():
                # draw_package rejects entire nonmonotonic or noncovering curves.
                dated[record, shape] = [np.interp(-grid, -assigned, values[record]) for assigned in members]
            for condition, shape, affected in assignments:
                members = range(science["n_members"]) if affected else [-1]
                for member in members:
                    case_id = f"h{history}_{scenario}_{condition}_{shape}_{member}"
                    path = folder / "inputs" / f"{case_id}.npz"
                    signals = {name: dated[name, shape][member] if name in affected else accurate[name]
                               for name in accurate}
                    _save_arrays(path, time=time, age=grid, **signals)
                    rows.append(dict(case_id=case_id, history=history, process_seed=seed, scenario=scenario,
                                     condition=condition, shape=shape, member=member,
                                     method_seed=seed + science["method_seed_offset"],
                                     input_path=str(path.resolve()), input_sha256=bivariate.file_digest(path)))
        left, right = (generated[key] for key in STRUCTURES)
        if not np.array_equal(left[["x", "z"]], right[["x", "z"]]):
            raise ValueError("The two systems must share X and Z under paired process innovations.")
    cases, clocks = pd.DataFrame(rows), pd.DataFrame(ages)
    if not cases.case_id.is_unique:
        raise ValueError("Duplicate chronology assignment.")
    bivariate.write_table(cases, folder / "cases.csv")
    bivariate.write_table(clocks, folder / "age_errors.csv")
    bivariate.write_table(profiles.loc[profiles["shape"].isin([s for _, s in requested])],
                          folder / "shape_envelopes.csv")
    bivariate.write_json(dict(model=model, chronology=science, assignments=assignments,
                              calibration_source=bivariate.relative_path(calibration_dir),
                              calibration_sha256=bivariate.file_digest(calibration_dir / "calibration_parameters.json"),
                              n_grid=len(grid), n_cases=len(cases)), folder / "design.json")
    return cases, clocks, profiles, example
