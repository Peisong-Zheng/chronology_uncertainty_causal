"""Prepare two linear delay arms with common innovations, prehistory and dates."""

import json
from pathlib import Path
import shutil

import numpy as np
import pandas as pd

from toolbox import bivariate
from toolbox.causal import resample_pair


def _json(path):
    return path.read_text(encoding="utf-8")


def _csv(path):
    return pd.read_csv(path, float_precision="round_trip", keep_default_na=False)


def _paired_signals(config, history, seed, folder):
    """Keep the original one-step simulation and extend X backwards for the longer delay."""
    dt = config["dt_kyr"]
    lags = config["true_lag_steps"]
    burn = config["burn_in_steps"]
    kept = int(round(config["duration_kyr"] / dt)) + 1
    # Use the main simulation's draw lengths and crop for *both* arms.
    start = 1 + burn
    total = start + kept
    ax = np.exp(-1000 * dt / config["memory_x_years"])
    ay = np.exp(-1000 * dt / config["memory_y_years"])
    sx = config["background_x"] * np.sqrt(1 - ax**2)
    sy = config["background_y"] * np.sqrt(1 - ay**2)
    gain = (1 - ay) * config["coupling_gain"]
    rng = np.random.default_rng(seed)
    u = rng.normal(0, sx, total)
    v = rng.normal(0, sy, total)
    x = np.empty(total)
    x[0] = u[0] / np.sqrt(1 - ax**2)
    for t in range(1, total):
        x[t] = ax * x[t - 1] + u[t]

    # For a stationary Gaussian AR(1), X[t-1] given X[t] has mean ax*X[t]
    # and innovation SD sx. This separate stream leaves all original u and v intact.
    extra = max(lags) - 1
    extended = np.empty(extra + total)
    extended[extra:] = x
    backward_rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(1,)))
    for i in range(extra - 1, -1, -1):
        extended[i] = ax * extended[i + 1] + backward_rng.normal(0, sx)
    driver = extended / (sx / np.sqrt(1 - ax**2))
    time = np.arange(kept) * dt
    age = config["duration_kyr"] - time
    grid = (age <= config["analysis_old"] + 1e-10) & (age >= config["analysis_young"] - 1e-10)
    generated = folder / "generated"
    generated.mkdir(exist_ok=True, parents=True)
    innovations = generated / f"h{history}_innovations.npz"
    staged = innovations.with_suffix(".partial.npz")
    np.savez_compressed(staged, u=u, v=v, x_prehistory=extended[:extra],
                        x_initial=x[0], y_initial=0.0, retained_start=start)
    bivariate.replace_output(staged, innovations)
    paths = [innovations]
    for process, lag in zip(config["process_forms"], lags, strict=True):
        y = np.zeros(total)
        for t in range(1, total):
            y[t] = ay * y[t - 1] + gain * driver[extra + t - lag] + v[t]
        frame = pd.DataFrame({"time": time, "age": age, "x": x[start:], "y": y[start:]})
        restored = resample_pair(age, frame.x, age, frame.y, age_grid=age[grid])["series"]
        if not np.array_equal(restored[["x", "y"]], frame.loc[grid, ["x", "y"]]):
            raise ValueError("Accurate dates must recover the original analysis series exactly.")
        path = generated / f"h{history}_{process}.csv"
        bivariate.write_table(frame, path)
        paths.append(path)
    return paths


def _prepare_inputs(config, folder, main_config, main_dir):
    """Verify and copy the selected committed main chronologies into this experiment."""
    source_path = main_dir / "shared_inputs_complete.json"
    if not source_path.is_file():
        raise FileNotFoundError(
            f"First prepare the main chronologies with 02_check_causal_pipeline.py --prepare-only ({source_path}).")
    source = json.loads(_json(source_path))
    if source["identity"]["science"] != json.loads(json.dumps(main_config)):
        raise ValueError("The prepared main inputs differ from the supplied main settings.")
    # Pair selection, delay and GC order vary. Chronology and process parameters must agree.
    differences = {"revision", "pairs", "process_forms", "methods"}
    for name, value in main_config.items():
        if name not in differences and config[name] != value:
            raise ValueError(f"Shared setting differs from the main experiment: {name}")

    def verified_source(name):
        path = main_dir / name
        if bivariate.file_digest(path) != source["sha256"][name]:
            raise ValueError(f"Committed main input has changed: {path}")
        return path

    index = _csv(verified_source("chronology_packages.csv"))
    selected_shapes = {shape for _, x, y in config["pairs"] for shape in (x, y)}
    level = config["main_level"]
    selected = index.loc[index.level.eq(level) & index["shape"].isin(selected_shapes)].copy()
    keys = ["history", "record", "shape"]
    expected = {(h, rec, s) for h in range(len(config["process_seeds"]))
                for rec in ("x", "y") for s in selected_shapes}
    if len(selected) != len(expected) or set(selected[keys].itertuples(index=False, name=None)) != expected:
        raise ValueError("The main chronology inventory does not cover the requested X/Y assignments.")
    paths = []
    for row in selected.itertuples():
        original = verified_source(row.package_path)
        dest = folder / row.package_path
        dest.parent.mkdir(exist_ok=True, parents=True)
        staged = dest.with_suffix(".partial.npz")
        shutil.copyfile(original, staged)
        if bivariate.file_digest(staged) != row.package_sha256:
            raise ValueError(f"Main chronology package differs from its recorded hash: {original}")
        bivariate.replace_output(staged, dest)
        paths.append(dest)
    local_index = folder / "chronology_packages.csv"
    bivariate.write_table(selected, local_index)
    paths.append(local_index)
    for history, seed in enumerate(config["process_seeds"]):
        paths.extend(_paired_signals(config, history, seed, folder))
        main_linear = verified_source(f"generated/h{history}_linear.csv")
        one_step = config["process_forms"][config["true_lag_steps"].index(1)]
        reproduced = folder / "generated" / f"h{history}_{one_step}.csv"
        if bivariate.file_digest(reproduced) != bivariate.file_digest(main_linear):
            raise ValueError(f"One-step trajectory differs from the original main run {history}.")
    return {
        "source_main": bivariate.relative_path(main_dir),
        "source_manifest_sha256": bivariate.file_digest(source_path),
        "sha256": {p.relative_to(folder).as_posix(): bivariate.file_digest(p) for p in paths},
    }


def prepare_lag_cases(config, data_dir, main_config, main_dir, *, read_only=False):
    """Load verified cases or prepare all inputs before any causal fits are started."""
    folder = Path(data_dir)
    levels = [config["main_level"]]
    lags = config["true_lag_steps"]
    if (len(lags) != len(config["process_forms"]) or len(set(lags)) != len(lags)
            or len(set(config["process_forms"])) != len(lags) or 1 not in lags
            or any(type(lag) is not int or lag < 1 for lag in lags)):
        raise ValueError("Define distinct positive integer delays, including one step, one per linear arm.")
    if (not np.isclose(main_config["true_lag_kyr"], config["dt_kyr"])
            or config["methods"]["gc_order"] < max(lags)):
        raise ValueError("Use the one-step main reference and one common GC order covering all tested delays.")
    ready = folder / "paired_inputs_complete.json"
    plan = folder / "case_plan.json"
    if read_only and not all((folder / name).is_file() for name in
                             ("parameters.json", ready.name, plan.name, "cases.csv")):
        raise FileNotFoundError(f"No complete delay sensitivity preparation in {folder}.")
    parameters = bivariate.initialize_run(config, folder, levels)
    identity = {"parameters": parameters, "paired_generator_sha256": bivariate.file_digest(__file__)}
    if ready.is_file():
        manifest = json.loads(_json(ready))
        if manifest["identity"] != identity:
            raise ValueError("Paired signal generation or its settings changed; use a fresh output directory.")
        for name, digest in manifest["sha256"].items():
            if bivariate.file_digest(folder / name) != digest:
                raise ValueError(f"Paired study input changed: {name}")
    else:
        if plan.is_file() or any((folder / "members").glob("*_edges.csv")):
            raise ValueError("Existing delay cases are missing their paired-input provenance.")
        manifest = _prepare_inputs(config, folder, main_config, Path(main_dir))
        bivariate.write_json({**manifest, "identity": identity}, ready)
    return bivariate.prepare_cases(config, folder, folder, levels)
