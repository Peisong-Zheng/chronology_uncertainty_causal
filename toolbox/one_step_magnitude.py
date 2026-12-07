"""Prepare multi-level inputs using the same direct chronology draws as main 02."""

import json
from pathlib import Path

import pandas as pd

from toolbox import bivariate
from toolbox.one_step_chronology import calibrate_chronologies, generate_chronology_packages
from toolbox.one_step_study import _generate_histories


LEVEL_TABLES = (
    "calibrated_scales", "calibration_summary", "calibration_draws", "calibration_profiles",
    "calibration_iterations", "shape_envelopes", "chronology_packages", "chronology_members",
)


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _identity(config, folder, *, create):
    levels = sorted(config["levels"])
    if (config["revision"] != "one_step_shapes_v2" or config["main_level"] not in levels
            or len(levels) < 2 or any(not isinstance(level, int) or level < 1 for level in levels)):
        raise ValueError("The magnitude study requires multiple positive integer level IDs and a main reference level.")
    filenames = ("parameters.json", "one_step_sources.json", "magnitude_sources.json")
    required = not create or any((folder / name).exists() for name in ("levels", "cases.csv", "shared_inputs_complete.json"))
    if required and not all((folder / name).is_file() for name in filenames):
        raise FileNotFoundError(f"Missing provenance for the single-stage magnitude study in {folder}.")
    parameters = bivariate.initialize_run(config, folder, levels)
    identity = {"science": parameters["science"]}
    for marker, key, names in [
        ("one_step_sources.json", "sources", ("one_step_chronology.py", "one_step_study.py")),
        ("magnitude_sources.json", "magnitude_sources", ("one_step_magnitude.py",)),
    ]:
        stamp = {f"toolbox/{name}": bivariate.file_digest(Path(__file__).with_name(name)) for name in names}
        path = folder / marker
        if path.is_file():
            if _json(path) != stamp:
                raise ValueError(f"Scientific source changed: {path}. Choose a fresh output directory.")
        else:
            bivariate.write_json(stamp, path)
        identity[key] = stamp
    return identity


def _verify_manifest(folder, identity):
    manifest = _json(folder / "shared_inputs_complete.json")
    if manifest["identity"] != identity:
        raise ValueError("The magnitude input manifest belongs to a different scientific configuration.")
    for name, expected in manifest["sha256"].items():
        if bivariate.file_digest(folder / name) != expected:
            raise ValueError(f"Prepared magnitude artifact changed: {name}")


def _prepare_level_tables(config, folder):
    tables = {name: [] for name in LEVEL_TABLES}
    artifacts = []
    for level in sorted(config["levels"]):
        # Only the target changes. Seeds for the smooth fields remain common across levels.
        settings = {**config, "main_level": level}
        relative = Path("levels") / f"level_{level}"
        directory = folder / relative
        scales = calibrate_chronologies(settings, directory)
        packages, _ = generate_chronology_packages(settings, scales, directory)
        artifacts.extend(directory / path for path in packages.package_path)
        artifacts.extend(directory / f"{name}_parameters.json" for name in ("calibration", "chronology"))
        for name in LEVEL_TABLES:
            path = directory / f"{name}.csv"
            frame = pd.read_csv(path, float_precision="round_trip")
            if name == "chronology_packages":
                frame["package_path"] = relative.as_posix() + "/" + frame["package_path"]
            tables[name].append(frame)
            artifacts.append(path)
    for name, frames in tables.items():
        path = folder / f"{name}.csv"
        bivariate.write_table(pd.concat(frames, ignore_index=True), path)
        artifacts.append(path)
    return artifacts


def load_magnitude_cases(config, data_dir):
    """Read a completed preparation and verify the scientific artifacts and actual estimator inputs."""
    folder = Path(data_dir)
    identity = _identity(config, folder, create=False)
    _verify_manifest(folder, identity)
    return bivariate.prepare_cases(config, folder, folder, sorted(config["levels"]))


def prepare_magnitude(config, data_dir):
    """Calibrate at each level, re-date the same runs, then commit every requested estimator input."""
    folder = Path(data_dir)
    if (folder / "shared_inputs_complete.json").is_file():
        return load_magnitude_cases(config, folder)
    identity = _identity(config, folder, create=True)
    artifacts = _prepare_level_tables(config, folder)
    _generate_histories(config, folder)
    artifacts.extend(path for path in (folder / "generated").iterdir() if path.is_file())
    # Build the register locally even for 20 years so imported fits can be checked against actual inputs.
    levels = sorted(config["levels"])
    cases = bivariate.prepare_cases(config, folder, folder, levels)
    absent = cases["input_status"].eq("chronology_unavailable")
    if absent.any():
        # Update the uncommitted register using a new plan, including on an interrupted preparation.
        plan = folder / "case_plan.json"
        plan_data = _json(plan)
        pending = folder / "magnitude_case_plan.pending.json"
        bivariate.replace_output(plan, pending)
        cases.loc[absent, "input_error"] = "No accepted direct chronology draw for the requested index."
        bivariate.write_table(cases, folder / "cases.csv")
        plan_data["sha256"] = bivariate.file_digest(folder / "cases.csv")
        bivariate.write_json(plan_data, plan)
        pending.unlink()
    artifacts.extend(folder / name for name in ("preparation_checks.csv", "cases.csv", "case_plan.json", "pair_errors.csv"))
    hashes = {path.relative_to(folder).as_posix(): bivariate.file_digest(path) for path in artifacts}
    bivariate.write_json({"identity": identity, "sha256": hashes, "n_requested": len(cases)},
                         folder / "shared_inputs_complete.json")
    return cases
