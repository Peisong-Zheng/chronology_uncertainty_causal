"""Direct chronology perturbations for the bivariate fixed-magnitude experiment.

For each proposed chronology, draw a new smooth Gaussian error field, multiply
by the prescribed age-dependent SD and add it to the *true* native ages once.
Keep the first requested strictly ordered, covering proposals in their original
order. All amplitudes are calibrated on dating errors alone.
"""

from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd

from toolbox.shape_chronology import (
    SHAPES, _replace_file, _seed, _standard_error, _write_json, age_grid,
    analysis_weights, chronology_factor, normalized_templates,
)


def _main_target(config):
    level = int(config["main_level"])
    levels = {int(key): float(value) for key, value in config["levels"].items()}
    target = levels[level]
    if not np.isfinite(target) or target <= 0:
        raise ValueError("The main chronology RMS target must be finite and positive.")
    return level, target


def _identity(config):
    level, target = _main_target(config)
    keys = ("duration_kyr", "dt_kyr", "analysis_old", "analysis_young", "age_corr_kyr",
            "exp_shape", "j_a_fractions", "j_b_fractions", "j_width_kyr", "process_seeds",
            "n_members", "chronology_seed", "max_chronology_draws", "calibration_seed",
            "calibration_draws", "calibration_fit_tolerance", "calibration_max_iterations")
    files = [Path(__file__), Path(__file__).with_name("shape_chronology.py"),
             Path(__file__).with_name("observation.py")]
    identity = {"revision": "direct_truth_gaussian_v2", "main_level": level, "target_years": target,
                "science": {key: config[key] for key in keys}, "numpy": np.__version__,
                "platform": platform.platform(),
                "sources": {path.name: sha256(path.read_bytes()).hexdigest() for path in files}}
    fingerprint = sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    return fingerprint, identity


def _csv(frame, path):
    temporary = path.with_suffix(".partial.csv")
    frame.to_csv(temporary, index=False)
    _replace_file(temporary, path)


def draw_package(age, sd, factor, draw_seed, n_members, max_draws=20000,
                 analysis_bounds=(29.0, 1.0)):
    """Return direct re-datings, zero-based proposal indices and rejection counts."""
    age = np.asarray(age, dtype=float)
    sd = np.asarray(sd, dtype=float)
    old, young = analysis_bounds
    if age.ndim != 1 or len(age) < 2 or sd.shape != age.shape:
        raise ValueError("Use one SD per native age.")
    if not np.isfinite(age).all() or np.any(np.diff(age) >= 0) or not old > young:
        raise ValueError("True ages and analysis endpoints must be ordered old to young.")
    if not np.isfinite(sd).all() or np.any(sd < 0):
        raise ValueError("Chronology proposal SDs must be finite and nonnegative.")
    if factor[0].shape != (len(age), len(age)) or factor[1].shape != age.shape:
        raise ValueError("Covariance factor and chronology sizes disagree.")
    if any(not isinstance(value, (int, np.integer)) or value < 1 for value in [n_members, max_draws]):
        raise ValueError("Curve count and proposal budget must be positive integers.")
    rng = np.random.default_rng(draw_seed)
    has_error = bool(np.any(sd > 0))
    curves, indices = [], []
    order_rejected = coverage_rejected = 0
    for candidate_index in range(max_draws):
        candidate = age + sd * _standard_error(factor, rng) if has_error else age.copy()
        if not np.isfinite(candidate).all():
            raise ValueError("The proposed chronology contains a nonfinite age.")
        if np.any(np.diff(candidate) >= 0):
            order_rejected += 1
        elif candidate[0] < old or candidate[-1] > young:
            coverage_rejected += 1
        else:
            curves.append(candidate)
            indices.append(candidate_index)
            if len(curves) == n_members:
                break
    attempted = candidate_index + 1
    diagnostics = {"requested_members": n_members, "accepted_members": len(curves),
                   "attempted_draws": attempted, "order_rejected": order_rejected,
                   "coverage_rejected": coverage_rejected, "acceptance_rate": len(curves)/attempted,
                   "complete": len(curves) == n_members}
    return {"age_true": age.copy(), "age_std": sd.copy(),
            "ages": np.asarray(curves, dtype=float).reshape(-1, len(age)),
            "accepted_candidate_indices": np.asarray(indices, dtype=int), "diagnostics": diagnostics}


def _measure_calibration(age, templates, factor, family, amplitude, config, output_dir):
    level, target = _main_target(config)
    bounds = (config["analysis_old"], config["analysis_young"])
    weights = analysis_weights(age, bounds)
    seed = int(config["calibration_seed"])
    count = int(config["calibration_draws"])
    if count < 2:
        raise ValueError("Use at least two independent curves to estimate calibration precision.")
    summaries, profiles, draws = [], [], []
    for shape in family:
        package = draw_package(age, amplitude*templates[shape], factor, seed, count,
                               config["max_chronology_draws"], bounds)
        diag = package["diagnostics"]
        if not diag["complete"]:
            _write_json(output_dir / f"calibration_failure_l{level}_{shape}.json",
                        dict(phase="calibration", shape=shape, level=level, draw_seed=seed,
                             amplitude_kyr=amplitude, **diag))
            raise RuntimeError(f"Insufficient accepted calibration curves for {shape}: {diag}")
        errors = 1000 * (package["ages"] - age)
        squared = errors**2
        curve_mse = squared @ weights
        rms = np.sqrt(curve_mse.mean())
        summary = {"phase": "calibration", "level": level, "shape": shape, "target_rms_years": target}
        summaries.append(dict(**summary, amplitude_kyr=amplitude, draw_seed=seed,
                              member_truth_rms_years=rms, relative_error=rms/target-1,
                              rms_mc_standard_error_years=curve_mse.std(ddof=1)/(2*rms*np.sqrt(count)),
                              **diag))
        profiles.append(pd.DataFrame({**summary, "age_kyr": age,
                                      "proposal_sd_years": 1000*amplitude*templates[shape],
                                      "mean_error_years": errors.mean(axis=0),
                                      "rms_error_years": np.sqrt(squared.mean(axis=0)),
                                      "sd_error_years": errors.std(axis=0)}))
        draws.append(pd.DataFrame({**summary, "member": np.arange(count),
                                   "candidate_index": package["accepted_candidate_indices"],
                                   "member_mse_years2": curve_mse}))
    return summaries, profiles, draws


def calibrate_chronologies(config, output_dir):
    """Choose the direct perturbation amplitudes from the calibration draws."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    fingerprint, identity = _identity(config)
    path = output_dir / "calibration_parameters.json"
    if path.exists():
        saved = json.loads(path.read_text(encoding="utf-8"))
        if saved.get("fingerprint") != fingerprint:
            raise ValueError(f"Different chronology implementation or settings in {output_dir}")
        if saved["complete"]:
            for name, digest in saved["artifact_sha256"].items():
                if sha256((output_dir / name).read_bytes()).hexdigest() != digest:
                    raise ValueError(f"Changed chronology calibration file: {name}")
            scales = pd.read_csv(output_dir/"calibrated_scales.csv", float_precision="round_trip")
            return {(int(row.level), row.shape): row.amplitude_kyr for row in scales.itertuples()}
    _write_json(path, {"complete": False, "fingerprint": fingerprint, "identity": identity})
    level, target = _main_target(config)
    age = age_grid(config)
    templates = normalized_templates(age, config)
    factor = chronology_factor(len(age), config["age_corr_kyr"]/config["duration_kyr"])
    scales, summaries, profiles, draws, iterations = [], [], [], [], []
    for family in [("C",), ("L",), ("E",), ("JA", "JB")]:
        amplitude = target / 1000.0
        for iteration in range(1, config["calibration_max_iterations"] + 1):
            family_summary, family_profiles, family_draws = _measure_calibration(
                age, templates, factor, family, amplitude, config, output_dir)
            rms = float(np.sqrt(np.mean([row["member_truth_rms_years"]**2 for row in family_summary])))
            iterations.append({"level": level, "family": "+".join(family), "iteration": iteration,
                               "target_rms_years": target, "amplitude_kyr": amplitude,
                               "measured_rms_years": rms, "relative_error": rms/target-1})
            print(f"Direct dating calibration {level}/{'+'.join(family)}: {rms:.3f}/{target:g} yr", flush=True)
            if abs(rms/target-1) <= config["calibration_fit_tolerance"]:
                break
            amplitude *= target/rms
        else:
            _csv(pd.DataFrame(iterations), output_dir/"calibration_iterations.csv")
            raise RuntimeError(f"Calibration did not meet the RMS tolerance for {family}.")
        summaries.extend(family_summary)
        profiles.extend(family_profiles)
        draws.extend(family_draws)
        for shape in family:
            scales.append({"level": level, "shape": shape, "target_rms_years": target,
                           "amplitude_kyr": amplitude})
    envelopes = [pd.DataFrame({**row, "age_kyr": age, "normalized_shape": templates[row["shape"]],
                               "proposal_sd_years": 1000*row["amplitude_kyr"]*templates[row["shape"]]})
                 for row in scales]
    tables = {"calibrated_scales.csv": pd.DataFrame(scales), "calibration_summary.csv": pd.DataFrame(summaries),
              "calibration_profiles.csv": pd.concat(profiles), "calibration_draws.csv": pd.concat(draws),
              "calibration_iterations.csv": pd.DataFrame(iterations), "shape_envelopes.csv": pd.concat(envelopes)}
    hashes = {}
    for name, frame in tables.items():
        _csv(frame, output_dir/name)
        hashes[name] = sha256((output_dir/name).read_bytes()).hexdigest()
    _write_json(path, {"complete": True, "fingerprint": fingerprint, "identity": identity,
                       "artifact_sha256": hashes,
                       "rms_definition": "Square root of the mean time-integrated squared age error of accepted direct draws."})
    return {(row["level"], row["shape"]): row["amplitude_kyr"] for row in scales}


def generate_chronology_packages(config, scales, output_dir):
    """Persist production curves with one independent stream per record and history."""
    output_dir = Path(output_dir)
    package_dir = output_dir / "chronologies"
    package_dir.mkdir(parents=True, exist_ok=True)
    fingerprint, identity = _identity(config)
    level, target = _main_target(config)
    age = age_grid(config)
    templates = normalized_templates(age, config)
    factor = chronology_factor(len(age), config["age_corr_kyr"]/config["duration_kyr"])
    bounds = (config["analysis_old"], config["analysis_young"])
    weights = analysis_weights(age, bounds)
    index_rows, member_rows = [], []
    for history, process_seed in enumerate(config["process_seeds"]):
        for record_id, record in enumerate(("x", "y")):
            seed = _seed(config["chronology_seed"], process_seed, record_id)
            for shape in SHAPES:
                amplitude = scales[(level, shape)]
                package = draw_package(age, amplitude*templates[shape], factor, seed, config["n_members"],
                                       config["max_chronology_draws"], bounds)
                ids = {"history": history, "process_seed": process_seed, "record": record, "level": level,
                       "shape": shape, "target_rms_years": target}
                diag = package["diagnostics"]
                metadata = dict(**ids, fingerprint=fingerprint, amplitude_kyr=amplitude, draw_seed=seed,
                                diagnostics=diag)
                arrays = {key: package[key] for key in ("age_true", "age_std", "ages", "accepted_candidate_indices")}
                arrays.update(draw_seed=np.uint64(seed), metadata_json=np.asarray(json.dumps(metadata, sort_keys=True)))
                path = package_dir / f"h{history}_{record}_l{level}_{shape}.npz"
                if path.exists():
                    with np.load(path, allow_pickle=False) as saved:
                        if set(saved.files) != set(arrays) or any(
                                not np.array_equal(value, saved[name]) for name, value in arrays.items()):
                            raise ValueError(f"Existing direct chronology differs: {path}")
                else:
                    temporary = path.with_suffix(".partial.npz")
                    np.savez_compressed(temporary, **arrays)
                    _replace_file(temporary, path)
                errors = (package["ages"] - age) * 1000
                mse = (errors**2) @ weights
                index_rows.append(dict(**ids, package_path=path.relative_to(output_dir).as_posix(),
                                       package_sha256=sha256(path.read_bytes()).hexdigest(),
                                       draw_seed=seed, amplitude_kyr=amplitude,
                                       member_truth_rms_years=np.sqrt(mse.mean()) if len(mse) else np.nan,
                                       **diag))
                for member, candidate_index in enumerate(package["accepted_candidate_indices"]):
                    member_rows.append(dict(**ids, member=member, candidate_index=int(candidate_index),
                                            member_truth_rms_years=np.sqrt(mse[member]),
                                            mean_error_years=errors[member] @ weights,
                                            max_abs_error_years=np.abs(errors[member, weights > 0]).max(),
                                            min_spacing_years=-1000*np.diff(package["ages"][member]).max()))
    index = pd.DataFrame(index_rows)
    members = pd.DataFrame(member_rows, columns=[*ids, "member", "candidate_index", "member_truth_rms_years",
                                                "mean_error_years", "max_abs_error_years", "min_spacing_years"])
    _csv(index, output_dir/"chronology_packages.csv")
    _csv(members, output_dir/"chronology_members.csv")
    _write_json(output_dir/"chronology_parameters.json",
                {"fingerprint": fingerprint, "identity": identity, "complete": bool(index.complete.all()),
                 "n_packages": len(index), "n_accepted_members": int(index.accepted_members.sum()),
                 "seed_pairing": "Each record/history reuses the same proposal stream across shapes.",
                 "production_rms_selection": False})
    return index, members
