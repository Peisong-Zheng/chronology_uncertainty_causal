"""Magnitude-matched chronology envelopes and independent two-layer age packages.

The per-level target is the population RMS member error relative to truth on
the fixed analysis interval. Truth is used to simulate and diagnose ages;
ensemble proposals are centered on the uncertain observed chronology.
"""

from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import platform
import time

import numpy as np
import pandas as pd

from toolbox.observation import _age_error_factor, make_age_uncertainty


SHAPES = ("C", "L", "E", "JA", "JB")
CHRONOLOGY_REVISION = "matched_shapes_two_layer_v1"


def age_grid(config):
    """Return all native observations, including the analysis-window margins."""
    duration = float(config.get("duration_kyr", 30.0))
    step = float(config.get("dt_kyr", 0.020))
    n_steps = int(round(duration / step))
    if duration <= 0 or step <= 0 or not np.isclose(n_steps * step, duration):
        raise ValueError("Duration must be a positive integer number of time steps.")
    return duration - np.arange(n_steps + 1) * step


def analysis_weights(age, analysis_bounds=(29.0, 1.0)):
    """Trapezoid time weights on exact analysis endpoints; zeros outside."""
    age = np.asarray(age, dtype=float)
    old, young = map(float, analysis_bounds)
    if age.ndim != 1 or len(age) < 2 or np.any(np.diff(age) >= 0):
        raise ValueError("Ages must be a strictly decreasing one-dimensional grid.")
    if not old > young:
        raise ValueError("Analysis bounds must be (old, young), with old > young.")
    select = np.flatnonzero((age <= old + 1e-10) & (age >= young - 1e-10))
    if len(select) < 2 or not np.isclose(age[select[0]], old, atol=1e-10):
        raise ValueError("The native grid must include the old analysis endpoint.")
    if not np.isclose(age[select[-1]], young, atol=1e-10):
        raise ValueError("The native grid must include the young analysis endpoint.")
    gaps = -np.diff(age[select])
    weights = np.zeros(len(age))
    weights[select[:-1]] = weights[select[:-1]] + gaps / (2 * (old - young))
    weights[select[1:]] = weights[select[1:]] + gaps / (2 * (old - young))
    if not np.isclose(weights.sum(), 1.0):
        raise ValueError("Analysis time weights do not sum to one.")
    return weights


def normalized_templates(age, config):
    """Return C/L/E/JA/JB envelopes with unit time-weighted analysis RMS."""
    age = np.asarray(age, dtype=float)
    bounds = (float(config.get("analysis_old", 29.0)),
              float(config.get("analysis_young", 1.0)))
    weights = analysis_weights(age, bounds)
    width = float(config.get("j_width_kyr", 2.8))
    fractions = {
        "JA": config.get("j_a_fractions", [0.15, 0.45, 0.75]),
        "JB": config.get("j_b_fractions", [0.25, 0.55, 0.85]),
    }
    templates = {}
    for shape in SHAPES:
        intervals = None
        if shape.startswith("J"):
            centers = bounds[1] + (bounds[0] - bounds[1]) * np.asarray(fractions[shape])
            intervals = [(float(center - width / 2), float(center + width / 2))
                         for center in centers]
            if any(young < bounds[1] or old > bounds[0] for young, old in intervals):
                raise ValueError("J intervals must remain inside the analysis window.")
        envelope = make_age_uncertainty(
            age, kind="J" if shape.startswith("J") else shape, scale=1.0,
            age_range=(0.0, float(config.get("duration_kyr", 30.0))),
            exp_shape=float(config.get("exp_shape", 2.0)), jump_intervals=intervals,
        )
        norm = float(np.sqrt(np.sum(weights * envelope**2)))
        if not norm > 0:
            raise ValueError("Each shape must have nonzero integrated uncertainty.")
        templates[shape] = envelope / norm
    return templates


@lru_cache(maxsize=4)
def chronology_factor(n_samples, normalized_correlation_length):
    """Reuse the native full eigendecomposition without covariance jitter."""
    vectors, roots = _age_error_factor(n_samples, normalized_correlation_length)
    vectors.setflags(write=False)
    roots.setflags(write=False)
    return vectors, roots


def _standard_error(factor, rng):
    vectors, roots = factor
    return vectors @ (roots * rng.standard_normal(len(roots)))


def draw_package(age, sd, factor, center_seed, member_seed, n_members,
                 max_draws=20000, analysis_bounds=(29.0, 1.0)):
    """Draw one raw observed center and ordered, covering members around it.

    Centers are never redrawn to improve acceptance. Whole member proposals
    are rejected for order or coverage; no age sorting, clipping or rescaling
    occurs. Member RNG ordering matches the native observation implementation.
    """
    age = np.asarray(age, dtype=float)
    sd = np.asarray(sd, dtype=float)
    if age.ndim != 1 or sd.shape != age.shape or not np.all(np.isfinite(age)):
        raise ValueError("Age and SD must be finite one-dimensional arrays of equal size.")
    if np.any(np.diff(age) >= 0) or not np.all(np.isfinite(sd)) or np.any(sd < 0):
        raise ValueError("Require decreasing true ages and finite nonnegative SDs.")
    if not isinstance(n_members, (int, np.integer)) or n_members < 1:
        raise ValueError("n_members must be a positive integer.")
    if not isinstance(max_draws, (int, np.integer)) or max_draws < 1:
        raise ValueError("max_draws must be a positive integer.")
    if factor[0].shape != (len(age), len(age)) or factor[1].shape != age.shape:
        raise ValueError("The covariance factor has an incompatible shape.")
    old, young = map(float, analysis_bounds)
    has_error = bool(np.any(sd > 0))
    center_error = sd * _standard_error(factor, np.random.default_rng(center_seed)) if has_error else np.zeros(len(age))
    observed = age + center_error
    rng = np.random.default_rng(member_seed)
    members = []
    proposal_indices = []
    attempted = order_rejected = coverage_rejected = 0
    while len(members) < n_members and attempted < max_draws:
        candidate = observed.copy()
        if has_error:
            candidate = candidate + sd * _standard_error(factor, rng)
        attempted = attempted + 1
        if not np.all(np.isfinite(candidate)):
            raise ValueError("Nonfinite age proposal.")
        if np.any(np.diff(candidate) >= 0):
            order_rejected = order_rejected + 1
            continue
        if candidate[0] < old or candidate[-1] > young:
            coverage_rejected = coverage_rejected + 1
            continue
        members.append(candidate)
        proposal_indices.append(attempted - 1)
    accepted = np.asarray(members, dtype=float).reshape((-1, len(age)))
    diagnostics = {
        "requested_members": int(n_members), "accepted_members": len(members),
        "attempted_draws": attempted, "order_rejected": order_rejected,
        "coverage_rejected": coverage_rejected,
        "acceptance_rate": len(members) / attempted,
        "complete": len(members) == n_members,
        "observed_order_violations": int(np.count_nonzero(np.diff(observed) >= 0)),
        "observed_covers_window": bool(observed[0] >= old and observed[-1] <= young),
    }
    return {"age_true": age.copy(), "age_obs": observed, "age_std": sd.copy(),
            "ages": accepted, "accepted_candidate_indices": np.asarray(proposal_indices, dtype=int),
            "center_seed": int(center_seed), "member_seed": int(member_seed),
            "diagnostics": diagnostics}


def _seed(base_seed, identity, stream):
    return int(np.random.SeedSequence([int(base_seed), int(identity), int(stream)])
               .generate_state(1, dtype=np.uint64)[0])


def _settings(config):
    defaults = {
        "duration_kyr": 30.0, "dt_kyr": 0.020,
        "analysis_old": 29.0, "analysis_young": 1.0,
        "levels": {1: 10.0, 2: 20.0, 3: 40.0, 4: 80.0},
        "process_seeds": [20261009, 20261301, 20261302], "n_members": 10,
        "age_corr_kyr": 0.5, "j_a_fractions": [0.15, 0.45, 0.75],
        "j_b_fractions": [0.25, 0.55, 0.85], "j_width_kyr": 2.8, "exp_shape": 2.0,
        "calibration_centers": 256, "calibration_members": 4,
        "validation_centers": 256, "validation_members": 4,
        "calibration_seed": 20261124, "validation_seed": 20261125,
        "chronology_seed": 20261123, "max_chronology_draws": 20000,
        "calibration_tolerance": 0.05, "calibration_fit_tolerance": 0.01,
        "calibration_max_iterations": 6,
    }
    result = {key: config.get(key, default) for key, default in defaults.items()}
    result["levels"] = {str(int(key)): float(value) for key, value in result["levels"].items()}
    result["process_seeds"] = [int(seed) for seed in result["process_seeds"]]
    return result


def _fingerprint(config):
    sources = [Path(__file__), Path(__file__).with_name("observation.py")]
    identity = {
        "revision": CHRONOLOGY_REVISION, "settings": _settings(config),
        "sources": {source.name: sha256(source.read_bytes()).hexdigest() for source in sources},
        "numpy": np.__version__, "platform": platform.platform(),
    }
    return sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest(), identity


def _replace_file(temporary, target):
    for attempt in range(10):
        try:
            temporary.replace(target)
            return
        except PermissionError:
            if attempt == 9:
                raise
            time.sleep(0.05 * (attempt + 1))


def _write_json(path, value):
    temporary = path.with_name(path.name + ".partial")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    _replace_file(temporary, path)


def _evaluate_shapes(age, templates, shapes, amplitude, config, phase, level, target,
                     failure_dir=None):
    """Evaluate a fixed population of independent centers, keeping clusters."""
    n_centers = int(config[f"{phase}_centers"])
    n_members = int(config[f"{phase}_members"])
    base_seed = int(config[f"{phase}_seed"])
    bounds = (config["analysis_old"], config["analysis_young"])
    weights = analysis_weights(age, bounds)
    factor = chronology_factor(len(age), config["age_corr_kyr"] / config["duration_kyr"])
    summaries, profiles, package_rows = [], [], []
    all_package_mse = []
    for shape in shapes:
        package_mse = []
        sum_error = np.zeros(len(age))
        sum_squared = np.zeros(len(age))
        attempts = order_rejected = coverage_rejected = accepted = 0
        for center in range(n_centers):
            package = draw_package(
                age, amplitude * templates[shape], factor,
                _seed(base_seed, center, 0), _seed(base_seed, center, 1), n_members,
                int(config["max_chronology_draws"]), bounds,
            )
            diagnostic = package["diagnostics"]
            error = package["ages"] - age
            mse = float(np.mean((error**2) @ weights)) if len(error) else np.nan
            package_rows.append({
                "phase": phase, "level": level, "shape": shape, "center": center,
                "target_rms_years": target, "center_seed": package["center_seed"],
                "member_seed": package["member_seed"], "package_mse_years2": mse * 1e6,
                **diagnostic,
            })
            if not diagnostic["complete"]:
                if failure_dir is not None:
                    failure_dir = Path(failure_dir)
                    stem = f"{phase}_failure_l{level}_{shape}_center{center}"
                    pd.DataFrame(package_rows).to_csv(failure_dir / f"{stem}_packages.csv", index=False)
                    np.savez_compressed(
                        failure_dir / f"{stem}.npz", age_true=age, age_obs=package["age_obs"],
                        age_std=package["age_std"], ages=package["ages"],
                        accepted_candidate_indices=package["accepted_candidate_indices"],
                        metadata_json=np.asarray(json.dumps(package_rows[-1], sort_keys=True)),
                    )
                raise RuntimeError(
                    f"{phase} L{level}/{shape}/center {center}: accepted "
                    f"{len(error)}/{n_members}; the center is not replaced."
                )
            package_mse.append(mse)
            sum_error = sum_error + error.sum(axis=0)
            sum_squared = sum_squared + (error**2).sum(axis=0)
            attempts = attempts + diagnostic["attempted_draws"]
            order_rejected = order_rejected + diagnostic["order_rejected"]
            coverage_rejected = coverage_rejected + diagnostic["coverage_rejected"]
            accepted = accepted + len(error)
        package_mse = np.asarray(package_mse)
        all_package_mse.append(package_mse)
        rms = float(np.sqrt(package_mse.mean()))
        se_mse = float(package_mse.std(ddof=1) / np.sqrt(n_centers)) if n_centers > 1 else np.nan
        se_rms = se_mse / (2 * rms) if rms > 0 else 0.0
        summaries.append({
            "phase": phase, "level": level, "shape": shape,
            "target_rms_years": target, "amplitude_kyr": amplitude,
            "n_centers": n_centers, "members_per_center": n_members,
            "member_truth_rms_years": rms * 1000,
            "relative_error": rms * 1000 / target - 1,
            "rms_mc_standard_error_years": se_rms * 1000,
            "accepted_members": accepted, "attempted_draws": attempts,
            "order_rejected": order_rejected, "coverage_rejected": coverage_rejected,
            "acceptance_rate": accepted / attempts,
        })
        mean_error = sum_error / accepted
        mean_squared = sum_squared / accepted
        for i, value in enumerate(age):
            profiles.append({
                "phase": phase, "level": level, "shape": shape, "age_kyr": value,
                "target_rms_years": target,
                "proposal_sd_years": amplitude * templates[shape][i] * 1000,
                "mean_error_years": mean_error[i] * 1000,
                "rms_error_years": np.sqrt(mean_squared[i]) * 1000,
                "sd_error_years": np.sqrt(max(0.0, mean_squared[i] - mean_error[i]**2)) * 1000,
            })
    family_rms = float(np.sqrt(np.mean(np.asarray(all_package_mse)))) * 1000
    return family_rms, summaries, profiles, package_rows


def calibrate_chronologies(config, output_dir):
    """Fit population RMS using calibration centers, then test independent centers.

    JA and JB share one amplitude because they have identical population
    geometry under the stationary Gaussian kernel. Validation is separate
    for each placement and never used to choose production chronology draws.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    settings = _settings(config)
    fingerprint, identity = _fingerprint(settings)
    parameter_path = output_dir / "calibration_parameters.json"
    if parameter_path.exists():
        saved = json.loads(parameter_path.read_text(encoding="utf-8"))
        if saved.get("fingerprint") != fingerprint:
            raise ValueError("Chronology calibration settings or implementation changed; use a fresh output directory.")
        if saved.get("complete"):
            for name, digest in saved["artifact_sha256"].items():
                if sha256((output_dir / name).read_bytes()).hexdigest() != digest:
                    raise ValueError(f"Saved chronology calibration artifact changed: {name}")
            table = pd.read_csv(output_dir / "calibrated_scales.csv", float_precision="round_trip")
            return {(int(row.level), row.shape): float(row.amplitude_kyr)
                    for row in table.itertuples(index=False)}
    _write_json(parameter_path, {"fingerprint": fingerprint, "identity": identity, "complete": False})
    age = age_grid(settings)
    templates = normalized_templates(age, settings)
    scale_rows, summary_rows, profile_rows, package_rows, iterations = [], [], [], [], []
    for level_text, target in sorted(settings["levels"].items(), key=lambda item: int(item[0])):
        level = int(level_text)
        if target <= 0:
            raise ValueError("Nonzero chronology levels must have positive target RMS.")
        for family in [("C",), ("L",), ("E",), ("JA", "JB")]:
            amplitude = target / (1000 * np.sqrt(2))
            for iteration in range(int(settings["calibration_max_iterations"])):
                measured, summaries, profiles, packages = _evaluate_shapes(
                    age, templates, family, amplitude, settings, "calibration", level, target, output_dir)
                relative = measured / target - 1
                iterations.append({"level": level, "family": "+".join(family),
                                   "iteration": iteration, "target_rms_years": target,
                                   "amplitude_kyr": amplitude, "measured_rms_years": measured,
                                   "relative_error": relative})
                print(f"Chronology calibration L{level} {'/'.join(family)} iteration {iteration}: "
                      f"RMS {measured:.3f}/{target:g} yr", flush=True)
                if abs(relative) <= float(settings["calibration_fit_tolerance"]):
                    break
                amplitude = amplitude * (target / measured)
            else:
                pd.DataFrame(iterations).to_csv(output_dir / "calibration_iterations.csv", index=False)
                raise RuntimeError(f"Chronology calibration did not converge for L{level}/{family}.")
            summary_rows.extend(summaries)
            profile_rows.extend(profiles)
            package_rows.extend(packages)
            _, holdout, holdout_profiles, holdout_packages = _evaluate_shapes(
                age, templates, family, amplitude, settings, "validation", level, target, output_dir)
            summary_rows.extend(holdout)
            profile_rows.extend(holdout_profiles)
            package_rows.extend(holdout_packages)
            for shape in family:
                scale_rows.append({"level": level, "shape": shape, "target_rms_years": target,
                                   "amplitude_kyr": amplitude})
            pd.DataFrame(summary_rows).to_csv(output_dir / "calibration_summary.csv", index=False)
            pd.DataFrame(iterations).to_csv(output_dir / "calibration_iterations.csv", index=False)
            bad = [row for row in holdout if abs(row["relative_error"]) > float(settings["calibration_tolerance"])]
            if bad:
                pd.DataFrame(package_rows).to_csv(output_dir / "calibration_packages.csv", index=False)
                pd.DataFrame(profile_rows).to_csv(output_dir / "calibration_profiles.csv", index=False)
                raise RuntimeError(f"Independent chronology RMS validation failed: {bad}")
    scales = {(int(row["level"]), row["shape"]): float(row["amplitude_kyr"]) for row in scale_rows}
    envelope_rows = []
    for row in scale_rows:
        for i, value in enumerate(age):
            envelope_rows.append({**row, "age_kyr": value,
                                  "normalized_shape": templates[row["shape"]][i],
                                  "proposal_sd_years": row["amplitude_kyr"] * templates[row["shape"]][i] * 1000})
    tables = {
        "calibrated_scales.csv": scale_rows, "calibration_summary.csv": summary_rows,
        "calibration_iterations.csv": iterations, "calibration_packages.csv": package_rows,
        "calibration_profiles.csv": profile_rows, "shape_envelopes.csv": envelope_rows,
    }
    for name, rows in tables.items():
        pd.DataFrame(rows).to_csv(output_dir / name, index=False)
    artifacts = {name: sha256((output_dir / name).read_bytes()).hexdigest() for name in tables}
    _write_json(parameter_path, {"fingerprint": fingerprint, "identity": identity, "complete": True,
                                "artifact_sha256": artifacts,
                                "rms_definition": "sqrt(mean across independent center packages of member mean time-integrated squared truth error))",
                                "validation_rule": f"Each shape and level within {100 * settings['calibration_tolerance']:g}% of target on independent centers.",
                                "calibration_source": "Chronology only; no proxy values or causal results."})
    return scales


def generate_chronology_packages(config, scales, output_dir):
    """Generate paired production packages without filtering by achieved RMS."""
    output_dir = Path(output_dir)
    package_dir = output_dir / "chronologies"
    package_dir.mkdir(parents=True, exist_ok=True)
    settings = _settings(config)
    fingerprint, identity = _fingerprint(settings)
    age = age_grid(settings)
    bounds = (settings["analysis_old"], settings["analysis_young"])
    weights = analysis_weights(age, bounds)
    active = weights > 0
    templates = normalized_templates(age, settings)
    factor = chronology_factor(len(age), settings["age_corr_kyr"] / settings["duration_kyr"])
    index_rows, member_rows = [], []
    for history, process_seed in enumerate(settings["process_seeds"]):
        for record, record_id in [("x", 0), ("y", 1)]:
            center_seed = _seed(settings["chronology_seed"], process_seed, 2 * record_id)
            member_seed = _seed(settings["chronology_seed"], process_seed, 2 * record_id + 1)
            for level_text, target in sorted(settings["levels"].items(), key=lambda item: int(item[0])):
                level = int(level_text)
                for shape in SHAPES:
                    amplitude = float(scales[(level, shape)])
                    package = draw_package(
                        age, amplitude * templates[shape], factor, center_seed, member_seed,
                        int(settings["n_members"]), int(settings["max_chronology_draws"]), bounds)
                    identity_row = {"history": history, "process_seed": process_seed,
                                    "record": record, "level": level, "shape": shape,
                                    "target_rms_years": target}
                    metadata = {**identity_row, "fingerprint": fingerprint, "amplitude_kyr": amplitude,
                                "center_seed": center_seed, "member_seed": member_seed,
                                "diagnostics": package["diagnostics"]}
                    path = package_dir / f"h{history}_{record}_l{level}_{shape}.npz"
                    arrays = {key: package[key] for key in ["age_true", "age_obs", "age_std", "ages", "accepted_candidate_indices"]}
                    arrays.update(center_seed=np.uint64(center_seed), member_seed=np.uint64(member_seed),
                                  metadata_json=np.asarray(json.dumps(metadata, sort_keys=True)))
                    if path.exists():
                        with np.load(path, allow_pickle=False) as existing:
                            if set(existing.files) != set(arrays) or any(
                                    not np.array_equal(existing[key], value) for key, value in arrays.items()):
                                raise ValueError(f"Existing chronology package differs: {path}")
                    else:
                        temporary = path.with_name(path.stem + ".partial.npz")
                        np.savez_compressed(temporary, **arrays)
                        _replace_file(temporary, path)
                    error = package["ages"] - age
                    member_rms = np.sqrt((error**2) @ weights) * 1000
                    center_rms = float(np.sqrt(np.sum(weights * (package["age_obs"] - age)**2))) * 1000
                    index_rows.append({
                        **identity_row, "package_path": path.relative_to(output_dir).as_posix(),
                        "package_sha256": sha256(path.read_bytes()).hexdigest(),
                        "center_seed": center_seed, "member_seed": member_seed,
                        "amplitude_kyr": amplitude, "input_rms_sd_years": amplitude * 1000,
                        "observed_rms_years": center_rms,
                        "member_truth_rms_years": float(np.sqrt(np.mean(member_rms**2))) if len(error) else np.nan,
                        **package["diagnostics"],
                    })
                    for member in range(len(error)):
                        center_error = package["ages"][member] - package["age_obs"]
                        member_rows.append({
                            **identity_row, "member": member,
                            "candidate_index": int(package["accepted_candidate_indices"][member]),
                            "member_truth_rms_years": member_rms[member],
                            "member_center_rms_years": np.sqrt(np.sum(weights * center_error**2)) * 1000,
                            "mean_error_years": np.sum(weights * error[member]) * 1000,
                            "max_abs_error_years": np.max(np.abs(error[member, active])) * 1000,
                            "min_spacing_years": float(np.min(-np.diff(package["ages"][member]))) * 1000,
                        })
    index = pd.DataFrame(index_rows)
    members = pd.DataFrame(member_rows)
    index.to_csv(output_dir / "chronology_packages.csv", index=False)
    members.to_csv(output_dir / "chronology_members.csv", index=False)
    _write_json(output_dir / "chronology_parameters.json", {
        "fingerprint": fingerprint, "identity": identity,
        "complete": bool(index["complete"].all()), "n_packages": len(index),
        "n_accepted_members": int(index["accepted_members"].sum()),
        "production_rms_selection": False,
        "seed_pairing": "Record/history seeds reused across shapes and levels; X/Y streams independent. Accepted proposal indices retained.",
    })
    return index, members
