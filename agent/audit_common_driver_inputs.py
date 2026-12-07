"""Independently replay both one-step 03 designs, without calling a causal estimator."""

import hashlib
import json
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data/processed"
CALIBRATION = PROCESSED / "02_check_causal_pipeline/shape_comparison"
DESIGNS = ("03_check_common_driver", "03_1_check_driver_uncertainty_shape")
SCENARIOS = ("common_driver_only", "common_driver_plus_direct")


def read_arrays(path):
    with np.load(path, allow_pickle=False) as saved:
        return dict(saved)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit_inputs(study):
    folder = PROCESSED / study / "one_step"
    design = json.loads((folder / "design.json").read_text(encoding="utf-8"))
    model, dates = design["model"], design["chronology"]
    cases = pd.read_csv(folder / "cases.csv", float_precision="round_trip")
    diag = pd.read_csv(folder / "age_errors.csv", float_precision="round_trip")
    profiles = pd.read_csv(CALIBRATION / "shape_envelopes.csv", float_precision="round_trip")
    assert design["calibration_sha256"] == digest(CALIBRATION / "calibration_parameters.json")
    assert (folder / "shape_envelopes.csv").is_file()
    age = model["duration_kyr"] - model["dt_kyr"] * np.arange(round(model["duration_kyr"]/model["dt_kyr"])+1)
    old, young = dates["analysis_old"], dates["analysis_young"]
    mask = (age <= old) & (age >= young)
    grid = age[mask]
    assert len(grid) == design["n_grid"] and np.array_equal(grid[[0,-1]], [old, young])
    position = np.linspace(0, 1, len(age))
    distance = position[:, None] - position[None, :]
    kernel = np.exp(-.5 * (distance/(dates["age_corr_kyr"]/dates["duration_kyr"]))**2)
    eigenvalues, eigenvectors = np.linalg.eigh(kernel)
    roots = np.sqrt(np.maximum(0, eigenvalues))
    affected = {(cond, shape): records for cond, shape, records in design["assignments"]}
    shapes_used = {(name, shape) for (_,shape), records in affected.items() for name in records}
    process, clocks, ids, identifiers = {}, {}, {}, set()
    clock_rms, imported_02 = {}, 0
    for history, seed in enumerate(dates["process_seeds"]):
        # Independent matrix recursion (Z,X,Y order) through warm-up and all native ages.
        a = np.exp(-1000 * model["dt_kyr"] / np.array([model["memory_"+v+"_years"] for v in "zxy"]))
        start = 1 + model["burn_in_steps"]
        innovation = np.random.default_rng(seed).normal(size=(start+len(age), 3)) * np.sqrt(1-a*a)
        for scenario in SCENARIOS:
            gain = model["direct_gain"] if scenario == SCENARIOS[1] else 0
            transition = np.diag(a)
            transition[[1,2],0] = (1-a[[1,2]])*model["common_gain"]
            transition[2,1] = (1-a[2])*gain
            path = folder / "generated" / f"h{history}_{scenario}.npz"
            native = read_arrays(path)
            truth = json.loads(path.with_name(path.stem+"_truth.json").read_text(encoding="utf-8"))
            np.testing.assert_array_equal(transition, truth["transition"])
            expected = np.zeros_like(innovation)
            for j in range(1,len(expected)):
                expected[j] = transition @ expected[j-1] + innovation[j]
            for i, name in enumerate("zxy"):
                np.testing.assert_allclose(native[name], expected[start:,i], rtol=0, atol=4e-13)
            np.testing.assert_array_equal(native["age"], age)
            process[history,scenario] = native
        for name in "xz":
            np.testing.assert_array_equal(process[history,SCENARIOS[0]][name],process[history,SCENARIOS[1]][name])
        for name, shape in sorted(shapes_used):
            package = read_arrays(folder / "chronologies" / f"h{history}_{name}_{shape}.npz")
            stream = np.random.SeedSequence([dates["chronology_seed"],seed,"xyz".index(name)])
            seed_date = int(stream.generate_state(1,dtype=np.uint64)[0])
            assert seed_date == int(package["draw_seed"])
            np.testing.assert_array_equal(package["age_true"],age)
            profile = profiles.loc[profiles["shape"].eq(shape)]
            np.testing.assert_array_equal(profile.age_kyr, age)
            np.testing.assert_allclose(package["age_std"], profile.proposal_sd_years/1000, rtol=3e-15, atol=0)
            curves = package["ages"]
            assert np.all(np.diff(curves,axis=1)<0) and np.all(curves[:,0]>=old) and np.all(curves[:,-1]<=young)
            diagnostics = diag.loc[diag.history.eq(history) & diag.record.eq(name) & diag["shape"].eq(shape)].sort_values("member")
            assert len(curves) == len(diagnostics) == dates["n_members"]
            numeric = np.trapz((1000*(curves[:,mask]-grid))**2, x=-grid, axis=1)/(old-young)
            np.testing.assert_allclose(np.sqrt(numeric), diagnostics.rms_years, rtol=1e-14)
            clock_rms.setdefault(f"{name}_{shape}",[]).extend(numeric.tolist())
            rng = np.random.default_rng(seed_date)
            accepted, order_fail, coverage_fail = [], 0, 0
            for j in range(int(diagnostics.attempted_draws.iloc[0])):
                candidate = age + package["age_std"] * (eigenvectors @ (roots * rng.standard_normal(len(age))))
                if np.any(np.diff(candidate)>=0):
                    order_fail += 1
                elif candidate[0]<old or candidate[-1]>young:
                    coverage_fail += 1
                else:
                    np.testing.assert_array_equal(candidate, curves[len(accepted)])
                    accepted.append(j)
            np.testing.assert_array_equal(accepted, package["accepted_candidate_indices"])
            np.testing.assert_array_equal(accepted, diagnostics.candidate_index)
            assert diagnostics.order_rejected.eq(order_fail).all() and diagnostics.coverage_rejected.eq(coverage_fail).all()
            if name in "xy" and shape == "C":
                previous = read_arrays(CALIBRATION / "chronologies" / f"h{history}_{name}_l2_C.npz")
                for field in package:
                    np.testing.assert_array_equal(previous[field],package[field])
                imported_02 += 1
            clocks[history,name,shape] = curves

        for scenario in SCENARIOS:
            for (cond, shape), records in affected.items():
                for member in range(dates["n_members"]) if records else [-1]:
                    identifiers.add((history,scenario,cond,shape,member))
    assert len(cases) == len(identifiers) == design["n_cases"] and cases.case_id.is_unique
    keys = ["history","scenario","condition","shape","member"]
    assert identifiers == set(cases[keys].itertuples(index=False,name=None))
    assert set(cases.case_id) == {p.stem for p in (folder/"inputs").glob("*.npz")}
    for row in cases.itertuples(index=False):
        path = folder / "inputs" / f"{row.case_id}.npz"
        assert digest(path) == row.input_sha256
        assert row.method_seed == dates["process_seeds"][row.history]+dates["method_seed_offset"]
        archive = read_arrays(path)
        assert set(archive) == {"age","time","x","y","z"}
        np.testing.assert_array_equal(archive["age"],grid)
        np.testing.assert_array_equal(archive["time"], grid[0]-grid)
        records = affected[row.condition,row.shape]
        for name in "xyz":
            values = process[row.history,row.scenario][name]
            if name in records:
                # Positive-age interpolation, performed from young to old.
                assigned = clocks[row.history,name,row.shape][row.member]
                rebuilt = np.interp(grid[::-1],assigned[::-1],values[::-1])[::-1]
                np.testing.assert_allclose(archive[name], rebuilt, rtol=0, atol=3e-13)
            else:
                np.testing.assert_array_equal(archive[name], values[mask])
        hashes = {v: hashlib.sha256(archive[v].tobytes()).hexdigest() for v in ("time","age","x","y","z")}
        ids[(row.history,row.scenario,row.condition,row.shape,row.member)] = (row.method_seed, hashes)
    report = {"inputs_reconstructed": len(cases), "samples_per_input":len(grid), "generated_systems":len(process),
              "clock_packages_replayed":len(clocks), "02_clock_packages_identical":imported_02,
              "pooled_experimental_rms_years":{k:float(np.sqrt(np.mean(v))) for k,v in clock_rms.items()},
              "case_manifest_sha256":digest(folder/"cases.csv"), "age_error_manifest_sha256":digest(folder/"age_errors.csv")}
    return report, ids


def main():
    if not __debug__:
        raise RuntimeError("Run the audit with Python assertions enabled.")
    main_report, main_ids = audit_inputs(DESIGNS[0])
    shape_report, shape_ids = audit_inputs(DESIGNS[1])
    common_ids = main_ids.keys() & shape_ids.keys()
    assert all(main_ids[key] == shape_ids[key] for key in common_ids)
    paired = 0
    for (h,s,condition,shape,j), (seed,signals) in main_ids.items():
        if condition in {"z_only","all_three"}:
            other = (h,s,"accurate","accurate",-1) if condition == "z_only" else (h,s,"xy_only","C",j)
            ref_seed, ref_signals = main_ids[other]
            assert seed==ref_seed and all(signals[v]==ref_signals[v] for v in ("time","age","x","y"))
            assert signals["z"] != ref_signals["z"]
            paired += 1
    report = {"status":"passed", DESIGNS[0]:main_report, DESIGNS[1]:shape_report,
              "shared_full_inputs_with_same_estimator_seed":len(common_ids),
              "main_matched_pairs_with_identical_pairwise_inputs_and_changed_Z":paired}
    destination = ROOT / "data/benchmarks/common_driver_one_step/input_audit.json"
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(report, indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
