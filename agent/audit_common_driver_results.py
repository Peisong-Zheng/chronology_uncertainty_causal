"""Rebuild 03 decisions from native outputs and verify every committed input-to-figure link."""

import argparse
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd
from scipy.stats import f


ROOT = Path(__file__).resolve().parents[1]
STUDIES = {"main": "03_check_common_driver", "shape": "03_1_check_driver_uncertainty_shape"}
STORE = ROOT / "data/processed" / STUDIES["main"] / "one_step/fits"
REPORTS = ROOT / "data/benchmarks/common_driver_one_step"
NULL_CACHE = ROOT / "data/cache/gpdc"
METHODS = ("PCMCI+", "LKIF", "GC")


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def identity_hash(meta):
    return sha256(json.dumps(meta, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def as_array(snapshot):
    return np.asarray(snapshot["values"])


def directional_arrays(raw, method, i, j):
    if method == "PCMCI+":
        return as_array(raw["p_matrix"])[i,j], as_array(raw["val_matrix"])[i,j]
    return as_array(raw["p"])[j,i], as_array(raw["nIF"])[j,i]


def holm(p):
    order = p.argsort(kind="stable")
    adjusted = np.zeros_like(p)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p),0,-1)))
    return adjusted


def native_decision(native, method, analysis, source, target, alpha):
    diag, raw = native["diagnostics"], native["raw"]
    if not raw and "error" in diag:
        return "error", None, False, np.nan, np.nan
    i, j = "xyz".index(source), "xyz".index(target)
    if method == "GC":
        direction = f"{source}_to_{target}"
        entry = raw[direction] if analysis == "pairwise" else raw["directions"][direction]
        full, restricted = entry["full"], entry["restricted"]
        assert full["nobs"] == restricted["nobs"]
        ssr_full = np.square(as_array(full["resid"])).sum()
        ssr_restricted = np.square(as_array(restricted["resid"])).sum()
        np.testing.assert_allclose([ssr_full,ssr_restricted],[full["ssr"],restricted["ssr"]],rtol=1e-11)
        df_num = restricted["df_resid"] - full["df_resid"]
        statistic = (ssr_restricted-ssr_full) / df_num / (ssr_full/full["df_resid"])
        p = float(f.sf(statistic, df_num, full["df_resid"]))
        score = float(np.log(ssr_restricted/ssr_full))
        expected_p = entry["tests"]["ssr_ftest"][1] if analysis == "pairwise" else entry["test"]["p_value"]
        np.testing.assert_allclose(p,expected_p,rtol=5e-7,atol=5e-10)
        return "ok", bool(p < alpha), False, score, p
    p, scores = directional_arrays(raw,method,i,j)
    valid = np.all((p>=0)&(p<=1)) and np.isfinite(scores).all()
    unresolved = False
    if method == "PCMCI+":
        graph = as_array(raw["graph"])
        for src,dst in [(i,j),(j,i)]:
            ps, vs = directional_arrays(raw,method,src,dst)
            if np.all((ps>=0)&(ps<=1)) and np.isfinite(vs).all():
                unresolved |= bool(holm(ps)[0]<alpha and graph[src,dst,0] in {"o-o","x-x"})
    if not valid:
        return "invalid_output", None, unresolved, np.nan, np.nan
    adjusted = holm(p)
    if method == "LKIF":
        arrow, score = (adjusted<alpha).any(), np.abs(scores).max()
    else:
        arrow, score = ((graph[i,j]=="-->") & (adjusted<alpha)).any(), scores.max()
    return "ok", bool(arrow), unresolved, float(score), float(adjusted.min())


def audit_fit(folder, contract):
    manifest = json.loads((folder/"commit.json").read_text(encoding="utf-8"))
    meta = manifest["identity"]
    assert identity_hash(meta) == folder.name and meta["fit_contract_sha256"] == identity_hash(contract)
    name = meta["analysis"]
    expected_paths = {method:f"{folder.name}_{name}_{method.replace('+','plus')}.json.gz" for method in METHODS}
    assert set(manifest["sha256"]) == {"edges.csv",*expected_paths.values()}
    archived = read(folder/"edges.csv").set_index(["method","source","target"],verify_integrity=True)
    assert len(archived)==6 and archived.analysis.eq(name).all()
    for file,code in manifest["sha256"].items():
        assert digest(folder/file)==code, folder/file
    rows = []
    for method, file in expected_paths.items():
        with gzip.open(folder/file, "rt", encoding="utf-8") as handle:
            native = json.load(handle)
        info = native["fit_identity"]
        assert (info["analysis"],info["method"],info["fit_id"],info["seed"])==(name,method,folder.name,meta["seed"])
        native_rows = pd.DataFrame({k:v["values"] for k,v in native["edges"]["data"].items()})
        fields = list(info["variables"])
        assert fields == (["x","y"] if name=="pairwise" else ["x","y","z"])
        assert len(native_rows)==len(fields)*(len(fields)-1)
        assert set(zip(native_rows.source,native_rows.target))=={(a,b) for a in fields for b in fields if a!=b}
        for source,target in [("x","y"),("y","x")]:
            status, arrow, unresolved, score, p = native_decision(native,method,name,source,target,
                                                                  contract["settings"]["alpha"])
            entry = archived.loc[(method,source,target)]
            assert entry.status==status and entry.unoriented == unresolved and Path(entry.native_path)==folder/file
            assert (pd.isna(entry.edge_detected) if arrow is None else entry.edge_detected==arrow)
            np.testing.assert_allclose([entry.score,entry.p_value],[score,p],rtol=5e-7,atol=5e-10,equal_nan=True)
            rows.append(dict(fit_id=folder.name,analysis=name,method=method,source=source,target=target,
                             status=status,edge_detected=arrow,unoriented=unresolved,score=score,p_value=p))
    return meta, rows


def compare_tables(actual, reference, keys, columns):
    """Compare independently derived and published rows, preserving nullable decisions."""
    a = actual.set_index(keys,verify_integrity=True)[columns].sort_index()
    b = reference.set_index(keys,verify_integrity=True)[columns].sort_index()
    pd.testing.assert_index_equal(a.index,b.index)
    pd.testing.assert_frame_equal(a,b,check_dtype=False,rtol=5e-7,atol=5e-10)


def audit_study(branch, cache):
    stem = STUDIES[branch]
    folder = ROOT / "data/processed" / stem / "one_step"
    notes = ROOT / "agent/figure_notes" / stem
    status = json.loads((folder/"run_status.json").read_text(encoding="utf-8"))
    if status["state"]!="complete" or status["pending_mode_fits"]:
        raise RuntimeError(f"{stem} has unfinished fits; wait for the completed outputs.")
    contract = json.loads((folder/"fit_contract.json").read_text(encoding="utf-8"))
    cases = read(folder/"cases.csv")
    links = read(folder/"fit_links.csv")
    assert len(cases)==status["requested_cases"] and cases.case_id.is_unique
    assert len(links)==2*len(cases) and not links.duplicated(["case_id","analysis"]).any()
    jobs = links.fit_id.unique()
    assert len(jobs)==status["unique_mode_fits"]==status["committed_mode_fits"]
    raw_rows, null_files = [], {}
    for job in jobs:
        if job not in cache:
            cache[job] = audit_fit(STORE/job,contract)
        meta, rows = cache[job]
        assert identity_hash(contract)==meta["fit_contract_sha256"]
        config = contract["settings"]
        effective = meta["n"] - 2 * config["max_lag"]
        null = NULL_CACHE / f"null_T{effective}_n{config['gpdc_null_samples']}_seed{meta['seed']}.npz"
        if null not in null_files:
            null_files[null] = (digest(null), digest(null.with_suffix(".json")))
        assert null_files[null] == (meta["gpdc_null_sha256"],meta["gpdc_metadata_sha256"])
        raw_rows.extend(rows)
    expected_age = cases.set_index("case_id")
    actual_links = links.set_index(["case_id","analysis"]).fit_id
    for key, case in expected_age.iterrows():
        with np.load(case.input_path,allow_pickle=False) as inputs:
            for analysis in ("conditional","pairwise"):
                meta = cache[actual_links.loc[(key,analysis)]][0]
                array = np.column_stack([inputs[c] for c in meta["columns"]]).astype("<f8",copy=False)
                assert sha256(array.tobytes()).hexdigest()==meta["input_sha256"]
                assert meta["n"]==len(array) and meta["seed"]==case.method_seed and meta["analysis"]==analysis
    setting = "condition" if branch=="main" else "shape"
    expected = cases.merge(links,on="case_id").merge(pd.DataFrame(raw_rows),on=["fit_id","analysis"])
    ekeys = ["case_id","analysis","method","source","target"]
    compare_tables(expected,read(folder/"case_edges.csv"),ekeys,
                   ["fit_id","status","edge_detected","unoriented","score","p_value"])
    rows = []
    for keys, group in expected.groupby(["case_id","analysis","method"]):
        a,b = group.set_index("source").loc[["x","y"]].itertuples()
        ok_a,ok_b = a.status=="ok" and pd.notna(a.edge_detected),b.status=="ok" and pd.notna(b.edge_detected)
        status_failed, unresolved = not (ok_a and ok_b),a.unoriented or b.unoriented
        planted = a.scenario=="common_driver_plus_direct"
        rows.append(dict(case_id=keys[0],analysis=keys[1],method=keys[2],fit_id=a.fit_id,history=a.history,member=a.member,
                         scenario=a.scenario,condition=a.condition,shape=getattr(a,"shape"),failed=status_failed,
                         unresolved=unresolved,usable_x_to_y=ok_a,usable_y_to_x=ok_b,
                         x_to_y=a.edge_detected if ok_a else None,y_to_x=b.edge_detected if ok_b else None,
                         exact=(not status_failed and not unresolved and planted==a.edge_detected and not b.edge_detected),
                         missed_forward=planted and ok_a and not a.edge_detected,requested=1))
    outcomes = pd.DataFrame(rows)
    okeys = ["case_id","analysis","method"]
    outcome_fields = ["fit_id","history","scenario","condition","shape","failed","unresolved","usable_x_to_y",
                      "usable_y_to_x","x_to_y","y_to_x","exact"]
    compare_tables(outcomes,read(folder/"case_outcomes.csv"),okeys,outcome_fields)
    assert status["failed_case_method_decisions"]==outcomes.failed.sum()
    metrics = ["exact","x_to_y","y_to_x","missed_forward","unresolved","failed","requested"]
    for per_run, suffix in [(True,"_by_run"),(False,"")]:
        groups = ["scenario","method","analysis",setting]+(["history"] if per_run else [])
        totals = outcomes.groupby(groups)[metrics].sum().reset_index()
        compare_tables(totals,read(notes/f"xy_outcome_counts{suffix}.csv"),groups,metrics)
    if branch=="main":
        groups = ["scenario","method","analysis","history"]
        indexed = outcomes.set_index(groups+["condition","member"],verify_integrity=True)
        contrast_rows = []
        for row in outcomes.loc[outcomes.condition.isin(["z_only","all_three"])].itertuples(index=False):
            baseline = ("accurate",-1) if row.condition=="z_only" else ("xy_only",row.member)
            key = (row.scenario,row.method,row.analysis,row.history)
            before_exact = indexed.at[(*key,*baseline),"exact"]
            contrast_rows.append(dict(zip(groups,key)) | {"before":baseline[0],"after":row.condition,
                                 "requested":1,"lost_exact":int(before_exact and not row.exact),
                                 "gained_exact":int(row.exact and not before_exact)})
        cols = ["requested","lost_exact","gained_exact"]
        groups += ["before","after"]
        contrasts = pd.DataFrame(contrast_rows).groupby(groups)[cols].sum().reset_index()
        compare_tables(contrasts,read(notes/"paired_z_changes_by_run.csv"),groups,cols)
    if branch=="shape":
        rms = read(folder/"age_errors.csv").query("record == 'z'")
        recalculated = rms.groupby("shape").rms_years.agg(n_z_draws="size",realized_rms_years=lambda v: np.sqrt((v*v).mean()))
        compare_tables(recalculated.reset_index(),read(notes/"z_rms_by_shape.csv"),["shape"],["n_z_draws","realized_rms_years"])
    # Each altered Z must reuse the identical pairwise fit for the same X and Y.
    by_case = links.merge(cases,on="case_id").set_index(["history","scenario","condition","shape","member","analysis"])
    paired_joins = 0
    for row in cases.itertuples(index=False):
        if row.condition in ("z_only","all_three"):
            key = (row.history,row.scenario,row.condition,row.shape,row.member,"pairwise")
            baseline = ("accurate","accurate",-1) if row.condition=="z_only" else ("xy_only","C",row.member)
            assert by_case.at[key,"fit_id"] == by_case.at[(row.history,row.scenario,*baseline,"pairwise"),"fit_id"]
            paired_joins += 1
    report = {"study":stem,"requested_cases":len(cases),"independent_process_runs_per_system":int(cases.history.nunique()),
              "distinct_pairwise_fits":links.query("analysis == 'pairwise'").fit_id.nunique(),
              "distinct_conditional_fits":links.query("analysis == 'conditional'").fit_id.nunique(),
              "verified_mode_commits":len(jobs),"verified_native_archives":3*len(jobs),
              "verified_directional_rows":len(expected),"verified_case_method_outcomes":len(outcomes),
              "paired_changes_in_Z_with_identical_pairwise_fit":paired_joins,
              "failed_case_method_outcomes":int(outcomes.failed.sum()),"status":"passed"}
    return report, links


def main():
    if not __debug__:
        raise RuntimeError("Run the audit with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",choices=["main","shape","both"],default="both")
    options = parser.parse_args()
    cache, audit, link_tables = {},{},{}
    REPORTS.mkdir(parents=True,exist_ok=True)
    studies = STUDIES if options.study=="both" else [options.study]
    for name in studies:
        audit[name],link_tables[name] = audit_study(name,cache)
        (REPORTS/f"results_{name}.json").write_text(json.dumps(audit[name],indent=2)+"\n",encoding="utf-8")
    if options.study=="both":
        main_links = link_tables["main"]
        shape_links = link_tables["shape"]
        common = main_links.merge(shape_links,on=["case_id","analysis"],validate="one_to_one",suffixes=("_main","_shape"))
        assert common.fit_id_main.eq(common.fit_id_shape).all()
        assert set(common.case_id)==set(main_links[main_links.case_id.str.contains("_accurate_accurate_|_z_only_C_")].case_id)
        audit["identical_shared_case_ids"] = int(common.case_id.nunique())
        audit["distinct_mode_commits_across_both"] = len(cache)
        (REPORTS/"results_both.json").write_text(json.dumps(audit,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(audit,indent=2))


if __name__=="__main__":
    main()
