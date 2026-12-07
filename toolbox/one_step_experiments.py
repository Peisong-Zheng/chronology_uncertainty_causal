"""Run independently scoped experiments and reuse identical committed evidence."""

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd

from toolbox import bivariate
from toolbox.one_step_study import prepare_one_step, render_one_step


def _json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _fit_settings(directory, shared_levels=None):
    parameters = _json(directory / "parameters.json")
    if shared_levels is None:
        # Sister sensitivity studies select different ordered pairs at the same target.
        del parameters["science"]["pairs"]
    else:
        # Compare the magnitudes actually being imported, including their RMS values.
        # Keep pair assignments, main_level, all generator settings and native provenance.
        levels = {str(level) for level in shared_levels}
        parameters["selected_levels"] = [n for n in parameters["selected_levels"] if str(n) in levels]
        parameters["science"]["levels"] = {n: v for n, v in parameters["science"]["levels"].items() if n in levels}
    parameters["one_step_sources"] = _json(directory / "one_step_sources.json")
    return parameters


def reuse_identical_fits(cases, target, sources, *, shared_levels=None):
    """Check source and target inputs, then publish native evidence before its edge rows."""
    if shared_levels is not None:
        cases = cases[cases.level.isin([0, *shared_levels])]
    pending = {row["case_id"]: row for row in cases.to_dict("records")
               if not (target / "members" / f"{row['case_id']}_edges.csv").exists()
               and row["input_status"] == "ok"}
    if not pending:
        return
    settings = _fit_settings(target, shared_levels)
    for source in sources:
        if (source == target or not pending or not (source / "case_plan.json").is_file()
                or not (source / "one_step_sources.json").is_file()):
            continue
        if _fit_settings(source, shared_levels) != settings:
            if shared_levels is not None:
                raise ValueError(f"The single-stage reference has different settings at the shared levels: {source}")
            continue
        register = source / "cases.csv"
        if bivariate.file_digest(register) != _json(source / "case_plan.json")["sha256"]:
            raise ValueError(f"Source case register changed: {register}")
        prior = pd.read_csv(register, float_precision="round_trip", keep_default_na=False)
        reused = 0
        for old in prior.loc[prior.case_id.isin(pending)].to_dict("records"):
            cid = old["case_id"]
            job = pending[cid]
            if {k: v for k, v in old.items() if k != "input_path"} != {k: v for k, v in job.items() if k != "input_path"}:
                if shared_levels is not None:
                    raise ValueError(f"The prepared case differs from the reference at a shared level: {cid}")
                continue
            if any(bivariate.file_digest(bivariate.ROOT / path) != job["input_sha256"]
                   for path in (old["input_path"], job["input_path"])):
                raise ValueError(f"Source or destination input changed: {cid}")
            rows = bivariate.read_completed_case(old, source)
            if rows is None:
                continue
            files = [Path("native") / f"{cid}_{m.replace('+', 'plus')}.json.gz" for m in bivariate.METHODS]
            ccm_ok = rows.loc[rows.method.eq("CCM"), "status"].eq("ok").all()
            for suffix in ("peaks", "profile"):
                path = Path("lag") / f"{cid}_{suffix}.csv"
                if ccm_ok or (source / path).is_file():
                    files.append(path)
            digest = hashlib.sha256()
            for relative in files:
                content = (source / relative).read_bytes()
                dest = target / relative
                dest.parent.mkdir(exist_ok=True, parents=True)
                staged = dest.with_suffix(".partial")
                staged.write_bytes(content)
                file_hash = hashlib.sha256(content).hexdigest()
                if bivariate.file_digest(staged) != file_hash:
                    raise OSError(f"Copied evidence differs: {dest}")
                bivariate.replace_output(staged, dest)
                digest.update(f"{relative.as_posix()} {file_hash}\n".encode())

            relative = Path("members") / f"{cid}_edges.csv"
            original = (source / relative).read_bytes()
            old_field = f",{old['input_path']},".encode()
            if original.count(old_field) != len(rows):
                raise ValueError(f"Unexpected input-path fields in {relative}")
            relocated = original.replace(old_field, f",{job['input_path']},".encode())
            # A per-case receipt survives interruption. Only the final edge file commits the fit.
            bivariate.write_json({"case_id": cid, "source": bivariate.relative_path(source),
                                  "input_sha256": job["input_sha256"], "evidence_files": len(files),
                                  "native_and_lag_sha256": digest.hexdigest(),
                                  "original_edges_sha256": hashlib.sha256(original).hexdigest(),
                                  "edges_sha256": hashlib.sha256(relocated).hexdigest()},
                                 target / "fit_reuse" / f"{cid}.json")
            dest = target / relative
            dest.parent.mkdir(exist_ok=True, parents=True)
            staged = dest.with_suffix(".partial")
            staged.write_bytes(relocated)
            bivariate.replace_output(staged, dest)
            del pending[cid]
            reused += 1
        print(f"Reused {reused} identical input fits from {bivariate.relative_path(source)}.", flush=True)


def run_study(config, data_dir, figure_dir, notes_dir, workers, *, sources=(), prepare_only=False, fit=True):
    cases = prepare_one_step(config, data_dir)
    print(f"Prepared {len(cases)} X/Y inputs in {bivariate.relative_path(data_dir)}.", flush=True)
    if not prepare_only and fit:
        reuse_identical_fits(cases, data_dir, sources)
        bivariate.run_cases(config, cases, data_dir, workers)
    names = render_one_step(config, data_dir, figure_dir, notes_dir, cases=cases, save_results=not prepare_only)
    contrasts = data_dir / "contrasts.csv"
    if not prepare_only and contrasts.is_file() and not contrasts.read_bytes().strip():
        # No four-pair sensitivity contrast exists in the main study.
        columns = ["history", "process", "level", "method", "target_rms_years", "contrast", *bivariate.OUTCOMES]
        bivariate.write_table(pd.DataFrame(columns=columns), contrasts)
    return names


def run_cli(description, main, config, data_dir, figure_dir, notes_dir):
    parser = argparse.ArgumentParser(description=description)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--figures-only", action="store_true", help="Redraw this study from disk.")
    options.add_argument("--prepare-only", action="store_true", help="Prepare this study's inputs without fitting.")
    args = parser.parse_args()
    if args.figures_only:
        render_one_step(config, data_dir, figure_dir, notes_dir)
    else:
        main(prepare_only=args.prepare_only)
