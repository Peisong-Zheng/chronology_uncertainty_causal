# Chronology uncertainty and causal inference: engineering guide

This is a scientific research project. Keep scientific transformations visible,
settings near the tops of scripts, and Python explicit. Questions determine the
experiments; existing code and pilot results do not constrain the questions.

## Current authority and scope

- Windows is authoritative: i9-14900KF, 32 GB RAM, RTX4080. Use the existing
  `.venv` and pinned packages. Do not restart long Mac experiments or transfer
  Mac arrays to force identical chronology realizations.
- Both main 02 and magnitude study 02_3 use direct, single-stage chronology draws. The main script defines their shared scientific settings. The four RMS targets are defined in `02_3_check_uncertainty_escalation.py`. See [main design](agent/02_one_step_plan.md) and [magnitude design and run guide](agent/02_3_one_step_magnitude.md).
- Use **shape of uncertainty** throughout the research for how the size of the possible age error varies across record age. After defining the term, **shape** is sufficient. The four shapes are constant (C), linear (L), exponential (E) and localized (J). **Placement** distinguishes the two positions of the localized windows (JA and JB). An **X/Y shape pair** specifies the shape and, where applicable, the placement assigned to each record, in that order.
- Main 02 compares matching shapes at comparable overall magnitude. 02_9 tests coincidence of jitter intervals in X and Y. 02_10 tests assignment of constant versus localized uncertainty to X or Y. The separate diagnostics entry point reads only committed main evidence. The sensitivity designs are specified in their own root scripts.
- Main 02 uses **three independent runs of each system**. The background fluctuations change between runs. Within a given run number, the three systems share the same background fluctuations and the same assigned dates. The pilot uses ten direct chronology draws per record, setting and run. `N_AGE_MEMBERS` controls the draw count. Use “run” in reader-facing prose. The stored `history` field identifies the run.
- The two approved extensions are 02_12 (localized window width at fixed RMS)
  and 02_13 (five memory levels for X, Y or both, CCM-LS only, with each
  setting's accurate-date reference). The earlier four-method 02_13 pilot
  supplies the fits at 500/40 and 100/200 years and remains archived with its figures.
  Sampling schedules and coupling strength are deferred. The active 03 pilots
  compare the direct X–Y decision across date assignments and Z uncertainty shapes
  using single-step chronologies. See [design and archive decisions](agent/03_one_step_design.md).
  The proposed mistimed-Z coefficient/mechanism decomposition is
  also deferred. The accepted saved GC residual inspection is complete in
  `agent/diagnostics/gc_residuals_20261123/README.md`.
- Report setting-specific behavior and explanations, not universal rankings,
  population-wide causal error rates or safe chronology thresholds.

The original combined single-stage pilot completed on 2026-12-03 with 999 distinct inputs, 3,996
method decisions, 7,992 directional rows and zero failed or pending decisions. Main 02 now requests 459 inputs and each of 02_9 and 02_10 requests 369. The nine accurate inputs are shared across all three scripts. Main 02 and 02_9 share 180 re-dated inputs with coinciding jitter intervals.
See `agent/02_one_step_results.md` and
`data/benchmarks/one_step_shape_checks/full.json`.

The single-stage magnitude pilot has 1,809 prepared X/Y inputs. The 459 accurate-date and 20-year inputs match main 02. At preparation, 1,350 new inputs await causal fitting across the 10-, 40- and 80-year levels. See the magnitude run status for subsequent progress. The Windows launcher accepts the entry point explicitly:

```powershell
./.venv/Scripts/python.exe agent/run_experiment.py 02_3_check_uncertainty_escalation.py
```

The earlier two-stage pilot completed on 2026-11-23: 999 inputs, 3996 method cases,
7992 successful directional rows, no failed/pending method cases, 2930.27 s
of fitting with 32 workers. Minimum sampled available memory was 2.486 GiB.
All 15 PNG/PDF figure pairs were reviewed. Results are documented in
`agent/02_shape_study_results.md`, with captions in
`agent/figure_review/09_shape_study.md`. Its historical two-stage magnitude branch has 3969 prepared
inputs and 999 byte-identical main-case imports; 2970 new fits remain pending.
Do not describe its full magnitude response as computed. A separate source
snapshot for this run is under `data/logs/shape_main_20261123T1856296034159Z/source/`.
The complete artifact and exact-summary audits passed; reports are
`data/benchmarks/shape_study_checks/20261123/report_full.json` and
`data/benchmarks/shape_study_checks/20261123/production_consistency_report.json`.

## Archive and active files

The entire pre-change scientific workspace was copied and SHA/size/mtime verified
before implementation. See `ARCHIVE_INDEX.md` and
`data/archives/pre_shape_rebuild_20261123T183428057823Z/README.md`. All 13 old
numbered root entry points are preserved under that archive's
`retired_entrypoints/`, with original copies in `files/<old-relative-path>`.
The full old engineering guide, all sensitivity sources/results, local notes and
older freezes are retained. Restore matching old dependencies before running a
historical script; do not mix its old inputs with the redesigned main script.

| File | Responsibility |
|---|---|
| `02_check_causal_pipeline.py` | Editable shared science and five matching shape pairs at 20 years RMS per record, 459 inputs including accurate dates. |
| `02_9_check_jitter_overlap.py` | Jitter in both records, with coinciding versus separated intervals. |
| `02_10_check_jitter_assignment.py` | Jitter on X versus Y, with constant uncertainty on the other record. |
| `02_diagnose_causal_evidence.py` | Run-specific recovery, native score changes, CCM decision stages and example lag profiles from the main data. |
| `toolbox/one_step_experiments.py` | Shared execution, per-case provenance and checked reuse of identical evidence across pair selections. |
| `02_3_check_uncertainty_escalation.py` | Five matching X/Y shape pairs across four single-stage RMS levels, including nine accurate references and 450 inputs per level. |
| `02_3_1_check_granger_order_sensitivity.py` | Reads all 02_3 one-lag Granger decisions and fits two-lag Granger on the same inputs. The inputs, order-specific references, fits and figure sources are documented in `agent/02_3_1_granger_order_results.md`. |
| `toolbox/one_step_magnitude.py` | Runs the same direct chronology calibration at each RMS level, assembles the inputs, and verifies their provenance. |
| `toolbox/one_step_magnitude_figures.py` | Preparation checks, fit coverage and completed single-stage magnitude results. |
| `toolbox/process.py` | Existing linear/nonlinear/independent generators; unchanged. |
| `toolbox/observation.py` | Existing chronology envelopes and native Gaussian/order logic; unchanged. |
| `toolbox/one_step_chronology.py` | Direct smooth error curves, calibration of amplitudes and provenance of experimental draws. |
| `toolbox/one_step_study.py` and `toolbox/one_step_figures.py` | Preparation, native evidence and figures for the single-stage main study. |
| `toolbox/shape_chronology.py` | Normalized shapes, chronology-only RMS calibration and paired age packages. |
| `toolbox/bivariate.py` | Shared preparation, native fit orchestration, complete persistence and paired summaries. |
| `toolbox/shape_figures.py` | Flat numbered figure exports; English captions and sidecars under `agent/figure_notes/`. |
| `toolbox/causal.py` | Existing native methods, interpolation and exact CCM neighbor reuse; unchanged. |
| `toolbox/evaluation.py` | Existing within-center support definitions; unchanged. |
| `toolbox/plotting.py` | Existing shared export/panel helpers; preserve old behavior. |
| `SYSTEM_DESIGN.md` | Existing process equations and memory/gain derivations. |
| `agent/run_experiment.py` | Single-thread sequential launcher with logs and Windows sleep control. |

Active 02 results use `data/processed/02_check_causal_pipeline/shape_comparison/`. Active 02_3 uses `data/processed/02_3_check_uncertainty_escalation/one_step_magnitude/`. Each jitter sensitivity script uses its own `data/processed/<script_stem>/one_step/` directory. The integrated single-stage pilot is preserved in `one_step_shapes_v2/`, alongside the earlier `one_step_shapes/`. The historical two-stage main and magnitude datasets retain their `matched_shapes/` directories.
Figures use `figures/<script_stem>/`, with no further subdirectories. Earlier data remain unchanged beside
the new data directories. All 45 older PNG/PDF pairs were moved, with verified
hashes, sizes and modification times, to
`data/archives/figures_legacy_20261123T1959016806113Z/figures/` under their original
paths. The 21 November plot pairs are preserved in the December figure snapshot
listed in `ARCHIVE_INDEX.md`. The active one-step studies have eleven main figures, three jitter-overlap figures, four jitter-assignment figures and four optional diagnostics. Main figures 08–10 show the workflow, independent process innovations and paired chronology draws. The single-stage magnitude study publishes four preparation and coverage figures (00–03) and adds figures 04–06 when all requested inputs are committed. Captions, numeric sidecars, the numbering
and per-figure interpretations are under
`agent/figure_notes/`. The 2026-11-24 layout snapshot and relocation manifest are
in `data/archives/figure_layout_before_flat_20261124T1713558182366Z/`.
Historical report links resolve against the legacy archive's matching tree.
TBK/04 is outside the active main
line; its dedicated archive remains linked from `ARCHIVE_INDEX.md`.

`agent/` contains maintained support and English project records; temporary work
belongs in `tmp/`. Production must not depend on `tmp/` or archived scripts.
`Note/` contains local Chinese reading notes and remains ignored by Git. All new
or revised prose, comments and figure text outside `Note/` must be English.

## Scientific contract

- Age is kyr BP relative to 1950 CE. Rows advance in physical time: time
  increases and age decreases. Older ages appear left in plots. Do not reverse
  causal arrows because the age axis is reversed.
- Retain 30 kyr at 20-year spacing (1501 observations); analyze the same
  29-1 kyr grid (1401 points) for every member. Keep the boundary margins.
- Remove pre-chronology irregular sampling in the new main study. Both records
  use all native observations. Independent date perturbations still require
  interpolation to the common grid. Zero-error resampling must exactly recover
  the native cropped values. No measurement noise or member-specific cropping.
- Preserve X/Y memories 500/200 years, true delay one step, K=4, theoretically
  normalized coupling transforms and unforced background SDs. Do not tune these
  to improve arrows. Derive AR, per-step coupling and innovation SD as before.
- Main 02 and magnitude 02_3 use CC, LL, EE, JAJA and JBJB. The two jitter sensitivity scripts also use JAJB, JBJA, CJA, CJB, JAC and JBC across their respective comparisons. A and B locate the jitter intervals. X and Y use independent dating errors.
- Three J windows of width 2.8 kyr are fixed across levels. A fractions are
  .15/.45/.75, B .25/.55/.85 of the young-to-old analysis interval. Keep E
  curvature two and error correlation length 500 years.
- Main 02 targets 20 years RMS of direct assignments relative to true ages on the analysis interval. Use 1,024 calibration curves per setting. Choose each amplitude within 1% of the RMS target, pooling JA and JB for their shared amplitude. Compute the achieved error from the dates used in the experiment by pooling squared deviations across time and accepted draws before taking the square root. Main Figure 03 and its table report those experimental errors.
- Add one smooth error field directly to true ages per draw in 02 and 02_3. Reject the complete proposal if its order or coverage fails. Save candidate indices, offsets and original sample values. For 02_3 calibrate each target separately at 10, 20, 40 and 80 years RMS per record. A record in a given run uses the same standardized proposal stream across these targets. The two-stage historical archive retains its observed centers and their member draws.
- X/Y error streams are independent. Reuse each record/history/shape/level
  package across its pair assignments and process forms. Rejection can break
  accepted-candidate matching across shapes/levels; save candidate indices.

## Methods and interpretation

Use existing native wrappers and complete numerical settings. No approximate GPU
replacement or alternative estimator is authorized by this rebuild.

- PCMCI+: CPU GPDC, max lag five, alpha/pc_alpha .05, 10000 native null samples,
  optimizer disabled. Preserve directional Holm families, native arrows and
  unresolved/conflicting contemporaneous evidence. Cache only matching native
  null distributions; fit conditional regressions for every input.
- LKIF: corrected author's package, max lag five, original analytical
  significance and normalization.
- GC: statsmodels fixed order one, existing directional SSR-F and native score.
  Preserve fits and residual diagnostics; do not silently change to BIC.
- CCM-LS: PyEDM2.5.7, E3,tau-1, exclusion10, L300, ten original libraries,
  100 cut-and-swap surrogates, 31 shifts -15..15, 100 paired lag libraries.
  Preserve exact neighbor reuse, common anchors, raw Tp=0 scores/p values and
  screened arrows. X-to-Y reconstructs X from Y's embedding. Do not replace
  paired draws with one sample=100 scan or change counts for speed.
- The lag sign threshold .9 is an engineering screen, not causal probability.
  Keep raw CCM distinct from final CCM-LS; saved method identifiers remain CCM.
- Requested-denominator outcomes retain forward/reverse arrows, unresolved and
  failed evidence separately. Arrows and unresolved evidence can coexist.
  Exact graph recovery requires correct directions with neither failure nor
  unresolved evidence. Do not treat missing inputs as genuine absent arrows.
- For the historical two-stage design, within-center q uses members usable in both directions, with .9 support and
  .9 usable-coverage reporting rules. Native-score summaries use all finite
  successful scores, not significant members only. Scores have different units
  across methods. Per-history spreads are descriptive, not member-based CIs.

## Execution, persistence and figures

- Use 32 outer Windows workers and one numerical thread per worker, set before
  imports. Keep PyEDM internal parallelism off. Do not repeat the 24-worker test.
- Use module-scope worker functions and Windows spawn. Keep scientific settings
  visible in root scripts; avoid new configuration frameworks or class layers.
- Save prepared inputs and complete native arrays/GC fits. Eight directional
  rows are the final per-case commit after all four native archives. An explicit
  failed fit is evidence and is not selectively retried. Uncommitted interrupted
  cases may resume only with matching configuration, packages, implementation
  and input hashes. Read saved input/results with round_trip CSV precision.
- Active 02_3 may reuse accurate and 20-year results from single-stage 02 after checking the scientific settings, case metadata, estimator seeds and actual input bytes. Preserve native and lag evidence byte for byte and record the source of every reused fit. Historical two-stage files belong to their original run.
- Retain bounded retry of transient Windows sharing errors during atomic
  replacements. Storage failures must not masquerade as scientific failures.
- Verify native full outputs on identical inputs, chronology rejection behavior,
  exact zero-error interpolation, pair reuse, requested counts, resume guards
  and import preservation before full runs. Audit outputs and inspect figures.
- Keep exactly one directory level under `figures/`, named after the entry script.
  Put all PDF/PNG pairs there, numbered in experiment-workflow order. Do not add
  paper/supplement/check directories, README files, JSON or CSV sidecars there.
  Retain manuscript roles only in `agent/figure_notes/`. Every figure has panel
  labels, a clean PDF and a captioned PNG. Heatmaps keep numbers. Long commentary
  belongs in captions. Keep accurate references and unfavorable results visible.
- Preserve old data, source freezes, Mac evidence and TBK archives. Do not edit
  historical settings or outputs to make them appear compatible with this run.
