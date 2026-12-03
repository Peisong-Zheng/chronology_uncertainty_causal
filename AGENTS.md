# Chronology uncertainty and causal inference: engineering guide

This is a scientific research project. Keep scientific transformations visible,
settings near the tops of scripts, and Python explicit. Questions determine the
experiments; existing code and pilot results do not constrain the questions.

## Current authority and scope

- Windows is authoritative: i9-14900KF, 32 GB RAM, RTX4080. Use the existing
  `.venv` and pinned packages. Do not restart long Mac experiments or transfer
  Mac arrays to force identical chronology realizations.
- The user authorized rebuilding the bivariate main comparison and magnitude
  experiment on 2026-11-23. The active specification is
  `agent/02_shape_study_plan.md`; editable settings are `SCIENCE` in
  `02_check_causal_pipeline.py`. The escalation script imports that same source.
- Three main questions: uncertainty shape at comparable magnitude; overlap of
  reliable intervals; and C/J assignment to X versus Y. Here, shape means the
  distribution of uncertainty intensity across record age.
- Current pilot: three independent history/observed-center blocks, ten members
  per center. More members do not replace independent histories or calibrate
  causal probabilities. Formal replication remains a future decision.
- Defer redesign of all separate sensitivity studies and all three-variable
  experiments. The proposed mistimed-Z coefficient/mechanism decomposition is
  also deferred. The accepted saved GC residual inspection is complete in
  `agent/diagnostics/gc_residuals_20261123/README.md`.
- Report setting-specific behavior and explanations, not universal rankings,
  population-wide causal error rates or safe chronology thresholds.

The rebuilt main pilot completed on 2026-11-23: 999 inputs, 3996 method cases,
7992 successful directional rows, no failed/pending method cases, 2930.27 s
of fitting with 32 workers. Minimum sampled available memory was 2.486 GiB.
All 15 PNG/PDF figure pairs were reviewed. Results are documented in
`agent/02_shape_study_results.md`, with captions in
`agent/figure_review/09_shape_study.md`. The magnitude branch has 3969 prepared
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
| `02_check_causal_pipeline.py` | Shared science configuration; main-level 999-input experiment. |
| `02_3_check_uncertainty_escalation.py` | Same comparisons over all levels; 3969 cases including 999 exact imports. |
| `toolbox/process.py` | Existing linear/nonlinear/independent generators; unchanged. |
| `toolbox/observation.py` | Existing chronology envelopes and native Gaussian/order logic; unchanged. |
| `toolbox/shape_chronology.py` | Normalized shapes, chronology-only RMS calibration and paired age packages. |
| `toolbox/bivariate.py` | Shared preparation, native fit orchestration, complete persistence and paired summaries. |
| `toolbox/shape_figures.py` | Flat numbered figure exports; English captions and sidecars under `agent/figure_notes/`. |
| `toolbox/causal.py` | Existing native methods, interpolation and exact CCM neighbor reuse; unchanged. |
| `toolbox/evaluation.py` | Existing within-center support definitions; unchanged. |
| `toolbox/plotting.py` | Existing shared export/panel helpers; preserve old behavior. |
| `SYSTEM_DESIGN.md` | Existing process equations and memory/gain derivations. |
| `agent/run_experiment.py` | Single-thread sequential launcher with logs and Windows sleep control. |

New scientific results use `data/processed/<script_stem>/matched_shapes/`.
Figures use `figures/<script_stem>/`, with no further subdirectories. Earlier data remain unchanged beside
the new data directories. All 45 older PNG/PDF pairs were moved, with verified
hashes, sizes and modification times, to
`data/archives/figures_legacy_20261123T1959016806113Z/figures/` under their original
paths. Active `figures/` retains only the 21 new PDF/PNG pairs. Captions, JSON/CSV
sidecars, numbering, manuscript roles and per-figure interpretations are under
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
- Five envelopes C/L/E/JA/JB give 11 pairs: CC,LL,EE,JAJA,JBJB,JAJB,JBJA,
  CJA,CJB,JAC,JBC. A/B are J-envelope positions, not shared error curves.
- Three J windows of width 2.8 kyr are fixed across levels. A fractions are
  .15/.45/.75, B .25/.55/.85 of the young-to-old analysis interval. Keep E
  curvature two and error correlation length 500 years.
- New levels target population RMS member errors relative to truth of
  10/20/40/80 years. They are not historical peak SDs. Normalize the SD envelope
  on the analysis interval, then calibrate amplitudes before fitting causality.
- Calibration and independent validation each use 256 centers x four members;
  training/validation tolerances 1%/5%. Match square root of mean integrated
  squared error, not mean curve RMS. Report actual production spreads separately.
- Keep the uncertain observed center and draw members around it. Reject whole
  unordered/noncovering members. Never sort, clip, recenter on truth, rescale
  accepted curves or select dates using causal results. Keep explicit failures.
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
- Within-center q uses members usable in both directions, with .9 support and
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
- Escalation imports accurate and level-2 evidence byte-identically after
  configuration and actual-input checks. It does not refit imported cases.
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
