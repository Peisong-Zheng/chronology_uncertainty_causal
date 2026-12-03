# Bivariate chronology shape study

Implementation decision: 23 November 2026. The user authorized rebuilding the
bivariate main comparison and its magnitude experiment, including C-J versus
J-C assignment contrasts, after a complete project freeze. Separate sensitivity
studies and the three-variable branch remain deferred.

## Questions and contrasts

1. At comparable overall dating error, does its distribution throughout a record
   change retained causal evidence? Compare C-C, L-L, E-E and aligned J-J.
2. Does overlap of relatively reliable intervals across records matter when
   individual uncertainty geometry and magnitude are held fixed? Compare the
   mean of JA-JA/JB-JB with the mean of JA-JB/JB-JA.
3. Does assigning diffuse versus localized uncertainty to X or Y change the
   result? Compare the mean of C-JA/C-JB with the mean of JA-C/JB-C.

The third contrast concerns assignment in the specified asymmetric systems.
X/Y have different memory and signal composition; it is not a universal test of
the importance of a cause's dates versus an effect's dates. All contrasts and
their signs are fixed before new causal results are inspected.

The 11 conditions are `CC, LL, EE, JAJA, JBJB, JAJB, JBJA, CJA, CJB, JAC, JBC`.
The same conditions appear at every magnitude. Actual errors in X and Y remain
independent. The same record/shape/history/level package is reused wherever that
record appears, including across the three process forms. This reuse reduces
incidental differences; it does not create extra independent observations.

## Physical data and observation operator

Retain the established linear X-to-Y, nonlinear X-to-Y and independent systems.
X/Y memory times remain 500/200 years, the direct delay is 20 years, and the
coupled long-run gain remains four. The existing theoretically normalized
linear/tanh transforms, background standard deviations, 125-step warm-up and
innovation pairing are unchanged. See [SYSTEM_DESIGN.md](../SYSTEM_DESIGN.md).

Generate 30 kyr at 20-year spacing, retaining all 1501 observations in both
records. Remove preliminary thinning and irregular sampling. Perturb only the
age labels, then use the existing linear interpolation onto the fixed 29-1 kyr
grid of 1401 points. Preserve the full-record margins, chronological order and
coverage; never sort ages, move proxy values, crop each member differently or
extrapolate. There is no measurement noise. The zero-error route must recover
the cropped native values exactly, so one accurate-age reference suffices.

This studies chronology distortion together with the necessary fixed
resampling workflow. It does not claim to remove interpolation from the problem.
The completed accurate-age 02_4 sampling study remains archived for later work;
it does not test the interaction of sampling with these new shape settings.

## Magnitude and fixed shape geometry

Let I be the 29-1 kyr analysis interval, of duration T, and let e(t) be a member's
age error relative to truth. The level target is the population quantity

\[
R=\sqrt{\mathbb{E}_{c,m}\left[\frac{1}{T}\int_I e_{c,m}(t)^2\,dt\right]}.
\]

The expectation includes independent observed chronology centers c and members
m around each center. The error mean is not removed. Estimate the quantity by
averaging integrated squared errors before taking the square root; the average
of individual curve RMS values is a different, shape-dependent quantity.

The new targets are 10/20/40/80 years at levels 1/2/3/4. Level 2 is the main
comparison. These are total member-error RMS targets, not the historical
per-layer peak SDs. New and old level numbers must not be treated as equivalent.

Normalize each envelope f so that its time-weighted mean square on I is one.
Use the existing C/L/E formulas over the 0-30 kyr support; E curvature is two.
J retains the existing smooth compact bell. Each placement has three intervals
of width 2.8 kyr (30% defined support), fixed across all levels. Centers, expressed
as fractions from the young to old analysis bound, are:

- A: 0.15, 0.45, 0.75.
- B: 0.25, 0.55, 0.85.

A/B are mirror placements with disjoint nonzero supports. In this idealized J
model, aligned placements leave 70% of the analysis interval error-free in both
records; separated placements leave 40%. These are designed support fractions,
not observationally calibrated reliability probabilities. Local peaks grow when
overall magnitude grows; peak count, width and location do not.

Keep the Gaussian error correlation length at 500 years. On the complete uniform
support, the native normalized sample-order length 1/60 represents that scale.
Reuse the exact native eigendecomposition without adding covariance jitter or
changing its Gaussian draws.

## Two layers and magnitude calibration

First generate an uncertain observed chronology around true ages. Retain it,
including any raw ordering violations, rather than redrawing its center until
an attractive case appears. Draw members around that observed center. Reject a
whole member for nonmonotonic order or inadequate coverage. Retain candidate
indices and acceptance diagnostics. A center unable to supply the requested
members is explicit failure; it is not replaced.

Initialize the per-layer envelope RMS at R/sqrt(2). Calibrate its amplitude using
256 independent centers with four members each, then validate on a separate
256-center/four-member pool. JA/JB share one amplitude and are checked separately.
The training tolerance is 1%; the independent matching tolerance is 5%, reported
with center-cluster Monte Carlo standard errors. These are numerical matching
tolerances, not thresholds for a scientifically meaningful effect. Calibration
uses no proxy values or causal outputs. Never rescale or select production curves
to force their realized errors to match.

The completed calibration passed all 20 held-out shape-by-level checks: maximum
absolute RMS mismatch was 0.7824%. All 120 production packages supplied their ten
members. Minimum acceptance was 79.20% in validation and 76.92% in production.
Detailed tables, error profiles and parameters are saved with the shared inputs.

Three production history/center blocks have finite-sample RMS variation. At the
20-year target, pooled production RMS is 18.798/18.537/18.300/18.799/18.806 years
for C/L/E/JA/JB. At 80 years it is 75.192/74.149/73.198/73.927/76.823 years.
These differences are retained and plotted; population matching does not assert
that each realized package, or each member, has exactly the target RMS.

## Repetition, methods and outcomes

Use three independent simulation/observed-center blocks with process seeds
20261009, 20261301 and 20261302. Pair innovations across process forms and reuse
the chronology packages across forms and comparisons. Ten members surround each
observed center. This is a design pilot, not a substitute for deciding formal
replication later. The calibration sample is not causal replication.

All four existing workflows run unchanged: PCMCI+/CPU GPDC (max lag five,
optimizer disabled, 10,000 null samples), corrected native LKIF (max lag five),
statsmodels GC (order one), and CCM-LS (L=300; ten original libraries, 100 swap
surrogates, 31 shifts, 100 paired lag libraries). Retain complete native arrays,
GC fits, raw CCM scores/votes and screened decisions. Use 32 outer workers and
one numerical thread per worker; no new worker benchmark or GPU estimator.

Primary descriptive outcomes are retained X-to-Y, retained Y-to-X, unresolved
evidence, failed/unavailable evidence and exact graph recovery. Exact recovery
requires the true directional state with no unresolved or failed evidence.
Retained arrows can coexist with unresolved evidence, so component proportions
are not an exclusive partition. All such proportions divide by requested cases.
Per-history means and ranges describe three blocks; they are not confidence
intervals based on treating 30 members as independent histories.

Report native-score changes against each history/form's own accurate reference,
using finite successful scores regardless of significance. Do not compare score
magnitudes across methods. Report within-center q separately with both-direction
usable denominators and the existing 0.9 support/coverage rules. Neither q nor
the CCM library-sign threshold is a calibrated probability of causal truth.

## Script boundaries and case counts

- `02_check_causal_pipeline.py` contains the shared scientific settings. It
  prepares calibrated dates for all levels and fits only accurate references
  plus level 2: 9 + 3 histories x 3 forms x 11 pairs x 10 members = **999 inputs**.
- `02_3_check_uncertainty_escalation.py` imports these settings. It prepares the
  remaining inputs and copies the 999 main cases after exact configuration,
  input and file-hash checks: **3969 total inputs**, of which **2970 need new fits**.

New data live under `matched_shapes/` inside each script's existing data directory.
Figures live directly in `figures/<script_stem>/`, numbered in workflow order.
Old results are preserved and never resumed as the new experiment.
The final eight-row case edge table commits a case only after all four native
archives are written. Completed cases include explicit estimator failures; no
selective retries of unfavorable evidence. Interrupted uncommitted cases may
resume with matching scientific settings, packages, inputs and implementation.

## Figure roles and ordering

Every figure has panel labels, a plot-only PDF and a PNG with its English caption
below the plot. Keep informative axes, legends and numeric heatmap cells. Place
long explanations in captions rather than text boxes inside result panels.

These are manuscript roles, not physical directories. The numbered inventory
and detailed interpretations are in [the figure notes](figure_notes/README.md).

| Role | Main comparison | Magnitude experiment |
|---|---|---|
| Paper | Shape-specific directional/undecided outcomes including accurate references; paired overlap and assignment contrasts. | Recovery versus target RMS with accurate references; overlap/assignment responses across magnitudes. |
| Supplement | Envelope and J-placement design; all 11 conditions; within-method score changes; raw CCM versus CCM-LS; directional contrast components. | Forward/reverse/unresolved/failed components; native-score and screening details; directional contrast responses. |
| Check | Achieved RMS and acceptance; center/member errors; source versus resampled values; zero-error identity; predefined CCM lag examples. | The same preparation diagnostics across all levels and fixed examples. |

Captions state denominators, history/member dependence, contrast signs and the
distinction between target and achieved RMS. The same pair/history data remain
available for every tier. Figure membership is chosen by scientific purpose,
not whether the result looks favorable. Caption catalogues and auxiliary files
are saved in `agent/figure_notes/<script_stem>/`; figure directories contain only
PDF/PNG pairs. Numbering follows design, calibration, realized inputs, outcomes
and paired contrasts, independent of manuscript role.

## Verification and preservation

Before full fitting, check exact native chronology behavior including rejected
proposals, zero-error identity, all 11 input compositions, cross-condition reuse,
no extrapolation, independent magnitude validation, requested case counts and
same-input complete native output agreement against the frozen pipeline. Check
Windows spawn, resume protections and exact level-2 imports. After fitting,
audit complete evidence and summaries and inspect rendered figures.

The full pre-change archive and restoration guidance are in
[ARCHIVE_INDEX.md](../ARCHIVE_INDEX.md). Older sensitivity and three-variable
entry points require their matching archived main code when restored. This
redesign does not change their original scientific outputs.

## Execution record: 23 November 2026

The main 999-input pilot completed with 3996 method results and 7992 successful
directional rows, with no failed or pending method cases. Fitting took 2930.27 s
using 32 workers; minimum sampled available memory was 2.486 GiB. The 15 figure
pairs comprise two paper figures, seven supplements and six checks. Their
English captions are also retained in
[the maintained catalogue](figure_review/09_shape_study.md).
See [the results](02_shape_study_results.md) for the three planned contrasts.

All 3969 magnitude-study inputs passed preparation checks. Its 999 main cases
were copied as 6993 byte-identical files after configuration and actual-input
checks. No additional magnitude fits have run; 2970 cases remain pending.
Its six preparation figure pairs contain no uncomputed causal result curves.

The logged run, final source snapshot and import report are under
`data/logs/shape_main_20261123T1856296034159Z/`. Verification reports are under
`data/benchmarks/shape_study_checks/20261123/`, including the separate
`escalation/report_prepared.json` input audit. All previous results remain
separate from these new `matched_shapes/` outputs.

Final verification passed in `report_full.json` and
`production_consistency_report.json`: all 3996 native archives, 6,193,800 CCM
lag correlations, 199,800 surrogate correlations and 3996 serialized GC fit
records were checked. All six saved summary tables reconstructed exactly;
resume checks performed no refits and preserved hashes, sizes and modification
times of 8002 protected inputs and result files.
