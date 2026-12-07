# Historical two-stage bivariate pilot results

These results describe the November two-stage chronologies. Main figures and notes below link to their December snapshot. The current [one-stage study](02_one_step_plan.md) has a separate data directory.

Status: 23 November 2026. All **999 main inputs** are complete. The four-level
experiment has **3969 prepared inputs**, including 999 imported main results;
its remaining **2970 causal fits have not started**.

In this pilot, at a common population error target of 20 years RMS, concentrating chronology
uncertainty in aligned intervals preserves the graph more often than distributing
it throughout the record for PCMCI+ and GC. Separating the localized intervals
reduces PCMCI+ recovery. Exchanging which record receives constant versus
localized uncertainty strongly affects GC, mainly through false reverse arrows.

## Design and denominators

The [design](02_shape_study_plan.md) fixes native 20-year observations, X/Y
memories of 500/200 years, the 20-year direct delay and all estimator settings.
Linear and nonlinear systems contain only X-to-Y; the independent system has
neither direction. There is no preliminary irregular sampling or measurement
noise. Perturbed records are interpolated onto the fixed 29-1 kyr grid.

Three independent simulation-history/observed-center blocks each contain ten
chronology members. Innovations are paired across system forms; chronology
packages are reused across forms and pairings. Members are not independent
histories. A single condition has 30 requested inputs; a two-placement family
has 60. All proportions retain requested denominators.

| Family | Ordered X/Y pairings |
|---|---|
| C-C, L-L, E-E | CC, LL, EE |
| Aligned J | JAJA, JBJB |
| Separated J | JAJB, JBJA |
| C-J | CJA, CJB: X has constant uncertainty |
| J-C | JAC, JBC: Y has constant uncertainty |

X/Y random errors remain independent even when their envelopes align. J's three
compact intervals cover 30% of each record. Aligned and separated placements
leave 70% and 40%, respectively, error-free in both records. Exact zeros outside
J intervals are an idealization.

Exact recovery requires the true graph with no unresolved or failed evidence.
Retained arrows and unresolved evidence can coexist. Every workflow recovers
**3/3 accurate-age graphs in each system**, without unresolved evidence.

## 1. Distribution of uncertainty at comparable magnitude

Counts below are exact graph recovery. CCM-LS denotes the complete screened
workflow, not raw zero-shift CCM.

| System | Workflow | C-C /30 | L-L /30 | E-E /30 | Aligned J /60 |
|---|---|---:|---:|---:|---:|
| Linear | PCMCI+ | 10 | 12 | 14 | 59 |
| Linear | LKIF | 28 | 30 | 29 | 58 |
| Linear | GC | 17 | 21 | 27 | 60 |
| Linear | CCM-LS | 30 | 30 | 30 | 60 |
| Nonlinear | PCMCI+ | 11 | 12 | 17 | 60 |
| Nonlinear | LKIF | 28 | 29 | 30 | 60 |
| Nonlinear | GC | 21 | 26 | 29 | 60 |
| Nonlinear | CCM-LS | 30 | 30 | 30 | 60 |
| Independent | PCMCI+ | 30 | 30 | 30 | 60 |
| Independent | LKIF | 25 | 27 | 27 | 57 |
| Independent | GC | 29 | 30 | 30 | 60 |
| Independent | CCM-LS | 30 | 30 | 30 | 60 |

Linear PCMCI+ retains X-to-Y in all 30 C-C inputs but also retains 12 reverse
arrows and has eight unresolved inputs. Aligned J retains all 60 true arrows,
no reverse arrows and one unresolved input. Nonlinear C-C additionally loses
some true arrows: 26/30 remain, alongside 14 reverse and four unresolved inputs.
Aligned J retains 60/60 true arrows without reverse or unresolved evidence.

GC retains every coupled true arrow in these families. Its deficits arise from
reverse arrows: linear C-C/L-L/E-E produce 13/9/3 of 30, compared with zero under
aligned J; nonlinear counts are 9/4/1 of 30, again versus zero.

The PCMCI+ C-C-to-aligned-J improvement appears in every block. Linear recovery
proportions change from [0.00, 0.30, 0.70] to [0.95, 1.00, 1.00]; nonlinear
proportions change from [0.20, 0.40, 0.50] to [1.00, 1.00, 1.00]. GC already
recovers all C-C graphs in the third block, showing variation among histories.

Preserving long accurately aligned intervals is a plausible explanation for
J's advantage. The contrast establishes a shape response, not that mechanism
in isolation. LKIF remains near complete coupled recovery but produces some
independent-system false arrows. CCM-LS is at complete recovery here. See
[Figure 06](../data/archives/two_step_main_before_one_step_20261203T195541644867Z/figures/02_check_causal_pipeline/06_shape_recovery.png)
and the [full per-condition counts](../data/archives/two_step_main_before_one_step_20261203T195541644867Z/agent/figure_notes/02_check_causal_pipeline/all_pair_outcome_counts.csv).

## 2. Overlap of reliable intervals

The contrast is mean(JAJA, JBJB) minus mean(JAJB, JBJA), calculated within each
history. Values are percentage points; the three history contrasts are
histories 0/1/2, not confidence intervals.

| System | Workflow | Aligned /60 | Separated /60 | Mean contrast | Three history contrasts |
|---|---|---:|---:|---:|---|
| Linear | PCMCI+ | 59 | 50 | +15.0 | +25, +20, 0 |
| Linear | LKIF | 58 | 57 | +1.7 | +5, 0, 0 |
| Linear | GC | 60 | 60 | 0.0 | 0, 0, 0 |
| Linear | CCM-LS | 60 | 60 | 0.0 | 0, 0, 0 |
| Nonlinear | PCMCI+ | 60 | 54 | +10.0 | +5, +25, 0 |
| Nonlinear | LKIF | 60 | 57 | +5.0 | +5, 0, +10 |
| Nonlinear | GC | 60 | 60 | 0.0 | 0, 0, 0 |
| Nonlinear | CCM-LS | 60 | 60 | 0.0 | 0, 0, 0 |
| Independent | PCMCI+ | 60 | 60 | 0.0 | 0, 0, 0 |
| Independent | LKIF | 57 | 55 | +3.3 | -5, +5, +10 |
| Independent | GC | 60 | 60 | 0.0 | 0, 0, 0 |
| Independent | CCM-LS | 60 | 60 | 0.0 | 0, 0, 0 |

Separating J intervals changes linear PCMCI+ true-arrow retention from 60 to
57 of 60, reverse arrows from zero to six, and unresolved inputs from one to
four. Nonlinear changes are 60 to 56 true arrows, zero to one reverse arrow,
and zero to two unresolved inputs.

These results support investigating shared reliable intervals, with heterogeneous
block effects. GC and CCM-LS already recover every graph under both arrangements;
this level cannot distinguish their responses. Small LKIF differences include
mixed block signs in the independent system. Realized inter-record RMS also
differs slightly between arrangements, as quantified below.

## 3. Assigning constant versus localized uncertainty to X or Y

The contrast is mean(CJA, CJB) minus mean(JAC, JBC), in percentage points.

| System | Workflow | C-J /60 | J-C /60 | Mean contrast | Three history contrasts |
|---|---|---:|---:|---:|---|
| Linear | PCMCI+ | 19 | 20 | -1.7 | 0, +15, -20 |
| Linear | LKIF | 49 | 52 | -5.0 | +5, -10, -10 |
| Linear | GC | 31 | 60 | -48.3 | -85, -45, -15 |
| Linear | CCM-LS | 60 | 60 | 0.0 | 0, 0, 0 |
| Nonlinear | PCMCI+ | 32 | 33 | -1.7 | +30, -5, -30 |
| Nonlinear | LKIF | 49 | 53 | -6.7 | 0, -5, -15 |
| Nonlinear | GC | 41 | 60 | -31.7 | -65, -30, 0 |
| Nonlinear | CCM-LS | 60 | 60 | 0.0 | 0, 0, 0 |
| Independent | PCMCI+ | 60 | 59 | +1.7 | +5, 0, 0 |
| Independent | LKIF | 48 | 52 | -6.7 | -5, +10, -25 |
| Independent | GC | 59 | 60 | -1.7 | -5, 0, 0 |
| Independent | CCM-LS | 60 | 60 | 0.0 | 0, 0, 0 |

GC retains all coupled true arrows in both families. C-J introduces 29/60
linear and 19/60 nonlinear reverse arrows, compared with zero under J-C.
PCMCI+'s similar pooled recovery hides different outcomes:

| System | Arrangement | X-to-Y /60 | Y-to-X /60 | Unresolved /60 | Exact /60 |
|---|---|---:|---:|---:|---:|
| Linear | C-J | 54 | 28 | 10 | 19 |
| Linear | J-C | 52 | 11 | 28 | 20 |
| Nonlinear | C-J | 47 | 15 | 9 | 32 |
| Nonlinear | J-C | 41 | 9 | 13 | 33 |

C-J produces more reverse arrows; J-C produces more unresolved PCMCI+ evidence.
Opposing block effects also prevent interpreting near-zero mean recovery
contrasts as insensitivity. X/Y differ in memory and signal composition, so this
is not a universal comparison of dating a cause versus an effect. See the
[reverse-arrow comparison](../data/archives/two_step_main_before_one_step_20261203T195541644867Z/figures/02_check_causal_pipeline/08_record_assignment.png)
and [directional and unresolved outcomes](../data/archives/two_step_main_before_one_step_20261203T195541644867Z/figures/02_check_causal_pipeline/09_direction_diagnosis.png).

## CCM stages, unresolved evidence and calibration

Raw CCM detects both directions in all coupled accurate references and all
330 uncertain inputs per coupled system. CCM-LS retains only X-to-Y throughout.
Both stages retain neither direction in every independent input. Complete
recovery therefore depends on lag screening. Its 90% library-sign rule is not
a calibrated probability of causal correctness. The median paired forward
zero-shift rho change under C-C is +0.0144/+0.0134 for linear/nonlinear systems,
versus +0.0016/+0.0022 under aligned J. Increased reconstruction skill does not
mean increased physical coupling; scores across methods are not commensurate.

All 3996 method cases completed: **zero failures, zero pending outputs**, 7992
successful directional rows. Unresolved evidence occurs only in PCMCI+:
58/330 linear, 38/330 nonlinear and 1/330 independent uncertain inputs. These
97 unresolved cases are scientific outcomes, not computational failures.

Calibration includes both observed-center and member errors and whole-curve
acceptance. All 20 held-out shape-by-level checks pass; maximum RMS mismatch is
0.7824%. Each validation pool has 256 independent centers with four members.

| Shape | Target (years) | Level-2 holdout RMS | Monte Carlo SE | Production RMS |
|---|---:|---:|---:|---:|
| C | 20 | 19.909 | 0.111 | 18.798 |
| L | 20 | 19.856 | 0.126 | 18.537 |
| E | 20 | 19.844 | 0.148 | 18.300 |
| JA | 20 | 19.999 | 0.229 | 18.799 |
| JB | 20 | 19.912 | 0.221 | 18.806 |

SE accounts for shared centers. Production pools six record/center packages per
shape, each with ten members, without counting reuse across system forms.
Production RMS is below target; its shape-to-shape range is 0.507 years. Accepted
curves were never rescaled or selected. Population matching does not imply
exact matching within each small block.

Inter-record RMS is 25.913 years for C-C, 25.814 for aligned J and 26.591 for
separated J. The large C-C/aligned-J result difference occurs despite similar
relative RMS. Separated J retains 0.777 years more realized relative RMS, a
finite-pilot imbalance. C-J has lower relative RMS than J-C (25.748 versus
26.551 years) despite worse GC recovery. The GC contrast therefore does not
follow a simple larger-relative-RMS/worse-recovery ordering. All 120 packages
across four levels supplied ten members, with minimum
acceptance 76.92%. See [calibration](../data/archives/two_step_main_before_one_step_20261203T195541644867Z/figures/02_check_causal_pipeline/02_are_shapes_matched.png)
and [pair diagnostics](../data/archives/two_step_main_before_one_step_20261203T195541644867Z/figures/02_check_causal_pipeline/05_how_far_records_drift_apart.png).

## Completion and next comparison

The main fit took 2930.27 seconds (48.84 minutes) with 32 workers; minimum sampled
available memory was 2.49 GiB. The [artifact audit](../data/benchmarks/shape_study_checks/20261123/report_full.json)
passed 999 committed cases, 3996 native archives and exact reconstruction of
all inputs. The [November snapshot](../data/archives/shape_figures_before_reader_revision_20261203T174337790259Z/README.md)
preserves the 15 figure pairs reviewed with that run. The [December reading guide](../data/archives/two_step_main_before_one_step_20261203T195541644867Z/agent/figure_notes/figure_by_figure_interpretation.md)
maps the same saved evidence onto the current figures.

The [escalation import](../data/logs/shape_main_20261123T1856296034159Z/escalation_import_report.json)
verified 6993 byte-identical files for 999 main cases. All 3969 inputs are
prepared, but the 2970 additional fits remain pending. Thus magnitude-response
conclusions are not yet available. That experiment can test whether the GC
assignment contrast persists, PCMCI+ overlap effects grow, and currently
complete-recovery conditions become distinguishable at larger errors.

This three-block pilot supports reporting controlled workflow responses and
forming explanations. It does not establish universal rankings, population
error rates, safe dating thresholds or causal-correctness probabilities.

Saved evidence: [states](../data/processed/02_check_causal_pipeline/matched_shapes/states.csv),
[history summaries](../data/processed/02_check_causal_pipeline/matched_shapes/history_summary.csv),
[contrasts](../data/processed/02_check_causal_pipeline/matched_shapes/contrasts.csv),
[score changes](../data/processed/02_check_causal_pipeline/matched_shapes/score_changes.csv),
and [calibration](../data/processed/02_check_causal_pipeline/matched_shapes/calibration_summary.csv).
