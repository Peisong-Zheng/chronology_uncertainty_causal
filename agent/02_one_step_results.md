# Single-stage bivariate pilot at 20 years RMS

The **shape of uncertainty** describes how the size of the possible age error varies with true age. C is constant, L rises linearly with age, E rises exponentially and J is concentrated in three local windows. JA and JB are two placements of those windows. The pilot contains three independent runs of each system, with ten chronology draws per record, setting and run. Within a given run number, the three systems share the background fluctuations and assigned dates.

| Comparison | Perturbed X/Y shape pairs | Inputs including accurate references | Four-method decisions |
|---|---|---:|---:|
| Main comparison of shapes | CC, LL, EE, JAJA, JBJB | 459 | 1,836 |
| Sensitivity to jitter placement | JAJA, JBJB, JAJB, JBJA | 369 | 1,476 |
| Sensitivity to which record receives jitter | CJA, CJB, JAC, JBC | 369 | 1,476 |

These counts overlap. The nine accurate references are shared across all three experiments. JAJA and JBJB account for 180 re-dated inputs shared by the main and placement comparisons. Across the three scripts there are **999 distinct inputs, 3,996 method decisions and 7,992 directional rows**. All requested fits returned decisions. The diagnostics script reuses the 459 main inputs. [Full pilot audit](../data/benchmarks/one_step_shape_checks/full.json)

The separate single-stage magnitude experiment, 02_3, shares those 459 main inputs. Its preparation also produced 1,350 inputs at 10, 40 and 80 years RMS. The results below describe the fixed 20-year pilot and its accurate-date references. [Magnitude run and evidence](02_3_one_step_magnitude.md)

## Main comparison of shapes

The assigned dates achieved **19.65–20.02 years RMS** against a target of 20 years for each record. Each row in Figure 03 pools 60 single-record chronologies from three runs, two records and ten draws. The RMS difference between dates assigned to X and Y samples from the same true age ranges from **27.35 to 28.75 years** across the five main pairs. With independent X and Y errors, the expected inter-record difference is about 28.3 years RMS. The absolute gap exceeded the coupled systems’ 20-year lag for **49.0%** of the interval with C/C, **35.1%** with L/L, **28.8%** with E/E, **16.6%** with JA/JA and **16.2%** with JB/JB, averaged over the 30 paired draws per row. [Achieved single-record RMS](figure_notes/02_check_causal_pipeline/chronology_magnitude_summary.csv) · [Inter-record age differences](../figures/02_check_causal_pipeline/06_how_far_records_drift_apart.png)

An exact recovery requires X → Y alone in each coupled system and neither arrow in the independent system, with both directions usable and no unresolved evidence. Each cell gives exact recoveries divided by requested cases.

| System | Method | Accurate | C/C | L/L | E/E | J/J, matching placements |
|---|---|---:|---:|---:|---:|---:|
| Linear | PCMCI+ | 3/3 | 8/30 | 16/30 | 21/30 | 58/60 |
| Linear | Liang–Kleeman | 3/3 | 23/30 | 24/30 | 25/30 | 58/60 |
| Linear | Granger | 3/3 | 19/30 | 19/30 | 24/30 | 60/60 |
| Linear | CCM-LS | 3/3 | 30/30 | 30/30 | 30/30 | 60/60 |
| Nonlinear | PCMCI+ | 3/3 | 8/30 | 16/30 | 24/30 | 59/60 |
| Nonlinear | Liang–Kleeman | 3/3 | 22/30 | 24/30 | 26/30 | 59/60 |
| Nonlinear | Granger | 3/3 | 20/30 | 24/30 | 26/30 | 60/60 |
| Nonlinear | CCM-LS | 3/3 | 30/30 | 30/30 | 30/30 | 60/60 |
| Independent | PCMCI+ | 3/3 | 29/30 | 30/30 | 30/30 | 60/60 |
| Independent | Liang–Kleeman | 3/3 | 27/30 | 28/30 | 27/30 | 58/60 |
| Independent | Granger | 3/3 | 26/30 | 29/30 | 30/30 | 60/60 |
| Independent | CCM-LS | 3/3 | 30/30 | 30/30 | 30/30 | 60/60 |

With constant uncertainty in both records, PCMCI+ found the true X → Y arrow in all 30 linear cases. Only 8/30 recovered the full graph. Nine cases also gave a reverse arrow and 13 contained unresolved evidence. Recovery increased to 58/60 for jitter at matching ages. The nonlinear system showed the same contrast, 8/30 and 59/60. CCM-LS recovered the full graph for every main case in this pilot. [Main result](../figures/02_check_causal_pipeline/07_shape_recovery.png) · [Counts by pair and run](figure_notes/02_check_causal_pipeline/all_pair_outcome_counts.csv)

## Sensitivity to jitter placement

Both records receive the J shape. Matching placements pool JA–JA and JB–JB. Different placements pool JA–JB and JB–JA. The table gives exact recoveries out of 60 cases per group, with matching placements listed first in each cell.

| System | PCMCI+ | Liang–Kleeman | Granger | CCM-LS |
|---|---:|---:|---:|---:|
| Linear | 58 vs 46 | 58 vs 57 | 60 vs 60 | 60 vs 60 |
| Nonlinear | 59 vs 51 | 59 vs 58 | 60 vs 60 | 60 vs 60 |
| Independent | 60 vs 60 | 58 vs 53 | 60 vs 60 | 60 vs 60 |

The clearest placement differences appeared for PCMCI+ in the coupled systems. In the linear system, each of the first two runs gave more exact recoveries with matching jitter, while the third recovered all 20 cases under either arrangement. The independent control gave exact PCMCI+ recovery for both placements in all three runs. [Placement comparison](../figures/02_9_check_jitter_overlap/01_window_overlap.png) · [PCMCI+ recovery by run](../figures/02_9_check_jitter_overlap/02_run_variation.png)

## Sensitivity to which record receives jitter

Here only one record receives jitter, while the other receives constant uncertainty. Every system has no physical Y → X link. The table counts false Y → X arrows. In a coupled system a reverse arrow can accompany a retained X → Y arrow.

| System | Method | Local on Y | Local on X |
|---|---|---:|---:|
| Linear | PCMCI+ | 15/60 | 21/60 |
| Linear | Liang–Kleeman | 8/60 | 6/60 |
| Linear | Granger | 28/60 | 0/60 |
| Linear | CCM-LS | 0/60 | 0/60 |
| Nonlinear | PCMCI+ | 13/60 | 9/60 |
| Nonlinear | Liang–Kleeman | 7/60 | 6/60 |
| Nonlinear | Granger | 20/60 | 0/60 |
| Nonlinear | CCM-LS | 0/60 | 0/60 |
| Independent | PCMCI+ | 3/60 | 2/60 |
| Independent | Liang–Kleeman | 7/60 | 2/60 |
| Independent | Granger | 3/60 | 1/60 |
| Independent | CCM-LS | 0/60 | 0/60 |

Granger retained X → Y in every coupled case under either assignment. With jitter in Y it added a false Y → X arrow in 28/60 linear and 20/60 nonlinear cases. Moving jitter to X gave zero reverse arrows in both coupled systems. The linear runs with jitter in Y produced 19, 9 and 0 reverse arrows out of 20 each. Their corresponding exact recoveries were 1, 11 and 20 out of 20. Both record assignment and run influenced the appearance of feedback in this pilot. [False reverse arrows](../figures/02_10_check_jitter_assignment/01_record_assignment.png) · [Direction diagnosis](../figures/02_10_check_jitter_assignment/02_direction_diagnosis.png) · [Granger exact recovery by run](../figures/02_10_check_jitter_assignment/03_run_variation.png)

## Evidence and scope

Pooling A and B gives 60 cases assessed on 30 matched run/draw combinations. These counts describe the tested settings. The run-level figures show whether a pooled contrast occurs consistently across the three simulated runs. The method diagnostics examine the five main pairs and accurate references. They compare scores against the same run under accurate dates, retain the breakdown of CCM decisions before and after the timing screen, and show fixed examples of CCM lag profiles. [Method diagnostics](figure_notes/02_diagnose_causal_evidence/captions.md) · [Figure guide](02_one_step_figures.md)
