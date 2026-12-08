# Reading the single-stage bivariate figures

For an overview, follow one simulated X/Y pair through [the experiment workflow (Figure 08)](../figures/02_check_causal_pipeline/08_experiment_workflow.pdf). Figure 00 gives the equations and the arrows the methods should recover. Figure 01 shows where dates can shift, Figure 03 checks that the shifts have comparable overall size, and Figure 07 counts how often each method recovers the known relationship. Two independent scripts then change either the placement of jitter or the record to which jitter is assigned.

The **shape of uncertainty** describes how the size of the possible age error varies along the record. C is constant, L rises linearly with age, E rises exponentially and J is localized in three windows. JA and JB place those windows at different ages. Read an X/Y shape pair from left to right. For example, C–JA gives X constant uncertainty and gives Y jitter at placement A. Dates shift independently in X and Y even when they share a shape and placement.

## Main comparison

| Figure | What to look for |
|---|---|
| [00 · Model equations and responses](../figures/02_check_causal_pipeline/00_model_truth.pdf) | Read each column from top to bottom. The diagram shows the prescribed link, and the curve shows the equilibrium mean of Y as the held value of X changes. The response increases along a straight line in (a), levels off in (b) and stays at zero in the independent control (c). |
| [01 · Four shapes of uncertainty](../figures/02_check_causal_pipeline/01_where_dating_error_falls.pdf) | Each curve gives the local standard deviation of the proposed date shifts. The localized shape allows larger shifts inside its windows and keeps dates accurate outside them. JA and JB are two placements of this one shape. |
| [02 · X/Y shape pairs across the bivariate experiments](../figures/02_check_causal_pipeline/02_which_records_are_paired.pdf) | Read across the row for X to find the shape assigned to Y. The experiments cover 11 distinct perturbed pairs. Main 02 and the magnitude study (02_3) use the five matching pairs on the diagonal. The jitter-placement test (02_9) uses all four JA/JB combinations, including the two matching placements on that diagonal. The assignment test (02_10) pairs C with JA or JB in either order. All four experiments share the accurate-date reference. The diagnostics script reads the main pairs. |
| [03 · Age error within one record](../figures/02_check_causal_pipeline/03_are_shapes_matched.pdf) | Each point pools the differences between assigned and true ages across the experimental draws. All five settings reach 19.65–20.02 years RMS, close to the 20-year target. |
| [04 · Individual date shifts](../figures/02_check_causal_pipeline/04_direct_age_offsets.pdf) | Follow one colored curve. Above zero, samples were assigned ages older than their true ages. The other curves show how different draws shift those same samples in run 1. |
| [05 · Effect on the observed signals](../figures/02_check_causal_pipeline/05_what_redating_does_to_a_record.pdf) | Compare the black true X or Y record with its ten lighter versions under CC. Each original observation moves horizontally to its assigned age. These are the records before interpolation onto the common analysis grid. |
| [06 · Age disagreement between X and Y](../figures/02_check_causal_pipeline/06_how_far_records_drift_apart.pdf) | Panel (a) measures the RMS gap between the dates assigned to X and Y samples from the same year. All five pairs give 27.35–28.75 years, close to the 28.3 years expected for independent errors of 20 years RMS per record. Panel (b) gives the percentage of the 29–1 kyr interval during which the absolute gap exceeds 20 years, the true delay in the coupled systems, averaged over 30 paired chronology draws. C/C exceeds that delay across 49.0% of the interval on average. With jitter confined to three intervals, the share falls to 16.6% for JA/JA and 16.2% for JB/JB. |
| [07 · Recovery of the known relationship](../figures/02_check_causal_pipeline/07_shape_recovery.pdf) | Each cell counts exact recoveries divided by requested cases. The coupled systems require X → Y alone. The independent system requires neither arrow. Any unresolved link or failed fit prevents exact recovery. Compare rows within a method at the same overall age error. |
| [08 · Experiment workflow](../figures/02_check_causal_pipeline/08_experiment_workflow.pdf) | Follow a single run. Keep its simulated X and Y values fixed. For each of five matching shape pairs, draw ten possible chronologies for X and ten independently for Y, and pair them by draw number. Each run of each system contributes one accurately dated input and fifty re-dated inputs to each method. Corresponding runs of the three systems use the same date draws. |
| [09 · How three simulation runs arise](../figures/02_check_causal_pipeline/09_how_three_simulation_runs_are_generated.pdf) | Compare the same age interval in three runs of the linear system. Each new seed draws a different sequence of innovations for X and Y. The equations turn those innovations into different climate records, all with the same true X → Y link and accurate dates. |
| [10 · How ten paired chronologies arise](../figures/02_check_causal_pipeline/10_how_ten_chronology_draws_are_generated.pdf) | Stay in run 1 of the linear system. Under the L/L shape pair the scale of age error increases toward the old end. X and Y draw separate smooth age errors. The first accepted X curve pairs with the first accepted Y curve, and so on. Only sample ages change. |

Figure 03 counts three independent runs of each system, two records and ten draws per record. Matching runs of the three systems use the same assigned dates, so each row counts 60 distinct single-record chronologies. Figure 07 has three accurate references per system, 30 draws each for CC, LL and EE, and 60 for localized uncertainty when JAJA and JBJB are pooled. Those 60 cases use the same three runs. [Achieved age errors](figure_notes/02_check_causal_pipeline/chronology_magnitude_summary.csv) · [Pairwise timing calculations](figure_notes/02_check_causal_pipeline/pair_mismatch_summary.csv) · [Main captions](figure_notes/02_check_causal_pipeline/captions.md)

In Figure 09, index a simulation run by $r$ and a 20-year time step by $t$. The linear system uses

$$
X_t^{(r)}=a_xX_{t-1}^{(r)}+u_t^{(r)},\qquad
Y_t^{(r)}=a_yY_{t-1}^{(r)}+c X_{t-1}^{(r)}/S_x+v_t^{(r)}.
$$

The innovations $u$ and $v$ are independent Gaussian draws with fixed standard deviations 0.888 and 0.710. Each run takes a new sequence of draws. The same run number across system forms uses the same sequences, so the coupling rule can be compared with the background fluctuations held fixed. In Figure 10 the simulated values from run 1 are already fixed. For record $R$ and chronology draw $j$, the assigned age of sample $i$ is $A_i+\sigma_L(A_i)Z_{R,j}(A_i)$. Here $A_i$ is its true age, $\sigma_L$ is the local age-error scale and $Z$ is a smooth random curve drawn independently for X and Y. A and the scale use the same time units. A candidate curve is kept when it preserves sample order and covers the analysis interval. [Process equations and parameter derivations](../SYSTEM_DESIGN.md)

## Sensitivity 1. Placement of jitter in X and Y

| Figure | What to look for |
|---|---|
| [00 · Placement design](../figures/02_9_check_jitter_overlap/00_jitter_placements.pdf) | Compare three uncertain intervals at the same ages in both records (JA–JA and JB–JB) with three intervals at different ages (JA–JB and JB–JA). Both records are accurately dated over 70% of the span in the first comparison group and 40% in the second. |
| [01 · Exact recovery](../figures/02_9_check_jitter_overlap/01_window_overlap.pdf) | Compare the two bars for each method. The denominator is 60 cases per group and system. A taller recovery rate means the method more often returned the entire known relationship. |
| [02 · PCMCI+ recovery by run](../figures/02_9_check_jitter_overlap/02_run_variation.pdf) | Each line traces one independent run from differently placed jitter to matching jitter. Its endpoints divide exact recoveries by 20 draws each, combining two placements. |

This experiment contains the original Figure 07 comparison and the corresponding part of original Figure 10. Its two groups use jitter on both records. [Placement captions](figure_notes/02_9_check_jitter_overlap/captions.md) · [Placement counts by run and pair](figure_notes/02_9_check_jitter_overlap/all_pair_outcome_counts.csv)

## Sensitivity 2. Assigning jitter to X or Y

| Figure | What to look for |
|---|---|
| [00 · Assignment design](../figures/02_10_check_jitter_assignment/00_record_assignment_design.pdf) | Compare constant uncertainty on X and jitter on Y (C–JA and C–JB) with jitter on X and constant uncertainty on Y (JA–C and JB–C). Both records have uncertain dates in every comparison. |
| [01 · False reverse arrows](../figures/02_10_check_jitter_assignment/01_record_assignment.pdf) | Y never drives X in any of the three systems. Each bar counts how often the method nevertheless reports Y → X. |
| [02 · Individual arrows and unresolved links](../figures/02_10_check_jitter_assignment/02_direction_diagnosis.pdf) | Read across one row. A method can retain the true X → Y arrow and add a false reverse arrow in the same case. Unresolved evidence can also coexist with an arrow. |
| [03 · Granger recovery by run](../figures/02_10_check_jitter_assignment/03_run_variation.pdf) | The endpoint here is exact recovery of the full relationship. Follow each run as jitter moves from Y to X while the other record receives constant uncertainty. |

These figures preserve the original Figures 08 and 09 and the Granger portion of original Figure 10. [Assignment captions](figure_notes/02_10_check_jitter_assignment/captions.md) · [Assignment counts by run and pair](figure_notes/02_10_check_jitter_assignment/all_pair_outcome_counts.csv)

## Diagnostics for the main comparison

| Figure | What to look for |
|---|---|
| [00 · PCMCI+ recovery under constant uncertainty and jitter, by simulation run](../figures/02_diagnose_causal_evidence/00_pcmciplus_recovery_by_run_constant_vs_jitter.pdf) | Each line follows one set of simulated X and Y signals through CC and the pooled JA/JA and JB/JB placements. Each endpoint pools different dates for those fixed signals. Main Figure 09 shows the three simulations; main Figure 10 illustrates draws within one simulation. |
| [01 · How re-dating changes the score for each arrow](../figures/02_diagnose_causal_evidence/01_directional_scores_redated_minus_accurate.pdf) | A wrong final graph can coincide with weaker evidence for a true arrow, stronger evidence for the reverse arrow, or both. Look for which score moves, and in which direction, relative to accurate dates in the same run. Dots show medians and bars the middle half of paired changes. Each method has its own units. |
| [02 · Which CCM detections survive the lag check](../figures/02_diagnose_causal_evidence/02_ccm_detections_before_and_after_lag_check.pdf) | Follow a dating condition and a tested direction through both stages. A raw detection can pass, fail or remain unresolved in the lag check. The re-dated group pools CC, LL, EE, JAJA and JBJB. |
| [03 · CCM reconstruction skill across time shifts](../figures/02_diagnose_causal_evidence/03_ccm_reconstruction_skill_across_time_shifts.pdf) | Choose a system column and compare the two tested directions in each row. From top to bottom the same run uses accurate dates, C/C, JA/JA and JB/JB. The last three rows use draw 1. Blue solid lines test X → Y and orange dashed lines test Y → X. Each symbol marks the peak of its mean curve. Negative shifts reconstruct an earlier value of the proposed cause. Diagnostic Figure 02 shows the outcome of the CCM lag screen. |

The original Figure 10 showed three existing comparisons run by run. Each part now accompanies the comparison it describes. The original Figure 11 examined the methods’ scores on those same inputs. Neither introduces another experimental treatment. Diagnostic Figures 02 and 03 now use only main-study inputs. [Diagnostic captions](figure_notes/02_diagnose_causal_evidence/captions.md) · [Single-stage results](02_one_step_results.md)

## Error magnitude in 02_3

This separate figure sequence tracks the five matching X/Y shape pairs from accurate dates through targets of 10, 20, 40 and 80 years RMS per record. Figures 00–03 show the four sets of uncertainty envelopes, the measured age errors, individual chronology draws and availability of the causal fits. Figures 04–06 are produced when all four methods have been accounted for across all requested inputs. [Magnitude figure captions](figure_notes/02_3_check_uncertainty_escalation/captions.md) · [Magnitude design and run guide](02_3_one_step_magnitude.md)
