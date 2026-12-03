# Research design: speaker notes

Supervisory discussion: 4 December 2026. Design only; no causal-performance results.

## 01 Chronology uncertainty and causal inference

The project asks how uncertainty in the timing of climate records can change the relationship inferred between them. We use systems with known generating equations so that the inferred relationship can be compared with a stated truth. This presentation contains the design, its controls and the project architecture. It intentionally omits numerical performance results. The suggested main route is slides 1–21, with technical details in slides 22–25.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [SYSTEM_DESIGN.md](../SYSTEM_DESIGN.md)

## 02 Where chronology enters the inference

A chronology perturbation changes horizontal positions, not the sampled physical values. A method that requires a common regular grid then receives a resampled version of the two perturbed records. Interpolation is therefore part of the tested analysis chain. The active main study removes the earlier preliminary thinning step. It retains native observations every 20 years and does not add measurement noise. Process noise remains in the generating equations.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [AGENTS.md](../AGENTS.md)

## 03 The project at a glance

Read the map around the central question. The main design controls the generating system and changes only the dating scheme. The four methods receive the same inputs and retain their own evidence definitions. Existing sampling, memory and common-driver branches address different threats to interpretation. Their old settings are preserved, and they have not been silently merged with the new matched-RMS design. Click a branch to open its explanation, or use Full map for the expanded project map.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [ARCHIVE_INDEX.md](../ARCHIVE_INDEX.md)

## 04 The questions and the comparisons that test them

Here shape means the distribution of uncertainty intensity through record age. These three questions are related but use distinct controls. The overlap comparison reuses each record-specific J age package. The assignment comparison exchanges constant and localized uncertainty while keeping the physical X-to-Y direction fixed. Because X and Y differ in memory and signal composition, the assignment experiment concerns these asymmetric systems rather than a universal importance of driver dating.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)

## 05 Known truth: two records and three systems

The generating equations define a cross-variable truth of X-to-Y only in both coupled systems and no cross-variable links in the independent control. Both records retain autoregressive self-memory. The nonlinear transformation is a centered, variance-normalized monotonic tanh function under the theoretical Gaussian driver distribution. It is one specified nonlinearity, not a benchmark spanning arbitrary nonlinear processes. The normalization and full equations are in the backup section.

Sources:

- [SYSTEM_DESIGN.md](../SYSTEM_DESIGN.md)
- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)

## 06 Interaction delay, memory and observation support

The process delay is one 20-year step. Intrinsic memories are e-folding decay times of 500 and 200 years, giving autoregressive coefficients exp(-20/T). A long memory is not an additional propagation delay. Driven Y also inherits persistence from X. The retained record spans 30 kyr and the common analysis interval spans 28 kyr. One-kyr margins allow chronology deformation, but every accepted member must actually cover the analysis grid. BP age decreases as physical time advances.

Sources:

- [SYSTEM_DESIGN.md](../SYSTEM_DESIGN.md)
- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)

## 07 Error shape describes where uncertainty is concentrated

These curves reproduce the saved normalized envelope shapes from the active design. They show design geometry, not estimated errors or causal outcomes. Each envelope has unit time-weighted mean square over the 29–1 kyr interval. Amplitude calibration then sets the total member-error RMS. J has three compact 2.8-kyr windows with zero background outside them. Its A and B placements have disjoint nonzero supports. A and B name envelope locations, not shared random error curves. L and E use the original 0–30 kyr domain, and E has curvature two.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [data/processed/02_check_causal_pipeline/matched_shapes/shape_envelopes.csv](../data/processed/02_check_causal_pipeline/matched_shapes/shape_envelopes.csv)

## 08 A chronology ensemble has two uncertainty layers

There are two distinct sources of uncertainty. First the simulator creates an uncertain observed chronology around the known true ages. It then generates members around that observed chronology. Members therefore do not secretly use the truth as their center. Center and member errors have temporally correlated Gaussian proposals. X/Y streams are independent. In the active matched-shape design, observed centers are retained, including raw order violations, rather than selected until a favorable center appears. Whole members must be ordered and cover the fixed analysis grid. Exhausted generation is an explicit failure. Ages are never repaired by sorting or clipping.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [toolbox/shape_chronology.py](../toolbox/shape_chronology.py)

## 09 Comparable magnitude means total error after acceptance

The population target is the square root of the expected time-integrated squared age error divided by the 28-kyr analysis duration. It includes both the uncertain-center and member layers and does not remove mean offsets. It is not the mean of individual curve RMS values, a maximum age error or a pointwise confidence bound. The initial per-layer scale is R/sqrt(2). Calibration precedes causal fitting, with a 1% fitting tolerance and an independent 5% validation tolerance. A/B share one amplitude and receive separate validation checks. These tolerances are numerical design criteria. No calibration result is shown here.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)

## 10 Eleven ordered pairings cover the planned questions

Rows identify the X envelope and columns identify the Y envelope. Five diagonal pairs support the shape comparison, two crossed J pairs complete the A/B overlap contrast, and four C/J pairs test assignment. A–A and B–B serve both the shape and overlap questions without creating duplicate inputs. C–A differs from A–C. The active design deliberately omits combinations such as C–L because the selected contrasts target the accepted questions. There is one accurate-age reference for each system/history, since zero-error interpolation exactly recovers the native cropped data.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)

## 11 Overlap of reliable intervals: a paired A/B control

J has three windows whose total defined width is 30% of the analysis interval. Aligned placement leaves 70% outside both uncertain supports, while separated placement leaves 40%. These are designed geometric fractions, not estimated reliability probabilities. The smooth bell amplitude inside a support is not rectangular, even though the schematic support bars are. Both A–A and B–B contribute to the aligned average, and both A–B and B–A contribute to the separated average. The counterbalanced contrast reduces dependence on one favored set of windows. Use the same contrast for each outcome or native-score quantity, with its meaning and denominator stated.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)

## 12 Assignment of uncertainty to the driver and response

The physical equations do not reverse. We change which record receives diffuse constant uncertainty and which receives a localized J envelope. Two J placements enter each side of the comparison. Chronology packages are reused across the relevant combinations. This can reveal asymmetric sensitivity of the inferred relationship to dating X versus Y, but it does not separate causal role from all other X/Y differences. Their memories and signal compositions intentionally remain those of the fixed generating system.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [SYSTEM_DESIGN.md](../SYSTEM_DESIGN.md)

## 13 Magnitude repeats the same scientific contrasts

The active escalation design uses total member-error RMS targets of 10, 20, 40 and 80 years. It changes amplitudes, not the count of J windows. Accepted candidates may differ between levels because order rejection can differ. The main-level and accurate-reference cases are imported exactly after input and configuration checks. The total is 3 histories × 3 forms × 11 pairings × 10 members × 4 levels plus 9 accurate references = 3969. As checked for this presentation, only the 999 source cases have been fitted. The remaining 2970 inputs are prepared, not completed causal experiments.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [data/processed/02_3_check_uncertainty_escalation/matched_shapes/run_status.json](../data/processed/02_3_check_uncertainty_escalation/matched_shapes/run_status.json)

## 14 What is an independent repetition?

A process realization means one generated value history. A chronology package means an uncertain observed center and its ten accepted members for one record, shape and level. The main pilot pairs these into three independent blocks. Within a block, common innovation draws support comparisons among system forms and the same age packages are reused across relevant shapes and pair assignments. This improves paired comparisons but creates dependencies that must remain explicit. Increasing members stabilizes within-center summaries; it does not replace independent histories or observed centers.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [AGENTS.md](../AGENTS.md)

## 15 Four methods examine different aspects of the same records

PCMCI+ uses Tigramite with Gaussian-process regression and distance correlation, abbreviated GPDC. LKIF is Liang–Kleeman information flow using the corrected native package. GC uses the existing statsmodels fixed-order regression and directional SSR-F test. CCM is convergent cross mapping from PyEDM. CCM-LS names the complete significance-plus-lag-screen workflow used here. The software and settings remain fixed across chronology conditions. This comparison does not force their different evidence quantities or unresolved categories into a common physical strength scale.

Sources:

- [AGENTS.md](../AGENTS.md)
- [toolbox/causal.py](../toolbox/causal.py)

## 16 The outputs distinguish different changes in inference

Exact graph recovery requires the known directions and no unresolved or unavailable evidence. Component arrow and unresolved proportions can overlap, so they must not be summed into an exclusive partition unless a separately defined complete-state table is used. Recovery and component fractions retain requested denominators. Within-center support q uses members with usable decisions in both directions and retains the usable count. The 0.9 reporting threshold is not a calibrated probability. Native-score differences use each history/form’s own accurate reference. Retain unsuccessful or unfavorable evidence instead of rerunning it selectively.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [AGENTS.md](../AGENTS.md)

## 17 Existing sensitivities test alternative explanations

The completed sampling branch uses accurate ages, one history per form, regular intervals of 20/40/80/160 years, and irregular interval CVs of 0.25/0.75 at a fixed mean of 80 years. It crosses A/B sampling masks and relocates the same long intervals to older or younger ends, for 492 inputs. Sampling-mask A/B labels are unrelated to the J-envelope A/B labels. The memory branch has four memory combinations, three forms, three histories, two accurate references and ten shared historical C-C members, for 432 inputs. Its existing chronology package is not the new matched-RMS design. The coupling branch compares K=1/2/4 on accurate uniform linear/nonlinear records, with three paired histories. Its purpose is native-score sensitivity, not a chronology sweep.

Sources:

- [agent/02_4_sampling_sensitivity_plan.md](../agent/02_4_sampling_sensitivity_plan.md)
- [agent/02_8_memory_sensitivity_plan.md](../agent/02_8_memory_sensitivity_plan.md)
- [agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_1_check_coupling_strength.py](../agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_1_check_coupling_strength.py)

## 18 Common driving separates association from direct influence

In the first three-variable system Z drives X and Y, but X has no direct effect on Y. The second adds the direct X-to-Y term. These are different generating systems, not labels H0 and H1 for one statistical test. Both retain independent innovations, fixed memory and one-step direct delays. The original design has three histories and ten members per uncertain assignment, plus two accurate references for each history/system. PCMCI+, LKIF and GC receive pairwise and three-variable analyses. CCM remains pairwise. The research scope concerns the X–Y relation, not recovery of the full common-driver network. This branch retains the old chronology and mild sampling settings.

Sources:

- [agent/03_common_driver_plan.md](../agent/03_common_driver_plan.md)

## 19 Histories and dating schemes are distinct experimental factors

Each Z scheme contains one uncertain observed center and its ten accepted members. Reassigning that entire scheme to the three existing simulated histories separates row-associated and column-associated patterns descriptively. It does not create nine independent histories or a formal variance decomposition. Both structures are retained. Experiment 03_1 contains 180 crossed uncertain inputs plus 12 accurate references, with diagonal evidence imported from 03. Experiment 03_2 repeats the crossing under C/L/E/J and contains 720 uncertain inputs plus 12 references. C/L/E have 40-year old-end peak proposal SDs, whereas J has five 10-year peaks. Therefore these older type comparisons do not isolate shape at equal overall RMS.

Sources:

- [agent/03_1_process_chronology_cross_plan.md](../agent/03_1_process_chronology_cross_plan.md)
- [agent/03_2_driver_error_models_plan.md](../agent/03_2_driver_error_models_plan.md)

## 20 The physical-model branch is preserved separately

TBK is an existing four-box physical model with an externally prescribed circulation evolution, transport, diffusion, restoring and intrinsic process noise. The connecting lines in this schematic indicate box ordering only; they are not a complete causal graph or a unique endpoint truth. The actual physical model contains reciprocal dependencies, including global restoring, and two hidden interior states in the endpoint analysis. Experiment 04_0 inspects records and chronology construction. Experiment 04 uses three histories and ten members at four nonzero C-C levels, for 123 inputs. Experiment 04_1 holds ages accurate and compares baseline, tenfold noise, hundredfold noise and a model-assisted random-response series, plus a separate ParCorr diagnostic. The user archived this branch. It is not included in the current bivariate main line and no result is shown here.

Sources:

- [agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_tbk_chronology_plan.md](../agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_tbk_chronology_plan.md)
- [agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_1_tbk_excitation_plan.md](../agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_1_tbk_excitation_plan.md)
- [agent/archives/04_tbk_20261123T1706395006455Z/README.md](../agent/archives/04_tbk_20261123T1706395006455Z/README.md)

## 21 Research structure for the supervisory discussion

The proposed structure keeps scientific questions ahead of the script inventory. The active bivariate pilot is complete and the multi-magnitude inputs are prepared. Sampling, memory and three-variable redesigns remain future decisions, and the TBK branch is archived. The intended contribution is a controlled explanation of setting-specific behavior and directional guidance, not a universal ranking of causal methods or a safe age-error threshold for real archives. The discussion can settle the central contrast, the mechanism to test, the scale of independent replication, and which older controls are needed for that claim. No new experiment is launched by this presentation.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [AGENTS.md](../AGENTS.md)
- [ARCHIVE_INDEX.md](../ARCHIVE_INDEX.md)

## 22 Generating equations and parameter controls (backup)

The equations use physical forward-time indices. Native step and direct delay are 20 years. The nonlinear transform is odd and the theoretical driver is symmetric, so its theoretical mean is zero. The denominator gives unit theoretical variance for the transformed driver. The constants Sx and Sy set background variability and are inherited scale choices, not current autoregressive coefficients. The latter derive from the specified memories. Warm-up is 125 steps before the retained main records. Fixing K and unforced background SD does not force the total variance of driven Y to remain the same under a different memory or transformation.

Sources:

- [SYSTEM_DESIGN.md](../SYSTEM_DESIGN.md)
- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)

## 23 Native settings and the CCM-LS decision chain (backup)

For X-to-Y, CCM reconstructs X from Y’s embedded manifold. The original Tp=0 score uses ten random libraries and the original swap-null test. Each of the 100 lag-scan draws uses the same library seed across shifts and common anchors, with no replacement within a library. These draws describe library variability, not independent histories or ordinary bootstrap resampling with replacement. Negative interior stable peaks are temporally compatible; positive stable peaks reject an originally significant arrow; zero, boundary, tied or unstable peaks are unresolved. The screen cannot upgrade a raw nonsignificant arrow. The 90% rule is an engineering criterion. Exact neighbor reuse changes computation, not these settings. GPDCtorch remains a tested candidate rather than the production backend.

Sources:

- [AGENTS.md](../AGENTS.md)
- [toolbox/causal.py](../toolbox/causal.py)

## 24 Experiment inventory: bivariate designs and controls (backup)

The main and magnitude scripts at the project root are the rebuilt matched-RMS study. The earlier 02/02_3 used all sixteen ordered C/L/E/J type pairings, old per-layer peak-SD levels, variable J peak counts, and mild preliminary irregular sampling. Those levels are not interchangeable with the current total-RMS levels. Earlier root sensitivity scripts are in the readable source archive, with numerical outputs preserved. The archived sampling plan includes an earlier L=0.8 configuration, while later production snapshots use L=300. Use each saved run’s parameter file rather than silently harmonizing historical metadata. This inventory explains purpose, not performance.

Sources:

- [agent/02_shape_study_plan.md](../agent/02_shape_study_plan.md)
- [ARCHIVE_INDEX.md](../ARCHIVE_INDEX.md)
- [agent/02_4_sampling_sensitivity_plan.md](../agent/02_4_sampling_sensitivity_plan.md)
- [agent/02_8_memory_sensitivity_plan.md](../agent/02_8_memory_sensitivity_plan.md)
- [agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/01_inspect_simulated_records.ipynb](../agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/01_inspect_simulated_records.ipynb)
- [agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_1_check_coupling_strength.py](../agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_1_check_coupling_strength.py)

## 25 Experiment inventory: network and implementation branches (backup)

The three common-driver inventories include reused references and reused native evidence, so their counts should not be added as independent experiments. TBK counts and settings are described in its archived plans. The method notebooks address implementation or parameter interpretation. The current production CCM library length is 300, a later selected setting distinct from the three library sizes in the historical 02_6 diagnostic. The existing GPU comparison does not authorize replacing production CPU GPDC. Workers, caches and neighbor reuse improve computational cost only when the complete same-input numerical evidence is preserved.

Sources:

- [agent/03_1_process_chronology_cross_plan.md](../agent/03_1_process_chronology_cross_plan.md)
- [agent/03_2_driver_error_models_plan.md](../agent/03_2_driver_error_models_plan.md)
- [agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_tbk_chronology_plan.md](../agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_tbk_chronology_plan.md)
- [agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_1_tbk_excitation_plan.md](../agent/archives/04_tbk_20261123T1706395006455Z/files/agent/04_1_tbk_excitation_plan.md)
- [agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_2_inspect_ccm_lags.ipynb](../agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_2_inspect_ccm_lags.ipynb)
- [agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_5_compare_gpdc_backends.ipynb](../agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_5_compare_gpdc_backends.ipynb)
- [agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_6_check_ccm_library_length.ipynb](../agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_6_check_ccm_library_length.ipynb)
- [agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_7_check_ccm_neighbor_reuse.ipynb](../agent/archives/pre_shape_rebuild_20261123T183428057823Z/source/02_7_check_ccm_neighbor_reuse.ipynb)

