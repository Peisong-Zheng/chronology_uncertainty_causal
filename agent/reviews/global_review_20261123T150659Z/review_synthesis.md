# Cross-review synthesis

Post-review editorial assessment, 23 November 2026. This synthesis was not shown to the independent reviewers.

## Review setup

The user requested a strict global scientific critique of the research. The assessment covers the current 02/03 main line and relevant completed sensitivities, with TBK/04 outside the main narrative. No manuscript, final abstract, target journal or final contribution statement was supplied. This is a project-stage assessment, not an editorial decision.

Three reviewers worked in separate contexts from the same immutable source packet and common criteria. Their preassigned emphases were design and generalization, methods and inference, and contribution and applicability. Reports were frozen before comparison. Their unedited reports are [Reviewer 1](reviewer_1_design.md), [Reviewer 2](reviewer_2_methods.md), and [Reviewer 3](reviewer_3_contribution.md). SHA-256 values and packet checks are in [editorial_audit.json](editorial_audit.json). The source packet is retained under `data/archives/global_review_20261123T150659Z/source_packet/`.

The criteria were originality, scientific importance, climate-reader relevance, technical soundness, and nonspecialist clarity. The Nature review skill supplied a review process, not a journal acceptance threshold.

## Overall assessment

The existing results support controlled demonstrations that changing assigned ages can alter inferred directions and compromise adjustment for a measured common driver. The Z-only comparison is particularly strong because the X/Y data and their pairwise evidence remain unchanged. High agreement within one working chronology ensemble can accompany a wrong direct-edge interpretation. These findings do not require TBK or real observations to be scientifically meaningful.

The evidence is less mature as a general performance benchmark or a practical prescription for safe causal analysis. Independent histories and chronology centers are few, chronology packages differ in achieved magnitude, and statistical validity under time warping is not established by computational success or graph recovery. The most important next task is to decide which claims the paper actually needs. Stronger claims require focused confirmation; a bounded counterexample paper primarily requires sharper positioning and interpretation.

No unconditional fatal defect was identified in the narrow controlled-demonstration claim. The inspected arithmetic and source provenance passed the separate audit. This is not certification of every result or a claim that every native test is calibrated.

## Consensus strengths

All three reviewers identify the controlled Z-only contrast, retained unfavorable baselines, separation of unresolved evidence from false arrows, and explicit scientific provenance as strengths. They also agree that the project should not be organized as a method leaderboard or by script numbering. The complete outputs provide a strong basis for explaining the observed failures without selectively rerunning difficult cases.

## Major concerns and their claim-dependent consequences

| Key | Independent support | Concern and evidence | Blocking boundary | Minimal resolution |
|---|---|---|---|---|
| SYN-01 | R1-M1, R2-M3 | Main 02/02_3 uses one history per form. Memory and common-driver branches use three histories; the three-by-three cross does not create nine independent histories. Many cases share uncertain centers and member curves. Strong row and row-scheme differences are present in 03_1. | Blocking for population error rates, stable method rankings, or general type ordering. Not blocking for named conditional examples. | Freeze a few primary contrasts and settings. If generalization is intended, confirm them with new independent histories and independent observed chronology centers, with uncertainty assessed at those units. Choose counts from precision needs. Do not repeat the whole grid automatically. |
| SYN-02 | R1-M2, R3-M3; supported in R2 assessment | C/L/E/J are prescribed packages, not pure shape interventions or calibrated archive classes. In 03_2, realized Z RMS medians are 52.5, 29.9, 22.5 and 6.2 years. Smoothness, independent record clocks and the two-layer working ensemble are additional assumptions. | Blocking for shape-only effects, archive-specific reliability or universal dating tolerances. Not blocking for idealized package comparisons. | Report achieved individual and relative errors and the covariance convention. Restrict the applicability claim. Add matched-error or alternative covariance controls only when required by the chosen claim. |
| SYN-03 | R1-M3, R2-M4, R3-M2 | The experiment establishes that chronology changes the pipeline output. It does not uniquely explain each method's response or establish a universal age-error-to-memory law. Memory changes also alter spectra, driven variance and estimator-to-memory ratios. Baseline exceptions remain. | Blocking for a universal mechanism law or actual climate-mechanism identification. Not blocking for a supported, qualified interpretation of controlled effects. | Separate generating truth, observed decision transition and hypothesized explanation. Develop one falsifiable explanation with a compact derivation or targeted diagnostic if the paper needs it. Otherwise moderate wording. |
| SYN-04 | R1-M4, R3-M1; R2 originality assessment | Dating errors changing causal direction and their relation to relaxation time already occur in close prior work. The final novelty argument is absent. | Blocking for a priority claim about the generic dating-error problem. Contribution positioning is still needed even for a bounded paper. | Compare directly with Smirnov et al. (2017) and relevant ensemble and method-comparison work. Lead with chronology-dependent adjustment and agreement versus correctness. Priority for this narrower contribution remains unverified. |

These are independent convergences, not newly distributed reviewer instructions. Blocking status remains conditional because no final manuscript thesis was supplied.

## Important method concerns raised by one reviewer

**SYN-05, R2-M1. Computational validity is distinct from inferential validity.** Native F tests and saved stable VAR fits do not establish calibration after chronology perturbation. The reviewer verified several saved residual-whiteness failures. The editorial audit subsequently extended this check to all 192 original 03 conditional GC outputs, as documented separately below. This is a concrete reason to bring saved adequacy diagnostics into the scientific discussion. A joint diagnostic failure does not establish that each X/Y directional p value is wrong. If calibrated performance is central, the complete observation, interpolation and decision workflow needs independent null and coupled validation. Automatic order selection, removal of failed diagnostics, or wholesale replacement of GC are not prescribed remedies.

**SYN-06, R2-M2. The CCM result belongs to a composite workflow.** Production uses fixed-library CCM, cut-and-swap references and a separate lag-sign screen. In 02_8, all 240 coupled chronology inputs are significant in both directions before screening. Consequently, much of the apparent directional success and its decline concerns the screen. Its 90% library-sign criterion is not a calibrated causal probability; the 90% chronology-support threshold is a different rule with a different denominator. Name the full workflow, retain the raw and screened evidence, and validate the combined rule independently if making calibrated directional-performance claims. The notebook library investigation does not make the production wrapper a convergence-with-library-size test. This concern is not proof that the surrogate procedure fails in the saved experiments.

**SYN-07, R2-M4. Different statistical targets need distinct interpretations.** A pairwise predictive or reconstructive relationship in a common-driver system can be real as a statistical association while being wrong as an interpretation of a direct physical pathway. Reporting exact X/Y recovery is useful, but a decrease can reflect a missed forward arrow, an extra reverse arrow or unresolved evidence. The existing figures already distinguish these states. The paper should use that distinction rather than add a new scalar that hides it. A method table should state the physical target, native statistical target, lag horizon and reporting rule. Comparing fixed configurations is defensible; attributing all differences to intrinsic algorithm superiority is not.

## Differences in emphasis

Reviewers 1 and 2 place particular weight on independent replication before general performance claims. Reviewer 3 considers the existing evidence sufficient to begin a bounded methods manuscript without new experiments. These views are compatible because they address different claim scopes. Reviewer 2 gives inferential calibration and the composite CCM rule greater weight than the other reports. Those findings remain important single-reviewer concerns and are not relabeled as unanimous consensus.

All reviewers reject adding real data, TBK, more variables or more algorithms merely to make the project look complete. Equal-RMS designs and broader covariance controls are needed only for claims that depend on them. Existing accurate-age exceptions should remain visible rather than be tuned away.

## Separate editorial consistency audit

The audit ran after all three reports were frozen. It read existing data and native diagnostics, used round-trip CSV parsing, and did not regenerate histories, chronologies or causal fits. Machine-readable results are in [editorial_audit.json](editorial_audit.json). The local script is `tmp/global_review_editorial_audit.py`. All 43 packet hashes and corresponding live-source hashes matched, and the three report hashes remained unchanged.

### AUD-01. Counts and metric identities

- **Status** `passed`.
- **Claim pointer** Completed 02, 02_3, 02_8, 03, 03_1 and 03_2 input and directional-row counts; 03_2 exact X/Y recovery and support summaries.
- **Evidence pointer** Each branch's `data/processed/<branch>/member_results.csv`, and 03_2 `xy_case_states.csv` plus `cell_summary.csv`.
- **Check and result** Row counts are respectively 3840, 15360, 3456, 4992, 4992 and 19032, with all saved row statuses `ok` and finite p values within [0,1]. Checked correctness flags against the saved directional and unresolved fields in all 5124 method-specific X/Y state rows, then rebuilt 588 summary cells for 732 cases. Correct-state logic, counts, requested-denominator recovery and usable-denominator support matched exactly. Unresolved and retained-arrow counts were not treated as disjoint categories.
- **Impact and resolution** No arithmetic correction is required for these checked outputs. This check does not validate p-value calibration or create independent replications.
- **Reviewer overlap** R1-M1, R2-M3 and R3-m2 concern interpretation of these units, not incorrect arithmetic.

### AUD-02. Headline quantities and planned duplication

- **Status** `passed`.
- **Claim pointer** 03_2 high-support false direction, unequal achieved errors, unchanged pairwise scores, and 02_8 raw CCM evidence.
- **Evidence pointer** 03_2 `xy_case_states.csv`, `clock_diagnostics.csv`, `paired_score_changes.csv`; 02_8 `member_results.csv`.
- **Check and result** GC R1/A2/C under Common driver only gives nine reverse arrows among ten inputs. Z RMS medians reproduce 52.5/29.9/22.5/6.2 years for C/L/E/J. All 10080 saved score differences equal score minus reference exactly; the 5760 pairwise differences are exactly zero as required by unchanged X/Y. All 240 coupled chronology inputs in 02_8 have both raw CCM directions significant.
- **Impact and resolution** The zero differences are explained controls, not suspicious duplication. The high-support example is a counterexample, not an estimated population frequency. Unequal type magnitude and screen dependence remain substantive interpretation limits.
- **Reviewer overlap** R1-M2, R1-m2, R2-M2, R3-M3 and the reports' stated strengths.

### AUD-03. Saved GC adequacy diagnostics

- **Status** `passed` for verification of the saved values. This is not a passed adequacy test or a confirmed internal numerical error.
- **Claim pointer** R2-M1's concern that correct X/Y recovery can coexist with rejected residual-whiteness diagnostics.
- **Evidence pointer** All 192 `data/processed/03_check_common_driver/native/*_conditional_GC.json.gz` archives.
- **Check and result** At the descriptive 0.05 threshold, joint residual whiteness is rejected in 0/6 original-uniform references and 0/6 irregular-accurate references. It is rejected in 60/60 Z-only, 60/60 X/Y-only and 60/60 all-uncertain cases. All 192 fits are reported stable. Median diagnostic p values for the three perturbed groups are approximately 1.0e-12, 8.8e-32 and 1.4e-52.
- **Impact** This makes model adequacy a concrete scientific issue, while neither identifying the affected target equation nor proving every directional test invalid. These are dependent cases, not 180 independent studies.
- **Resolution test** Present the diagnostic results beside the directional outcomes. Inspect target-specific adequacy where it matters and validate the full decision workflow on independent controls before claiming calibrated risk. Retain all original edges and configurations.
- **Reviewer overlap** R2-M1 only. The exhaustive count is a new post-review audit finding, not reviewer consensus.

### AUD-04. Reproducibility boundary and unassessed claims

- **Status** `passed` for source/report integrity and the selected result reconstructions; `not_assessable` for final-manuscript headlines, calibrated population errors and universal recommendations.
- **Claim pointer** Research-readiness and correctness claims.
- **Evidence pointer** Frozen packet manifest, frozen report hashes and the checks above.
- **Check and result** No mismatch was found in the 43 frozen source/metadata files or three reports. The audit did not rerun causal estimators, repeat the full archive-preservation audit, certify every plotted value, or reproduce empirical error rates over new histories. There is no final manuscript to check for a stronger claim.
- **Impact and resolution** The bounded review should not be presented as exhaustive certification. Existing checked headline quantities reproduce; new confirmatory experiments are recommendations, not completed work.
- **Reviewer overlap** All three reports state these assessment limits.

## Minor revision checklist

- Give histories, observed chronology centers, members and inherited inputs in one study map. R1-m1.
- Keep exact retained/usable/requested counts beside q. Ten members give coarse support; increasing them addresses conditional Monte Carlo precision, not independent replication. R1-m2 and R2-m2.
- Define lagwise score reductions and multiplicity families. The largest PCMCI statistic, smallest adjusted p value and final graph orientation need not identify the same lag. R2-m1 and R2-m2.
- Keep old L=1119 coupling/sampling branches distinct from the L=300 main chronology work. Use internally matched conclusions unless a matched cross-branch comparison is newly undertaken. R2-m3 and R3-m1.
- Use one outcome vocabulary. Constant SD is not a constant age shift; exact recovery is not forward detection; unresolved is not absent; reconstruction skill is not physical effect size. R3-m2.

## Recommended order of improvement

1. State two or three main claims and their inferential units. A promising focus is how timing uncertainty affects directional resolution and exclusion of a spurious direct pathway, and why within-ensemble agreement does not establish correctness.
2. Use existing outputs to link each claim to accurate-age baselines, complete decision states, achieved relative error and method diagnostics. Make the CCM composite rule explicit. Develop the contribution against close prior work.
3. If general performance guidance is intended, freeze a small confirmation design and generate new independent histories and chronology centers. Validate the complete rules, rather than only their computational execution. Allocate additional chronology members according to the precision needed for the selected within-center claims.
4. Add only the controls that discriminate the intended explanation. Equal achieved error is needed for an envelope-shape claim. A targeted error-versus-memory contrast is needed for a scale-law claim. These are separate questions and do not require a new full factorial study.
5. Organize the paper around the selected claims. Keep full matrices and engineering validation as supporting evidence, with 04 outside the main argument unless a distinct future question warrants it.

## Risk and unsupported claims

The current evidence does not establish universal method rankings, a calibrated probability of causal correctness from q, safe age-error thresholds for real archives, pure envelope-shape effects, or a discovered physical climate mechanism. The joint GC diagnostics do not prove each individual p value wrong. The audit does not prove that the CCM surrogate null is anti-conservative here. Novelty priority for the precise common-driver chronology question remains unverified.

The closest verified precedent for the generic directionality and relaxation-time question is [Smirnov et al. (2017)](https://doi.org/10.1209/0295-5075/117/10004). The reference [PCMCI+ study](https://proceedings.mlr.press/v124/runge20a.html) addresses strong autocorrelation under its assumptions; the paper should not claim that memory alone invalidates PCMCI+. [geoChronR](https://gchron.copernicus.org/articles/3/149/2021/) provides relevant context for age-ensemble propagation, while its existence does not calibrate the working ensembles used here.
