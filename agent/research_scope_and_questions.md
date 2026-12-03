# Research scope and concrete questions

Revised 23 November 2026 after the user's decision to make magnitude-matched error shape a main research question.

Implementation update: the user accepted removal of preliminary irregular
sampling, the paired J-placement design, and inclusion of C-J/J-C assignment
effects. The authorized implementation now has 11 conditions, shared across
four matched-magnitude levels. The authoritative specification and figure
hierarchy are in [02_shape_study_plan.md](02_shape_study_plan.md). The full
pre-change project and 13 retired root entry points are indexed in
[ARCHIVE_INDEX.md](../ARCHIVE_INDEX.md). The proposals below retain the design
reasoning; statements that the seven-condition set or sampling simplification
await acceptance describe the preceding discussion, not the current status.

## Accepted scope

**Scientific questions determine the experiments; the existing code and pilot results do not determine which questions deserve study.** The user rejected the earlier recommendation to retain unequal-magnitude error packages as the main comparison and restrict matched-magnitude shape comparisons to a small supplement. Error shape at comparable overall magnitude is now an accepted main-study axis. Redefining the levels, including a new main level 2, is appropriate if it serves that question. The ten-member runs were exploratory and were deliberately inexpensive enough to permit redesign.

The intended product remains an explanation of how specified causal workflows behave in controlled settings, with directional guidance. Universal algorithm rankings, population-wide causal error rates, archive-specific reliability and safe chronology thresholds are not goals. Independent histories and observed chronology centers check whether a pattern repeats within the selected systems. An ensemble measures within-record support, not a probability of causal correctness.

The user accepted the saved GC target-equation residual inspection and the CCM-LS reporting name. The residual inspection is now complete; see below. The proposed mistimed-Z coefficient/mechanism decomposition is explicitly deferred. No new chronology generation or causal fits are started by this design revision. Numerical magnitude targets, J geometry and formal replication counts still require design choices.

TBK/04 is archived at the user's request: [archive index](archives/04_tbk_20261123T1706395006455Z/README.md). Existing 02/03 sources and scientific results remain evidence for their original settings, not results for the proposed matched-magnitude design. The preceding scope document and project handoff were preserved in `data/archives/scope_before_shape_redesign_20261123T175414982557Z/`.

## Current bivariate design discussion

The user accepted the preceding restructuring principles and asked to concentrate the next rounds on the **bivariate main comparison and its uncertainty levels**. Redesign of the separate sensitivity studies and all three-variable studies is deferred. Their existing results remain preserved. In discussion, use the short term **shape** for the age-dependent uncertainty intensity. No estimator, chronology generator or numerical result has been changed in this discussion.

### Sampling recommendation

Remove the preliminary mild irregular sampling from the new main design. Keep all native 20-year observations of X and Y on the same true-time grid, preserving the full 30-kyr support and the fixed 29-1 kyr analysis window. Perturb their age labels independently, retain the existing two-layer center/member concept, and interpolate each accepted chronology onto the common analysis grid. The age perturbation itself generally makes the working time coordinates irregular; this subsequent interpolation is still part of the analyzed workflow.

This isolates shape comparisons from an additional thinning/asynchronous-sampling operation. At zero error, the chronology/resampling route must reproduce the cropped native input; the two historical accurate-age baseline categories then become one scientific reference. The error-correlation convention must retain the intended physical time scale rather than inadvertently shortening it with a changed observation count. New chronologies are needed; old irregular inputs are not interchangeable with the new design.

Experiment 02_4 already completed 492 accurate-age sampling controls: density, irregularity, asynchronous masks and age-dependent density. It can remain a separate sensitivity branch. It does **not** establish that sampling has no interaction with chronology shape, because it contains no chronology-error sweep. Such an interaction check, if eventually needed for the paper's claims, belongs to the deferred sensitivity work.

### Compact pairing recommendation

All 16 ordered C/L/E/J combinations are not necessary to answer the two current questions. A proposed primary set has seven envelope-position conditions at each nonzero magnitude:

| Conditions | Number | Purpose |
|---|---:|---|
| C-C, L-L, E-E | 3 | Distributed and age-concentrated shapes with matched per-record overall error. |
| J_A-J_A, J_B-J_B | 2 | Localized shapes with aligned uncertainty windows; both window placements are represented. |
| J_A-J_B, J_B-J_A | 2 | The same localized shapes with separated windows; both assignments are represented. |

A and B are **placements of the J uncertainty envelope**, not sampling masks or shared chronology realizations. Their peak count, widths, height profile and integrated magnitude are identical, with positions chosen before inspecting causal outcomes and with comparable boundary treatment. Within a block, prepare X_A, X_B, Y_A and Y_B chronology packages, independently across records, and reuse each package wherever it appears in the four cells. Thus aligned and separated comparisons contain the same marginal X and Y packages. A single AA-versus-AB contrast would confound overlap with moving Y's uncertain windows to another part of a particular simulated history.

Compare C-C, L-L, E-E and the aligned-J conditions for the first question. Compare the paired averages of AA/BB versus AB/BA for the second question, retaining the underlying cells, failed/unresolved states and history-level pairing. Actual inter-record errors still need diagnostics; balanced marginal packages do not force identical realized relative errors. This is a controlled overlap contrast for the chosen J geometry, not a general theorem about every possible overlap pattern.

Use this same primary set at the proposed main level 2 and at the other magnitude levels. If there are four nonzero levels, this means 28 envelope-position-by-level settings before process forms, histories, centers and members; accurate references are reused within each history, not treated as new replications at every level. The exact level count and numerical magnitudes remain under discussion.

C-J and J-C answer an additional assignment/one-record-at-a-time question. They are optional, not required by the two primary questions; balancing their J placements would add C-J_A, C-J_B, J_A-C and J_B-C, for 11 conditions per level if adopted. Completing the 16-type grid could provide a supplementary atlas at a selected magnitude, but is not a default requirement and would not replace the direct J-overlap comparison. Supplementary placement should be chosen from the intended question, not whether the results look interesting or favorable. The seven-condition recommendation and sampling simplification are proposals under discussion, not implemented changes.

## Recent primary literature and implications

This is a bounded literature check, not a systematic review or a novelty-priority claim. Searches on 23 November 2026 combined causal-method comparison, climate/time series, PCMCI/GC/LKIF/CCM, 2024-2026, sampling, autocorrelation and model assumptions. The sources below were read in full HTML or in their relevant methods and results sections.

- [Docquier et al. (2024), A comparison of two causal methods in the context of climate analyses](https://npg.copernicus.org/articles/31/115/2024/). Its LKIF/PCMCI comparisons depend on model, sampling and lag configuration, and it does not recommend one universally preferable method. This supports a setting-specific comparison and explanation. Its implementations do not establish performance for our GPDC configuration.
- [Lohmann et al. (2026), Quantitative comparison of causal inference methods for climate tipping points](https://npg.copernicus.org/articles/33/313/2026/). It varies sample size, coupling, delay, network structure and forcing, then discusses advantages under those settings. It uses PCMCI+ chiefly with ParCorr, multivariate LKIF and state-space GC. Its results motivate testing adjustment when a measured driver is mistimed, but its rankings are not transferable to our fixed-VAR/GPDC settings.
- [Hristopulos et al., Causality Inference: A Comparison of Two Methods with Application to North Atlantic Oscillation and Rainfall in Greece](https://link.springer.com/article/10.1007/s11004-025-10181-w), first published online in 2025 and assigned to the 2026 volume. Sections 3.1 and 4.1 compare WGC and LIFR in one controlled bivariate Ornstein-Uhlenbeck system, using 1000 simulated realizations. This illustrates that independent repetitions can characterize behavior inside a narrowly specified system. It does not prescribe 1000 repetitions for our project or justify importing its significance procedure.
- [Saberski et al. (2024), The impact of data resolution on dynamic causal inference in multiscale ecological networks](https://pmc.ncbi.nlm.nih.gov/articles/PMC11538442/). This is a CCM time-scale sensitivity study, not a chronology-error or multi-method benchmark. Its dependence on embedding lag and resolved temporal scale motivates examining the stage at which our fixed CCM workflow loses directional resolution.

The November 2026 author version of [CausalCompass](https://arxiv.org/abs/2602.07915v3), whose metadata reports acceptance to NeurIPS 2026, was also consulted for its assumption-violation framing. It is a broader benchmark and is not needed to expand the present project. A hydrological comparison, [Liang et al. (2025)](https://link.springer.com/article/10.1007/s00477-025-02977-3), was available only at abstract level and is not used for detailed claims.

## Question-first scientific design

The proposed central question is: **Is overall chronology-error magnitude sufficient to describe its effect on causal interpretation, or does the temporal allocation of error change the information that remains usable?** This is a question about information loss under different chronology structures, rather than a search for the best algorithm. Here, shape means the distribution of uncertainty intensity across record age. The temporal error-correlation convention is held fixed; smoothness and cross-record error correlation are not additional factors in this first design.

### 1. Distributed versus concentrated uncertainty

At equal overall error magnitude, is mild distortion throughout a record more damaging than stronger distortion confined to limited intervals? Concentration could leave substantial reliable portions available for inference. Alternatively, large local timing distortions could damage lag relationships or create misleading evidence disproportionately. Neither outcome should be assumed. If differences largely disappear after magnitude matching, that is also informative.

Compare diffuse C with fixed localized J, while L/E provide graded concentration toward one end of the record. The C/L/E/J names are candidate designs, not a requirement to preserve every historical definition. Compare both direct-effect and no-cross-coupling systems, with the existing linear/nonlinear systems providing controlled dynamics. Measure preservation of the true direction, appearance of a false direction, unresolved evidence and each method's native-score change separately. Do not collapse a nonsignificant arrow and an unresolved direction into one failure explanation.

### 2. Joint availability of reliable intervals

At the same per-record magnitude and fixed uncertainty geometry, does it matter whether relatively well-dated intervals overlap across records? A direct comparison places the same localized uncertainty windows in X and Y, then relocates one record's windows so their overlap changes. Keep count, width and amplitude fixed, use comparable distance from window boundaries where possible, and pair the underlying histories. Actual chronology-error draws remain independent in both cases: aligned envelopes do not mean a common age error or synchronized clocks.

This comparison tests a property of a record pair that separate whole-record RMS values omit. Shared reliable intervals could preserve joint temporal information; alternatively, the full-record estimator may remain dominated by the distorted intervals. If this question is selected as a central claim, its direct contrast belongs in the main design. An existing 16-pair matrix is not a substitute for that intervention.

Ordered swaps such as C-J versus J-C are useful secondary contrasts. They cannot by themselves isolate a causal-role effect because the current X and Y also differ in memory and signal composition. Describe these as assignment effects in the specified system unless a separate role/memory control is designed.

### 3. Deferred extension to measured common driving

The focused three-variable extension asks whether equal-magnitude but differently distributed uncertainty in the measured driver changes the ability to distinguish a direct X-to-Y effect from shared forcing. Retain both systems, with and without a direct X-to-Y link. An informative comparison holds accurate X/Y fixed while changing Z's uncertainty shape, with accurate-Z and pairwise references. Other chronology assignments can provide context without requiring all 64 three-record type combinations or full-network recovery.

This is a proposed scientific comparison. It does not authorize the separately deferred coefficient decomposition or further three-variable mistiming experiments.

## Magnitude, shape and experiment order

1. **Define a common magnitude axis before choosing numerical levels.** Use a time-weighted measure on the fixed 29-1 kyr analysis interval, rather than an average weighted by irregular observation density. A useful starting parameterization is

   \[
   \sigma_{k,\ell}(t)=S_\ell f_k(t),\qquad
   \frac{1}{T}\int_I f_k(t)^2\,dt=1.
   \]

   Here k identifies shape, ell identifies level, and S is the RMS of the proposal SD envelope. It is the square root of the expected integrated squared proposal error, not a guarantee that every realized curve has that RMS. Nonzero mean age error contributes to error RMS; do not silently remove each curve's mean.

2. **Check achieved comparability after the actual chronology generator.** Two layers (uncertain observed center, then members around that center), stratigraphic-order rejection and coverage rejection can change achieved errors. The recommended design target is comparable distributions of achieved whole-record error relative to truth, across independently generated chronology packages, together with separately reported center errors and member spread. Proposal normalization is an initialization, not sufficient proof of matching. Before any causal rerun, a chronology-only calibration can set type-specific amplitude multipliers and verify them with separate draws. Inspect age-binned achieved variance as well as acceptance and RMS, because conditioning can also distort the intended shape. Do not rescale accepted curves, select curves using causal outcomes, or recenter members on the hidden truth. Whether nominal or achieved RMS defines the published level labels must be stated explicitly when numerical targets are selected.

3. **Separate J geometry from magnitude.** Hold peak count, widths and locations fixed across the proposed levels, and vary amplitude to move along the common magnitude axis. Historical J levels changed peak count at fixed height and therefore changed shape and magnitude together. For whole-record RMS, include intervals outside J's peaks. At equal overall magnitude, concentration necessarily produces larger local peaks; that tradeoff is the scientific intervention. Matching both peak height and whole-record RMS would generally defeat it. Current J consists of smooth localized correlated age errors, not independent timestamp jitter. Its exact geometry and naming remain open for the next discussion.

4. **Make the chosen middle level the main matched-magnitude comparison.** Use a question-driven subset such as the seven-condition recommendation above, rather than automatically retaining all 16 ordered type pairs. Keep the same primary comparisons across magnitude levels. Other levels then ask whether shape effects change with a shared increase in magnitude, rather than merely repeating that more error can matter. Do not choose levels by searching for favorable causal outcomes; chronology feasibility and temporal scales can guide the initial range.

5. **Pair the physical and observation conditions.** Preserve proxy values, observation sites, analysis grid, dynamics and estimator settings across chronology comparisons. Under the recommended uniform-sampling simplification, use one accurate uniform reference and verify the zero-error resampling identity. There is no current instruction to change ax, ay, c, coupling or memory to make the results cleaner. Sampling and memory sensitivities are deferred, with their existing evidence preserved.

6. **Separate histories, observed centers and ensemble members.** Ten members can remain a quick design pilot. Formal repetition should include independent simulation histories and chronology centers, not only more members around one center. Paired comparisons can reduce incidental Monte Carlo variation. Exact formal counts and precision targets are not set in this note.

7. **Change implementation only after the design choices.** First settle questions, magnitude convention and shape geometry; then perform chronology-only matching/feasibility checks; then revise generation and run identities before new causal experiments. Preserve old pilot results and use a fresh configuration identity. Historical results cannot be imported as if they had the new matched settings.

This replaces the previous small-supplement recommendation. No matched-magnitude chronologies or causal results have been generated in this revision. The original 03_2 C/L/E/J achieved Z-error RMS medians of 52.5/29.9/22.5/6.2 years remain descriptions of unequal historical settings, not evidence for a pure shape effect.

## What each existing 02/03 file does

| File | Purpose and role |
|---|---|
| `02_check_causal_pipeline.py` | Main bivariate comparison. Linear, nonlinear and independent systems; original-uniform and irregular-accurate references; all 16 ordered error pairs at level 2. One history per form, ten members per package. |
| `02_1_check_coupling_strength.py` | Accurate-age coupling control. K=1/2/4 and three seeds test how each method's native score responds to stronger known coupling. |
| `02_2_inspect_ccm_lags.ipynb` | CCM embedding, library-repetition and lag-window investigation. No executed output for this notebook is present in the current workspace. |
| `02_3_check_uncertainty_escalation.py` | Main bivariate escalation. Four levels and 16 ordered pairs, reusing level 2 from 02. Same underlying histories as 02. |
| `02_4_check_sampling_sensitivity.py` | Accurate-age sampling controls. Density, irregularity, asynchronous X/Y sampling and age-dependent density, using paired interval arrangements. Sampling repeats are not new climate histories. |
| `02_5_compare_gpdc_backends.ipynb` | Engineering comparison of six fixed GPDC conditional tests across CPU/Torch backends. No production PCMCI+ backend replacement. |
| `02_6_check_ccm_library_length.ipynb` | Library diagnostic. L=350/700/1119, 100 paired draws and 31 shifts test lag-profile and peak variability on existing original records. |
| `02_7_check_ccm_neighbor_reuse.ipynb` | Engineering validation of exact native neighbor-query reuse at L=300 and its speed benefit. |
| `02_8_check_memory_sensitivity.py` | Memory sensitivity. Four X/Y memory combinations, three paired histories, accurate references and ten shared level-4 C-C members. Separates raw CCM evidence from lag-screen decisions. |
| `03_check_common_driver.py` | Main three-variable comparison. Common driver only versus common driver plus X-to-Y; pairwise versus conditional analyses under accurate, Z-only, X/Y-only and all-uncertain ages. Three blocks. |
| `03_1_check_process_chronology_cross.py` | Z-only attribution control. Crosses the existing three histories and three age schemes to distinguish history, scheme and combination-specific behavior. |
| `03_2_check_driver_error_models.py` | Z-only C/L/E/J sensitivity using the same crossing and unchanged X/Y. Compares complete error settings with unequal magnitudes. |

This table inventories the existing implementation; it is not the proposed paper outline. Historically, 02/02_3 and 03 were the core comparisons, with 02_4/02_8/03_1/03_2 supporting interpretation. 02_5/02_7 are engineering work and do not constitute additional scientific replication. The executed 02_5/02_6/02_7 notebooks are saved under processed data.

Current 02_1/02_4 source defaults say L=300, but their retained saved results use L=1119. Interpret existing results by saved metadata and do not silently rerun them for uniformity.

## Computational correctness and statistical interpretation

Computational correctness asks whether the software calculates the specified quantity correctly. Statistical interpretation asks whether that quantity still has the intended meaning for the supplied data. A GC implementation can correctly calculate its F statistic and reference p value even if the transformed observations no longer satisfy the residual assumptions supporting that reference distribution.

This distinction is relevant to explaining setting-specific behavior, without requiring a universal error-rate study. Changing dates and interpolating may both weaken useful alignment and alter residual dependence. These are potential contributors to the observed workflow response, not mutually exclusive explanations.

The saved-result inspection is complete: [conditional GC residual report](diagnostics/gc_residuals_20261123/README.md). It examined all 192 original-03 fits without refitting. Although the existing joint whiteness test rejects all 180 uncertain inputs and none of 12 accurate references, residual structure is concentrated in equations for perturbed records. Median lag-1 residual correlations (X, Y, Z) are (0.014, 0.035, 0.038) for sampled-accurate ages, (0.024, 0.038, 0.260) for Z-only uncertainty, (0.251, 0.275, 0.041) for X/Y uncertainty, and (0.260, 0.284, 0.262) when all three are uncertain. These are descriptive effects across dependent inputs, not new hypothesis tests.

Thus joint rejection cannot be read as equal invalidity of all X/Y tests. Small target residual correlations also do not prove calibrated p values. The diagnostic locates residual temporal structure; it does not decompose its mechanism or justify changing the model order to improve results. All source files were preserved, and the stored directional OLS residuals were checked against their corresponding VAR target residuals.

## Descriptive name for the CCM workflow

Use **CCM with lag screening (CCM-LS)** as the accepted short reporting name, and **fixed-library CCM with cut-and-swap surrogate testing and lag screening** as the full methods description. This is a descriptive name for the implemented workflow, not a claim to a new estimator. Existing saved `CCM` identifiers remain unchanged.

Distinguish **raw CCM (Tp=0)** from **CCM-LS** when presenting the stages. Document the fixed library, original-library averaging, surrogate count, common-anchor lag scan and the 90% library-sign rule. The 90% chronology-support threshold concerns different draws and should retain a separate name and denominator.

## Explicitly deferred work

The proposed mistimed-Z information-substitution explanation and GC coefficient decomposition are deferred at the user's request. The possible distinction between incomplete driver adjustment and residual dependence is recorded, but no Frisch-Waugh-Lovell decomposition, restored-driver fit or new mistiming experiment is carried out. The earlier mathematical proposal is preserved in the pre-revision scope archive. The completed residual inspection above is a separate, accepted descriptive check.
