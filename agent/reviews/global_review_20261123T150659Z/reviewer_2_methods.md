# Reviewer 2

Frozen on 23 November 2026. Preassigned emphasis covers causal estimands, native estimator wrappers, statistical calibration and nulls, outcome comparability, and baseline interpretation.

## Review setup and evidence boundary

This is a study-stage review of the completed 02 and 03 branches, using the immutable source packet at `data/archives/global_review_20261123T150659Z/source_packet/`. Paths below are relative to that packet unless explicitly marked as external saved artifacts. This review was prepared without reading another reviewer report or a shared concern ledger.

The packet contains source code, parameter and status records, selected summaries, results notes, and figure captions. It does not contain a complete manuscript with a final claim hierarchy or a systematic literature comparison. I reviewed the causal and evaluation wrappers, relevant experiment settings, and the 02_8, 03, 03_1, and 03_2 results notes. To check a specific diagnostic issue, I also read eight existing GC archives from the original 03 output directory. I did not run a causal fit, regenerate inputs, or modify scientific code or results. The native-artifact checks are illustrative, not an exhaustive output audit. Existing audit reports are reported by the packet; I have not independently reproduced all of their checks.

The accepted question is whether chronology uncertainty changes interpretation of climate mechanisms. TBK/04 is outside this review's proposed manuscript main line. No concern below requires adding it. Proposed resolution tests are recommendations, not completed analyses.

## Overall assessment

The work already supports a useful, bounded conclusion. With the underlying dynamics and proxy values fixed, changing assigned dates can change retained directions, create unresolved evidence, and undermine adjustment for a measured common driver. The Z-only comparisons are particularly clean interventions on the analysis input because X and Y remain identical. They establish that uncertainty in the dating of an adjustment variable can matter even when the target records are accurately dated.

The most serious remaining weakness is the gap between this demonstration and a statistically validated account of when causal conclusions are reliable. Native execution and complete preservation are strong engineering evidence, but they do not establish calibration after time warping and interpolation. The CCM results also depend substantially on a separately constructed lag-screen rule. These are not demonstrated coding errors. They delimit what the numerical results mean and what the paper can recommend to a paleoclimate analyst.

The project should be organized around specific failures of interpretation and their diagnostic explanation. The main result should not become a leaderboard of four methods or a catalogue of chronology-type heatmaps. The notes generally recognize this distinction; the manuscript must make it operative in its primary evidence and claims.

## Audience and importance

Paleoclimate researchers comparing independently dated archives, researchers adjusting for an external driver, and developers of causal time-series workflows would find the work relevant. The practical question is whether a high-support arrow reflects a physical relationship, a misdated control variable, or stability of a particular analysis rule. The example of high support for a false direct-edge interpretation is more informative for this audience than a small difference in pooled recovery percentages.

The synthetic systems do not establish a changed interpretation of any actual climate mechanism. Their value is to expose a failure mode that a real interpretation must address. Keeping that scope does not require an empirical case or additional physical model in this paper.

## Major strengths

- The two accurate-age references distinguish native uniform data from sampling and interpolation. Difficult accurate-age cases are retained and explained. The LKIF and PCMCI+ exceptions in `agent/03_common_driver_results.md`, section `Accurate-age limitations`, are scientifically useful evidence rather than inconvenient cases to remove.
- The Z-only and X/Y-only controls, paired innovations, shared chronologies, and exact-input reuse make several contrasts unusually transparent. The 03_1 crossing shows why an adverse chronology cannot be judged independently of the realized record.
- The outcome representation preserves retained arrows, unresolved evidence, failures, requested denominators, and successful nonsignificant scores. In particular, `toolbox/evaluation.py`, `summarize_ensemble`, does not equate high q with a probability of truth.
- The conditional GC implementation retains matched response rows and uses native single-equation OLS F tests. The source explicitly distinguishes those tests from the native VAR system test. The inspected code provides no basis for alleging a hand-written substitute estimator or an accidental switch of denominator convention.
- The preservation of full native evidence makes the most important next diagnostic work possible without replacing unfavorable results or rerunning the complete experiment matrix.

## Major Concerns

### R2-M1. Calibration after chronology perturbation remains an open scientific question

**Severity** Major.

**Blocking** No for the stated demonstration of changes in a fixed workflow. Yes if the central conclusion is extended to calibrated causal error rates, nominal confidence in the arrows, or general superiority of a method.

**Axis** Statistical rigor.

**Claim pointer** The interpretation of complete X-Y recovery and retained conditional GC arrows in `agent/03_common_driver_results.md`, sections `Does conditioning improve the X-Y decision?` and `Scope and saved evidence`.

**Evidence pointer** `toolbox/causal.py`, `run_granger`, lines 789-840, and `toolbox/multivariate.py`, `run_granger_multivariate`, lines 256-318. Both retain residual-whiteness diagnostics while reporting ordinary native F-test decisions. External saved artifacts are listed in the diagnostic record below.

**Evidence status** Located. A residual diagnostic failure is directly observed in the inspected output. The frequency and effect on directional test calibration have not been assessed in this review.

For seed 20261009 in Common driver only, the saved conditional GC whiteness p value is 0.8860 on the original uniform reference and 0.9438 on the irregular accurate reference. It becomes 3.4118e-08 for Z-only member 0 and 5.2316e-33 for all-uncertain member 0. All four fits are stable according to their saved diagnostics, and all four retain the correct no-arrow X-Y state. This is a particularly useful counterexample to interpreting successful graph recovery as evidence that the inferential model remains adequate. Statsmodels identifies the diagnostic as a Portmanteau test of residual whiteness. The consulted online documentation is newer than the installed 0.14.5 package; the numerical values here come from the saved package outputs. [Official diagnostic documentation](https://www.statsmodels.org/stable/generated/statsmodels.tsa.vector_ar.var_model.VARResults.test_whiteness.html).

Chronology perturbation changes both temporal alignment and the statistical properties of the resampled series. Therefore, keeping the estimator fixed isolates a workflow response, but does not isolate loss of physical information from misspecification of the working test. Conversely, the whiteness result is joint and does not prove that any particular X-Y p value is invalid, nor that all GC results fail. There is no basis here for extending this observed GC diagnostic finding to GPDC or LKIF without their own evidence.

**Impact** The experiment can establish that arrows change under mistiming. It cannot yet say how much of a method's apparent robustness is calibrated inference under the altered observation process. Native p values should not acquire stronger causal meaning simply because they are supplied by an established package.

**Resolution test** Bring the already saved model-adequacy diagnostics into the scientific results, paired with accurate references and directional states. Explain the distinction between computational success, recovered graph, and inferential adequacy. Keep every original edge in the main accounting. If calibrated performance is a headline aim, validate the full observation-to-decision workflow on a small, prespecified set of independent null and coupled realizations with independently generated chronology centers. If the aim remains conditional sensitivity, explicitly limit conclusions to that aim. Automatic order selection, deletion of diagnostic failures, and wholesale refitting are not required resolutions.

### R2-M2. The strongest CCM recovery results primarily validate a particular screening workflow

**Severity** Major.

**Blocking** No for reporting this workflow's sensitivity. Yes for presenting the screened arrows as a generally calibrated CCM causal test without further support.

**Axis** Causal versus correlative inference.

**Claim pointer** `agent/02_8_memory_sensitivity_results.md`, sections `Main finding` and `Why CCM changes`, and the CCM recovery comparisons in `agent/figure_review/03_uncertainty_and_sampling.md`.

**Evidence pointer** `toolbox/causal.py`, `run_ccm`, lines 335-394; `summarize_ccm_lag`, lines 494-542; and `filter_ccm_by_lag`, lines 691-706. The 02_8 results state that all 240 coupled chronology inputs remain significant in both directions at Tp=0. The 03 results, section `Pairwise CCM is a separate comparator`, state that both original directions are significant in all 192 inputs, including Common driver only.

**Evidence status** Located. Dependence of reported recovery on the screen is observed. Miscalibration of its exact operating characteristics is an untested risk, not an established numerical error.

The original stage uses a fixed library size and tests cross-map skill against cyclic cut-and-swap records. A later rule accepts temporal compatibility when the mean peak is interior and negative and at least 90% of random-library peaks are negative. Those are different evidential operations. In the coupled memory experiment, the raw test does not discriminate forward from reverse arrows at all. The reported directional success and much of its deterioration therefore concern the peak-sign screen.

The source honestly states that this screen is inspired by published lagged CCM work rather than reproducing its complete model-null test. Ye and colleagues establish useful lag-based distinctions in their tested systems, but that is not a calibration result for the present stochastic systems, chronology process, fixed libraries, and 90% rule. [Ye et al., 2015](https://www.nature.com/articles/srep14750). The production wrapper also does not include a convergence-with-library-size acceptance criterion. That is a description of the implemented workflow, not a demand that every chronology member be retuned.

There is a second, narrower uncertainty. The swap null wraps the embedding series end to beginning. It is an empirical reference for cross-map association, not a null that preserves a common driver while removing only one direct edge. General work on cyclic surrogates documents conditions under which false-positive control can fail and warns about wrap-around effects. It does not prove failure of this particular CCM implementation. [Yuan and Shou, 2024](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3002758).

**Impact** A reader could otherwise attribute the result to an intrinsic advantage of CCM when the decisive operation is an engineering screen with a particular resolution and abstention behavior. High Tp=0 reconstruction skill also cannot establish that a direct X-Y pathway exists after excluding common driving.

**Resolution test** Name the full procedure consistently, for example fixed-library CCM with swap reference and lag screening. Preserve raw skill, raw significance, lag compatibility, unresolved states, and final recovery as separate quantities in the main evidence. Use saved lag curves to show how close the key conclusions lie to the chosen sign threshold and zero/boundary decisions, without selecting a replacement threshold for improved recovery. If the paper makes calibrated directional-detection claims, independent validation must test the combined rule, including the surrogate stage. No new algorithm is necessary for the narrower sensitivity claim.

### R2-M3. The main factorial display is not replicated evidence for a chronology-type or method ranking

**Severity** Major.

**Blocking** No for conditional examples. Yes for general type rankings, population failure frequencies, or universal recommendations based on the current main matrix.

**Axis** Experimental design.

**Claim pointer** The 02_3 four-level, 16-ordered-pair displays in `agent/figure_review/03_uncertainty_and_sampling.md`, and any intended synthesis of those displays with the memory and common-driver branches.

**Evidence pointer** `02_check_causal_pipeline.py`, line 57, specifies one realization. `SYSTEM_DESIGN.md`, section 12, explains that the forms share innovations and that chronology members are not independent histories. `agent/02_8_memory_sensitivity_results.md`, sections `Complete graph recovery after chronology perturbation` and `Interpretation limits and the next discriminating comparison`, describes three histories sharing ten clocks. `agent/03_1_process_chronology_cross_results.md`, sections `What the cross resolves` and `Interpretation and execution record`, records strong realization-by-scheme differences.

**Evidence status** Located. The dependence structure and limited replication are documented boundaries, not an accusation of hidden pseudoreplication.

The 1,920 02_3 inputs give detailed resolution of a few fixed records. They do not supply 1,920 independent opportunities to learn how a chronology type behaves across climate histories. The sensitivity branches show why this matters. In Common driver only, conditional PCMCI+ recovery under C-type Z schemes is 29/30, 4/30, and 30/30 across the three realizations in 03_1. GC has a different realization-scheme exception. The memory branch likewise changes the apparent robustness of the CCM workflow. These are substantive limits to generalization, not merely caveats about confidence-interval construction.

Chronology members also share an uncertain observed center. Thus high q describes persistence of a decision within that conditional ensemble. It cannot establish that the center is unbiased or that the decision would recur over independent dating reconstructions. The current notes correctly show this with false directions attaining q=0.9.

**Impact** Without a clear hierarchy, a dense matrix can visually outweigh the much smaller number of independently generated histories and chronology centers. It could also suggest that additional members would resolve a generalization problem that they cannot address.

**Resolution test** Define the unit of inference beside each principal result. Keep realization-specific contrasts visible in the evidence supporting general claims, even if the main graphic uses pooled descriptive fractions. For a confirmatory extension, choose a few scientifically diagnostic contrasts before generating independent histories and chronology centers; do not automatically repeat the full factorial grid. Report precision at that independent level. Alternatively, retain the current data as controlled counterexamples and explicitly decline a ranking. Increasing ten members alone is not the required improvement.

### R2-M4. The mechanism explanation must distinguish the physical target from each method's statistical target

**Severity** Major.

**Blocking** No for demonstrating that interpretation can change. Yes if the manuscript claims to identify the detailed reason for every method's change or to estimate changes in physical causal strength.

**Axis** Mechanism evidence.

**Claim pointer** `agent/research_direction_and_tbk_notes.md`, section `How the completed experiments fit the research question`, describes loss of directional information and failure to remove shared information. `agent/03_common_driver_results.md` compares adjustment gains, native-score changes, and recovery of the X-Y relation.

**Evidence pointer** `toolbox/causal.py`, `run_pcmciplus`, lines 222-240; `run_lkif`, lines 297-317; `run_ccm`, lines 364-394; and `run_granger`, lines 802-819. `agent/03_common_driver_results.md`, sections `Accurate-age limitations`, `What changes: forward, reverse or unresolved evidence?`, and `The X-Y subgraph is not the complete network`. `agent/03_1_process_chronology_cross_results.md` explicitly says that its row pattern does not identify the detailed statistical mechanism.

**Evidence status** Located. The different targets and baseline exceptions are established. A decomposition of their mechanisms is incomplete, as acknowledged in the packet.

The physical target is the prescribed direct-edge graph. The measurements are different. GC tests predictive coefficients given selected histories. PCMCI+ uses conditional-independence evidence and graph orientation. LKIF reports model-based information-flow quantities. CCM reports reconstruction evidence followed by a temporal screen. Pairwise predictive or reconstructive dependence in a common-driver system need not be a false rejection of a native statistical null, even though interpreting it as a direct physical X-Y pathway would be wrong. PCMCI+'s primary formulation also assumes causal sufficiency, which is deliberately broken by omitting Z in the pairwise branch. [Runge, 2020](https://proceedings.mlr.press/v124/runge20a.html). [Official GC null definition](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.grangercausalitytests.html).

The accurate-age references help, but do not settle this distinction. Conditional LKIF misses the genuine forward link in one accurate-age history and detects it under many uncertain-Z inputs. That is a change in adjustment and decision, not established improvement in physical inference. Conditional PCMCI+ retains the true forward arrow in every perturbed direct-link input in 03, while complete recovery falls because extra or unresolved evidence appears. A recovery decrease therefore cannot simply be called loss of the causal signal.

**Impact** The strongest scientific story is about changes in defensible interpretation, including falsely inferring a direct pathway or losing the ability to exclude a reverse pathway. Conflating these with loss of effect size or universal estimator failure would make the mechanism claim less precise than the existing evidence allows.

**Resolution test** State the physical target, native statistical target, reporting rule, and admissible interpretation for each workflow in one compact methods table. Present primary changes as transitions from each record's own accurate-age state, retaining baseline-correct and baseline-incorrect records in the full accounting. For the linear common-driver case, connect the proposed adjustment mechanism to saved fitted quantities or a concise analytic argument about mistimed control information. Do not describe that explanation as established for all four methods without corresponding evidence. A new network, a perfect baseline, or replacement of the native methods is not necessary.

## Minor Comments

### R2-m1. Scalar score summaries can combine different lag-specific pieces of evidence

**Severity** Minor. **Blocking** No. **Axis** Clarity and statistical reporting.

**Claim pointer** The method-specific native-score comparisons in the 02 and 03 figure captions.

**Evidence pointer** `toolbox/causal.py`, lines 228-240 and 305-317; `toolbox/multivariate.py`, `run_lkif_multivariate`; and `agent/03_common_driver_results.md`, section `Scope and saved evidence`.

**Issue and impact** The PCMCI+ score is the maximum native statistic across lags, while the summarized p value is the minimum adjusted p value and retention also requires a native graph arrow. These need not refer to the same lag. LKIF uses maximum absolute normalized flow and discards its sign in the plotted magnitude; adding Z also changes the normalization. A scalar score decrease does not uniquely describe weakening of one fixed lag or pathway.

**Resolution test** Give these exact summary definitions with the main score figure. Where a key mechanism argument depends on a score change, identify the contributing lag and inspect the preserved lag-specific or unnormalized fields. This can use saved evidence and need not alter the original summary.

### R2-m2. Distinguish directional multiplicity control from graph or ensemble calibration

**Severity** Minor. **Blocking** No. **Axis** Statistical rigor.

**Claim pointer** Alpha=0.05 decisions, q>=0.9, and the separate CCM 0.9 sign rule.

**Evidence pointer** `toolbox/causal.py`, lines 228-240, 305-317, 389, and 516-522; `toolbox/evaluation.py`, lines 27-31 and 101-125.

**Issue and impact** Holm adjustment is within each ordered direction, not a graph-wide or experiment-wide guarantee. The raw CCM p grid with 100 surrogates is `(1+k)/101`. Its 90% library-sign requirement and the 90% chronology-support rule refer to different randomizations. The code preserves these distinctions, but a single generic phrase such as 95% significant or 90% confident would obscure them.

**Resolution test** Include a short decision-rule table with each null, family, denominator, and threshold. Do not infer experiment-wide error control from the directional adjustment, and do not label either 0.9 threshold a causal probability. A blanket correction over all descriptive cells is not required.

### R2-m3. The sampling and coupling branches cannot supply a matched CCM cross-branch ranking

**Severity** Minor. **Blocking** No. **Axis** Comparability and reproducibility.

**Claim pointer** Any joint narrative connecting 02_1 coupling, 02_4 sampling, and current 02/02_3 chronology results.

**Evidence pointer** `agent/figure_review/02_main_and_strength.md`, section `Provenance and scientific constraints`, and `agent/figure_review/03_uncertainty_and_sampling.md`, introductory provenance paragraphs.

**Issue and impact** The saved coupling and sampling branches use L=1119, whereas the current main chronology branch uses L=300. This is accurately disclosed, but it prevents attributing a difference between those branch results solely to sampling versus chronology or to coupling.

**Resolution test** Keep a visible branch-configuration table and use these branches for their internally matched conclusions. Do not silently pool their CCM scores or present a cross-branch sensitivity ordering. Recalculation is only needed if such a matched numerical comparison becomes central.

## Assessment against the shared criteria

**Originality** Promising but not established by the packet alone. Dating-error effects on causal estimation are already an explicit subject of Smirnov and colleagues' 2017 study, which develops a Wiener-Granger causality ratio using model systems and a paleoclimate application. [Coping with dating errors in causality estimation](https://arxiv.org/abs/2004.08322). The generic statement that dating errors affect causal estimates therefore cannot carry the novelty claim. The sharper candidate contribution is the combination of ordered working ensembles, separation of support from truth, and deterioration of adjustment through the timing of a measured common driver. The final manuscript needs a direct comparison with relevant prior work before claiming priority. This limited check is not an exhaustive novelty search.

**Scientific importance** The high-support wrong-arrow examples and the accurately dated X/Y with uncertain-Z control are meaningful. Their importance is interpretive, rather than the number of method calls or exact recovery cells.

**Climate-reader relevance** Clear when framed around whether a direct pathway or directional dominance is justified. The stationary stochastic benchmarks provide controlled examples, not quantitative dating tolerances transferable to arbitrary archives. Unequal realized errors across C/L/E/J and the lack of archive-specific calibration are acknowledged boundaries. Equal-RMS designs are necessary only for a claim about shape independently of magnitude.

**Technical soundness** Strong preservation, explicit scientific settings, and coherent paired comparisons. Statistical calibration under the transformed observation process remains less developed than computational validation. The verified GC example makes this a concrete issue, while the exact consequences for individual p values remain untested.

**Clarity** The results notes are unusually careful about unresolved states and baseline exceptions. The final story should require fewer nested fractions from the reader. Explain the physical question, the input perturbation, the decision transition, and what remains unjustified before presenting the full matrix.

## Needed resolutions and readiness

There is no demonstrated coding failure or unconditional fatal defect in the narrow claim that chronology perturbation can change a fixed workflow's causal interpretation. The supplied counterexamples support that claim. The conditional blocking flags above concern stronger claims that have not been supplied as a final manuscript thesis.

The highest-priority improvements are to connect saved model diagnostics to the conclusions, make the CCM composite procedure explicit, explain the strongest common-driver example at the level of its statistical target, and define the independent unit behind every generalization. These improvements should precede another large parameter sweep. Independent confirmation is essential if the intended product is a broadly reliable recommendation or ranking; it is not essential merely to preserve a carefully bounded counterexample.

The study is ready to be developed into a focused manuscript about conditional interpretive failures. It is not yet a calibrated general guide to selecting a causal method or a chronology-uncertainty tolerance. This is a scientific readiness assessment, not a journal decision.

## Diagnostic record for the external saved artifacts

All paths in this section are relative to the project root, outside the frozen packet. These are direct reads of previously saved values. The report does not infer their prevalence beyond the inspected cases.

| Artifact under `data/processed/03_check_common_driver/native/` | Saved residual-whiteness p | Saved X-Y decisions |
|---|---:|---|
| `s20261009_h0_common_driver_original_uniform_m-1_conditional_GC.json.gz` | 0.8860227171881984 | Neither retained |
| `s20261009_h0_common_driver_irregular_accurate_m-1_conditional_GC.json.gz` | 0.9437527831587589 | Neither retained |
| `s20261009_h0_common_driver_z_only_m0_conditional_GC.json.gz` | 3.4118121480716467e-08 | Neither retained |
| `s20261009_h0_common_driver_all_uncertain_m0_conditional_GC.json.gz` | 5.23161434585551e-33 | Neither retained |

Their SHA256 values in table order are `8f85bc5ec1beb257fa0acbcfbd1df7726fa3f1c6dd2286c55fe86bff8590b33a`, `42f1d70d6131f3330bd86ea08ea94ce565ea975d8ea7e7707096705c4d87d3a2`, `98b51d7510ff394802827f8106dcbcbcd49b36c66f7cd85ef5b748f573a7819d`, and `a9bf8762a7a8ba2188c42924445c590552f482f88bc5624b4f0797af07b50fef`.

The corresponding four pairwise GC artifacts were also read. The irregular-accurate and Z-only pairwise archives have the identical SHA256 `403696462222295223f002bfd1368c7573d772da708c8af97a8148e4368bef53`, consistent with the stated exact-input reuse. This is evidence of the intended control, not suspicious duplication.

## Unsupported or unassessed claims

This review does not establish that the CCM null is anti-conservative in these experiments, that every GC p value with a rejected joint diagnostic is wrong, that any implementation optimization changes numerical results, or that the observed method ordering holds in a population of climate systems. It does not assess full-network recovery in 03_1/03_2, a real-data mechanism, or TBK/04. Clinical and human-subject governance criteria do not apply to this synthetic study.
