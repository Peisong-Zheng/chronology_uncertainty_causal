# Reviewer 3

Independent project-stage assessment, frozen on 23 November 2026.

## Review setup and evidence boundary

The assigned emphasis is scientific contribution, novelty against primary literature, physical interpretation, applicability, and paper architecture. The common assessment axes are originality, importance, relevance to climate readers, technical soundness, and nonspecialist clarity. This is not a journal decision or an assessment against Nature's selectivity.

The evidence base is the immutable [source packet](D:/VScode/chronology_uncertainty_causal/data/archives/global_review_20261123T150659Z/source_packet/REVIEW_BRIEF.md), beginning with `REVIEW_BRIEF.md` and `manifest.json`. File and line references below are relative to that packet, not to subsequently editable project files. I read the research-direction note, system derivation, 02/03 result notes and figure captions, and selected observation and experiment code. I also inspected the primary literature linked below. I did not run calculations, refit estimators, independently audit all native archives, or inspect the current rendered figures. Statements about completed audits are reported evidence in the packet, not a new audit by this reviewer.

No manuscript, abstract, target journal, or final claims were supplied. I therefore distinguish issues in the present research framing from conditions that would apply only to a broader future claim. TBK/04 is outside this review. Other reviewers' reports and substantive findings were not consulted.

## Overall assessment

There is a credible, useful methodological paper within the completed work. Its strongest contribution is a controlled demonstration that uncertainty in a measured common driver's timing can alter the inferred relation between two target records whose values and dates remain fixed. The crossed realization-by-age-scheme design makes this more informative than a simple warning that dating errors degrade performance. The example of high chronology-member agreement on a wrong direction also makes a practical distinction between robustness to an assumed age ensemble and correctness against known model truth.

The broad question of whether dating uncertainty can change causal interpretation is already established in the literature. The paper should therefore lead with the specific inference problem and what the present controls reveal. Neither the number of methods nor the size of the parameter catalogue is a sufficient contribution by itself. The current results support a bounded study of prescribed stochastic systems and specified pipelines. They do not establish physical climate mechanisms, universal dating-accuracy requirements, calibrated error rates, or a generally superior causal algorithm.

The project is ready for a focused manuscript outline and claim-to-evidence table. It needs sharper positioning and a clearer separation between demonstrated outcomes and explanatory interpretation before a strong scientific narrative is established. Additional real data, a larger network, or another algorithm is not intrinsically required.

## Audience and strengths

Paleoclimate researchers comparing asynchronously dated records would be interested because causal conclusions can depend on the timing of both targets and adjustment variables. Researchers applying conditional time-series methods would be interested because observing a confounder does not ensure that its observed history supplies the required adjustment information. Age-model developers would find the separation between within-ensemble agreement and correctness useful, provided the working ensemble is not presented as a calibrated posterior.

The main strengths are as follows.

- The paired observation design isolates changes in assigned chronology from changes in the underlying histories. In 03_1, unchanged X/Y inputs give exactly unchanged pairwise evidence while conditional results change. This is a particularly clean control. See `agent/03_1_process_chronology_cross_results.md`, lines 15 and 57-71.
- The project preserves accurate-age exceptions, unresolved evidence, native scores, and complete directional states. For example, the direct-link PCMCI+ baseline can already be unresolved after accurate-age interpolation, and LKIF can already miss the direct link. These cases prevent a misleading claim that every incorrect perturbed result was created by dating error. See `agent/03_common_driver_results.md`, lines 29-38.
- The memory branch goes beyond a detection-rate ranking. All 240 coupled chronology inputs remain significant in both directions at the original CCM stage, while much of the loss of exact recovery occurs in directional screening. See `agent/02_8_memory_sensitivity_results.md`, lines 59-87.
- The 03_1 crossing distinguishes a susceptible history from a universally adverse chronology scheme without pretending that nine combinations constitute nine independent histories. Its GC R1/A2 example has nine wrong reverse decisions among ten members despite no true X-Y link. See `agent/03_1_process_chronology_cross_results.md`, lines 7-9, 23-35, and 75.
- The documentation already states important scope limits, including unequal C/L/E/J error magnitudes, non-interchangeable method scores, and limited independent replication. These are assets to retain in the eventual paper, not caveats to conceal.

## Closest primary literature and contribution boundary

This is a focused literature check, not an exhaustive priority search.

| Primary study | Established overlap | Implication for this project |
|---|---|---|
| [Smirnov et al., *Coping with dating errors in causality estimation*, EPL 117, 10004 (2017)](https://doi.org/10.1209/0295-5075/117/10004), with [author manuscript](https://arxiv.org/pdf/2004.08322) | Studies dating errors in Wiener-Granger directionality using coupled stochastic relaxation processes. It examines errors relative to relaxation time, including a partial-record shift and increasing errors with a random-walk component, and presents a paleoclimate application. See the model-system and dating-error sections, manuscript pages 2-3, and conclusions. | The general dating-error question, a stochastic relaxation benchmark, and relevance of the error-to-memory scale are not new. The current project's possible advance lies in its particular chronology ensembles, outcome decomposition, multiple specified pipelines, and conditional common-driver experiment. |
| [*Quantifying age and model uncertainties in palaeoclimate data and dynamical climate models with a joint inferential analysis* (2019)](https://doi.org/10.1098/rspa.2018.0854) | Shows that age estimation and dynamical-model inference can be dependent and that staged analysis can yield misleading interpretation. | The broad proposition that chronology changes dynamical conclusions is established. This project addresses a different task, namely graph and directional evidence under prescribed chronology perturbations. It should not imply that it supplies a joint age-and-climate posterior. |
| [Lohmann et al., *Quantitative comparison of causal inference methods for climate tipping points* (2026)](https://npg.copernicus.org/articles/33/313/2026/) | Compares multivariate LKIF, PCMCI and state-space Granger methods across nonlinear, delayed and confounded settings, with a climate application. See the abstract and experimental framework. | A multivariate method comparison or a climate motivation alone does not establish novelty. Chronology-specific loss of adjustment is the more differentiated question. The methods and configurations are not identical, so the studies are not interchangeable benchmarks. |
| [Saberski et al., *The impact of data resolution on dynamic causal inference in multiscale ecological networks* (2024)](https://www.nature.com/articles/s42003-024-07054-z) | Demonstrates that temporal resolution changes which dynamical relationships CCM reveals. | Observation-scale sensitivity is established. The present study must distinguish inaccurate timestamps from changes in sampling resolution, while retaining its accurate-age controls. |

I did not verify that no earlier paper has examined the exact common-driver chronology question. The narrower contribution above is a defensible positioning candidate, not an established priority claim.

## Major Concerns

### R3-M1. The proposed contribution needs differentiation from directly relevant dating-error work

- **Severity** Major.
- **Blocking** No for the bounded controlled demonstration. Yes if the central claim becomes the first demonstration that dating uncertainty changes causal direction or that the error-to-memory scale matters.
- **Axis** Originality and scientific importance.
- **Claim pointer** `agent/research_direction_and_tbk_notes.md`, lines 7, 20-32, and 147-155, frames the question and sketches the manuscript contribution. No final novelty claim was supplied.
- **Evidence pointer** The note's literature section lists broad causal-inference and resolution studies but does not include Smirnov et al. (2017). That primary paper directly treats dating-error effects on directionality in stochastic relaxation systems, including dependence on relaxation time. The literature table above gives verified locations and links.
- **Evidence status** Verified overlap and verified omission from this supplied positioning note. Absence from an eventual manuscript is not assumed.
- **Concern and impact** A manuscript led by the general warning about chronology would risk rediscovering an established problem. The present study's most distinctive controls and findings would then appear as a large method survey instead of a specific advance.
- **Minimal resolution test** Write a short contribution paragraph and comparison table that distinguish what earlier work established from what these experiments add. Anchor the principal new claim to the unchanged-X/Y conditional comparison and the separation of agreement, unresolved evidence, and truth. Do not require a new head-to-head estimator benchmark unless superiority over the earlier approach is claimed. No new fitting is needed to resolve this positioning issue.

### R3-M2. The mechanism explanation is less established than the controlled chronology effect

- **Severity** Major.
- **Blocking** No for the claim that chronology can change this pipeline's inference. Yes for a claim that the study establishes a general physical-timescale law or identifies a climate mechanism.
- **Axis** Mechanism evidence and claim moderation.
- **Claim pointer** `agent/research_direction_and_tbk_notes.md`, lines 22-30, describes two mechanisms and proposes a physical-timescale explanation in the manuscript structure.
- **Evidence pointer** `agent/02_8_memory_sensitivity_results.md`, lines 61-63 and 99-114, reports lag-profile changes but also changes in driven variance, spectrum, and estimator-to-memory ratios. `agent/03_1_process_chronology_cross_results.md`, line 35, explicitly states that the crossing does not identify the detailed statistical mechanism. `SYSTEM_DESIGN.md`, sections 9-11, distinguishes intrinsic memory, total persistence, model delay, and estimator lag optima.
- **Evidence status** Verified chronology effects and outcome decomposition. A general explanation for their magnitude and method-specific pattern remains an inference rather than a demonstrated law.
- **Concern and impact** The paired design supports causal attribution of the observed pipeline change to the assigned chronology within the experiment. It does not by itself identify why one estimator or history is more susceptible. A shorter Y memory also changes spectral structure and the relation of fixed estimator settings to the dynamics. Similarly, changed conditional decisions are consistent with degraded adjustment, but the existing crossing does not show a unique residual-confounding pathway. Confusing these levels would overstate the physical interpretation.
- **Minimal resolution test** Separate three statements in the paper, the known generating relation, the observed inference change, and the proposed explanation. Use the existing raw-versus-screened CCM evidence and accurate-age exceptions to support the first two. For the third, either explicitly use hypothesis-level wording or provide one discriminating derivation or targeted diagnostic tied to a selected contrast. A universal scale claim would require an additional focused comparison, not a large parameter sweep. A named climate-mechanism claim requires evidence outside the current 02/03 scope and can simply be omitted.

### R3-M3. Climate applicability needs an explicit translation from working chronologies to the intended use case

- **Severity** Major.
- **Blocking** No for an idealized sensitivity paper. Yes for archive-specific reliability claims, universal error tolerances, or treating ensemble support as a probability of causal correctness.
- **Axis** Climate relevance and applicability.
- **Claim pointer** The accepted climate-interpretation question in `agent/research_direction_and_tbk_notes.md`, line 7, and the practical interpretation component proposed at line 30.
- **Evidence pointer** `SYSTEM_DESIGN.md`, line 503, states that benchmark memories and gain have no empirical calibration to a particular climate system. `toolbox/observation.py`, lines 207-225, 231-248, and 334-341, defines smooth errors on normalized sample order and a working truncated-Gaussian ensemble rather than an automatically calibrated age posterior. `agent/03_2_driver_error_models_results.md`, lines 75-90, reports unequal realized type magnitudes. The primary [Paleochrono-1.1 study](https://gmd.copernicus.org/articles/17/8735/2024/) illustrates a different application setting with joint absolute and relative dating constraints across archives.
- **Evidence status** Verified scope limits. Performance under empirically constrained or jointly correlated chronologies is not assessed here; it is not presumed to fail.
- **Concern and impact** A reader needs to know which features of a real chronology would make these examples relevant. Labels such as C or L and a proposal SD in years are insufficient because effective relative errors, correlation structure, independent record clocks, observation spacing, and dynamical scales all matter. The study currently demonstrates possible interpretation failures, not how frequently they occur in an archive class or what dating accuracy makes an analysis safe.
- **Minimal resolution test** Add an applicability table using existing settings and diagnostics. Include observation interval, direct delay, intrinsic memories, chronology correlation convention, realized relative error, and whether cross-record dating constraints are represented. State which aspects of the examples are transferable and which require case-specific evaluation. Preserve the working-ensemble label and the distinction between prescribed SD and realized error. A real-data fit is unnecessary for this bounded claim. If practical accuracy thresholds are desired, validate only the selected target regime in future work.

## Minor Comments

### R3-m1. Keep historical CCM configurations separate in the paper's supporting comparisons

- **Severity** Minor.
- **Blocking** No.
- **Axis** Clarity and reproducibility.
- **Claim pointer** Any future synthesis of 02_1, 02_4, and the current main 02/03 results.
- **Evidence pointer** `agent/figure_review/02_main_and_strength.md`, lines 5-11, and `agent/figure_review/03_uncertainty_and_sampling.md`, line 5, distinguish retained L=1119 branches from current L=300 results.
- **Evidence status** Verified configuration difference, already documented. No misleading combined manuscript comparison was supplied.
- **Issue and impact** A reader could otherwise attribute a between-branch difference entirely to coupling or sampling while the CCM library setting differs.
- **Minimal resolution test** Provide a compact experiment-configuration table and keep claims within matched comparisons. Label retained branches explicitly. No rerun is required solely to produce a uniform-looking paper.

### R3-m2. Give nonspecialists a single outcome vocabulary

- **Severity** Minor.
- **Blocking** No.
- **Axis** Nonspecialist clarity.
- **Claim pointer** The interpretation of support, recovery, native scores, and C/L/E/J in the eventual narrative.
- **Evidence pointer** `agent/figure_review/03_uncertainty_and_sampling.md`, lines 11 and 17, defines C as constant SD and q as conditional member support. `agent/03_common_driver_results.md`, lines 76-106 and 138, distinguishes exact X-Y recovery, unresolved evidence, and CCM reconstruction skill.
- **Evidence status** Definitions are verified but dispersed across captions and notes.
- **Issue and impact** Constant SD is not a constant time shift; exact X-Y recovery is not forward detection; a retained arrow can coexist with unresolved evidence; a larger native score is not necessarily a larger physical effect. These distinctions carry the scientific message and should not depend on several figure captions being read together.
- **Minimal resolution test** Introduce one short glossary or worked example before comparing methods, and use those terms consistently. Show the missing, extra, and unresolved components alongside any headline recovery measure.

## Suggested paper architecture

This is an editorial recommendation for the supplied project, not a finding that an absent manuscript is badly organized.

1. Define the practical question and show one observation-to-chronology-to-inference schematic. Establish that changing a date does not change the physical trajectory, and that ensemble agreement does not validate the generating age model.
2. Use a compact bivariate comparison to show distinct losses of forward evidence, reverse-direction exclusion, and temporal resolution. Bring the memory branch into this argument rather than presenting it as a disconnected experiment.
3. Make the common-driver comparison the central advance. Hold X/Y fixed, change Z timing, compare with the accurate-age adjustment, and show both loss of exact recovery and continued benefit relative to pairwise inference.
4. Use the realization-by-age-scheme crossing to demonstrate conditionality and the high-support wrong-arrow example. Show the corresponding accurate reference and complete decision states, not only the recovery percentage.
5. Close with applicability and limits. Use C/L/E/J as prescribed error-setting sensitivity. Put exhaustive ordered-pair grids, sampling controls, historical configurations, and engineering validation in supporting material or the repository.

This sequence can be built from existing results. It does not require TBK inclusion. The paper should preserve contrary and baseline-limited cases within its selected comparisons rather than choose only successful accurate-age histories.

## Assessment against the common criteria and readiness

| Criterion | Assessment |
|---|---|
| Originality | Plausible and specific in chronology-dependent conditional adjustment and the interpretation of ensemble agreement. The generic dating-error problem is established. Priority for the narrower question remains unverified. |
| Scientific importance | Meaningful because incorrect direct-edge interpretations and unresolved directionality have different scientific consequences. Importance depends on explaining these consequences rather than reporting a method league table. |
| Relevance to climate readers | Strong motivation for paleoclimate inference. Application boundaries remain those of an idealized benchmark with independent working clocks. |
| Technical soundness | The reviewed design controls and explicit outcome states are persuasive. This review does not certify every wrapper, significance procedure, or archived array. |
| Nonspecialist clarity | The underlying argument can be clear, but the current branch and figure catalogue needs a single outcome vocabulary and evidence-led reading order. |

No verified technical defect from this review invalidates the narrow claim that chronology perturbations can change inferred directions or conditional X-Y states in the tested systems. R3-M1 needs resolution to establish the contribution; R3-M2 and R3-M3 govern how far the interpretation can extend. The existing evidence is sufficient to start a bounded methods manuscript. A broad claim of physical-mechanism discovery, calibrated causal confidence, general method superiority, or universal dating requirements is not research-ready on this packet.

The highest-priority next step is a concise claim-to-evidence outline with the closest prior work and an explicit boundary for each conclusion. Only after that choice should additional computation be considered. More members or more complexity by themselves would not close the contribution and interpretation gaps identified here.
