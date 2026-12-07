# Direct X–Y inference with a dated common driver

## Questions and controls

1. If the dates of Z, the dates of X and Y, or both are uncertain, does including Z still remove apparent direct X–Y effects? Does it preserve a planted X → Y link?
2. With X and Y dated accurately, does the distribution of uncertainty along the Z record matter at the same target RMS age error?

The archive supplies two paired linear VAR(1) systems. Z drives X and Y with gains of 2. One system also has a direct X → Y gain of 1. Every arrow has a 20-year delay. The Z/X/Y memories are 500/200/200 years, with 250 warm-up steps. Each paired simulation shares innovations in the two systems. Three independent simulation runs use the 02 seeds. Within a run, ten one-step age draws hold the climate values fixed. These draws measure sensitivity for those records. They do not increase the number of independent simulated histories.

With $a_i=\exp(-20/T_i)$, $s_i=\sqrt{1-a_i^2}$, and independent standard-normal innovations, the equations are

$$
\begin{aligned}
 Z_t &= a_Z Z_{t-1}+s_Z\epsilon_{Z,t},\\
 X_t &= a_X X_{t-1}+(1-a_X)2Z_{t-1}+s_X\epsilon_{X,t},\\
 Y_t &= a_Y Y_{t-1}+(1-a_Y)(2Z_{t-1}+dX_{t-1})+s_Y\epsilon_{Y,t}.
\end{aligned}
$$

Only $d$ changes between paired systems, from 0 to 1. Even when $d=0$, X and Y can covary because both respond to Z. Pairwise analysis therefore provides an omitted-driver reference. Accurate-date adjustment shows whether the method can distinguish the two systems before any dates change. Comparing Z only against accurate dates holds the observed X and Y series fixed. Comparing all three against X/Y only repeats the same test after re-dating X and Y. These contrasts isolate the contribution of Z's assigned dates to the fitted X–Y decision within each simulation.

## Two root entry points

| Script | Experiment and figures |
|---|---|
| `03_check_common_driver.py` | Compare accurate dates, Z alone re-dated, X and Y re-dated, and all three re-dated. Each affected record has constant uncertainty with population RMS target 20 years. Figure 00 preserves the archived two-system schematic and shows paired accurately dated records. Figure 01 shows the four date assignments and one actual age draw. Figure 02 compares the correct X–Y decision with and without Z. Figure 03 separates detected directions and unresolved evidence when Z is included. |
| `03_1_check_driver_uncertainty_shape.py` | Keep X and Y on accurate dates. Assign Z constant (C), linearly increasing (L), exponentially increasing (E) or localized (JA) uncertainty at the same calibrated RMS target. Reuse the accurate and C fits from the first script. Figure 00 checks the proposed envelopes and realized age errors. Figure 01 compares the methods' X–Y decisions across shapes. |

All records retain the 1,501 native measurements. One-step chronologies start at true age and use the accepted-order, full-coverage rules of active 02. Regrid once onto the common 1,401-point 29–1 kyr BP grid. X/Y/Z have independent proposal streams. Reuse each actual chronology across systems and matching assignments. For Z the shape comparisons share standardized proposals, with accepted candidate indices saved to expose differences after rejection. RMS is matched by calibration, never by rescaling a realized curve.

The first script has 2 systems × 3 runs × (1 reference + 3 assignments × 10 draws) = 186 inputs. The second has 2 × 3 × (1 + 4 × 10) = 246 including 66 shared references and C cases. Each method compares X/Y alone with X/Y in the three-variable model using identical X/Y observations. For the shape contrast, all pairwise results within a run and system are invariant because the X/Y inputs stay fixed. Exact estimator-input and seed matching permits reuse. PCMCI+ uses native CPU GPDC, LKIF uses the corrected multivariate implementation and GC uses fixed order-one equation tests. Keep the established method settings. Save native fit evidence and all directions from multivariate fits. Score the X–Y relation only. The exact result requires no X/Y arrow in the common-driver-only system, and X → Y alone in the second, with both decisions usable and resolved. Report explicit failures separately and include them in requested denominators.

## How the methods use Z

The main figure notes also retain the matched counts of lost and gained exact X–Y decisions after changing only Z, by method, scenario and simulation run. The accurate decision is reused for that run's ten Z-only draws. For the all-three comparison each draw has its own X/Y-only reference. These counts show opposing changes that an aggregate percentage can conceal.

“Include Z” means the native three-variable version of each method. PCMCI+ can select Z in its conditioning sets. LKIF estimates normalized information flow from a joint three-variable fit. GC compares nested equations for each target while retaining lagged Z in both equations. The comparison evaluates each method's final X–Y decision under these two information sets. Adding Z does not guarantee that the same covariates enter every test. A direction can also remain unresolved in a fit that detects the other arrow.

## Archive decisions

- Preserve the original system geometry, gain and delay annotations from archived 03. Preserve the pairwise/conditional contrast and the accurate baseline for each system and run.
- Replace the irregular pre-sampling and two-stage chronology generation with the active 02 one-step design. Do not import historical results or label their input conditions as compatible.
- Retire the archived 03_1 cross of simulated runs and uncertain observed-center packages. Single-step draws have no observed center. A future crossing of direct age draws would answer a different replication question.
- Retain the Z-only shape question from archived 03_2. The archived reported median realized errors were 52.5/29.9/22.5/6.2 years for C/L/E/J. The new comparison matches population RMS before causal fitting and reports the achieved production RMS.
- Leave the pairwise-only CCM diagnostics, full-network performance ranking, background memory sweeps and nonlinearity in the archive. The current comparison concerns what adding an observed Z does to the X–Y decision. Root 02 already studies CCM-LS on bivariate inputs.

The archive retains all three original scripts. [03](../data/archives/pre_shape_rebuild_20261123T183428057823Z/retired_entrypoints/03_check_common_driver.py) · [03_1](../data/archives/pre_shape_rebuild_20261123T183428057823Z/retired_entrypoints/03_1_check_process_chronology_cross.py) · [03_2](../data/archives/pre_shape_rebuild_20261123T183428057823Z/retired_entrypoints/03_2_check_driver_error_models.py)

The original design figure and reports resolve inside the matching historical figure and data tree. [Original system diagram](../data/archives/pre_shape_rebuild_20261123T183428057823Z/files/figures/03_check_common_driver/00_design_and_inputs.png) · [03 results](../data/archives/pre_shape_rebuild_20261123T183428057823Z/files/agent/03_common_driver_results.md) · [03_1 results](../data/archives/pre_shape_rebuild_20261123T183428057823Z/files/agent/03_1_process_chronology_cross_results.md) · [03_2 results](../data/archives/pre_shape_rebuild_20261123T183428057823Z/files/agent/03_2_driver_error_models_results.md)
