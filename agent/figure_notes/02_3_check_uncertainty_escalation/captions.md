# Figure captions: 02_3_check_uncertainty_escalation

Manuscript roles are notes only; all image files share one directory.

## 00_shape_design: Chronology-error shapes and J placements

[PDF](../../../figures/02_3_check_uncertainty_escalation/00_shape_design.pdf) | [PNG](../../../figures/02_3_check_uncertainty_escalation/00_shape_design.png) | Role: supplement

Uncertainty-envelope design at level 2. C is constant; L and E increase toward older ages; JA and JB have identical localized peak geometry at different predefined positions. All levels use these fixed geometries, changing only amplitudes. The displayed SD is the proposal envelope, not a hard error bound or the achieved RMS of an individual chronology. Magnitude matching is evaluated separately after the two chronology layers and order/coverage conditions. Aligned envelopes do not imply shared X/Y age-error realizations. Older ages are on the left. Source tables: data/processed/02_check_causal_pipeline/matched_shapes.

## 01_calibration_validation: Chronology magnitude calibration and holdout validation

[PDF](../../../figures/02_3_check_uncertainty_escalation/01_calibration_validation.pdf) | [PNG](../../../figures/02_3_check_uncertainty_escalation/01_calibration_validation.png) | Role: checks

Chronology-only magnitude calibration and independent validation, before fitting any causal method. The left panel divides achieved population member-to-truth RMS by the predefined target, after the uncertain-center/member layers and whole-curve order/coverage rejection. Crosses show calibration draws and circles show separate validation draws. JA/JB share an amplitude calibrated jointly, while their validation is shown separately. Error bars are one reported Monte Carlo standard error, not a confidence interval for a causal result. The right panel shows acceptance rates for the same draws. These relatively large calibration ensembles are distinct from the smaller production history/center blocks; individual production members and production package means need not equal the target exactly. No accepted chronology is rescaled, recentered on truth or selected based on causal results. Source tables: data/processed/02_check_causal_pipeline/matched_shapes.

## 02_chronology_magnitude_acceptance: Achieved chronology errors and acceptance

[PDF](../../../figures/02_3_check_uncertainty_escalation/02_chronology_magnitude_acceptance.pdf) | [PNG](../../../figures/02_3_check_uncertainty_escalation/02_chronology_magnitude_acceptance.png) | Role: checks

Preparation diagnostics for chronology packages from each record/history block, paired across shapes and levels. Points show observed-center RMS, package member-to-truth RMS and whole-curve acceptance; short marks combine package errors as the square root of the mean squared package RMS, with equal package weights. The dashed black line in the member panel is the predefined target, not an expected center-error line. X/Y packages are independent within a history; standard Gaussian streams are reused across shapes and levels, and accepted packages are reused across process forms and pair assignments. RMS summaries use the fixed analysis interval and retain mean timing offsets. Order and coverage rejection can change achieved magnitudes and shape, so proposal normalization alone is insufficient to establish matching. These diagnostics do not use causal outcomes to select or repair chronologies. Source tables: data/processed/02_check_causal_pipeline/matched_shapes.

## 03_chronology_layers: Observed centers and ordered chronology members

[PDF](../../../figures/02_3_check_uncertainty_escalation/03_chronology_layers.pdf) | [PNG](../../../figures/02_3_check_uncertainty_escalation/03_chronology_layers.png) | Role: checks

Chronology-layer examples for fixed history block 0 at level 2. Columns show independently generated X and Y packages; rows show C, L, E and the two J placements. The dotted black curve is the simulated uncertain observed center relative to the true ages. Grey curves are ordered accepted members generated around that center; the first accepted member is highlighted in the shape color. Members are not generated around the secretly known true ages. Positive error assigns an observation an older BP age. All panels share a vertical scale; concentration at matched overall magnitude produces larger local errors. Only the 29-1 kyr analysis interval is shown; generation and acceptance use the full support. Missing fixed packages: none. Source tables: data/processed/02_check_causal_pipeline/matched_shapes.

## 04_fixed_input_examples: Fixed generated and chronology-perturbed input examples

[PDF](../../../figures/02_3_check_uncertainty_escalation/04_fixed_input_examples.pdf) | [PNG](../../../figures/02_3_check_uncertainty_escalation/04_fixed_input_examples.png) | Role: checks

Fixed input examples from history 0, member 0 at level 2, with each system's accurate reference. The 15-10 kyr BP viewing interval and C-C, J A-A and J A-B cases were selected before inspecting causal outcomes; analysis still uses the full 29-1 kyr interval. Proxy values are unchanged at observation sites, and only their age coordinates and common-grid interpolation differ. X drives Y after one native 20-year step in the linear and nonlinear systems; the independent system has no cross-variable coupling. The same original 20-year observations are used in all cases, without preliminary thinning or measurement noise. The accompanying zero_error_identity.csv compares the saved accurate inputs with the cropped generated data. Generated records are read from data/processed/02_check_causal_pipeline/matched_shapes; case selection and input-file paths are recorded in the source directory's cases.csv. Missing saved example inputs: 0; no substitute case is chosen. Source tables: data/processed/02_3_check_uncertainty_escalation/matched_shapes.

## 05_pair_mismatch: Realized inter-record age mismatch and interpolation gaps

[PDF](../../../figures/02_3_check_uncertainty_escalation/05_pair_mismatch.pdf) | [PNG](../../../figures/02_3_check_uncertainty_escalation/05_pair_mismatch.png) | Role: checks

Finite-realization pair diagnostics at level 2. Each point represents one of 3 history/chronology blocks, combining 10 members. Repeated process-form rows are checked for exact agreement and counted only once, because the linear, nonlinear and independent systems reuse the same age packages. In panel a, each block's relative RMS is the square root of the mean squared member-wise inter-record error RMS. Black marks pool the blocks by the same root-mean-square operation, not by averaging their RMS values. Per-record population calibration and balanced A/B assignments do not force equal realized inter-record error in a small set of packages; these differences must remain visible when interpreting overlap and assignment contrasts. Panel b shows the largest saved interpolation gap across members separately for X and Y in each block. These are descriptive summaries of shared chronology draws, not independent-member error rates. The complete plotted values are saved in agent/figure_notes/02_3_check_uncertainty_escalation/pair_mismatch_summary.csv. Source tables: data/processed/02_3_check_uncertainty_escalation/matched_shapes.
