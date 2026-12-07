# Why the Granger curve rises in magnitude Figures 04 and 05

Both coupled systems have a true X → Y link and no reverse link. Across the four nonzero age-error levels, the production Granger test detected X → Y on every input. Exact recovery increased because the test reported Y → X less often. The median score for the true direction fell as the dates became less accurate. [Directional detections and score distributions](cc_directional_detections_and_scores.png)

## What is counted

Each system and level supplies 30 inputs per C/C, L/L, E/E, JA/JA or JB/JB pair across three simulation runs and ten paired age draws per run. The figure pools both jitter placements into a row of 60 inputs. The following totals pool all five pairs, so the two jitter placements together carry twice the weight of C/C. Each cell gives the number of exact graphs out of 150.

| System | 10 yr | 20 yr | 40 yr | 80 yr |
|---|---:|---:|---:|---:|
| Linear X → Y | 120 | 122 | 141 | 148 |
| Nonlinear X → Y | 127 | 130 | 142 | 147 |
| Independent X and Y | 149 | 145 | 139 | 129 |

At accurate dates all three runs of each coupled system gave X → Y alone. Under C/C, the linear system gave 14, 19, 29 and 29 exact graphs out of 30. The corresponding nonlinear counts were 16, 20, 29 and 28. Matching jitter gave 60/60 at all four levels in both coupled systems. Denominators include every requested case. All Granger fits completed and none had unresolved evidence. The original plot counts and both directional decisions are in the [figure table](../../figure_notes/02_3_check_uncertainty_escalation/pooled_outcome_counts.csv).

## Directional evidence in the original C/C inputs

The production test uses one lag (20 years), includes an intercept and tests each direction with the native statsmodels SSR F test at 0.05. Its score is the natural logarithm of restricted-model SSR divided by full-model SSR. The restricted prediction already includes the target's own preceding value. There are 1,400 usable response rows and identical degrees of freedom in every C/C fit. Here the nominal detection threshold is a score of 0.002751.

| System and direction | Median score at 10 yr | 20 yr | 40 yr | 80 yr |
|---|---:|---:|---:|---:|
| Linear, true X → Y | 0.1186 | 0.1059 | 0.0849 | 0.0515 |
| Linear, false Y → X | 0.003065 | 0.002043 | 0.000762 | 0.000279 |
| Nonlinear, true X → Y | 0.1030 | 0.0890 | 0.0685 | 0.0431 |
| Nonlinear, false Y → X | 0.002562 | 0.001608 | 0.000652 | 0.000355 |

The forward scores weaken but remain large enough for detection in every case. The much smaller reverse scores often cross the threshold. The nominal p values describe the decisions plotted here. The production joint residual whiteness test at ten lags rejected in all 30 C/C cases at each perturbed level in both systems.

## Controls on the original simulated signals

We used the same grid, records, interpolation function and native Granger wrapper as production. The checks below were designed after inspecting panel (c). They hold the three original process runs fixed. For the C/C inputs, matching draw numbers use identical proposal indices across all levels for both records. Chronology rejection therefore cannot account for the C/C pattern. Some E and jitter curves at 80 years do change proposal indices.

**Shared rigid shifts expose an interpolation effect.** Shift every date in both records by the same amount, then interpolate both records to the 20-year grid. Their relative timing is preserved everywhere. With a common shift of 0, 5, 10 or 20 years, GC(1) reports false reverse arrows in 0, 3, 3 and 0 of the three linear runs, respectively. The corresponding nonlinear counts are 0, 2, 3 and 0. At half a grid step, each interpolated value averages two neighbouring observations. Adjacent grid values now share an original observation. This changes what the previous X already explains about the next X, allowing the previous Y to contribute to its prediction. A whole-step displacement samples original values again. A rigid shift is an illustrative control on the regridding operation, separate from the variable error curves used in the main experiment.

**Giving both records the same variable dates isolates the effect of their disagreement.** For each actual C/C draw, keep the X dates and assign them to Y as well. The X input remains numerically identical to production. Repeat using the Y dates for both to check dependence on the choice of record. The table counts false Y → X detections out of 30 in every cell.

| Clock assignment under GC(1) | 10 yr | 20 yr | 40 yr | 80 yr |
|---|---:|---:|---:|---:|
| Linear, separate dates (production) | 16 | 11 | 1 | 1 |
| Linear, both use X dates | 20 | 18 | 17 | 18 |
| Linear, both use Y dates | 20 | 19 | 17 | 19 |
| Nonlinear, separate dates (production) | 14 | 10 | 1 | 2 |
| Nonlinear, both use X dates | 14 | 13 | 10 | 13 |
| Nonlinear, both use Y dates | 15 | 14 | 12 | 10 |

Shared smooth warping still allows spurious reverse prediction. The pronounced decline in reverse detections at higher levels occurs when the two records have separate dates. Using the two shared-date controls also checks the result against both available marginal date curves.

**Different parts of a misaligned record can contribute opposite signs to the same regression.** For each input, remove the linear prediction from the previous X value from both the current X and the previous Y. The correlation of the two remaining series is the signed reverse partial correlation, $r$. Its magnitude determines the one-lag score, $-\log(1-r^2)$. The signs of the two residuals at each time determine whether that time point increases or decreases $r$. We divided these contributions into three groups using the effective true ages of X and Y at the previous grid time. These ages use the same interpolation weights as the observations.

In linear C/C at 10 years, 84% of the paired grid times fall within one true sampling step of each other, and mean case $r$ is −0.058. At 80 years, on average 43% sample Y more than one step later than X, 44% sample Y more than one step earlier, and 13% lie within a step. These groups respectively contribute +0.040, −0.022 and −0.006 to the mean case $r$, leaving +0.012. In nonlinear C/C the corresponding sum is +0.037 − 0.022 − 0.007 ≈ +0.009 (before rounding). The sum was computed separately within each input before averaging over draws and runs. A group's contribution is weighted by its share of all time points. This is an accounting of the fitted reverse association, not an independent causal effect of a time segment. [Signed contributions](reverse_contributions.csv) · [Calculation and checks against the native tests](decompose_reverse_association.py)

**Changing the predictive history changes the result.** We kept the production input files fixed and tested a second-order model. This adds both variables' second lags and jointly tests the proposed source at 20 and 40 years. In linear C/C, the false reverse counts become 3, 3, 10 and 24 out of 30. Nonlinear C/C gives 5, 2, 11 and 21. All 30 true forward arrows remain detectable at each level in both systems. Accurate dates under GC(2) already give one reverse detection in three nonlinear runs and none in the three linear runs. This comparison establishes dependence on the conditioning history. It does not locate a reverse causal effect at 40 years.

## Scope and reproduction

At the 20-year level, run 1 supplies 25 of the 28 reverse detections in the linear system and 19 of the 20 in the nonlinear system across all five pairs. The system forms use the same innovations and dates at a given run number. The three simulation runs set the independent process replication. The results describe the specified observation pipeline, delay, one-step predictor and simulated histories. They give no general reason to expect higher accuracy when dating uncertainty increases.

Run `.\.venv\Scripts\python.exe agent/diagnostics/02_3_granger_age_error/check_clock_and_lag.py` from the repository root. The script verifies the original C/C and accurate-date scores, p values and arrows in both directions against the committed fits before writing its [case-level results](clock_and_lag_checks.csv). For the rigid-shift control, the target column identifies the accurate-date source records and the shift column gives the imposed displacement. All counterfactual fits are confined to this diagnostic directory. [Production test](../../../toolbox/causal.py) · [Statsmodels description of the test](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.grangercausalitytests.html)
