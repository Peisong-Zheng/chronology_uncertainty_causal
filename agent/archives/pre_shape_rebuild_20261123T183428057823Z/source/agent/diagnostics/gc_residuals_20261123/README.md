# Saved conditional Granger residual diagnostics for experiment 03

Date: 2026-11-23. Scope: the 192 original `03_check_common_driver` inputs, using only stored conditional GC residuals and stored X-Y decisions. There are no causal refits, new histories, chronology members, p values, or changes to the experiment. The proposed misdated-Z mechanism decomposition is not performed here.

## Main finding

The joint whiteness rejection has different meanings across chronology assignments. When only Z has uncertain ages, the largest additional residual autocorrelation is in the **Z equation**; X and Y residual correlations remain comparatively small. When X and Y have uncertain ages, their own equation residuals develop substantial lag-1 correlations. Thus the statement "all 180 uncertain inputs fail the joint whiteness check" is correct, but it does not establish that every directional X-Y test is equally affected, or that every retained arrow is wrong.

The table gives median residual correlations across the saved inputs, pooling both paired systems for a compact overview. Lag 1 is 20 years. These are descriptive correlation coefficients, not causal scores or significance thresholds.

| Chronology assignment | Inputs | Joint whiteness rejected | X lag-1 residual correlation | Y lag-1 residual correlation | Z lag-1 residual correlation |
|---|---:|---:|---:|---:|---:|
| Original uniform accurate ages | 6 | 0/6 | 0.003 | 0.001 | 0.009 |
| Irregular observations, accurate ages | 6 | 0/6 | 0.014 | 0.035 | 0.038 |
| Z only uncertain | 60 | 60/60 | 0.024 | 0.038 | 0.260 |
| X and Y uncertain | 60 | 60/60 | 0.251 | 0.275 | 0.041 |
| All three uncertain | 60 | 60/60 | 0.260 | 0.284 | 0.262 |

The contrast is also present within each of the three simulation realizations. For example, the six system-by-realization medians for Z's lag-1 residual correlation under Z-only uncertainty range from 0.246 to 0.283. These paired systems and reused chronology members must not be counted as independent histories.

Examining ten lags instead of only the first gives the same broad distinction:

| Chronology assignment | Median maximum absolute X autocorrelation | Median maximum absolute Y autocorrelation | Median maximum absolute Z autocorrelation | Median maximum absolute X-Y cross-lag correlation | Median maximum absolute cross-lag correlation involving Z |
|---|---:|---:|---:|---:|---:|
| Original uniform accurate ages | 0.039 | 0.031 | 0.050 | 0.058 | 0.066 |
| Irregular observations, accurate ages | 0.046 | 0.035 | 0.069 | 0.052 | 0.061 |
| Z only uncertain | 0.056 | 0.038 | 0.260 | 0.057 | 0.077 |
| X and Y uncertain | 0.251 | 0.275 | 0.072 | 0.065 | 0.077 |
| All three uncertain | 0.260 | 0.284 | 0.262 | 0.069 | 0.094 |

Each maximum is taken **within an input**, over lags 1 through 10, before taking the median across inputs. X-Y cross-lag maxima include both directions. Z-involving maxima include X-to-Z, Z-to-X, Y-to-Z, and Z-to-Y. A maximum over several correlations has a different sampling distribution from a single correlation; these numbers are used only to describe the scale of residual structure.

## Relationship to the saved X-Y decisions

Correct recovery retains neither X-Y arrow in the common-driver-only system, and retains only X-to-Y in the system with an additional direct effect. The following counts use all requested inputs. No conditional GC case here is failed, pending, unusable, or unresolved.

| Chronology assignment | Common driver only: correct X-Y state | Common driver plus direct X-to-Y: correct X-Y state |
|---|---:|---:|
| Original uniform accurate ages | 3/3 | 3/3 |
| Irregular observations, accurate ages | 3/3 | 3/3 |
| Z only uncertain | 28/30 | 30/30 |
| X and Y uncertain | 22/30 | 29/30 |
| All three uncertain | 26/30 | 28/30 |

For the common-driver-only system, the incorrect states are two Y-to-X-only cases under Z-only uncertainty; seven X-to-Y-only and one Y-to-X-only case under X-Y uncertainty; and three X-to-Y-only and one Y-to-X-only case when all three records are uncertain. For the direct-effect system, the three incorrect cases retain both arrows: one under X-Y uncertainty and two under all-record uncertainty.

The joint check therefore fails in many inputs that still recover the intended X-Y state. Conversely, small residual autocorrelations do not prove a directional test is calibrated: the two incorrect Z-only cases have X/Y lag-1 correlations around 0.012/0.021, whereas correct cases have medians around 0.023/0.034. This small comparison is descriptive; it does not establish an inverse relationship between residual autocorrelation and errors.

Within X-Y-uncertain common-driver-only cases, incorrect inputs have median X/Y lag-1 correlations of 0.260/0.275, versus 0.251/0.261 in correct inputs. The sizes overlap and the groups contain repeated members of three histories. They cannot support a calibrated diagnostic cutoff or a population-wide false-positive estimate.

The appropriate interpretation is that chronology perturbation and resampling can leave residual temporal structure under the fixed VAR(1) analysis, most visibly in equations for records whose ages were perturbed. The saved diagnostic locates that structure. It does **not** decompose the mechanism, establish which GC p values are invalid, quantify their calibration error, or justify changing the VAR order to improve results. All 192 saved fitted VAR systems are dynamically stable; stability and residual whiteness are different properties.

## Calculation and checks

For saved residuals `e`, source `s`, target `r`, and positive lag `k`, the diagnostic is

`corr(e_s[t-k], e_r[t])`, for `k = 1, ..., 10`.

This is Pearson correlation on the overlapping residual segments, with segment-specific centering and scaling. Same-variable entries describe residual autocorrelation; this normalization differs slightly from an ACF normalized by the full-series variance. Positive lag means the source residual precedes the target residual in physical time. The 1,400 residual rows correspond to native input rows 1 through 1,400 after fitting one lag; there are 1,399 to 1,390 overlapping pairs. Zero-lag cross-correlation is not used as evidence against whiteness.

The joint p values are the **existing** saved statsmodels adjusted Portmanteau checks through lag 10, evaluated against 0.05. No per-target hypothesis tests or new p values are added.

Validation covered every archive:

- Explicit VAR names and residual/fitted columns are `x, y, z`; row indices and finite lengths agree.
- `endog[1:] - fittedvalues` reproduces the complete stored VAR residual matrix exactly.
- All 1,152 stored directional full-model OLS residual vectors agree with their target's VAR residual column within numerical rounding; the largest absolute difference is `2.4869e-14`.
- SHA-256 hashes, sizes, and modification times of all 195 read source files were unchanged during the diagnostic.

The two systems share innovations and chronology packages within each simulation realization. Each uncertain condition contains three histories, two paired systems, and ten chronology members per history/system. Accurate conditions contain one input per history/system. Pooled medians and interquartile ranges are descriptive, not confidence intervals. Per-history summaries remain available.

## Files and rerun

Run from the project root:

```powershell
.\.venv\Scripts\python.exe -X utf8 agent/diagnostics/gc_residuals_20261123/check_saved_gc_residuals.py
```

The helper reads only `data/processed/03_check_common_driver/` and writes the following compact diagnostics to [the output directory](../../../data/benchmarks/gc_residuals_20261123/):

- [case_metrics.csv](../../../data/benchmarks/gc_residuals_20261123/case_metrics.csv): 192 complete input-level states and residual summaries.
- [lag_correlations.csv](../../../data/benchmarks/gc_residuals_20261123/lag_correlations.csv): 17,280 values covering every ordered equation pair and lag.
- [condition_summary.csv](../../../data/benchmarks/gc_residuals_20261123/condition_summary.csv): summaries separated by system and chronology assignment.
- [history_summary.csv](../../../data/benchmarks/gc_residuals_20261123/history_summary.csv): the same summaries separated by simulation realization.
- [outcome_summary.csv](../../../data/benchmarks/gc_residuals_20261123/outcome_summary.csv): descriptive summaries for correct/incorrect X-Y states within each system and assignment.
- [validation.json](../../../data/benchmarks/gc_residuals_20261123/validation.json): alignment, stored-fit agreement, and source-preservation checks.

No new figure is needed to interpret this small diagnostic. The saved original X-Y decision figures remain unchanged.
