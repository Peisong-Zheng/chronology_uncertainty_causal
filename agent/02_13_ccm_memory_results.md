# Does long process memory explain the high CCM-LS recovery in main 02?

Main 02 often recovered the complete coupled graph on every re-dating. Three observations help explain that outcome. Can the states of Y reconstruct X? Does the timing of that reconstruction support X → Y? Can the same procedure also exclude Y → X? Exact recovery requires the correct forward arrow and a resolved absence of the reverse arrow.

**X and Y memory contributed in different ways in this pilot.** Long X memory increased forward reconstruction skill, while many shorter-X settings still returned exactly the correct graph. Long Y memory helped resolve the reverse test. A short-memory Y could retain a strong forward reconstruction yet leave the false reverse direction unresolved, even on accurately dated records. The curves compare the two changes separately and then shorten both memories together.

## Paired design

X and Y have reference intrinsic memory times of 500 and 200 years. We used five fractions of those times on three paths. The coupled linear and nonlinear systems have a 20-year physical delay on a 20-year sampling grid. The independent system supplies a known empty graph at every setting. All three paths share the same reference.

| Fraction of reference memory | Shorten X alone (X/Y, yr) | Shorten Y alone (X/Y, yr) | Shorten both (X/Y, yr) |
|---:|---:|---:|---:|
| 100% | 500/200 | 500/200 | 500/200 |
| 60% | 300/200 | 500/120 | 300/120 |
| 40% | 200/200 | 500/80 | 200/80 |
| 20% | 100/200 | 500/40 | 100/40 |
| 10% | 50/200 | 500/20 | 50/20 |

The joint path tests what happens when neither record retains its long reference memory. The lowest Y memory lasts one sampling interval. These choices span the two earlier endpoints and add observations on both sides of them. The sweep was motivated by the earlier pilot and uses its same three independent runs per system.

Each memory setting has its own accurate-date control. Every run is also re-dated ten times under constant uncertainty on both records (C/C), and ten times under localized uncertainty at placement A on both records (JA/JA). Each shape targets 20 years RMS per record. The same run, standardized innovations, chronology draws, estimator seeds and lag libraries are paired across memory settings. Point estimates use the 29–1 kyr BP analysis interval. A case contributes once per setting even where lines share the reference endpoint.

There are 13 distinct memory settings with 189 X/Y inputs each. The 189 reference CCM fits are read directly from main 02, and 378 fits from the two shorter-memory settings are read from the previous 02_13. The remaining 1,890 inputs each receive one bidirectional native CCM-LS fit. The test uses the main embedding, a library of 300 points, ten original libraries per direction, 100 cut-and-swap surrogates and 100 paired libraries across 31 lag positions. [Entry point](../02_13_check_process_memory.py) · [Earlier pilot](02_12_13_sensitivity_results.md) · [Per-case sources](../data/processed/02_13_check_process_memory/ccm_memory_sweep/cases.csv)

## What changes when only the driver forgets more quickly?

With Y memory fixed at 200 years, shorter X memory steadily reduced forward reconstruction skill in both coupled systems. The table shows C/C at 20 years RMS, with exactly the same dates used across the five settings. Skill is the average zero-lag correlation between X and the reconstruction of X from Y. All finite successful scores contribute, regardless of their significance.

| X memory (yr) | Linear forward ρ | Linear exact recovery | Nonlinear forward ρ | Nonlinear exact recovery |
|---:|---:|---:|---:|---:|
| 500 | 0.671 | 30/30 | 0.620 | 30/30 |
| 300 | 0.588 | 30/30 | 0.559 | 30/30 |
| 200 | 0.501 | 30/30 | 0.470 | 30/30 |
| 100 | 0.347 | 30/30 | 0.339 | 30/30 |
| 50 | 0.228 | 29/30 | 0.208 | 30/30 |

The same loss of skill occurred with accurate dates. Linear ρ fell from 0.663 to 0.193, and nonlinear ρ fell from 0.610 to 0.162. Both systems nevertheless recovered the correct graph in all three accurately dated runs at every X memory. The single missed linear C/C case at 50 years passed the forward surrogate test but had an unstable sign for the forward peak. These results show how a binary outcome near 100% can conceal a large reduction in reconstruction skill. [Graph recovery](../figures/02_13_check_process_memory/00_exact_recovery_along_memory_sweeps.png) · [Reconstruction and reverse timing](../figures/02_13_check_process_memory/01_forward_reconstruction_and_reverse_timing.png)

## What changes when only the response forgets more quickly?

With X memory fixed at 500 years, shortening Y improved forward reconstruction skill in every step of both coupled sweeps. At the shortest settings the lag screen often could not exclude Y → X. The score and the final direction therefore moved in opposite directions.

| Y memory (yr) | Linear forward ρ, C/C | Linear exact, accurate | Linear exact, C/C | Linear exact, JA/JA | Nonlinear exact, C/C |
|---:|---:|---:|---:|---:|---:|
| 200 | 0.671 | 3/3 | 30/30 | 30/30 | 30/30 |
| 120 | 0.733 | 3/3 | 30/30 | 30/30 | 30/30 |
| 80 | 0.773 | 3/3 | 30/30 | 30/30 | 29/30 |
| 40 | 0.823 | 2/3 | 21/30 | 19/30 | 25/30 |
| 20 | 0.859 | 0/3 | 2/30 | 2/30 | 4/30 |

At Y memory of 20 years, the true forward arrow survived in every accurate and re-dated coupled case. For linear C/C the reverse direction remained unresolved in 28/30 cases and was rejected in the other two. No reverse arrow was reported. On accurate linear records the 100 reverse library peaks all fell on the future side in each reference run. At 20 years the respective future counts were 52, 27 and 84. In run 2, 43 peaks fell at zero and 30 on the past side. None of the three runs met the per-input 90% requirement for a stable future peak. This loss of directional separation was already present with the correct ages. [Example reverse and forward peaks, accurate run 2](../data/processed/02_13_check_process_memory/ccm_memory_sweep/y_20/lag/h1_linear_accurate_peaks.csv)

Comparing the same run before and after re-dating isolates changes in the decision induced by the dates. At Y memory of 40 years, the three linear runs had accurate outcomes of correct, unresolved and correct. Their C/C results were 6/10, 5/10 and 10/10 correct. Re-dating lost four correct outcomes from run 1 and gained five from run 2. Pooling gives 21/30 compared with 2/3 accurate, obscuring that the dates changed decisions in opposite directions. [Within-run curves](../figures/02_13_check_process_memory/02_redating_within_each_run_as_y_memory_changes.png) · [Paired gains and losses](figure_notes/02_13_check_process_memory/paired_redating_changes_by_run.csv)

## What changes when both records forget more quickly?

| X/Y memory (yr) | Linear exact, accurate | Linear exact, C/C | Linear exact, JA/JA | Nonlinear exact, C/C |
|---|---:|---:|---:|---:|
| 500/200 | 3/3 | 30/30 | 30/30 | 30/30 |
| 300/120 | 3/3 | 30/30 | 30/30 | 30/30 |
| 200/80 | 3/3 | 30/30 | 30/30 | 30/30 |
| 100/40 | 3/3 | 25/30 | 29/30 | 26/30 |
| 50/20 | 2/3 | 8/30 | 9/30 | 8/30 |

At 100/40 years all three accurate runs were correct in each coupled system. Re-dating introduced reverse-direction ambiguity, more often under C/C than JA/JA in these runs. At 50/20 years the two coupled systems each gave 2/3 correct on accurate dates, 8/30 under C/C and 9/30 under JA/JA. This comparison identifies a further contribution from the assigned ages beyond the ambiguity already present on accurate dates. In the linear C/C case, the two originally correct runs lost 16 of their 20 exact decisions, while the originally unresolved run gained four among its ten re-datings. [Full counts across all settings](figure_notes/02_13_check_process_memory/ccm_outcomes_by_memory.csv)

Across all settings and dates in the two coupled systems, every one of the 1,638 forward tests passed the raw surrogate screen. The lag screen retained X → Y on 1,637 cases. The false reverse arrow was never called, but 246 reverse tests remained unresolved. These counts distinguish recovery of a known link from the stronger requirement to resolve the complete graph. In the independent control, 812/819 inputs returned the empty graph. Six had unresolved evidence and one independent control input at 100/40 years under C/C produced a false Y → X. These are descriptive counts over inputs sharing three independent climate runs per system. [Independent control](figure_notes/02_13_check_process_memory/independent_control_by_memory.csv)

## Why X and Y memory can affect different parts of CCM

In both coupled models, the component of Y driven by X has the form

$$
Y_t^{(X)} = K(1-a_Y)\sum_{j=1}^{\infty} a_Y^{j-1} g(X_{t-j}),\qquad
a_Y=\exp(-20/T_Y),\qquad K=4.
$$

This is the stationary form of the recurrence; the simulation warms up from its initial conditions. The first input always arrives after one 20-year step. With shorter Y memory, more of the response comes from the most recent X input. The mean age of the contributing inputs, using their normalized weights, is \(20/(1-a_Y)\) years. It falls from about 210 years at \(T_Y=200\) to 51 years at \(T_Y=40\) and 32 years at \(T_Y=20\). This quantity describes the model weights. CCM estimates its peak position from the simulated data.

Shortening X changes how much information earlier X values carry about its present state. Shortening Y changes how far into X's past the response draws, and changes the per-step coupling required to preserve the long-run gain. Both can alter zero-lag reconstruction skill and the sign of the optimal time shift. The analysis measures these separately. [Process equations](../SYSTEM_DESIGN.md) · [Realized driven and background variability](../data/processed/02_13_check_process_memory/ccm_memory_sweep/process_and_innovation_checks.csv)

With the paired innovations we can subtract the corresponding independent Y series from the coupled Y series and measure the driven component. The table gives its standard deviation divided by the standard deviation of the independent Y, averaged over runs. At fixed long-run gain, shortening X alone weakened the driven component relative to background variability, shortening Y alone strengthened it, and shortening both together approximately preserved the ratio.

| System | Reference 500/200 | X only 50/200 | Y only 500/20 | Both 50/20 |
|---|---:|---:|---:|---:|
| Linear | 2.00 | 1.07 | 2.33 | 2.07 |
| Nonlinear | 1.88 | 1.04 | 2.28 | 2.06 |

## Reading and reproducing the figures

1. [Exact recovery](../figures/02_13_check_process_memory/00_exact_recovery_along_memory_sweeps.png) shows how often the complete coupled graph was recovered. Read one column at a time. Moving from right to left shortens the indicated memory. Compare the dated curves with the accurate-date curve at the same horizontal position.
2. [Forward skill and reverse ambiguity](../figures/02_13_check_process_memory/01_forward_reconstruction_and_reverse_timing.png) explains the linear results. The upper row measures the forward reconstruction; the lower row counts cases with unresolved reverse timing. The summary table includes the corresponding nonlinear measurements.
3. [Re-dating the same run](../figures/02_13_check_process_memory/02_redating_within_each_run_as_y_memory_changes.png) separates the three runs along the Y-only branch. The black marker is one accurate-date decision per run. The colored markers summarize ten re-datings of that run.
4. [Run 2 recovery curves with uncertainty intervals](../figures/02_13_check_process_memory/03_run2_individual_redating_draws.png) reproduces Figure 02b and 02e with vertical 95% Wilson intervals for the fraction of ten re-datings that recover X → Y alone. Each interval describes repeated re-dating of one fixed pair of records at one memory setting. At Y memory of 40 years, accurate dates leave the reverse direction unresolved in both systems. In the linear system, exact recovery is 5/10 under C/C and 1/10 under JA/JA. The corresponding counts in the nonlinear system are 6/10 and 5/10.

All 2,457 requested CCM fits completed with zero failed fits. An independent check reconstructed every 1,401-point X/Y input and verified the two directions of every fit against its native output, including the surrogate evidence and 491,400 directional library curves at 31 shifts. It also checked the 117 pooled table rows, 351 run-level rows and 234 within-run comparisons. [Input checks](../data/benchmarks/ccm_memory_sweep/input_reconstruction.json) · [Native evidence](../data/benchmarks/ccm_memory_sweep/native_and_summary.json) · [Figure count checks](../data/benchmarks/ccm_memory_sweep/figure_summary_check.json)
