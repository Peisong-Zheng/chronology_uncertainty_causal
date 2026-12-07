# Localized age uncertainty and intrinsic process memory

Both experiments use the single-stage chronology model from main 02. Each of the linear, nonlinear and independent systems has three independent runs. Each run supplies one accurate-date control and ten paired X/Y re-datings per uncertainty setting. X and Y receive independent age displacements. A run has the same simulated climate values across all its re-datings. The four estimators retain their main-study settings, including one lag for Granger causality. [Main design](02_one_step_plan.md)

## How widely is a fixed amount of dating error spread?

02_12 keeps the three window centers fixed for each placement, then changes the width of each window from 1.4 to 2.8 to 4.2 kyr. These windows cover 15%, 30% and 45% of the 29–1 kyr BP analysis interval. Recalibrating to 20 years RMS per record concentrates greater local errors into the narrow windows. Both records use placement A together or placement B together. The same-width comparison between placements shows how much the choice of window centers matters in these runs.

The 2.8-kyr windows, constant uncertainty (C/C) and accurate-date controls use the original main-study evidence. Each new width contributes 180 inputs, giving 639 X/Y inputs across the comparison. The two placements share the same climate runs and the same streams of proposed chronology fluctuations. [Experiment](../02_12_check_jitter_window_width.py)

Narrower windows produced larger local differences between the ages of X and Y. They also left a larger share of the record with little or no difference. The whole-record X–Y RMS gap stayed close to 28 years across the three widths. The table pools the two placements and counts each dated X/Y pair once across process forms. [Timing figure](../figures/02_12_check_jitter_window_width/00_how_window_width_redistributes_error.png) · [Measurements](figure_notes/02_12_check_jitter_window_width/relative_timing_summary.csv)

| Shape and window width | X–Y RMS gap within affected intervals (yr) | X–Y RMS gap across the record (yr) | Time with absolute gap above 20 yr |
|---|---:|---:|---:|
| Constant, whole record | 28.4 | 28.4 | 49.0% |
| J, 1.4 kyr | 71.0 | 27.5 | 9.2% |
| J, 2.8 kyr | 50.5 | 27.7 | 16.4% |
| J, 4.2 kyr | 41.3 | 27.7 | 22.0% |

Exact recovery stayed high under all three widths. Each J entry below counts correct graphs out of 60 requested analyses per system and method, pooling the two placements across the same three independent runs. The C/C column has 30 analyses. All four methods recovered all three accurately dated graphs for each system. [Recovery figure](../figures/02_12_check_jitter_window_width/01_exact_recovery_by_window_width.png) · [Directional counts by placement and run](figure_notes/02_12_check_jitter_window_width/directional_outcomes_by_placement_and_run.csv)

| Coupled system | Method | C/C | J 1.4 kyr | J 2.8 kyr | J 4.2 kyr |
|---|---|---:|---:|---:|---:|
| Linear | PCMCI+ | 8/30 | 60/60 | 58/60 | 55/60 |
| Linear | Liang–Kleeman | 23/30 | 60/60 | 58/60 | 57/60 |
| Nonlinear | PCMCI+ | 8/30 | 60/60 | 59/60 | 60/60 |
| Nonlinear | Liang–Kleeman | 22/30 | 60/60 | 59/60 | 58/60 |

In the linear system, PCMCI+ detected X → Y in all 60 analyses at every width. At the widest setting, two analyses added Y → X and three returned unresolved evidence, accounting for all five missed exact recoveries. Granger and CCM-LS recovered the true direction alone on all 60 analyses at every J width in both coupled systems. With independent X and Y, Liang–Kleeman recovered the empty graph in 56, 58 and 56 of 60 analyses as width increased. The other three methods recovered all 60 at each width. Spreading the same error over more of the record therefore had a clear effect on the timing mismatch and a smaller, method-dependent effect on graph recovery. The wider J support still covered less than half the record. These comparisons leave open how recovery changes with much broader coverage.

## Original three-setting process-memory pilot

The graded [CCM-LS memory study](02_13_ccm_memory_results.md) extends this earlier four-method experiment. The following figures and tables describe the original three settings.

02_13 uses the original X/Y memory times of 500/200 years, then shortens only Y to 40 years or only X to 100 years. In each setting the true directional delay is 20 years. Each setting has its own accurate-date reference, a constant shape in both records (C/C) and localized uncertainty at placement A in both records (JA/JA). Both uncertain settings target 20 years RMS per record. The 189 reference inputs come from main 02 and the two new settings contribute 378 inputs.

The three memory settings use the same standardized innovations and the same chronology draws. The long-run coupling gain and unforced background standard deviations stay fixed. Shortening Y increases the weight of the current input to Y through the relation between its autoregressive coefficient and the long-run gain. Changes in performance therefore describe a faster response at the same long-run gain. Accurate-date results for each setting show how much identification already changes before assigning any uncertain dates. [Experiment](../data/archives/02_13_three_setting_pilot_20261206T234033Z/02_13_check_process_memory.py) · [Generating equations](../SYSTEM_DESIGN.md)

For a quantitative check, the per-step coupling rose from 0.381 to 1.574 when Y memory was shortened and remained 0.381 when X memory was shortened. In the linear system we can subtract the independent Y trajectory generated with the same innovations to isolate the component driven by X. Its standard deviation, averaged across the three runs, was 3.29 in the reference, 3.76 with short Y and 2.27 with short X. The corresponding unforced Y standard deviations were 1.65, 1.64 and 1.65. These differences in the observed strength of the driven response matter when interpreting the methods. [Parameter and innovation checks](../data/processed/02_13_check_process_memory/one_step/process_and_innovation_checks.csv)

### Why short Y changes the CCM-LS decision

| System and memory | Accurate dates | C/C | JA/JA |
|---|---:|---:|---:|
| Linear, reference (500/200 yr) | 3/3 | 30/30 | 30/30 |
| Linear, short Y (500/40 yr) | 2/3 | 21/30 | 19/30 |
| Linear, short X (100/200 yr) | 3/3 | 30/30 | 30/30 |
| Nonlinear, reference (500/200 yr) | 3/3 | 30/30 | 30/30 |
| Nonlinear, short Y (500/40 yr) | 2/3 | 25/30 | 24/30 |
| Nonlinear, short X (100/200 yr) | 3/3 | 30/30 | 30/30 |

Each cell counts exact CCM-LS recoveries. CCM-LS correctly excluded both arrows in every independent case at all three memory settings. [Exact recovery](../data/archives/02_13_three_setting_pilot_20261206T234033Z/figures/02_13_check_process_memory/01_exact_recovery_against_accurate_dates.png) · [CCM screening stages](../data/archives/02_13_three_setting_pilot_20261206T234033Z/figures/02_13_check_process_memory/03_ccm_raw_and_lag_screened_directions.png)

With reference memory and accurate dates, all 100 library peaks in the reverse-direction test fell on the future side for each run of both coupled systems. This let the lag screen reject the reverse arrow. In the second run, shortening Y moved the median reverse-direction peak from +100 to +20 years. In the linear system 71 libraries now peaked on the future side and 29 at zero. The nonlinear counts were 83 and 17. The future fraction fell below the 90% screening criterion in both forms. Each still retained the true forward arrow, but the reverse direction became unresolved. The planted model delay remained 20 years throughout. [Reference peaks, linear run 2](../data/processed/02_13_check_process_memory/one_step/reference/lag/h1_linear_accurate_peaks.csv) · [Short Y, linear run 2](../data/processed/02_13_check_process_memory/one_step/short_y/lag/h1_linear_accurate_peaks.csv) · [Short Y, nonlinear run 2](../data/processed/02_13_check_process_memory/one_step/short_y/lag/h1_nonlinear_accurate_peaks.csv)

Within the short-Y linear system, the accurate-date graph was correct in runs 1 and 3 and unresolved in run 2. With C/C uncertainty, the three runs gave 6/10, 5/10 and 10/10 correct recoveries. Thus re-dating lost four correct decisions in run 1 and resolved five in run 2. The pooled change from 2/3 to 21/30 conceals these opposing responses. Under JA/JA the three runs gave 9/10, 1/10 and 9/10. Ambiguity about the reverse direction accounted for every missed exact recovery in both short-Y coupled systems. [Directional stages by run](../data/archives/02_13_three_setting_pilot_20261206T234033Z/agent/figure_notes/02_13_check_process_memory/ccm_stages_by_run_and_direction.csv)

### How the other methods respond

- **PCMCI+** recovered all three accurate-date graphs in each coupled system at every memory setting. Under C/C, shortening Y reduced exact recovery from 8/30 to 1/30 in the linear system and from 8/30 to 2/30 in the nonlinear system. In the short-Y linear C/C condition, 27/30 still retained X → Y, 19/30 reported Y → X and 10/30 had unresolved evidence. These events can overlap. JA/JA gave 21/30 exact linear and 25/30 exact nonlinear recoveries at short Y.
- **Granger causality** gave 19/30 exact linear recoveries under C/C at reference memory and again at short Y, versus 22/30 at short X. In the nonlinear system the corresponding counts were 20, 21 and 23. JA/JA gave 28–30 correct graphs in all coupled comparisons.
- **Liang–Kleeman** gave 23/30 exact linear recoveries under C/C at both reference memory and short Y, and 22/30 at short X. In the short-Y nonlinear system the accurate reference already gave 2/3 correct. With independent records, short Y gave 24/30 under C/C and 29/30 under JA/JA.

The accurate-date control changes the interpretation. In this pilot, short Y made reverse-direction CCM timing ambiguous even on accurate records. For PCMCI+, short Y preserved all accurate coupled decisions but sharply reduced exact recovery under C/C. These comparisons involve three independent climate runs per system. The ten re-datings within each run measure variability conditional on its climate values. [Directional changes](../data/archives/02_13_three_setting_pilot_20261206T234033Z/figures/02_13_check_process_memory/02_direction_changes_from_accurate_dates.png) · [Full counts](../data/archives/02_13_three_setting_pilot_20261206T234033Z/agent/figure_notes/02_13_check_process_memory/requested_outcomes.csv)

## Verification

The two studies share 189 main-study inputs. Across both, 738 new inputs were fitted using 32 workers and the original estimators. All inputs were independently reconstructed at all 1,401 grid points, and all source inputs, native outputs and CCM lag tables passed the evidence checks. All 2,556 method decisions in 02_12 and all 2,268 in 02_13 completed successfully. [Input audit](../data/benchmarks/width_memory_pilot/inputs.json) · [Native evidence audit](../data/benchmarks/width_memory_pilot/evidence.json)
