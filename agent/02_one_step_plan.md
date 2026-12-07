# Shape of uncertainty in the bivariate experiment

If two climate records have comparable overall dating error, does it matter
which parts of each record can be dated reliably? The single-stage 02 study
changes only the dates assigned to known climate signals. The known answers
are X driving Y in the linear and nonlinear systems and no connection in the
independent system. The **shape of uncertainty** describes how the size of
chronology uncertainty varies with true age along a record. The four
shapes are constant (C), linear (L), exponential (E) and localized (J).
The localized shape is evaluated at two window placements (JA and JB).
These give five settings for one record. The main comparison tests five X/Y
shape pairs. Two sensitivity scripts use four pairs each. The three scripts
together cover eleven distinct ordered pairs.

## What a chronology draw represents

Let $a_i$ be the true calendar age of sample $i$, in kyr BP. For each
record, run and repetition, draw a smooth, zero-mean Gaussian field
$z(a_i)$ with the original 500-year correlation length. Using the
prespecified local standard deviation $s(a_i)$, assign the date

$$
a_i^{*}=a_i+s(a_i)z(a_i).
$$

The same climate value now has a different age. Linearly interpolate X and Y
separately from their assigned dates back to the fixed 29–1 kyr BP grid
(1,401 points, 20 years apart). A proposed age curve must preserve the sample
order and cover the grid. Reject an invalid curve as a whole. Save each accepted proposal index and the
counts of order and coverage rejections. The raw climate equations, sample values, planted 20-year
delay and X/Y memory times of 500/200 years are the same in every comparison.
Zero-error inputs reproduce the original values exactly.

Normalize each uncertainty curve over the analysis interval. Keep its shape
and window placement fixed when setting its amplitude to reach 20 years
population RMS relative to the true ages. Pool squared errors over time and
accepted curves before taking the square root. For each of the five settings,
draw 1,024 calibration curves. Adjust the amplitude until the calibration RMS
is within 1% of the target. JA and JB share an amplitude calibrated across
both placements. Draw the experimental chronologies using the calibrated
amplitudes. Main Figure 03 reports their achieved RMS for each of the five settings.

## One main comparison and two sensitivity experiments

| Script and question | Controlled comparison | First outcome to read |
|---|---|---|
| [02 main](../02_check_causal_pipeline.py) · Does the shape of uncertainty affect recovery? | Both records have the same shape and placement (CC, LL, EE, JAJA or JBJB). | The number of analyses returning precisely the known graph, including the accurate-date reference. |
| [02_9 placement](../02_9_check_jitter_overlap.py) · Does the placement of jitter in the two records matter? | The same three 2.8-kyr windows occur at matching ages (JA–JA and JB–JB) or different ages (JA–JB and JB–JA). | Exact recovery in both groups and whether the observed difference recurs across runs. |
| [02_10 assignment](../02_10_check_jitter_assignment.py) · Does assigning jitter to the driver or response matter? | X has constant uncertainty and Y has jitter (C–JA, C–JB), or X has jitter and Y has constant uncertainty (JA–C, JB–C). | False Y → X arrows. Also inspect forward, reverse and unresolved counts and exact recovery by run. |

The pilot uses **three independent runs of each system** (linear, nonlinear
and independent), giving nine accurately dated X/Y pairs. Background
fluctuations change from run to run. At a given run number, all three systems
use the same fluctuations. For each setting in each run, the pilot draws ten
chronologies for X and ten for Y from separate random streams. Main Figure 03
therefore counts 60 single-record chronologies per row. The three systems
and all applicable shape pairs reuse these dates. Across settings for a
given run and record, reuse the same standardized proposals. Rejection can
change accepted proposal indices. Each ordered shape pair contributes 30
analyses per system (three runs, ten X/Y chronology pairs per run).
Pooling two window placements gives 60 analyses from 30 matched run/draw
combinations in this pilot. The draw count is set by `N_AGE_MEMBERS`.

The main script requests 459 inputs, including nine accurate references.
Each sensitivity script requests 369 inputs, again including the references.
JAJA and JBJB use the same inputs in the main and placement scripts.
Counting each distinct input once gives 990 re-dated inputs and nine accurate
references. PCMCI+, LKIF, Granger and CCM-LS use the same parameters in all
three experiments. Count every requested case and preserve unresolved, failed
and unavailable evidence. Within a run, the recovery fraction measures how
often changing the dates of the same simulated signals yields the correct
decision.

The [diagnostics script](../02_diagnose_causal_evidence.py) examines the
459 main inputs for variation across runs, changes in the native method scores,
CCM's timing screen and lag profiles. The two sensitivity scripts show their
own run-level comparisons. All four outputs trace back to the same pilot.

The [figure guide](02_one_step_figures.md) covers the design, interpolation,
timing mismatch, recovery and method diagnostics. The
[independent input audit](../data/benchmarks/one_step_shape_checks/prepared.json)
checks generated chronologies and the exact inputs given to the estimators.

## Varying the magnitude in 02_3

The magnitude experiment repeats the five matching X/Y pairs at 10, 20, 40 and 80 years RMS per record. At each target, the same single-stage generator adds a smooth date displacement to the true ages independently for X and Y. For each record and run, the shape geometry and underlying sequence of proposed fluctuations are held fixed across targets. Rejections can change which proposals are accepted. The study includes 450 re-dated X/Y inputs per target and nine accurate references, for 1,809 inputs. Its accurate references and its 450 inputs at 20 years match the completed main comparison. The other 1,350 require new fits. [Magnitude design and run guide](02_3_one_step_magnitude.md)

The previous [two-stage results](02_shape_study_results.md) remain available under the historical `matched_shapes/` directories.
