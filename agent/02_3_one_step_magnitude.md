# Bivariate chronology uncertainty across four magnitudes

02_3 asks how the ability to recover a known X–Y relationship changes as the same shape of uncertainty grows. At each magnitude both records receive the same shape and placement. The five ordered pairs are C/C, L/L, E/E, JA/JA and JB/JB. The separate 02_9 and 02_10 studies test moving jitter between intervals or between records. [Entry point](../02_3_check_uncertainty_escalation.py) · [Model and fixed-magnitude comparison](02_one_step_plan.md)

## What changes between levels

Each direct chronology draw adds one smooth, age-dependent displacement to the true sample ages. The target RMS error of an individual record over 29–1 kyr BP is 10, 20, 40 or 80 years. The original samples are 20 years apart. The four targets therefore span half a sample interval to four intervals. Signal values, sampling, model parameters, grid, methods and jitter locations are shared with main 02. Accurate dates give one reference for each run and system.

Each level calibrates the displacement amplitudes using separate draws and the same RMS definition as 02. The experimental draws then use independent X and Y random streams. The levels share the same sequence of proposed random fields for a given run and record. A proposal that reverses sample order or fails to cover the analysis grid is rejected as a whole. At 80 years, 23 of 323 production proposals were rejected for ordering before obtaining the 300 requested single-record curves. All 300 proposals were accepted at each lower level. Consequently, matching draw numbers across levels can correspond to different accepted proposals. Each package records the candidate indices.

## Pilot preparation

Three runs of each of three systems, five shape pairs and ten paired chronology draws yield 450 re-dated X/Y inputs at each magnitude. The three systems share the same dates within each run. The table records the state **before the unattended fit**. For current counts see the [run status](../data/processed/02_3_check_uncertainty_escalation/one_step_magnitude/run_status.json).

| Target RMS per record (yr) | Achieved single-record RMS across the five settings (yr) | Prepared inputs | Fits available at preparation |
|---:|---:|---:|---:|
| 0 | 0 | 9 | 9 |
| 10 | 9.83–10.01 | 450 | 0 |
| 20 | 19.65–20.02 | 450 | 450 |
| 40 | 39.30–40.03 | 450 | 0 |
| 80 | 79.75–80.90 | 450 | 0 |

Independent reconstruction checked all 1,809 estimator inputs. For accurate dates and the 20-year level, it also checked the actual input hashes and all 459 imported fits against the current single-step main study, including native evidence, CCM lag profiles and peaks, and directional rows. The prior two-stage dataset is archived separately. [Prepared-data audit](../data/benchmarks/one_step_magnitude_checks/prepared.json) · [RMS measurements](figure_notes/02_3_check_uncertainty_escalation/achieved_record_and_pair_rms.csv)

## Run, resume and inspect

Run this command in PowerShell from the project root. It selects 02_3 alone, writes a timestamped console log under `data/logs/`, and keeps Windows awake while the terminal runs. It uses 32 outer workers with one numerical thread each. After an interruption, the same command resumes from committed cases.

```powershell
.\.venv\Scripts\python.exe -X utf8 agent/run_experiment.py 02_3_check_uncertainty_escalation.py
```

To inspect the saved figures without fitting, use the first command below. After the four-level fit finishes, use the second to verify all native files and final summaries.

```powershell
.\.venv\Scripts\python.exe -X utf8 02_3_check_uncertainty_escalation.py --figures-only
.\.venv\Scripts\python.exe -X utf8 agent/verify_one_step_magnitude.py --full
```

Figures 00–03 show the shapes, measured RMS errors, individual date shifts and fit coverage. At full coverage, Figures 04–06 show recovery versus magnitude for the linear, nonlinear and independent systems. Within each panel the denominator includes every requested case. The companion tables retain individual pair and run counts, both arrow directions, unresolved evidence and failed fits. [Caption catalogue](figure_notes/02_3_check_uncertainty_escalation/captions.md)

The completed Granger investigation for Figures 04c and 05c traces the increase in exact recovery to fewer reverse detections and examines how interpolation, relative dating and model order affect it. [Investigation and diagnostic figure](diagnostics/02_3_granger_age_error/README.md)

The companion 02_3_1 experiment extends the order comparison to every magnitude-study input, with a separate accurate-date reference for each order and an independent-system control. [Sensitivity study and figures](02_3_1_granger_order_results.md)
