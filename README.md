# Chronology uncertainty and causal inference

The [paper figure script](make_figures.py) assembles the article graphics in [figures/make_figures](figures/make_figures/). When an experiment re-exports a figure used in the article, the [synchronization script](sync_manuscript_figures.py) refreshes its manuscript PDF. See the [manuscript build instructions](Manuscript/README.md#rebuilding-the-article-figures).

The active experiment asks how the **shape of uncertainty** affects causal inference when the overall age error is comparable. Here, the shape of uncertainty means how the size of the possible age error varies along a record, from younger to older samples. The experiment tests where the uncertainty concentrates, whether the reliably dated intervals overlap in X and Y, and which record has the localized uncertainty.

The main comparison and the sensitivity tests below compare accurately dated records with records re-dated at a target of 20 years RMS per record. The magnitude comparison varies that target. [Design](agent/02_one_step_plan.md) · [Results](agent/02_one_step_results.md) · [Figure guide](agent/02_one_step_figures.md) · [System equations](SYSTEM_DESIGN.md)

| Entry point | Scientific question or purpose | Pilot X/Y inputs |
|---|---|---:|
| [02 · Change the shape of uncertainty at fixed RMS error](02_check_causal_pipeline.py) | How does recovery change across constant, linear, exponential and localized uncertainty when X and Y have the same shape and placement? | 459 |
| [02_3 · Increase the RMS age error](02_3_check_uncertainty_escalation.py) | For those same shape pairs, how does recovery change at 10, 20, 40 and 80 years RMS per record? | 1,809 total, including all 459 main inputs |
| [02_3_1 · Explain false Granger arrows and vary the predictive history](02_3_1_check_granger_order_sensitivity.py) | Why does one-lag exact recovery rise, and how does adding a second lag change the contrast between shapes on identical records? | Reuses all 1,809 magnitude inputs and GC(1) decisions |
| [02_9 · Align or separate the jitter intervals in X and Y](02_9_check_jitter_overlap.py) | With jitter in both records, does recovery depend on whether the same three intervals in X and Y are uncertain? | 369 |
| [02_10 · Move jitter from the driver to the response](02_10_check_jitter_assignment.py) | Does a method report a false reverse arrow more often with jitter in X or in Y, when the other record has constant uncertainty? | 369 |
| [02_11 causal lag sensitivity](02_11_check_causal_lag_sensitivity.py) | Compare C/C and JA/JA at true delays of 20 and 40 years on the same grid. Figure 01 reuses main 02 at 20 years (GC(1), LKIF(5)) and uses GC(2) and LKIF(2) at 40 years. Each delay has its own accurate-date baseline. | 126, including 63 main inputs |
| [02_12 · Change the duration of localized age uncertainty](02_12_check_jitter_window_width.py) | At 20 years RMS per record, how does recovery change when three windows cover 15%, 30% or 45% of the record? The two placements, accurate dates and constant uncertainty provide comparisons. | 639, including 279 main inputs |
| [02_13 · Vary process memory for CCM-LS](02_13_check_process_memory.py) | Does memory help CCM reconstruct the driver, resolve the direction, or both? Five memory levels shorten X alone, Y alone, or both together. Each setting has its own accurate-date control. | 2,457 CCM fits, including 567 existing fits |
| [02 diagnostics · Explain the arrows reported by the main comparison](02_diagnose_causal_evidence.py) | Inspect PCMCI+ recovery by simulation run, how each directional score shifts after re-dating, and which raw CCM detections pass the lag check. | Reads the 459 main inputs |

The [window-width and three-setting pilot results](agent/02_12_13_sensitivity_results.md) and the [graded CCM memory comparison](agent/02_13_ccm_memory_results.md) give the paired designs, figures and numerical results.

The fixed-magnitude pilot includes 999 distinct inputs and 3,996 method decisions across the main comparison and the two jitter tests. The nine accurate references appear in each study. The main comparison and the overlap test also share 180 re-dated inputs with identical jitter placement in X and Y. The [magnitude study guide](agent/02_3_one_step_magnitude.md) records the separate four-level experiment, its current fit coverage, and how to launch it.

## Three-variable experiments

The three-variable experiments ask whether including a dated common driver Z helps recover the direct relationship between X and Y. [03](03_check_common_driver.py) compares which records are re-dated. [03_1](03_1_check_driver_uncertainty_shape.py) compares the shape of uncertainty in Z at a common target of 20 years RMS. Both use one-step re-dating of uniformly sampled records and share exact native fits for identical inputs. [Design and archive decisions](agent/03_one_step_design.md) · [Results and figure guide](agent/03_one_step_results.md)

## Run or redraw

Use the pinned Windows environment. The main script tests five ordered X/Y pairs, C/C, L/L, E/E, JA/JA and JB/JB. JA and JB place the same three jitter intervals at different ages. Each sensitivity script defines its own comparisons and imports the shared scientific settings from the main script. The lag sensitivity study uses the main experiment's prepared chronology draws for both delays.

The pilot uses **three independent runs of each system** (linear, nonlinear and independent). The background fluctuations change from run to run. At the same run number, all three systems use the same fluctuations to make their results comparable. For each setting in main Figure 03, the pilot draws ten chronologies for X and ten for Y per run, giving 60 distinct single-record chronologies. All three systems reuse these dates. The pilot draw count is set by `N_AGE_MEMBERS` in `02_check_causal_pipeline.py`.

```powershell
.\.venv\Scripts\python.exe -X utf8 02_check_causal_pipeline.py --prepare-only
.\.venv\Scripts\python.exe -X utf8 agent/run_experiment.py
.\.venv\Scripts\python.exe -X utf8 02_check_causal_pipeline.py --figures-only
.\.venv\Scripts\python.exe -X utf8 02_9_check_jitter_overlap.py
.\.venv\Scripts\python.exe -X utf8 02_10_check_jitter_assignment.py
.\.venv\Scripts\python.exe -X utf8 02_11_check_causal_lag_sensitivity.py
.\.venv\Scripts\python.exe -X utf8 02_diagnose_causal_evidence.py
```

The launcher runs the main comparison with 32 outer workers and one numerical thread per worker. The experimental scripts support `--prepare-only` and `--figures-only`. For 02_11, prepare main 02 to copy its verified age draws, and fit main 02 to supply the 20-year panel. The 40-year panel reads its own native fits, including a separate archive for the adjusted LKIF order. Run one writer per output directory.

The standalone 02_3_1 sensitivity script reads the completed magnitude study. Its default command fits the second-order Granger models and resumes from its own per-case archives. Use `--figures-only` to redraw an existing run. [Results and figure guide](agent/02_3_1_granger_order_results.md)

After completing main 02, run `.\.venv\Scripts\python.exe -X utf8 agent/run_experiment.py 02_13_check_process_memory.py` for the CCM-LS memory sweep. It resumes individual fits in `data/processed/02_13_check_process_memory/ccm_memory_sweep/`. Run the entry point directly with `--figures-only` to regenerate its curves from saved evidence.

For a fixed-order comparison across delays, the original 02_11 pilot retains both arms with GC(2) and LKIF(5). A separate LKIF diagnostic fitted orders two through five to every input. Figure 01 records the source of each plotted decision and uses only placement A from the main experiment's pooled jitter row. [Figure 01 decisions and sources](agent/figure_notes/02_11_check_causal_lag_sensitivity/recovery_by_case_and_source.csv) · [Original fixed-order pilot](data/processed/02_11_check_causal_lag_sensitivity/paired_lags/states.csv) · [LKIF order comparison](agent/diagnostics/02_11_lkif_lag_order/recovery_by_order.csv)

To run or resume only the four-level experiment, use the following command from the project root. The launcher writes a log and keeps Windows awake while the script runs.

```powershell
.\.venv\Scripts\python.exe -X utf8 agent/run_experiment.py 02_3_check_uncertainty_escalation.py
```

## Data and figures

- Active main data and progress are in `data/processed/02_check_causal_pipeline/shape_comparison/`. The two sensitivity studies use `data/processed/<script_stem>/one_step/`. Each contains its own inputs, native evidence and summaries. Per-case receipts under `fit_reuse/` identify imported evidence.
- The previously integrated 999-input study is preserved in `data/processed/02_check_causal_pipeline/one_step_shapes_v2/`. Its original figures, captions and code are in the [split archive](data/archives/integrated_02_before_sensitivity_split_20261203T222230Z/SPLIT.md).
- The preceding single-stage pilot, including its historical separate test, is preserved in `data/processed/02_check_causal_pipeline/one_step_shapes/`.
- Previous two-stage main data: `data/processed/02_check_causal_pipeline/matched_shapes/`.
- Active 02_3 single-step data and [run status](data/processed/02_3_check_uncertainty_escalation/one_step_magnitude/run_status.json) are in `data/processed/02_3_check_uncertainty_escalation/one_step_magnitude/`. The former two-stage data remain under `matched_shapes/`; the [snapshot](data/archives/two_step_02_3_before_one_step_20261203T230309Z/ARCHIVE.md) preserves their source and figures.

Numbered PDF and captioned PNG pairs are under `figures/<script_stem>/`. The [figure notes](agent/figure_notes/README.md) link to their captions and quantitative tables. Independent input and native-output checks for the single-stage study use `agent/verify_one_step_study.py` (`--full` verifies completed fits). The [archive index](ARCHIVE_INDEX.md) links the two-stage figures and the earlier sensitivity studies.
