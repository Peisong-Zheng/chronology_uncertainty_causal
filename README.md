# Chronology uncertainty and causal inference

The active experiment asks how the shape of chronology uncertainty changes
causal evidence at comparable overall error magnitude. It separates temporal
concentration, overlap of reliable intervals, and assignment to X versus Y.

The [experiment plan](agent/02_shape_study_plan.md) defines the 11 pairings,
matched RMS levels, repetition, methods, contrasts and figure roles.
The [system design](SYSTEM_DESIGN.md) describes the unchanged generating systems.
Previous experiments and all pre-change files are preserved through the
[archive index](ARCHIVE_INDEX.md).

The 23 November 2026 main pilot is complete: 999 inputs, 3996 method results
and 7992 directional rows, with no failed or pending method cases. See
[the results](agent/02_shape_study_results.md) and
[the figure and caption catalogue](agent/figure_review/09_shape_study.md).
The magnitude experiment has all 3969 inputs prepared and the 999 main cases
imported byte-identically. Its remaining 2970 cases have not been fitted.

## Run or redraw

Use the existing Windows `.venv`; edit the scientific settings at the top of
`02_check_causal_pipeline.py` before a fresh study. The present pilot uses three
history/chronology blocks and ten members per observed chronology center.

```powershell
.\.venv\Scripts\python.exe -X utf8 02_check_causal_pipeline.py
.\.venv\Scripts\python.exe -X utf8 02_3_check_uncertainty_escalation.py
```

Run the scripts in that order. The first fits the main level and accurate
references; the second imports them exactly and fits the remaining levels.
Each script has `RUN_CAUSAL` and `PREPARE_ONLY` switches. Set `RUN_CAUSAL=False`
to regenerate summaries and figures from saved results without causal fits.
Keep one running instance per output directory. Committed cases resume only
when settings, packages, source implementation and actual inputs match.
For a changed scientific configuration, choose fresh output directories in the
two entry scripts; preserve the completed `matched_shapes/` study rather than
deleting its results to bypass a resume guard.

The logged launcher is `agent/run_experiment.py`; its selected entry point and
optional followups are explicit near the top of that file. Use 32 workers with
single numerical threads. Do not rerun the earlier worker benchmark.

## Read outputs

Scientific data retain the `matched_shapes/` subdirectory:

- Main data: `data/processed/02_check_causal_pipeline/matched_shapes/`.
- Magnitude data: `data/processed/02_3_check_uncertainty_escalation/matched_shapes/`.
- Figures are numbered directly inside `figures/<script_stem>/`.

Each figure directory contains only PDF/PNG pairs, in experiment-workflow order.
PDFs contain the plot; PNGs append the caption below it. Captions, diagnostic
sidecars and manuscript-role notes are in [the figure notes](agent/figure_notes/README.md).
The [figure-by-figure interpretation](agent/figure_notes/figure_by_figure_interpretation.md)
explains all 21 generated figures, their evidence and research implications.
Native scores, directional decisions, unresolved evidence and failed inputs
remain separately available in the saved tables and complete native archives.

Old numerical results are retained beside the new data subdirectories; old
figures are in the [legacy figure archive](data/archives/figures_legacy_20261123T1959016806113Z/README.md).
Their levels and sampling settings differ; they are not compatible inputs to the new study.
Sensitivity and three-variable redesigns are deferred.
