# Archived TBK / 04 branch

Archived on 23 November 2026 at the user's request to remove TBK from the active research workspace. The main study continues with 02/03. This archive preserves the existing TBK calculations and interpretations; it is not a new experiment or a numerical revision.

## Contents and locations

| Material | Location | Tracking |
|---|---|---|
| Three root 04 entry points, two model modules, three verification scripts, five plans/results notes, and two caption documents | [files](files/) with original project-relative paths | Versioned archive |
| All 26 TBK PDF/PNG files, including the latest accurate-age diagnostic | [files/figures](files/figures/) | Versioned archive, retaining the previous tracking of the figures |
| Completed datasets, native outputs, benchmark evidence and execution logs | [Generated-evidence archive](../../../data/archives/04_tbk_20261123T1706395006455Z/) | Local, excluded by the existing `/data/*` rule |
| Three Chinese reading notes | [Local notes archive](../../../Note/archives/04_tbk_20261123T1706395006455Z/) | Local, excluded by the existing `/Note/` rule |
| Pre-archive guide, launcher, shared modules, dependencies and navigation documents | [context](context/) | Versioned provenance copies; active shared files were not moved |

The model-inspection notebook retains its existing embedded output. The archived scripts are byte-for-byte copies of the last active sources. Their original imports and paths have deliberately not been rewritten. They are **not intended to execute in place inside this archive**.

The versioned archive paths are eligible for Git tracking under the existing ignore rules. No staging or Git commit was performed during this task. Generated evidence and local notes retain their existing excluded status.

## Reading order

1. [Chronology-pilot results](files/agent/04_tbk_chronology_results.md) and [plan](files/agent/04_tbk_chronology_plan.md).
2. [Excitation-diagnostic results](files/agent/04_1_tbk_excitation_results.md) and [interpretation](files/agent/04_1_interpretation_and_next_steps.md).
3. [Chronology/inspection captions](files/agent/figure_review/09_tbk_chronology.md) and [excitation/baseline captions](files/agent/figure_review/10_tbk_excitation.md).
4. [Latest baseline diagnostic PNG](files/figures/04_1_check_tbk_excitation/05_accurate_age_baseline_diagnostics.png) and [PDF](files/figures/04_1_check_tbk_excitation/05_accurate_age_baseline_diagnostics.pdf).

The chronology pilot contains 123 completed inputs. The excitation diagnostic contains 12 primary inputs and 3 separately labeled baseline ParCorr controls. Reused accurate-age results remain reused evidence, not additional independent histories. All original unfavorable and unresolved outcomes are preserved.

## Verification

[manifest.json](manifest.json) maps every moved file from its original path to its archive location, including SHA-256, size and modification time. [move_plan.json](move_plan.json) gives the 30 top-level moves. [verification.json](verification.json) records the completed checks.

- 1,566 files moved, totaling 227,232,779 bytes.
- 41 source/document/figure files, 1,522 generated-evidence files, and 3 Chinese notes.
- Every moved file retains its SHA-256, size and modification time.
- Metadata for 36,657 existing 02/03 result and figure files remained unchanged.
- Hashes of 18 active 02/03 entry points and shared scientific modules remained unchanged.
- Seventeen shared provenance files were copied, with hashes in [context_manifest.json](context_manifest.json).

No causal fit, trajectory, chronology member or figure was regenerated. The archive operation used explicit resolved workspace paths and native PowerShell moves, without deleting files. The preservation check on 02/03 data is a size/mtime check, not a new full-content audit of those datasets.

## Restoring for a future TBK study

Use the `original` and `destination` fields in `move_plan.json` or `manifest.json`. Restore the selected archived files to their **original project-relative paths**, preferably in a separate checkout/workspace. Check for collisions first and do not overwrite later work. Restore `toolbox/tbk_model.py` and `toolbox/tbk_observation.py` with the root entry points, and restore the required processed data before attempting a saved-result redraw or resume.

The `context` directory records shared dependencies at archival time. It is not an instruction to overwrite the active shared toolbox. A future run must satisfy the original source/configuration/input guards and environment requirements; restoration alone does not authorize a new experiment or guarantee acceptance against a changed environment. Select an experiment explicitly in the active launcher when a future run is authorized.

Some archived documents retain historical paths to data and logs. Translate them using the manifests. Their original text is preserved rather than silently rewritten after archival.

## Earlier archives retained in their original locations

- [Original notebook and migration provenance](../../../data/archives/tbk_original_20261110T214805311811Z/).
- [Inspection figure before the process-noise illustration revision](../../../data/archives/tbk_inspection_before_noise_display_20261113T113030162004Z/).
- [Sources and captions before the accurate-age diagnostic addition](../../../data/archives/tbk_baseline_figure_20261123T141557155393Z/).

These historical archives were not moved or consolidated. Shared project-history discussions and the global-review packet also remain at their original locations.
