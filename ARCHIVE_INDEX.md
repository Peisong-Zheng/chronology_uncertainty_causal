# Project archive and current entry points

The [three-setting 02_13 pilot](data/archives/02_13_three_setting_pilot_20261206T234033Z/manifest.csv) preserves its entry point, plotting code, four PDF/PNG pairs, captions and numerical figure tables. Its fitted data are in [one_step](data/processed/02_13_check_process_memory/one_step). The [graded CCM-LS experiment](02_13_check_process_memory.py) uses a separate data directory and reads verified existing CCM fits in place.

The [two-stage 02_3 snapshot](data/archives/two_step_02_3_before_one_step_20261203T230309Z/ARCHIVE.md) preserves the previous magnitude script and settings, its five figure pairs, and supporting files. Its 3,969-case register remains in place. The [new magnitude study](agent/02_3_one_step_magnitude.md) prepares its 1,809 inputs in a separate directory using single-step dating.

The [integrated single-stage 02 snapshot](data/archives/integrated_02_before_sensitivity_split_20261203T222230Z/SPLIT.md) preserves the 14-figure version produced before the main comparison and the two jitter sensitivity tests acquired independent scripts. The original 999-case data remain at their recorded paths. The [current figure guide](agent/02_one_step_figures.md) maps the displays to the new entry points.

The December 2026 revision of single-stage 02 removed the separate test of the chronology generator. The preceding source, figures, captions and checks are in the [pre-change snapshot](data/archives/before_calibration_only_02_20261203T2139372808761Z/README.md). The original data remain at their recorded paths. The revised [pilot evidence](data/processed/02_check_causal_pipeline/one_step_shapes_v2/causal_fit_reuse.json) records which fitted results were reused after regenerating the inputs.

The project was frozen before the bivariate shape redesign on 23 November 2026.
The complete readable snapshot is
[pre_shape_rebuild_20261123T183428057823Z](data/archives/pre_shape_rebuild_20261123T183428057823Z/README.md).
Its `files/` directory preserves original relative paths, including all code,
uncommitted work, data, figures, agent documents, local notes and older archives.
The manifest and final verification cover 62,714 files, 3,997,354,994 bytes,
and exact SHA-256, size and modification-time agreement. Installed environments,
Git internals and disposable Python bytecode are excluded; dependency and Git
metadata are recorded. The snapshot is local and excluded from Git.

For convenient code browsing and version control, use the smaller
[readable source archive](agent/archives/pre_shape_rebuild_20261123T183428057823Z/README.md).
Its 66 files (1.40 MB) preserve the old root entry points, toolbox, active agent
support, requirements, plans and captions under their original relative paths.
Every copy was checked against the complete pre-change manifest. It complements
the full local data/figure archive and is not ignored by Git.

The 13 old numbered root entry points were moved, without editing, into
[`retired_entrypoints/`](data/archives/pre_shape_rebuild_20261123T183428057823Z/retired_entrypoints).
This keeps sensitivity studies available for later development without filling
the active root. Their original copies also remain in `files/`. Consult
`retired_entrypoints_manifest.json` for original paths and verified hashes.

To inspect an old sensitivity, open its archived file. To run or adapt it,
restore it and its required dependencies to their original relative locations
in a separate working copy. Archived entry points have not been rewritten to
run inside the archive. In particular, some import the old main script or read
its old output layout. Restore the matching frozen main script with them;
do not point them at the redesigned experiment and assume compatibility.

The November two-stage rebuild established these two entry points:

- [02_check_causal_pipeline.py](02_check_causal_pipeline.py): the 11-condition
  bivariate comparison at the main matched-error level.
- [Archived two-stage 02_3](data/archives/two_step_02_3_before_one_step_20261203T230309Z/02_3_check_uncertainty_escalation.py):
  the same comparisons across magnitudes, with exact reuse of the main results.

The November numerical results use `matched_shapes/` under the script-stem data
directories. Figures are numbered directly inside `figures/<script_stem>/`.
Earlier numerical results remain unchanged beside the new
data directories and in the verified snapshot. The broader design and figure
roles are documented in [the experiment plan](agent/02_shape_study_plan.md).

The subsequent figure cleanup moved all 45 older PNG/PDF pairs to
[figures_legacy_20261123T1959016806113Z](data/archives/figures_legacy_20261123T1959016806113Z/README.md).
Its `figures/<original-relative-path>` tree preserves the old figure layout;
the manifest records every file's SHA-256, size and modification time. The
November layout retained 15 main-study pairs and six magnitude-preparation pairs.
All 57 retained experiment files were verified unchanged. Historical report
links beginning with `figures/` can be resolved under the archive's matching
tree without rewriting the historical documents.

The 24 November layout cleanup is preserved in
[figure_layout_before_flat_20261124T1713558182366Z](data/archives/figure_layout_before_flat_20261124T1713558182366Z/README.md).
Its 68-file snapshot preserves the previous figure tree, export sources and
active documentation; the relocation manifest maps all 58 moved files.
All 21 redrawn plot-only PDFs match the archived plots pixel for pixel.
Auxiliary files, manuscript roles and detailed figure interpretations now live
in [agent/figure_notes/](agent/figure_notes/README.md). No causal fits or scientific
inputs/results changed during this cleanup.

TBK/04 retains its earlier [dedicated archive index](agent/archives/04_tbk_20261123T1706395006455Z/README.md).

## December figure readability revision

The [pre-revision figure snapshot](data/archives/shape_figures_before_reader_revision_20261203T174337790259Z/README.md) preserves all 21 earlier PDF/PNG pairs, their original captions, the plotting code and the detailed interpretation. The [reader audit](agent/figure_notes/reader_audit_20261203.md) maps the earlier figures to the revised ones. The two active figure directories now follow the scientific questions and the actual fit availability.

## Single-stage main revision

The [verified two-stage snapshot](data/archives/two_step_main_before_one_step_20261203T195541644867Z/README.md) preserves the 14 prior main figure pairs, captions, plotting sources, active settings and reading guide. Their original numerical evidence remains in `data/processed/02_check_causal_pipeline/matched_shapes/`. Later single-stage main runs have separate directories alongside it. See the [single-stage plan](agent/02_one_step_plan.md).
