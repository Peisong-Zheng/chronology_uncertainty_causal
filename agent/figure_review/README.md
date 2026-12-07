# Publication figures and caption catalogue

Historical catalogue of the earlier experiments. For the active single-stage 02 run `02_check_causal_pipeline.py --figures-only` and consult its [figure guide](../02_one_step_figures.md).


Updated 23 November 2026. At the user's explicit request, all existing 02/03 figures now use a publication presentation. Ordinary result panels omit explanatory overlays, numerical bar annotations, overall titles and footers. The subsequent readability revision restores numeric heatmap cell labels, with their meaning and units stated in each caption. Axes, units, category labels, concise panel titles, legends and lowercase panel letters remain. Mechanism diagrams retain the text needed to define their variables and links. Dense panel arrangements are preserved; the 02_8 CCM lag profiles have taller curve panels and compact diagnostic strips without changing any plotted data or limits.

The PDF is a vector, plot-only export. The PNG contains the same plot with its reviewed English caption underneath. No caption is embedded in the PDF page. This export policy applies only to 02/03. The subsequent user-requested [TBK/04 archive](../archives/04_tbk_20261123T1706395006455Z/README.md) preserves all 04 sources, captions and figures unchanged outside the active figure folders. The archived [chronology captions](../archives/04_tbk_20261123T1706395006455Z/files/agent/figure_review/09_tbk_chronology.md) and [excitation captions](../archives/04_tbk_20261123T1706395006455Z/files/agent/figure_review/10_tbk_excitation.md) remain available.

## Coverage and caption sources

| Source | Existing figures | Review and English captions |
|---|---:|---|
| 02 causal pipeline | 11 | [Main pipeline](02_main_and_strength.md) |
| 02_1 coupling strength | 1 | [Coupling strength](02_main_and_strength.md) |
| 02_3 uncertainty escalation | 4 | [Uncertainty and sampling](03_uncertainty_and_sampling.md) |
| 02_4 sampling sensitivity | 7 | [Uncertainty and sampling](03_uncertainty_and_sampling.md) |
| 02_5 GPDC backend diagnostic | 3 | [Notebook figures](04_notebook_figures.md) |
| 02_6 CCM library length | 2 | [Notebook figures](04_notebook_figures.md) |
| 02_7 CCM neighbor reuse | 2 | [Notebook figures](04_notebook_figures.md) |
| 02_8 memory sensitivity | 4 | [Memory sensitivity](05_memory_sensitivity.md) |
| 03 common driver | 6 | [Common driver](06_common_driver.md) |
| 03_1 realization by Z age scheme | 2 | [Crossed design](07_process_chronology_cross.md) |
| 03_2 Z uncertainty models | 3 | [Error models](08_driver_error_models.md) |
| **Total** | **45** | **45 PDF/PNG pairs** |

Four additional 02_2 plotting definitions were cleaned, with captions explicitly marked as drafts because this workspace has no current saved outputs for them. Their calculations were not executed. The six 01 inspection definitions and all TBK branches are outside this pass.

The export-ready captions are in [captions_main_notebooks.json](captions_main_notebooks.json), [captions_sensitivity.json](captions_sensitivity.json), and [captions_common_driver.json](captions_common_driver.json). Each key is the exact output folder and figure stem. The registry stores the title, complete caption, mechanism flag and, where applicable, draft status. Keep these entries consistent with the detailed Markdown documents when changing a figure. PNG metadata also retains the full title and caption.

## Scientific distinctions retained after annotation removal

- Plot values, sampling masks, chronology members, causal settings and numerical results are unchanged. No estimator is refitted.
- Directional retention, unresolved evidence, unavailable outcomes and a genuine non-retention remain distinct. Markers, colors and hatching replace explanatory labels where needed; captions define the encodings.
- Recovery fractions retain their original requested denominators. Support q retains its paired-usable denominator. Neither is silently renamed as a causal probability.
- Common-driver recovery matrices have a separate accurate-age reference column. Hatching identifies unresolved/unavailable evidence without overwriting the recovery color.
- Original 02_1 and 02_4 figures still describe their saved CCM libraries of 1119 states. Newer L=300 studies retain their own settings. Redrawing does not migrate numerical results.
- Different native method scores remain on their own scales. Bands retain their original meanings and are not reclassified as confidence intervals.
- The model-truth figure and mixed common-driver design figures retain necessary schematic labels. Other text has been moved into captions or remains available in numerical result tables.

## CCM reporting convention

Use **CCM with lag screening (CCM-LS)** for the complete fixed-library, cut-and-swap and lag-screen workflow. This descriptive name identifies the analysis workflow; it does not introduce a new estimator or a calibrated probability of causal correctness. Keep the stages explicit when discussing results:

| Quantity | Reporting name and interpretation |
|---|---|
| Original reconstruction score | **Raw CCM Tp=0 rho**: reconstruction skill averaged over the original random libraries. The score remains available independently of later lag-screen outcomes; it is never replaced by the largest scanned rho. |
| Original significance decision | **Raw CCM**: the Tp=0 test against the cut-and-swap null, before lag screening. |
| Final directional decision | **CCM-LS**: the original significance decision followed by the specified temporal-compatibility screen, with rejected, unresolved and unavailable outcomes retained separately. |

The saved method identifier remains `CCM` in tables, native archives, filenames and scientific code. Existing plot labels also retain that identifier until a planned presentation revision; whether a panel reports raw scores or final decisions is specified by its caption. Do not globally replace `CCM` in labels: several panels and parameter notebooks report raw scores or lag diagnostics rather than final CCM-LS decisions. The selected library length remains experiment-specific, including the retained L=1119 sampling experiment.

On 23 November 2026, the four explicit raw-versus-screened comparison captions (02 Figure 10, 02_4 Figure 06, 02_8 Figure 02 and 03 Figure 03) were updated in both the JSON registry and detailed Markdown catalogue. No figures were redrawn for this naming change. The revised caption titles and text will appear beneath PNGs on the next saved-result redraw; existing PNG/PDF files, plotted data, plot-only PDF content and numerical results are unchanged by this documentation update.

## Redraw from saved results

Run from the project root:

```powershell
.\.venv\Scripts\python.exe -X utf8 agent\redraw_figures.py
```

The launcher sequentially calls four maintained runners: `redraw_main_figures.py`, `redraw_sensitivity_figures.py`, `redraw_notebook_figures.py`, and `redraw_branch_figures.py`. They read existing CSV/NPZ/JSON artifacts and call plotting functions or explicitly selected notebook plot cells. They do not call scientific `main()` functions, regenerate histories/chronologies, or update result tables/run status. Missing artifacts cause a failure instead of triggering a new experiment.

`toolbox/plotting.py` supplies panel labels, scoped typography and matching exports. PDF fonts are embedded as TrueType. PNG captions are rendered below the plot canvas, with pixel-measured line wrapping; they do not cover any data. Other branches retain their previous export behavior.

## Preservation and review

The immediately preceding sources, captions and figures are preserved in `data/archives/paper_figures_02_03_20261123T142736638336Z/figures_and_sources.zip`. That directory also holds the pre-edit source/figure manifest, hashes and timestamps for all 37,696 processed scientific files, and the final figure/data-preservation audit. The task includes inspection of all regenerated PNGs and independently rendered PDFs, caption coverage, readable panel labels, and checks that 04 artifacts and scientific calculations remain unchanged.

The earlier 8 November restyling and rollback are historical, superseded presentation decisions. Their archives and reports remain intact under `data/archives/pre_figure_style_20261108T121553339241Z/` and `data/benchmarks/figure_rollback_checks/20261108/`. Detailed branch captions preserve scientific provenance; this new authorization changes presentation rather than erasing unfavorable evidence.
