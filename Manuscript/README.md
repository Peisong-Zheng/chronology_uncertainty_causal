# NPG research article working draft

[Read the integrated article and appendices](main.pdf) · [Edit the article](main.tex) · [Figure sources and checksums](figure_manifest.md) · [Build instructions](tex/README.md)

## Editorial status

The target is a regular Research Article in *Nonlinear Processes in Geophysics*. This internal working draft for the authors was revised on 8 December 2026. The scientific prose and interpretations originate in an AI-generated draft. NPG allows assistive language editing and prohibits generating the manuscript text or interpretation with AI. Authors preparing a submission should return to the source results, develop their interpretation and write the submission text, including its abstract, captions and portal summary. The layout, vector figures, numbered evidence and bibliography are available here for that work. [NPG AI policy](https://www.nonlinear-processes-in-geophysics.net/policies/ai_policy.html)

Lohmann et al. supply the editorial precedent for introducing the known system before assessing recovery, distinguishing different types of link decisions and placing specialist checks in article appendices. Our study assesses how redating changes the inferred relationship on otherwise identical records. Its independent controls, comparison of dating shapes and test of the common driver's dates remain the basis for the paper. [Reference article](https://npg.copernicus.org/articles/33/313/2026/) · [Section and evidence map](../agent/npg_lohmann_editorial_map.md)

## Finding evidence in the article

| Pages or items | Reader's question |
| --- | --- |
| Methods and Figs. 1–2 | Which arrows exist, how are ages reassigned in one step, and how often do corresponding samples differ by more than one physical lag? |
| Figs. 3–4 | What changes at matched single-record RMS, and what happens when the driver and response exchange shapes? |
| Figs. 5–6 | As age error grows, is the forward link lost, does an extra reverse link disappear, or does the whole graph stay resolved? |
| Figs. 7–8 | What does including Z change, and what changes if the dates of Z alone are perturbed? |
| Appendices A–C | Process equations and replication, chronological calibration, native methods and directional decision rules. |
| Appendices D–G | Localized interval placement and width, predictive histories and magnitude checks, physical delay and memory, and paired decisions with a common driver. |

Figure 1 introduces the three bivariate systems and then shows the two common-driver systems. Figure 2 pairs the prescribed uncertainty shapes with the resulting inter-record age differences. The working article contains 17 figure files, two tables and a common bibliography. The former two-document layout is available in the [verified source and PDF archive](../data/archives/manuscript_before_npg_20261207T114142Z.zip).

## Rebuilding the article figures

Run the following from the project root in PowerShell. The first command installs the figure dependencies in the project environment. The second builds all eight main and nine appendix figures from the existing experiment PDFs and publishes them to the article.

```powershell
.\.venv\Scripts\python.exe -m pip install -r Manuscript/requirements-figures.txt
.\.venv\Scripts\python.exe make_figures.py
```

The `FIGURES` table in the [root figure script](../make_figures.py) lists input PDFs in reading order. The script writes a clean PDF and a PNG with a short reading caption for every figure to [the project figure directory](../figures/make_figures/). It publishes an identical copy of each PDF to [the LaTeX figures directory](figures/). Append `--only f01 f02` to build selected figures, or `--output-dir` with a separate preview directory to try a layout locally.

Exporting a mapped PDF from an experiment triggers the [synchronization script](../sync_manuscript_figures.py). For example, exporting the shape-recovery heatmap from 02 rebuilds Figure 3, while exporting either plate of Figure 2 rebuilds their composite. On a fresh workspace a composite waits for all its sources. For Figure 1, the 03 script provides a dedicated [network diagram](../figures/03_check_common_driver/04_common_driver_networks.pdf) alongside the [original visual check with time series](../figures/03_check_common_driver/00_system_design.pdf).

Use `python sync_manuscript_figures.py` in the project environment to rebuild and synchronize after an external file replacement. Use `python sync_manuscript_figures.py --check` to compare the current inputs, PDFs, previews and recorded hashes. The manuscript includes the synchronized PDFs on its next [LaTeX build](tex/README.md).

## NPG submission requirements affecting this project

- A regular article generally occupies 6–12 **typeset journal pages**. NPG lists a 100–200-word abstract and a maximum of 80 references for this article type. These figures concern the published format. The current PDF uses the publisher's single-column, line-numbered manuscript mode. [Article types](https://www.nonlinear-processes-in-geophysics.net/about/manuscript_types.html)
- The initial review file is a single portrait, page-numbered PDF with embedded fonts and figures near the relevant text. Essential methods and interpretation belong in the main article. Additional normal-sized figures, tables and technical information belong in the article appendices. Each multi-panel display has a single production graphic. Copernicus supplies the journal class and bibliography style. [Submission and file preparation](https://www.nonlinear-processes-in-geophysics.net/submission.html)
- The submission form separately requests a nontechnical summary of up to 500 characters including spaces. The former AGU-style key points and plain-language section are in the archive. Authors will supply this shorter summary and confirm names, affiliations, corresponding email, contributions, competing interests and any applicable funding or acknowledgements. Publication dates are set by the publisher. [Submission instructions](https://www.nonlinear-processes-in-geophysics.net/submission.html)
- The public archive accession, software and data citations and author declarations are pending. The local project already holds the case-level evidence. The authors should provide an appropriate persistent repository record and reviewer access as required and update the code and data availability statement accordingly. [NPG data policy](https://www.nonlinear-processes-in-geophysics.net/policies/data_policy.html)

## Evidence used in this draft

The [Introduction reading notes and paragraph plan](../agent/introduction_evidence_map.md) document how the paleoclimate applications, chronology studies and causal-method papers support the two research questions.

| Question | Saved evidence |
| --- | --- |
| How much relative timing is preserved at matched single-record RMS? | [Single-record RMS](../agent/figure_notes/02_check_causal_pipeline/chronology_magnitude_summary.csv), [relative dating](../agent/figure_notes/02_check_causal_pipeline/pair_mismatch_summary.csv) |
| Do shape and error magnitude affect detection, reverse arrows and resolution differently? | [Bivariate results by run and shape pair](../agent/figure_notes/02_check_causal_pipeline/all_pair_outcome_counts.csv), [magnitude counts by method](../agent/figure_notes/02_3_check_uncertainty_escalation/pooled_outcome_counts.csv), [one-lag GC and interpolation diagnostics](../agent/diagnostics/02_3_granger_age_error/README.md) |
| Does the common driver's chronology change the inferred direct link? | [Constant shape and date assignments](../agent/figure_notes/03_check_common_driver/xy_outcome_counts.csv), [shapes applied to Z alone](../agent/figure_notes/03_1_check_driver_uncertainty_shape/xy_outcome_counts.csv), [run-specific shape results](../agent/figure_notes/03_1_check_driver_uncertainty_shape/xy_outcome_counts_by_run.csv) |

The source studies for this draft use a one-step draw directly from true ages. The four main inputs are the current [bivariate comparison](../02_check_causal_pipeline.py), [magnitude experiment](../02_3_check_uncertainty_escalation.py), [common-driver comparison](../03_check_common_driver.py) and [common-driver shape comparison](../03_1_check_driver_uncertainty_shape.py). Earlier two-stage age-ensemble results and the archived bipolar seesaw model concern separate designs.
