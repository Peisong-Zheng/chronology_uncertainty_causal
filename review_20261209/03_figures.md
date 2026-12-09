# Figures: problems and missing content

I inspected the 17 composites in `figures/make_figures/` and eight workspace figures. The clean PDFs carry the same artwork without the caption strip.

## Problems that recur across figures

1. **Only exact recovery is shown in the main text.** The paper's message is that detection persists while exclusivity fails. Figures 3 and 5 collapse that into one number per cell. The decomposition appears in main text only for GC (Figure 6) and for the common driver (appendix G1).
2. **Run-level spread is hidden.** Every main figure pools three runs. The by-run figures exist in the workspace (`02_diagnose_causal_evidence/00`, `02_10/03`, `02_9/02`) and none is in the manuscript, although the text quotes 19, 9 and 0.
3. **Two colour conventions for the same quantity.** Figure 3 and F1 use a diverging blue-to-red map where dark red means 100% correct. Figure 8 uses a sequential teal where dark means correct. G1 uses a tan map where dark means error. Recovery is a one-directional quantity, so one sequential map should serve all recovery heatmaps, and red should not mean "good".
4. **Vocabulary differs between figures and text.** "Jitter" (Figures 3, 5, D1, E1, F1) against "localized" (text, Figure 2, F2). "Scenarios" (Figures 4, D1) against "cases", "inputs" and "re-datings". "Liang–Kleeman" against "LKIF". "True lag" against "delay". "Granger" against "GC(1)".
5. **Unequal denominators in one row set.** 3, 30 and 60 appear side by side as equally coloured cells. A 3/3 cell has the same colour as 60/60.
6. **Font sizes change within composites.** In Figure 2 the lower panels have visibly larger text than the upper ones, and Figure 1 mixes two label styles.

## Main-text figures

| Figure | Problems | Suggested change |
|---|---|---|
| **1** Systems | Panel labels run (a), (b), (c), (g), (h). Panels (d)–(f) do not exist. No time series is shown, so a reader never sees what a 500-year and a 200-year memory process look like on a 28-kyr axis. Memory times are not on the figure. The g/h labels are larger than a–c. | Relabel a–e. Add a row with a short stretch of X and Y for each system (the workspace has this in `03_check_common_driver/00_system_design` and the 02 record figure). Annotate T_X, T_Y. |
| **2** Shapes and gaps | Panel (e) zooms to 25–31 years to display values that the caption says are equal, which exaggerates differences of about one year. Panel (f) reports one threshold (20 years) of a distribution. No panel shows an actual age-error curve, so "smooth, 500-year correlation" stays abstract. | Replace (e) and (f) by one panel with the exceedance curve of the absolute X–Y gap for each shape, with a vertical line at 20 years and the RMS as a marker. Add one panel with example error curves for X and Y under C and J and their difference with a ±20-year band. |
| **3** Shape recovery | Exact recovery only. Diverging colour map with red as good. The accurate row is the same colour as the best re-dated row. The J row pools 60. The footnote floats inside the figure. | Replace by stacked bars per method and shape with four states: exact, true plus reverse, true plus unresolved, true arrow lost (independent system: exact, any false arrow, unresolved). Overlay three run-level dots. Show JA and JB as two rows. |
| **4** Assignment | Shows the pooled 28/60 while the text's key caveat is 19/9/0 by run. The x-label says "Scenarios". The role-against-memory confound is not visible. | Add run-level dots on each bar or use the paired-by-run layout of `02_10/03`. State the memory of each record in the legend. |
| **5** Magnitude | **Markers are offset horizontally and the line vertices are not**, so markers sit beside their own lines (clearest for the C series at 10 years). Lines join the accurate point at 0 to 10 years, suggesting a measured path between them. No run-level spread, although curves are non-monotonic and rest on three runs. The x axis is in years only. | Offset lines and markers together, or drop the offset and use small multiples per shape. Detach the accurate point as in E1. Add thin per-run lines. Add a second x axis in units of grid steps and of the delay. |
| **6** GC mechanism | The second legend sits directly on the x tick labels of the upper panels. The lower panels show the middle half of scores, which hides how many cross the threshold. | Move the score legend inside panel (c). Add the count of reverse scores above threshold beside each point, which links the lower row to the upper row. |
| **7** With and without Z | The accurate row is drawn as a percentage of three cases (33%, 67%) with the same visual weight as rows of 30. Row labels appear only at the left, and method names are rotated. Only exact recovery is shown, so the PCMCI+ panel (b) looks like a detection failure when the true arrow was found in 30/30. | Print counts at the dot ends. Mark forward detection with a second marker, or pair this figure with a compact version of G1. |
| **8** Z shape | Panel (c) shows only false X→Y. False Y→X in the common-driver-only system is not shown anywhere in this figure. Panel (d) is saturated except for one LKIF row. Half of the 60 cells carry no contrast. Only placement A. | Reduce to panel (b) plus a three-state breakdown for PCMCI+ (exact, plus reverse, plus unresolved). Move a, c, d to a table. |

## Appendix figures

| Figure | Problems | Suggested change |
|---|---|---|
| **A1** Workflow | A lone "(a)" label on a single-panel figure. The text refers to "Figure 07", a workspace number. | Remove the label. Refer to the manuscript figure number. |
| **D1** Overlap | Mostly saturated bars. Only PCMCI+ in two systems and LKIF in one show a difference. "Jitter" and "Scenarios". | Show differences by run for the cells that change, and give the rest as a table. |
| **D2** Width | Age axis ticks (25, 20, …, 5) differ from Figure 2 (29, 22, …, 1). Recovery by width is described in text but not plotted, although `02_12/01` exists. | Match the axis to Figure 2. Add the recovery panel so that exposure and outcome are in one figure. |
| **E1** GC order | Twelve panels on three runs each. The most important fact, that GC(2) fails on accurate independent data in 2/3 runs, is a small square in the bottom row. | Say this in the caption's first sentence. Consider showing only C and J columns. |
| **E2, E3** | Same marker-offset issue as Figure 5. E3 uses a 0–100 axis for values between 70 and 100. | Fix the offset. Keep the axis but add counts at the lowest points. |
| **F1** Delay | Column headers change between panels (LKIF(5), GC(1) against LKIF(2), GC(2)), so the eye compares cells that differ in two ways. Same colour map issue as Figure 3. | Add the fixed-order panel from the original 02_11 pilot so that one comparison changes only the delay. |
| **F2** Memory | Three curves coincide in most panels. Panel (d) is entirely zero. | Drop (d) or state it in the caption. Use the freed space for exact recovery along the same axes (`02_13/00`). |
| **G1** Driver errors | Informative, but the tan scale is so pale that 3/30 and 0/30 look alike. The columns overlap by design, which is stated only in the caption. | Increase contrast at low counts. Consider mutually exclusive states so that rows sum to the denominator. |

## Content that no manuscript figure shows

1. **What re-dating does to a record.** A zoomed stretch of X and Y on true dates and on one assigned chronology, with the 20-year delay marked. This is the figure that makes the whole experiment intelligible to a paleoclimate reader.
2. **Recovery against the proposed explanatory quantity.** One scatter of exact recovery (per run) against exposed fraction, over every shape, width and magnitude already computed, and the same against the fraction of displaced samples. This either supports or refutes the Discussion's first subsection. From the published numbers it looks like a refutation for PCMCI+ and GC, which is worth showing.
3. **The four-state outcome across shapes and methods.** See Figure 3 above. `02_10/02_direction_diagnosis` is the closest existing layout.
4. **Native score shifts.** `02_diagnose_causal_evidence/01` shows, per method, the forward score falling and the reverse score rising under C/C and barely moving under J. It is the most mechanistic figure in the project and is not in the manuscript. Its upper rows lack x tick labels and need them.
5. **The interpolation-only diagnostic.** The common-shift result (false reverse arrow at a half-sample shift, none at zero or one sample) is cited in two places and has no figure. A plot of reverse GC score against common shift from 0 to 20 years would carry the argument.
6. **The lag at which arrows appear.** For PCMCI+ and LKIF, a histogram of the lag of the reported forward, reverse and contemporaneous links under accurate, C/C and J/J dates. It would show whether the unresolved PCMCI+ cases are lag-zero links.
7. **CCM lag profiles.** `02_diagnose_causal_evidence/03` shows the forward peak near −160 years and the reverse peak near +120 years, unchanged by re-dating. This explains the CCM-LS ceiling in one image and belongs beside the memory figure. In its current form the three re-dated rows are indistinguishable from the first, so one overlay panel per system would do.
8. **Agreement within a run against correctness.** For each run, the share of re-datings agreeing on the modal graph, coloured by whether that graph is correct. This needs more runs to be useful and is the natural figure for question P7.
9. **Realized error per draw.** The spread of per-draw RMS and exposed fraction within each setting. The calibration table reports pooled values only.

## Smaller points

- The PNG caption strips in `figures/make_figures/` are one-line summaries that differ from the LaTeX captions. If the PNGs are circulated, readers get much less than the manuscript gives.
- Figure 2(b–d) puts older ages at the left as the project requires. Check that every age axis in the appendix does the same with the same tick positions.
- Workspace figures label panels as bare "a", manuscript composites as "(a)". The composite script rewrites them, but Figure 1 shows the rewrite is not uniform.
- Several heatmaps print dark text on mid-tone cells and white text on dark cells. The switch point leaves a few low-contrast cells, for example 24/30 in Figure 3 and 22/30 in Figure 8.
