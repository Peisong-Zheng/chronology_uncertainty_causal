# Figure captions: realization-by-age-scheme crossing

**Presentation revision, 23 November 2026.** Long explanatory titles, prose overlays and footers are removed. A subsequent user revision restores numeric labels in heatmaps, with the matching color-scale metric retained. Mechanism/design schematic labels, legends, axes and lowercase panel letters remain. The current captions below describe the revised visual encodings; PNG exports append them below the plot, while PDF exports contain the plot only. Earlier review passages describe the historical exports and are not claims about the new layout. All scientific inputs and estimator outputs remain unchanged.

Reviewed on 10 November 2026 against the completed 192-case run of `03_1_check_process_chronology_cross.py`. Both final PNGs and rendered one-page PDFs were inspected. The figures assess the complete X–Y decision only; they do not assess recovery of the full three-variable network.

## Figure 00 — Crossed design and actual age assignments

**Files:** `00_cross_design.png` and `00_cross_design.pdf`

**Caption.** Crossed design separating simulated-history variation from assigned Z chronology. (a) A realization supplies X, Y and Z trajectories under fixed linear dynamics and memories; an age scheme supplies one uncertain observed Z chronology and ten ordered members. (b) Three accurate-age Z histories over the fixed 17–13 kyr BP window, with older ages at left; Z is identical between the two generating systems for a given realization. (c) Every realization receives every Z-age scheme. Blue outlined diagonal cells reuse the original 03 pairing; grey off-diagonal cells are new combinations. The label in each cell gives its ten requested chronology members, not a recovery score. The same crossing is used for both systems. (d) Lines show observed chronology errors relative to true sample ages, and shaded bands show pointwise minimum–maximum errors among the ten members drawn around each observed chronology. Bands are descriptive ranges, not confidence intervals; positive errors assign older ages. C-type proposal SD is 40 yr. Only Z timing changes within a realization, so X/Y inputs and all pairwise results, including CCM, remain unchanged. The crossing contains three simulation histories and three reused age schemes, not nine independent histories. Explanatory labels in the design schematic are retained.

## Figure 01 — Exact X–Y recovery for every realization and age scheme

**Files:** `01_xy_recovery_matrix.png` and `01_xy_recovery_matrix.pdf`

**Caption.** Exact X–Y recovery after conditioning on Z. Panels (a–c) show Common driver only, whose correct decision retains neither X/Y direction; panels (d–f) show Common driver + direct X→Y, whose correct decision retains only X→Y. Columns of panels are PCMCI+, LKIF and GC. Rows R1–R3 identify simulation realizations. Within each panel, the first column, Acc., is the corresponding single irregular accurate-age reference; A1–A3 are the three complete Z-age schemes, each with ten requested members. Cell numbers and color give the same correct/requested percentage, with labels rounded to one decimal only when needed, using the same 0–100% scale; a single-reference value of 0% or 100% is one outcome, not a population estimate. Gold diagonal hatching marks cells containing unresolved evidence and maroon cross-hatching unavailable evidence, without replacing the recovery color. Hatching records presence, not its fraction or count. Unresolved states are excluded from correct recovery and failed or pending cases remain in requested denominators. Outlined A1–A3 diagonal cells reuse the original 03 pairings. The accurate reference remains visibly unresolved for PCMCI+ in R2 of the direct-link system and incorrect for LKIF in R1. X/Y inputs and each realization's estimator seed stay fixed across age schemes. These are descriptive reassignments of three histories and three schemes, not independent variance components or population error rates.

## Reading notes for the result summary

- Read across a row to compare complete Z age schemes for the same simulated history and the same estimator seed.
- Read down a column to compare the same complete age scheme across the three simulated histories, each retaining its original estimator seed.
- Compare each row with its own Acc decision before describing deterioration or improvement. An Acc. cell at 0% is one incorrect or unresolved reference decision, not an estimated zero population success probability.
- A low correct count need not mean that the retained arrows are consistently wrong: gold hatching identifies the presence of unresolved evidence, while the saved complete states distinguish specific arrow errors.
- The original diagonal alone paired each history with only one age scheme. The off-diagonal cells reveal whether that pattern persists under reassignment; they are additional comparisons of existing histories, not new independent simulations.

## Completed figure review

The final exports are in `figures/03_1_check_process_chronology_cross/`. Figure 00 has four labelled panels; Figure 01 has six labelled scientific panels and a separate common colour bar. Text, cell annotations, reference labels, diagonal outlines and legends are readable in both PNG and PDF exports, without clipped text or material overlap.

All 54 cross-cell counts and 18 accurate-reference counts were checked against the saved state summaries and independently reconstructed from 1,116 corresponding X/Y directional rows. Every cross-cell denominator is ten and each accurate-reference denominator is one. No failed or pending outcomes occur in these displayed cases; unresolved counts remain visible and are excluded from exact recovery. The two exceptional accurate-reference decisions remain displayed: PCMCI+ is unresolved for Realization 2 in Common driver + direct X → Y, and LKIF is incorrect for Realization 1 in that system.

PDF review used the existing Windows PDF renderer without installing packages or changing the scientific environment. The audit, final export hashes and all checked cell/reference counts are recorded in `data/logs/process_chronology_cross_20261110T124145323892Z/figure_review.json`. The two branch figures were re-exported once from unchanged code and saved inputs during the canvas audit; no fits, scientific tables, root plotting source or original 03 figures were changed.
