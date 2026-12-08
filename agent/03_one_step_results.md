# Dating a common driver and judging a direct X–Y effect

## Which records have uncertain dates?

The two linear systems share the same Z and X for each run. The first system has no direct X–Y link. The second adds X → Y. Three independent simulation runs per system each have one accurate baseline and ten re-datings for each assignment. The table gives the number of **fully correct X–Y decisions after including Z**. A correct result requires both directions to be usable and resolved.

| Known X–Y relation | Method | Accurate | Re-date Z | Re-date X and Y | Re-date all three |
|---|---|---:|---:|---:|---:|
| No direct link | PCMCI+ | 3/3 | 29/30 | 15/30 | 14/30 |
| No direct link | LKIF | 3/3 | 30/30 | 30/30 | 30/30 |
| No direct link | GC | 3/3 | 30/30 | 21/30 | 22/30 |
| X → Y alone | PCMCI+ | 3/3 | 18/30 | 15/30 | 17/30 |
| X → Y alone | LKIF | 2/3 | 22/30 | 12/30 | 12/30 |
| X → Y alone | GC | 3/3 | 30/30 | 25/30 | 22/30 |

**Accurate dates establish what conditioning buys.** In the common-driver-only system, X/Y-only analysis recovered the empty X–Y graph in 1/3 runs for PCMCI+ and 0/3 for both LKIF and GC. All three recovered it in 3/3 runs when Z was available. Under the direct-effect system, LKIF already missed X → Y in one accurately dated run, which provides a baseline for interpreting its re-dated results. [Paired comparison](../figures/03_check_common_driver/02_xy_recovery_with_and_without_z.png)

**Changing only the Z dates can affect the interpretation even when both target series are fixed.** In the direct-effect system PCMCI+ retained X → Y in all 30 Z-only re-datings. Twelve X–Y decisions included unresolved evidence and three of those also had a false reverse arrow, leaving 18/30 fully correct. In the system without a direct link, its single incomplete Z-only result was unresolved and no false X–Y arrow was called. Under these same constant-shape draws, GC gave the correct X–Y graph in 30/30 cases in each system. [Directional breakdown](../figures/03_check_common_driver/03_wrong_arrows_and_unresolved_decisions.png)

**A small net change can conceal substantial changes of decision.** With X and Y already re-dated, including uncertain Z dates in the direct-effect system changed PCMCI+ exact recovery from 15/30 to 17/30. Seven formerly correct decisions became incomplete and nine formerly incomplete decisions became correct. Both comparisons used exactly the same X/Y values and estimator seed for each draw. GC changed from 25/30 to 22/30 after three extra reverse detections. These results describe individual records under the assigned dates. [Paired losses and gains by run](figure_notes/03_check_common_driver/paired_z_changes_by_run.csv)

## Does the shape of uncertainty in Z matter at matched target RMS?

Only Z changes dates in this experiment. Each case keeps the same accurate X and Y records as its baseline. The table gives fully correct decisions from the three-variable fit. Each shape has 30 draws per system, ten for each of three independent simulations.

| Known X–Y relation | Method | Accurate | Constant | Linear | Exponential | Localized (JA) |
|---|---|---:|---:|---:|---:|---:|
| No direct link | PCMCI+ | 3/3 | 29/30 | 28/30 | 29/30 | 30/30 |
| No direct link | LKIF | 3/3 | 30/30 | 30/30 | 30/30 | 30/30 |
| No direct link | GC | 3/3 | 30/30 | 30/30 | 30/30 | 30/30 |
| X → Y alone | PCMCI+ | 3/3 | 18/30 | 14/30 | 14/30 | 20/30 |
| X → Y alone | LKIF | 2/3 | 22/30 | 24/30 | 24/30 | 28/30 |
| X → Y alone | GC | 3/3 | 30/30 | 30/30 | 30/30 | 30/30 |

**The same recovery fraction can have different causes.** In the direct-effect system, PCMCI+ retained the true X → Y in all 30 cases at each shape. The shape differences arose from additional reverse arrows or unresolved evidence. For example, under exponential uncertainty 15 cases had unresolved evidence and four had an additional reverse arrow, with overlap. LKIF showed a different pattern. Its changes came entirely from the first run, which already missed X → Y on accurate dates. Re-dating that run recovered the arrow in 2/10 cases under C, 4/10 under L and E, and 8/10 under JA. Its other two runs recovered the arrow on every draw. [Shape results](../figures/03_1_check_driver_uncertainty_shape/01_xy_decisions_by_shape_of_z_uncertainty.png) · [Per-run counts](figure_notes/03_1_check_driver_uncertainty_shape/xy_outcome_counts_by_run.csv)

With no direct link, most Z-only decisions were correct under all four shapes. In the PCMCI+ linear-shape cases there was one false forward arrow and one false reverse arrow. GC and LKIF both excluded all X–Y arrows in these Z-only cases. The observed differences belong to the three simulated histories, these placements and this RMS level. The two outcomes in the figure distinguish detecting a true arrow from correctly resolving the entire X–Y relation.

## How to read the design figures

- [03 Figure 00](../figures/03_check_common_driver/00_system_design.png) shows the two generating networks and the corresponding records on accurate dates. Only the Y trajectory changes when the direct link is added.
- [03 Figure 04](../figures/03_check_common_driver/04_common_driver_networks.png) shows just the networks for manuscript Figure 1. Compare the lower edge between X and Y to see which system has a direct effect.
- [03 Figure 01](../figures/03_check_common_driver/01_which_records_are_redated.png) identifies the records that change dates and illustrates one actual chronology draw per record.
- [03_1 Figure 00](../figures/03_1_check_driver_uncertainty_shape/00_z_uncertainty_shapes_and_realized_rms.png) shows how much date uncertainty is assigned to each age and how much the accepted Z ages moved. The pooled RMS was 20.31 years for C, 20.57 for L, 20.72 for E and 19.69 for JA. These targets apply across draws. Individual age curves have their own RMS errors and none was rescaled after generation.

The [design](03_one_step_design.md) documents archive decisions and both entry points. The [input audit](../data/benchmarks/common_driver_one_step/input_audit.json) reproduces all 432 requested input entries, including 66 shared between experiments (366 distinct three-record inputs). Across the two entry points, 432 distinct input-and-analysis combinations yielded 1,296 native method archives. The [native evidence and figure audit](../data/benchmarks/common_driver_one_step/results_both.json) checked every case decision against the original numerical evidence, the figure counts and the shared inputs. All fits completed with zero failed case decisions.
