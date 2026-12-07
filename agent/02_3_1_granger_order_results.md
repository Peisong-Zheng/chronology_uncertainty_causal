# Why Granger recovery changes with age error and predictive history

The companion to magnitude Figures 04c and 05c follows the same dated records through two fixed-order Granger tests. Under the original one-lag model, small age errors often add a false reverse arrow while the true forward arrow remains detectable. Adding a second lag changes that pattern, particularly under constant uncertainty. The response depends on where the uncertainty falls along the record.

## Read the three figures in order

1. **Start with one shape.** The upper panels of Figure 00 separate exact X → Y recovery from detection of both arrows under C/C. The lower panels explain how each directional score moves relative to its detection threshold. In the linear system, for example, both arrows were reported on 16/30 inputs at 10 years and 1/30 at 80 years. The median score for the true direction dropped from 0.1186 to 0.0515 but remained well above the one-lag cutoff of 0.00275. The median score for the reverse direction dropped from 0.00307 to 0.00028. [Figure 00](../figures/02_3_1_check_granger_order_sensitivity/00_why_exact_recovery_rises_under_constant_uncertainty.png)
2. **Compare the shapes at the original order.** Figure 01 gives false Y → X detections divided by all requested inputs for each system, shape and error level. C/C accounts for the largest number in the 10-year group. L/L and E/E also contribute. Under localized jitter, neither coupled system reported a false reverse arrow in any of the four groups of 60 inputs. In both systems the one-lag model retained the true direction on every perturbed input, so each false reverse detection explains one missed exact recovery in the original magnitude figures. [Figure 01](../figures/02_3_1_check_granger_order_sensitivity/01_false_reverse_arrows_by_uncertainty_shape.png)
3. **Give both records a longer predictive history.** Figure 02 changes the order on the same X/Y inputs. GC(1) tests the source at 20 years given the target at 20 years. GC(2) jointly tests the source at 20 and 40 years given both lags of the target. Under both models the physical delay remains 20 years. The accurate-date points at the left of each panel show each order's own baseline. [Figure 02](../figures/02_3_1_check_granger_order_sensitivity/02_exact_recovery_with_one_or_two_lags.png)

The earlier regridding controls address why the scores move. Interpolating two records shifted together by half a sample interval can induce reverse predictive evidence even with perfect relative dating. With separate dates at large errors, different portions of the records can contribute opposite signs to the one-lag reverse association. These diagnostics used the constant shape. [Interpolation and relative-timing controls](diagnostics/02_3_granger_age_error/README.md)

## What the longer history changes

The table gives exact recoveries at **80 years RMS age error per record**. Each pair compares GC(1) and GC(2) on identical inputs. The jitter column pools the JA/JA and JB/JB placements.

| System | C/C, out of 30 | L/L, out of 30 | E/E, out of 30 | Jitter, out of 60 |
|---|---:|---:|---:|---:|
| Linear X → Y | 29 → 6 | 30 → 12 | 29 → 20 | 60 → 58 |
| Nonlinear X → Y | 28 → 9 | 30 → 14 | 29 → 19 | 60 → 60 |
| Independent X and Y | 26 → 28 | 21 → 22 | 24 → 28 | 58 → 45 |

In the linear system at 10 years, GC(2) improved C/C exact recovery from 14/30 to 27/30. In the nonlinear system it improved from 16/30 to 25/30. At 80 years the comparison went in the opposite direction for both systems. Every one of the 150 perturbed inputs per coupled system and level retained X → Y at both orders. The differences in their recovery curves therefore come entirely from Y → X detections.

With accurate dates, the linear system had 3/3 exact graphs at both orders. The nonlinear system went from 3/3 to 2/3 and the independent control from 3/3 to 1/3. In the independent system either cross-variable arrow is false. At 80 years under J, the two-lag model recovered 45/60 independent graphs even as it recovered 58/60 and 60/60 of the coupled graphs. The independent control matters when interpreting apparent benefits of a particular shape.

The joint residual whiteness test provides a separate check on the fitted model. At 80 years it rejected at nominal 0.05 for 335/450 inputs under GC(1) and 123/450 under GC(2), pooling all three systems and five pairs. Improved residual diagnostics can coexist with more incorrect arrows in a particular system. All detection frequencies here describe three independent process runs per system, with ten repeated re-datings per run and shape pair. The two jitter placements and the two model orders reuse those runs. This order comparison was motivated by inspecting the pilot.

## Reproduce or inspect

From the repository root, run `.\.venv\Scripts\python.exe 02_3_1_check_granger_order_sensitivity.py` to fit or resume. Add `--figures-only` to read the completed native fits and regenerate the figures. The script verifies the magnitude-study inputs, GC(1) native fits and decisions, and the original figure counts. It reads the original dated inputs for GC(2) and saves its native fits separately. Every case uses the native statsmodels SSR F test at the original nominal 0.05 level.

The two orders receive identical 1,401-point records. Forming the lagged regressors leaves 1,400 response rows at order one and 1,399 at order two. The run completed with **1,809 matched inputs, 3,618 order-specific graph decisions and zero failed fits**. Separate least-squares fits to the registered inputs reproduced all 7,236 directional calls. The earlier C/C and accurate-date diagnostics reproduced all 492 corresponding order-specific graph decisions for the two coupled systems.

- [Paired case decisions and native evidence paths](../data/processed/02_3_1_check_granger_order_sensitivity/case_decisions.csv)
- [Counts, median directional scores and residual diagnostics by shape and order](figure_notes/02_3_1_check_granger_order_sensitivity/counts_by_shape_and_order.csv)
- [Separate counts for each run and X/Y shape pair](figure_notes/02_3_1_check_granger_order_sensitivity/counts_by_run_pair_and_order.csv)
- [Within-input switches in exact recovery](figure_notes/02_3_1_check_granger_order_sensitivity/paired_exact_recovery_counts.csv)
- [Figure captions](figure_notes/02_3_1_check_granger_order_sensitivity/captions.md)
