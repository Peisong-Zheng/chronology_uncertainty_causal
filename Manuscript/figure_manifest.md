# Figure sources for the NPG working manuscript

The figures are numbered in the order used in the [manuscript](main.pdf). Each link in the second column opens the original numbered plot in the research workspace. The 17 manuscript files contain eight main figures and nine appendix figures.

## Main text

| Figure | Original project plot | What the figure contributes |
| --- | --- | --- |
| [1](figures/f01.pdf) | [Bivariate systems, 00](../figures/02_check_causal_pipeline/00_model_truth.pdf) and [Common-driver networks, 04](../figures/03_check_common_driver/04_common_driver_networks.pdf) | Each of (a–c) pairs one bivariate system with its equilibrium response curve. The networks in (g,h) share a common driver, and only (h) includes a direct X-to-Y influence. |
| [2](figures/f02.pdf) | [Bivariate main study, 01](../figures/02_check_causal_pipeline/01_where_dating_error_falls.pdf) and [Bivariate main study, 06](../figures/02_check_causal_pipeline/06_how_far_records_drift_apart.pdf) | The four shapes and two localized placements appear above the inter-record RMS age difference and fraction of the interval displaced by more than the planted 20-year lag. |
| [3](figures/f03.pdf) | [Bivariate main study, 07](../figures/02_check_causal_pipeline/07_shape_recovery.pdf) | Counts exact recovery under matching X/Y shapes in the linear, saturating and independent systems. Accurate dates provide the reference for each system. |
| [4](figures/f04.pdf) | [Localized uncertainty in the driver or response, 01](../figures/02_10_check_jitter_assignment/01_record_assignment.pdf) | Counts inferred reverse arrows when localized uncertainty falls on X versus Y. The other record has constant uncertainty, and both record targets stay fixed. |
| [5](figures/f05.pdf) | [Magnitude study, 04](../figures/02_3_check_uncertainty_escalation/04_linear_shape_response.pdf) | Shows how exact recovery changes with the single-record RMS from 10 to 80 years in the linear system. |
| [6](figures/f06.pdf) | [Granger order study, 00](../figures/02_3_1_check_granger_order_sensitivity/00_why_exact_recovery_rises_under_constant_uncertainty.pdf) | Separates correct one-way and incorrect bidirectional decisions in the one-lag Granger fit (upper panels) from the forward and reverse predictive scores on the same inputs (lower panels). |
| [7](figures/f07.pdf) | [Common driver, 02](../figures/03_check_common_driver/02_xy_recovery_with_and_without_z.pdf) | Compares the X–Y decision with and without Z across date assignments and two generating systems. |
| [8](figures/f08.pdf) | [Shape of uncertainty in Z, 01](../figures/03_1_check_driver_uncertainty_shape/01_xy_decisions_by_shape_of_z_uncertainty.pdf) | Shows how changing the shape of uncertainty in Z alone affects exclusive-direction recovery (top) and forward-arrow detection (bottom). |

## Article appendices

| Figure | Original project plot | What the figure contributes |
| --- | --- | --- |
| [A1](figures/fa01.pdf) | [Bivariate main study, 08](../figures/02_check_causal_pipeline/08_experiment_workflow.pdf) | Separates independently generated process runs from the chronology draws of the same records within each run in the main bivariate comparison. |
| [D1](figures/fd01.pdf) | [Localized interval placement, 01](../figures/02_9_check_jitter_overlap/01_window_overlap.pdf) | Compares coincident and separated placements of the three localized windows in the two records. |
| [D2](figures/fd02.pdf) | [Localized interval width, 00](../figures/02_12_check_jitter_window_width/00_how_window_width_redistributes_error.pdf) | Shows how width changes the severity and duration of inter-record age differences at comparable whole-record RMS. |
| [E1](figures/fe01.pdf) | [Granger model order, 02](../figures/02_3_1_check_granger_order_sensitivity/02_exact_recovery_with_one_or_two_lags.pdf) | Compares exact recovery with one- and two-lag Granger fits on identical inputs. |
| [E2](figures/fe02.pdf) | [Magnitude study, 05](../figures/02_3_check_uncertainty_escalation/05_nonlinear_shape_response.pdf) | Gives the magnitude comparison for the saturating nonlinear coupling model. |
| [E3](figures/fe03.pdf) | [Magnitude study, 06](../figures/02_3_check_uncertainty_escalation/06_independent_shape_response.pdf) | Gives the magnitude comparison for the independent control, in which neither cross-variable arrow is present. |
| [F1](figures/ff01.pdf) | [Delay sensitivity, 01](../figures/02_11_check_causal_lag_sensitivity/01_exact_recovery_by_delay.pdf) | Compares recovery at 20- and 40-year physical delay with delay-appropriate model settings. |
| [F2](figures/ff02.pdf) | [Process memory, 01](../figures/02_13_check_process_memory/01_forward_reconstruction_and_reverse_timing.pdf) | Separates CCM forward reconstruction skill and unresolved reverse timing as intrinsic memory varies. |
| [G1](figures/fg01.pdf) | [Common driver, 03](../figures/03_check_common_driver/03_wrong_arrows_and_unresolved_decisions.pdf) | Separates false arrows, missed direct effects and unresolved evidence for X and Y when Z is included in the analysis. |

## Figure preparation and verification

The [figure script](../make_figures.py) reads the clean PDFs linked above. Source order in each row is top to bottom. Figure 1 gives both source plates the same width. The separate [03 check figure](../figures/03_check_common_driver/00_system_design.pdf) includes the simulated time series. Figure 2 centers its two plates at their original widths and places the shape profiles above the inter-record age differences. Figure 2(e,f) correspond to panels (a,b) in the second source.

The script checks the source labels and writes the manuscript labels into the vector artwork. In Figure 1, each bivariate column has one label at its top and the common-driver networks retain (g,h). Canonical PDFs and captioned PNGs are in [the project figure directory](../figures/make_figures/). The [synchronization script](../sync_manuscript_figures.py) publishes the PDFs to the article and maintains the SHA-256 digests below.

~~~text
f01.pdf  b31d1ce19f59c5dce2fb4afe6816e244ce4be0d25cf3c96f27eedbded8bc7eef
f02.pdf  ce83b85483702bdcccf98940d19824d2057f6543df81aec260e5c4809ab4e31c
f03.pdf  066d805c6123d742c2080f2fd124cbaf81804288cf4ffb8a71a880b990fdd60d
f04.pdf  c3c97702e8864d1e45c9535364a88c2b32203e27f8b1a5e03001f478d0d3d68c
f05.pdf  a773769b2a506d696fd34d3117907e31818a9e56d36a462b93fb195401ca73b2
f06.pdf  73bdbafaa889a8c2046606e111f20a027e4b5766895c8c6112f74d8c573cc033
f07.pdf  3d425cef3dd76cfc58ed6861866678c3db5575a9f32e7c2c35413655653229f2
f08.pdf  a6ad69353743e549bf1aaefe1cc95260c6674354b651b9854e914516f4d65ebb
fa01.pdf  ba9c96d19f99b6410541e99731abcf3de09eb8f98b48fc544a56d8f10b1d02c4
fd01.pdf  6a88ba8780529a3b4c0fd582736b1764a8d05b2a040c435f79263776591d63e1
fd02.pdf  d21060567eb13a9ef586ad297cdfc36963f95a71cf2c9320774e82cd51f6ba00
fe01.pdf  bf1f3ada82273e7ed2d369b858813d5d3d69fa48e5bce25f8e4db7c41d9a7fe2
fe02.pdf  7ad03acec87de065997efc73f4f39e61ad61173562762d6050b9a74208b08232
fe03.pdf  8a1e71bd7fb5c2952680d44c15b1181bccc7183272b557b5061b6026252b84e1
ff01.pdf  e4948af0218f2cceae67226dbe1b8ec645ec5cebc430259ca2220c9b87e6610d
ff02.pdf  fc5010ba409c0ba685e1e7d0b3cce4b002e5023d377b07fd8ac0e26106790b31
fg01.pdf  d82894f9ace9e7779fb418ff383977ecca3d8c8aa1a3e29d0bd0ef4b74f6fe7d
~~~
