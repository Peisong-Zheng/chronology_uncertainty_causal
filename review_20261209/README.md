# Project review, 9 December 2026

A read-only review of the research in this workspace. No existing file was changed.

| File | Content |
|---|---|
| [01_scientific_questions.md](01_scientific_questions.md) | The questions the project currently asks, where their wording is weak, and a sharper replacement set. |
| [02_design_and_sensitivity.md](02_design_and_sensitivity.md) | Problems in the experimental design and sensitivity studies, with proposed experiments in priority order. |
| [03_figures.md](03_figures.md) | Figure-by-figure problems and the figures that are missing. |

## The five findings that matter most

1. **The manuscript's explanatory quantity does not explain its own results.** The paper explains the shape effect by the fraction of the record where the X–Y age gap exceeds the 20-year lag (49% for C/C, 16% for J/J). In the magnitude experiment that fraction rises from roughly 16% to 86% for C/C between 10 and 80 years RMS, yet PCMCI+ exact recovery stays flat at 27–40%, and GC(1) recovery *rises*. C/C at 10 years has about the same exposed fraction as J/J at 20 years but recovers 9/30 against 58/60. See [01](01_scientific_questions.md#the-central-gap).
2. **Shape is confounded with the fraction of samples that are interpolated at all.** Under J, 70% of each record keeps its exact native values. Under C, L and E every sample is re-interpolated. The project's own diagnostic shows that interpolation alone, with zero relative timing error, produces a false GC reverse arrow in 3/3 runs. No experiment separates the two explanations. See [02](02_design_and_sensitivity.md#1-separate-relative-timing-error-from-interpolation).
3. **Three process runs carry every claim, and replication is cheap.** Run-level spread is as large as the effects (19, 9 and 0 false reverse arrows out of 20). The logged cost of the 999-input pilot was 49 minutes. A 30-run confirmation of the headline contrasts is affordable.
4. **The sampling interval, the causal delay and the main RMS level are all 20 years.** The magnitude axis cannot say whether error matters relative to the delay or relative to the grid. GC(1) is worst at 10 years, which is half a grid step.
5. **The manuscript does not yet show its headline message in a figure.** The abstract's claim is that detection persists while exclusivity fails. Figure 3 shows only exact recovery. The decomposition exists only in text and in an unused workspace figure.

## Basis and limits of this review

I read `Manuscript/main.tex`, the project guides, the design and results records under `agent/`, the earlier three-reviewer synthesis, and inspected all 17 manuscript figures plus eight workspace figures. `data/` is absent on this machine and `figures/02_check_causal_pipeline/` and `figures/02_3_check_uncertainty_escalation/` are not present, so I saw those plots only through their composites in `figures/make_figures/`. I did not recompute any reported number. Where I derive a number myself, the text says so.
