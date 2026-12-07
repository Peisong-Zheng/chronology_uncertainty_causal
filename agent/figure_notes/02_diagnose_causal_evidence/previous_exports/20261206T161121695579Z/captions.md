# Figure captions

PDFs contain the plots. PNGs include the captions below.

## 00_run_variation

Each line shows how PCMCI+ recovery changed in one run when constant uncertainty in X and Y was replaced by jitter at matching ages. From left to right, compare CC with both matching jitter placements pooled (JA–JA and JB–JB). Each point gives the percentage of all requested chronology draws in that run for which the method recovered the complete relationship: X → Y alone in the coupled systems, or neither arrow in the independent system, with both directions resolved and usable. Lines connect the two percentages from the same run. The small horizontal offsets separate overlapping points. The comparison uses 3 independent runs of each system and 10 chronology draws per run and X/Y shape pair. Each perturbed record has a 20-year RMS age-error target.

## 01_native_score_changes

The points show how re-dating changes each method’s score for each causal direction relative to accurate dates. Both records have constant uncertainty or have local uncertainty at the same ages, at a target of 20 years. Each score is compared with the accurate-date score in the same run. Dots give the median change and line segments span the middle half of finite, usable case-level changes, including nonsignificant scores. A positive change means the score increased after re-dating. Axes within each method share a scale; units differ between methods. CCM here is the raw zero-shift correlation rather than the maximum over the lag scan. The quartiles and usable/requested counts for each of the four shapes are in native_score_change_quartiles.csv. The comparison uses 3 independent runs of each system and 10 chronology draws per run and X/Y shape pair.

## 02_ccm_decision_stages

CCM’s timing check determines which initially detected arrows are retained. Counts use every requested test of the indicated direction. Accurate dates have one input per run. Changed dates pool the five main X/Y shape pairs (CC, LL, EE, JAJA and JBJB). Raw CCM is tested against the cut-and-swap surrogates at zero shift. The lag screen can retain, reject or leave unresolved an initially significant relationship. A raw nonsignificant relationship cannot be promoted. The first and second rows describe successive stages of the same cases. The full stage breakdown, including nonsignificance and unavailable raw tests for each arrangement, is in ccm_states_by_pair.csv. The comparison uses 3 independent runs of each system and 10 chronology draws per run and X/Y shape pair. Each perturbed record has a 20-year RMS age-error target.

## 03_ccm_lag_profiles

The curves show how well CCM reconstructs the proposed cause at earlier and later times in one run of each system. Run 1, the first chronology draw and the accurate reference are selected before inspecting results. Solid lines show the constant–constant example at the 20-year target, dashed lines the accurate reference, and shading the pointwise range across the constant and two localized examples (JA–JA and JB–JB). Shading describes three selected inputs. Each line averages the paired-library skills at a given shift. Markers identify the best shift for the constant-error curves. Left of zero, CCM tests an earlier value of the proposed cause. A negative interior peak supports temporal compatibility with the tested direction. Each decision also requires the raw surrogate test and the library-level screen. The peak of the plotted average does not estimate the known 20-year physical response delay. Selected profiles missing: 0. The comparison uses 3 independent runs of each system and 10 chronology draws per run and X/Y shape pair. Each perturbed record has a 20-year RMS age-error target.
