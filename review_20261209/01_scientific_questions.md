# Scientific questions: what is asked now and how to ask it better

## What the project currently asks

The manuscript states three questions at the end of its introduction. The scripts add four more that the manuscript treats as sensitivities.

| # | Question as currently posed | Experiment | Status |
|---|---|---|---|
| Q1a | At equal RMS age error per record, does recovery of a known direction change when uncertainty is spread across the record or concentrated in a few intervals? | 02 (CC, LL, EE, JAJA, JBJB at 20 yr) | Main |
| Q1b | Does it matter whether the uncertain intervals of X and Y coincide? | 02_9 | Folded into Q1 |
| Q1c | Does it matter which record, driver or response, carries the localized uncertainty? | 02_10 | Folded into Q1 |
| Q2 | As age error grows relative to the physical lag, how often does each method miss the true influence, add a false reverse influence, or leave direction unresolved? | 02_3 (10, 20, 40, 80 yr) | Main |
| Q3 | When two accurately dated records share a common driver, can uncertainty in the driver's chronology create a false direct link or obscure a real one? | 03, 03_1 | Main |
| S1 | Why does one-lag Granger recovery rise with error, and does a second lag change it? | 02_3_1 | Sensitivity |
| S2 | Does a longer physical delay change the result? | 02_11 | Sensitivity |
| S3 | At fixed RMS, does the width of the localized windows matter? | 02_12 | Sensitivity |
| S4 | Does process memory explain the high CCM-LS recovery? | 02_13 | Sensitivity |

## Problems with the current wording

### The central gap

**The questions ask "does it change?" and never name what should predict the change.** The paper then supplies a predictor after the fact: the fraction of the record where the X–Y age gap exceeds one lag. That predictor fails against the project's own magnitude data.

For independent Gaussian errors the gap has standard deviation √2·σ, so the exposed fraction under C/C can be calculated. The 20-year value reproduces the reported 49%. The other three values are my calculation, not project output.

| C/C target RMS (yr) | Exposed fraction, gap > 20 yr | PCMCI+ exact, linear | GC(1) exact, linear | LKIF exact, linear |
|---:|---:|---:|---:|---:|
| 10 | about 16% | about 9/30 | 14/30 | 25/30 |
| 20 | 49% (reported) | 8/30 | 19/30 | 23/30 |
| 40 | about 72% | about 10/30 | 29/30 | about 11/30 |
| 80 | about 86% | about 12/30 | 29/30 | 6/30 |

PCMCI+ and approximate LKIF counts are read from manuscript Figure 5. The exposed fraction rises fivefold while PCMCI+ stays flat and GC(1) improves. C/C at 10 years and J/J at 20 years have nearly the same exposed fraction (about 16%), and PCMCI+ recovers about 9/30 against 58/60.

A different quantity fits the same data better: **the fraction of samples whose dates were moved at all**. It is 100% for C, L and E at every magnitude and 30% for J at every magnitude, and J recovery stays near 100% from 10 to 80 years. The width experiment agrees (15%, 30%, 45% touched gives 60, 58, 55 of 60). The paper cannot currently tell these two explanations apart, and they have different implications for a reader. One says relative timing matters. The other says that leaving most of a record on its native grid matters, which may be partly an interpolation effect.

### Other wording problems

- **The introduction asks for a threshold that the project refuses to give.** Line 31 of `main.tex` asks "what the tolerance threshold is". `AGENTS.md` and the Discussion both rule out safe thresholds. Remove the phrase or the reader will look for an answer.
- **Q1 is three questions.** Shape, coincidence and assignment have different controls, different outcomes and different caveats. Each needs its own sentence and its own stated outcome variable.
- **Q1c claims a role effect that the design cannot isolate.** X and Y differ in role and in memory (500 against 200 years). The scope document already says this ("cannot by themselves isolate a causal-role effect"). The manuscript says "the two records also played different roles". Either add the memory-swapped control or word the question as "which record" in this specific system.
- **Q2 says "relative to the physical lag".** The lag, the grid spacing and the main RMS level are all 20 years. The data cannot distinguish error relative to lag from error relative to grid spacing. The question should name the ratio it tests.
- **"Each method" invites a ranking.** The four methods run at fixed, unequal settings (GC with one lag, LKIF with five, PCMCI+ with contemporaneous links allowed, CCM with a lag screen that operates over hundreds of years). The questions should be about decision components within a method, which is what the results actually support.
- **No question addresses agreement within an age ensemble.** The earlier review named "within-ensemble agreement does not establish correctness" as the strongest contribution. The data contain it (ten re-datings of one run can agree 19/20 on a wrong reverse arrow). The current three questions do not ask it.
- **Outcome vocabulary drifts.** Jitter and localized, lag and delay, case, scenario, input and re-dating, Liang–Kleeman and LKIF all alternate. A question is only specific if its nouns are fixed.

## Proposed replacement questions

Each question names the manipulated quantity, the held quantity, the outcome and what result would count against the expectation.

**P1. Which summary of a pair of chronologies predicts loss of an exclusive direction?**
Hold the single-record RMS error fixed. Compare three candidate predictors across all shape, width and magnitude settings: (a) inter-record RMS gap, (b) fraction of the record with a gap above one lag, (c) fraction of samples displaced at all. Outcome: exact recovery per run. The answer is a plot of recovery against each predictor over every condition already computed. A predictor is rejected if conditions with equal predictor values differ by more than the run-to-run spread. The existing data already reject (a) and seriously weaken (b).

**P2. Is the damage caused by relative mistiming or by re-interpolation?**
Hold RMS and shape fixed. Compare independent X and Y errors with a common error applied to both records, which has zero relative mistiming and full re-interpolation. Outcome: false reverse arrows and unresolved links. If the common-error arm reproduces most of the loss, the mechanism is the regridding step, and the paper's framing changes.

**P3. When the true arrow survives, which wrong conclusion appears: feedback or an unresolved direction?**
This is the abstract's message stated as a question. Outcome: four mutually exclusive graph states per case (exact, true plus reverse, true plus unresolved, true arrow lost). It applies to both the bivariate and the common-driver systems and replaces "how often does recovery change".

**P4. Is error measured against the causal delay, the sampling interval or the process memory?**
Vary σ/Δ, σ/L and σ/T separately. Today Δ = L = 20 years and only L has been changed, once, together with the model order. Outcome: the same four graph states. One result already bears on this: CCM lag profiles peak near −160 years, far from the 20-year delay, which would explain why 10–80 years of error barely moves CCM-LS.

**P5. Does a localized-uncertainty advantage depend on where the windows fall relative to each other and to each record?**
Split into P5a (coincident against separated windows, already 02_9) and P5b (which record carries them, 02_10, with a memory-swapped arm so that role and memory are separated).

**P6. With X and Y on true dates, does mistiming a measured common driver create a false direct link or only blur exclusivity of a true one?**
This is the current Q3 with its outcome made explicit. The existing answer is clean: false links are rare (0–2 of 30), loss of exclusivity is common for PCMCI+ (10–16 of 30).

**P7. Does agreement among re-datings of one record pair indicate a correct direction?**
Outcome: for each run, the share of its re-datings that agree on a graph, against whether that graph is right. This needs many runs, since the unit is the run.

A short paper can carry P1 to P3 and P6 as its main questions, with P4, P5 and P7 as supporting analyses.

## Manuscript state that affects the questions

The introduction currently holds two or three drafts of the same paragraphs. Lines 34 and 55–57 both summarize Smirnov et al. Lines 61 and 72 are identical. Lines 28 and 93 cover the same applications. Lines 96–102 are loose fragments. There are typos at "algorithem", "chronoloigy" and "growthing exporation". The three questions appear at line 67 before the paragraphs that motivate them (lines 70–76). The abstract reports nothing on Q2. Until one draft is chosen, the questions cannot be judged against a single motivation.
