# Experimental design and sensitivity studies

Items are in priority order. Each states the problem, the evidence in the workspace and a proposed experiment. None of the proposals changes an estimator or tunes a process parameter to improve arrows.

## What already works well

- Paired design: the same climate values under different dates, and the same dates across systems and methods.
- Accurate-date references are kept for every system and setting, including the unfavorable ones.
- Detection, false reverse arrows and unresolved evidence are stored separately against a requested denominator.
- The Z-only contrast in 03 holds the whole X/Y input fixed, so any change is attributable to Z's dates.
- Provenance, byte-level reuse checks and audits are thorough.

## 1. Separate relative timing error from interpolation

**Problem.** Every re-dated record is linearly interpolated back to the 20-year grid. The error field has a 500-year correlation length and about 20 years SD, so locally it is close to a rigid sub-sample shift. A fractional shift turns linear interpolation into a two-point moving average whose weights drift slowly along the record. That changes each record's autocorrelation regardless of the other record.

**Evidence.** The manuscript's own diagnostic (Appendix E): shifting both accurate linear records together by half a sample gave a false GC(1) reverse arrow in 3/3 runs, and none at shifts of zero or one full sample. GC(1) exact recovery under C/C is lowest at 10 years RMS, which is half a grid step, and recovers at 40 and 80. PCMCI+ "unresolved" outcomes are contemporaneous links, which interpolation can create by sharing native observations between neighbours. Under J, 70% of samples keep their exact native values, and J recovers near 100% at every magnitude.

**Proposed experiments.**

| Arm | X error | Y error | Relative mistiming | Re-interpolated samples |
|---|---|---|---|---|
| Existing C/C | field a | field b | yes | 100% |
| Common error | field a | field a | none | 100% |
| One record only | field a | none | yes | 100% of X, 0% of Y |
| J with a floor | J windows plus 3–5 yr SD elsewhere, RMS matched | same | mostly in windows | 100% |
| Existing J/J | J | J | in windows | 30% |

Run these at 10 and 20 years for the linear and independent systems. If the common-error arm reproduces the false reverse and unresolved outcomes, the main driver is regridding. If the J-with-floor arm loses the J advantage, the shape result is about untouched samples. Either outcome changes the paper's first conclusion, so this is the most important missing control.

A second, smaller check: repeat one contrast (C/C against J/J, 20 years) with a different interpolant. The result should be reported as workflow sensitivity. It does not replace the production setting.

## 2. Replicate at the level of the process run

**Problem.** Three runs per system support every statement. Ten re-datings within a run are not independent replicates of the system. Pooled denominators of 30 and 60 read as sample sizes, and the abstract leads with them.

**Evidence.** GC false reverse arrows by run: 19, 9, 0 out of 20. PCMCI+ C/C exact recovery by run in the linear system: 0, 1 and 7 out of 10. LKIF's whole Z-shape effect comes from one run that already failed on accurate dates. GC(2) returns false arrows in two of three accurately dated independent runs, so even the baseline false-positive rate is unknown. With three runs, an accurate-date "3/3" cannot distinguish a 100% method from a 70% one.

**Cost.** The logged 999-input, four-method pilot took 2,930 s with 32 workers. That is about three seconds of wall time per input.

**Proposed experiment.** Freeze four headline contrasts before running: C/C against J/J at 20 years; C/J against J/C; Z-only against accurate in the direct-link system; C/C at 10 against 80 years. Generate 30 new runs per system with five re-datings each. For the first contrast that is 30 × 3 systems × (1 + 5 + 5) = 990 inputs, about the size of the completed pilot. Report each contrast as the distribution of within-run differences across runs, with an interval from resampling runs. Keep the three existing runs as the pilot and do not merge them.

Separately, estimate accurate-date false-positive and detection rates on a few hundred runs for GC and LKIF, which are cheap, and on as many as affordable for PCMCI+ and CCM-LS. Without this, "re-dating introduced an arrow" cannot be separated from "this method sometimes reports an arrow on this process".

## 3. Break the equality of grid spacing, delay and error level

**Problem.** Δ = L = 20 years and the main σ = 20 years. Four timescales matter (Δ, L, σ, memory T) plus the error correlation length ℓ = 500 years, which equals T_X. Only σ has been swept.

**Evidence.** 02_11 moves L to 40 years but changes GC and LKIF order at the same time, as the manuscript admits. The fixed-order arm exists in the workspace and is not shown.

**Proposed experiments.**
- Show the fixed-order delay comparison (GC(2), LKIF(5) at both delays) beside the adapted-order one.
- Add one arm with L = 3 or 4 steps so that σ/L and σ/Δ can be separated at the existing σ levels.
- Sweep ℓ at fixed σ = 20 years, for example 100, 500 and 2,000 years. A short ℓ produces local stretching and compression. A long ℓ approaches a rigid offset, which Smirnov et al. found harmless. The current results belong to one point on this axis, and ℓ is arguably a more consequential property of real age models than the L and E shapes.
- Extend σ for CCM-LS until it fails, or state that order rejection prevents this. Its lag profile peaks near −160 years, so 80 years may simply be too small to test it.

## 4. Isolate the role effect in 02_10

**Problem.** "Localized on Y gives false reverse arrows, localized on X gives none" is reported as a difference between driver and response. X has 500-year memory and Y 200-year memory, so the swap also moves the constant-uncertainty arm onto the longer-memory record.

**Proposed experiment.** Repeat C/J against J/C with memories swapped (X 200, Y 500) and with equal memories. 02_13 already built paired memory settings, so the generator work exists. If the asymmetry follows memory, the finding is about smoothing a short-memory record. If it follows role, the current wording stands.

## 5. Coupling strength is at a ceiling

**Problem.** K = 4 makes the driven part of Y about twice its background SD. Forward detection is 100% almost everywhere, so "the true arrow survived" carries little information and the whole study is about reverse and unresolved outcomes. Paleoclimate couplings are usually far weaker.

**Proposed experiment.** One additional level, for example K = 1, for C/C and J/J at 20 years. The question is whether the true arrow is then lost before a false one appears. This is a sensitivity on an axis the project deferred, and the paper needs at least one point on it to bound its claim.

## 6. Method configuration issues that affect interpretation

- **PCMCI+ unresolved links.** The outcome that drives most PCMCI+ losses is a contemporaneous link with no orientation. Report how many lost cases are lag-zero links, and what the count would be if contemporaneous links were reported separately from the lagged graph. A reader using lagged-only PCMCI would see a different result.
- **Holm correction on top of PCMCI+.** The arrow rule requires a native directed link and a Holm-adjusted p value at the same lag. This is a project-specific rule. State how often the two criteria disagree.
- **GC order.** One lag matches the generator but not the interpolated data. Residual whiteness is rejected in 335 of 450 order-one fits at 80 years. Since GC(1) and GC(2) reverse the magnitude trend, neither can be the single "Granger" result. Present both in the main text.
- **LKIF.** It already misses the direct link in one of three accurate common-driver runs. That baseline needs the larger run count before any re-dating effect on LKIF in 03 is interpretable.
- **CCM-LS.** The process is linear and stochastic, outside CCM's deterministic setting. Raw CCM is significant in both directions and the lag screen makes the decision. The manuscript says this in the appendix. It should say it where CCM-LS first appears as "robust".

## 7. The common-driver design

- The Z-shape experiment uses JA only. The bivariate study found that placement matters, so add JB, or state that one placement was tested.
- Which-records-are-re-dated uses constant uncertainty only. One localized arm for "X and Y re-dated" would connect the two halves of the paper.
- The three-variable systems use different gains (2, 2, 1) and memories (500, 200, 200) from the bivariate systems. Say so in the main text, so that readers do not compare panels across the two parts.
- Pairwise analysis without Z fails on accurate dates in most runs. That is the expected confounding result and is a good baseline. It should be described as such and not as a method weakness.

## 8. Realism of the uncertainty shapes

The shapes are idealized, and the paper says so. Three additions would let a paleoclimate reader map them to an archive.

- **Tie-point shape.** Real age models are tight at dated horizons and loose between them. That is closer to the inverse of J: narrow well-dated nodes, broad uncertain spans. One such shape at matched RMS would test whether "well-dated fraction" still predicts recovery.
- **Correlated X and Y errors.** Records tied to shared horizons or to a common timescale have correlated errors. A single arm with correlation 0.5 or 0.9 bridges the independent case and the common-error control in item 1.
- **A constant offset component.** With ℓ = 500 years over 28 kyr the fields contain almost no whole-record offset. Methods here scan at most five lags (100 years). One arm with a rigid offset of 20–40 years would show what the lag window absorbs.

## 9. Reporting units and pooling

- Pooling JA and JB gives 60 cases against 30 for other shapes. Report J as two rows of 30, or report all rows as run-level fractions.
- Report realized, per-draw RMS and exposure, not only pooled values. Individual curves keep natural variation, so recovery can be regressed on per-draw quantities within a run. This uses existing outputs and directly serves question P1.
- State in one table the number of independent runs behind every figure. Several appendix figures (E1, F2) display 12 or more panels that each rest on three runs.

## Suggested order of work

| Step | New fits needed | Purpose |
|---|---|---|
| A. Recovery against candidate predictors, per condition and per draw | none | Tests the paper's stated mechanism with existing outputs |
| B. Four-state decomposition for every existing figure | none | Makes the headline message visible |
| C. Common-error, one-record and J-with-floor arms | a few hundred inputs | Separates mistiming from interpolation |
| D. 30-run confirmation of four frozen contrasts | about 1,000–3,000 inputs | Moves claims from three runs to a distribution over runs |
| E. Memory-swapped assignment arm | about 250 inputs | Resolves role against memory |
| F. ℓ sweep, longer delay at fixed order, one weaker K | a few hundred inputs each | Bounds the scope statements |
| G. Tie-point shape, correlated errors, JB for Z | optional | Applicability |

Steps A and B cost nothing and may change which of C to G are needed. Step C decides what the paper's first conclusion is, so it should precede any further writing of the Discussion.
