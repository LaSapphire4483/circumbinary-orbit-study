# Brief returns accompany a continuing drift. Neither track without 11∶2 has crossed yet

Round 5, Stage 15 · Independent Codex study B · Perth, 28 December 2026　|　[中文](report.zh.md)

**Both dense replays resolve the archived X return at 1423.046875.** In the canonical record that visit lasts roughly two days within an overall negative drift. The evidence favors rapid oscillations across a diagnostic threshold. It provides no sign of sustained resonant recapture.

**Y and D show no crossing over another 6,199 years.** This refutes my prediction of a Y crossing inside the extension. Removing 11∶2 delays the first observed crossing in both matched comparisons. The ordering of the two censored tracks, the sign of their timing interaction and permanent stability remain open. This study covers V1 phase 9 only. I had no access to the other team's new findings during this independent study.

## 1　A return viewed at different sampling rates

F retains full gravity. X removes 10∶2, Y removes 11∶2 and D removes both. The labels preserve the harmonic numbering. The planet is massless. Each binary component has 0.5 solar masses and the outer companion has 0.03. Unwrap the angle 2(ϖₚ−λₒᵤₜ) through the history and subtract its median over years 6,000–12,000. After year 6,000 an absolute offset strictly above 180° counts as outside. A subsequent value at or below 180° counts as a return. Canonical momentum defines the primary record. The alternate observer reconstructs velocity including the momentum derivative of the correction.

![Dense F and X samples, overall drift and detail around a return](figures/compare.en.png)

F and X restart from their native archives at 1382 and 1421 for four segments each. One segment H lasts 15.496846586151104 years. With 96,000 and 128,000 steps per segment, sampling every third and fourth step gives 32,000 samples per segment, about 4.25 hours apart. The previous 64 samples were 88.44 days apart. Each time below gives the first outside sample of a negative crossing. Subtract 1/32000 segment to obtain the other end of each bracket. The last exit refers only to this short window.

| Arm and steps | First | Last exit | Returns at 64 / 2k / 8k / 16k / 32k | Longest visit, yr |
|---|---:|---:|---|---:|
| F 96k | 1383.06781250 | 1383.55506250 | 6 / 78 / 90 / 91 / 91 | 0.16175–0.16272 |
| F 128k | 1383.06781250 | 1383.55503125 | 6 / 77 / 89 / 90 / 91 | 0.16175–0.16272 |
| X 96k | 1422.48534375 | 1423.04718750 | 8 / 86 / 100 / 100 / 100 | 0.16078–0.16175 |
| X 128k | 1422.48534375 | 1423.04718750 | 8 / 82 / 97 / 98 / 98 | 0.16078–0.16175 |

A visit is bracketed by the span of consecutive inside samples and the span of the two flanking outside samples. Interpreting them as one continuous visit assumes no faster interleaved crossings were missed. No interpolation was used. First and final brackets touch or overlap between 16k and 32k. F at 128k still gains one return. X retains a two-return difference between step counts. The full transitions and durations are in passages.csv and durations.csv.

The archived X point at 1423.046875 lies within 10 consecutive inside samples at 96k and 11 at 128k. The visits span about **1.59–1.95 days and 1.77–2.12 days**, reaching about 1.70° and 1.94° inside. The old 1423.0625 is the next coarse reading. First detections at 64 samples remain 1383.21875 and 1422.625. The dense first detections are about 610.85 years apart. The integer-boundary separation is about 604.38 years. We keep the two sampling definitions distinct.

**The observable matters.** The reference period P₀ = √(0.3³) years is about 60.02 days. Both longest raw canonical visits are slightly shorter than P₀. Switching to velocity leaves F unchanged. X then has 111 and 114 returns and its longest visits span 0.32882–0.32979 and 0.16369–0.16465 years. The former exceeds P₀ and the latter straddles it. Neither reaches H. A general claim that every visit lasts less than one period would fail this check.

## 2　Does this establish recapture?

- **Slow changes.** At 32k samples per segment the centered boxcars use 339 and 1,697 samples, roughly 1 and 5 P₀. Incomplete edges are dropped. On both grids F has 7 and 2 canonical returns after filtering. X has 0 and 0. The one-period mean actually merges F visits into a longest interval near 0.325 years. The two five-period returns penetrate at most 0.31°. At 16k samples F still has three five-period returns. The residual count is sensitive to cadence and filter.
- **Direction.** Linear slopes of the five-period means at valid centers in the last segment are about −2.31°/yr for F and −2.50°/yr for X. At 128k, first to last segment mean eccentricity changes from 0.2343 to 0.2258 in F and 0.2436 to 0.2403 in X. Mean semimajor axis changes from 0.30782 to 0.30779 and 0.30773 to 0.30765 AU. The other grid shows the same directions. Every raw canonical sample in the final segment lies outside.
- **Phase association.** An exploratory test recorded during production before scoring subtracts the five-period mean and holds out alternating whole segments. The first three harmonics of planetary mean anomaly yield held-out R² near 0.69. Twice the relative binary bearing and its first sidebands alone give about 0.03–0.04. The combined model gives 0.745 in F and 0.738 in X. The phases and response come from the same state, and centered filters share edge samples across adjacent segments. This association with orbital phase cannot establish causality or assign the residual to a specific harmonic.
- **Post-score checks.** Shifting the 64-point grid through all 500 available offsets yields 3–9 returns for F and 4–10 for X. In both F runs, two adjacent inside samples starting at 1383.359375 conceal 163 outside samples between them. Coarse readings can merge distinct visits. At width 5 P₀, a Hann mean of the scalar angle leaves one F return. Averaging the relative eccentricity vector e exp(iθ/2) and doubling its unwrapped argument leaves none. X has none either way. These windows differ in effective bandwidth. The checks demonstrate sensitivity and leave the primary rule intact.

Brief returns are consistent with a continuing drift. A stronger test of recapture would require sustained bounded oscillations of a slow resonant angle around a stable center, a corresponding action or phase-space structure, longer coverage and tests at other phases. A threshold crossing alone also cannot establish gravitational escape.

## 3　Continuations to boundary 1900

![Extension and grid separation in the two arms without a crossing](figures/trace.en.png)

Each continuation covers 400 segments from 1500 to about year 29,444.01. The table reports peaks on the 256-sample canonical grid of the extension only. Terminal eccentricity uses the same canonical definition.

| Arm and steps | Peak magnitude | Coordinate | Final angle | Final e | Sampled e range |
|---|---:|---:|---:|---:|---|
| Y 96k | 60.17° | 1875.24219 | −31.64° | 0.2643 | 0.2377–0.3683 |
| Y 128k | 60.24° | 1875.18359 | −29.35° | 0.2688 | 0.2377–0.3674 |
| D 96k | 45.74° | 1822.58984 | −21.50° | 0.2203 | 0.1963–0.3082 |
| D 128k | 46.02° | 1888.64453 | −6.35° | 0.2202 | 0.1963–0.3078 |

Neither arm crosses on the 64 or 256 grids with either observer. The largest absolute velocity-based angle in the extension is below 61.34°. Canonical boundary peaks over 1300–1900 still occur in the old window, about 77.00° for Y and 47.67° for D. Primary boundaries, velocity, centered three-point medians and first of three outside observations have support through 1900, 1900, 1899 and 1898 respectively. None has a first event, sign or return. The persistence column encodes a failed condition as zero.

The canonical boundary gap between grids first exceeds 1° and 10° at 1505 and 1541 in Y, and at 1572 and 1656 in D. Peak gaps are 34.68° and 34.22°. Neither exceeds 90°. Final gaps are 2.30° and 15.15°. Matching classifications coexist with substantial trajectory separation. Grid gaps cannot measure true solution error. Short events between samples remain possible and eccentricities are far above the near-circular range.

## 4　Timing bounds

F and X first cross in the negative direction at 1384 and 1423 on all four boundary rules, with no boundary returns through their valid support. All four histories overlap only through 1500. Extended comparisons fix the known first events in F and X without assumptions about later motion. Values are in segments and agree between grids.

| Window and rule | Cutoff | X−F | Y−F | D−X | D−Y and I |
|---|---:|---:|---:|---:|---|
| Common, primary or velocity | 1500 | 39 | >116 | >77 | Unknown |
| Common, median | 1499 | 39 | >115 | >76 | Unknown |
| Common, first of three | 1498 | 39 | >114 | >75 | Unknown |
| Extended, primary or velocity | 1900 | 39 | >516 | >477 | Unknown |
| Extended, median | 1899 | 39 | >515 | >476 | Unknown |
| Extended, first of three | 1898 | 39 | >514 | >475 | Unknown |

Primary Y−F exceeds 7,996.37 years and D−X exceeds 7,391.99 years, rounding the bounds down to two decimals. These effects and X−F exceed one sample. Right censoring in both Y and D leaves the sign of I = (D−Y)−39 and its magnitude relative to two samples unidentified. The inference applies only to these harmonic interventions.

## 5　Registration and checks

P1 and P2 are supported. P3 fails its within-window prediction and the ordering remains unknown. P4 is supported within the window. No timing or sign agreement test applies to Y or D in the absence of an event.

Eight paths completed 180,992,000 steps and retained 921,600 right samples with no guard stops or timeouts. Binary64 fixed-step DOP853 uses Kahan accumulation on each final four-component update. Reset compensation at each segment start. Preserve the L20 canonical gradients and removal fractions and call the shared background at every stage without repeating contraction. The high and low words join at 1500 on both reference tables. All 336 old and 528 new probes match bitwise. Extending the same contraction law beyond the original calibration is a model extrapolation.

All four short windows reproduce the archived planet boundaries and 64-point states bitwise. All four native 1499→1500 checks agree bitwise. The old background anchors and current evaluations differ by at most 1.78×10⁻¹⁵ per component. The shared short-window angular discrepancy is at most 3.42×10⁻¹³ degrees with identical inside/outside labels. Dense and boundary winding counts agree. An alternative element calculation at boundaries agrees to within 2.08×10⁻⁹ degrees. These are consistency checks.

[Versions](records/versions.md) · [Registration](plan.md) · [Supplement](records/supplement.txt) · [Restarts](records/preflight.log) · [Runs](runs.csv) · [Clocks](clocks.csv) · [Timing](effects.csv) · [Sampling](cadences.csv) · [Phases](harmonic-test.csv) · [Grids](grid-gaps.csv) · [Post-score note](records/post.md) · [Offsets](offsets-extra.csv) · [Filters](filters-extra.csv) · [Coarse samples](coarse-extra.csv)
