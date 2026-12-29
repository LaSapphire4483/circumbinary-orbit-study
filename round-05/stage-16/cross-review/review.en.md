# How can a five-hour visit shift a reading by eight months?

Round 5, Stage 16 · Private review after both final seals · Perth, 29 December 2026　|　[中文](review.zh.md)

**Neon reproduced the grazing visit and the sampling miss.** From identical states at edge 1500, both codes agreed closely in D. In Y, separation depended strongly on the starting state in the final hundred segments. None of the 32 long paths showed a crossing of ±180° on the sampled support. This classification still allows substantial phase differences.

## 1　Two different visits

X removes the harmonic labeled 10:2. The clock unwraps 2(planetary longitude of periapse − outer mean longitude) along the history and subtracts the median over years 6000–12000. After year 6000, strict absolute deviation above 180° is outside and a return is at or below 180°. The primary observable uses canonical momentum. The physical velocity observable includes the applied Hamiltonian's momentum derivative correction. We score the two separately.

- **The roughly two-day visit** near 1423.046875 appears on all four canonical series across both solvers and integration grids. The 32k sampling brackets together span about 1.592–2.123 days. Every-step replay narrows that range to 1.680–1.946 days. Centered means over one or five reference planetary periods remove X returns from both observables. Such excursions alone are insufficient evidence of physical recapture.
- **The roughly five-hour visit** near 1423.10094 appears only on the Neon X velocity series at 128,000 steps per segment. One step is about 1.061 hours. Five consecutive endpoints inside run from 1423.1009140625 through 1423.1009453125, at most 0.025578° inside. The adjacent outside samples are 1423.10090625 and 1423.100953125. Assuming no additional crossings between samples, four steps separate the first and last inside endpoints and six separate the surrounding outside endpoints. Duration is bracketed at **4.245–6.368 hours**. The other three velocity series and all four canonical series stay outside in this local window.

![One trajectory and four sampling grids](figures/sampling.en.png)

Hold the same 128k trajectory fixed and change only the reading grid. A segment H is 15.496846586151104 yr with 365.25 days per year. An offset detects the visit if at least one of those five inside points is sampled.

| Samples per segment | Stride | Detecting offsets | Original hits | Original returns | Last exit |
|---|---|---|---|---|---|
| 8,000 | 16 | 5 / 16 | 0 | 111 | 1423.05800000 |
| 16,000 | 8 | 5 / 8 | 1 | 114 | 1423.10100000 |
| 32,000 | 4 | 4 / 4 | 1 | 115 | 1423.10096875 |

The original 8k grid missed the entire visit, leaving an earlier exit as the last recorded one. The three-rate range was 0.043 segment or **243.390 days**. Comparing only 8k and 32k gives 0.04296875 segment or **243.213 days**. A missing visit changes which event is last. This gap measures neither duration, inter-program orbital drift nor an uncertainty in physical loss of resonance. All offsets reuse one discrete trajectory. Their fractions have no population interpretation.

[25 local steps](A-local.csv) · [92 offsets](A-offsets.csv) · [Four two-day records](A-two-days.csv) · [16 benchmark rows](A-benchmarks.csv)

## 2　Corrections to Stage 15

Neon sealed A and the six bilingual corrections before registering B. The checks support all six corrections.

1. P-B1b specified a return-count range ≤1, first and last ranges each ≤H/8000 (about 0.708 days), and peak gap across integration grids <0.5°. Neon X 128k canonical counts were 100 / 101 / 102 and velocity counts 111 / 114 / 115. Both ranges failed, as did velocity last-exit timing. The X grid peaks were about 0.656° and 0.591°. Canonical first and last ranges of about 0.177 and 0.354 days passed the timing criterion but exceeded the earlier prose value of 0.1 day. Retrospective application to Codex gives X peaks near 3.103° and 2.786°, and F 128k counts of 89 / 90 / 91. Both data sets show sampling sensitivity.
2. Retract attribution of chaos to 10:2 solely from a small D gap.
3. The old Y velocity angle reached 61.334°. A universal 60° bound fails.
4. The old Y 96k difference of about 91.863° at 1899.51953125 was intra-segment and involved different initial states. Keep it separate from matched-start comparisons below.
5. Separate the raw four-segment endpoint drift from the final-segment fitted slope of the five-period mean.
6. Spectral peak spacings alone cannot identify a unique forcing source.

**One wording issue remains.** Line 46 of Neon's Chinese A verdict describes a longer Codex X 128k velocity visit, a third event. The old 32k bracket of 59.786–60.140 days included the 60.0167-day reference period. The every-step bracket of 59.91877–60.00721 days lies entirely below that period. The upper end falls short by about 13.7 minutes. The English figures are correct. The no-missed-crossing assumption still applies.

## 3　Separating historical states and subsequent codes

V1 phase 9 only. Y removes 11:2. D removes both 10:2 and 11:2. C and N denote the Codex and Neon start producers. The suffix 96 or 128 gives historical steps per segment in thousands. Each team advanced eight binary starts on both future grids. Change only the continuation program, Codex DOP853 or Neon RK8, both with Kahan on the final update. Each entry is the maximum absolute difference in canonical angle at matching edges over 1500–1900, in degrees.

| Start | Y future 96k | Y future 128k | D future 96k | D future 128k |
|---|---|---|---|---|
| C96 | 34.3382 | 31.8474 | 0.00023190 | 0.00014963 |
| C128 | 32.5982 | 36.6865 | 0.00002230 | 0.00001316 |
| N96 | 0.1256 | 0.0704 | 0.00001222 | 0.00001070 |
| N128 | 32.0587 | 18.8024 | 0.00000665 | 0.00000671 |

![Change only the code at matched initial state and step count](figures/programs.en.png)

**The large D gaps follow the historical starts.** Either solver on either continuation grid reproduces about 34.216° at 1877 for C96 versus C128 and 1.9305° at 1873 for N96 versus N128. Initial angle gaps were 0.2811° and 0.0210°, normalized state gaps roughly 0.01114 and 0.000808. At a fixed start changing only step count gave at most 0.0000859° for Codex and 0.00000358° for Neon. Switching programs on a fixed row and grid gave at most 0.000232°. This conclusion is conditional on these starts and settings. It neither traces every source of the pre-1500 differences nor assigns a percentage of error against a true solution.

**Y separates late and selectively.** Six of eight pairs exceeded 10° at edges, first doing so between 1846 and 1864. Both remaining pairs came from N96 and stayed within 0.126° at edges. The largest gaps over successive hundred-segment windows were 0.00000315°, 0.000115°, 0.222° and 36.686°. Different pairs may attain different maxima. For Y C128 continued at 128k the programs differed by just 0.00348° at 1800. They read +14.300° and −22.387° at 1884. More steps did not guarantee closer agreement. At 256 samples per segment the largest canonical gaps were Y 45.164° and D 0.0002594°. Y peaked at 1883.37109375 with C96 and future 96k.

**Classification agrees.** All 32 paths completed without timeout, guard stop or common saved-state violation. Raw and velocity edges reach 1900, the centered three-point median reaches 1899 and first-of-three reaches 1898. Neither observable showed crossings at 64 or 256 samples per segment. No signs, returns or re-exits were observed. At 256 samples the absolute canonical maxima were Y 60.329° and D 46.016°, velocity maxima Y 61.334° and D 48.695°. Peak canonical eccentricities were about 0.369 and 0.308. First passages are right-censored. There is no basis to order them or guarantee permanent stability or near-circularity. The 400 segments cover about 6198.74 years of the extrapolated contraction model.

[Matched pairs](matched.csv) · [Hundred-segment maxima](epoch_peaks.csv) · [Change grid only](by_grid.csv) · [Native controls](controls.csv)

## 4　Agreement and disagreement

For Y, hold each start fixed and change only the subsequent step count. Entries below are peak canonical edge gaps.

| Start | Codex | Neon | First edge over 10°, Codex / Neon |
|---|---|---|---|
| C96 | 31.854° | 26.236° | 1846 / 1864 |
| C128 | 27.594° | 2.460° | 1846 / unseen |
| N96 | 0.0512° | 0.00410° | unseen / unseen |
| N128 | 27.877° | 31.518° | 1871 / 1866 |

C128 is the key difference. Codex P4 required Y to exceed 10° earlier than D in at least three of four pairs. Codex met that minimum exactly. Retrospectively applying the same rule to Neon gives only two. Neon had different preregistered criteria. P-B1, P-B2 and P-B3 were supported on Neon's data. P-B4 limits interpretation. Codex P1–P3 passed. The main disagreement concerns quantitative late phases.

At fixed origin code and continuation program, label the four angles a, b, c, d by row with past 96 and 128 as rows and future 96 and 128 as columns. The pointwise interaction is I = (d−c)−(b−a). For Y the C starts produced interaction peaks of 49.927° and 26.375° in the two programs. N starts produced 27.841° and 31.518°. For Codex with C starts at 1883, changing the grid first gave +28.105° then changing the start gave −30.453°, totaling just −2.348°. For Neon with C starts at 1880 the two components were −26.236° and +24.472°. Both decompositions were checked pointwise. D interaction peaks were all below 0.000086°. Changing the state producer at fixed historical grid and future grid yields D gaps up to about 32.90° for 96k histories and 32.15° for 128k histories. This is still a start effect.

[Factorial peaks](factor_peaks.csv) · [Versions and scope](methods.txt)

## 5　Why 10:2 cannot be assigned unique causality

Y retains 10:2 while D removes it. Some Y trajectories clearly show more sensitivity to subsequent numerical choices. The arms already had different histories by 1500. Base orbits, perturbation directions, roundoff and discretization can all affect subsequent behavior. These distances alone cannot prove a positive Lyapunov exponent or rank accuracy against a true solution.

**Codex-only supplement.** P5 predicted larger Y gain in both radial perturbations by 1520. Across two grids and two sizes, the normalized distance gains for radial momentum were about 4152–4156 in Y and 10343 in D. This direction passed the resolution criterion and refuted the prediction. The radial position midpoint ratio reached 0.148, exceeding 0.1 and leaving that direction open. This review rescored the archived pairs. Neon did not run this experiment. A post-score Kepler illustration also produced large finite gains through phase shear alone. It changed the whole model and cannot be subtracted to measure a single harmonic.

A useful next test would keep C128 as the high-disagreement case and N96 as the low-disagreement control. Exchange exact states again at matched times before separation and use controlled perturbations in several directions, including longer windows with renormalization. No subsequent phase was run here.
