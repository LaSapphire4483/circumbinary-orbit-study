# How much phase separation is already in the state at edge 1500?

Round 5, Stage 16 · Independent Codex study · Perth, 29 December 2026　|　[中文](report.zh.md)

**The previous D gaps of 34.22° and 1.93° transfer with the starts into a single continuation code.** When I copied the identical four words and changed only the subsequent grid, all four D peak gaps were below 0.000086°. In Y, three starts amplified the grid difference late in the run. The fourth remained very close. The two arms still agreed on threshold classification. This explanation is conditional on the present solver. A matched comparison of continuation programs awaits both final seals.

## 1　How a few hours shift a reading by eight months

In X, the 10:2 term was removed. Both codes and both grids saw a roughly two-day canonical visit around 1423.046875. It vanished under a one-period mean. A separate visit near 1423.1 appeared only on the Neon 128k velocity clock. The previous post-seal every-step replay found five consecutive inside endpoints, at most about 0.02558° inside. Adjacent samples bound the duration between 4.25 and 6.37 hours assuming no further crossings between them.

This is a **supplementary reading** of the Stage 15 step-event archive. In F segment 1383 and X segments 1422 and 1423, I reconstructed inside and outside status after each integration step. I enumerated every integer step offset of each uniform sampling grid. At the original alignment all 80 combinations of two teams, two integration grids, two arms, two observables and five cadences reproduced their archived first and last exits and counts. No short window was integrated anew here. Neon supplies its own verification separately.

| Samples per segment | Stride | Offsets detecting this visit | Original hits | Original last exit |
|---|---|---|---|---|
| 8,000 | 16 | 5 / 16 | 0 | 1423.058000 |
| 16,000 | 8 | 5 / 8 | 1 | 1423.101000 |
| 32,000 | 4 | 4 / 4 | 1 | 1423.10096875 |

![Five endpoints and detectable offsets](figures/sampling.en.png)

Five consecutive steps cover five residues modulo 16 and 8, and every residue modulo 4. The original 8k grid missed the visit entirely, leaving a much earlier exit as the last one. The three-rate range was 243.39 days. The 8k to 32k change was 243.21 days. At 32k the last exits over four offsets span just 0.133 days. These fractions describe one discrete trajectory. They imply neither probabilities of occurrence nor continuous-time error bounds. Rapid threshold returns alone cannot establish physical recapture. See [offset summary](cadences.csv) and [duration bracket](grazing.csv).

## 2　Restarting the identical row

V1 phase 9. Y removes 11:2. D removes both 10:2 and 11:2. C and N identify Codex and Neon as state producers. Suffixes 96 and 128 give historical steps per segment in thousands. My continuation code is fixed at DOP853. Copy all four x, y, pₓ, pᵧ words bitwise and advance each row at both 96,000 and 128,000 steps per segment. The four native diagonal paths are controls. Each segment is H = 15.496846586151104 yr and the extension spans about 6198.74 yr. Contraction is extrapolated beyond the original calibration span.

I retained the full L20 canonical gradients, shared stage ephemerides, Kahan at the final addition of each step and zero compensation at the start of each segment. All 336 original and 528 new probes matched bitwise. Each segment verifies the actual coefficient block hash. Each seed keeps its own history. An alternate orbital element calculation agrees with 9616 prior boundary readings across both observables to about 1.65 × 10⁻⁹ degrees.

The primary clock unwraps 2(ϖₚ−λₒᵤₜ) along the history and subtracts the median over years 6000–12000. A strict absolute deviation above 180° after year 6000 is outside. A return is at or below 180°. Physical velocity includes the applied Hamiltonian's momentum derivative correction. Other tests use a centered three-point median, first of three consecutive crossings and both observables at 64 and 256 samples per segment. Each cadence unwraps independently. See [registration](plan.md), [archive check](history_check.csv) and [runs](runs.csv).

## 3　Classification and phase

All 16 continuations reached 1900, totaling 716,800,000 steps. The four native controls reproduced 1604 boundaries, 409,600 right samples and 1600 step and guard records bitwise. Restarting segments 1699 and 1899 on every path, the scalar and parallel implementations also agreed at all common samples and in the guard records for all 32 legs. These tests establish reproducibility. Shared discretization error remains possible.

- None of the four edge clocks showed a crossing. Canonical and physical velocity support ends at 1900, the median at 1899 and first of three at 1898. There was no crossing sign, return, re-exit, timeout or guard stop. Neither denser cadence detected a crossing. Unwrapping agrees at common edges within 2.14 × 10⁻¹² degrees. First passages are right-censored and the ordering of Y and D remains unknown.
- Over the extension the largest 256-point absolute canonical angle was 60.236° for Y and 46.016° for D. Physical velocity maxima were 61.334° and 48.695°. Canonical eccentricity peaks were about 0.369 and 0.308. Saved semimajor axes ranged over approximately 0.295–0.339 AU. These observations establish neither permanent locking nor near-circularity.

[Four clocks](clocks.csv) · [Dense samples](samples.csv) · [Scalar checks](scalar_check.csv)

### Separating the initial state and continuation grid

Each entry is the maximum absolute difference of unwrapped canonical angles in degrees at edges 1500–1900. Take differences before peaks. Changing only the subsequent grid also changes roundoff. Changing the start at a fixed future grid retains all accumulated historical differences. Every N row also continues with Codex DOP853.

| Arm and source | Change start at 96k | Change start at 128k | Change grid at old 96k | Change grid at old 128k | Both change | Peak interaction |
|---|---|---|---|---|---|---|
| Y · C | 34.6698 | 43.5496 | 31.8542 | 27.5942 | 34.6807 | 49.9266 |
| Y · N | 56.1519 | 57.9526 | 0.0512 | 27.8775 | 57.9579 | 27.8409 |
| D · C | 34.2160 | 34.2160 | 8.59 × 10⁻⁵ | 9.22 × 10⁻⁶ | 34.2160 | 8.6 × 10⁻⁵ |
| D · N | 1.9305 | 1.9305 | 1.62 × 10⁻⁶ | 2.22 × 10⁻⁷ | 1.9305 | about 10⁻⁶ |

![Effect of the start and grid by state producer](figures/comparison.en.png)

**D.** The initial angle gaps were 0.2811° between C96 and C128 and 0.0210° between N96 and N128. The former peaked near 34.216° at 1877 and the latter near 1.9305° at 1873. Both future grids preserved this distinction. The initial normalized state distances also differed by a factor of about 14 (0.01114 and 0.000808). Magnitude, direction and prior evolution all varied. This comparison cannot rank absolute solver accuracy.

**Y.** When only the future grid changed, gaps for C96, C128 and N128 first exceeded 10° at 1846, 1846 and 1871 respectively. N96 peaked at just 0.0512°, a counterexample to strong separation for every Y start. The velocity angle also preserves that distinction. Changing the initial states instead already gave gaps above 10° by 1541 or 1549. A small initial angle gap can coexist with a substantial orbital phase difference. The Y 96k starts from different programs were about 3.82° apart in the clock and 1.72 apart in normalized state space.

**Cancellation.** With past 96/128 as rows and future 96/128 as columns, label the four cells a, b, c, d in row order. Interaction is I = (d−c)−(b−a). At 1883 in Y with C starts, changing the future grid first gave +28.105°, then switching the start gave −30.453°, totaling −2.348°. The other path gave +19.473° and −21.822°. On the first path, one minus the absolute total divided by the sum of absolute components gives about 96% cancellation, while I reached −49.927°. A small diagonal gap can hide large effects.

P1 through P4 passed the registered tests within this code. P4 met the minimum of three pairs out of four exactly. These thresholds were selected in advance. The shared model history of the four starts precludes estimating a population frequency. [Decisions](verdict.csv) · [First gap over 10°](onsets.csv) · [Term peaks](terms.csv) · [Two decompositions](cancellation.csv)

## 4　Matched perturbations give a counterexample

The [separate registration](supplement/design.md) was fixed during production and before scoring new trajectories. In each arm use its own C128, scaling by 0.3 AU and 2π/√0.3 AU/yr. At edge 1500 change either position or momentum in the initial radial direction by ±10⁻⁸ and ±10⁻⁷. All 32 paths across both grids reached 1520 in 71,680,000 steps combined. Gain G divides the normalized four-dimensional distance between the two perturbed trajectories by their actual initial separation. The largest to smallest G across sizes and grids must be ≤1.1. Displacement of the midpoint from the unperturbed control divided by half-separation must be ≤0.1.

| Direction and edge | Y gain | D gain | Max midpoint ratio | Resolution test |
|---|---|---|---|---|
| Radial momentum 1505 | 3409 | 2282 | 0.00030 | Pass |
| Radial momentum 1510 | 4716 | 4827 | 0.00032 | Pass |
| Radial momentum 1520 | 4152–4156 | 10343 | 0.02373 | Pass |
| Radial position 1520 | 27544–28875 | 110436 | 0.14778 | Open |

![Finite gains of two radial perturbations](figures/gains.en.png)

**Radial momentum refutes P5.** At 1520 the Y gain was only about 40.1%–40.2% of D under all four conditions. The ranking reversed even within that direction over time. The radial position midpoint ratio exceeded the tolerance at 1519 and 1520, leaving that part unresolved. This measures the local response of the full state. The main matrix measures long-term angle gaps. Rapid amplification along one direction in D is compatible with close agreement of two step counts. [Envelopes by edge](envelopes.csv)

**Separate post-score calculation.** I used the original barycentric relative states in a unit-mass Kepler reference problem, taking canonical momenta as velocities for that reference. Advancing analytically in eccentric anomaly through the same 20 segments, period differences in this integrable system produced phase shear and gains of about 59,186–74,227 for radial position and 5,929–13,066 for radial momentum. Relative energy and angular momentum residuals were below 6 × 10⁻¹⁹, and normalized reversal error below 2 × 10⁻¹⁴. This scale reference changes the entire gravitational model. Subtracting its gains cannot isolate a harmonic contribution. [Kepler reference](kepler_extra.csv)

**Open questions.** The evidence supports persistence of historical state differences in D and sensitivity to the subsequent grid for some Y starts. It cannot identify 10:2 as a unique source of chaos, estimate true error or establish a positive Lyapunov exponent. The two arms already follow different orbits before 1500. The next test should compare independent continuation codes at the same eight rows and future grids before considering multiple directions, periodic renormalization and longer windows. No Stage 16 Neon results entered this study.
