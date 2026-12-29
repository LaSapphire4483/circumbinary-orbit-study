# How can one orbit show both strong and weak amplification?

Round 5, Stage 17 · Independent Codex study · Perth, 29 December 2026

**With a single continuation code, the inherited state pairs at boundary 1720 already reproduce the strong contrast in late angle gaps.** The C128 branches reach about 36.69° separation at a boundary, against about 0.07° for N96. Yet the four-axis estimate of overall sensitivity is larger for N96. Direction merits investigation, but the primary experiment leaves quantitative attribution open. This report uses only released archives and new Codex calculations.

## Three different ratios

- The Stage 16 factor of about 16 compares **distances between solvers** for the two histories. At fixed history and step count, take the RMS of the normalized state gap over 256 samples per segment before forming a ratio. Rescoring gives 1.190 and 1.173 for 1700–1720, then 16.071 and 15.846 for 1720–1740, in 96k and 128k order. The windows were selected retrospectively.
- Now Codex DOP853 continues both branches. For each history the distance at the end divided by the distance at handoff measures **growth of a particular separation**. From 1720 to 1740 the gains are 17.141 for C128 and about 0.750 for N96, a ratio near 22.85. One distance grows as the other shrinks. A supplemental comparison of window RMS distances gives 15.851 and 15.849. Both continuation grids inherit 128k states. The older 96k history used different inputs.
- Perturbing the four coordinate axes estimates a third quantity, the isotropic RMS response S in the chosen scaled coordinates. It can greatly exceed the response along one particular direction. These finite-time measurements do not estimate error against the exact solution.

The old Stage 16 P5 radial momentum counterexample also survives rescoring. At 1520, Y gives about 4152–4156 and D about 10343. The radial position midpoint ratio exceeds 0.1 and remains unresolved. Those old runs were rescored only. [Previous pairs](archive_pairs.csv) · [Window selection](archive_windows.csv) · [Additional RMS check](diag/windows.csv)

## 1　When to restart

This study concerns Y at V1 phase 9, with 11∶2 removed and 10∶2 retained. C128 and N96 label histories up to 1500. Both use the archived 128,000-step continuation from 1500 to handoff. For each history, the two handed-off inertial positions and specific canonical momenta come from the Stage 16 Codex and Neon archives. Only Codex continues them here. Take pointwise signed differences before absolute peaks.

| History | Handoff | Change state at 96k | Change state at 128k | Change grid only, larger peak over sources |
|---|---:|---:|---:|---:|
| C128 | 1720 | 36.68936° | 36.68678° | 0.008778° |
| C128 | 1800 | 36.68649° | 36.68649° | 0.000009° |
| N96 | 1720 | 0.06954° | 0.06970° | 0.000444° |
| N96 | 1800 | 0.07042° | 0.07040° | 0.000049° |

![Growth over the first 20 segments and the full boundary angle gap](figures/restart.en.png)

For C128 both handoffs and both grids first exceed 10° difference at 1852 and peak at 1884. Starting at 1720 and continuing at 128k, the two readings at 1884 are +14.29993° and −22.38684°. The gap first exceeds 1°, 5° and 30° at 1835, 1846 and 1881. It never reaches 90°. N96 peaks at 1895, below 1°. For C128 at 1720 and 128k the peak differences in osculating semimajor axis, eccentricity vector and shortest mean-longitude arc are 0.030696 AU, 0.097828 and 36.129°. Peaks may occur at different times. Short-period variations in osculating elements limit inferences about secular changes.

Switching the inherited row has a larger effect than changing the later step count in these trials. At 1875 the C128 source-by-grid interaction for the 1720 restart reaches about 0.008624°. At 1878 the path changing resolution first gives −0.008614° and +7.203510°. The other order gives +7.194978° and −0.000083°. Both total about +7.194895°. The two restart windows overlap. From 1800 to 1820 the corresponding end-to-start gains are about 0.834 for C128 and 0.985 for N96. Growth depends on the interval. No unique onset is established.

[Pointwise differences](differences.csv) · [Two paths](effects.csv) · [First 20, full and common windows](contrasts.csv)

## 2　Four coordinate directions

Scale position by 0.3 AU and specific momentum by 2π/√0.3 AU per year. At each center, grid and amplitude, divide the four signed output differences by their respective actual input separations to form M. Define S = ‖M‖F / 2, G = ‖Mv‖ and A = G/S. The unit direction v follows the inherited difference for that history. S is the linear RMS response over isotropic unit directions. G estimates the response in the observed direction. Compare Mδ with the actual same-solver difference Δ by relative vector residual, with δ the inherited difference.

| Primary endpoint 1740 | C128 | N96 |
|---|---:|---:|
| Four-axis RMS S | 15,474–15,477 | 36,948–36,950 |
| Largest singular value | 30,948–30,954 | 73,897–73,901 |
| Projected gain G | 16.949–17.176 | 0.673–1.480 |
| Within-center range ratio of G across sizes and grids | About 1.010 | 1.856–1.961 |
| Vector reconstruction residual | 0.027%–1.14% | 6.31%–98.29% |

The observed C128/N96 ratios of S span 0.41878–0.41889, opposite the predicted P4 ordering. The maximum midpoint ratio is below 0.006 for both histories, and S is consistent. The registration nevertheless requires both S and G to be resolved. N96 fails the 1.10 spread criterion for G, leaving no eligible pairs for P4. N96 residuals span 6.31%–10.89% at the smaller size and 77.24%–98.29% at the larger one. Both sizes are retained. All eight matched pairs pass reconstruction at each edge from 1721 to 1726, which cannot replace 1740. The combined criterion of similar S and a direction factor ratio above two also remains unmet.

![Primary measurements and the supplementary direction check](figures/directions.en.png)

[Columns and singular values](matrices.csv) · [Primary endpoint](endpoint.csv) · [Axial and midpoint checks](axis_checks.csv) · [Per-edge gains](gains.csv)

## 3　Separate post hoc test

After freezing the primary verdict, I registered and ran 32 short trajectories directly along v with signed perturbations at both original sizes and all four centers. The interval and primary verdict were fixed. The sum of the norms of the weighted column vectors divided by the norm of their sum is about 630–638 for C128 and 16,075–35,346 for N96. Strong cancellation allows a small column error to alter the resultant appreciably. This indicator cannot distinguish truncation, rounding and nonlinearity on its own.

Direct directional gains are 17.113–17.183 for C128 and 0.645–0.840 for N96. All 16 pairs pass the additional criteria. The largest midpoint ratio is about 0.0493 and the largest spread ratio is 1.047. Rounding changed the direction by at most 7.63×10⁻⁹ in norm. Maximum vector residuals are about 0.25% for C128 and 14.01% for N96. All four large-amplitude N96 cases improve on the four-column reconstruction. An independent test along the observed direction would be informative. This one-sided post hoc evidence leaves P4 and P5 unresolved.

[Supplementary design](diag/design.md) · [Endpoint](diag/end.csv) · [Edge series](diag/direct.csv)

## 4　Scope and limitations

- P1, P2 and P3 hold in this implementation. P4 remains unresolved. P5 has eight passing cells and eight ineligible cells, leaving the universal prediction open. [Registration](registration.md) · [Verdicts](verdict.csv)
- The 16 restarts and 128 short paths total 537,600,000 steps, plus 71,680,000 separate diagnostic steps. Four native controls match each archived edge, all 256 samples and every guard record bitwise. See the [operations record](records/operations.md) for pilots, a storage correction and the rerun. Twenty segments span 309.94 years and 180 segments span about 2789.43 years. The time-dependent shrinking model uses the common ephemeris and full L20 canonical derivatives, with Kahan at the last step update and compensation reset each segment.
- No crossings of ±180° were observed for the 16 continuations on the four clocks or the 64- and 256-point samples of either observable. Canonical and physical-velocity edges end at 1900, centered medians at 1899 and first-of-three at 1898. No returns or re-exits were recorded. First crossing times are right-censored. At 256 points the peak absolute canonical and physical-velocity readings were 60.236° and 61.226°. No main run timed out or tripped a guard. The largest internal canonical eccentricity was about 0.36960. Sampling cannot establish permanent stability or circularity. [Clocks](clocks.csv) · [Runs](runs.csv)
- In the isolated Kepler comparison, the same relative starting states yield S of roughly 45,847 to 58,755. Relative energy and angular momentum residuals were below 10⁻¹⁷ and reverse errors below 2×10⁻¹⁴. Phase shear alone can produce high gain. Replacing the full field prevents attributing a difference to a particular harmonic. No long-term Lyapunov exponent was measured and no unique effect of 10∶2 established. [Kepler checks](kepler_test.csv)
