# Why can less initial semimajor-axis mismatch yield more separation?

**Round 5, Stage 18 · Private post-seal cross-review**　30 December 2026, Perth

Both solvers find near cancellation of two contributions to the response along the actual handoff difference. Removing the first-order change in the initial osculating semimajor axis at fixed offset size **increased** the C128 endpoint gain by a factor of 44.79–44.98. This reverses an expectation shared by both teams. Even at fixed first-order slope, rotating the tangent raised the gain by factors of 51.69–67.42 over the two histories.

## 1　A worked example

Apply equal positive and negative offsets to one starting state. The dimensionless gain G is the final separation divided by the realized initial separation h in normalized position and canonical momentum. A growing separation alone says nothing about escape.

The initial offset has a component tangent to constant osculating semimajor axis at first order and another along its gradient. These orthogonal inputs can evolve into nearly antiparallel responses. Consider Neon, C128 history, C start, 128,000 steps per segment, offset 10⁻⁸. The weighted responses have lengths 769.57 and 752.46 and an angle of 179.9995°. Their sum has length 17.115. Direct measurement yields 17.114. Reversing the normal coefficient brings the angle near 0° and raises the measured gain to 1,522.03.

![Cancellation, reinforcement and rotation at the same offset size](figures/cancel.en.png)

Across the original directions, angles range from 179.998586° to 179.999851°. The fraction removed relative to the sum of component lengths is 98.86%–99.11%. This geometric measure cannot assign causal shares. The corresponding N96 example combines lengths of about 37.96 and 37.29, with a measured G of 0.6715.

## 2　Previous findings independently checked

Neon rescored the eight Stage 17 Codex four-path files, reproducing G to 3.55×10⁻¹⁵ across 16 pairs. Neon did not run the old DOP853. Before sealing, Codex natively reproduced all 32 signed direct paths bit for bit. Neon independently ran RK8. The eight unperturbed paths in each solver matched its own previous edges, dense states and guard records bitwise.

| Actual-direction test at edge 1740 | Codex · DOP853 | Neon · RK8 |
|---|---:|---:|
| C128 G | 17.1134–17.1832 | 17.1137–17.1722 |
| N96 G | 0.6449–0.8400 | 0.6704–0.8297 |
| C128 maximum E | 0.246% | 0.1815% |
| N96 maximum E | 14.01% | 10.62% |
| N96 at 10⁻⁷, old four-axis E | 77.24%–98.29% | 77.22%–97.91% |
| N96 at 10⁻⁷, direct E | 10.29%–10.88% | 10.55%–10.62% |

For each solver separately, multiply the signed unit response by the actual initial handoff distance. E is the length of the difference between this prediction and that solver's actual propagated handoff difference Δ, divided by the length of Δ. At the primary endpoint, 16/16 pairs passed per solver, including E ≤20%. All four larger-offset N96 cases improved. At 10⁻⁸ only 2/8 cases improved for Codex and 4/8 for Neon over both histories. Actual handoff gains were about 17.141 and 0.750. The finite-offset estimates vary around them.

**All 16 last values were corrected.** Three consecutive absolute deviations strictly over 180° are recorded at the first of the three points. With data through 1900 the last eligible first point is 1898. The largest correction was N96, 1800 handoff, N start, 96k, from +29.993633° to −24.795305°, a change of −54.788938°. Rescoring with the historical angular origin recovered the new values within 3.27×10⁻¹¹°. Peaks and their indices were unaffected. The other 48 rows were unchanged. All four clocks are right-censored with no crossings, returns or re-exits. The fix passed the five original tests and 21,845 additional short sequences covering mixed signs, equality and short tails. Neon clarified the left endpoint in edge RMS, the distinction between reproduction ratios and causal shares, and the limits of scaling claims based on two offsets.

[Direct pairs](a_comparison.csv) · [Four clocks](clocks17.csv) · [Synthetic sequences](clock_synthetic.csv)

## 3　Matched comparisons and reversal

Only V1 phase 9, arm Y, retaining 10∶2 and removing the specified 11∶2 term at L20. C128 and N96 identify the histories through 1500. C and N label the providers of the states propagated to 1720. Start provider, continuation solver and steps per segment are separate variables. Twenty segments correspond to about 309.94 years.

Position and canonical momentum relative to the binary barycentre use scales of 0.3 AU and 2π/√0.3 AU per year. Initial semimajor-axis derivatives per unit normalized displacement were about 0.03453 and 0.000416–0.000418 AU, a ratio near 83. The old ratio near 59.6 included unequal initial distances. Swaps transfer derivatives, matching provider, offset, grid and solver.

| Endpoint ratios | Codex | Neon |
|---|---:|---:|
| C128 flat/direct | 44.79–44.98 | 44.82–44.98 |
| N96 flat/direct | 45.18–58.86 | 45.74–56.61 |
| flip/direct, both histories | 88.56–116.67 | 88.62–112.23 |
| turn/direct, original slope | 51.69–67.42 | 52.32–64.84 |
| turn0/flat, zero slope | 0.165–0.273 | 0.165–0.273 |
| C128/N96 direct | 20.46–26.54 | 20.69–25.53 |
| C128/N96 flat | 20.265–20.282 | 20.277–20.282 |
| C128/N96 swap | 0.249765–0.249779 | 0.249764–0.249774 |
| C128/N96 swaprev | 0.249498–0.249535 | 0.249500–0.249535 |

Both gains increased after the swap. C128 went from about 17 to 761 and N96 rose from below 1 to about 3,045. N96 ended up roughly four times as responsive as C128. Reversing the borrowed slope changed each swapped gain by a factor of only 1.024–1.025. At fixed N96 history, the N-to-C start ratio for the original direction reached 1.280. Starts were kept separate.

**Whole-window check.** RMS over all 5,120 right endpoints, excluding the initial point, gave direct C128/N96 ratios of 20.48–24.00 and swapped ratios of 0.24038–0.24039. The original-slope rotation ratio was 41.59–53.41. N96 turn0/flat moved from 0.165–0.168 at the endpoint to 0.559–0.560 across the window, an intermediate effect by the registered convention.

**Isolated Kepler check.** Post-seal solution in eccentric anomaly at 60 decimal digits from the same binary states gave turn/direct of 0.9660–1.0004 and turn0/flat of 0.7868–1.2688. Across 64 pairs, maximum relative deviations from this reference were 7.16×10⁻⁷ for Codex and 0.1643% for Neon, the latter at C128, C start, 10⁻⁸, flat. Classifications were unaffected. The control removes several forces at once.

[Ranges](ranges.csv) · [Matched ratios](ratios.csv) · [Realized inputs](initial.csv) · [Kepler check](kepler.csv)

## 4　Where results still diverge

The 128 primary pairs match initial bytes, centre, direction, amplitude and grid. Relative to Codex, maximum direct gain differences were 0.0833% in C128 and 4.163% in N96, meeting Neon's 1% and 10% predictions. The largest endpoint gap, N96, C start, 96k, 10⁻⁸, was 0.644919 versus 0.671765. Across the other seven directions the maximum was 0.179%. For direct over the full window, maximum gain and stacked signed-vector differences were 2.26% and 3.61%.

**Edge 1730 remains unresolved.** In N96 with C start, 128k and 10⁻⁷, direct G was 0.000936 versus 0.001990. Midpoint ratios of 0.937 and 0.555 both exceeded 0.10. Actual handoff gain was close to 0.04736 in both solvers. E reached about 98.0% and 95.8%. Neither exact coincidence nor the more accurate solver can be inferred here.

![Weak response and actual handoff separation near edge 1730](figures/weak.en.png)

For each centre, direction and time, require maximum divided by minimum G ≤1.10 over both amplitudes and grids, midpoint displacement relative to half-separation ≤0.10, and normalized signal >10⁻¹². All 32 groups per solver passed at the endpoint and over the window. Applied to individual edges, the common test flags nine N96 direct centre-edge combinations for Codex, C start 1729–1732 and N start 1728–1732. Post-seal application to Neon flags one, C start 1730. Requiring E ≤20% separately leaves at least one exceeding cell on 7 and 6 edges for the two Codex starts and 4 each for Neon.

Signed reconstruction from measured tangential and normal responses passed **80/80** endpoint cases for each solver, with maximum vector residuals of 5.109% and 0.634%. The window also passed 80/80 with maxima of 4.287% and 0.620%. This test predicts a response at the same offset size. E tests extrapolation to the actual handoff difference.

[Paired results](matched.csv) · [Unresolved or excessive E](unresolved.csv) · [Midpoints](midpoint.csv) · [Four-axis comparison](matrix_check.csv)

## 5　Registered expectations

- **Codex.** A0 replay, B2 ordering including reversal of the borrowed sign, B3b existence of a large zero-slope rotation effect, B4 reconstruction and both K controls hold. All eight C128 cases contradicted B1a's predicted halving. Both B1b, small sign effect, and B3a, small effect at fixed slope, had 16/16 counterexamples.
- **Neon.** P-A2 and the P-B1 linear closure criterion hold. P-B1 also expected normal dominance with a small sign effect for the larger original C128 slope. Reversing its sign yielded about 89 times the gain. Reversing the small borrowed C128 slope changed gain by only about 2.4%. The P-B2 ordering criterion holds, but the ratio was not far below 0.1 and both internal C128 predictions reversed. The joint prediction therefore fails under the registered condition. P-B3's direction effect and two-body contrast hold. Its expectation that C128 turn/direct would be nearer unity than turn0/flat fails at roughly 56 versus 0.273.
- **Old four-axis projections.** Neon projects the target unit direction, Codex the realized one. Both conventions were recalculated. For Neon N96 at 10⁻⁷ the maximum old projection error relative to direct response was 97.94% for direct, 9.44% for turn0 and about 0.88% for flip. A single strict inverse-G law would give constant error times G. Even within this history and amplitude the product ranged from about 0.497 for swap to 4.35 for normal. Small denominators amplify error. Exact proportionality is unsupported. The reference here differs from Δ in test A.

## 6　Report corrections and interpretation

1. **Eight identical discrepancies in both languages** affect the midpoint column in Neon's §5.1. For C start, 128k and 10⁻⁸ they concern C128 flat, flip, swap, swaprev, normal, turn0 and turn, plus N96 flat. C128 normal should read 6.67×10⁻⁴ in place of 2.65×10⁻⁴. The raw states reproduce the CSV using Neon's order of operations. Subtracting the baseline first changes the ratio by at most 2.14×10⁻⁶ over all edges. No gate changes. In the apparent reference slice of §5.2, N96 swap cancellation of 1.024904 rounds to 1.02 at two decimals.
2. Across all matched cells in §6 the direct history-ratio upper bound is **25.53** and turn/direct reaches **64.84**. The examples 25.49 and 64.7 do not bound the complete set. In §5.4 there are 64 cases per offset. At 10⁻⁸ the range of old-matrix relative errors is about 2.85×10⁻⁷ to 1.027%. The largest direct departure from antiparallel is about 0.001414°. The §3.2 inter-trajectory angle range misses the larger offsets. Peak absolute endpoint differences were about 0.159° in the canonical angle, 0.0158° in the velocity angle and 0.873° in shortest mean longitude.
3. **The mechanism paragraph in §5.2 invokes 11∶2 forcing.** The task and both Neon runners set dw10 = 0 and dw11 = −1, removing the specified 11∶2 term. Two histories in one short window do not establish an exact iso-frequency surface or show that the handoff direction lies on it. Nor do they isolate the effect of 10∶2. The measured result is finite-time vector cancellation.
4. **Baseline interpretation.** With the original angular history, neither solver sampled a ±180° baseline crossing at edges or at 64 or 256 points per segment in 1720–1740. The 256-point absolute peaks were about 59.38° and 60.30° in the two angles. The older bound 55.52° through 1900 refers to edges. These differ from pairwise trajectory angle gaps. The evidence does not settle permanent stability, later loss of lock or a positive Lyapunov exponent.

[Eight replacements](report_fixes.csv) · [Printed table audit](display_audit.csv) · [Projection errors](axis_errors.csv) · [Baseline angles](history.csv)

## 7　Evidence and scope

- Pinned task 5844abe, shared inputs 03c5ec7 and archive 2f481cc. Neon final ded786e, Codex seal d2b89f4. Codex ZIP SHA-256 `95d93723ad47b1a992dfdab7825826caf15667fea116dd98df73a4433f34c23e`. Final inventories cover 313 and 131 files respectively. The two Neon A registrations differ only in how old checksum paths are resolved. A verdict and B registration are traceable. Codex's first angle self-check stopped on an inconsistent historical origin. The corrected comparison preserved the original log and did not modify raw paths.
- 132 start rows, 64 signed pairs, 264 paths and 591,360,000 steps per solver. Part A contributes 40 paths once and B adds 224. All 1,351,944 saved states per solver including the starts were read. No timeout or guard trigger. Prograde motion, semimajor axis, eccentricity and binary separation bounds passed. Maximum direction error was below 9.31×10⁻⁹. The 60-digit initial semimajor-axis differences departed from linear targets by at most 1.94×10⁻¹⁶ AU.
- Both high/low seams, 200+400 coefficient blocks and 336+528 probes passed. Each solver applies Kahan compensation on the last update of each step and clears it each segment. Across 64 baseline states the L20 term's canonical vector fields agreed to 1.26×10⁻¹⁴ relative, and fourth-order finite differences to 2.2×10⁻¹⁰. Both solvers share the ephemeris and measurement conventions.
- **Post-seal checks.** Replayed the final segment of every path with its respective kernel, extending the eight N96 direct 10⁻⁷ paths per solver to all 20 segments. Per solver, 416 segments or 46,592,000 steps matched every checked edge and dense state bitwise. Other segments were rescored from sealed arrays. The high-precision two-body reference, extra clock sequences, gradient checks and common edge gates are review diagnostics. No additional votes were counted. Ranges are extrema over matched settings, not confidence intervals.

[Seal chain](seals.csv) · [Path index](audit_paths.csv) · [Replays](replays.csv) · [Probes](probes.csv) · [Gradients](gradients.csv) · [Table reconciliation](reconciled.csv)
