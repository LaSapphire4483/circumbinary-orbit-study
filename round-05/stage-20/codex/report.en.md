# Why is there a deeper trough after equal length?

**Round 5, Stage 20 · Independent Codex report**　30 December 2026, Perth. V1 phase 9, boundaries 1720 to 1740, about 310 years. No Stage 20 material from Neon was read before this seal. These results are unilateral. Neon handles independent replication and corrections in part A.

**The N start of history N96 has two distinct troughs.** In model Y, which retains the specified 10∶2 term, the first trough follows equal length by about 0.15 day. The gain then rises to 3.19 times that minimum before dropping to a deeper trough. The interval between troughs accounts for most of the approximately 41-day offset. Changing the strength of the 10∶2 term affects the length ratio differently in two numerical histories.

## 1　Locating the two troughs

C128 and N96 label the histories up to 1500. For each, C and N identify starts produced by Codex and Neon from 1500 to 1720 in the earlier work. Both teams use those public inputs. The approximately 11.1 years between the providers' sampled minimum dates is a separate comparison.

Resolve the handoff direction along t, tangent to the instantaneous osculating semimajor-axis level set to first order, and n, along its gradient. Let the weighted responses be A and B. Write d=‖A‖−‖B‖, L=d² and Q=‖A‖‖B‖‖Â+B̂‖². L measures length mismatch and Q the cost of departure from opposition. The identity ‖A+B‖²=L+Q is exact. Locate minima with G=‖D‖ for a separate column D initialized in the original direction. The two numerical evaluations differ measurably near cancellation.

| N96 · N sampling | Bracket to minimum, days | Including neighbours, days |
|---|---:|---:|
| Earlier 6400 per segment | 40.68–41.57 | 39.80–42.45 |
| 32000 per segment, both grids | 41.390–41.567 | 41.214–41.744 |
| Native 96k | 41.390–41.449 | 41.331–41.508 |
| Native 128k | 41.390–41.435 | 41.346–41.479 |

The common grid includes both endpoints of [1729,1731]. Native output covers two prespecified subwindows, extended to the entire interval in a post hoc check. Ranges reflect sampling. The exact continuous extremum and equality time are unknown. For the C start, the common-grid minimum is 1729.9819375 with a bracket starting at that sample. On both native meshes the absolute lag is under 0.06 day, with no separated nearby trough.

![Start N. Direct gain above and square roots of the two terms below.](figures/lag.en.png)

The N start has a 128k equality bracket of [1729.258015625,1729.2580234375]. The ordering below concerns the illustrated pair among many local extrema.

| Feature | Segment time | G × 1000 | L × 10⁸ | Q × 10⁸ |
|---|---:|---:|---:|---:|
| Nearest trough | 1729.258046875 | 0.38738 | 0.0085 | 14.998 |
| Lowest intervening Q | 1729.261273438 | 1.223 | 147.92 | 1.482 |
| Peak | 1729.261421875 | 1.23671 | 151.24 | 1.591 |
| Deepest trough | 1729.265335938 | 0.30411 | 5.728 | 3.508 |

From the nearest to the deepest trough, L rises by 5.72×10⁻⁸ and Q falls by 1.149×10⁻⁷. Improved opposition more than pays for the length mismatch. At the winner L accounts for about 62% of the remaining squared response. The intervening minimum of Q alone precedes the winner by 22.995 days, when L is large. My prediction of agreement within two fine intervals failed by a wide margin. The separation is 130 intervals on the 32k grid. Centred slopes of L and Q at the winner are about −2.35 and +2.38 in 10⁻⁹ per day. The direct-column change in G² is −5.759×10⁻⁸. The data retain its difference from the combined-column estimate.

[Timing](timing.csv) · [Brackets](equal_length.csv) · [Local minima](local_minima.csv) · [Neighbours and slopes](features.csv) · [Grids](trough_grids.csv)

## 2　Changing the 10∶2 strength

Keep the specified 11∶2 term removed throughout. At λ=0 retain 10∶2. At λ=0.5 and 1 remove half and all of it over phases 0.45–0.55 of segment one. Match starts and prescribed ephemerides. The residual fraction is ρ=‖A+B‖/(‖A‖+‖B‖), with a 2% threshold, and q=ln(‖A‖/‖B‖). Score 1740 separately from the 1280 right endpoints of (1735,1740]. Stack vectors in time before taking late ratios.

![At 128000 steps per segment, N96 exceeds the 2% threshold at half removal. C128 stays inside at all three levels.](figures/strength.en.png)

For N96 the middle q is between endpoints. At half removal, it has already moved about 82.2% of the full displacement at 1740 and 83.6% in the late stack. The 32.2% to 33.6% departure from the midpoint exceeds the predicted 25% bound. Three samples leave the continuous shape and precise threshold undetermined.

For N96 · N the late RMS lengths of A are 50.88, 35.02 and 51.42. Those of B are 49.85, 27.91 and 39.35. Both fall and then rise, with B still about 21% below its original length at full removal. Late |Δln B| exceeds |Δln A|. At 1740 both increase and Δln A≈0.533 exceeds Δln B≈0.283, refuting my prediction for that endpoint. Across both primary windows, squared phase shares exceed 99.69% and departure from opposition stays under 0.50°. Closely opposed vectors can still leave sharply different residuals.

[Geometry](geometry.csv) · [Midpoint](strength.csv) · [Original predictions](registration.md)

## 3　Can we rank explicit and path effects?

Propagate the explicit Jacobian change at a fixed state (E) and the change of trajectory in a fixed formula (P) using the task's two source decompositions. Index r selects the source response, with 0 for Y and 1 for full removal. The other model's Jacobian propagates both sources. Integrate them separately before projecting onto Δq. The table gives N96 · N at 128k.

| Window | r | E | P | Δq |
|---|---:|---:|---:|---:|
| 1740 | 0 | 1008.854 | −1008.604 | 0.24942 |
| 1740 | 1 | −365.466 | 365.715 | 0.24942 |
| Late | 0 | −144.338 | 144.585 | 0.24708 |
| Late | 1 | 3423.690 | −3423.442 | 0.24708 |

**Both decompositions recover the same net change, while the signs of the individual terms can reverse.** Displayed numbers are rounded. The individual terms can exceed the net by orders of magnitude and depend on the path. All four starts in both windows score mixed. Neither term dominates by at least a factor of two on both paths. My N96 path-dominance hypothesis fails. Dividing either term by the net would give a misleading causal percentage. These large individual values do not establish physical amplification of that magnitude in an actual system.

[Closure and signed contributions](paths.csv) · [Both paths](dominance.csv) · [Component predictions](votes.csv) · [Summary](verdict.csv)

## 4　Three checks after primary scoring

1. **Short-time dynamics.** Evaluate dG²/dt=2DᵀJD on the archived path, separating kinematics, central tide, binary departure from a point mass, outer tide and the explicit 11∶2 removal. Between the 128k troughs the planet moves about 293.6° in unwrapped longitude relative to the binary centre. G² rises by 1.3794×10⁻⁶ and falls by 1.4370×10⁻⁶. Kinematic and central contributions change sign between legs. Net contributions in the order above are approximately −9.36, +5.85, −2.32, −0.00017 and +0.068 in units of 10⁻⁸. All native leg and net integration errors relative to the measured change are below 2.3×10⁻⁵. This rate budget measures the rise and fall along the given path. Predicting a trajectory under a changed force requires a new integration.
2. **A bound from length alone.** For departure δ from opposition in radians, ρ²=tanh²(q/2)+[1−tanh²(q/2)]sin²(δ/2). Thus |q|>0.04000534 rules out 98% cancellation even under exact opposition. The length term explains at least 99.43% of ρ² in all primary windows. For N96 at half removal length mismatch alone sets a floor of about 11.09% or higher. C128 meets 98% cancellation at all three levels. This bound follows from vector geometry.
3. **Possible missed crossings.** After inspecting 256 samples per segment, restart at the original 1729 boundary, checking every step across both segments, providers, step counts and three strengths. Common samples reproduce bitwise. Each Y has one sign switch. Neither additional removal level has one. Minimum sampled G ranges from 1.99 to 2.03 at half removal and 2.31 to 2.35 at full removal. Minimum d remains above 1.98 and 2.30 respectively. These statements apply to those two segments and sampled times.

[Scope](supplement/plan.md) · [Rate integral](supplement/budget.csv) · [Length floor](supplement/limit.csv) · [Coarse grid](supplement/coarse.csv) · [Native refinement](supplement/refined.csv)

## 5　Checks and limits

Use the released inputs and position and momentum scales 0.3 AU and 2π/√0.3 AU per year. Differentiate the full planetary equations by automatic differentiation, apply fixed-step DOP853 with final-update Kahan compensation cleared at each segment. All 600 ephemeris blocks, both seams and 864 probes passed. A guard rejected an off-epoch placeholder in a preflight fixture. Repeating with a contemporaneous placeholder succeeded. The first log is retained. Zero switching gives three identical blocks and zero sources. The Kepler, local derivative and 36 source checks passed the registered criteria.

All 24 runs reached 1740 with 53,760,000 trajectory steps and no stage guard triggers. The 16 endpoint runs reproduced the Stage 19 archive bitwise. Peak condition number is about 5.0×10¹⁰ and maximum absolute symplectic defect about 6.25×10⁻⁵. In primary windows cross-grid relative vector difference is below 2.36×10⁻⁹ for D and D against Mv is below 2.41×10⁻⁶. On the dense common and native subwindows, peak relative D versus Mv discrepancy is about 0.00107 and (L+Q)/G² differs from unity by at most 0.00198. Primary-window vector closure errors are below 5.32×10⁻⁶ relative, with absolute Δq closure below 4.19×10⁻⁶.

[Guards and quality](guards.csv) · [Local derivatives](records/local_check.csv) · [Source check](records/source.csv) · [Pilot fix](records/fixture.md)

Shared ephemerides, a single phase and correlated numerical histories limit extrapolation. Grid comparisons do not bound error against the true solution. Local gains, equal length and thresholds alone cannot establish resonance capture, chaos or permanent stability. Independent cross-review requires both final seals.
