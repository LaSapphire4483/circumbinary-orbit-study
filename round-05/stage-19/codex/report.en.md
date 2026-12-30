# How the perturbation responses cancel

**Round 5, Stage 19 · Codex independent report**　30 December 2026, Perth. Prepared before access to Neon's Stage 19 work. The scope is V1 phase 9 over the 309.94 years from edge 1720 to 1740.

Both components of the actual handoff direction soon respond largely along the orbital phase direction. Deep cancellation develops when their responses oppose one another with nearly equal weighted lengths. **Alignment alone is insufficient.** In N96, tapering out 10∶2 keeps the two directions close to antiparallel but changes the late length ratio from about 1.02 to about 1.30. Cancellation falls below the registered 98% criterion. C128 still meets it under the same intervention. The two histories give different answers.

## 1　Measurement and scope

Y retains 10∶2 and removes the specified 11∶2 contribution. Y−10 starts from the same canonical state and additionally removes the specified 10∶2 term via a half cosine over first-segment phase 0.45–0.55. Both use the same prescribed binary and outer companion. C128 and N96 identify the history to 1500. C and N label providers of the state at 1720. An old D trajectory would have a different history.

Normalize canonical position and momentum by 0.3 AU and 2π/√0.3 AU per year. Differentiate the entire time-dependent planetary right-hand side locally. Integrate the base orbit, four variational columns M and one independent column initialized at v simultaneously with fixed-step DOP853. M starts at the identity. The unit handoff vector v equals √(1−α²)t+αn. The tangent t preserves initial osculating semimajor axis at first order, and n follows its gradient. Set A=√(1−α²)Mt and B=αMn. G is the length of the separately evolved column and ρ=‖A+B‖/(‖A‖+‖B‖). Lower ρ indicates deeper cancellation. Windows stack vectors at matching times, use RMS for G and exclude the left endpoint.

Four centres, two models and 96,000 or 128,000 steps per segment give 16 runs and 35,840,000 joint steps. Grids are numerical repeats. Providers share histories. Ranges have no statistical confidence interpretation. Tables show representative 128k values and decisions require both grids.

[Registration](registration.md) · [Task](records/TASK-05-19.en.md) · [Individual decisions](votes.csv) · [Predictions](verdict.csv)

## 2　The trough near edge 1730

The additional column measures an infinitesimal response along the planned direction without subtracting two nearby numerical trajectories. The previous finite pairs have nonzero spacing and rounding in their realized directions. These quantities require separate comparisons.

| N96 start | G at 1730 | Minimum time at 6400 samples per segment | Minimum G | Next lowest trough time |
|---|---:|---:|---:|---:|
| C | 0.00189244 | 1729.981875 | 0.00026167 | 1729.9896875 |
| N | 0.092837 | 1729.2653125 | 0.00030415 | 1729.25796875 |

Both grids picked the same sampled time for each start. Immediate neighbour brackets are 1729.98171875–1729.98203125 for C and 1729.26515625–1729.26546875 for N. Spacing is about 0.88 days. These are discrete locations. Both minima are below 0.01, but N contradicts the prediction that both lie within a quarter segment of 1730. At 64, 256 and 1280 samples per segment the times for C are 1729.984375, 1729.98046875 and 1729.98203125.

![Variational troughs for the two providers](figures/troughs.en.png)

At edge 1730 the direct column for C differs between grids by about 1.48×10⁻⁸ in relative norm. At 128k and 10⁻⁷, applying M to the realized signed direction gives G about 0.001919. The older Codex finite pair gives about 0.000936. The original finite-pair gates remain applicable. Using even the stable derivative to predict the entire handoff gap still incurs about 96% relative vector residual. A local derivative has limited predictive reach for that finite gap.

[Cadences and brackets](troughs.csv) · [Realized offsets](finite.csv) · [Eight directions](directions.csv)

## 3　When does cancellation form?

Use the instantaneous relative two-body flow (p,−r/|r|³) in normalized variables as a phase reference. Project at each time, then compare the summed squared projections to squared norms. This geometric statistic does not measure a fundamental frequency.

At 256 right endpoints per segment, both C128 starts first meet ρ≤0.02 at 1720.9375 and, following repeated exits, remain inside at sampled times from 1723.625 through the final edge. N96 starts first meet the threshold at 1725.53125 and 1725.25, each with one brief subsequent exit. Both squared phase projections first reach 90% at 1720.0078125, earlier than cancellation. Persistence is limited to this cadence.

![Matched controls with and without the specified 10∶2 term](figures/geometry.en.png)

| History and start | Y final G | Y final ρ | Y−10 final ρ | Y−10 / Y final G | Late G ratio |
|---|---:|---:|---:|---:|---:|
| C128 · C | 17.1143 | 0.01124 | 0.01747 | 2.530 | 2.124 |
| C128 · N | 17.1678 | 0.01128 | 0.01751 | 2.530 | 2.123 |
| N96 · C | 0.67081 | 0.00892 | 0.13284 | 22.602 | 14.507 |
| N96 · N | 0.82946 | 0.01105 | 0.13494 | 18.534 | 11.686 |

All four Y centres meet the cancellation threshold both at 1740 and in the final five segments. Both squared projection fractions exceed 99.7%. The smaller-to-larger singular value ratio of [Mt,Mn] stays below 5×10⁻⁶ in these tests. Because column magnitudes can differ, a **post hoc normalization** repeats the SVD on unit columns. The late ratio remains small at about 0.00010 for C128 and 0.00061 for N96. The isolated Kepler reference has ρ above 0.9995 in both tests with severely unbalanced lengths. A singular value ratio alone can misidentify cancellation.

Squared net response is exactly the squared length mismatch plus ‖A‖‖B‖‖Â+B̂‖². The length share exceeds 99.4% at the endpoint and in the late window. Across the entire window it falls to about 34.6% and 49.9% for N96. Length dominance depends on the time interval. The final Y flip/direct range is 88.64–112.16 and turn/direct is 52.33–64.81.

[Edges and windows](metrics.csv) · [Entry and exit](episodes.csv) · [Intervention](intervention.csv) · [Unit columns](supplement/orientation.csv) · [Timing check](supplement/timings.csv)

## 4　Can early weights predict the late response?

Fix the tangent coefficient at 1. Use the 1,280 right endpoints of the first five segments to fit c*=−Σ(T·N)/Σ‖N‖² with T=Mt and N=Mn. Score on the last five segments. The late optimum is a retrospective lower bound. Both periods have historical data, so this is a time split.

| Y start | Handoff c₀ | Early c* | Late optimum | Late RMS with c* / zero | Same ratio for c₀ |
|---|---:|---:|---:|---:|---:|
| C128 · C | 0.024394 | 0.025399 | 0.024956 | 0.01774 | 0.02252 |
| C128 · N | 0.024392 | 0.025399 | 0.024956 | 0.01774 | 0.02259 |
| N96 · C | 0.000505 | 0.000460 | 0.000513 | 0.10379 | 0.01613 |
| N96 · N | 0.000503 | 0.000460 | 0.000513 | 0.10378 | 0.02031 |

Only C128 meets the 0.05 transfer criterion and the separate 5% weight-proximity expectation. Transferring the early Y weight to Y−10 for N96 gives a late ratio near 0.30. Refitting early under Y−10 gives about 0.13. The corresponding C128 cross-model ratio is about 0.0049. A constant cancellation direction has limited support.

[Complete time split](transfer.csv)

## 5　Post hoc precision experiment and limits

After freezing the main decisions, 20 additional N96 finite paths covered 1720–1731. Original bytes, double ephemeris, coefficients and compensation rule were retained. Intermediate planetary arithmetic and step division used a 64-bit significand. At edges 1729, 1730 and 1731 the distance from the realized-direction derivative shrank in all 24 comparisons. This self-check demonstrates arithmetic sensitivity.

At 1730, C start, 128k and 10⁻⁷, extended finite differencing yields G about 0.001919 and absolute vector discrepancy about 3.45×10⁻⁷ from the realized-direction prediction. At 10⁻⁸, G is about 0.002114. The response difference from rounding the direction grows. Four-cell spread is about 1.10188 and maximum midpoint ratio about 0.669. This still fails the legacy gates. N passes all four cells. Rounding, finite size and applicability to the actual handoff gap are separate issues. No original decision was replaced or new registered vote counted.

Both ephemeris seams, 600 blocks and 864 probes passed. All eight Y baselines match the Stage 18 saved samples bitwise. The worst best-of-three local Jacobian discrepancy is below 7.83×10⁻¹². The one-segment Kepler matrix agrees with complex-step differentiation of the analytic solution to within 6.4×10⁻¹². No primary run stopped on a guard or timeout. At 256 samples per segment, maximum absolute symplectic defect is about 6.25×10⁻⁵ and peak condition number about 5×10¹⁰. Direct-column discrepancies persist. Agreement across two grids cannot establish true error.

The intervention changes both base orbit and tangent map. It cannot assign a unique direct contribution to 10∶2. Two histories with a shared background over a single window cannot establish an exact iso-frequency surface, long-term chaos or permanent stability. This is a one-sided seal.

[Supplement plan](supplement/design.md) · [Extended precision](supplement/comparison.csv) · [Local derivatives](local_check.csv) · [Orbit checks](validation.csv)
