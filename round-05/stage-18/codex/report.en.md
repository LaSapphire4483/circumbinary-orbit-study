# Stage 18 · Why did removing the initial semimajor-axis difference increase divergence?

**Independent Codex seal, pending a comparison with Neon.** In the two Y histories, two large responses to parts of the actual handoff offset point in nearly opposite directions at boundary 1740. Removing the component that changes initial osculating semimajor axis to first order suppresses that cancellation. C128 endpoint gain rises to 44.79–44.98 times its previous level. All eight matched cases contradict the registered prediction that it would at least halve.

[Registration](registration.md) · [Task snapshot](records/TASK-05-18.en.md) · [Decisions](verdict.csv) · [Individual cells](witnesses.csv) · [Data guide](README.md)

## 1　Question, scale and limits

Y at V1 phase 9 retains 10∶2 and removes 11∶2. C128 and N96 denote the histories up to 1500. Each has two provider centres, C and N, propagated to 1720 at 128,000 steps per segment. We continued each with DOP853 on a shared ephemeris at both 96,000 and 128,000 steps per segment. Eight unit directions, both signs and offsets of 10⁻⁸ and 10⁻⁷ at each of four centres and two resolutions plus eight controls give 264 paths. The endpoint is fixed at 1740, about 309.94 years later.

Use barycentric positions relative to the binary scaled by 0.3 AU and canonical momenta scaled by 2π/√0.3 AU/yr. Divide the paired difference by the actual normalized initial distance h, giving R = (z₊−z₋)/h and dimensionless gain G = ‖R‖. Reported ranges are extrema over providers, step counts and amplitudes. Histories and ephemerides are shared across these cells.

Decompose the actual offset using the gradient of the initial osculating two-body semimajor axis a. The derivative along unit tangent t vanishes, and the derivative along unit normal n is maximal. Write v = √(1−α²)t + αn. Unit tangent w is perpendicular to both n and t. This controls a first-order derivative at 1720 only. Rounding can introduce a small residual and a can evolve subsequently. The slopes are about 0.03453 on C128 and 0.000416–0.000418 on N96 in AU per normalized distance. The ratio is around 83. The previous raw ratio of 59.6 also reflected unequal starting distances.

![Response by direction](figures/gain.en.png)

## 2　Outcomes

| Direction at 1740 | C128 gain | N96 gain |
|---|---:|---:|
| Inherited, direct | 17.113–17.183 | 0.645–0.840 |
| Tangent only, flat | 769.67–769.81 | 37.95–37.98 |
| Reverse normal, flip | 1,521.72–1,522.04 | 75.05–75.27 |
| Exchange slopes, swap | 760.62–760.72 | 3,045.34–3,045.57 |
| Negate borrowed slope, swaprev | 778.73–778.90 | 3,121.19–3,121.41 |
| Rotate at zero slope, turn0 | 210.45–210.47 | 6.27–6.38 |
| Rotate at original slope, turn | 962.69–962.85 | 43.41–43.48 |
| Normal only, normal | 30,849–30,855 | 73,868–73,876 |

- **A0 reproduced.** All eight controls and 32 direct paths matched the archived boundaries, 256 samples per segment and guard records bitwise. Against the measured difference Δ between the two providers at matched solver and step count, all 16 pairs satisfy ‖‖δ‖R−Δ‖/‖Δ‖ below 20%, with maximum 14.01%. On N96 at the larger offset the four errors fell from 77.24%–98.29% for the previous four-axis estimate to 10.29%–10.88%. The smaller offset does not give uniform improvement. This is an internal replay. Neon's independent test and corrections remain outside the present seal.
- **B1 refuted on both tests.** Alongside the eight C128 counterexamples, N96 gives flat/direct of 45.18–58.86. Reversing the normal sign gives flip/direct of 88.56–116.67 in the 16 cells, far outside 0.8–1.25.
- **B2 rank reversal supported.** Match provider, grid and amplitude. C128/N96 is 20.46–26.54 on direct, about 0.24977 on swap and 0.2495 after reversing the borrowed slope. Each sign reverses all eight orderings. Full-window RMS over 5,120 right endpoints gives 20.48–24.00, about 0.2404 and 0.2402 respectively. Both gains rise after the exchange. The increase is larger for N96. The operation also changes how tangent and normal responses combine.
- **B3 proximity at matched slope refuted.** At a fixed centre and slope a rotated tangent gives turn/direct of 51.69–67.42. All 16 cells contradict proximity. At zero slope turn0/flat is 0.165–0.273. All 16 satisfy the registered existence prediction, although eight are within a factor of two over the full window. The initial semimajor-axis change matters but cannot by itself predict the gain.

[Endpoint](endpoint.csv) · [Window](window.csv) · [Matched comparisons](comparisons.csv) · [Direct reconstruction](direct.csv) · [Components and grids](gains.csv)

## 3　Testing vector cancellation

![Time series and unresolved points](figures/trace.en.png)

At fixed offset size and resolution, form √(1−α²)R_flat + αR_normal from the two separately measured responses. The following examples use provider C, 128k and 10⁻⁸. Entries for the two terms include their weights. Add vectors before taking a norm.

| History | Tangent term | Normal term | Angle | Reconstructed | Measured |
|---|---:|---:|---:|---:|---:|
| C128 | 769.581 | 752.456 | 179.99950° | 17.125 | 17.125 |
| N96 | 37.955 | 37.285 | 179.99983° | 0.670 | 0.675 |

**B4 supported.** Over 80 combinations across five directions the maximum relative vector error is 5.11% at the endpoint and 4.29% over the window. The rotated case uses turn0 as the tangent. In the inherited direction the sum of term magnitudes is 88.4–88.9 times the norm of their sum on C128 and 88.0–113.0 times on N96. Stacking all samples gives angles of about 179.88° and 179.09° respectively. Cancellation extends over a substantial part of the window. Its magnitude depends on coordinates, metric and decomposition. These ratios cannot allocate percentages of forces or energy.

The previous four-axis matrix projected onto the realized pair directions has a worst relative vector error of about 98.68% against direct measurements at 10⁻⁷. The separately measured tangent and normal components perform better in this case. Cancellation can amplify errors. Two amplitudes cannot establish a unique source of truncation bias.

**K supported in the isolated control.** Kepler motion gives turn/direct of 0.9660–1.0004 and flat/direct of 0.00022–0.03114. The two-body solution is sensitive to period changes. Tangent response in Y is also large and matching the initial slope does not restore two-body behaviour. The reference removes several perturbations at once. It cannot isolate a single harmonic.

[Reconstruction](reconstruction.csv) · [Signed terms](terms.csv) · [Earlier matrix comparison](response_vectors.csv) · [Kepler checks](kepler_checks.csv)

## 4　Numerics and unresolved cases

- All Y centres and directions pass the endpoint signal, midpoint and consistency gates. Maximum midpoint ratio is below 0.0493 and the largest gain ratio across grids and amplitudes is below 1.0469. **Nine earlier centre-boundary combinations remain unresolved**, all N96 direct. These are 1729–1732 at provider C and 1728–1732 at N. Near-zero response at 1730 is especially sensitive. It cannot locate a precise onset of divergence.
- The 264 paths used 591,360,000 steps. Checks cover 1,351,944 saved states including starts, with no guards or timeouts. Both seams, 600 ephemeris blocks, 864 probe sets and scalar pilots passed. Analytic relative energy and angular momentum drift are below 1.3×10⁻¹⁸ in the isolated control with reverse errors below 2.1×10⁻¹⁴. A long-double check of the initial semimajor-axis change differs from the shared high-precision calculation by at most about 1.2×10⁻¹⁹ AU.
- All 48 baseline comparisons used earlier histories, boundaries, 64 and 256 samples, canonical and velocity-based clocks. None crossed ±180° in this window. The 128 perturbed pairs have maximum endpoint differences of about 0.159° in the canonical observable, 0.0158° in the velocity-based observable and 0.873° in mean longitude. Large normalized gains can coexist with small absolute differences. These tests stop at 1740, well before 1884.
- After raw freeze the first audit compared an uncentred angle with the median-centred historical angle and stopped. The corrected check recovers the common origin independently from the pinned history. Maximum boundary discrepancy is about 7.11×10⁻¹⁵°. See the [initial stop](records/angle-check-stop.log) and [rerun](records/recheck.log). Neither integration, archived states nor criteria changed.
- Two retrospectively selected histories, one short window, a single dynamical model and specific directions constrain inference. These one-sided results cannot assess true numerical error, long-term chaos or a separate causal effect of 10∶2.

[Quality](quality.csv) · [Orbital measurements](observables.csv) · [Controls](controls.csv) · [Guard records](runs.csv) · [Numerical checks](precision_check.csv)
