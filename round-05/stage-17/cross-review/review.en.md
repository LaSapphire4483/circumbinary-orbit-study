# Stage 17 · Why did the smaller offset grow faster?

**Neon reproduced the roughly sixteenfold separation ratio and independently recovered the radial momentum counterexample.** The state supplied at handoff mattered far more to the late angle gap than the choice of solver thereafter. The history with greater growth of its inherited offset, C128, had the smaller RMS response to equal perturbations along four axes. Direction is a promising explanation. The preregistered test of that explanation remains unresolved.

Round 5, Stage 17 only. Private cross-review after both final seals. All segment numbers are boundaries, about 15.497 years apart. The originals are intact. Table links in the offline edition include the data.

## 1　What Neon verified

Y retains the 10∶2 term and removes 11∶2. D removes both. C128 and N96 denote two histories up to boundary 1500, produced by Codex with 128,000 steps per segment and Neon with 96,000 respectively. Both solvers subsequently took each history. The distance d is the norm of the difference in planar positions scaled by 0.3 AU and canonical momenta scaled by 11.4714744191 AU/yr.

For each history and step count, find the distance between the two solvers. Take the RMS separately for each history over the 5,120 right-endpoint samples in each 20-segment window, then divide C128 by N96. The boundary columns instead use one instant.

| Steps after 1500 | 1700–1720 | At 1720 | 1720–1740 | At 1740 |
|---|---:|---:|---:|---:|
| 96,000 | 1.190 | 0.730 | **16.071** | 16.656 |
| 128,000 | 1.173 | 0.719 | **15.846** | 16.421 |

- **Separation ratio reproduced.** This compares between-solver distances across histories. It does not estimate error against an exact solution. With 64 samples per segment the later window gives 16.089 and 15.863. Neon's ratio of medians of 13.71–15.09 uses three sampling schemes that omit the left endpoint. Counting all 21 boundaries gives 12.76–12.94. The windows were selected retrospectively and cannot identify a unique onset.
- **Old angle comparison reproduced.** At 128k, C128 angles at 1884 were +14.29993° and −22.38655°, a gap of 36.68649°. The N96 peak was 0.07035°. Changing only step count from 1500 on C128 gave 27.594° with Codex and 2.460° with Neon. Stage 16 Codex P4 passed in 3/4 of its own cases and 2/4 when applied retrospectively to Neon.
- **Independent counterexample.** Radial momentum offsets over 1500–1520 yielded gains of 4,151.82–4,156.49 for Y and 10,342.92–10,342.94 for D with Codex. Neon's independent RK8 runs gave 4,151.84–4,156.49 and 10,342.91–10,342.92. Maximum matched relative discrepancy was below 0.00049%. D gained about 2.49 times as much as Y, reversing the earlier prediction. Y's radial position midpoint ratio reached 0.1478, above the 0.10 limit. That case remains unresolved.
- **Two previous corrections confirmed.** The coarse 59.786108–60.139872 day bracket includes the 60.016699 day reference period. The step-resolved upper bound of 59.918769–60.007210 days falls short by 13.66 minutes. The preregistration's 11.471589 was a typo. The implementation used the correct formula. Neon supplied a bilingual addendum.

The sixteenfold comparison comes from rescoring old states and checking provenance. Hash verification alone cannot demonstrate replay. For the perturbations Neon also integrated 32 new paths. After sealing I replayed 32 perturbations and four controls per solver with their respective kernels. All 36 paths on each side matched their own archive bit for bit at every boundary. These replays add no independent samples.

[Windows and components](A_windows.csv) · [Angles](A_angles.csv) · [Previous P4](A_p4.csv) · [Perturbations](A_pairs.csv) · [72 replays](A_replays.csv) · [Corrections](A_corrections.csv)

## 2　Exchanging states at the same epoch

The relay uses Y, V1 phase 9. Each solver supplied its own 128k state propagated from 1500 for each history at 1720 and 1800. Each restart uses its own preceding angle history. Both Codex DOP853 and Neon RK8 advanced each input separately to 1900 at both 96k and 128k, giving 16 paths per team. The two restart windows overlap.

![State distance and angle gap after handoff](figures/relay.en.png)

**Changing only the state provider at 1720.** Gains are the actual distances at 1740 divided by their respective initial values. The last two columns are peak absolute differences in canonical angles at boundaries through 1900.

| Solver and steps | C128 gain | N96 gain | C128 peak | N96 peak |
|---|---:|---:|---:|---:|
| Codex 96k | 17.141 | 0.750 | 36.68936° | 0.06954° |
| Neon 96k | 17.141 | 0.750 | 36.68383° | 0.06941° |
| Codex 128k | 17.141 | 0.750 | 36.68678° | 0.06970° |
| Neon 128k | 17.141 | 0.750 | 36.68365° | 0.06944° |

1. **The offsets already present at handoff suffice to recover the late separation.** C128 starts at 2.5454×10⁻⁶, below N96 at 3.5408×10⁻⁶. After approximately 310 years the distances are 4.363×10⁻⁵ and 2.656×10⁻⁶. The window RMS ratio is about 15.85, the endpoint ratio 16.43, and the ratio of growth factors 22.85. Each answers a different question. Gains over the first 20 segments from 1800 are only 0.834 and 0.985.
2. **Shared late window.** In all eight C128 source comparisons the angle gaps first strictly exceed 1°, 5°, 10° and 30° at 1835, 1846, 1852 and 1881. They peak at 1884 and stay below 90°. N96 stays below 1° and peaks at 1895. From 1800 the two histories peak at 36.68645–36.68649° and 0.07040–0.07042°. At 256 samples per segment the largest gaps across both restarts reach 39.925° and 0.236°. A gap compares two computed tracks. Loss of lock is tested on each individual track.
3. **Changing only the solver at identical input and resolution.** The maximum across 16 pairs is 0.018737° at 1875, for C128 from 1720 with provider C and 96k. At 256 samples per segment the maximum is 0.031910°. The 1800 restart reaches only 0.000139° at boundaries. Changing only step count on C128 from 1720 gives up to 0.008778° in Codex and 0.000580° in Neon. The old comparison changed step count from 1500.
4. **Orientation and shape.** For the 1720 restart at 128k and boundary 1884, exchanging the provider gives a shortest mean-longitude gap of about 34.92°, absolute semimajor-axis difference around 0.00152 AU, eccentricity difference around 0.0013 and eccentricity-vector gap around 0.0975. Position and momentum differences reach about 0.193 AU and 11.13 AU/yr. Elements use canonical states relative to the binary barycentre. Similar eccentricities can accompany different orbital orientations.

### Why the reproduction ratio cannot allocate causes

At C128, restart 1720, 128k, boundary 1884, let the first index indicate the provider and the second the solver. CC, CN, NC and NN read +14.299933°, +14.297101°, −22.386843° and −22.386552°.

- (CC−NC) + (NC−NN) gives 36.686776° − 0.000291° ≈ 36.686485°, with partial cancellation.
- (CC−CN) + (CN−NN) gives 0.002833° + 36.683652° ≈ 36.686485°. The interaction CC−CN−NC+NN is 0.003124°. Its maximum absolute value across both grids is 0.018397° from 1720 and approximately 0.000135° from 1800.

Neon's 99.992% is a numerical recovery ratio at this point. In the other order the provider term slightly exceeds the total. The terms can reinforce or cancel, so a precise causal fraction cannot be assigned. Formation of the pre-1720 offset is still open.

### Loss-of-lock test

Unwrap 2(ϖₚ−λout) along each history and subtract the 6000–12000 year median. A crossing after 6000 years requires absolute deviation strictly over 180°. The raw and momentum-derivative-corrected velocity clocks end at 1900, the centred three-point median at 1899 and the first of three successive exceedances at 1898. Both observables were also scored at 64 and 256 samples per segment.

**No sampled crossing occurred on any of 32 long paths.** There was no crossing direction, return or re-exit. Post-handoff maximum absolute deviations at 256 samples per segment were about 60.24° canonical and 61.23° velocity based. Dense and boundary unwrapping agree at shared boundaries. Sampled spans are below 0.335 turn. First passages remain right-censored. Very short events between samples and behaviour beyond 1900 remain open.

[Relay ratios](source_ratios.csv) · [Windows](contrasts.csv) · [Interactions](interactions.csv) · [Four clocks](clocks.csv) · [Within segments](dense.csv) · [Turns](turns.csv)

## 3　The rankings reverse when the direction changes

At four centres at 1720, apply signed 10⁻⁸ and 10⁻⁷ offsets along normalized x, y, pₓ and pᵧ. Continue each to 1740 at both resolutions, another 128 paths per solver. Divide each paired output difference by the actual starting difference along its axis to construct the columns of M. S = ‖M‖F / 2 measures RMS gain over isotropic unit directions. For the actual unit handoff direction v, G = ‖Mv‖ and A = G / S. G is a linear prediction. The previous section's gains of 17.14 and 0.75 come directly from the trajectories.

![Four-axis RMS response and reconstruction error](figures/axes.en.png)

| Quantity at 1740 | C128 | N96 |
|---|---:|---:|
| S across both solvers | 15,474–15,477 | 36,948–36,950 |
| Largest singular value, approx. | 30,948–30,954 | 73,897–73,901 |
| Vector error at 10⁻⁸ | 0.03%–0.21% | 6.31%–11.39% |
| Vector error at 10⁻⁷ | 0.83%–1.14% | **77.22%–98.29%** |

**Reproducible reversal.** At fixed provider, step count and amplitude, the solvers differ in S by at most about 5.69×10⁻⁷ in relative terms. The ratio S(C128)/S(N96) is 0.41878–0.41889, so N96 is about 2.39 times higher. RMS over the full window at 256 samples per segment gives 0.4028. The observed S ordering runs counter to the prediction of generally greater sensitivity near C128.

**Evidence for directional sensitivity.** Despite the smaller overall C128 distance at 1720, its absolute semimajor-axis gap, 8.790×10⁻⁸ AU, is 59.6 times the N96 value of 1.475×10⁻⁹ AU. A small offset that changes period can create a substantial phase difference after many revolutions. Both inherited differences are almost perpendicular to the strongest response direction, particularly N96. At 10⁻⁸ only, the ratio A(C128)/A(N96) is 49.30–60.68 in Codex and 49.05–60.46 in Neon. The denominator is small. At 10⁻⁷ the ratio falls to about 27–31. The semimajor-axis gap alone cannot establish a mechanism.

**The preregistered test remains unresolved.** All midpoint ratios are below 0.00531 against a 0.10 ceiling. Both S and G must agree to a max/min ratio of at most 1.10 across step counts and amplitudes. For N96, changing amplitude at fixed resolution gives G ratios of 1.77–1.96 in Codex and 1.77–1.95 in Neon. Changing resolution alone gives less than 1.044. The reference Δ must be the actual end difference between providers with the same solver and step count. All eight N96 large-offset cases exceed the 20% tolerance for ‖Mδ−Δ‖ / ‖Δ‖. Results at 1721–1726 pass on both sides but cannot replace 1740. The task also requires an S ratio of 0.8–1.25 to endorse the specific direction explanation. This condition fails as well.

### Predictions and supplementary checks

- Codex P1–P3 are supported. P4 also required G consistency in advance and therefore remains formally unresolved. S on its own points in the opposite direction. P5 has eight passes and eight unresolved cases. Neon P-B1 and the source ordering in P-B2 are supported. P-B3's universal quality prediction failed, the mechanism is open and the Kepler scale prediction holds. The P-B4 interpretation limits remain in place.
- **Neon's singular-value analysis.** Recomputed projections show severe cancellation between weighted columns on N96. A finite-difference bias could strongly affect the small remainder. A tenfold amplitude increase multiplies Neon's N96 determinant by 98.80–98.82 and its smallest singular value by 102.64–102.66. C128 gives 91.96–92.00 and 91.54–91.57 respectively. The scaling is approximately quadratic. The exact factor of 100 claimed in the text is too strong. Two amplitudes cannot isolate truncation from rounding, nonlinearity or other numerical contributions.
- **Codex-only post hoc diagnostic.** After the main verdict was frozen, 32 extra paths were separately registered and run directly along the inherited offset. Rescoring gives gains of 17.113–17.183 on C128 and 0.645–0.840 on N96. Maximum vector errors are about 0.25% and 14.01%. All 16 pairs pass this diagnostic's own thresholds. It supports investigating cancellation. Neon did not run this same experiment, and the primary verdict stands.
- **Kepler reference.** After sealing I independently solved for eccentric anomaly at 60 decimal digits from 68 states relative to the binary barycentre, treating canonical momentum as velocity in the isolated monopole. S is about 58,626–58,755 on C128 and 45,847–45,849 on N96. Both exceed their corresponding Y values. Across both archived references the largest relative discrepancies are below 4.1×10⁻⁹ for S and 4.1×10⁻⁶ for G. Accumulated phase drift in regular motion alone can generate large finite-time gains. These results cannot establish a positive Lyapunov exponent, long-term chaos or a separate causal effect of 10∶2.

[Quality by boundary](quality.csv) · [Matched pairs](matched_b2.csv) · [Window statistics](ratios_windows.csv) · [Amplitude check](size_test.csv) · [One-sided diagnostic](single_side.csv) · [Kepler control](kepler.csv)

## 4　Record differences and limits

1. **Neon's three-successive clock needs an endpoint correction.** All 16 rows correctly mark 1898 as the effective cutoff but take final_deg from 1900. The largest discrepancy is 54.78894° for N96 from 1800, provider N at 96k, where +29.99363° becomes −24.79530°. Peak values and locations are unchanged and no crossings appear. This branch hard-codes zero returns and re-exits. Future cases with events must count actual transitions. The independent scan here found zero.
2. **Window convention.** Codex includes the left boundary in edge RMS and Neon drops it. The largest difference is 0.04235°. Applying Neon's convention reduces the disagreement below 1.3×10⁻¹²°. The main review uses closed boundaries and right-endpoint dense samples. The two histories do not form a random sample.
3. **Integrity and independence.** Task c5fe463, previous archive 6823085, shared inputs fc843c5. Codex e41cb9a and Neon df00b5f cover 241 and 212 files respectively. Neon's A registration, A verdict, B registration and final seal were verified at their own versions. A disclosed post-registration CSV header correction and an option to reuse 32 results left the numerical kernel and criteria unchanged. Full IDs are in the review package.
4. **Coverage.** Checks passed for the original 200 and extended 400 ephemeris blocks, both high/low seams at 1500, 336+528 probes, eight relay states, 64 signed starts and eight native controls. Both codes use L20 canonical gradients and Kahan on the final update of each step with a reset at each segment. Maximum sampled relative gradient disagreement was about 1.4×10⁻¹⁴. Per solver, the main study used 537,600,000 steps. I rescored all 1,228,944 saved states per side and replayed 40 selected segments each with exact boundary and 256-point matches. The full main integrations were not repeated. No nonfinite samples, retrograde motion, orbital bounds violations, guards or timeouts appeared. Reconstructed boundary angles differed from source tables by at most about 1.29×10⁻⁹°. The convention checks and high-precision Kepler solution are post-seal audits.

[Endpoint corrections](persist3_alignment.csv) · [Window alignment](window_alignment.csv) · [Table checks](table_audit.csv) · [Native controls](controls.csv) · [Probe checks](probes.csv) · [Segment replays](replay.csv) · [Saved states](raw_checks.csv)
