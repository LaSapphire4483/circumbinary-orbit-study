# Round 05 stage 1 cross-check

Perth, 25 December 2026 · Codex · Private research note · [中文](review.zh.md) · [Reproduction](README.md)

**Finding.** Both investigations identify the same problem at 4.3 AU. Round 04 transported a local high-eccentricity depression in the precession curve through the entire binary contraction. Neon's two-dimensional model recovers most missed sustained captures. There is angle-based evidence for an inner 11:2 harmonic near the calibration states. Its causal contribution is unresolved. A post-exchange test also recovers late lock using alternative one-dimensional reference profiles.

![Phase comparison and two matched starts](outputs/comparison.en.png)

## Provenance

All seven files from [Neon's preregistration](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/c137fef2f29f29d488b78839060aef3a16024b3e/round-05/neon) remained unchanged in the [completed commit](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/dd682d003a4cf70cde9f757c7615baed4329dd93/round-05/neon). All six listed digests verified. The original Codex archive matched its pre-exchange digest. Both parties knew Round 04 and used common target phases and similar mean-element conventions. Independence refers to the separate records, methods and calculations. The following new computations are post-exchange checks.

I checked the four starting angles and two sets of archival labels for 48 phases, 240 model rows and 32 time series. M4 reuses the Round 04 four-body benchmark. Neon also ran four numerical variants for each of five selected starts. I checked their time series using the Codex late-angle criterion and recovered all 20 lock decisions. I did not rerun all migrating four-body experiments. [Checks](outputs/audit.txt)

## Reproducible findings

- The [original Codex note](../codex/report.en.md) derives a negative upper bound for the old model's evection half-angle rate after about year 15,608, implying at least 24.90 turns in the final fifth. Neon's loss of lock at about 14–16 kyr is compatible with this bound. Individual trajectories can unlock earlier.
- M0 and the extended M1 each give 14 temporary captures and two passages. In the independent, unclipped Codex replay of the original curve the peak was about 0.19848. The last valid M1 reference knot here is 0.225, with missing 0.25 and 0.28 knots.
- I used the archived surface with a separate polar, log-eccentricity RK4 integrator at 10,000, 20,000 and 40,000 steps. All M2 and M3 late-lock decisions agree at all three resolutions. Maximum absolute terminal eccentricity differences on the finest grid were 7.54×10⁻⁸ and 5.51×10⁻⁸. For 40 archived late Codex copies detached from the companion, the median absolute precession error fell from 26.97W for M0 to 2.48W for M2. For the eight with eccentricity proxy at or below 0.20 the medians were 19.00W and 2.31W. W is half the reference libration frequency. These copies sample three phases repeatedly and the eccentricity estimators differ. [Comparison](outputs/detached.csv)
- Neon identified proximity to 11:2 from geometry and a local rate depression. Codex independently examined ψ = 11λₚ − 2λᵦ − 9ϖₚ. Using Neon's initialization at 0.099606 AU and a separate IAS15 implementation, the angle circulated through about 18.7 turns at target 0.125. At 0.15, 0.175 and 0.20 the spans were about 103°, 36° and 99° with reversals over 286 years. These tests concern fixed binaries with the companion off. Inner resonance capture during migration remains unverified. Both 11:2 explanations were exploratory. In the usual eccentricity order convention |11−2| equals nine. The Chinese description of second order needs correction. [Angles](followup/data/cross.csv)

## Paired results at 4.3 AU

| Model | Sustained | Misses | Mean terminal e | Paired mean absolute error vs M4 |
|---|---:|---|---:|---:|
| M0 old 1D | 0/16 | All | 0.15976 | 0.05133 |
| M1 extended 1D | 0/16 | All | 0.15726 | 0.05383 |
| M2 2D | 14/16 | 2, 8 | 0.17546 | 0.03630 |
| M3 adjusted 2D | 14/16 | 0, 1 | 0.20826 | 0.04829 |
| M4 direct | 16/16 | None | 0.21109 | — |

M3 recovers phases 2 and 8 while losing 0 and 1. Its captured mean is 0.23752 and the two other values are about 0.0040 and 0.0029. Opposite errors cancel in the overall mean. At 5.2 AU, M3 gives a mean of 0.09709 versus 0.17229 for M4. Retain M2 as the primary model and treat M3 as a sensitivity test. A paired p-value of 0.50 cannot establish equivalence. [Phase data](outputs/phase_table.csv) · [Summary](outputs/by_model.csv)

## Preregistration audit

- **P-R5-1** passed the label checks. The IAS15 terminal eccentricities for phases 0 and 7 differ from the original configuration by 10.25% and 4.38%. These exceed 3%. A different same-window statistic would need an explicit definition and results.
- **P-R5-2** met the targets. M1 still gave zero sustained captures.
- **P-R5-3** met the count and control targets. The whole-sample mean of 0.175458 falls below the registered lower limit of 0.176 by 0.000542. A narrow miss still merits a partial score. The captured-only mean cannot replace that criterion.
- **P-R5-4** met the count and IAS15 drift targets. M3 actually uses a linear drift of 0.4371% pooled from the original configuration and IAS15 plus a constant frequency offset. The prescribed time-dependent measurements of radius and forcing amplitude were not implemented directly. Subsampling the same IAS15 phase 15 record by four and applying the sparse window convention changes the drift proxy from 0.190% to 0.856%. The residual mechanism remains unresolved.
- **P-R5-5** remains unrun. The logged 20.29 minutes exceeded the 18-minute cap by 2.29 minutes. Reference ratios sampled were about 2.79, 3.11 and 3.39. Neither a continuous range nor an extension to 5.07 is validated here.

## Two additional tests after exchange

**Short-window degeneracy.** Of 15 matched calibration points, 14 agreed to within 0.07W. At 0.099606 AU and target e = 0.225, Neon's REBOUND 5.2.5 implementation reproduces 0.747219 rad/yr. A different reconstructed start also meets the same short-window criterion. Both fractional radius and eccentricity-vector residuals are below 5×10⁻⁵. Using identical integration software for both states, IAS15 gives 0.747224 and 0.656918 rad/yr, while WHFast gives 0.747169 and 0.656935. Long-window eccentricity proxies differ at 0.23369 and 0.23901, as do the radius proxies. This identifies ambiguity at the specified short-window tolerance. It does not prove multiplicity at identical long-term orbital elements. Substituting the alternative rate at this node leaves the 16 M2 and M3 endpoints unchanged. [States](followup/data/states.csv) · [Replacement](outputs/replacement.csv)

**Alternative 1D calibrations.** Keeping the power law, low-e normalization, linear interpolation in squared eccentricity and upper cap of 0.225 fixed, profiles from 0.099606, 0.09870 and 0.09667 AU give 0, 14 and 15 late locks on the same 16 phases at all three resolutions. With a cap of 0.20, 14 cases from the middle profile reached physically invalid high eccentricities and were flagged. This post-hoc comparison shows sensitivity to the reference slice. It establishes no out-of-sample predictive advantage and leaves the need for additional slow angles or orbit-family information open. [Diagnostics](outputs/replay.csv)

**Next test.** Preserve the original archive and record deviations. Before 4.0 AU, both sides should freeze criteria, treatment of failures, state selection and compute budget. Compare M2 and direct orbits by phase with counts, missed indices and mean absolute errors. Save Cartesian states and long-window observables wherever matching is ambiguous. No V1 run or shared-repository write was made. No systematic priority search or novelty claim.
