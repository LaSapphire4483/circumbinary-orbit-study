# Can a 17-day delay move loss of locking by over a millennium?

Round 5 · Stage 10 cross-review　|　27 December 2026, Perth　|　[中文](review.zh.md) · [Reproduction](README.md)

**The two investigations agree on two findings.** On the trajectory restarted at edge 1360, locking is lost without observed nominal overlap of the adjacent resonance bands. At edge 1300, gradually removing the same gravitational term can either advance or delay the first loss relative to an instantaneous change. The direction depends on the time of removal.

**Neon found a particularly sensitive example in its follow-up tests.** Moving the instant of removal from 1300.500 to 1300.503 delays the intervention by 16.98 days. The original trajectory shows no crossing through edge 1500. The later intervention crosses at 1375. If the original trajectory eventually crosses, the difference in edge indices exceeds 125 segments, about 1937 years. This is a lower bound. Codex ran its own code on this comparison after seeing Neon's results. We separate those informed reruns from the independently sealed common trials.

An inner binary, an outer companion and a massless inner planet evolve together. Only the coefficient of the 10∶2 gravitational harmonic changes. The 11∶2 and 12∶2 terms and other forces remain. Here loss of locking is a threshold excursion of the planet’s apsidal orientation relative to the outer companion. A planet may remain gravitationally bound. These tests cannot establish escape or a long-term survival rate.

## 1　Does loss require prior resonance overlap at edge 1360?

Let S be the sum of two nominal half-widths divided by the distance between the resonance centers. S above unity means the modeled intervals overlap. Joint occupancy also requires the planet to lie inside both. We evaluate a pair only while both gravitational terms are retained.

A half-cosine profile removes 10∶2 from 1360 to 1361. Neon's tighter adaptive run, its fixed-step run and both Codex grids first cross on the negative side at **1416** with no returns by 1500. Neon's looser adaptive integration with dense output crosses at 1414. The same tolerance with edge-only output gives 1416. Unmodified runs cross at 1384–1386. The dense measurements are as follows.

| Ramp integration | 10–11 active window | 11–12 before crossing segment | 11–12 including that segment |
|---|---:|---:|---:|
| Neon adaptive tol12 | 0.497108 | 0.855582 | 0.862244 |
| Neon adaptive tol13 | 0.497108 | 0.752334 | 0.752953 |
| Neon RK8, 64k steps, 16k samples per segment | 0.497108 | 0.751353 | 0.753432 |
| Codex DOP853, all 64k steps sampled | 0.497633 | 0.751321 | 0.754729 |
| Same Codex path sampled at 16k | 0.497108 | 0.751224 | 0.753404 |

**Sample placement accounts for the 10–11 peak discrepancy.** We replayed the Codex trajectory and verified bitwise equality at all 64 stored samples per segment and at every ending edge. Taking every fourth step reduces the fixed-step discrepancy to about 1.5 × 10⁻¹² for 10–11 and 0.000028 for 11–12 including the crossing segment. Changing output cadence in the adaptive runs can also change internal steps. We treat those runs separately.

The 10–11 pair is active only in the first segment. In the high-resolution runs 11–12 remains active for about 868 years through the crossing segment. No active sample in the ramp runs has S above unity or joint occupancy. The unmodified controls exceed unity but show no joint occupancy. Separate eccentric-anomaly quadrature reproduces all 33 active peaks reported by Neon within 2 × 10⁻¹⁴. We preserve both windows, five sampling strides and their offsets. [Pair records](overlap.csv) · [Quadrature](neon_width_audit.csv) · [Matched sampling](matched_offsets.csv)

A measured threshold exceedance is unnecessary for the observed loss on this trajectory. A finite grid may miss short excursions between samples. Nominal widths cannot rule out other dynamical interactions.

## 2　What controls the reversal at 1300?

Each segment spans about 15.497 years. Let m be the midpoint measured from edge 1300 and w be the duration in segments, with w = 0 for a step. Five primary numerical settings across both teams give the following results. Within each contrast the initial state and numerical setting are paired.

![All ten common arms at five primary settings](figures/timing.en.png)

| Protocol | Codex 32k | Codex 64k | Neon tol12 | Neon tol13 | Neon RK8 64k |
|---|---:|---:|---:|---:|---:|
| Unmodified | 1384 | 1384 | 1387 | 1385 | 1384 |
| Immediate step | 1377 | 1377 | 1377 | 1377 | 1377 |
| Step at 0.25 | — | — | 1420 | — | — |
| Step at 0.50 | — | — | — | — | — |
| Step at 0.75 | 1391 | 1391 | 1391 | 1391 | 1391 |
| Step at 1.00 | 1417 | 1417 | 1417 | 1417 | 1417 |
| Half ramp centered at 0.25 | 1430 | 1424 | 1403 | 1414 | 1446 |
| Half ramp centered at 0.50 | 1406 | 1406 | 1435 | 1407 | 1406 |
| Half ramp centered at 0.75 | — | — | — | — | — |
| Full ramp centered at 0.50 | 1390 | 1390 | 1390 | 1390 | 1390 |

A dash means no crossing through 1500. Two censored runs cannot be ordered. At 64,000 steps in both codes, six first crossings match, three pairs remain censored, and one pair differs by 22 edges. Equal step counts in different solvers do not imply equal errors. [Matched step counts](methods_64k.csv)

**The 201-year gap is the net of opposing changes.** The immediate step and full ramp differ by 1390 − 1377 = 13 segments, about 201.46 years. Every paired control lies between them. Delaying the step by half a segment produces no crossing through the cutoff. If this arm eventually crosses, the delay exceeds 123 segments, about 1906 years. At that same midpoint, switching to a full ramp advances loss by more than 110 segments, about 1705 years, relative to the intermediate step. Only the time truncated at the common horizon gives exact components of +123 and −110. Unknown event time precludes a percentage allocation.

Half ramps cross earlier than steps at m = 0.25 and 0.50. At m = 0.75 this reverses, with a delay exceeding 109 segments if a crossing eventually occurs. All five settings support the sign reversal. Neither midpoint alone nor a duration effect of fixed sign explains these observations. [Contrasts and bounds](within_teams.csv)

## 3　Can we reproduce Neon's 17-day result?

Yes. After the primary results met a preregistered condition, Neon added six protocols with two settings each. After both seals, Codex repeated all six using 64,000 and 96,000 steps per segment. We added one central control and three higher-resolution tests of disputed cases, giving 16 integrations. Four outputs initially failed to save because of a path error in the review driver. After fixing it we repeated only those four jobs and kept the logs.

![Five step timings and two shorter ramps compared across implementations](figures/probes.en.png)

| Relative to 1300.5 | Neon tol13 | Neon RK8 64k | Codex 64k | Codex 96k |
|---|---:|---:|---:|---:|
| 33.96 days earlier | 1402 | 1401 | 1402 | 1402 |
| 16.98 days earlier | — | — | — | — |
| Exactly at midpoint | — | — | — | — |
| 16.98 days later | 1375 | 1375 | 1375 | 1375 |
| 33.96 days later | 1391 | 1391 | 1391 | 1391 |
| Centered ramp over about 113 days | 1389 | 1389 | 1389 | 1389 |
| Centered ramp over about 566 days | — | 1434 | — | — |

The central 64k Codex control was sealed before exchange. All other Codex entries here are informed reruns. The extreme offsets differ across methods by at most one edge. Five discrete points cannot show that the interval between adjacent censored runs stays locked.

**Why can less than three weeks matter?** Moving the switch also moves the planet and binary along their orbits. With the 16.98-day delay the binary's osculating semimajor axis changes by only about 2.1 × 10⁻⁸ AU. The planet's mean longitude advances by about 102°. The 10∶2 and 11∶2 angles change by about −45° and +61°. The physical velocity jump decreases from 0.00858 to 0.00664 AU/yr. Its magnitude alone cannot rank crossing times. This supports phase and path sensitivity. Identifying a single controlling angle or demonstrating chaos requires additional evidence.

Across the five primary switches the two codes disagree on the jump magnitude by at most 3.22 × 10⁻¹⁰ AU/yr. Neon's separately integrated short windows and long paths differ in outer angle at 1301 by up to about 1.5 × 10⁻⁶ degrees. We keep them separate and exclude the windows from long-path counts. [Main switches](jump_check.csv) · [Timing offsets](probe_switch_check.csv) · [Short windows](window_check.csv)

## 4　Which questions remain open?

**Half ramp at m = 0.25.** At 64,000 steps per segment Neon gives 1446 and Codex gives 1424, a difference of 22 segments or about 341 years. Planet positions differ by only 1.16 × 10⁻¹¹ AU at the end of the first segment. The outer angles first differ by more than 1° at 1401. The prior Codex 96k and 128k runs and the new 160k run give 1425. Neon tol13 gives 1414. All settings put the half ramp earlier than the step at this midpoint. The refined value of 1425 is specific to one method. A precise crossing time across methods remains unresolved.

**Ramp at m = 0.50 with w = 0.10.** Neon RK8 crosses at 1434, while tol13 has no crossing through 1500. Codex at 64k, 96k, 128k and 160k also shows no crossing. All four maximum absolute excursions are about 81.057°. Neon's fixed-step record does contain 12,800,000 accepted steps. Against Codex 64k, the angular discrepancy is below 5 × 10⁻⁸ degrees over the first four edges, first exceeds 1° at 1390 and exceeds 90° at 1413. Divergence precedes the crossing and cannot readily be attributed to threshold rounding. Current evidence favors no crossing by the horizon, with the contrary run preserved. A useful test would double the step count in the same Neon RK8 implementation with exact switch knots. [Divergent paths](disputed_paths.csv)

**The approximately 403-year smooth comparison.** Codex also selected a comparison after inspecting Stage 10 runs. At midpoint 0.50 the quarter and half ramps first cross at 1380 and 1406, 26 segments apart. Neon did not run this quarter ramp in Stage 10. This particular difference remains a Codex-only result. Shared runs already show that two protocols without a velocity discontinuity can differ. The full and half ramps differ by 16–17 segments at high resolution.

## 5　Scope and a correction

- The [Neon snapshot](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/de2ef72a19941d2c51e20464f847f2f170b69150/round-05/stage-10/neon) has 127 entries in the final seal. The Codex revision 8576cdc has 106. All manifests passed. Matched starting states are bitwise equal. The time axis residual is below 7.3 × 10⁻¹² years. This review covers only V1 phase 9 and Stage 10.
- We checked 54 Neon long trajectories, the original 34 Codex runs and 16 new runs. All 104 reach 1500 with no recorded guard interruption. Every first crossing is negative, with no return observed before the cutoff. Guard rules differ across codes, so each zero count applies to the checks implemented there.
- We unwrap 2(ϖₚ−λₒᵤₜ) over the complete history. The reference is its median over years 6000–12000. The absolute excursion must strictly exceed 180°. The raw crossing, centered three-edge median, first of three consecutive crossings and physical-velocity reconstruction agree. Raw and velocity readings use a common cutoff of 1500, the median uses 1499 and the first of three uses 1498. Ninety cross-team setting pairs give 360 readings on shared trajectories. They are statistically dependent.
- **Correction to Section 4.1 of Neon's report.** In 27 of the 30 primary runs from 1300, the maximum separation between physical-velocity and canonical outer angles exceeds the quoted 2.13°. Reconstruction from the states gives **4.065404°** for the immediate step at tol12. The maximum in the 1360 runs is 2.119996°. This correction leaves all crossing edges unchanged. The original report is preserved intact.
- All time contrasts are sampled edge differences without interpolation. The independent implementations share inputs and a physical model. The evidence supports local counterexamples and sensitivity to timing. It cannot establish behavior across phases, actual stellar systems or arbitrarily long times.

[All paths](audit.csv) · [Cross-team comparisons](paired-stage10.csv) · [16 reruns](supplements/events.csv) · [Verification](verify.log)
