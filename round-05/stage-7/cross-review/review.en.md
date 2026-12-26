# Does the 11∶2 harmonic hasten loss of the outer lock?

Round 5, Stage 7 cross-review · 26 December 2026, Perth · [中文](review.zh.md) · [Reproduction](README.md)

**Both calculations support earlier loss of the outer lock when the harmonic is present.** In the same contracting binary model, removing the specified 11∶2 term often prolongs locking by thousands of years. We also have three paths that lose lock after removal. Another integrator can recover each event from nearby saved states. Starting thousands of years earlier gives different outcomes.

Locking here means that the direction of planetary periapse tracks the orbit of the exterior companion. Loss of lock describes an angle. The planet may remain bound. We alter a harmonic involving the planet and the inner binary and observe the outer evection angle.

The angle is θ = 2(ϖₚ − λ_out). We record the first unwrapped offset exceeding 180° in magnitude after year 6,000 relative to the median over years 6,000 through 12,000.

## The two original disputes

| Question | Finding |
|---|---|
| Is the very late phase 7 loss reproducible? | Locally supported. Both Neon tolerances and both Codex step sizes cross on the same side at edge 1,492. |
| Is that outcome predictable from edge 1,230? | Unresolved. The earlier archive contains one such path. Neon's long replays and our follow-ups miss it. |
| Is the WHFast step discrepancy verified? | Yes. Inferring counts from a floating clock underestimated the count. Direct counts pass the analytic check. Historical failures stand. |

**Why three timestamps agree.** Restart at edge 1,488 in year 23,059.31. Each segment spans 15.49685 years. Both Neon tolerances and the two earlier Codex dense replays agree under each sampling rule. A sliding Hann average of the co-rotating eccentricity vector can register a change earlier than a sequence of fixed window centres.

| Observation rule | Neon year | Codex year |
|---|---:|---:|
| Segment edge | 23,121.30 | 23,121.30 |
| Sliding window one segment wide | 23,118.19 | 23,118.19 |
| Fixed window once per segment, dated at its centre | 23,129.04 | 23,129.04 |

I applied the sliding window to the dense Codex records and located the first fixed-window crossing in Neon's table. Neon's archive includes sliding results and sparse state samples. The full dense samples cannot be reconstructed from that archive alone. Local peak eccentricity was about 0.426 with no guard hits. Both canonical and kinematic angle traces crossed to the positive side and ended beyond +496°. [Window comparison](p7_windows.csv)

**Starting in year 19,061.12.** One of my four Stage 6 removal runs lost lock. All four corresponding Neon paths stayed locked. Neon counts 14 long removal variants, with two further compiler checks. None of the 16 lost lock. All 10 direct paths did. The first saved planetary positions after one segment already differ by about 7×10⁻¹¹ AU in the corresponding version. That comparison cannot identify a specific hardware or library cause. [Original pairs](p7_bridge.csv) · [26 rescored paths](p7_rescore.csv)

**Clock.** The 250 records agree exactly on recorded time, step counts, inferred counts and cumulative log stretch at both reset intervals. Rounding sim.t divided by 0.000125 years undercounts one step at each of 91 checks starting at edge 960. At edge 1,224 the actual count is 151,745,123 and the estimate is 151,745,122. Using sim.steps_done times the fixed step reduces the maximum six-point analytic error from 1.802×10⁻⁴ to about 6.38×10⁻⁸. The maximum across 250 is about 7.87×10⁻⁸, below 10⁻⁶. My analytic Kepler tangent calculation differs from Neon's error estimates by at most 6.93×10⁻¹². Neon's IAS15 and reset checks also passed. Attributing a chaotic growth rate needs its own test. [Clock data](clock_crosscheck.csv)

## Two new exceptions and a 62-year discrepancy

Neon found one loss after removal in each of two new phases. The other tolerance remained locked through year 23,245.27 in each case. Neither event triggered a guard. A three-segment median confirms both. Years in the table refer to segment edges.

| Phase and relative tolerance | Direct loss | Removal loss | Delay | My restart 12 segments before loss |
|---|---:|---:|---:|---|
| 1 at 10⁻¹² | 20,982.73 | 22,950.83 | 1,968.10 yr | Both step sizes match |
| 6 at 10⁻¹³ | 20,533.32 | 22,671.89 | 2,138.56 yr | Same side, both 61.99 years early, outside the one-segment band |

**The first phase 6 timing test failed.** The original order 20 calculation starting at edge 1,451 crossed at 1,459. Starting instead at 1,453 and five closer edges recovered Neon's 1,463 at both step sizes. The original failure remains in the record. [First replays](short.csv) · [Restart dependence](horizon.csv)

![Matched restarts with different spatial truncation](order.en.png)

**Returning to the original start and varying the spatial expansion.** The three massive bodies had bitwise identical histories across orders at fixed step size. Entries give the first crossing edge. The order refers to powers of binary separation in the correction. The integration method stayed fixed.

| Maximum power | 32,000 steps per segment | 64,000 | 128,000 | 256,000 |
|---|---:|---:|---:|---:|
| 6, same order as Neon | 1,463 | 1,463 | 1,463 | 1,463 |
| 8 | 1,458 | 1,459 | 1,459 | 1,459 |
| 10 | 1,459 | 1,459 | 1,459 | 1,459 |
| 20, original Codex | 1,459 | 1,459 | 1,459 | 1,459 |

The two order 6 amplitudes agree within a relative 1.6×10⁻¹⁵ at 17 common states from Neon. Projecting the direct point-mass potential numerically over two angles gives a median fractional residual of **0.010%** at order 6 and 5.8×10⁻¹⁴ at order 20. These fractions refer to the **11∶2 amplitude alone**. Truncation is sufficient to reproduce the four-edge timing shift on this short phase 6 path. This does not date an event in nature or explain every long-range difference. [Order trial](orders.csv) · [Direct projection](amplitude.csv)

For phases 1 and 7 both orders and both step sizes recovered the original short-restart edge. From edge 1,230 with immediate removal, **0/12** cases across phases 1, 6 and 7, two orders and two step sizes lost lock before the cutoff. Identical earlier runs were reused. [Matched controls](controls.csv)

## What carries across phases?

![Phase comparison](phase.en.png)

The population here is V1 with an exterior companion of 0.03 solar masses at 4 AU. Phase 7 is reserved for calibration. Neon generates a history per phase with two continuation tolerances. Codex uses two continuation step sizes and two histories each for the primary phases 0 and 15. Neon switches immediately. My sealed study ramps over two segments. These repeats are correlated and cannot be pooled for a natural occurrence rate.

| Common metric | Neon's own histories | Codex sealed references |
|---|---:|---:|
| Loss under direct gravity by the cutoff | 30/30 | 31/34 |
| Loss with half the term retained | 28/30 | 32/34 |
| Loss after removal | 2/30 | 0/34 |
| Positive delay established | 30/30 | 31/34 |
| Direction unresolved | 0/30 | 3/34 |
| Phases with at least 1,500 years supported in every repeat | 10/15 | 13/15 |
| Higher edge-sampled peak eccentricity after removal | 26/30 | 31/34 |
| Higher final eccentricity after removal | 24/30 | 29/34 |

- **Phases 1, 2, 3, 4, 5, 6, 9 and 10** clear the delay threshold on both sides. Five Neon phases have at least one lower bound below the threshold. Some Codex pairs in phases 12 and 15 remained locked in both arms. Neither group found a clear reversal on full removal. My prediction of a new post-removal loss failed in my own sealed sample. Neon's observations leave that score unchanged. [Phase table](phase_comparison.csv)
- **Matched starts.** Both phase 0 histories and the coarser phase 15 history clear the threshold in both repeats on both sides. The finer phase 15 history gives Neon one lower bound of 991.8 years and one unresolved pair. Both Codex pairs are unresolved. Four separate Neon interventions from time zero for phases 0 and 15 all have lower bounds above 1,859 years. [Common starts](same_starts.csv)
- **Half strength shows substantial scatter.** Earlier loss can be established in 11/30 Neon and 11/34 Codex comparisons. Phases 2 and 4 advance by over 300 years at both Neon tolerances. Three weights leave a sharp threshold and resonance overlap unproven.
- **Controls limit specificity.** For phase 1 at the looser tolerance, removing the neighbouring 10∶2 term delays loss by over 2,262 years, exceeding the observed 1,968-year delay for target removal. The Codex phase 9 control also stayed locked twice. Only 8/15 passed my strict control test, a different set from the eight common strong delays. The groups used different shams. Among Neon's 200 late paths, 17 detuned and 3 half-strength paths stopped early. Another 3 detuned paths stopped early in 20 full-duration runs. Direct and removal paths all completed. [Neon pairs](neon_pairs.csv) · [Codex pairs](codex_pairs.csv)
- **Longer locking can accompany greater eccentricity.** From edge 1,230 to the cutoff, the median paired increase in peak eccentricity at segment edges is +0.0339 for Neon and +0.0427 for Codex. Both windows include time after the baseline loss. Long-term safety, escape rates and causal ordering are open questions.

Delay is the removal loss time minus the direct loss time. A direct loss with continued locking after removal gives a lower bound. Two continuing locks leave the direction unknown. Stop at the earlier valid endpoint. Neon's sign-test arithmetic holds under independent equiprobable signs. The shared system, conditional selection and finite window limit interpretation as population evidence.

## Evidence and scope

[Brief](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/61dc54079cc4d14bcac35cdf3cfd314e37dc7c63/TASK-05-07.en.md) · [Neon verdict](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/913f62e24f0f917ac0a2135ea3613ad9dbc79316/round-05/stage-7/neon/verdict_p1_1a1b.en.md) · [Neon report](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/913f62e24f0f917ac0a2135ea3613ad9dbc79316/round-05/stage-7/neon/report.en.md) · [Sealed Codex report](../codex/report.en.md)

All four Neon manifests and the 112-item Codex manifest passed. I rescored Neon's 26 earlier-issue paths, 200 late and 20 full interventions plus 200 Codex paths from Cartesian states. All edge events agree with the archived labels. Fresh integrations were limited to the selected starts above. Follow-ups used knowledge of both outcomes and retain timing failures and guard flags. This work covers V1 only. Reserved systems remain untouched. A useful next check is a second implementation of the matched-order phase 6 experiment at the same start and switch, alongside the phase 1 comparison of the neighbouring and target harmonics.
