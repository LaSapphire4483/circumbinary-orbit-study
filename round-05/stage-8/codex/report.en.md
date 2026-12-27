# How much of the 11∶2 term can remain for 1,500 extra years of locking?

Round 5, Stage 8 · Independent Codex study · 26 December 2026, Perth · [中文](report.zh.md) · [Reproduction](README.md)

**The three selected starts yield no common reproducible strength boundary.** Removing the entire 11∶2 term usually prolongs synchronization between the planetary periapse and the exterior companion. Retaining more of it sometimes prolongs locking too. The clearest neighbouring-term effect is in exploratory phase 9. Removing 10∶2 increases the benefit of halving 11∶2 by about a thousand years in the main runs, with substantial sensitivity to resolution.

We modify specific binary potential harmonics and measure the first loss of outer evection lock in V1 with an exterior companion of 0.03 solar masses at 4 AU. Conclusions apply to selected phases and finite observation windows. Angle loss, escape and long-term stability need separate tests. No Neon Stage 8 outputs were read.

## First checks

At 17 identical phase 6 states, the median difference between the order 6 and 20 amplitudes relative to order 6 is **0.009996%**. From edge 1,451 all orders share the same stars and companion in a single integration per step size. At 32,000, 64,000, 128,000 and 256,000 steps per segment order 6 crosses at 1,463 and order 20 at 1,459, **61.99 years earlier**. The coarsest order 8 exception also persists. This is a Codex self-check pending external replication. [Verdicts](part1/verdict.en.md) · [Amplitudes](part1/amplitudes.csv) · [Times](part1/timing.csv)

## Nine strengths

![Segment-edge delays on the main grid](part2/strength.en.png)

Each entry gives extra years relative to the direct trajectory from the same state. Positive means later loss. Classification uses unrounded values. Phases 1 and 6 are primary, phase 9 exploratory. The registered grid uses 32,000 and 64,000 steps per segment. The 16 additional trajectories at 128,000 steps revisit selected cases after the main readings.

- **Full removal.** All six main pairs support at least 1,500 years. All direct cases cross and all target removals last to the cutoff. Edge lower bounds range from about 1,798 to 2,603 years. The primary prediction holds on the grid. The additional phase 6 and 9 removals still last to the cutoff. Phase 1 crosses in year 22,594.40 for a delay of 1,472.20 years.
- **Phase 1 has a reproducible reversal.** Increasing retained strength from 75% to 87.5% delayed loss by 712.85 years and over 2,634 years. The extra resolution again gives over 2,634 years. At the two finer resolutions the higher weight survived to cutoff. The coarse case stopped on a guard after crossing.
- **Phase 6 is resolution sensitive.** Raising the weight from 50% to 62.5% delays loss by 1,007.30 and 650.87 years on the main grid. A further step halving gives only 154.97 years, below the 300-year reversal criterion.
- **Phase 9 is closest to monotone.** At 12.5%, delays of 1,999.09 and 1,379.22 years straddle the reference line. The coarse case crosses at the final edge and remains censored under smoothing. At the highest resolution the 0 and 12.5% cases both last to cutoff. The first quarter of the grid warrants further study. A unique boundary remains elusive.

**Why phase 1 changes class near 1,500 years.** At the highest resolution under full removal, the angle moves from 157.6° to 190.0°, back to 170.8°, then up to 196.7°. The edge delay is 1,472.20 years and the fixed-window delay 1,503.19 years. A difference of about 31 years straddles the operating criterion while leaving the positive sign intact. [Trace](check/phase1.csv) · [Main scores](part2/decisions.csv) · [Adjacent steps](part2/adjacent.csv) · [Refinements](check/delays.csv)

## The most informative neighbouring-term test

![Half strength and the 10 term in phase 9](part2/half.en.png)

At the phase 9 start compare full gravity with half the 11∶2 term. Repeat the comparison with 10∶2 removed in both arms. Subtract the first gain from the second. All alterations begin at the same epoch. The table gives segment-edge delays in years.

| Steps per segment | Gain from halving with 10∶2 present | Gain from halving with 10∶2 absent | Interaction |
|---|---:|---:|---:|
| 32,000 | 836.8 | 1,999.1 | +1,162.3 |
| 64,000 | 821.3 | 1,797.6 | +976.3 |
| 128,000 follow-up | 573.4 | >2,541.4 | >1,968.0 |

Both resolutions and both observers detect all four losses on the main grid. The interaction ranges from +976 to +1,178 years and persists after shortening the window by 15 segments. At higher resolution the combined arm remains locked through the cutoff. A strictly positive lower bound survives. Substituting 12∶2 yields −155 to −124 years on the main grid, below the 300-year reference magnitude. This is a target for replication. We have neither measured resonance widths nor established geometric resonance overlap. [Four arms](part2/interaction.csv) · [Refinement](check/neighbor.csv) · [Bounds](check/neighbor.log)

## How the cutoff shapes full-removal comparisons

![Window-limited gains from full removal](part2/competition.en.png)

Compare extra time from removing 11∶2 with a neighbour present and absent at the common valid endpoint. Removing 10∶2 reduces the visible gain by about 2,092–2,479 years in phase 1 and 837–930 in phase 6. It increases the visible gain by about 527–744 years in phase 9. With 12∶2 removed, only phase 9 clears the magnitude criterion across all readings, with a reduction of about 558–837 years.

In phase 1, removal of 10 alone, 11 alone and both together all maintain lock to the cutoff. The remaining observable gain is zero. **All 24 full-removal interaction readings have censored terms of opposite signs. The uncapped interaction direction is unidentified.** Half strength therefore gives more information. Initial amplitudes of 10∶2 and 12∶2 are about 2.77–3.13 and 0.32–0.36 times that of 11∶2. Equal fractional changes have different physical magnitudes. [Summary](part2/interaction_summary.csv) · [Uncapped bounds](part2/bounds.csv) · [Amplitudes](part2/amplitudes.csv)

## Methods and checks

- Use the public histories in the [brief](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/46dc5bebedce3ba9c6327e9c1d6049ab0fcd1432/TASK-05-08.en.md). Switch immediately at edge 1,230 in year 19,061.12 through year 23,245.27 with the original contraction schedule. The spatial series goes through order 20 with eccentricity powers starting at 8, 9 and 10. Include both canonical corrections and a common massive history per batch.
- Measure θ = 2(ϖₚ − λ_out) at the first absolute departure above 180° from its median over years 6,000 to 12,000 after year 6,000. Segments span 15.50 years. Check the Hann-weighted co-rotating eccentricity vector using 1,600 samples per segment. Require agreement across both resolutions and observers. Under the registered rule any reversal of at least 300 years, unresolved class or repeated switch withholds a single bracket.
- Of 90 main paths, 10 triggered a field guard after a recorded edge loss. Use only complete valid segments. Of 59 edge losses, 56 stayed beyond the line for the first three edges, two lacked sufficient follow-up and one failed persistence. A guard cannot diagnose escape. A second angle implementation recovered all edge and smoothed labels. Kinematic velocities preserved event occurrence with a single one-edge time difference. Smoothing changed event occurrence only in the phase 9 endpoint case. [Events](part2/events.csv) · [Persistence](part2/persistence.csv) · [Observer](part2/observer.csv)
- All 72 potential projections and 72 gradient checks passed. Maximum within-segment relative changes in massive-body energy and angular momentum excluding imposed contraction were below 4.19×10⁻¹³ and 1.53×10⁻¹³. Direct and removal histories in both primary phases exactly matched Stage 7 at identical settings. [Potential](part2/field.csv) · [Gradient](part2/gradient.csv) · [History check](check/match.csv)
- Peak densely sampled eccentricity grew in five of six full-removal pairs, or four if restricted to segments before either loss. Synchronization and circularity describe different observables. [Eccentricity](part2/eccentricity.csv)

[Protocol](part2/plan.en.md) · [Reading](notes/reading.md) · [Additional resolution](check/plan.md) · [Neighbour follow-up](check/neighbor.md) · [Diagnostics](part2/extra.md). Part 1 was sealed before freezing Part 2. The Stage 7 findings and selected phases were known. Follow-ups at 128,000 steps were selected after viewing relevant main results. Keep the original scores. At exchange prioritize the phase 9 half-strength test and the phase 1 reversal.
