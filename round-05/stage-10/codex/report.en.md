# Two smooth fades at the same midpoint yield losses about 403 years apart

Round 5 · Stage 10 · Codex independent study · 27 December 2026, Perth · [中文](report.zh.md) · [Reproduction](README.md)

**The earlier 201-year gap mixes a shift in timing with a change in duration.** A timing-only explanation fails at matched midpoints. Two smooth interventions both removed half of the 10∶2 term at 1300.5. A fade lasting about 3.87 years advanced the crossing by about 62 years relative to the baseline. A fade lasting about 7.75 years delayed it by about 341 years.

The 10∶2 term is one periodic component of the inner binary's gravity. This diagnostic intervention retains 11∶2, 12∶2 and all other terms. Loss refers to a departure from synchronization between planetary periapse and the outer companion. Escape and long-term stability require separate evidence. The calculations use only V1 phase 9. No Neon Stage 10 data were exchanged.

## First check at 1360

Free runs beginning at 1360 reached 1500. The baseline first crossed at 1386 and the one-segment ramp at 1416 at both numerical resolutions. Each segment continued from the preceding state on its own trajectory. Edge angles and nominal widths came from the same integration.

Let S equal the sum of two nominal half-widths divided by center separation. During the ramp the 10 and 11 pair peaked near 0.498 while both remained present. The pair was excluded after 10 vanished. For 11 and 12 the peak was about 0.751 before the crossing segment and 0.755 including it. Neither pair exceeded one or showed joint occupancy by the planet. In the baseline both pairs exceeded one without observed joint occupancy.

**The counterexample reproduced.** These trajectories challenge a requirement for an observed threshold exceedance before loss. Nominal centers, fast oscillations and finite sampling limit inference about physical overlap. [Verdict](part1/verdict.en.md) · [Pair measurements](part1/widths.csv) · [Replication](notes/previous.csv)

## Decomposing the 201-year difference at 1300

Every branch shares the state at 1300. Each segment spans about 15.497 years. The midpoint denotes the time of a step or the instant when the half-cosine fade has removed half the term. The primary event is the first edge at which the unwrapped outer angle 2(ϖₚ−λₒᵤₜ) departs by more than 180° from its median over years 6000–12000.

![First crossings by midpoint and duration](part2/timing.en.png)

All earlier event indices reproduced. Immediate removal crossed at 1377, the baseline at 1384 and the full ramp at 1390. The new intermediate comparison delays the step until 1300.5. This arm never crossed through 1500 at either resolution. Its largest absolute displacement was only 79.82°.

| Change in sequence | Observation |
|---|---|
| Delay the step by half a segment, about 7.75 years | From 1377 to beyond 1500, a delay over 1906 years if loss eventually occurs |
| Keep the midpoint at 1300.5 and use a full-segment fade | Loss at 1390, at least about 1705 years earlier than the delayed step |
| Direct comparison of the full fade with immediate removal | 13 segments later, about 201.46 years |

Time in lock truncated at the common cutoff gives +123 and −110 segments, leaving a net 13. The actual loss time for the intermediate arm is unknown. These observations do not assign causal percentages. This decomposition depends on the order of changes. Event resolution is one segment. [Decomposition and bounds](part2/decomposition.csv) · [All comparisons](part2/paired.csv)

## Two smooth changes can reverse the effect

![Two continuous fades and a step at the same midpoint](part2/traces.en.png)

| Half removed at 1300.5 | First crossing | Relative to baseline |
|---|---:|---:|
| Instantaneous | None through 1500 | Beyond window |
| 3.54 days | None through 1500 | Beyond window |
| About 0.484 years | None at 32,000 steps, 1427 at 64,000 | Resolution sensitive |
| About 3.87 years | 1380 | About 62 years earlier |
| About 7.75 years | 1406 | About 341 years later |
| About 15.50 years | 1390 | About 93 years later |

The quarter-segment and half-segment ramps integrate to the same coefficient removal over the first segment. Both begin with zero physical velocity jump. At edge 1301 their outer angles differ by only 0.092°, eccentricities by about 0.000012 and 11∶2 angles by about 0.020°. Their first losses differ by 26 segments, about 402.92 years. The first crossing, centered median, three consecutive edges and physical-velocity clocks agree at both resolutions. The individual protocols were registered. **Their direct comparison was selected after seeing the outcomes** and deserves independent replication by Neon.

An instantaneous velocity jump is therefore unnecessary for this sign change. Equal integrated coefficients do not imply equal force or energy transfer. The shortest ramp and the step both remain inside through the cutoff, so their eventual time difference is unidentified. [Smooth pair](part2/smooth_pair.csv) · [Switch records](part2/switch.csv)

## The sign also varies with midpoint

Compared to a step at the same midpoint, half-segment ramps give earlier crossings at 1300.25 and 1300.5. At 1300.75 the step crosses at 1391 while the ramp remains inside through 1500. Both resolutions support this change of sign. The five abrupt switches sample different angles and orbital states. These tests leave phase, eccentricity and prior evolution coupled.

## Verification and limits

All 30 registered trajectories at the two starts reached 1500 without guards. The primary runs used 32,000 and 64,000 steps per segment. Four clocks agree on each run and no crossing branch returns by cutoff. Energy and angular momentum of the massive bodies vary by less than 2×10⁻¹² in relative terms within each gravitational leg. Independent quadrature and numerical differentiation at five switch positions agree with both Cartesian derivative blocks to better than 6×10⁻¹⁰ in relative norm. Ten comparable runs match the Stage 9 edge states exactly. These are internal checks by the same researcher.

[Timing plan](part2/plan.md) · [Literature and alternatives](notes/reading.md) · [Events](part2/events.csv) · [Threshold margins](part2/verification.csv) · [Force checks](part2/force_check.csv)

**Post hoc refinement.** Two of the 13 timing protocols differed between the original resolutions. I repeated just these two at 96,000 and 128,000 steps per segment. All four reached the cutoff. The roughly 0.484-year ramp at 1300.5 crossed at 1428 in both reruns. The half-segment ramp centered at 1300.25 gave 1430 and 1424 originally and 1425 in both finer runs. The finer results favor these two indices. The original disagreement remains in the record, and trajectories after loss still differ. [Refinement plan](sensitivity/plan.md) · [Four resolutions](sensitivity/events.csv)

One independent test would hold the midpoint at 1300.5 and check whether the quarter- and half-segment fades put loss on opposite sides of the baseline. A further mechanism test could vary the ramp shape at fixed midpoint, duration and integrated coefficient while following the 11∶2 inner angle before the paths diverge. A single initial phase cannot supply a probability for other systems.
