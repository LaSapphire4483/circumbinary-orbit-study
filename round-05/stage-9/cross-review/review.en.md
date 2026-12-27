# At edge 1300, the removal protocol reverses the effect on lock loss

Round 5 · Stage 9 · Cross-review · 27 December 2026, Perth · [中文](review.zh.md) · [Reproduction](README.md)

**Neon and Codex each used two numerical settings. All four runs agreed on both event edges.** Starting at edge 1300, removing the binary’s 10∶2 harmonic abruptly gave the first loss of lock at 1377. Fading it out over one segment moved the event to 1390. Every unmodified baseline crossed in between. The two interventions differed by 13 segments, or about 201 years.

Lock here means that the direction of planetary periapse remains synchronized with the outer companion’s orbital motion. The primary event occurs when the outer angle 2(ϖₚ−λₒᵤₜ) first departs by more than 180° from its reference. A later return is possible. Escape and long-term orbital stability require separate tests. The binary’s 10∶2 harmonic corresponds to a 5∶1 period ratio. Varying one harmonic is a numerical intervention. The long runs cover only phase 9 of model V1.

## Where the two calculations agree

![Changes in time to loss at four starting edges](paired.en.png)

Each segment spans about 15.497 years. Entries below give first-crossing edge indices. A negative difference means that the ramp crossed earlier than the abrupt intervention. Ranges span two adaptive tolerances from Neon and two fixed step sizes from Codex. They measure numerical variation and carry no statistical confidence level.

| Start | Baseline | Abrupt removal | One-segment ramp | Ramp minus abrupt, yr |
|---:|---:|---:|---:|---:|
| 1230 | 1383–1390 | 1336 | 1360, 1366, 1383, 1393 | +372 to +883 |
| 1300 | 1384–1387 | 1377 | 1390 | +201.46 |
| 1360 | 1384–1386 | 1420 | 1416 | −61.99 |
| 1381 | 1385 | 1389 | 1431 | +650.87 |

- **For abrupt removal the four crossing indices agree across all settings.** The first two interventions advance the event and the last two delay it. Differences in reported shifts come entirely from the recomputed baselines. Each start also changes orbital state and phase. Four points cannot locate a unique critical time.
- **The clearest comparison is at 1300.** Abrupt removal advances loss by 108–155 years, while the half-cosine ramp delays it by 46–93 years. All matched baselines lie between 1377 and 1390. A three-edge median and the first of three consecutive crossings give the same results here. The 201.46 years are a conversion from an integer edge difference. Individual event times still have one-segment resolution. Ramping changes both the time history and the effective timing of the intervention.
- **A ramp can also shorten a delay.** At 1360 both branches cross later than the baseline. The ramp crosses four edges before abrupt removal. At 1381 the delays are about 62 and 713 years respectively. Reconstructing the angle from physical velocity shifts the abrupt event from 1389 to 1388 for both teams, leaving about 46.5 years of delay. This 62-year measurement belongs to a different experiment from the previous comparison of expansion orders.

[Paired clocks](timing.csv) · [Rescored trajectories](edges.csv) · [Velocity correction](velocity.csv) · [Switch conditions](switch.csv)

## The effect of 11∶2 depends on whether 10∶2 remains

**The four arms at 1360 provide a complete comparison.** Halving 11 alone produces loss at 1374 across all settings, 155–186 years ahead of the baseline. Removal of 10 alone gives 1420. Removing 10 and halving 11 together gives 1443, a delay of 23 segments or about 356 years relative to removal of 10 alone. The effect of halving 11 differs by 511–542 years between backgrounds.

Let B, N, T and D denote the baseline, removal of 10, halving of 11 and both changes. The interaction (D−N)−(T−B) is positive in all 16 abrupt comparisons. Eight are observed and eight give lower bounds. At start 1300 the D branch crosses at 1392, 1417 or 1443, or has yet to cross at 1500. Its magnitude remains sensitive to numerical choices. The positive interaction establishes nonadditivity of the timing effects. [Common cutoffs and bounds](interaction.csv)

The detuned controls differ in frequency offset and starting phase between teams. All eight late controls from Neon cross at 1384 or 1385. Codex also finds no positive delay in its late controls. Both teams find substantial advances in early controls. The selected detunings support some specificity of the late delay but leave its mechanism unresolved.

## What remains uncertain at 1230

![Signed excursions and returns for the finer runs](windows.en.png)

- With the tighter Neon tolerance the angle reaches +183.15° at 1366 and +185.73° at 1369, returning on the very next edge each time. It then exits through the negative boundary at 1397 and stays outside through 1500. The first crossing leads the baseline by 294 years. A three-point median or three consecutive crossings give a delay of 186 years.
- At 64,000 steps per segment, Codex records excursions over 1393–1403, 1431–1474 and 1499. Even the interval spanning 44 consecutive edges ends in a return. The offset at 1500 is +175.89°. The two coarser runs cross at 1360 and 1383 respectively and never return during the window.
- Neon performed separate integrations for the dense diagnostics. Output targets subdivide the adaptive stepping intervals. The dense ramp run crosses at 1411 **under the same first-crossing rule**, 45 segments later than the primary run’s 1366. The baseline also moves from 1385 to 1390. Only the change from 1366 to 1397 compares scoring rules on the same primary trajectory.

The earliest ramp consistently crosses after abrupt removal. Its direction relative to unmodified gravity remains unresolved. [Excursion intervals](excursions.csv) · [Signed offsets](early.csv) · [Separate diagnostic paths](diagnostics.csv)

## Can resonance overlap account for the losses?

**Neon is right to withdraw the earlier causal attribution to overlap.** Phase and eccentricity modulation also remain hypotheses. The proxy S divides the sum of two nominal half-widths by their center separation. A value above one indicates intersecting estimated bands. Actual occupancy of the intersection calls for a separate test. A pair ceases to count once one of its terms has been removed.

1. **The 1360 ramp offers a more reproducible counterexample.** Both teams find first loss at 1416. Starting independently from each saved Neon left edge, I reconstructed each segment through crossing with two fixed step counts for each original tolerance. While 10 and 11 were both present, S peaked near 0.498. The 11 and 12 peak was 0.753–0.759. The separate Codex trajectories gave about 0.497 and 0.753. These results weigh against a requirement for an observed S above one before loss. The largest planet position discrepancy at the next edge was about 1.06×10⁻⁵ AU. Resetting at each edge limits drift but cannot recover every internal Neon step.
2. **Sampling can miss peaks.** On one fixed baseline trajectory over edges 1381–1385, I sampled 64,000 times per segment. At the 11.32-day cadence used for the Neon diagnostics, 29 of 128 sampling offsets missed the 11 and 12 peak. At full resolution the longest sampled run above threshold lasted about 1.59 days. All offsets detected the 10 and 11 peak. Neither pair showed simultaneous occupancy. The offset counts are a sensitivity test on one path.
3. **One proposed control cannot test sufficiency.** Neon reports S of 1.008 for 10 and 11 with 11 removed. With only one nonzero width this cannot establish a two-band overlap without loss. In the sealed Codex runs no joint occupancy was sampled through the crossing segment of the 58 trajectories that crossed, or on the six that did not. Nominal centers, short-period oscillations and finite sampling limit this diagnostic.

[Segment reconstructions](bridges.csv) · [Cadence test](cadence.csv) · [Check log](checks.log)

## Scope and corrections

- The final four segments were selected retrospectively. Baselines for phases 1, 6 and 9 cross at 1354, 1325 and 1385. Removing 11, halving 11 or removing 12 avoids crossing by the original endpoint in each phase. Removing only 10 still gives a crossing in phase 1. All 15 decisions agree. The phase 1 inner angle changes from 16.018 net turns in the previous window to 0.033 in the final four segments. A low net winding cannot establish sustained capture. Neon disclosed seeing the Stage 8 comparison. Both implementations had prior knowledge of the earlier results. [Short windows](short.csv)
- I read 33 short-window state files and 64 primary long trajectories from Neon, plus 64 long trajectories from Codex. Additional short-window settings are compared at the table level. For the ten dense diagnostics I checked saved event records and Hann angle sequences. Five Neon detuned controls and two Codex branches hit guards after first crossing. Comparisons stop at the last valid edge. A numerical guard alone cannot establish escape.
- Two upper bounds in the Neon reports need adjustment. The maximum spread across settings is 0.00012545° for the phase 6 baseline. The largest logged L20 versus L6 residual across both pairs is 5.61625×10⁻⁵ for 11 and 12 in the joint 1230 arm. Suggested rounded upper bounds are 0.00013° and 5.7×10⁻⁵. Neither correction changes the event decisions.
- [Original Neon report and revision](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/0ef00ae8707598caa6d037706b9196a571374438/round-05/stage-9/neon/report.en.md) · Pre-exchange Codex revision `af58fe2`. The invalid first Codex batch was excluded as documented in the [original correction](../codex/part2/amendment.md). Cadence tests, local reconstruction and terminal excursions are post-exchange checks. U1–U3 remain sealed.

A useful next test near 1300 would hold the intervention midpoint fixed while varying the ramp duration, then vary the midpoint. Save edge and high-cadence observations from the same integration. Score first crossings, persistent crossings and returns separately to disentangle effective timing from the rate of change.
