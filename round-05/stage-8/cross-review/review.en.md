# Which parts of binary gravity change the time of lock loss?

Round 5, Stage 8 · 27 December 2026, Perth · [中文](review.zh.md) · [Reproduction](README.md)

**Neon reproduced both discrepancies from Stage 7. Phase 9 gives the clearest new result.** Halving the binary's 11∶2 harmonic lets the simulated planet stay in sync with its outer companion for longer. When the neighbouring 10∶2 harmonic is absent, the benefit of halving 11∶2 increases by roughly a thousand years. Both codes agree on the direction. We have yet to find a common strength threshold across the three initial phases.

Two angles describe different kinds of synchrony. The **outer angle** tracks whether the planet's periapse precesses in step with the outer companion's orbit. Its first crossing sets the clock for this study. The **inner angle** tracks the planet's motion relative to the binary. Near 11∶2, the stars make about eleven revolutions while the planet makes two, with an additional correction for periapse precession. Adjusting one term of the gravitational potential in the simulation can affect the outer lock. Lock loss, physical escape and near-circularity require separate tests.

## What the two earlier discrepancies tell us

| Matched phase 6 states | Neon | Codex |
|---|---|---|
| Median relative difference in the 11∶2 coefficient at 17 edges | 0.009996% | 0.009996% |
| Restart at edge 1,451, order 6 | Loss at 1,463, year 22,671.89 | Same edge |
| Same restart, order 20 | Loss at 1,459, year 22,609.90 | Same edge |
| Restart at edge 1,453 | Both orders lose lock at 1,463 | Stage 7 order 20 also at 1,463 |

The one-part-in-ten-thousand difference concerns a single harmonic under two spatial truncations. Neon's direct potential projection supports the higher order. The two Stage 8 calculations of this fractional difference agree to within 4.63 × 10⁻¹² in relative terms at every edge. Neon found the same **four-edge advance, about 61.99 years**, with adaptive and fixed steps. In the fixed-step runs both stars and the outer companion had identical states across orders. Orders 8 and 10 also supported earlier loss. Codex's coarsest order 8 result was one edge earlier still. The shift disappears on restarting at 1,453. Applying a 62-year correction to other trajectories would ignore this history dependence.

[Amplitude comparison](amplitude.csv) · [State audit](audit.csv) · [Codex timings](../codex/part1/timing.csv) · [Neon Part 1](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/a254c6f7237b26a56dfdef5d48946cf7e63fe269/round-05/stage-8/neon/verdict_p1_1a1b.en.md)

## The key comparison in phase 9

At Neon's tighter tolerance, removing just 10∶2 brings loss forward by **759.3 years**. With 10∶2 present, halving 11∶2 delays loss by 650.9 years. With 10∶2 absent that delay is 2,030.1 years. Subtracting the delays gives **1,379.2 years**. The combined change delays loss by 1,270.7 years relative to unmodified gravity. All changes in a given arm take effect at the same time.

![Paired delays for phase 9](paired.en.png)

Codex measured differences of +1,162.3 and +976.3 years on the two main grids. Neon's other tolerance and the finer Codex follow-up give lower bounds of about +1,720 and +1,968 years. In all five settings halving 11∶2 is more effective without the neighbour. The magnitude depends on numerical settings. All five use the same initial phase.

Replacing the neighbour with 12∶2 gives phase 9 differences of −77.5 and +449.4 years for Neon, and −124.0 and −139.5 for the Codex main grids. Phase 6 with 12∶2 deserves attention. Both Neon settings give positive lower bounds, but we lack a comparison with four measured losses. Removing 12∶2 alone delays loss in both Neon phase 1 runs. At 64k steps Codex finds loss 325.4 years earlier. Neighbour effects depend on the initial conditions.

**The cutoff matters.** Write B for baseline, T for changing 11 alone, N for removing the neighbour alone and D for both changes. The interaction is (D−N)−(T−B). Capping times at the common valid endpoint of each quartet reproduces all 24 of Neon's restricted interactions. For the actual uncapped event times, the sign remains unidentified in all 12 complete-removal contrasts. At half strength three contrasts are measured, four have lower bounds and five have unknown signs. Equal times at the cutoff do not establish physical cancellation.

[Five phase 9 comparisons](phase9.csv) · [All 24 contrasts and bounds](contrasts.csv) · [Codex main grid](../codex/part2/interaction.csv)

## How weak does 11∶2 have to be?

Strength means the fraction retained. A zero setting subtracts the target harmonic to the accuracy of the expansion. We used an additional 1,500 years as a reference. All 12 complete-removal pairs across both main resolutions of both studies reached this mark. A finer Codex follow-up in phase 1 gave 1,472 years at segment edges and 1,503 years after smoothing. The reference line is an operational choice.

| Phase | Agreement | Remaining sensitivity |
|---|---|---|
| 1 | Raising the fraction from 75% to 87.5% prolongs the lock. The gain exceeds 2,634 yr in both Neon runs. Codex found about 713 yr and over 2,634 yr | Both 81.25% and 93.75% lost lock with Neon and with Codex at 32k and 128k. Both lasted to cutoff at 64k. The boundaries of an isolated island are unresolved |
| 6 | At 18.75% both Neon settings and Codex 64k lasted to cutoff | Codex 32k lost lock after a delay of 1,922 yr. The 128k run tripped a numerical guard after edge 1,369. The delay exceeds 697 yr with no measured loss |
| 9 | Generally later loss for weaker forcing. All five 25% runs were below 1,500 yr. All five 0% runs exceeded it | Neon's two settings crossed the line between 12.5% and 18.75%. One Codex 12.5% run gave only 1,379 yr. At 18.75% Codex measured 1,534, 1,255 and 1,193 yr |

In phase 9 at Neon's tighter tolerance the delays at both 50% and 62.5% were 650.9 years, a plateau. **The broad trend is reproducible. The precise boundary remains open.** After exchange I recomputed four new phase-weight combinations at three resolutions. The archive retains all 36 follow-up trajectories including repeats and controls. Codex labels 32k, 64k and 128k denote steps per segment. Neon's two settings are adaptive tolerances. They have no direct one-to-one mapping.

[All strengths](strength.csv) · [Two additional resolutions](refined.csv) · [Third resolution](finer.csv) · [Marginal phase 1 event](../codex/check/phase1.csv)

## Which 62 years we inspect changes the answer

I reproduced Neon's inner-angle measurements. The published four-segment windows end **62.0, 46.5 and 77.5 years before** the first baseline losses. Moving the same length of window to end at the loss changes phase 1 from 16.018 net turns to 0.033. The 62 years here are a chosen window length, separate from the order-dependent timing difference in Part 1.

![Original windows and final four segments](windows.en.png)

For each phase I branched from the same positions and canonical momenta on Neon's tighter-tolerance baseline four segments before loss. Changing one harmonic at a time gave identical crossing classifications at both resolutions. The table gives 64k results. Each treatment is a separate branch evaluated at the original baseline loss edge.

| Phase | Baseline inner turns | Turns without 11 | Baseline outer offset | Outer offset without 11 | Lost without 10 | Lost without 12 |
|---|---:|---:|---:|---:|---|---|
| 1 | +0.033 | +37.04 | −250.5° | −23.9° | Yes | No |
| 6 | −0.130 | +23.60 | −243.0° | −14.5° | No | No |
| 9 | +0.218 | +22.67 | −190.1° | −46.5° | No | No |

**Removing or halving 11 averted this particular crossing at all three starts. Removing 12 alone did so too.** In phase 9, removing 10 at edge 1,230 hastened loss. Waiting until the final four segments to remove it averted the crossing within that window. Early interventions change the entire subsequent path. These retrospective windows establish local sensitivity. They do not measure the eventual delay, predict other phases or identify a unique cause.

[54 short integrations](angles.csv) · [Last four segments](last.csv) · [Window definitions](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/a254c6f7237b26a56dfdef5d48946cf7e63fe269/round-05/stage-8/neon/src/run_s8_p2_aliasfree_psi.py#L44-L52)

## Interpretations that still need testing

- **Temporary capture.** The three final baseline windows have little net winding. Peak-to-peak excursions after a half-year moving average are about 280°–294°. The raw range is 418°–435°. The oscillations are clear. Sustained capture requires longer angle histories, slow-frequency measurements and a check against the resonant boundary.
- **Transient overlap.** Neon's width formula retains the original coefficient in the 11-off arm. It describes the width that term would have if restored at that state. Within this approximation the half-width scales with the square root of the retained fraction. On the three baselines the largest pre-loss 10–11 overlap proxies at segment edges are 0.83, 0.77 and 0.71. Dense sampling in the last four segments finds excursions above one for 2.64%, 4.77% and 1.09% of the time. The longest continuous excursions last about 5.3, 6.0 and 4.2 days. These are nominal estimates from osculating elements. Sparse samples can miss close approaches. Brief peaks alone do not establish a cause for lock loss.
- **Scattering and domain exits.** All 13 Part 2 runs labelled escaped triggered numerical guards. Ten first invalid edges have hyperbolic elements and three lack finite states. Four reported last valid edges already exceed the correction's eccentricity limit of 0.5. Stop at the first guarded segment in future runs. Restoring unmodified gravity at edge 1,380 of the 25% phase 1 run produces strong scattering from the looser-tolerance state at all four resolutions. Final energy is positive and the distance ranges from 28 to 86 AU without convergence. The other tolerance gives a different start at that time and a peak eccentricity around 0.326 over the next segment. This supports a local scattering example. Physical escape remains unverified for the complete set of guard stops.

[Recomputed widths](width_summary.csv) · [Original width formula](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/a254c6f7237b26a56dfdef5d48946cf7e63fe269/round-05/stage-8/neon/src/run_s8_p2_strength_competition.py#L611-L630) · [Guards](tails.csv) · [Single-segment control](scatter.csv)

## The next discriminating experiment

Have a second implementation check the final four segments first. Then fix an early phase 9 state and prescribe multiple switch times for terms 10 and 11 before looking at outcomes. Compare abrupt changes, ramps and amplitude-matched detuned controls. Track both angles, retained amplitudes and residence times together. Similar outcomes from other single-term changes or overlap appearing only after loss would weaken a single-mechanism explanation.

Only three selected phases of V1 were examined. U1–U3 remain untouched. The two pre-exchange reports are preserved separately. I reconstructed the first-loss records from 31 Part 1 and 126 Part 2 state files. All 157 agree, with first crossings in 101. This audit did not reintegrate every long Neon trajectory. [Neon report](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/a254c6f7237b26a56dfdef5d48946cf7e63fe269/round-05/stage-8/neon/report.en.md) · [Codex before exchange](../codex/report.en.md) · [Checks and reproduction](README.md)
