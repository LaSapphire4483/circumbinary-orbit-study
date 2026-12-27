# When does removing 10∶2 change the outcome on the same orbit?

Round 5, Stage 9 · Independent Codex study · 27 December 2026, Perth · [中文](report.zh.md) · [Reproduction](README.md)

**On the simulated phase 9 orbit, abrupt removal of 10∶2 advances lock loss at the early starts and delays it at the late starts.** At edge 1,300 even the manner of reaching the same final strength reverses the response. Abrupt removal advances loss by about 108 years. Gradual removal over one segment delays it by about 93 years. The difference is about 201 years. Both resolutions and all four timing diagnostics support the reversal at that start.

The outer evection angle measures whether the planet's periapse precesses in step with the outer companion's orbital motion. The binary's potential contains many harmonics. The 10∶2 component corresponds to a 5∶1 period ratio. We adjust individual terms as diagnostic interventions. Each segment spans about 15.50 years. First loss of synchrony, escape and long-term orbital stability are separate questions.

## A known-target check of the last four segments

I used fixed-step eighth-order DOP853 to advance the full canonical equations with my existing Stage 8 coefficients and field. The three selected phases, two resolutions, earlier baselines and five final-window branches yielded 36 records. Every first-crossing result matched. In phase 1 the inner angle turned about 16 times in the earlier window and just 0.033 times net in the last four segments. Removing 11, halving 11 or removing 12 averted the archived crossing at all three starts. Removing 10 still left a crossing in phase 1, with none yet in phases 6 or 9.

I knew the previous results. These retrospective windows end at the archived losses. Part 2 prespecified four starts and followed their subsequent evolution. [Part 1 verdict](part1/verdict.en.md) · [Individual checks](part1/compare.csv)

## Edge 1,300 gives the clearest test of switching protocol

![Intervention timing on one orbit](part2/timing.en.png)

All starts come from one unmodified V1 trajectory, retaining the full prior history. Each baseline is reintegrated from the same positions and canonical momenta as its treatments. Gradual removal follows a raised cosine over one segment. The detuned control retains the natural 10 term and adds a frequency-shifted perturbation of matched amplitude. Entries are years relative to the corresponding baseline at 32,000 and 64,000 steps per segment, respectively. Negative values indicate earlier loss.

| Start | Abrupt removal of 10 | Ramped removal of 10 | Detuned control |
|---|---:|---:|---:|
| 1,230 | −821.3 / −836.8 | −93.0 / +46.5 | −619.9 / −635.4 |
| 1,300 | −108.5 / −108.5 | +93.0 / +93.0 | −263.4 / −263.4 |
| 1,360 | +526.9 / +526.9 | +464.9 / +464.9 | −247.9 / −247.9 |
| 1,381 | +62.0 / +62.0 | +712.9 / +712.9 | −15.5 / −15.5 |

- **Abrupt change.** The successive signs are earlier, earlier, later and later. The largest delay occurs at 1,360. At 1,381 the planet stays in lock for four additional segments. Kinematic and segment-centred readings give about 46.5 years there with the same sign. This four-segment difference is separate from the spatial-order test in the prior stage.
- **Gradual change.** At 1,300 the abrupt and ramped branches cross at 1,377 and 1,390 against baseline 1,384. The three-edge persistence and velocity checks reproduce the same edges. The smoothed observer gives an advance of about 93 years and a delay of about 108. At 1,230 the ramp changes sign under refinement. A slower switch does not consistently protect the lock.
- **Detuned control.** Loss comes earlier at all four starts. A perturbation of comparable size can also hasten early loss. At the two later starts the sign differs from actual 10 removal. This tests just one detuning.

![First crossings following early and late changes](part2/traces.en.png)

The two baselines restarted at 1,230 differ from the archived first loss by four and five segments. At 1,381 they recover the archived edge. All comparisons use same-start rerun baselines. Time, phase and orbital state vary together along this single reference trajectory. Four starts cannot locate a precise transition or identify which state variable matters most. [Events](part2/events.csv) · [Pairs](part2/pairs.csv) · [Direction checks](part2/directions.csv) · [Ramp minus step](part2/ramp.csv)

## Joint effect of 10 and 11

Compare the gains from halving 11 with 10 absent and present. Let B denote the baseline, N removal of 10, T halving of 11 and D both. A positive (D−N)−(T−B) means that removing 10 increases the gain from halving 11. Both changes in the joint arm begin at the designated start.

At 1,360 all four loss times are measured. Halving 11 alone advances loss by about 186 years. Without 10, halving 11 instead adds about 356 years. The difference is about +542 years. The ramped interaction stays positive at about +372 years. Across four starts, two protocols and two resolutions all 16 edge-based interactions are positive. Ten are measured and six are lower bounds. At 1,230 the abrupt lower bounds are roughly +1,953 and +1,674 years. Ramped values are only +201 and +62 years. At 1,300 the abrupt interaction differs by about 403 years between resolutions. Magnitudes remain sensitive. [Factorial contrasts and bounds](part2/interaction.csv)

## Does resonance overlap explain the loss?

**The evidence remains insufficient.** Widths now scale with the actual retained coefficient. Removed terms are excluded from their pair's overlap test. We ask both whether nominal bands intersect and whether the planet's instantaneous semimajor axis lies in that intersection.

- Across 58 branches with observed losses, neither pair recorded simultaneous occupancy before or during the first-loss segment. The 10–11 pair had no joint samples anywhere in the valid data. The 11–12 pair had two samples on one dual-ramp branch after loss. Measuring at every step in the same two segments gives 19 joint samples. A domain guard later stopped that branch.
- In the 1,381–1,385 baseline window, the 10–11 and 11–12 nominal overlap ratios peak at about 1.45 and 1.07. Sampling every step still finds no simultaneous occupancy. A centred average of the elements over one reference planetary period lowers the peaks to about 0.54 and 0.35. Evaluating widths at nominal centres yields similar sensitivity. These are post hoc measurement checks.
- Nominal centres omit effects such as precession. Osculating elements contain fast variations and finite samples can miss shorter events. A single geometric explanation now looks less convincing. Slow angles and dynamical boundaries need independent tests.

[Widths](part2/width.csv) · [Dense check](part2/geometry.csv) · [Post-loss samples](part2/tail.csv) · [Potential projection](part2/projection.csv)

## Data quality and next test

Of 64 Part 2 tracks, 58 crossed and six reached cutoff without a crossing. Two triggered numerical guards after loss with last valid edges 1,443 and 1,493. These are not counted as physical escapes. Kinematic velocity moved four events by one segment without changing event status. Inner-angle increments over 11,600 valid segments agree with endpoint phases to 7.3 × 10⁻¹³ rad. Maximum relative within-segment changes of massive-body energy and angular momentum stayed below 1.8 × 10⁻¹² and 5.2 × 10⁻¹³.

The initial Part 2 dense-output routine wrote beyond its buffer. That batch was discarded in full. After correction and boundary and state checks all integrations restarted from the original inputs. Six jobs in the corrected batch reached the runtime limit and resumed from saved checkpoints, preserving the original data exactly. Plans, failures and partial outputs are archived. [Correction](part2/amendment.md) · [Integrity checks](part2/integrity.log) · [Part 2 registration](part2/plan.en.md) · [Literature and counterexamples](notes/reading.md)

The most useful replication is the protocol reversal at edge 1,300. Then vary ramp duration symmetrically about a fixed midpoint. The current abrupt and gradual interventions share their start, so their effective half-change times differ by half a segment. Rate and effective timing are still confounded. No Neon Stage 9 material was used. U1–U3 remain sealed.
