# Does the effect of 11∶2 persist when the starting angles change?

Round 5, Stage 7 · Codex independent study · 26 December 2026, Perth · [中文](report.zh.md) · [Reproduction](README.md)

**Removing the modelled 11∶2 term generally prolongs the outer lock in this shrinking system.** In 13 of 15 additional initial phases, all reference pairs show more than 1,500 extra years of synchrony. For the other two phases some full-gravity runs also remain locked through the cutoff. Only eight phases meet the additional requirement that a non-target perturbation cannot give a comparable delay.

These are configurations of one system. Stage 6 phase 7 serves only as a code check. Resolutions, histories and small perturbations are related trials and cannot estimate an astrophysical frequency.

## Which phases resolve the question?

![Paired lower bounds by phase](results/delays.en.png)

| Sample | Full gravity | Half weight | Removed | Sham | Pairs above 1,500 years |
|---|---:|---:|---:|---:|---:|
| Primary phase 0 | 4/4 | 4/4 | 0/4 | 3/4 | 4/4 |
| Primary phase 15 | 2/4 | 3/4 | 0/4 | 4/4 | 2/4 |
| 13 exploratory phases | 25/26 | 25/26 | 0/26 | 20/26 | 25/26 |
| Separate free shadows | 13/16 | 16/16 | 0/16 | 16/16 | 13/16 |

The four treatment columns count unlocks by year 23,245.27. The last column compares removal against full gravity. Of 34 reference pairs, 31 give lower bounds between about 1,581 and 2,541 years. In three pairs both arms are censored. Replacing missing times with the cutoff would give a misleading exact mean.

- **Phase 0.** Four original events occurred in years 21,138–21,386. No removal unlocked before the cutoff. The minimum lower bound is 1,859.6 years. The sham also stayed locked with coarse history and coarse continuation.
- **Phase 15.** Two histories start at identical physical conditions but differ in resolution. Both continuations from the coarser history yield delay bounds over 1,952 years. At both continuation resolutions from the finer history the baseline and removal remain locked, while half weight and sham unlock. Agreement for a fixed restart does not guarantee interchangeable histories. At intervention the [position gap](results/history_gaps.csv) was 0.226 AU relative to the stellar centre and the binary azimuth gap was 0.248 radians. This includes along-track differences and cannot be read directly as an orbit-shape difference.
- **Phase 12** alone in the extension fails to resolve the strong delay at both steps. Full gravity remains locked at the coarser continuation but unlocks in year 21,262 at the finer one. **Phase 9** provides an especially informative control. Direct and half-weight arms unlock at both resolutions. Removal and sham retain lock at both.
- Phases 2, 3, 4, 5, 6, 10, 13 and 14 meet the stricter sham test, all in the exploratory extension. Phases 0, 1, 8, 9 and 11 show strong delays but at least one sham mimics the result. **Neither primary phase meets both criteria.** Exploratory results cannot replace the primary comparison.

![High resolution histories and continuations](results/anchors.en.png)

## Predictions and counterexamples

Both primary phases were predicted to meet the strong-delay rule. Phase 0 meets it. Phase 15 is unresolved. I also predicted at least one removal event. None of 34 references or 16 shadows unlocked after removal, **rejecting that prediction over this observing interval**. The earlier phase 7 exception used another integrator and immediate switching. This study does not rescore it.

[Shortening the horizon after scoring](results/cutoff.csv) to edge 1,475 (year 22,857.85) leaves only 17/34 with edge-based bounds over 1,500 years. A longer horizon makes lower bounds more informative. It cannot establish permanent locking.

## Does longer synchrony imply a rounder orbit?

All 34 references reached higher densely sampled peak eccentricity after removal, with a median paired increase of 0.0346. Primary median peaks rose from 0.328 to 0.374 and exploratory median peaks from 0.322 to 0.361. These intervals include time after baseline unlock.

[Additional checks](results/peak_pairs.csv) show increases in 34/34 for segment-smoothed co-rotating peaks, 31/34 using edge velocities and 28/34 for dense sampling strictly before the earlier paired unlock. Continued outer synchrony can accompany higher eccentricity. These tests do not establish long-term safety or the cause of the eccentricity change.

## Numerical checks and scope

All 34 batches finished 270 segments for 200 planetary trajectories in about 397 wall seconds, inside 12 minutes with no guard failures. All four matched primary continuations reproduce their earlier direct and massive states exactly. Both program widths reproduce the calibration segment of phase 7. The 55 potential projections, 126 gradient tests and ten-orbit circular limit passed. [Field checks](field.log) · [Integration checks](results/checks.csv)

Excluding prescribed contraction half-kicks, the maximum segment relative changes in massive-body energy and angular momentum were about 2.38×10⁻¹¹ and 1.68×10⁻¹³. Over the first 28 segments the largest relative precession shift was 0.309% of outer mean motion. Mean semimajor axis changed by at most 0.022% relative to direct. Long-run frequencies can still diverge.

A second nonsingular longitude implementation reproduced edge and smoothed scores for all 200 trajectories. Smoothing preserved classification with timing differences of at most half a segment. Kinematic velocities preserved classification with differences up to one segment. [Second observer](results/observer.csv) · [Verification](audit.log)

The priority after exchange is independent replication of the phase 9 sham, phase 12 resolution change and the two phase 15 histories, plus a common later endpoint for censored cases.

## Design

The outer companion has 0.03 solar masses at 4 AU. The two equal stars total one solar mass and contract on a prescribed schedule. The massless planet has a nominal semimajor axis near 0.30 AU. A phase index changes several starting angles together.

**Two frequencies.** The inner binary turns roughly 11 times while the planet makes two revolutions. We change only the term with argument 11Mₚ + 2ϖₚ − 2φ_b, with φ_b the instantaneous binary azimuth. The observed synchrony is between planetary apsidal precession and the outer orbital motion. This experiment does not establish sustained libration of the inner angle.

**Four paired arms.** Intervene from year 19,061.12 with a two-segment ramp, ending in year 23,245.27. Full, half, removed and sham arms share the exact driving bodies within a run. The sham retains the target and adds a k=10 term matched in mean-anomaly derivative amplitude. The [Stage 6 canonical field](extra/extended.c) retains multipoles through order 20 and uses implicit midpoint corrections every four steps. The [protocol](protocol.en.md) lists validity limits and stops. This is a computational intervention.

**Two tiers.** Each primary phase has two histories from the same physical start generated at 32,000 and 64,000 steps per segment. Both restart resolutions are crossed with both histories. Free shadows originally displaced by ±10⁻¹⁰ AU along x provide sensitivity checks. The other 13 phases each use one Stage 2 WHFast history with a 0.000125 yr step, restarted at 16,000 and 32,000 steps per segment. The [clock correction](clock-note.md) uses the original scheduled integer counts. Phase 7 was a code check only.

**Endpoint.** Unwrap θ = 2(ϖₚ − λ_out) at edges about 15.50 years apart. The first deviation above 180° after year 6,000 relative to the median of years 6,000–12,000 defines unlock. Hann-weighted co-rotating eccentricity vectors from 1,600 samples per segment give a second estimate at segment centres. For an unlocked baseline and censored removal, delay has a lower bound. Double censoring leaves the direction unknown. Strong delay requires all reference pairs to exceed 1,500 years using both scores. Specificity additionally requires all shams to unlock with smaller absolute timing changes than the target delay or bound.

## Reproduction

[Instructions](README.md) · [Protocol](protocol.en.md) · [Pairs](results/pairs.csv) · [Phase summary](results/phase.csv) · [Events](results/events.csv) · [Observer check](src/audit.py) · [Scope](notes/context.md)

The plan and integration code were sealed on 26 December 2026 at 20:32:23 Perth time in local commit 67dd98a. Earlier histories and Stage 6 material were known. Alternative longitude reconstruction, velocity scoring and distances between histories are internal checks. Independent comparison with Neon is pending.
