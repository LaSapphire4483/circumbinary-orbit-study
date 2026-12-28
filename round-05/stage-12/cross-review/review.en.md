# How precisely can we locate the first crossing with a shared ephemeris?

Round 05, Stage 12 · Private cross-review · 27 December 2026, Perth　|　[中文](review.zh.md)

**For phase 9 the best-supported reading is a negative crossing at edge 1423. One ordinary binary64 calculation gives 1424.** With the binary and outer companion prescribed, both teams independently propagated the test planet. Compensated and extended arithmetic support 1423. The later trajectories still diverge substantially.

The **positive crossing at 1477** is confirmed in both the old states and the replay of the original implementation. The **roughly 248-year shape effect** also survives an independent implementation. These are different levels of replication.

## Definitions and scope

An edge is a sample at a global segment boundary, with H approximately 15.497 years. We unwrap twice the difference between the planet's longitude of periapsis and the outer companion's mean longitude over the full history. We subtract the median from years 6000 through 12000. T is the first edge after year 6000 strictly outside ±180°. The sign identifies which side was crossed. Re-entry into that band is a return.

“Loss of lock” here describes this outer-angle diagnostic. A crossing alone cannot establish escape or loss of the 11∶2 resonance. The intervention smoothly removes only the 10∶2 term. All conclusions are conditional on V1 phase 9 and this time horizon.

## 1　Two distinct events at 1477

| Stage 11 conditions | 1476 | 1477 | 1478 | Outcome by 1500 |
|---|---:|---:|---:|---|
| 128k, compensate massive bodies only | +174.87° | +207.52° | +198.04° | First positive crossing, no return |
| 128k, compensate the planet too | +18.55° | +28.41° | +2.48° | No crossing, peak 81.06° |
| Separate tol145 case | −191.09° | −157.99° | −130.46° | First negative crossing at 1431, one return at 1477 |

The first two ramps are centered at 1300.50 and last 0.10 H. The third is centered at 1300.25 and lasts 0.50 H. Its return cannot count as a replication of the positive crossing.

- **Archive.** Of the eight old paths across four summation modes and two grids, only 128k with compensation of the three massive bodies alone crossed. In each matched pair the massive states were bitwise identical at the edges, dense samples and first-segment fine samples. Adding compensation to the planet's final update made a 1.06 × 10⁻¹² AU position difference at 1301 for the disputed pair. Its companion trajectory is censored at 1500.
- **Replay.** Neon reran the original program for both modes at 96,000 and 128,000 steps per H. I directly verified byte identity of the 201 edge states, times and segment statistics in all four replays against the archive. Neon also recorded exact agreement at 12,800 dense and 3,201 first-segment fine samples per path. Part A retains the comparison records for those replay samples. Independent byte comparison of the replay arrays themselves is unavailable for these two grids of samples. The original arrays remain available.
- **Independent implementation.** With Neon independently propagating the massive bodies and the planet, all eight paths crossed negatively at 1423 without returning. Changing only the final planet addition in four matched pairs gave peak unwrapped angle gaps of 69.09° to 455.67°. The sensitivity of the trajectory replicated. A change in the crossing decision did not replicate in those runs.

![The two events at 1477 and the two ramp durations](figures/timing.en.png)

## 2　The longer ramp shifts the first crossing by 247.95 years

The midpoint remains at 1300.50. Within each duration the endpoints, half-completion time, zero endpoint slopes, area and peak rate are fixed. For progress u define x = (1 − cos πu)/2. The removed fraction is x + εx(1 − x)(2x − 1)³. Each deformation differs from the reference by at most **1.394 percentage points**.

| Duration | ε = −0.30 | Half cosine | ε = +0.30 | Shifts from reference |
|---|---:|---:|---:|---|
| 0.25 H, about 3.87 yr | 1380 | 1380 | 1383 | Tied and 3 edges later |
| 0.50 H, about 7.75 yr | 1390 | 1406 | 1390 | Both 16 edges earlier |

The Codex archive used 48k and 96k. Neon used 96k and 128k. The exact common step count is 96k. All controls crossed negatively at 1384. Including controls, the 14 Neon paths reproduced all target edges and signs, with no returns. Of six within-duration contrasts, four show a common signed shift strictly larger than one segment. Two are ties. The longer-ramp shift is 16 H or 247.9495 yr earlier. The short ramp can give a delay of 3 H or 46.49 yr. The size and sign of the effect depend on duration.

## 3　The shared ephemeris leaves one edge of disagreement

All paths below start from the same state at 1300, with continuous planet propagation for 200 segments, unperturbed initial conditions and the common ep_double sampler. All crossings were negative.

| Setup | Neon 96k | Codex 96k | Neon 128k | Codex 128k |
|---|---:|---:|---:|---:|
| Full gravity, ordinary | 1384 | 1384 | 1384 | 1384 |
| Remove 10∶2, ordinary | 1423 | 1423 | 1423 | **1424** |
| Remove 10∶2, Kahan | 1423 | 1423 | 1423 | 1423 |
| Remove 10∶2, extended planet arithmetic | 1423 | 1423 | 1423 | 1423 |

Neon used an explicit 13-stage RK8, Codex used DOP853. In the compensated arms, only the final update is compensated and the correction is reset each H. Both extended arms use a 64-bit significand. Codex retains compensation, Neon does not, and the internal coefficients and nodes differ. That row compares outcomes with increased precision and cannot isolate word length alone.

**The exception is ordinary 128k.** At 1423, Neon reached −185.08° while Codex was at −122.31°. Codex reached −182.97° at the next edge. Raw, centered three-point median, first of three consecutive exceedances, and actual-velocity reconstruction all retain that one-edge difference. It meets the Codex preregistered one-edge tolerance while differing in exact index. The Codex prediction of a larger difference or a change of status in at least one ordinary/compensated pair failed. The prediction of extended-precision event agreement across grids was supported.

Relative to full gravity, the primary shift is 39 H, about **604 years**, and the exception is 40 H, about **620 years**. The 248-year result above holds duration fixed and compares shapes instead. A 15.5-year sampling interval gives no exact continuous-time estimate of the lag.

![First crossing and later separation for 128k](figures/probes.en.png)

### A common event allows different late paths

The table gives absolute differences between Codex and Neon's explicit RK8. Threshold columns are the first edges where the absolute unwrapped angle difference strictly exceeds each threshold.

| Steps, arithmetic | Position gap 1301, AU | Position gap 1303, AU | Over 1° | Over 10° | Over 90° | Gap at 1423 | Gap at 1500 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 96k ordinary | 3.60e−12 | 3.56e−11 | 1399 | 1431 | 1434 | 5.418° | 227.90° |
| 96k compensated | 1.18e−12 | 8.35e−12 | 1430 | 1453 | 1457 | 0.028° | 886.04° |
| 128k ordinary | 3.22e−11 | 1.01e−10 | 1399 | 1417 | 1447 | 62.763° | 616.25° |
| 128k compensated | 1.58e−12 | 6.01e−12 | 1425 | 1441 | 1445 | **0.020°** | **1287.91°** |

The last pair ended at −529.40° and −1817.31°. Unwrapping preserves accumulated turns. Such differences cannot be interpreted directly as sky angles or distances between bodies. The first event is better constrained than the detailed late history.

## 4　Limits of inference

- **Primary ephemeris.** All 22 Neon and 8 Codex runs reached 1500 with no returns, guard hits or recorded escapes. There were 9 full-gravity and 21 intervention paths. Neon's additional implicit Gauss–Legendre and selected 160k and 192k runs support the principal event readings. The paths are correlated comparisons.
- **Neon-only checks.** The three ep_extended controls change background evaluation precision. Its 96k and 128k intervention paths ended 6.44° apart with a peak gap of 86.89°. Binary128 was calibrated for one segment only. The extended-background 160k run was also stopped for budget. There is no full-length binary128 benchmark.
- **Perturbations.** Increasing the initial x coordinate by 10⁻¹³ AU moved the event to 1426 in the 128k compensated standard-background run and to 1425 in the 96k extended-background run. The opposite perturbation of equal magnitude and both signs of 10⁻¹⁵ AU retained 1423. The eight actual probes differ from the four preregistered extended-background 128k probes and are treated as exploratory. Refitting the slope of log position separation over edges 1345–1405 gives a local e-folding time of 47.48–48.94 yr. This fit alone establishes neither a long-term Lyapunov exponent nor a specific resonance as the cause.
- **Error threshold.** Codex ordinary and compensated 128k positions differed by just 1.13 × 10⁻¹¹ AU at 1301 yet disagreed by one edge. Pairwise distance gives no absolute error against a true solution. The evidence cannot guarantee an exact 1423 crossing below a universal 2 × 10⁻¹¹ AU threshold. A unique cause of the former positive event has not been isolated.

## 5　Audit and reproduction

Neon b1738cfc, Codex f2658bf0, task ec7517bf, common ephemeris 00017855, original archive 09e1ff40. The final manifests covered 101 and 59 files respectively. All 200 coefficient blocks were verified. A fresh build of the Neon sampler and both Codex builds reproduced all 336 × 12 test values bitwise. At the opening sample the maximum component difference from the post-contraction high words was 8.88 × 10⁻¹⁶, within Neon's implemented 10⁻¹⁴ tolerance. Solvers query the same function at their own internal nodes.

**Post-seal review** used stored trajectories without new integrations. The 90 rescored records include old states, replays and separate controls. The common edge horizon was 1500, with the centered median and persistence onset valid through 1499 and 1498. The four event readings agree within each record, and the canonical and physical returns agree. The guard implementations differ, with no truncations. As an additional point check, both binary64 10∶2 corrections were evaluated on each of 4,200 identical edge states from the 21 primary intervention paths. The largest norms of velocity and acceleration correction differences were 9.44 × 10⁻¹⁵ AU/yr and 3.23 × 10⁻¹³ AU/yr². This sample does not bound every internal stage.

[Versions](seal-versions.txt) · [Integrity checks](verification.txt) · [Byte comparisons](equality.csv) · [Shape contrasts](shape-effects.csv) · [Events](events.csv) · [Paired differences](pairs.csv) · [Point checks](field-maxima.csv) · [Rescoring differences](sealed-comparison.csv)

T = −1 denotes censoring through 1500. Empty return entries indicate no return. The pair table uses signed left-minus-right differences. Blank threshold entries indicate no exceedance through the cutoff.
