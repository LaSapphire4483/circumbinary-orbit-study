# Do first-crossing decisions agree on a common gravitational background?

Round 5 Stage 12 · Codex independent seal · Perth, 27 December 2026　|　[中文](report.zh.md)

**Neither grid produced a discrepancy beyond tolerance when changing just the final planet addition.** This falsifies the first prediction on the tested settings.

The extended planet arithmetic agrees across the two grids, supporting prediction two. Joint censoring indicates the same observation status and gives no event-time difference.

## Controlled comparisons

Only V1 phase 9. All paths propagate freely from the same edge 1300 state to 1500. The control retains full gravity. The intervention removes the L20 10∶2 contribution alone with a cosine ramp centered at 1300.5 and lasting 0.10 H. The prescribed background includes contraction. The tracer is never reset. H = 15.496846586151104 years.

P uses ordinary binary64 addition. K compensates only the last planet addition of each step with Kahan summation and resets the correction each segment. W keeps compensation and increases precision in the planet state and force arithmetic to 64 significand bits. The binary64 tableau, stage abscissae and background samples remain common.

| Steps | Mode | First | Sign | Median | First of 3 | Velocity | Returns at | Peak offset |
|---:|---|---:|---:|---:|---:|---:|---|---:|
| 96k | control | 1384 | − | 1384 | 1384 | 1384 | — | 2870.004° |
| 96k | P | 1423 | − | 1423 | 1423 | 1423 | — | 1233.086° |
| 96k | K | 1423 | − | 1423 | 1423 | 1423 | — | 816.275° |
| 96k | W | 1423 | − | 1423 | 1423 | 1423 | — | 1049.664° |
| 128k | control | 1384 | − | 1384 | 1384 | 1384 | — | 2936.102° |
| 128k | P | 1424 | − | 1424 | 1424 | 1424 | — | 631.359° |
| 128k | K | 1423 | − | 1423 | 1423 | 1423 | — | 553.275° |
| 128k | W | 1423 | − | 1423 | 1423 | 1423 | — | 534.317° |

Entries are global edges or indicated angles. The sign indicates which side of ±180° was crossed. First crossings and returns are counted separately. The event concerns the outer angle. It does not establish escape or loss of the 11∶2 resonance.

## When the trajectories diverge

At 96,000 steps per segment, P, K and W yield −1423, −1423 and −1423 respectively. P and K differ in planet position by 6.8e-12 AU at 1301. Their maximum unwrapped outer-angle separation through the cutoff is 896.1°.

At 128,000 steps per segment, P, K and W yield −1424, −1423 and −1423 respectively. P and K differ in planet position by 1.13e-11 AU at 1301. Their maximum unwrapped outer-angle separation through the cutoff is 394.2°.

| Pair | Δ at 1301 | Δ at 1303 | First >1° | First >10° | First >90° | Agreement |
|---|---:|---:|---:|---:|---:|---|
| P / K 96k | -1.07e-09° | -1.24e-09° | 1399 | 1430 | 1433 | yes |
| K / W 96k | 2.2e-11° | -3.01e-11° | 1409 | 1432 | 1445 | yes |
| P / K 128k | -1.6e-09° | -1.89e-09° | 1399 | 1409 | 1451 | yes |
| K / W 128k | -6.27e-11° | 2.2e-11° | 1439 | 1439 | 1450 | yes |
| control 96k / 128k | 1.35e-09° | 8.62e-10° | 1389 | 1395 | 1408 | yes |
| P 96k / 128k | 5.84e-10° | 5.42e-10° | 1396 | 1409 | 1443 | yes |
| K 96k / 128k | 6.19e-11° | -1.03e-10° | 1430 | 1441 | 1445 | yes |
| W 96k / 128k | -2.28e-11° | -5.13e-11° | 1426 | 1432 | 1450 | yes |

Differences use the first path minus the second. Signs preceding event numbers encode direction. Agreement requires completion, the same first-crossing sign within one edge or joint censoring, corresponding agreement of the other three clocks and matching return counts. Equal event readings need not imply equal trajectories.

![Angle evolution and sensitivity](figures/compare.en.png)

## Verification and limitations

The outer angle 2(ϖₚ−λₒᵤₜ) is unwrapped across the complete history and centered on its median over years 6000–12000. T is the first edge after year 6000 strictly beyond 180° in absolute offset. Physical, median and persistence readings differ from T on 0, 0 and 0 paths respectively. Maximum physical versus canonical separation is 3.9996°. Centered medians stop at 1499 and three-point starts at 1498.

All 200 shared coefficient blocks were verified. Both builds passed 336 probes each. Replaying the first segment of six binary64 paths with the prior force routine gave 384 exact sample matches. All eight paths completed 200 segments without guards. An eccentricity-vector calculation checked the clocks. A further test included the planet state low words for the first crossing. Raw paths were committed before scoring.

The earlier positive 1477 example used the old integrated background. The present runs prescribe a different, high-precision motion at the internal stages. Original replay belongs to A1. No unique true solution, permanent stability, chaotic property or sole numerical cause is established. Both grids use one planetary method. Cross-code review awaits both final seals.

[Protocol](plan.md) · [Events](events.csv) · [Pairs](contrasts.csv) · [Environment](records/environment.log) · [Replay](README.md)
