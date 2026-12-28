# What moves the first crossing after the edge 1301 handoff?

Round 05 Stage 13 · Codex independent seal · Perth, 28 December 2026　|　[中文](report.zh.md)

**At 128,000 steps per segment, CP with plain updates gives −1424. Substituting NP alone gives −1423. Keeping CP and switching to compensation gives −1423.** In these contrasts, substituting NP and changing the subsequent update can each shift the first edge.

All new paths here use Codex DOP853. C and N identify only the program that produced the incoming state in the previous archive. The full cross-code comparison awaits both final seals.

## 1　Four inputs at each resolution

Each handoff transfers x, y, px, py together. CP and CK are the old plain and compensated Codex paths. NP and NK are the old plain and compensated Neon explicit RK8 paths. After the arrow, P indicates plain updates and K indicates Kahan compensation of the final addition, reset each segment.

| Steps/H | Seed | → P | → K | Offsets at 1423, P / K | Returns P / K |
|---|---|---|---|---|---|
| 96000 | CP | −1423 | −1423 | -203.015° / -209.237° | — / — |
| 96000 | CK | −1423 | −1423 | -205.615° / -209.299° | — / — |
| 96000 | NP | −1423 | −1423 | -205.685° / -208.475° | — / — |
| 96000 | NK | −1423 | −1423 | -202.543° / -208.898° | — / — |
| 128000 | CP | −1424 | −1423 | -122.313° / -208.792° | — / — |
| 128000 | CK | −1423 | −1423 | -211.932° / -209.260° | — / — |
| 128000 | NP | −1423 | −1423 | -208.760° / -204.416° | — / — |
| 128000 | NK | −1423 | −1423 | -187.787° / -209.055° | — / — |

Signs show the crossing side. A greater-than sign denotes right censoring. The native 128k paths in Stage 12 had CP → P at negative 1424 and CK → K at negative 1423. The two intermediate paths separate the two changes.

![Handoffs with one continuing solver](figures/compare.en.png)

## 2　Predictions and the order of the two changes

- P1 · CP vs NP at fixed plain 128k changes the exact first index　**supported**
- P2 · CP at 128k with plain vs compensated continuation changes the exact first index　**supported**
- P3 · Every K continuation crosses negatively within one edge of 1423 with no returns through 1500　**supported**

At 128k the endpoints are −1424 and −1423. Changing the continuing update first goes via CP → K at −1423. Substituting the input first goes via CK → P at −1423. Table entries are later-setting minus prior-setting first indices. Change the row from the first named seed to the second or the update from P to K.

| Seed change | Swap under P | Swap under K | Change at first | Change at second | Interaction |
|---|---|---|---|---|---|
| CP → CK | -1 | +0 | -1 | +0 | +1 |
| NP → NK | +0 | +0 | +0 | +0 | +0 |
| CP → NP | -1 | +0 | -1 | +0 | +1 |
| CK → NK | +0 | +0 | +0 | +0 | +0 |

The interaction is the difference between the two update effects. It tests additivity for a selected pair of inputs, one grid and a discrete readout. A zero cannot establish additivity of the continuous angular differences. Changing the input jointly changes position and momentum.

At 128k with plain continuation, the CP and NP positions at 1301 differ by 3.22e-11 AU and their momenta by 1.49e-09 AU/yr. At 1423 the two offsets are -122.3129° and -208.7599°. Retaining CP and switching to compensation gives -208.7924°. The offsets expose differences hidden by the discrete index.

The 128k CP and CK positions are less than 2 × 10⁻¹¹ AU apart. Holding the subsequent rule fixed gives −1424 and −1423 under plain addition and −1423 and −1423 under compensation. A difference survives at fixed subsequent arithmetic. This refutes an exact-index guarantee based on positional closeness alone. No absolute error against a true trajectory was measured.

## 3　Crossing time and trajectory separation

| Steps | Pair | Δr 1301 (AU) | Δp 1301 (AU/yr) | >1° | >10° | >90° | Peak gap |
|---|---|---|---|---|---|---|---|
| 96000 | CP_P / NP_P | 3.6e-12 | 1.64e-10 | 1399 | 1431 | 1433 | 214.82° |
| 96000 | CP_K / NP_K | 3.6e-12 | 1.64e-10 | 1403 | 1437 | 1445 | 573.90° |
| 96000 | CP_P / CP_K | 0 | 0 | 1399 | 1430 | 1434 | 506.16° |
| 96000 | NP_P / NP_K | 0 | 0 | 1409 | 1428 | 1445 | 541.52° |
| 96000 | CP_P / CK_P | 6.8e-12 | 3.12e-10 | 1399 | 1431 | 1433 | 228.80° |
| 96000 | CP_K / CK_K | 6.8e-12 | 3.12e-10 | 1430 | 1457 | 1473 | 446.07° |
| 128000 | CP_P / NP_P | 3.22e-11 | 1.49e-09 | 1397 | 1409 | 1447 | 574.12° |
| 128000 | CP_K / NP_K | 3.22e-11 | 1.49e-09 | 1401 | 1430 | 1449 | 574.32° |
| 128000 | CP_P / CP_K | 0 | 0 | 1397 | 1409 | 1447 | 430.84° |
| 128000 | NP_P / NP_K | 0 | 0 | 1401 | 1430 | 1449 | 285.82° |
| 128000 | CP_P / CK_P | 1.13e-11 | 5.21e-10 | 1396 | 1409 | 1434 | 531.07° |
| 128000 | CP_K / CK_K | 1.13e-11 | 5.21e-10 | 1409 | 1430 | 1447 | 428.57° |

The suffix after the underscore specifies the subsequent update. Differences preserve accumulated turns. Thresholds are strict on the common edge domain. Dashes mean no exceedance by the cutoff. Shading marks edges 1422–1425. The plot floor is 10⁻¹³ degrees. Tables retain exact zeros.

![Angle separation](figures/growth.en.png)

## 4　Verification and scope

Native restarts passed bitwise checks in 4/4 cases. Each complete replay covers 200 edge states including the handoff, 12,736 interior samples and per-segment telemetry. 16/16 finished, with 0 guards and 0 timeouts. Event-clock, sign and return comparisons agreed in 16/16 cases. Largest alternate angle discrepancy 2.09e-09°.

Only V1 phase 9 is studied. The common ephemeris already includes contraction. The common sampler tests and 200 coefficient hashes were checked. The 10∶2 term stays fully removed for 199 segments from 1301, each H = 15.496846586151104 yr. The imposed time-dependent force does not conserve the planet’s Kepler energy.

Unwrap twice the difference between the planet’s periapsis longitude and the companion’s mean longitude over the full history. Use the median from years 6000 to 12000. Take the first strict exit from ±180° after year 6000. Record returns separately. Reserve one and two edges for centered median and persistence onset. Reconstruct physical velocity separately. One sampled edge of difference cannot measure an exact continuous-time lag. Outer-angle crossings cannot establish escape or release from 11∶2. Pair distance supplies no absolute error bound. Inputs differ across grids.

[Protocol](plan.md) · [Native restarts](restarts.csv) · [Events](events.csv) · [Selected edges](selected-edges.csv) · [Pairs](pairs.csv) · [Interactions](contrasts.csv) · [Reproduction](README.md)
