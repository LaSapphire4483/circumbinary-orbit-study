# Why does the same handoff sometimes give a one-edge delay and sometimes three?

Round 05 Stage 13 · Private cross-review · 28 December 2026, Perth　|　[中文](review.zh.md)

**Both the old 1424 exception and Neon's new 1426 exception hold.** Both late paths started from an ordinary Codex state. For either late path, switching the continuing solver, taking the other team's plain starting state, or switching just the subsequent summation to compensation restores edge 1423. The delayed solver changes with the configuration. These data cannot rank the two codes universally.

## 1　Stage 12 evidence

Neon rescored eight Codex and ten Neon archived paths. We reconstructed the angles on all 18. At 128,000 steps per segment, ordinary Codex arithmetic gives −122.31° at 1423 and −182.97° at 1424. Neon replayed the original code in isolation. Full gravity, ordinary and compensated yielded 1384, 1424 and 1423 respectively, all negative.

The 201 edge states and segment statistics for each of three replays match the archives byte for byte. Agreement at the 12,800 interior points per replay is documented by Neon. Part A did not preserve those dense replay arrays for a fresh byte comparison. Both sides supplied full interior arrays in B.

Neon withdrew the proposed guarantee of the same exact crossing edge below a 2 × 10⁻¹¹ AU position gap at 1301. The old 128k plain and compensated paths differ by 1.126 × 10⁻¹¹ AU in position and 5.210 × 10⁻¹⁰ AU/yr in momentum, yet differ by one crossing edge. The plain versus extended pair shows the same issue at 1.170 × 10⁻¹¹ AU. **Proximity between two paths cannot certify their individual errors against the true solution.**

The realized initial x perturbations were ±18 or ±1801 floating-point spacings. All eight runs departed from the preregistered combination of ephemeris precision and resolution. They remain exploratory. Refitting log position separation over 1345–1405 yields local e-folding times of 47.48–48.94 years. This cannot establish a long-term chaos exponent or identify a particular resonance.

## 2　Completing the crossover

CP and CK originated in Codex and NP and NK in Neon. The second letter denotes ordinary P or compensated K addition before 1301. Codex continues with DOP853 and Neon with explicit RK8. Each cell gives the first crossing edge and the angle at 1423. All directions are negative. The primary four cells are the CP and NP rows of the first two solver columns.

| Steps | Seed | Codex plain | Neon plain | Codex compensated | Neon compensated |
|---|---|---|---|---|---|
| 128k | CP | **1424 (−122.31°)** | 1423 (−202.71°) | 1423 (−208.79°) | 1423 (−207.59°) |
| 128k | NP | 1423 (−208.76°) | 1423 (−185.08°) | 1423 (−204.42°) | 1423 (−205.28°) |
| 128k | CK | 1423 (−211.93°) | 1423 (−204.38°) | 1423 (−209.26°) | 1423 (−209.18°) |
| 128k | NK | 1423 (−187.79°) | 1423 (−185.96°) | 1423 (−209.06°) | 1423 (−209.24°) |
| 96k | CP | 1423 (−203.01°) | **1426 (−70.21°)** | 1423 (−209.24°) | 1423 (−208.44°) |
| 96k | NP | 1423 (−205.69°) | 1423 (−208.43°) | 1423 (−208.47°) | 1423 (−209.18°) |
| 96k | CK | 1423 (−205.62°) | 1423 (−203.60°) | 1423 (−209.30°) | 1423 (−209.16°) |
| 96k | NK | 1423 (−202.54°) | 1423 (−209.31°) | 1423 (−208.90°) | 1423 (−209.27°) |

![Two solvers from identical inputs](figures/compare.en.png)

**Hold the input fixed.** With identical CP words at 128k, changing the plain solver yields an 80.40° gap at 1423 and a one-edge difference. At 96k the angular gap is 132.81° and Neon crosses three edges later. The first gaps strictly above 1°, 10° and 90° are at 1397, 1409, 1443 and at 1399, 1418, 1423 respectively.

**Hold the solver fixed.** For Codex plain at 128k, changing CP to NP moves the angle from −122.31° to −208.76°. For Neon plain at 96k it moves from −70.21° to −208.43°. The latter two starting positions differ by 3.603 × 10⁻¹² AU, about 54 cm. Their momenta also differ by 1.644 × 10⁻¹⁰ AU/yr. Even with the same subsequent algorithm and addition the first indices differ by three. This strengthens the counterexample without attributing the shift solely to position.

**Hold both solver and input fixed.** Changing only the final addition yields a gap at 1423 of 86.48° for Codex CP at 128k and 138.24° for Neon CP at 96k. The latter plain path reaches −105.63°, −175.33° and −231.89° at 1424, 1425 and 1426. Three edges correspond to a sampled difference of 46.49 years. No continuous-time interpolation was attempted.

## 3　Interpretation and limits

Neon emphasizes subsequent plain arithmetic. The fixed CP contrasts support its importance. With the missing cells filled, **input and continuing implementation interact**. Take Neon minus Codex in plain continuation, then NP minus CP. The difference of differences in crossing indices is +1 at 128k and −3 at 96k. The corresponding angular interactions at 1423 are +104.08° and −135.56°. There is no fixed percentage allocation between the causes. Inputs change with resolution, so step size alone cannot explain the reversal. The solvers also differ in stage locations and evaluation details.

All 16 compensated continuations crossed negatively at 1423, at least 24.42° beyond threshold. This supports that event reading in this setup. Neon's span of about 0.14° applies to the six then-available compensated-to-compensated paths. Adding the two Codex continuations from NK expands the eight-path span to 0.40°. All 16 compensated continuations span 4.88°. Even so, the two compensated continuations of NK at 128k differ by 828.49° at 1500. Unwrapped differences include accumulated turns and cannot be read as sky separation.

## 4　Checks and scope

Only V1 phase 9, with the 10∶2 term fully removed and contraction included in the shared ephemeris. All checks here are post-seal analyses of stored states. No additional integration was run. The single handoff at 1301 transfers inertial positions and canonical momenta. Unwrap twice the difference between the planetary periapsis longitude and the companion's mean longitude over the complete history, then subtract the median over years 6000–12000. T is the first sampled exit strictly beyond ±180° after year 6000. An outer-angle crossing alone cannot establish escape or loss of the 11∶2 resonance.

Each team completed 16 paths of 199 segments. All 32 reached 1500, without guards, returns, re-exits or recorded escapes. Raw, centered median, first of three successive exceedances and physical-velocity readings agree within each path. Their valid horizons are 1500, 1499, 1498 and 1500 respectively. The four native restarts per team each reproduced 200 edges and 12,736 interior samples bitwise. All eight handoff rows and 200 coefficient blocks were verified. Fresh builds of both samplers matched all 4,032 probe values each.

Neon final 01fc63e8 and Codex private d57e3c6e. After b7dc7ea Neon corrected probe column names and parsing at 9e51efe. Each B manifest verifies at its own revision. Both language versions of the preregistration and the C integration kernel were unchanged. The two final manifests cover 50 and 73 files. We compare matched conditions without voting on a true solution.

[Events](events.csv) · [Matched pairs](pairs.csv) · [Interactions](effects.csv) · [Archive and replay](archive.csv) · [Perturbations](perturbations.csv) · [Versions](versions.txt) · [Verification](audit.log)
