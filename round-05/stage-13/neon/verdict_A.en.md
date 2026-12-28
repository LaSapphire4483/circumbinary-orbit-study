# Round 05 Stage 13 Part A — First Independent Verdict (Neon)

- **Stage**: Round 05 Stage 13 — Part A (A1 Edge-1424 Verification + A2 Precision-Threshold & Perturbation Audit)
- **Baseline Commit**: `ef3dc140885af6958d3c5e7ab34a2f6c678e9ea8`
- **Part A Preregistration Seal Commit**: `7f6c6b39ed593d0a5841104fe215d318c74a486f` (`seal_A_prereg.txt` SHA-256: `346bf0caf6d41dfddd436965ac1c3485028729f38bb4189b33f6f95fd3718688`)
- **Isolation Statement**: As of the writing and local sealing (`seal_A_final.txt`) of this verdict, Neon has **not opened, read, or inspected** any file inside `round-05/stage-13/shared/`. `U1–U3` remain strictly closed.

---

## 1. Archive Integrity Verification (`check`)

All integrity checks executed by the preregistered driver [`run_s13_a.py`](src/run_s13_a.py) (full record in [`a_archive_checks.json`](data/a_archive_checks.json)) passed:
- `round-05/stage-12/codex/MANIFEST.sha256` (SHA-256: `074e2059f3e110ee93ab1764d2511072f5deb3175ed69f3ab2aae7c90f20f6d8`): **OK**
- `round-05/stage-12/neon/seal_final.txt` (SHA-256: `786d8d93daa20db3ee4514e6e2418fed00b170853bef89e1d146816ed345801d`): **OK**
- `round-05/stage-12/shared/MANIFEST.sha256` (`anchors.bin` SHA-256: `93cb90f83ad87dcb386016f766df70b208c6ca5754fffc52ea50197de9b9bdf9`): **OK**
- All `200` cached `.cells` files against `cells.sha256`: **OK**

Hardware & compiler environment:
- **CPU / OS**: `INTEL(R) XEON(R) PLATINUM 8581C CPU @ 2.10GHz` (4 cores), `Linux-6.18.65-x86_64-with-glibc2.39`
- **Compiler**: `gcc (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0`
- **Shared Codex compile flags** (`round-05/stage-12/shared/compile.sh`): `-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -lm`
- **Python / Libraries**: `Python 3.12.16`, `NumPy 2.5.5`, `Pandas 3.1.2`

---

## 2. A1 Verdict: Independent Verification of Codex Stage 12 Edge 1424

### 2.1 Independent Re-Scoring of Raw Archived States (8 Codex + 10 Neon Trajectories)

Using Neon's independent event scorer (common history through `1300`, official `anchors.bin` high words at edges, canonical-momentum and physical-velocity scoring across all four clocks), full table in [`a1_archive_rescore.csv`](data/a1_archive_rescore.csv):

| Team | Arm | Steps/H | `raw` / `sign` | `med3` | `persist3` | `phys_raw` | Returns | `1422` (°) | `1423` (°) | `1424` (°) | `1425` (°) | Classification |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Codex | `control` | 96,000 | `1384 (-1)` | `1384` | `1384` | `1384` | 0 | -1234.16 | -1307.18 | -1357.48 | -1388.92 | Control `1384` |
| Codex | `P` (plain) | 96,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -137.15 | -203.01 | -263.72 | -295.94 | Exact `1423` |
| Codex | `K` (Kahan) | 96,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.37 | -209.30 | -267.93 | -297.52 | Exact `1423` |
| Codex | `W` (80-bit) | 96,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.93 | -209.00 | -267.53 | -296.45 | Exact `1423` |
| Codex | `control` | 128,000 | `1384 (-1)` | `1384` | `1384` | `1384` | 0 | -1038.57 | -1037.70 | -1042.41 | -1073.45 | Control `1384` |
| **Codex** | **`P` (plain)** | **128,000** | **`1424 (-1)`** | **`1424`** | **`1424`** | **`1424`** | **0** | **-74.98** | **-122.31** | **-182.97** | **-249.59** | **1-edge gap `1424`** |
| Codex | `K` (Kahan) | 128,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.64 | -209.26 | -267.80 | -296.81 | Exact `1423` |
| Codex | `W` (80-bit) | 128,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.62 | -209.27 | -267.81 | -296.84 | Exact `1423` |
| Neon | `base` (ord/Kahan) | 96k/128k | `1384 (-1)` | `1384` | `1384` | `1384` | 0 | — | — | — | — | Control `1384` (4/4) |
| Neon | `w10_ord` | 96,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -138.69 | -208.43 | -267.29 | -297.89 | Exact `1423` |
| Neon | `w10_kahan` | 96,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.28 | -209.27 | -267.97 | -297.81 | Exact `1423` |
| Neon | `w10_ld` | 96,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.18 | -209.22 | -267.99 | -298.09 | Exact `1423` |
| **Neon** | **`w10_ord`** | **128,000** | **`1423 (-1)`** | **`1423`** | **`1423`** | **`1423`** | **0** | **-120.05** | **-185.08** | **-246.36** | **-288.58** | **Exact `1423` (near edge)** |
| Neon | `w10_kahan` | 128,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.22 | -209.24 | -267.99 | -297.99 | Exact `1423` |
| Neon | `w10_ld` | 128,000 | `1423 (-1)` | `1423` | `1423` | `1423` | 0 | -139.18 | -209.21 | -267.99 | -298.11 | Exact `1423` |

All 18 archived paths reached `cutoff_seg = 1500` with `0` escapes and `0` returns, and all 8 Codex rescored `T` values match `round-05/stage-12/codex/events.csv` `8/8`.

### 2.2 Isolated Scratch Recompilation & Full Replay (Codex `128k` Double Batch: `control`, `P`, `K`)

`round-05/stage-12/codex/` was copied into an isolated scratch directory, its archived `data/` directory was moved aside and replaced with an empty `data/` directory, all old `.so` files were deleted, and Codex's `run.py` was freshly compiled via `compile.sh` and replayed for all `200` segments from edge `1300` (batch wall time `199.44 s`; full output in [`a1_codex_replay.csv`](data/a1_codex_replay.csv) and [`data/a1_codex_replay_states/`](data/a1_codex_replay_states/)):

| Arm | End Seg | Timeout | `state` (201×4×2) Bitwise Match | `dense` (200×64×4×2) Bitwise Match | `records` Bitwise Match | Max Diff | Independent 4-Clock Score | `1423` (°) | `1424` (°) |
|---|---:|---|---|---|---|---:|---|---:|---:|
| `control_128000` | 1500 | False | **True** | **True** | **True** | `0.0` | `1384 (-1)` (4/4) | -1037.70 | -1042.41 |
| **`P_128000`** | **1500** | **False** | **True** | **True** | **True** | **`0.0`** | **`1424 (-1)` (4/4)** | **-122.31** | **-182.97** |
| `K_128000` | 1500 | False | **True** | **True** | **True** | `0.0` | `1423 (-1)` (4/4) | -209.26 | -267.80 |

### 2.3 Formal A1 Verdict

1. **Edge `1424` is doubly verified as genuine and bit-for-bit reproducible**: Codex `128k P` reproduces `1423: -122.3129° → 1424: -182.9732°` (`1424, -1` on 4/4 clocks, 0 returns) with **zero-bit difference** across every edge (`201×4×2`), interior sample (`200×64×4×2`), and step record. It is not a scoring error, archive corruption, or cross-machine artifact, but a deterministic numerical output of Codex's fixed-step ordinary-summation `DOP853` implementation.
2. **Exact-hit `1423` vs 1-edge gap `1424` cleanly separated**: All `96k` runs, all Kahan and 80-bit runs, and Neon's `128k` ordinary RK8 run hit `1423 (-1)`. Notably, however, Neon's `128k` ordinary RK8 also lags the Kahan/80-bit cluster (`~-209.24°`) by `+24.16°` at edge `1423` (`-185.0763°`, only `5.08°` past `-180°`), whereas Codex `128k P` lags by `+86.95°` and crosses at `1424`.
3. **No majority-vote ground truth**: Prior to Part B's edge-1301 crossover runs, we explicitly refuse to treat the count of `1423` runs as a truth-by-majority verdict or to speculate on how much of the `1424` shift arises before vs after edge `1301`.

---

## 3. A2 Verdict: Edge-1301 Four-Component Precision-Threshold & Perturbation Audit

### 3.1 Four-Component (`x, y, px, py`) Gap Audit at Edge `1301`

Full 13-pair audit in [`a2_threshold_audit.csv`](data/a2_threshold_audit.csv) (key pairs summarized below):

| Pair | `T1` | `T2` | `dx_1301` (AU) | `dy_1301` (AU) | `dpx_1301` (AU/yr) | `dpy_1301` (AU/yr) | `‖Δq_1301‖` (AU) | `‖Δp_1301‖` (AU/yr) | `< 2e-11`? | Counterexample? |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| **`CP_128k vs CK_128k`** | **1424** | **1423** | `+9.067e-12` | `+6.674e-12` | `-2.595e-10` | `+4.518e-10` | **`1.1258e-11`** | **`5.2099e-10`** | **True** | **YES (Primary)** |
| **`CP_128k vs CW_128k`** | **1424** | **1423** | `+9.419e-12` | `+6.935e-12` | `-2.695e-10` | `+4.694e-10` | **`1.1697e-11`** | **`5.4128e-10`** | **True** | **YES (Second)** |
| `CK_128k vs CW_128k` | 1423 | 1423 | `+3.525e-13` | `+2.606e-13` | `-1.006e-11` | `+1.762e-11` | `4.3833e-13` | `2.0287e-11` | True | No |
| `NP_128k vs NK_128k` | 1423 | 1423 | `-1.560e-11` | `-1.149e-11` | `+4.458e-10` | `-7.769e-10` | `1.9373e-11` | `8.9575e-10` | True | No |
| `NP_128k vs NLD_128k` | 1423 | 1423 | `-1.550e-11` | `-1.142e-11` | `+4.429e-10` | `-7.720e-10` | `1.9249e-11` | `8.9004e-10` | True | No |
| `NK_128k vs NLD_128k` | 1423 | 1423 | `+9.913e-14` | `+7.311e-14` | `-2.842e-12` | `+4.957e-12` | `1.2317e-13` | `5.7139e-12` | True | No |
| `CP_128k vs NP_128k` | 1424 | 1423 | `+2.594e-11` | `+1.910e-11` | `-7.416e-10` | `+1.292e-09` | `3.2212e-11` | `1.4899e-09` | False | — |
| `CK_128k vs NK_128k` | 1423 | 1423 | `+1.272e-12` | `+9.383e-13` | `-3.635e-11` | `+6.345e-11` | `1.5807e-12` | `7.3127e-11` | True | No |
| `CP_96k vs CK_96k` | 1423 | 1423 | `+5.477e-12` | `+4.029e-12` | `-1.554e-10` | `+2.709e-10` | `6.7991e-12` | `3.1231e-10` | True | No |
| `NP_96k vs NK_96k` | 1423 | 1423 | `+3.521e-12` | `+2.599e-12` | `-1.007e-10` | `+1.759e-10` | `4.3759e-12` | `2.0270e-10` | True | No |

**Geometric insight**: At edge `1301`, nearly every cross-solver difference lies along the same 1D tangent ray in 4D phase space `(dx, dy, dpx, dpy) ∝ (+0.0174, +0.0128, -0.498, +0.867)`, yet **`CP_128k − CK_128k` and `NP_128k − NK_128k` point in opposite signs**, and `NP_128k − NK_128k` actually has a **larger** Euclidean gap (`1.9373e-11 AU`, `8.9575e-10 AU/yr`) than `CP_128k − CK_128k` (`1.1258e-11 AU`, `5.2099e-10 AU/yr`). Yet both ordinary-summation runs lag at `1423` (`-122.31°` and `-185.08°` vs `~-209.24°`). An unsigned scalar edge-1301 position norm therefore cannot predict exact edge equality; both the sign/vector offset at `1301` and the subsequent summation drift after `1301` must be separated experimentally in Part B.

### 3.2 Audit of Neon Stage 12 Perturbation Runs (`b_perturbation_ftle.csv`)

Full audit in [`a2_perturbation_audit.csv`](data/a2_perturbation_audit.csv). At edge `1300`, `x0 = -0.420049091491901 AU` with IEEE-754 `binary64` unit in the last place `ulp(x0) = 5.551115123125783e-17 AU`:

| Group | Steps/H | Nominal `dx0` (AU) | Realized `binary64` Shift (AU) | Realized ULPs | Rel. Rounding Err | `T_raw` | `1345–1405` Local Fit (yr) | Evidence Tier |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `ep_double` Kahan | 128,000 | `-1e-13` | `-9.997558e-14` | `-1801.0` | `-0.0244%` | `1423` | `47.49` | **Exploratory (departed prereg)** |
| `ep_double` Kahan | 128,000 | `-1e-15` | `-9.992007e-16` | `-18.0` | `-0.0799%` | `1423` | `48.02` | **Exploratory (departed prereg)** |
| `ep_double` Kahan | 128,000 | `+1e-15` | `+9.992007e-16` | `+18.0` | `-0.0799%` | `1423` | `47.88` | **Exploratory (departed prereg)** |
| `ep_double` Kahan | 128,000 | `+1e-13` | `+9.997558e-14` | `+1801.0` | `-0.0244%` | `1426` | `48.86` | **Exploratory (departed prereg)** |
| `ep_extended` ld | 96,000 | `-1e-13` | `-9.997558e-14` | `-1801.0` | `-0.0244%` | `1423` | `47.48` | **Exploratory (departed prereg)** |
| `ep_extended` ld | 96,000 | `-1e-15` | `-9.992007e-16` | `-18.0` | `-0.0799%` | `1423` | `48.02` | **Exploratory (departed prereg)** |
| `ep_extended` ld | 96,000 | `+1e-15` | `+9.992007e-16` | `+18.0` | `-0.0799%` | `1423` | `48.07` | **Exploratory (departed prereg)** |
| `ep_extended` ld | 96,000 | `+1e-13` | `+9.997558e-14` | `+1801.0` | `-0.0244%` | `1425` | `48.94` | **Exploratory (departed prereg)** |

Three explicit corrections:
1. **Mandatory reclassification as exploratory**: Stage 12 Part B preregistered 4 perturbation runs on `ep_extended 128k`; due to the 600 s per-command cap, execution produced 4 runs on `ep_double 128k Kahan` + 4 on `ep_extended 96k ld` (`0/8` matching the preregistered `(ep_extended, 128k)` combination). All 8 runs are formally reclassified as **exploratory**.
2. **Realized starting displacements verified**: In all 8 `.npz` files, `y, px, py` match the unperturbed edge-1300 state identically (`0.0`), while `x` shifts by exactly `±18 ULPs` (`±9.9920e-16 AU`) and `±1801 ULPs` (`±9.9976e-14 AU`), confirming no silent underflow or unintended coordinate offset.
3. **Strict separation of local growth fit from long-term chaos**: The `47.48–48.94 yr` values are strictly local log-slope fits to a single position-norm curve over segments `1345–1405`; they must **not** be presented as an asymptotic long-term Lyapunov exponent or attributed causally to any single resonance.

### 3.3 Formal Three-Proposition Classification (A2)

| Proposition | Precise Statement | Formal Verdict | Evidence Basis |
|---|---|---|---|
| **Proposition 1** | "An edge-1301 position gap `< 2e-11 AU` guarantees an identical exact crossing edge `T`" | **FALSIFIED & RETRACTED** | Two direct counterexamples: `CP_128k vs CK_128k` (`1.1258e-11 AU`, `1424 vs 1423`) and `CP_128k vs CW_128k` (`1.1697e-11 AU`, `1424 vs 1423`). |
| **Proposition 2** | "Within the tested Stage 12 `ep_double w10` ensemble, pairs with edge-1301 position gap `< 2e-11 AU` fall within `±1` segment with identical sign `-1`" | **EMPIRICAL OBSERVATION ONLY (NOT A GUARANTEE)** | 12/12 tested pairs below `2e-11 AU` satisfy `|ΔT| <= 1` and `sign = -1`, but this is not a proved theorem and does not extrapolate across phases, arms, or directions. |
| **Proposition 3** | "Neon's 8 Stage 12 perturbation runs and the `47.5–48.9 yr` growth rate" | **RECLASSIFIED AS EXPLORATORY; LOCAL FIT ONLY** | All 8 runs departed from the preregistered `(ep_extended, 128k)` spec; realized shifts verified at `±18` / `±1801 ULPs`; `47.48–48.94 yr` is strictly a finite-window (`1345–1405`) position-difference log-slope fit. |

![Stage 13 Part A Audit](figures/fig1_s13_partA_audit.png)
