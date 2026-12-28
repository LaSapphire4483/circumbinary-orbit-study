# Round 05 Stage 13 Independent Research Report (Neon)

- **Scope**: Round 05 Stage 13 — V1 Phase 9 (`p09`), `L=20` `10:2`-removed arm only; **`U1–U3` strictly closed**; zero modifications to any shared directory or prior archive.
- **Baseline Commit**: `ef3dc140885af6958d3c5e7ab34a2f6c678e9ea8` (Stage 12 archive `7c85388`, Stage 13 handoff `4d0439a`, Stage 12 shared ephemeris `0001785`).
- **Two-Stage Local Seal Chain**:
  1. Part A Preregistration & Script Seal: `7f6c6b39ed593d0a5841104fe215d318c74a486f` (`seal_A_prereg.txt` SHA-256: `346bf0caf6d41dfddd436965ac1c3485028729f38bb4189b33f6f95fd3718688`)
  2. Part A First Verdict Seal: `fe6f95a1efcda9d9f1192a892589a6369b66d276` (`seal_A_final.txt` SHA-256: `7532d25a4566b7f909cde27a4e2dde6c548838f6834721352de8c3dd11f402bc`, completed strictly BEFORE opening `round-05/stage-13/shared/`)
  3. Part B Preregistration & Engine Seal: `b7dc7eac0d071d053c5b658e5fea88b2324ec35e`; pre-run `probes.csv` column-name fix & re-seal prior to running `0/16` trajectories: `9e51efea514bd2991bc8e175eb64b45c636ada85` (`seal_B_prereg.txt` SHA-256: `fdf40934f12c22b0a37900f7a91b30c42f47824c0377dc6b8b67f0e1ce379437`; `preregistration_B.{zh,en}.md` and `restart_rk8_s13b.c` unchanged)

---

## Executive Summary

On the shared prescribed massive-body ephemeris (`ep_double` on `anchors.bin`), we first independently verified Codex's Stage 12 `128k` ordinary-summation edge-`1424` crossing and audited Neon's Stage 12 precision-threshold and perturbation claims (Part A), then executed all `16` free crossover continuations from the eight exact edge-`1301` planet handoff states in `round-05/stage-13/shared/states.bin` (Part B) to separate the inherited edge-`1301` state from subsequent integrator and summation effects.

**Five Core Findings**:
1. **Codex `128k P` Edge `1424` is Genuine and Bit-for-Bit Reproducible (A1)**: Independent rescoring of all 8 Codex Stage 12 archived trajectories matches `events.csv` `8/8`, and an isolated scratch recompilation and full 200-segment replay of Codex's `128k` double batch (`199.44 s`) reproduces `control` (`1384`), `P` (`1424`, `1423 = -122.31° → 1424 = -182.97°`), and `K` (`1423`, `1423 = -209.26°`) with **zero-bit difference (`0.0` max error)** across all `201×4×2` edges and `200×64×4×2` interior samples.
2. **Stage 12's `< 2e-11 AU` Exact-Edge Guarantee is Falsified & Retracted; All 8 Perturbations Reclassified as Exploratory (A2)**: `CP_128k vs CK_128k` (`1.1258e-11 AU`, `5.2099e-10 AU/yr`) and `CP_128k vs CW_128k` (`1.1697e-11 AU`, `5.4128e-10 AU/yr`) both sit strictly below `2e-11 AU` yet diverge by `1` segment (`1424 vs 1423`), falsifying any guarantee of an identical exact crossing edge. All 8 Neon Stage 12 perturbation runs departed from the preregistered `(ep_extended, 128k)` combination and are formally reclassified as **exploratory** (realized `binary64` shifts verified at `±18 ULPs` / `±1801 ULPs`; `47.48–48.94 yr` strictly delimited as a finite-window `1345–1405` position-norm log-slope fit, not an asymptotic Lyapunov exponent).
3. **Part B Native Restarts Match Stage 12 Archive Bit-for-Bit `4/4` (H1 Passed)**: `NP_96k → P`, `NK_96k → K`, `NP_128k → P`, and `NK_128k → K` reproduce Neon's archived Stage 12 trajectories with **`0.0` max error** across all `199` new edges (`1302..1500`) and all `12,736` interior samples (`796/796` edges and `50,944/50,944` dense samples exact). All `4032/4032` `probes.csv` `ep_double` hex values match bit-for-bit, and all `16/16` continuations finish with `0` guards, `0` escapes, `0` returns, and `4/4` clock agreement.
4. **At `128k`, Subsequent Plain-Summation Integrator Drift — NOT the Inherited Edge-1301 State Alone — Drives `1424` (H2/H3/H4)**: Starting from the **bit-for-bit identical `CP_128000` state** that produced Codex's `1424` crossing, Neon Kahan continuation (`CP_128000 → K`) returns cleanly to **`1423 (-1)` (`-207.59°`)**, and Neon plain continuation (`CP_128000 → P`) also returns to **`1423 (-1)` (`-202.71°`)** — differing from `CodexArch_CP_128000` (`1424, -122.31°`) by **`80.40°`** (plain vs plain) to **`85.27°`** (plain vs Kahan). Under Kahan continuation, the pure inherited-state spread across all four `128k` states is only **`3.96°`** (`CP` adds only `+1.60°` vs `CK`; `NP` adds `+3.96°` vs `NK`), nowhere near the `29.24°` margin to `-180°`. Meanwhile, Neon's own plain summation after `1301` injects **`+23.28°`** of lag even from the Kahan state `NK_128000` (`NK_128000 → P = -185.96°`).
5. **Decisive `96k` Counter-Finding: `CP_96000 → P` Jumps to `1426 (-1)`**: At `96,000` steps/H, starting from the **bit-for-bit identical `CP_96000` state** that yielded `1423 (-1)` in both `CodexArch_CP_96000` (`-203.01°`) and `CP_96000 → K` (`-208.44°`, pure inherited offset `+0.83°`), Neon's plain RK8 continuation (`CP_96000 → P`) accumulates **`+138.24°`** of post-`1301` lag and crosses at **`1426 (-1)`** on all four clocks (`1423 = -70.21°`, `1424 = -105.63°`, `1425 = -175.33°`, `1426 = -231.89°`). Thus uncompensated `binary64` plain summation can independently induce `1–3` segment crossing delays in **either** team's integrator (`DOP853` or `RK8`) and at **either** step size (`128k` or `96k`). By contrast, all `8/8` Neon Kahan continuations plus `2/2` Codex Kahan archives (`10/10`) land on `1423 (-1)`, and the `6/6` Kahan-from-Kahan paths span just **`0.14°`** (`-209.30°` to `-209.16°`) across both solvers and both step sizes.

---

## 1. Part A Summary (Full Sealed Record in `verdict_A.en.md`)

Full Part A outputs are sealed in [`verdict_A.en.md`](verdict_A.en.md) ([`verdict_A.zh.md`](verdict_A.zh.md)), [`a1_archive_rescore.csv`](data/a1_archive_rescore.csv), [`a1_codex_replay.csv`](data/a1_codex_replay.csv), [`a2_threshold_audit.csv`](data/a2_threshold_audit.csv), [`a2_perturbation_audit.csv`](data/a2_perturbation_audit.csv), and [`fig1_s13_partA_audit.png`](figures/fig1_s13_partA_audit.png):
- **A1**: Codex `128k P` edge `1424 (-1)` is doubly confirmed (archive rescore + isolated scratch recompilation and 200-segment replay, `0.0` max diff across `state`, `dense`, and `records`), cleanly separated from exact-`1423` runs without invoking majority vote as ground truth.
- **A2**: The `< 2e-11 AU` exact-edge guarantee is formally retracted (`CP_128k vs CK_128k = 1.1258e-11 AU`, `CP_128k vs CW_128k = 1.1697e-11 AU`); `CP_128k − CK_128k` and `NP_128k − NK_128k` are shown to be nearly antiparallel along the same 1D tangent ray in 4D phase space; and all 8 Neon Stage 12 perturbations are reclassified as exploratory with verified realized ULP shifts.

![Stage 13 Part A Audit](figures/fig1_s13_partA_audit.png)

---

## 2. Part B Setup Verification & Native Restart Bitwise Audit

### 2.1 Pre-Run Checks & Compute Accounting ([`b_setup_checks.json`](data/b_setup_checks.json))
- `round-05/stage-13/shared/MANIFEST.sha256`, `states.bin` (`c7e6d1e7c1a01802573f379ea021f3a8f12a2962e6d7e1df7d89a3f21d073399`), `states.csv`, and `extract.py` verified exact.
- `round-05/stage-12/shared/MANIFEST.sha256` and all 200 cached `.cells` verified; [`restart_rk8_s13b.c`](src/restart_rk8_s13b.c) compiled cleanly (0 warnings) and matched **`4032/4032`** `probes.csv` `ep_double` hex values bit-for-bit.
- Parallel wall times (4 cores): `128,000` batch (8 × `25,472,000` steps) = `443.4 s`; `96,000` batch (8 × `19,104,000` steps) = `343.9 s`.

### 2.2 Native Restart Bitwise Verification ([`b_native_restarts.csv`](data/b_native_restarts.csv))

| Native Restart | Steps/H | Edge `1301` Exact | `199` New Edges (`1302..1500`) Exact | `12,736` Dense Samples Exact | Max Edge Diff | Max Dense Diff |
|---|---:|---|---|---|---:|---:|
| `NP_96000 → P` | 96,000 | **True** | **True** | **True** | `0.0` | `0.0` |
| `NK_96000 → K` | 96,000 | **True** | **True** | **True** | `0.0` | `0.0` |
| `NP_128000 → P` | 128,000 | **True** | **True** | **True** | `0.0` | `0.0` |
| `NK_128000 → K` | 128,000 | **True** | **True** | **True** | `0.0` | `0.0` |

**H1 Verdict**: `4/4` native restarts pass with zero-bit discrepancy (`796/796` edges, `50,944/50,944` interior samples), confirming exact equivalence between the Stage 13 restart engine and Stage 12 archived runs.

---

## 3. Complete 16-Path Continuation Results ([`b_events.csv`](data/b_events.csv), [`b_edges_1422_1425.csv`](data/b_edges_1422_1425.csv))

All 16 paths completed to `cutoff_seg = 1500` with `total_guards = 0`, `escaped = False`, `n_returns = 0`, and `4/4` identical clocks (`raw = med3 = persist3 = phys_raw`):

| Run ID | Steps/H | Source | Cont. Add | Native? | 4-Clock `T (sign)` | `1422` (°) | `1423` (°) | `1424` (°) | `1425` (°) | Lag at `1423` vs `NK_128K` (°) |
|---|---:|---|---|---|---|---:|---:|---:|---:|---:|
| **`CP_96000 → P`** | **96,000** | **CP** | **P** | No | **`1426 (-1)`** | **-54.80** | **-70.21** | **-105.63** | **-175.33** | **`+139.03`** |
| `CP_96000 → K` | 96,000 | CP | K | No | `1423 (-1)` | -138.70 | -208.44 | -267.30 | -297.90 | `+0.80` |
| `CK_96000 → P` | 96,000 | CK | P | No | `1423 (-1)` | -134.28 | -203.60 | -259.68 | -295.41 | `+5.64` |
| `CK_96000 → K` | 96,000 | CK | K | No | `1423 (-1)` | -139.11 | -209.16 | -267.98 | -298.25 | `+0.08` |
| `NP_96000 → P` | 96,000 | NP | P | Yes | `1423 (-1)` | -138.69 | -208.43 | -267.29 | -297.89 | `+0.81` |
| `NP_96000 → K` | 96,000 | NP | K | No | `1423 (-1)` | -139.14 | -209.18 | -267.99 | -298.19 | `+0.06` |
| `NK_96000 → P` | 96,000 | NK | P | No | `1423 (-1)` | -139.48 | -209.31 | -267.87 | -297.19 | `-0.07` |
| `NK_96000 → K` | 96,000 | NK | K | Yes | `1423 (-1)` | -139.28 | -209.27 | -267.97 | -297.81 | `-0.03` |
| **`CP_128000 → P`** | **128,000** | **CP** | **P** | No | **`1423 (-1)`** | **-138.18** | **-202.71** | **-262.94** | **-294.14** | **`+6.53`** |
| **`CP_128000 → K`** | **128,000** | **CP** | **K** | No | **`1423 (-1)`** | **-138.46** | **-207.59** | **-267.04** | **-298.16** | **`+1.65`** |
| `CK_128000 → P` | 128,000 | CK | P | No | `1423 (-1)` | -141.52 | -204.38 | -261.54 | -295.54 | `+4.86` |
| `CK_128000 → K` | 128,000 | CK | K | No | `1423 (-1)` | -139.14 | -209.18 | -267.99 | -298.19 | `+0.06` |
| `NP_128000 → P` | 128,000 | NP | P | Yes | `1423 (-1)` | -120.05 | -185.08 | -246.36 | -288.58 | `+24.16` |
| `NP_128000 → K` | 128,000 | NP | K | No | `1423 (-1)` | -141.28 | -205.28 | -262.39 | -294.68 | `+3.96` |
| `NK_128000 → P` | 128,000 | NK | P | No | `1423 (-1)` | -122.97 | -185.96 | -248.41 | -289.21 | `+23.28` |
| `NK_128000 → K` | 128,000 | NK | K | Yes | `1423 (-1)` | -139.22 | -209.24 | -267.99 | -297.99 | `0.00` |

*Note: `CP_96000 → P` reaches `-231.89°` at edge `1426` (`1425 = -175.33°`, `4.67°` short of `-180°`).*

---

## 4. Causal Decomposition: Inherited Edge-1301 State vs Subsequent Integrator & Summation

### 4.1 Focus 2×2 Table: `128k` `CP/NP` Ordinary-Summation Crossover

| Edge-`1301` Handoff State (`128k`) | Continued by Neon RK8 Plain (`→ P`) | Continued by Codex `DOP853` Plain | Continued by Neon RK8 Kahan (`→ K`, ref) |
|---|---|---|---|
| **`CP_128000`** | **`1423 (-1)`** (`1423 = -202.71°`) | **`1424 (-1)`** (`1423 = -122.31°`, Stage 12 archive) | `1423 (-1)` (`1423 = -207.59°`) |
| **`NP_128000`** | **`1423 (-1)`** (`1423 = -185.08°`, bitwise native) | *Awaits post-seal cross-review with Codex's sealed archive* | `1423 (-1)` (`1423 = -205.28°`) |

### 4.2 Fixed-Step-Size Contrast Matrix (Full 28 Contrasts in [`b_contrasts.csv`](data/b_contrasts.csv))

| Contrast Axis | Steps/H | Path 1 vs Path 2 | `T1 vs T2` | `‖Δq_1301‖` (AU) | `‖Δq_1302‖` (AU) | `‖Δq_1303‖` (AU) | `Δθ_1423` (°) | `>1°` / `>10°` / `>90°` Edges |
|---|---:|---|---|---:|---:|---:|---:|---|
| **Inherited state (fixed Kahan)** | 128k | `CP→K` vs `CK→K` | `1423 vs 1423` | `1.13e-11` | `3.46e-11` | `3.89e-11` | **`+1.60`** | `1403 / 1440 / 1447` |
| **Inherited state (fixed Kahan)** | 128k | `NP→K` vs `NK→K` | `1423 vs 1423` | `1.94e-11` | `5.13e-11` | `5.58e-11` | **`+3.96`** | `1401 / 1428 / 1435` |
| **Inherited state (fixed Kahan)** | 128k | `CK→K` vs `NK→K` | `1423 vs 1423` | `1.58e-12` | `3.67e-12` | `3.88e-12` | **`+0.06`** | `1442 / 1446 / 1458` |
| **Inherited state (fixed Kahan)** | 96k | `CP→K` vs `CK→K` | `1423 vs 1423` | `6.80e-12` | `2.27e-11` | `2.55e-11` | **`+0.72`** | `1409 / 1430 / 1473` |
| **Subsequent summation (fixed 1301)** | 128k | `CP→P` vs `CP→K` | `1423 vs 1423` | `0.0` | `8.66e-12` | `2.00e-11` | **`+4.88`** | `1409 / 1430 / 1435` |
| **Subsequent summation (fixed 1301)** | 128k | `NP→P` vs `NP→K` | `1423 vs 1423` | `0.0` | `5.26e-12` | `3.37e-12` | **`+20.21`** | `1403 / 1421 / 1442` |
| **Subsequent summation (fixed 1301)** | 128k | `NK→P` vs `NK→K` | `1423 vs 1423` | `0.0` | `1.32e-11` | `3.92e-11` | **`+23.28`** | `1401 / 1421 / 1445` |
| **Subsequent summation (fixed 1301)** | **96k** | **`CP→P` vs `CP→K`** | **`1426 vs 1423`** | **`0.0`** | **`1.23e-13`** | **`7.17e-12`** | **`+138.24`** | **`1399 / 1409 / 1423`** |
| **Subsequent solver (fixed 1301)** | **128k** | **`CodexArch_CP` vs `CP→P`** | **`1424 vs 1423`** | **`0.0`** | **`1.63e-11`** | **`2.61e-11`** | **`+80.40`** | **`1397 / 1409 / 1443`** |
| **Subsequent solver (fixed 1301)** | 128k | `CodexArch_CK` vs `CK→K` | `1423 vs 1423` | `0.0` | `6.06e-13` | `2.14e-12` | **`-0.08`** | `1409 / 1441 / 1445` |
| **Subsequent solver (fixed 1301)** | **96k** | **`CodexArch_CP` vs `CP→P`** | **`1423 vs 1426`** | **`0.0`** | **`1.77e-12`** | **`8.03e-12`** | **`-132.81`** | **`1399 / 1418 / 1423`** |
| **Subsequent solver (fixed 1301)** | 96k | `CodexArch_CK` vs `CK→K` | `1423 vs 1423` | `0.0` | `1.59e-12` | `3.56e-12` | **`-0.14`** | `1429 / 1445 / 1490` |

### 4.3 Physical & Numerical Mechanism

1. **Clear Separation of Contributions**:
   - Once post-`1301` rounding drift is suppressed via Kahan summation, the pure inherited edge-`1301` offset (`1.13e-11 AU` for `CP vs CK`, `1.94e-11 AU` for `NP vs NK` at `128k`) accounts for only **`+1.60°`** and **`+3.96°`** at edge `1423` — far below the `29.24°` margin separating `-209.24°` from `-180°`.
   - Conversely, starting from **zero initial difference (`0.0`) at edge `1301`**, changing the post-`1301` summation arithmetic or plain-addition integrator yields **`+23.28°`** (`NK_128000 → P vs K`), **`+80.40°`** (`CodexArch_CP_128000 vs CP_128000 → P`, `1424 vs 1423`), and **`+138.24°`** (`CP_96000 → P vs CP_96000 → K`, `1426 vs 1423`).
   - When both integrators use Kahan summation from the exact same `CK` state (`Codex DOP853` vs `Neon RK8`), the cross-solver discrepancy at edge `1423` collapses to **`-0.08°`** (`128k`) and **`-0.14°`** (`96k`).
2. **Symmetric Vulnerability of Uncompensated Plain Summation**:
   - As shown in [fig3_s13_partB_divergence.png](figures/fig3_s13_partB_divergence.png), uncompensated `binary64` addition accumulates continuous step-by-step rounding bias during segments `1301–1345`, pushing initially identical (`0.0`) trajectories apart to `~10^-9 AU` before entering the `1345–1405` local amplification window — overtaking Kahan-continued pairs that started `10^-11 AU` apart!
   - Because that net rounding bias depends on the bit-level interaction between state trajectory, Runge–Kutta stage structure (`DOP853` vs `RK8`), and step size `h`, it is neither monotonic in `N` nor unique to one team: Codex plain `DOP853` shifts to `1424` on `CP_128000`, while Neon plain `RK8` shifts to `1426` on `CP_96000`.

![Stage 13 Part B Crossover](figures/fig2_s13_partB_crossover.png)

![Stage 13 Part B Divergence](figures/fig3_s13_partB_divergence.png)

---

## 5. Limitations & Strict Scope Boundaries

1. **Single-Phase, Single-Arm Scope**: All findings apply strictly to V1 Phase 9 (`p09`) on the `L=20` `10:2`-removed arm with the shared `ep_double` ephemeris; no extrapolation to other phases, other arms, or closed `U1–U3`.
2. **Cross-Step-Size Confounding**: Comparisons across `96,000` vs `128,000` confound edge-`1301` handoff state and step size; all primary causal contrasts are strictly within fixed `N`.
3. **No Majority-Vote Truth Claim**: We do not infer ground truth from path counts; our causal conclusion rests on cross-solver/cross-step convergence under Kahan (`0.14°` total spread across `6/6` Kahan-from-Kahan runs) combined with direct zero-initial-gap counterexamples showing plain addition generates `+23°` to `+138°` drift after `1301`.
4. **Remaining Cross-Review Cell**: The `NP_128000 → Codex DOP853 plain` cell of the `128k` `CP/NP` 2×2 table belongs to Codex's independent sealed archive and will complete the symmetric 2×2 matrix during post-seal cross-review.
