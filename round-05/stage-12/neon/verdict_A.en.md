# Round 5 Stage 12 · Part A Independent First Verdict (Neon)

**Preregistration commit**: `2f19c2d8ea17cbe41d459769864eadf03a955877` (`seal_A_prereg.txt` SHA-256: `38ccbaaa5f2218aa3a79313772894e511590f9c54f4da3587091ed558abe6a02`)  
**Baseline & isolation**: Built on `ec7517b`; V1 phase 9 (`p09`) edge-1300 unmodified state under original Stage 11 conditions only. **Zero files from Part B (`round-05/stage-12/shared/`) were read or used in Part A**; `U1–U3` remain closed.

---

## 1. Executive Summary

| Verification Target | Evidence Layer | Independent Verdict | Key Quantitative Basis |
| :--- | :--- | :--- | :--- |
| **A1 (Edge-1477 positive crossing)** | Layer 1: Archive rescoring (8 runs) | **Confirmed** | Neon's independent reader reproduces `128k mass` crossing positively at `1477` (`+174.873770° → +207.515870°`, 4/4 clocks = `1477`, 0 returns), `both` & both `96k` censored, and 100% bitwise-identical massive-body trajectories (`0.0` max diff). |
| **A1 (Edge-1477 positive crossing)** | Layer 2: Codex scratch replay (4 runs) | **100% bitwise reproduced on this host** | Freshly compiled & replayed `mass`/`both` (`96k`, `128k`) in isolated scratch space match Stage 11 archived edges (`201`), dense (`12,800`), and fine (`3,201`) states **bitwise (`0.0` diff on 4/4 runs)**; replayed `mass` vs `both` share bitwise-identical massive bodies, with `128k mass` hitting `1477 (+1)`. |
| **A1 (Planet final-addition sensitivity)** | Layer 3: Independent Neon RK8 paired test (8 runs) | **Macroscopic trajectory sensitivity confirmed; first-crossing decision NOT flipped** | In Neon's independent 13-stage RK8 solver, matched-background pairs `(ordinary vs planet)` and `(mass vs both)` share 100% bitwise-identical massive bodies; changing only the planet's final addition drives **>90° up to 455.67°** downstream angular divergence, yet all 8/8 runs cross negatively at exact edge **`1423`** (4/4 clocks, 0 returns) and never reproduce `+1477`. |
| **A2 (~248-year shape effect)** | Independent Neon RK8 (14 runs, `96k` & `128k`) | **14/14 exact 0-edge replication** | All 6 shape-curve identities verified; all 7 arms × 2 grids match Codex target edges with **0 error** (`base=1384`; short `1380/1380/1383`; long `1390/1406/1390`); both long deformations advance cosine by **exact −16 H (−247.950 yr, within `16 ± 1 H`)**; **6/6 within-duration directions** match Codex. |

---

## 2. A1 Detailed Findings Across Three Strictly Separated Evidence Layers

### 2.1 Layer 1 — Independent Rescoring of Archived Stage 11 States (Copy)
All 8 archived `.npz` files (`reference/w10_{96000,128000}.npz`, `extra/{mass,tracer,both}_{96000,128000}.npz`) were copied to scratch space and rescored with Neon's independent event reader (`data/a1_archive_rescore.csv`, `data/a1_archive_pairs.csv`):

| Steps/seg | Mode | `raw` | Dir | `med3` / `persist3` / `phys_raw` | `θ_1476 (°)` | `θ_1477 (°)` | `θ_1478 (°)` | `θ_1500 (°)` | Returns | Matches `sums.csv` |
| ---: | :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| 96,000 | `w10` | `>1500` | `0` | `>1500 / >1500 / >1500` | `+49.2672` | `+24.4404` | `+23.5952` | `+26.2732` | `0` | Exact |
| 96,000 | `mass` | `>1500` | `0` | `>1500 / >1500 / >1500` | `+53.1892` | `+17.2748` | `+0.4949` | `+25.5604` | `0` | Exact |
| 96,000 | `tracer` | `>1500` | `0` | `>1500 / >1500 / >1500` | `+53.4480` | `+36.7694` | `-2.5483` | `+26.3065` | `0` | Exact |
| 96,000 | `both` | `>1500` | `0` | `>1500 / >1500 / >1500` | `+32.3634` | `+33.2690` | `+1.0478` | `+44.4296` | `0` | Exact |
| 128,000 | `w10` | `>1500` | `0` | `>1500 / >1500 / >1500` | `+47.8391` | `+25.0088` | `+33.3432` | `+25.4148` | `0` | Exact |
| 128,000 | **`mass`** | **`1477`** | **`+1`** | **`1477 / 1477 / 1477`** | **`+174.8738`** | **`+207.5159`** | **`+198.0434`** | **`+556.0915`** | **`0`** | **Exact** |
| 128,000 | `tracer` | `>1500` | `0` | `>1500 / >1500 / >1500` | `+52.8263` | `+22.7707` | `+32.1286` | `+34.4922` | `0` | Exact |
| 128,000 | `both` | `>1500` | `0` | `>1500 / >1500 / >1500` | `+18.5488` | `+28.4100` | `+2.4829` | `+5.6997` | `0` | Exact |

- All 8 runs terminate cleanly at cutoff `1500` (0 guards, 0 escapes); `128k mass` peaks at `557.974°` (edge `1498`), whereas the other 7 peak at `81.057°` (edge `1331`). Massive-body trajectories for `(mass vs both)` and `(w10 vs tracer)` are 100% bitwise identical (`0.0` max diff) on all edges, dense samples, and fine samples.
- **Segregated record (distinct Stage 11 "1477" event)**: Neon's Stage 11 `m = 0.25, w = 0.50, tol145` (`data/a1_separate_tol145_1477.csv`) crosses **negatively at edge `1431`** (all 4 clocks = `1431`, peak `484.918°` at edge `1468`) and executes its single **return at edge `1477`** (terminal `+127.541°`). It is physically and statistically distinct from the `128k mass` positive first crossing at `1477`.

### 2.2 Layer 2 — Actual Scratch Replay of Codex `mass` & `both` (`96k`, `128k`)
Copying `round-05/stage-11/cross-review/{src,inputs,postcheck.py}` into isolated scratch space, recompiling from scratch with Codex's exact flags (`gcc 13.3.0`, `-O3 -march=native -fno-math-errno -ffp-contract=off`), and re-executing `mass` and `both` at `96k` and `128k` (`data/a1_codex_replay.csv`, `data/a1_codex_replay_pairs.csv`):
- **Replay vs Archive**: All 4 replayed runs are **100% bitwise identical (`0.0` max diff)** to the Stage 11 archived files across all 201 edges, 12,800 dense samples, and 3,201 fine seg-0 samples.
- **Replayed `mass` vs `both` background identity & divergence**:
  - `96k`: Bitwise-identical massive bodies across all edges, dense, and fine samples (`0.0` diff); earliest planet divergence occurs at fine index `1` (`5.551e-17 AU`), reaching `3.647e-12 AU` (`dtheta = -5.757e-10°`) at edge `1301`; outer-angle difference first exceeds `1°` at `1409` and `10°` at `1418`, never exceeding `90°` (peak diff `37.303°`); both remain censored (`>1500`, 0 returns).
  - `128k`: Bitwise-identical massive bodies across all edges, dense, and fine samples (`0.0` diff); earliest planet divergence occurs at fine index `1` (`1.862e-16 AU`), reaching `1.058e-12 AU` (`dtheta = +8.305e-11°`) at edge `1301`; outer-angle difference exceeds `1°` at `1409`, `10°` at `1412`, and `90°` at `1422` (peak diff `574.650°`); `mass` advances `+174.874° → +207.516° → +198.043°` across edges `1476–1478` (`T = 1477`, direction `+1`, 0 returns, terminal `+556.092°`), while `both` stays censored (`>1500`, terminal `+5.700°`).

### 2.3 Layer 3 — Independent Neon RK8 Paired 4-Mode Kahan Test (`96k`, `128k`)
In Neon's independent 13-stage Cooper–Verner RK8 engine (`src/canonical_s12_a.c`, `-ffp-contract=off`, per-segment Kahan reset), all 4 modes (`ordinary`, `mass`, `planet`, `both`) were run at `m = 0.50, w = 0.10` on both `96k` and `128k` (8 runs, 0 guards, 0 escapes, 0 returns; `data/a1_neon_events.csv`, `data/a1_neon_pairs.csv`):

| Steps/seg | Mode | `raw` | Dir | 4 Clocks Agree | `θ_1477 (°)` | `θ_1500 (°)` | Matched-Bg Massive Bitwise Equal | First `>1° / >10° / >90°` | Peak Pair Diff `(°)` |
| ---: | :--- | ---: | ---: | :--- | ---: | ---: | :--- | :--- | ---: |
| 96,000 | `ordinary` | `1423` | `-1` | All `1423` | `-864.49` | `-1203.10` | vs `planet`: **True (0.0)** | `1399 / 1436 / 1458` | `308.63` |
| 96,000 | `planet` | `1423` | `-1` | All `1423` | `-1047.49` | `-894.47` | (same) | (same) | (same) |
| 96,000 | `mass` | `1423` | `-1` | All `1423` | `-970.84` | `-1060.64` | vs `both`: **True (0.0)** | `1399 / 1430 / 1434` | `295.51` |
| 96,000 | `both` | `1423` | `-1` | All `1423` | `-1008.81` | `-1356.15` | (same) | (same) | (same) |
| 128,000 | `ordinary` | `1423` | `-1` | All `1423` | `-1012.12` | `-1376.69` | vs `planet`: **True (0.0)** | `1401 / 1430 / -` | `69.09` |
| 128,000 | `planet` | `1423` | `-1` | All `1423` | `-998.35` | `-1318.64` | (same) | (same) | (same) |
| 128,000 | `mass` | `1423` | `-1` | All `1423` | `-627.11` | `-969.81` | vs `both`: **True (0.0)** | `1424 / 1430 / 1434` | **`455.67`** |
| 128,000 | `both` | `1423` | `-1` | All `1423` | `-1002.49` | `-1346.34` | (same) | (same) | (same) |

**Scientific interpretation (preserving non-flip and opposite sign verbatim)**:
1. Even in Neon's completely independent RK8 solver, changing only the planet's final addition on a 100% bitwise-identical massive-body background injects `5.55e-17`–`2.29e-16 AU` at fine sample `1` (`1.92e-12`–`1.88e-11 AU` at edge `1301`) and amplifies downstream into **69°–455.67° macroscopic outer-angle divergence** (3/4 matched-background pairs exceed `90°`).
2. However, because Neon RK8's three-body background places the trajectory on the **negative-crossing side** of the `1395–1405` separatrix (and compensating the massive bodies shifts the background by `3.84e-6`–`7.90e-6` by edge `1500`, still remaining on the negative-crossing side), all 8/8 Neon RK8 runs lock onto exact edge **`1423` (`-1`)** without flipping the first-crossing decision.
3. This directly demonstrates why Part B must prescribe a single shared high-precision binary+companion ephemeris to cleanly isolate planet-only numerical error from solver-specific background drift.

---

## 3. A2 Independent Verification of the ~248-Year Smooth-Curve Shape Effect

### 3.1 Shape-Curve Identity Verification (`data/a2_shape_checks.csv`)
Across all 6 `(w ∈ {0.25, 0.50}, ε ∈ {-0.30, 0, +0.30})` profiles:
- Endpoints & midpoint: $F_\varepsilon(0)=0$, $F_\varepsilon(0.5)=0.5$ (err $\le 5.6\times10^{-17}$), $F_\varepsilon(1)=1$; strictly $0/1$ outside $[0, 1]$.
- Zero endpoint slopes & monotonicity: analytic $F_\varepsilon'(0)=F_\varepsilon'(1)=0$, $\min F_\varepsilon' = 0$.
- Unique maximum rate: $\max_u F_\varepsilon'(u) = \pi/2 = 1.5707963267948966$ at $u = 0.5$ (`0.0` error), corresponding to `0.405449 yr⁻¹` (`w=0.25`) and `0.202725 yr⁻¹` (`w=0.50`).
- Area & segment-1300 exposure: $\int_0^1 F_\varepsilon(u)\,du = 0.5$ (err $\le 5.6\times10^{-17}$), and integer-step midpoint exposure over segment 1300 equals exact `0.500000000000 H` on both `96k` and `128k`.

### 3.2 Absolute Edges, Primary Magnitude (`16 ± 1 H`), & All Six Within-Duration Contrasts
All 14 independent Neon RK8 runs complete through edge `1500` with 0 guards, 0 escapes, 0 returns, identical 4-clock readings (`raw = med3 = persist3 = phys_raw`), and bitwise-identical massive bodies across all 7 arms per resolution (`data/a2_neon_events.csv`, `data/a2_neon_directions.csv`):

| Arm | $w$ | $\varepsilon$ | Neon `96k` | Neon `128k` | Codex Target | Error | $\Delta T$ vs `base` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `base` | — | `0.00` | **`1384`** (`-1`) | **`1384`** (`-1`) | `1384` | **`0`** | `0` |
| `qminus` | `0.25` | `-0.30` | **`1380`** (`-1`) | **`1380`** (`-1`) | `1380` | **`0`** | `-4 H (-61.99 yr)` |
| `qcos` | `0.25` | `0.00` | **`1380`** (`-1`) | **`1380`** (`-1`) | `1380` | **`0`** | `-4 H (-61.99 yr)` |
| `qplus` | `0.25` | `+0.30` | **`1383`** (`-1`) | **`1383`** (`-1`) | `1383` | **`0`** | `-1 H (-15.50 yr)` |
| `hminus` | `0.50` | `-0.30` | **`1390`** (`-1`) | **`1390`** (`-1`) | `1390` | **`0`** | `+6 H (+92.98 yr)` |
| `hcos` | `0.50` | `0.00` | **`1406`** (`-1`) | **`1406`** (`-1`) | `1406` | **`0`** | `+22 H (+340.93 yr)` |
| `hplus` | `0.50` | `+0.30` | **`1390`** (`-1`) | **`1390`** (`-1`) | `1390` | **`0`** | `+6 H (+92.98 yr)` |

All 6 within-duration contrasts (same-sign and strictly `> 1` edge criterion):

| Pair (`left` vs `right`) | Neon `96k` | Neon `128k` | Shift (yr) | Neon Sign | Codex Sign | Direction Match | `16 ± 1 H` Check |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| **`hminus` vs `hcos`** (primary) | **`-16`** | **`-16`** | **`-247.950`** | **`-1`** | `-1` | **Yes** | **Exact (−16 H)** |
| **`hplus` vs `hcos`** (primary) | **`-16`** | **`-16`** | **`-247.950`** | **`-1`** | `-1` | **Yes** | **Exact (−16 H)** |
| `hplus` vs `hminus` | `0` | `0` | `0.000` | `0` | `0` | **Yes** | — |
| `qminus` vs `qcos` | `0` | `0` | `0.000` | `0` | `0` | **Yes** | — |
| `qplus` vs `qcos` | `+3` | `+3` | `+46.491` | `+1` | `+1` | **Yes** | — |
| `qplus` vs `qminus` | `+3` | `+3` | `+46.491` | `+1` | `+1` | **Yes** | — |

**Conclusion**: On an independent 13-stage RK8 integrator, A2 replicates **14/14 absolute edges with 0 error**, **6/6 within-duration directions**, and the **exact −16 H (−247.950 yr)** advance of both matched-area, matched-max-slope long deformations relative to the cosine ramp.

---

## 4. Reproducibility & Local Seal

- **Environment**: `Intel(R) Xeon(R) Platinum 8581C @ 2.10GHz` (4 cores), Ubuntu 24.04, `gcc 13.3.0` (`-O3 -march=native -fno-math-errno -ffp-contract=off -Wall -Wextra -shared -fPIC -lm`), Python `3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`.
- **Replay commands**:
  ```bash
  python3 round-05/stage-12/neon/src/run_s12_a.py --mode all
  python3 round-05/stage-12/neon/src/plot_s12_a.py
  ```
- **Figure**: `figures/fig1_s12_partA_verification.png`.
- **Seal policy**: This bilingual first verdict, all Part A code, 26 raw trajectories, diagnostics, and `seal_A_final.txt` are sealed locally prior to starting Part B, and are not exchanged prior to final approval.
