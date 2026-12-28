# Round 05 Stage 14 Part A — First Independent Verdict (Neon)

- **Stage & Pinned Archive**: Round 05 Stage 14 — Part A (independent audit of Stage 13 archive `4fc7101bf377836184c3b3da185cdf1a8e3dc7d3`; current baseline `1c0b834`).
- **Part A Preregistration Seal**: `2f0adb90f7e28bc92a28f13593c125fe930f2a56` (`seal_A_prereg.txt` SHA-256: `bfe988b70711d7d039e688c8ffcd425cfa064c7c17050af9d778df6448be78ad`).
- **Stage Isolation Statement**: This initial verdict covers Part A exclusively (independent rescore of all 32 Stage 13 continuations and isolated Codex `NP/NK` replay). No Part B `10:2 × 11:2` code or integrations have been written or executed prior to sealing `seal_A_final.txt`. `U1–U3` remain strictly closed.

---

## 1. Manifest & Archive Integrity Verification

All manifest and block checksums verified cleanly via [`run_s14_a.py`](src/run_s14_a.py) (full record in [`a_archive_checks.json`](data/a_archive_checks.json)):
- `round-05/stage-13/codex/MANIFEST.sha256`, `round-05/stage-13/neon/seal_final.txt`, `round-05/stage-13/cross-review/MANIFEST.sha256`: **OK**
- `round-05/stage-12/shared/MANIFEST.sha256`, `round-05/stage-13/shared/MANIFEST.sha256`, and all `200` cached `.cells`: **OK**
- Independent reading and rescoring of all **32** raw Stage 13 continuations (16 Codex + 16 Neon), subsequently cross-checked against `round-05/stage-13/cross-review/events.csv`, yields **32/32 exact matches on `T` and `sign`** and **`0.000e+00°` max absolute difference at edge `1423`**. All 32 paths satisfy `4/4` clock identity (`raw = med3 = persist3 = phys_raw`), `0` returns, `0` recrossings, `0` guards, `escaped = False`, and exact common cutoffs `1500` (`raw`/`phys`), `1499` (`med3`), and `1498` (`persist3`) ([`a_32_rescore.csv`](data/a_32_rescore.csv)).

---

## 2. A1 Verdict: Complete 2×2 Ordinary Crossover & Difference-in-Differences

Full outputs in [`a1_crossover_did.csv`](data/a1_crossover_did.csv) and [`a1_single_factor.csv`](data/a1_single_factor.csv).

### 2.1 Complete 2×2 Ordinary Matrix (Rows: `CP/NP`; Columns: `Codex/Neon`; all negative `-1`)

| Steps/H | Seed | Codex Plain (`P`) | Neon Plain (`P`) | `Neon − Codex` (segs / `1423` deg) |
|---:|---|---|---|---|
| **128k** | `CP` | **`1424 (-122.3129°)`** | `1423 (-202.7086°)` | `-1` seg / `-80.3957°` |
| **128k** | `NP` | `1423 (-208.7599°)` | `1423 (-185.0763°)` | `0` seg / `+23.6836°` |
| **128k DiD (`NP − CP`)** | — | — | — | **`+1` seg / `+104.0793°` (`+104.08°`)** |
| **96k** | `CP` | `1423 (-203.0149°)` | **`1426 (-70.2065°)`** | `+3` segs / `+132.8084°` |
| **96k** | `NP` | `1423 (-205.6853°)` | `1423 (-208.4328°)` | `0` seg / `-2.7475°` |
| **96k DiD (`NP − CP`)** | — | — | — | **`-3` segs / `-135.5559°` (`-135.56°`)** |

- **Codex receiving `NP` confirmed**: `128k NP → Codex P` crosses at `1423 (-1)` (`-208.7599°`) and `96k NP → Codex P` crosses at `1423 (-1)` (`-205.6853°`), with `0` returns and `0` guards.
- **Single-factor swaps**: Around both delayed cells (`128k CP → Codex P = 1424` and `96k CP → Neon P = 1426`), changing any single factor — start (`CP → NP`), receiver (`Codex ↔ Neon`), or final addition (`P → K`) — restores **`1423 (-1)` in `6/6` cases** (angle shifts `-86.45° / -80.40° / -86.48°` and `-138.23° / -132.81° / -138.24°`).
- **Conclusion**: Start state and receiving ordinary-addition implementation interact strongly (`DiD = +1 / -3` boundaries, `+104.08° / -135.56°`), preventing any fixed-percentage attribution; because the edge-`1301` handoff states also change between `96k` and `128k`, the reversal between grids cannot be attributed solely to step size.

---

## 3. A2 Verdict: Closer-Starts Counterexample (Fixed Neon `96k` Ordinary: `CP` vs `NP`)

Full metrics in [`a2_closer_starts.csv`](data/a2_closer_starts.csv):
- Holding Neon `96k` ordinary continuation fixed, `CP_96000` vs `NP_96000` differs at edge `1301` by `dx = +2.9061e-12 AU`, `dy = +2.1297e-12 AU`, `dpx = -8.2069e-11 AU/yr`, `dpy = +1.4247e-10 AU/yr` — a **position gap of `3.6029e-12 AU` (`~53.9 cm`)** and a **canonical momentum gap of `1.6441e-10 AU/yr`**.
- Edges `1422–1426`:
  - `CP_96000 → Neon P`: `-54.80°`, `-70.21°`, `-105.63°`, `-175.33°`, `-231.89°` → **`T = 1426 (-1)`**.
  - `NP_96000 → Neon P`: `-138.69°`, `-208.43°`, `-267.29°`, `-297.89°`, `-325.12°` → **`T = 1423 (-1)`**.
- **Verdict**: Even at `3.603e-12 AU` (`3.1×` closer than the Stage 12 `1.126e-11 AU` counterexample) under the **identical receiving ordinary solver**, the first crossing still shifts by **3 segments (`46.49 yr`)**, decisively falsifying any "small separation guarantees `≤ 1`-boundary agreement" rule. Three distinct concepts must remain separated: (1) this is a **joint position-and-momentum** state difference; (2) it is **not** a position-only perturbation; and (3) small pairwise separation does not measure error relative to truth.

---

## 4. A3 Verdict: Limits of Compensation & Winding vs Circular Distance

Exact enumerations and values in [`a3_compensation_limits.csv`](data/a3_compensation_limits.csv) and [`a3_k_sets.json`](data/a3_k_sets.json):

| Compensated Set | Count | Exact Membership | All `1423 (-1)`? | Edge-`1423` Range (°) | Edge-`1423` Spread (°) | Min Negative Overshoot (°) |
|---|---:|---|---|---|---:|---:|
| Original `6` K-to-K | 6 | Neon `CK/NK→K` (`96k/128k`) + Codex `CK→K` (`96k/128k`) | **True** | `-209.2987` to `-209.1614` | **`0.1373`** (`~0.14°`) | `29.1614` (`neon_96k_CK_K`) |
| All `8` K-to-K | 8 | Above 6 + Codex `NK→K` (`96k/128k`) | **True** | `-209.2987` to `-208.8981` | **`0.4006`** (`~0.40°`) | `28.8981` (`codex_96k_NK_K`) |
| All `16` ending in K | 16 | All `CP/CK/NP/NK → K` across both teams & grids | **True** | `-209.2987` to `-204.4155` | **`4.8832`** (`~4.88°`) | **`24.4155`** (`~24.42°`, `codex_128k_NP_K`) |

- **Accumulated winding vs circular distance at edge `1500`**: Starting from `128k NK` under both compensated solvers yields `Codex NK→K = -988.8189°` vs `Neon NK→K = -1817.3099°` at edge `1500` — an unwrapped separation of **`828.4909°` (`2.301` full winding turns)**, whereas the circular distance `mod 360°` is **`108.4909°`**. Compensation stabilizes the first crossing (`1423`) across all 16 paths, but does not prevent strong post-crossing nonlinear winding divergence by `1500`.

---

## 5. A4 Verdict: Isolated Codex `NP/NK` Replay & Three Evidence Tiers

In an isolated copy of `round-05/stage-13/codex` with archived `data/` moved aside and empty `data/` created (`EP12`, `CACHE12`, `SRC12` set), `integrate.preflight()` passed in `4.28 s` (`336` probes + first-segment native checks exact), followed by parallel `integrate.job((96000, 1, deadline))` (`260.43 s`) and `integrate.job((128000, 1, deadline))` (`352.59 s`). Full results in [`a4_codex_replay.csv`](data/a4_codex_replay.csv), [`a4_replay_log.txt`](data/a4_replay_log.txt), and [`data/a4_replay_states/`](data/a4_replay_states/):

| Steps/H | Seed | Cont. Add | `state` (200×4) Exact | `dense` (199×64×4) Exact | `records` (199×3) Exact | First Diff | 4-Clock `T` | `1423` (°) | `1500` (°) |
|---:|---|---|---|---|---|---|---:|---:|---:|
| 96,000 | `NP` | `P` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -205.6853 | -1247.8457 |
| 96,000 | `NP` | `K` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -208.4748 | -844.1841 |
| 96,000 | `NK` | `P` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -202.5431 | -1175.0879 |
| 96,000 | `NK` | `K` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -208.8981 | -1313.1264 |
| 128,000 | `NP` | `P` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -208.7599 | -1111.8075 |
| 128,000 | `NP` | `K` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -204.4155 | -1162.7345 |
| 128,000 | `NK` | `P` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -187.7867 | -535.4048 |
| 128,000 | `NK` | `K` | **True** | **True** | **True** | None (`0.0`) | `1423 (-1)` | -209.0554 | -988.8189 |

**Strict separation of three evidence tiers**:
1. **Archived raw rescoring (`archive_rescore`)**: Independent reading and 4-clock rescoring of all 32 raw trajectories reproduces every Stage 13 cross-review boundary, sign, and angle (`0.000e+00°` max difference), ruling out scoring or aggregation discrepancies.
2. **Original-code isolated replay (`codex_isolated_replay`)**: Fresh compilation and execution of Codex's `integrate.py` on all 8 `NP/NK` continuations reproduces `1,600` edges, `101,888` interior samples, and all step/guard records bit-for-bit (`0.0` max error), establishing full cross-machine determinism.
3. **Independent-algorithm evidence (`independent_algorithm`)**: Neon's independent explicit RK8 (`16` continuations) paired with Codex's `DOP853` (`16` continuations) jointly demonstrates both the non-additive start-by-solver interaction under ordinary addition (`1424` and `1426` delays) and the `16/16` convergence to `1423 (-1)` under Kahan compensation.

![Stage 14 Part A Audit](figures/fig1_s14_partA_audit.png)
