> **Revision Notice (Stage 15 Part A Errata Copy)**: This is the complete revised copy of the read-only original [`round-05/stage-14/neon/report.en.md`](../../../stage-14/neon/report.en.md), correcting the six Section 3.1 `max |phys−can|` transcription values verified from raw data, clarifying three phrasing boundaries, and repairing relative links while keeping all Stage 14 files and seals untouched. See [`errata_table.md`](errata_table.md) and [`stage14.report.en.diff`](stage14.report.en.diff).

# Round 05 Stage 14 Independent Research Report (Neon)

- **Scope**: Round 05 Stage 14 — Part A independent audit of Stage 13 (`4fc7101`) + Part B matched 2×2 compensated `10:2 × 11:2` factorial experiment; strictly V1 Phase 9 (`p09`); **`U1–U3` strictly isolated**; zero modifications outside `round-05/stage-14/neon/`.
- **Two-Stage Local Seal Chain**:
  1. Part A Preregistration & Script: `2f0adb90f7e28bc92a28f13593c125fe930f2a56` (`seal_A_prereg.txt` SHA-256: `bfe988b70711d7d039e688c8ffcd425cfa064c7c17050af9d778df6448be78ad`)
  2. Part A First Verdict Seal (strictly before Part B): `b286dbbb02d2f29a8aca0bf608e69a11dd6d9e4b` (`seal_A_final.txt` SHA-256: `418fa8c4fcc8bcce7ef66136ce3c22bb8ea4f6eaae4ce710bac5db3ff5efd09b`)
  3. Part B Preregistration & Compensated Engine: `62bb72f12b6111d59a24ddf2808f5be7f5cc89ee` (`seal_B_prereg.txt` SHA-256: `28f3fcda336d5cd413bbb0006fbfa330a961630b489906d326c2cc264f6be07b`)

---

## Executive Summary

We first completed and locally sealed our independent audit of all 32 Stage 13 continuations and isolated Codex `NP/NK` replays (Part A), then executed the matched 2×2 synchronous-removal `10:2 × 11:2` factorial experiment on the shared prescribed ephemeris (`0001785`, `ep_double`) from original gravity edge `1300` (`states[70]`) using Neon's per-segment Kahan-compensated explicit RK8 across `96,000` and `128,000` steps/segment (`8` paths total, Part B).

**Five Core Findings**:
1. **Stage 13 Audit Verified to Zero Error (Part A)**: Independent rescoring of all 32 raw Stage 13 continuations matches the cross-review table to `0.000e+00°` at edge `1423`, confirming the 2×2 ordinary crossover DiDs (`128k: +1 seg / +104.08°`; `96k: -3 segs / -135.56°`), the closer-starts 3-segment counterexample (`3.603e-12 AU` position, `1.644e-10 AU/yr` momentum), the 6/8/16 K-set spreads (`0.14° / 0.40° / 4.88°`, min overshoot `24.42°`), and the `128k NK` edge-`1500` unwrapped winding separation (`828.49°` = `2.30` turns vs `108.49°` circular distance). Isolated Codex `integrate.py` replays for all 8 `NP/NK` paths matched archived edges (`1,600`), dense samples (`101,888`), and step records **bit-for-bit (`0.0`)** ([`verdict_A.en.md`](../../../stage-14/neon/verdict_A.en.md)).
2. **Part B Pre-Run Unit Tests & Stage 12 Agreement Passed `4/4` Bit-for-Bit**: `4032/4032` `probes.csv` `ep_double` hex values exact; zero-intervention exact (`0.0`); linear vector-field superposition relative error `<= 7.54e-13`; central finite-difference gradient relative error `1.39e-10`–`2.44e-9` for both `k=10 (m=8)` and `k=11 (m=9)` (`phi_err <= 7.1e-15 rad`); and `drop10` & `full` on both `96k` and `128k` reproduce Neon's Stage 12 K archives **bit-for-bit (`0.0` max error across `201` edges and `12,800` dense samples)**.
3. **Removing `11:2` Eliminates Any Outer-Angle Crossing Through Edge `1500` Across Both Grids and All Four Clocks**:
   - `full` (keep 10:2 & 11:2): **`F = 1384 (-1)`** (4/4 clocks; `θ_1500 = -2960.7°` / `-3113.9°`)
   - `drop10` (remove 10:2, keep 11:2): **`X = 1423 (-1)`** (4/4 clocks; `θ_1500 = -1223.0°` / `-1817.3°`)
   - `drop11` (keep 10:2, remove 11:2): **Right-censored `Y > 1500`** (`peak |Δθ| = 77.0005°`, `θ_1500 = +18.81°` / `+18.97°`, boundary margin `~103°` (`102.99947°`; 64-pt dense peak `86.76°`))
   - `both` (remove 10:2 & 11:2): **Right-censored `D > 1500`** (`peak |Δθ| = 47.6690°`, `θ_1500 = -17.99°` / `-17.97°`, boundary margin `~132.33°` (64-pt dense peak `53.28°`))
4. **Provable Identifiable Bounds & Strict Censoring Discipline on `T`**:
   - Removing `10:2` with `11:2` present: **`X − F = +39` segments (`+604.38 yr`)** (exact point value, well above the `1`-segment sampling resolution check).
   - Removing `11:2` with `10:2` present: **`Y − F > +116` segments (`> +1,797.63 yr`)** (`> +115` `med3`, `> +114` `persist3`), at least `117` integer boundaries (`3.0×` `X − F = 39`; this threefold lower bound applies strictly to integer boundary indices).
   - Removing `11:2` with `10:2` absent: **`D − X > +77` segments (`> +1,193.26 yr`)** (`> +76` `med3`, `> +75` `persist3`).
   - Removing `10:2` with `11:2` absent (`D − Y`) and interaction **`I = D − X − Y + F`**: labeled **unknown / unordered in `T`** because both `Y > 1500` and `D > 1500` are right-censored (`False` booleans in CSV under censoring indicate unidentified status, never zero effect).
5. **Pre-Crossing Nonlinear Angle Interaction, Amplitude Reduction & 3–4 Order-of-Magnitude Grid Convergence Hierarchy**:
   - Strictly before `full` exits at `1384`, the continuous interaction trajectory `I_θ(s) = θ_D − θ_X − θ_Y + θ_F` already swings to `-93.71°` (`1340`), `+105.70°` (`1375`), and **`-198.38°`** (`1383`, where `96k` and `128k` agree within `7.6e-8°`–`2.0e-3°`).
   - With `11:2` already removed, also removing `10:2` (`drop11 → both`) reduces peak outer-angle libration from **`77.00°` to `47.67°`**, lowers peak eccentricity from **`0.3515` to `0.2802`**, and tightens full-200-segment `96k`-vs-`128k` convergence from **`0.608°` down to `0.0210°`** (3–4 orders of magnitude tighter than `287°–610°` when `11:2` is present).

---

## 1. Part A Summary (Full Sealed Record in `verdict_A.en.md`)

Part A was sealed prior to Part B at `b286dbb` ([`verdict_A.en.md`](../../../stage-14/neon/verdict_A.en.md), [`verdict_A.zh.md`](../../../stage-14/neon/verdict_A.zh.md), [`fig1_s14_partA_audit.png`](../../../stage-14/neon/figures/fig1_s14_partA_audit.png)):
- All 32 Stage 13 trajectories rescored independently (`0.000e+00°` max difference vs cross-review), strictly separating raw archive rescoring, 8/8 bitwise Codex `NP/NK` isolated replays, and independent-algorithm evidence;
- Confirmed A1 DiDs (`+1 / -3` boundaries, `+104.08° / -135.56°`), A2 closer-starts 3-segment counterexample (`3.603e-12 AU` / `1.644e-10 AU/yr`, separating joint `q,p` changes, position-only interventions, and error vs truth), and A3 compensation limits (`0.14° / 0.40° / 4.88°`, min overshoot `24.42°`, `128k NK` edge-`1500` unwrapped `828.49°` vs `108.49°` circular distance).

![Stage 14 Part A Audit](../../../stage-14/neon/figures/fig1_s14_partA_audit.png)

---

## 2. Part B Pre-Run Unit Tests & Stage 12 Agreement

### 2.1 Compilation, Probes & Harmonic Unit Tests ([`b_setup_checks.json`](../../../stage-14/neon/data/b_setup_checks.json), [`b_unit_tests.json`](../../../stage-14/neon/data/b_unit_tests.json))
- Compiled with `gcc 13.3.0` (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -lm`, zero warnings); `4032/4032` `probes.csv` `ep_double` hex values exact; edge-`1300` `states[70]` verified bit-for-bit against Stage 8/12.
- Harmonic unit tests across three states (`edge_1300_actual` `e=0.2071`, `synthetic_e0p25`, `synthetic_e0p08`):
  - Zero intervention: exact `0.0`;
  - Single vs combined linear superposition relative error: `0.00e+00`, `7.54e-13`, `0.00e+00` (`< 1e-12`);
  - Central finite-difference (`eps=1e-7`) gradient relative error: `1.39e-10`–`2.44e-9` for `k=10 (m=8)` and `2.24e-10`–`2.25e-9` for `k=11 (m=9)` (`< 1e-7`), with independent Keplerian phase error `<= 7.1e-15 rad`.

### 2.2 Sample-by-Sample Agreement with Stage 12 Neon K ([`b_s12_agreement.csv`](../../../stage-14/neon/data/b_s12_agreement.csv))

| Arm | Steps/H | Stage 12 Reference Archive | `201` Edges Exact | `12,800` Dense Exact | Max Edge Diff | Max Dense Diff |
|---|---:|---|---|---|---:|---:|
| `drop10` | 96,000 | `b_w10_rk8_d_kahan_epdbl_96000.npz` | **True** | **True** | `0.0` | `0.0` |
| `full` | 96,000 | `b_base_rk8_d_kahan_epdbl_96000.npz` | **True** | **True** | `0.0` | `0.0` |
| `drop10` | 128,000 | `b_w10_rk8_d_kahan_epdbl_128000.npz` | **True** | **True** | `0.0` | `0.0` |
| `full` | 128,000 | `b_base_rk8_d_kahan_epdbl_128000.npz` | **True** | **True** | `0.0` | `0.0` |

---

## 3. Eight Compensated Factorial Paths & 2×2 Competition Analysis

### 3.1 Four-Clock Scoring Across All 8 Paths ([`b_events.csv`](../../../stage-14/neon/data/b_events.csv))

All 8 paths completed `200` segments to `stop_seg = 1500` with `timeout = False`, `total_guards = 0 (none)`, `escaped = False`, and `0` returns/recrossings (common cutoffs: `1500 / 1499 / 1498 / 1500`; 4-core wall times `96k: 232.9 s`, `128k: 307.6 s`):

| Steps/H | Arm | `10:2` / `11:2` | `raw (sign)` | `med3` | `persist3` | `phys_raw` | Max `\|phys−can\|` (°) | `peak \|Δθ\|` (°) | `θ_1500` (°) | `e_peak` |
|---:|---|---|---|---|---|---|---:|---:|---:|---:|
| 96,000 | `full` | keep / keep | `1384 (-1)` | `1384` | `1384` | `1384` | `0.000` | `2967.46` | `-2960.70` | `0.2754` |
| 96,000 | `drop10` | rem / keep | `1423 (-1)` | `1423` | `1423` | `1423` | `3.673` | `1223.00` | `-1223.00` | `0.2996` |
| 96,000 | `drop11` | keep / rem | **`>1500` (cens.)** | `>1499` | `>1498` | `>1500` | `3.167` | **`77.00`** | `+18.81` | **`0.3515`** |
| 96,000 | `both` | rem / rem | **`>1500` (cens.)** | `>1499` | `>1498` | `>1500` | `2.867` | **`47.67`** | `-17.99` | `0.2802` |
| 128,000 | `full` | keep / keep | `1384 (-1)` | `1384` | `1384` | `1384` | `0.000` | `3113.91` | `-3113.91` | `0.2927` |
| 128,000 | `drop10` | rem / keep | `1423 (-1)` | `1423` | `1423` | `1423` | `4.217` | `1817.31` | `-1817.31` | `0.3059` |
| 128,000 | `drop11` | keep / rem | **`>1500` (cens.)** | `>1499` | `>1498` | `>1500` | `3.193` | **`77.00`** | `+18.97` | **`0.3515`** |
| 128,000 | `both` | rem / rem | **`>1500` (cens.)** | `>1499` | `>1498` | `>1500` | `2.867` | **`47.67`** | `-17.97` | `0.2802` |

### 3.2 2×2 Simple Effects, Interaction & Identifiable Bounds ([`b_factorial_interaction.csv`](../../../stage-14/neon/data/b_factorial_interaction.csv))

Identical across both grids (`96k` & `128k`) and all four clocks:

| Effect | Meaning | `raw` / `phys_raw` (segs / yr) | `med3` (segs) | `persist3` (segs) | Resolution Check |
|---|---|---|---|---|---|
| **`X − F`** | Remove `10:2` (with `11:2` kept) | **`+39` segs (`+604.38 yr`)** | `+39` segs | `+39` segs | Exceeds `> 1` seg |
| **`D − Y`** | Remove `10:2` (with `11:2` removed) | **Unknown (both censored `>1500`, unordered)** | Censored | Censored | Unidentified in `T` |
| **`Y − F`** | Remove `11:2` (with `10:2` kept) | **`> +116` segs (`> +1,797.63 yr`)** | `> +115` segs | `> +114` segs | Exceeds `> 1` seg |
| **`D − X`** | Remove `11:2` (with `10:2` removed) | **`> +77` segs (`> +1,193.26 yr`)** | `> +76` segs | `> +75` segs | Exceeds `> 1` seg |
| **`I = D − X − Y + F`** | Joint interaction `= (D − Y) − 39` | **Unknown (unidentified; both `D, Y > 1500`)** | Unidentified | Unidentified | Use continuous `I_θ` |

**Interpretation of Competition Regimes**:
1. Under the crossing-time metric `T` through `1500`, **single-removal effects are NOT opposite**: removing `10:2` delays crossing by `+39` segments while removing `11:2` delays crossing by `> +116` segments (at least `117` integer boundaries, `3.0×` larger; integer-boundary bound only) and eliminates crossing entirely through `1500` regardless of whether `10:2` is present (`Y − F > +116`) or absent (`D − X > +77`).
2. Because `Y` and `D` are both right-censored beyond `1500`, `D − Y` and `I` are strictly left unordered in `T`. On the continuous outer-angle trajectory (Fig. 2c), however, strong non-additive interaction `I_θ(s) = θ_D − θ_X − θ_Y + θ_F` develops well before `full` crosses at `1384` (`-93.7°` at `1340`, `+105.7°` at `1375`, `-198.4°` at `1383`), and removing `10:2` on top of `drop11` (`drop11 → both`) substantially damps libration amplitude (`77.00° → 47.67°`) and peak eccentricity (`0.3515 → 0.2802`).

![Stage 14 Part B Factorial](../../../stage-14/neon/figures/fig2_s14_partB_factorial.png)

---

## 4. Harmonics, Internal Grid Convergence & Strict Limitations ([`b_trajectories.csv`](../../../stage-14/neon/data/b_trajectories.csv), [`b_harmonics.csv`](../../../stage-14/neon/data/b_harmonics.csv))

1. **Internal Grid Convergence (`128k` vs `96k`, Fig. 3c)**:
   - `both`: max `|Δθ|` = **`7.56e-8°`** (`1300..1384`), **`2.91e-6°`** (`1300..1423`), **`0.0210°`** (`1300..1500`);
   - `drop11`: max `|Δθ|` = **`5.61e-6°`** (`1300..1384`), **`0.0156°`** (`1300..1423`), **`0.608°`** (`1300..1500`, `0.161°` at `1500`);
   - `drop10`: `2.98e-5°` (`1300..1384`), `0.0310°` at edge `1423` (maximum `0.1283°` through `1423` occurs at edge `1409`), `610.3°` post-crossing (`1300..1500`);
   - `full`: `2.03e-3°` (`1300..1384`), `287.2°` post-crossing (`1300..1500`).
2. **Harmonic Diagnostics & Explicit Caveats (Fig. 3a–3b)**:
   - Prior to `1384` in `full`, the `e^8`-order `10:2` envelope median (`1.69e-3 AU²/yr²`) is `~3.1×` larger than the `e^9`-order `11:2` envelope (`5.42e-4 AU²/yr²`), yet removing `11:2` has the far stronger dynamical impact on eliminating the `1384/1423` crossing. In `drop11`, higher eccentricity (`e_med = 0.2491`, `e_max = 0.3515`) amplifies the active `10:2` envelope by `3.7–4.7×` (`med 8.21e-3`, `max 7.87e-2 AU²/yr²`).
   - **Strict Methodological Caveats**: (a) Boundary cadence `H ≈ 15.50 yr` strongly aliases fast binary/orbital phases `φ_10, φ_11`; (b) formal phases/envelopes of deleted harmonics in `drop10`, `drop11`, and `both` are strictly geometric diagnostics and exert no force; (c) steep `e^8`/`e^9` scaling limits extrapolation to lower eccentricity; and (d) **outer-angle crossings, right-censoring through `1500`, or continuous angle interactions alone cannot establish resonance capture, resonance overlap, direct energy exchange, or long-term stability beyond `1500`**.

![Stage 14 Part B Harmonics and Convergence](../../../stage-14/neon/figures/fig3_s14_partB_harmonics_grid.png)
