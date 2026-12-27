# Round 5 Stage 12 · Independent Research Final Report (Neon)

**Baseline commit**: `ec7517bff7d96f6b2628f25f1acf2c00d76f6333` (Stage 11 fixed archive `09e1ff4`; shared ephemeris `0001785`)  
**Isolation**: V1 phase 9 (`p09`) only; `U1–U3` strictly closed; all deliverables strictly inside `round-05/stage-12/neon/`; `round-05/stage-12/shared/` and prior archives untouched.  
**Total compute**: **59 complete 200-segment free trajectories** (Part A: `26` runs; Part B: `33` runs — `22` common `ep_double` + `3` segregated `ep_extended` + `8` segregated ULP/FTLE perturbation probes) plus a 1-segment `__float128` calibration; **0 guard hits and 0 physical escapes** across all runs.

---

## 1. Executive Summary

1. **Part A1 (Edge-1477 Positive Crossing & Final-Addition Sensitivity — sealed at Commit `203f32a`)**:
   - **Layer 1 (Archive rescoring)**: Confirmed (`8/8` match `sums.csv`); Neon's independent reader recovers `128k mass` advancing `+174.8738° → +207.5159°` across edges `1476–1477` (`T=1477`, `+1`, 4/4 clocks identical, 0 returns), `both` and both `96k` runs censored, and 100% bitwise-identical archived massive bodies. Neon's Stage 11 `m=0.25, w=0.50, tol145` (`1431` negative crossing, `1477` return) is tabulated separately.
   - **Layer 2 (Codex scratch replay)**: **100% bitwise reproduced on this host**. Fresh compilation and replay of `mass`/`both` (`96k`, `128k`) in isolated scratch space matches archived edges (`201`), dense (`12,800`), and fine (`3,201`) samples with **`0.0` max diff**; replayed `mass` vs `both` have 100% bitwise-identical massive bodies, with `128k mass` hitting `1477 (+1)`.
   - **Layer 3 (Independent Neon RK8 paired test)**: Matched-background pairs `(ordinary vs planet)` and `(mass vs both)` share 100% bitwise-identical massive bodies; changing only the planet's final addition drives **69°–455.67° downstream angular divergence**, yet all `8/8` runs cross negatively at exact edge **`1423`** (4/4 clocks identical, 0 returns), never flipping the first-crossing decision or producing `+1477`.
2. **Part A2 (~248-Year Matched-Shape Effect — sealed at Commit `203f32a`)**:
   - All 6 `(w ∈ {0.25, 0.50}, ε ∈ {-0.30, 0, +0.30})` profiles pass endpoint, midpoint, zero end-slope, monotonicity, unique max-slope $\pi/2$, and exact `0.5` area/exposure checks.
   - Neon's independent 13-stage RK8 achieves **14/14 exact 0-edge replication** (`base=1384`; short `1380/1380/1383`; long `1390/1406/1390`) on both `96k` and `128k`; both long deformations advance cosine by **exact −16 H (−247.950 yr, within `16 ± 1 H`)**; **6/6 within-duration contrasts** match Codex `directions.csv`.
3. **Part B (Independent Planet Integration on the Shared High-Precision Ephemeris)**:
   - **100% bitwise consistency gate passed**: `MANIFEST.sha256` (`15/15`), `anchors.bin` (`93cb90f83ad87dcb386016f766df70b208c6ca5754fffc52ea50197de9b9bdf9`), all `200/200` expanded `.cells` (`cells.sha256`), and all **336 × 12 = 4,032 hexadecimal binary64 values** of `probes.csv` verified with 0 bit mismatch through Neon's own compiled `libplanet_ephem_s12b.so`.
   - **Direct answer to the core Part B question**:
     - **Zero divergence in crossing status, direction, or first-crossing edge**: Once the massive-body background is prescribed, ALL **8/8 unperturbed `base` runs** cross negatively at exact edge **`1384`**, and ALL **17/17 unperturbed `w10` runs** (spanning explicit `rk8_d` `96k/128k/160k/192k` ordinary & Kahan, independent 3-stage 6th-order **symplectic implicit Gauss–Legendre `gl6_d`** `96k/128k` ordinary & Kahan, 80-bit `rk8_ld` `96k/128k/160k` on `ep_double`, plus segregated 80-bit `ep_extended` `96k/128k`) cross negatively at **exact edge `1423`** across all 4 clocks (`raw = med3 = persist3 = phys_raw`, `0` returns, `0` guards, `0` escapes) — **no sign reversal, no shifted edge, and no censoring**.
     - **Macroscopic post-crossing chaotic spread & ~10³× Kahan error suppression**: Planet-only rounding still amplifies dramatically across a sharp **resonant-chaos burst between edges `1345–1405`** ($T_L \approx 47.5\text{–}48.9\ \mathrm{yr}$, ~`10^8×` amplification over 60 segments = 930 yr), yielding **`>1,200°`** terminal spread (`-601.4°` to `-1817.3°`) by edge `1500`. Per-segment Kahan compensation slashes edge-1301 cross-solver (`rk8_d` vs `gl6_d` at `128k`) error by **2,462×** (`2.155e-11 AU → 8.752e-15 AU`), pushing first `>1°` divergence from edge `1403` to edge **`1445`** (22 segments *after* crossing at `1423`).
     - **Segregated `ep_extended` & direct ULP perturbation threshold**: Upgrading background evaluation to `ep_extended` breaks through the `~10^-14 AU` `ep_double` stage-rounding floor, reducing `96k` vs `128k` edge-1301 step error to **`1.685e-15 AU`** (`dtheta_1301 = 0.0°`) and locking trajectories within **`6.44°`** at edge `1500` (`-996.76°` vs `-990.32°`, max diff `86.89° < 90°`). Direct ULP perturbations $\delta x_0 = \pm 10^{-15}\ \mathrm{AU}$ stay at `T = 1423 (−1)` (`dx_p_1423 ≤ 2e-4 AU`), whereas $\delta x_0 = +10^{-13}\ \mathrm{AU}$ (`dx_p_1301 ≈ 1.45e-10 AU`) saturates to `~0.50–0.55 AU` at edge `1423` and shifts the crossing edge to **`1426`** (`ep_double`) / **`1425`** (`ep_extended`).

---

## 2. Part A Summary (Sealed First Verdict in `verdict_A.en.md`)

Part A was completed and sealed locally at commit `203f32a71ed6c59b6d950d22fc7138d782fe5f85` (`seal_A_final.txt`, 46 files) before inspecting `round-05/stage-12/shared/` (Figure: `figures/fig1_s12_partA_verification.png`):
- **A1**: Archive rescoring (`8/8` exact match; Stage 11 `tol145` return at `1477` segregated in `data/a1_separate_tol145_1477.csv`), Codex scratch replay (`4/4` 100% bitwise identical to Stage 11 archive; `128k mass = 1477 (+1)` vs `both = censored` on bitwise-identical massive bodies), and independent Neon RK8 paired test (`8/8` cross negatively at `1423` with bitwise-identical matched backgrounds despite up to `455.67°` downstream divergence).
- **A2**: All 6 shape-curve identities verified (`data/a2_shape_checks.csv`); **14/14 exact 0-edge replication** of Codex targets (`1384`; `1380/1380/1383`; `1390/1406/1390`), **exact −16 H (−247.950 yr)** advance for both long deformations, and **6/6** within-duration directional contrasts matched (`data/a2_neon_directions.csv`).

---

## 3. Part B: Independent Planet Integration on the Shared Ephemeris

### 3.1 Ephemeris Gate & Four-Tier Methodology
Built `src/planet_ephem_s12b.c` using exact `shared/compile.sh` flags (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -lquadmath -lm`, zero warnings), never re-integrating the three massive bodies and never re-applying binary contractions:
- **Gate (`data/b_ephem_check.json`)**: `MANIFEST.sha256` (`15/15`), `anchors.bin` SHA-256 (`93cb90f83ad87dcb386016f766df70b208c6ca5754fffc52ea50197de9b9bdf9`), `200/200` `.cells` (`cells.sha256`), and `336/336` rows (`4,032` hex values) of `probes.csv` verified bit-for-bit; `i=0, c=0` matches post-opening-kick `anchors[1]` (`0.0` pos diff, `8.88e-16` 1-ULP vel diff) vs `5.20e-5` from raw edge `anchors[0]`; all edges scored using official `anchors.bin` high words `q64` (max diff vs `qwide` = `5.11e-16`).
- **Four Tiers**: Tier 1 explicit 8th-order `rk8_d` (`base` 96k/128k, `w10` 96k/128k/160k/192k, ordinary & Kahan; 12 runs); Tier 2 independent 3-stage 6th-order **symplectic implicit Gauss–Legendre `gl6_d`** iterated to convergence per Hairer et al. (2008) (`base` 128k, `w10` 96k/128k, ordinary & Kahan; 6 runs); Tier 3 80-bit `long double` `rk8_ld` on identical `ep_double` (`base` 128k, `w10` 96k/128k/160k; 4 runs) + 1-segment 128-bit `__float128` calibration; Tier 4 strictly segregated `ep_extended` (`base` 128k, `w10` 96k/128k; 3 runs) and direct ULP perturbations $\delta x_0 \in \{\pm 10^{-15}, \pm 10^{-13}\}\ \mathrm{AU}$ on both `ep_double 128k Kahan` and `ep_extended 96k` (8 runs).

### 3.2 Common `ep_double` Matrix (22 Runs, `data/b_common_ep_double_events.csv`)

All 22 runs have `0` guards, `0` escapes, `0` returns, and identical 4-clock readings (`raw = med3 = persist3 = phys_raw`):

| Arm | Solver | Steps/seg | Update | Total Steps | `T` (4 Clocks) | Dir | `θ_1301 (°)` | `θ_1477 (°)` | `θ_1500 (°)` | Peak `(°)` |
| :--- | :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `base` | `rk8_d` | 96,000 | `ordinary` | 19.2M | **`1384`** | `-1` | `+11.6137` | `-2481.49` | `-2943.63` | `2956.62` |
| `base` | `rk8_d` | 96,000 | `Kahan` | 19.2M | **`1384`** | `-1` | `+11.6137` | `-2538.73` | `-2960.70` | `2967.46` |
| `base` | `rk8_d` | 128,000 | `ordinary` | 25.6M | **`1384`** | `-1` | `+11.6137` | `-2884.43` | `-2814.92` | `2922.24` |
| `base` | `rk8_d` | 128,000 | `Kahan` | 25.6M | **`1384`** | `-1` | `+11.6137` | `-2508.93` | `-3113.91` | `3113.91` |
| `base` | `gl6_d` | 128,000 | `ordinary` | 25.6M | **`1384`** | `-1` | `+11.6137` | `-2432.59` | `-2833.77` | `2833.77` |
| `base` | `gl6_d` | 128,000 | `Kahan` | 25.6M | **`1384`** | `-1` | `+11.6137` | `-2513.69` | `-2934.20` | `2934.20` |
| `base` | `rk8_ld` | 128,000 | 80-bit | 25.6M | **`1384`** | `-1` | `+11.6137` | `-2295.17` | `-2836.26` | `2836.26` |
| `w10` | `rk8_d` | 96,000 | `ordinary` | 19.2M | **`1423`** | `-1` | `+34.5048` | `-1056.80` | `-1005.18` | `1196.43` |
| `w10` | `rk8_d` | 96,000 | `Kahan` | 19.2M | **`1423`** | `-1` | `+34.5048` | `-814.91` | `-1223.00` | `1223.00` |
| `w10` | `rk8_d` | 128,000 | `ordinary` | 25.6M | **`1423`** | `-1` | `+34.5048` | `-1090.25` | `-1153.94` | `1167.74` |
| `w10` | `rk8_d` | 128,000 | `Kahan` | 25.6M | **`1423`** | `-1` | `+34.5048` | `-1079.22` | `-1817.31` | `1817.31` |
| `w10` | `rk8_d` | 160,000 | `ordinary` | 32.0M | **`1423`** | `-1` | `+34.5048` | `-572.01` | `-601.41` | `841.51` |
| `w10` | `rk8_d` | 160,000 | `Kahan` | 32.0M | **`1423`** | `-1` | `+34.5048` | `-503.23` | `-735.62` | `814.21` |
| `w10` | `rk8_d` | 192,000 | `ordinary` | 38.4M | **`1423`** | `-1` | `+34.5048` | `-1001.98` | `-1395.77` | `1400.36` |
| `w10` | `rk8_d` | 192,000 | `Kahan` | 38.4M | **`1423`** | `-1` | `+34.5048` | `-1027.95` | `-1329.69` | `1410.73` |
| `w10` | `gl6_d` | 96,000 | `ordinary` | 19.2M | **`1423`** | `-1` | `+34.5048` | `-221.47` | `-732.96` | `732.96` |
| `w10` | `gl6_d` | 96,000 | `Kahan` | 19.2M | **`1423`** | `-1` | `+34.5048` | `-757.81` | `-725.59` | `830.43` |
| `w10` | `gl6_d` | 128,000 | `ordinary` | 25.6M | **`1423`** | `-1` | `+34.5048` | `-1050.36` | `-1249.84` | `1249.84` |
| `w10` | `gl6_d` | 128,000 | `Kahan` | 25.6M | **`1423`** | `-1` | `+34.5048` | `-488.72` | `-783.25` | `815.34` |
| `w10` | `rk8_ld` | 96,000 | 80-bit | 19.2M | **`1423`** | `-1` | `+34.5048` | `-765.89` | `-1114.58` | `1114.58` |
| `w10` | `rk8_ld` | 128,000 | 80-bit | 25.6M | **`1423`** | `-1` | `+34.5048` | `-589.11` | `-995.22` | `1014.48` |
| `w10` | `rk8_ld` | 160,000 | 80-bit | 32.0M | **`1423`** | `-1` | `+34.5048` | `-1029.90` | `-1050.56` | `1219.38` |

### 3.3 Pairwise Divergence, Kahan Suppression & Cross-Solver Agreement (`data/b_pairwise_comparisons.csv`)

| Comparison (`w10`, cutoff 1500) | Pair | `Δr_p(1301)` (AU) | `Δr_p(1303)` (AU) | `Δθ(1301)` `(°)` | First `>1° / >10° / >90°` | Peak Diff `(°)` |
| :--- | :--- | ---: | ---: | ---: | :--- | ---: |
| Ord vs Kahan (`rk8_d`) | `96k` ord vs Kahan | `4.376e-12` | `4.197e-12` | `-6.147e-10` | `1409 / 1430 / 1459` | `241.90` |
| Ord vs Kahan (`rk8_d`) | `128k` ord vs Kahan | `1.937e-11` | `5.082e-11` | `+2.785e-09` | `1399 / 1421 / 1446` | `741.92` |
| Ord vs Kahan (`gl6_d`) | `128k` ord vs Kahan | `2.186e-12` | `4.826e-12` | `-3.086e-10` | `1401 / 1428 / 1470` | `633.06` |
| Cross-solver ord (`128k`) | `rk8_d` vs `gl6_d` (ord) | `2.155e-11` | `5.604e-11` | `+3.092e-09` | `1403 / 1421 / 1446` | `288.92` |
| **Cross-solver Kahan (`128k`)** | **`rk8_d` vs `gl6_d` (Kahan)** | **`8.752e-15`** | **`3.861e-13`** | **`-2.444e-12`** | **`1445 / 1454 / 1471`** | `1133.07` |
| vs 80-bit ref (`128k`) | `rk8_d` ord vs `rk8_ld` | `1.925e-11` | `5.165e-11` | `+2.769e-09` | `1399 / 1421 / 1446` | `609.98` |
| vs 80-bit ref (`128k`) | `rk8_d` Kahan vs `rk8_ld` | `1.232e-13` | `8.237e-13` | `-1.629e-11` | `1445 / 1455 / 1457` | `867.01` |
| vs 80-bit ref (`128k`) | `gl6_d` Kahan vs `rk8_ld` | `1.144e-13` | `4.376e-13` | `-1.384e-11` | `1446 / 1454 / 1457` | `312.81` |
| 80-bit step conv (`ep_double`) | `rk8_ld` `96k` vs `128k` | `1.205e-14` | `5.158e-14` | `-1.627e-12` | `1453 / 1457 / 1466` | `247.61` |
| 80-bit step conv (`ep_double`) | `rk8_ld` `128k` vs `160k` | `6.207e-15` | `1.708e-14` | `-8.136e-13` | `1454 / 1454 / 1457` | `456.40` |

### 3.4 Strictly Segregated Controls: `ep_extended` & ULP/FTLE Perturbation Probes (Tier 4)

- **Altered background evaluation precision (`data/b_segregated_ep_extended.csv`)**: `base 128k` = `1384 (−1)`; `w10 96k` & `128k` = `1423 (−1)` (`0` returns). Crucially, `ep_extended` `96k` vs `128k` lowers edge-1301 step error to **`1.685e-15 AU`** (`dtheta_1301 = 0.0°`), never exceeds `90°` (`max = 86.89°`), and agrees within **`6.44°`** at edge `1500` (`-996.76°` vs `-990.32°`); likewise `ep_double 128k` vs `ep_extended 128k` agrees within **`4.91°`** at edge `1500` (`max = 83.81° < 90°`).
- **Direct ULP perturbation & Lyapunov burst (`data/b_perturbation_ftle.csv`)**: Across both `ep_double 128k Kahan` and `ep_extended 96k` (8 runs), segment `1300` amplifies initial perturbations by `~1.4×10^3×`, followed by a plateau (`1301–1345`) and a sharp **resonant-chaos burst over `1345–1405`** ($T_L \approx 47.48\text{–}48.94\ \mathrm{yr}$, `~10^8×` growth over 60 segments). All 4 `±1e-15 AU` ULP probes remain locked on `T = 1423 (−1)` (`dx_p_1423 ≤ 2.0e-4 AU`, first `>1°` at `1442–1445`), whereas `+1e-13 AU` (`dx_p_1301 ≈ 1.45e-10 AU`) reaches nonlinear saturation (`0.495–0.547 AU`) at edge `1423` and shifts crossing to **`1426`** (`ep_double`) / **`1425`** (`ep_extended`).

---

## 4. Budget-Stopped Runs & Methodological Restraint (`data/b_budget_stops.json`)

- **Budget stops**: Full 200-segment software `__float128` (`rk8_q128`) benchmarked at `36.45 s/seg` (projected `~7,289 s` at `96k`, exceeding the preregistered `500 s` batch budget) and was cleanly stopped after 1-segment calibration (`seg-1301` pos diff vs `rk8_ld 96k` = `4.20e-15 AU`, 0 guards); `ep_extended 160k` (projected `~755 s`) was likewise budget-stopped after `96k` and `128k` converged within `6.44°` at edge `1500`.
- **Restraint**: No majority voting is invoked; censored paths (e.g., Part A1 `both`) are never interpreted as permanently stable; because 200-segment binary128 integration remains beyond budget, `rk8_ld + ep_extended` is reported strictly as an **80-bit high-precision reference**, not an absolute mathematical truth claim.

---

## 5. Environment, Replay Commands & Local Seal Chain

- **Hardware & toolchain**: `Intel(R) Xeon(R) Platinum 8581C @ 2.10GHz` (4 cores), Ubuntu 24.04, `gcc 13.3.0`, Python `3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`.
- **Replay commands**:
  ```bash
  python3 round-05/stage-12/neon/src/run_s12_a.py --mode all
  python3 round-05/stage-12/neon/src/plot_s12_a.py
  mkdir -p /tmp/s12_ephem_cache
  (cd round-05/stage-12/shared && python3 expand.py --cache /tmp/s12_ephem_cache)
  python3 round-05/stage-12/neon/src/run_s12_b.py --mode check --cache /tmp/s12_ephem_cache
  python3 round-05/stage-12/neon/src/run_s12_b.py --mode tier1 --cache /tmp/s12_ephem_cache
  python3 round-05/stage-12/neon/src/run_s12_b.py --mode tier2 --cache /tmp/s12_ephem_cache
  python3 round-05/stage-12/neon/src/analyze_s12_b_full.py
  python3 round-05/stage-12/neon/src/plot_s12_b.py
  ```
- **Figures**: `figures/fig1_s12_partA_verification.png`, `figures/fig2_s12_partB_ephem_convergence.png`, `figures/fig3_s12_partB_error_lyapunov.png`.
- **Local seal chain** (all verified from repository root):
  1. `seal_A_prereg.txt` (Commit `2f19c2d8ea17cbe41d459769864eadf03a955877`, Perth `2026-12-27 21:42:45 AWST`)
  2. `seal_A_final.txt` (Commit `203f32a71ed6c59b6d950d22fc7138d782fe5f85`, Perth `2026-12-27 22:05:25 AWST`)
  3. `seal_B_prereg.txt` (Commit `518f443220be1908f54e3705134eccbfe441c807`, Perth `2026-12-27 22:15:13 AWST`)
  4. `seal_final.txt` (this final local seal; held locally pending owner approval for exchange/push).
