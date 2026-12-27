# Round 5 Stage 11 Part 1 Blinded First Verdict (Neon Independent, Pre-Unblinding)

- **Timestamp (Perth)**: 2026-12-27 AWST (+0800)
- **Preceding Preregistration Commit**: Commit 1 `7e28ea02d23bdb6a150332f3c2a601de9da6bee2` (`seal_p1_prereg.txt` SHA-256 `3e928aa0b75de44e3d5fc51eaceaf86a2e5199a94eb5af9648c25f5e930c94f3`)
- **Blinding Declaration**: Sealed locally (Commit 2) strictly **before** opening `round-05/stage-10/codex/part2/smooth_pair.csv`, `round-05/stage-10/cross-review/disputed_paths.csv`, or `round-05/stage-10/cross-review/review.{zh,en}.md`. Strictly `V1` Phase 9 (`p09`); `U1–U3` untouched.
- **Inputs & Unit Tests**: All three shared input SHA-256 hashes match `inputs.sha256` bit-for-bit; seam state/time diff `= 0.0`; `canonical_s11.c` matches `canonical_s10.c` to `0.0` on 3-segment `rk8_64k`; all 6 arms execute exact `128,000` steps/seg and exact `2` homothety kicks/seg with edge-`1301` binary separation error `<= 6.51e-15 AU` ([p1_unit_check.json](data/p1_unit_check.json)). All 46 runs (`42` primary + `4` budgeted refinement) recorded `guard_hits = 0` and `escaped = False`.

![Figure 1: Stage 11 Part 1 403-year gap replication, disputed-path refinement ladder, and divergence curves](figures/fig1_s11_p1_verification.png)

---

## 1. Part 1A Verdict: Two Smooth Ramps at `m = 0.50` (~403-Year Gap)

Full tables in [p1a_smooth_pair_summary.csv](data/p1a_smooth_pair_summary.csv) and [p1_events.csv](data/p1_events.csv). Across all 7 settings, `first_med3_edge == first_3consec_edge == first_cross_edge_phys == first_cross_edge`, with `0` returns and `0` guards:

| Setting | Quarter Ramp `(0.50, 0.25)` | Paired Control `base` | Half Ramp `(0.50, 0.50)` | Gap $T(0.5,0.5)-T(0.5,0.25)$ (segs / yr) | Order `(0.25) < base < (0.50)` | Within `26 ± 1` |
|---|---:|---:|---:|---:|:---:|:---:|
| `tol12` (loose adaptive) | `1380` | `1387` | `1435` | `+55` / `+852.33` | Yes | No (`tol12` drift) |
| `tol13` (adaptive) | `1380` | `1385` | `1407` | `+27` / `+418.41` | Yes | **Yes** |
| `tol14` (tight adaptive) | **`1380`** | **`1384`** | **`1406`** | **`+26` / `+402.92`** | **Yes** | **Yes (exact)** |
| `rk8_64k` (fixed) | **`1380`** | **`1384`** | **`1406`** | **`+26` / `+402.92`** | **Yes** | **Yes (exact)** |
| `rk8_96k` (fixed) | **`1380`** | **`1384`** | **`1406`** | **`+26` / `+402.92`** | **Yes** | **Yes (exact)** |
| `rk8_128k` (`2×` doubled) | **`1380`** | **`1384`** | **`1406`** | **`+26` / `+402.92`** | **Yes** | **Yes (exact)** |
| `rk8_160k` (`2.5×`) | **`1380`** | **`1384`** | **`1406`** | **`+26` / `+402.92`** | **Yes** | **Yes (exact)** |

**Four Separate Verdicts**:
1. **Quarter ramp precedes control**: **Confirmed (7/7)** (`1380 < 1384–1387`).
2. **Half ramp follows control**: **Confirmed (7/7)** (`1406–1407 > 1384–1385` on high-res; `1435 > 1387` on `tol12`).
3. **Gap reproduced within `26 ± 1` segments**: **Confirmed (6/6 high-precision settings)** — exact `26` segments (`402.918 yr`) on `tol14` and `rk8_64k..160k`, `27` segments (`418.415 yr`) on `tol13`; only loose `tol12` drifts to `+55`. Reported separately from Stage 10's 13-segment `(0,0) = 1377` vs `(0.50, 1.00) = 1390` pair.
4. **Absolute crossing edges match `1380 / 1384 / 1406`**: **Exact 0-edge match on 5/6 high-precision settings** (`tol14`, `rk8_64k..160k`); `tol13` is `+1` edge later on `base` (`1385`) and `(0.50, 0.50)` (`1407`).

**Edge-`1301` Snapshot (`rk8_160k`, [p1_edge1301_snapshot.csv](data/p1_edge1301_snapshot.csv))**:
- `base`: `a = 0.300315 AU`, `e = 0.206330`, `dth_can/phys = +15.857° / +15.857°`, $\psi_{10} = -8.774^\circ$, $\psi_{11} = -14.044^\circ$.
- `(0.50, 0.25)`: `a = 0.299998 AU`, `e = 0.204093`, `dth_can/phys = +27.966° / +27.678°`, $\psi_{10} = -46.217^\circ$, $\psi_{11} = -56.442^\circ$.
- `(0.50, 0.50)`: `a = 0.300002 AU`, `e = 0.204080`, `dth_can/phys = +28.058° / +27.770°`, $\psi_{10} = -46.227^\circ$, $\psi_{11} = -56.462^\circ$.

---

## 2. Part 1B Verdict: Two Numerical Discrepancies

| Setting (Total Accepted Steps) | `ramp050_m025` `(0.25, 0.50)` | `step_m025` `(0.25, 0.00)` | Order `(0.25,0.5) < (0.25,0)` | `ramp010_m050` `(0.50, 0.10)` | `ramp010` End / Peak `|Δθ|` |
|---|---:|---:|:---:|---:|---:|
| `tol12` (`5.86M`) | `1403` | `1420` | Yes (`-17`) | `>1500` | `+44.2°` / `81.1°` |
| `tol13` (`7.83M`) | `1414` | `>1500` | Yes (`<-86`) | `>1500` | `-13.5°` / `81.1°` |
| `tol14` (`10.45M`) | `>1500` | `>1500` | Both censored | `1412` | `-1219.4°` / `1219.4°` |
| `tol145` (`12.15M`) | `1431` (`1` return) | — | — | `1424` | `-180.3°` / `451.6°` |
| `rk8_64k` (`12.80M`) | `1446` | `>1500` | Yes (`<-54`) | `1434` | `-758.4°` / `758.4°` |
| `rk8_96k` (`19.20M`) | **`1425`** | **`>1500`** | **Yes (`<-75`)** | **`1423`** | `-1268.2°` / `1268.2°` |
| `rk8_128k` (`25.60M`) | **`1425`** | **`>1500`** | **Yes (`<-75`)** | **`1423`** | `-1171.4°` / `1202.4°` |
| `rk8_160k` (`32.00M`) | **`1425`** | **`>1500`** | **Yes (`<-75`)** | **`1423`** | `-1237.2°` / `1237.2°` |
| `rk8_192k` (`38.40M`) | **`1425`** | — | — | **`1429`** | `-834.4°` / `834.4°` |

### 1. `m = 0.25, w = 0.50` Verdict: **Converged to `1425` under Fixed-Step Refinement (`96k–192k`), with Robust Ordering vs `step_m025`**
- Legacy Stage 10 values reproduce identically (`tol12 = 1403`, `tol13 = 1414`, `rk8_64k = 1446`).
- Refining the same RK8 code from `64k` to `96k`, `128k` (doubled), `160k`, and `192k` locks **4/4 consecutive grids onto exact edge `1425`**, matching Codex's reported `96k–160k = 1425` and showing the Stage 10 22-edge discrepancy at `64k` was under-resolution on our `64k` grid (`> 90°` divergence at `1423`, 2 edges before crossing).
- Adaptive runs (`tol12–tol145`, `5.86M–12.15M` steps) remain scattered (`1403, 1414, >1500, 1431`) because their `seg 1301` binary-phase state error (`5e-7–8e-6`) amplifies past `90°` by `1385–1424` before crossing ([p1_divergence_table.csv](data/p1_divergence_table.csv)).
- **Ordering vs `step_m025`**: `step_m025` remains censored `> 1500` across all 6 high-precision runs (`tol13–rk8_160k`), giving strict upper bound `T(0.25, 0.50) − T(0.25, 0.00) < −75` segments (`< −1,162.26 yr`) on all converged fixed-step grids.

### 2. `m = 0.50, w = 0.10` Verdict: **Unresolved / High-Sensitivity Case (Neon Refined Runs Cross at `1412–1434`, with `+6`-Edge Shift at `192k`)**
- Legacy values reproduce identically (`tol13 > 1500`, `rk8_64k = 1434`).
- The crossing does **not** disappear under refinement inside Neon's code: every run above `10M` steps crosses (`tol14 = 1412`, `tol145 = 1424`, `rk8_64k = 1434`, `rk8_96k/128k/160k = 1423`, `rk8_192k = 1429`).
- However, `rk8_192k` shifting from `1423` to `1429` (`+6` edges) exposes an `O(10⁻⁹)` FP64 roundoff accumulation floor in binary orbital phase (`~2,700 rad/seg` over `192k` uncompensated steps/seg), which amplifies past `1°` at `1399`, `10°` at `1417`, and `90°` at `1422`.
- Rejecting majority voting, Neon formally leaves `ramp010_m050` **open / numerically sensitive** in this blinded verdict (Neon internal crossings `1423–1429` vs Codex reported `> 1500`), to be diagnosed line-by-line against `disputed_paths.csv` after Commit 2 is sealed.

---

## 3. Stage 10 Section 4.1 Erratum Audit

Direct re-audit of all 42 archived Stage 10 `.npz` trajectories ([p1_s10_sec41_erratum_audit.csv](data/p1_s10_sec41_erratum_audit.csv)):
- **Stage 10 Part 2 (`30` edge-`1300` runs)**: Confirmed `max |Δθ_phys − Δθ_can| = 4.065404°` (`p2_1300_step_m000_tol12` at edge `1468`; next highest `4.009031°` on `step_m075_tol12` and `4.005370°` on `step_m075_tol13`). **Erratum confirmed**: Stage 10 prose Section 4.1 mistakenly cited the Part 1 (`1360`) ceiling (`<= 2.13°`), whereas the archived CSV `p2_1300_events.csv` itself correctly recorded `4.065404°`.
- **Stage 10 Part 1 (`12` edge-`1360` runs)**: Confirmed `max |Δθ_phys − Δθ_can| = 2.119996°` (`p1_1360_no10_ramp1_tol12_s16k` at edge `1483`).
- **Event Impact**: **`0/42`** changes across first crossing, centered 3-point median, first 3-consecutive crossing, or return count. Stage 10 reports remain untouched; this erratum is archived here.

---

## 4. Usable Precision Envelope for Part 2

1. **Primary Part 2 Precision**: Use dual fixed-step grids **`rk8_96k` and `rk8_128k`** (adding `rk8_160k` on boundary/disputed samples), dropping `tol12` for long-term scoring, while keeping `tol14` on benchmark controls.
2. **Sensitivity Flag**: Any timing sample where `rk8_96k` and `rk8_128k` (or `rk8_160k`) disagree by `> 1` segment or split crossing vs censored is explicitly classified as **numerically unresolved / boundary-sensitive**.
