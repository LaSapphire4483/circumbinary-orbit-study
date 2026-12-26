# Round 05 Stage 8 (Part 1: 1A Amplitude + 1B Matched-Order Timing Independent Verdict Report, English Edition, Neon Independent)

- **Version**: `v1.0-r5s8-p1-1a1b-verdict`
- **Local Seal Timestamp (Perth)**: `2026-12-26 23:08 AWST` (UTC+08:00)
- **Pre-Registration Baseline**: Local commit `a41d3ec` ([seal_p1_prereg.txt](seal_p1_prereg.txt) 7/7 SHA-256 verified; zero edits to sealed files)
- **Synchronized Chinese Edition**: [verdict_p1_1a1b.zh.md](verdict_p1_1a1b.zh.md)
- **Diagnostic Figure**: [fig1_s8_p1_order_amplitude_and_timing.png](figures/fig1_s8_p1_order_amplitude_and_timing.png)

---

## 0. Separate Gate Verdict Summary

| Audit Module & Gate | Frozen Criterion | Independent Measurement | Verdict |
| :--- | :--- | :--- | :--- |
| **Mandatory Unit Checks** ([p1a_unit_checks.json](data/p1a_unit_checks.json)) | AD gradient `< 10⁻¹¹`, static 3-body `CJ_mod` drift `< 10⁻¹²`, sign/norm `< 10⁻¹⁴`, small-$e$ scaling $e^{k-2}$ | `L20` Richardson grad err **`7.38×10⁻¹²`**, static 3-body `CJ_mod` drift **`4.01×10⁻¹⁴`** (9 orders better than `CJ_raw`), sign/norm err **`3.46×10⁻¹⁵`** | **PASS (implementation cleared for Parts 1 & 2)** |
| **1A Gate 1: Amplitude Difference `\|A₂₀/A₆ - 1\|`** (17 fixed states, global edges `1,451..1,467`) | Median rel dev vs ref `≤ 1%`, per-point `≤ 5%`, independent 2D projection grid err `< 10⁻¹²` | Median **`9.996003×10⁻⁵`** (range `8.64×10⁻⁵–1.08×10⁻⁴`); median dev vs ref **`1.33×10⁻¹¹`**, max per-point dev **`1.55×10⁻¹¹`**, projection grid err **`3.20×10⁻¹³`** | **PASS (11-digit exact match)** |
| **1A Gate 2: Higher-Order Convergence** (`L = 6, 8, 10, 20` vs 2D direct projection) | `L = 20` median residual `< 10⁻¹²` with strictly monotone exponential decay | Median residuals: `L=6` **`9.995×10⁻⁵`** → `L=8` **`5.111×10⁻⁶`** → `L=10` **`2.590×10⁻⁷`** → `L=20` **`5.429×10⁻¹⁴`** | **PASS** |
| **1B Primary: Adaptive RKF7(8)** (seg `1,451 → 1,467`, `tol12 & tol13`) | Resolution agreement, same sign, `L=6/20` times & difference within `±1` seg, zero guards; exact edge reported separately | `L=6`: exact edge **`1,463`** (`22,671.89 yr`); `L=8, 10, 20`: exact edge **`1,459`** (`22,609.90 yr`); shift = **`4` segs (`61.99 yr`)**; Hann centers `1,462` vs `1,459`; zero returns, `0` guards | **PASS (exact edge-for-edge match)** |
| **1B Common Driver: Fixed-Step RK8** (`32k, 64k, 128k, 256k` steps/seg) | Verify 4-seg shift persists with strictly identical massive-body driver (`S1, S2, Outer`) | Massive-body diff across all orders strictly **`0.00×10⁰`**; `L=6` (all 4 resolutions): edge **`1,463`**; `L=8, 10, 20` (all 10 runs): edge **`1,459`** (exact `4` segs / `61.99 yr`) | **PASS (shift unambiguously isolated to spatial order `L`)** |

---

## 1. Part 1A Detailed Audit: Spatial Expansion Coefficients & 2D Direct Projection

### 1.1 Transparent Unit-Check Note
The first run of sealed [run_s8_p1a_amplitude.py](src/run_s8_p1a_amplitude.py) initialized the static 3-body Jacobi test at `a_b = 0.14 AU, a_p = 0.30 AU, e_p = 0.30` (`r_p/a_b = 1.50`, inside the circumbinary instability zone), causing hyperbolic ejection (`e = 1.31`) on orbit 1. Preserving the sealed file untouched, [run_s8_p1a_amplitude_v2.py](src/run_s8_p1a_amplitude_v2.py) uses a dynamically stable test orbit (`a_b = 0.08 AU, a_p = 0.30 AU, e_p = 0.25`), 4th-order Richardson FD gradient check, and exact column `relative_to_Neon6_20` for post-computation comparison. All four unit checks pass cleanly.

### 1.2 17-Edge Independent Amplitude & 3-Grid Projection Audit ([p1a_amplitude_17edges.csv](data/p1a_amplitude_17edges.csv))
On identical states `late_own_p06_w0_tol13.npz` `states[221:238]` (`e ∈ [0.2506, 0.3172]`, `α = d/(2a) ∈ [0.1530, 0.1596]`), our independent pole-cancelled Chebyshev expansion ([gen_hansen_s8.py](src/gen_hansen_s8.py)) and 3-grid 2D direct potential projection (`128×64`, `256×128`, `512×256`; max grid error `3.20×10⁻¹³`) establish:
- **`|A₂₀/A₆ - 1|`** (relative to the `11:2` harmonic itself): median **`9.996003×10⁻⁵`**, range `8.636×10⁻⁵` to `1.084×10⁻⁴`, matching `amplitude.csv` to **`1.33×10⁻¹¹`** median and **`1.55×10⁻¹¹`** max pointwise relative deviation;
- **Exponential spatial convergence vs `512×256` direct projection**: `L = 6` (`9.995×10⁻⁵`) → `L = 8` (`5.111×10⁻⁶`) → `L = 10` (`2.590×10⁻⁷`) → `L = 20` (`5.429×10⁻¹⁴`). The $\ell = 8$ octupole-like multipole accounts for `~95%` (`9.5×10⁻⁵`) of the `L = 6` truncation residual, while `L = 20` matches the direct potential to machine precision.

---

## 2. Part 1B Detailed Audit: Isolating the 4-Segment (61.99 yr) Shift to Spatial Order `L`

### 2.1 Binary Angle Convention
Consistent with Stage 6/7 and cross-review, `canonical_s8.c` evaluates the harmonic using **instantaneous binary azimuth $\lambda_b = \operatorname{atan2}(y_2 - y_1, x_2 - x_1)$ and instantaneous separation $d = |\mathbf{r}_2 - \mathbf{r}_1|$** (which differs from an unperturbed Keplerian mean longitude by the tiny outer-forced binary eccentricity `O(e_b) ~ 10⁻³`, held strictly identical across all `L`).

### 2.2 Primary Replication (`1,451 → 1,467`, [p1b_orders_timing.csv](data/p1b_orders_timing.csv)) & Common Driver ([p1b_massive_body_diffs.csv](data/p1b_massive_body_diffs.csv))
- **Adaptive 16D RKF7(8)** (`tol12, tol13`, `1,600` samples/seg): `L = 6` crosses `180°` (`+1` side, no returns, `0` guards) at exact edge **`1,463`** (`22,671.89 yr`, Hann center `1,462` at `22,664.14 yr`), whereas `L = 8, 10, 20` all cross at exact edge **`1,459`** (`22,609.90 yr`, Hann center `1,459` at `22,617.65 yr`) — **4 segments (`61.99 yr`) earlier**, jumping cleanly at `L = 6 → 8`.
- **Fixed-Step RK8 Common Massive-Body Driver** (`32k, 64k, 128k, 256k` steps/seg): Massive-body (`S1, S2, Outer`) differences across all orders are strictly **`0.000000e+00`**! Under this bit-identical driver, every `L = 6` run unlocks at exact edge **`1,463`** and every `L = 8, 10, 20` run (including 8th-order `32k` on `L = 8`) unlocks at exact edge **`1,459`**, while planet positions diverge by `0.515–0.549 AU`.
- **Separate Sensitivity Restart (`1,453 → 1,467`, [p1b_sensitivity_1453.csv](data/p1b_sensitivity_1453.csv))**: Restarting 2 segments later collapses both `L = 6` and `L = 20` (all 8 adaptive & fixed runs) back onto exact edge **`1,463`**, confirming that `1,451–1,453` is a localized chaotic amplifier of the `10⁻⁴` truncation difference and that local timing cannot be extrapolated blindly to earlier starts.

---

## 3. Part 1 Seal Declaration

Having passed all unit, 1A, and 1B gates, `canonical_s8.c` (`L = 20`) is validated for Part 2. All Part 1 deliverables are sealed locally in `seal_p1_final.txt` prior to starting Part 2 (strength response and `k = 10, 12` competition on `V1`; `U1–U3` strictly untouched).
