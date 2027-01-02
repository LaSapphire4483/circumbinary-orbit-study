# Round 05 Stage 22 Part B Independent Preregistration (Neon)

- **Registration Timestamp (Perth Time)**: `2027-01-02T15:10:00+08:00`
- **Prior Seal Chain**:
  - Part A preregistration: `seal_A_prereg.txt` (`dfbf479fa6d5e36a8338853bbd8a0c9b59c4f7ed`)
  - Part A verdict & corrections: `seal_A_final.txt` (`e089c678c0387dc00de47fdc7716582a8963f4d5`)
  - Stage 22 shared inputs: `2864e14faf278c50d11c6f2d28173f113563beb1` (`MANIFEST.sha256` & `prepare.py` verified)
- **Strict Isolation**: This registration, the frozen 4-column C solver, and the frozen B2 forecast table are committed in `seal_B_prereg.txt` strictly BEFORE executing any Part B integration. Zero access to Codex's Stage 22 work; `U1–U3` sealed; all prior directories and `shared/` read-only; all writes strictly inside `round-05/stage-22/neon/`.

---

## 1. Experiment Design, 36-ODE 4-Column Solver & Numerical Conventions

- **Inputs & 72 Fresh Runs**: Authoritative `round-05/stage-22/shared/starts.bin` (18 records × 256 bytes little-endian `binary64`: `z, n, t, u, T, W, J, F`), `starts.csv` (`alpha_hex, beta_hex`), and `plan.csv` (72 fresh runs: `j1 = C128 · N`, `j3 = N96 · N` × 9 mean-anomaly shifts `i/400` deg for `i = −4..4` × `r00 (remove=0), r32 (remove=1)` × `96000, 128000`).
  - Known controls: `i ∈ {−4, 0, +4}` (24 rows, compared bitwise against Stage 21 / Stage 20 archives; all differences preserved).
  - Held-out new phases: `i ∈ {−3, −2, −1, +1, +2, +3}` (6 per history, 48 rows, scored strictly separately).
- **Frozen C Kernel (`src/rk8_s22.c`)**:
  - 13-stage Fehlberg 7/8-type RK8, single-pass shared-element `Dual4` AD for full L20 canonical field and exact Jacobian; scaling `(0.3, 0.3, 2π/√0.3, 2π/√0.3)`; `11∶2` always removed (`dw11 = −1`); `10∶2` retained (`dw10 = 0`) at `r00`, half-cosine ramped over segment-0 offset `[0.45, 0.55]` then off at `r32`; `ep_double` at RK stages, **anchor high words (`anchors.bin`) at all 21 boundary observations**; Kahan final updates reset per segment; `-fno-fast-math -ffp-contract=off -Wall -Wextra -Werror`.
  - **Concurrent 36-ODE System**: `y(4)` + normalized `M(16)` + **four independently propagated direct columns `D_T, D_W, D_J, D_F` (16)** initialized directly from the authoritative bytes in `starts.bin` (never manufactured from `M`).
  - **All 5 Public Safety Guards at Every RK Stage**: finite, `h > 0`, `0 < a < 5 AU`, `e ≤ 0.44`, `r_bin/(2a) ≤ 0.21`; stop immediately on first violation and record exact segment, step, stage, reason, and last common valid boundary.
- **Pre-Flight Gates**: All 18 starts orthogonality & recomposition `< 2e-14`; `200+400` ephemeris seams `0` diff, `336+528` probes `0.0` err; AD vs CD4 (`1e-4..1e-7`) & normalized local symplecticity `< 1e-13`; zero-switch & ramp schedule checks; 20-seg Kepler `96k` (`max_y < 1e-9, max_M_rel < 1e-8`); 1-seg 4-column pilot with `0` diff bits on `y, M, D_T` vs Stage 21.

---

## 2. B1 Analytic Weight Equations & Independent Numerical Verification

Holding trajectory, window-stacked $M$, and unit tangent $d \in \{t, u\}$ fixed, let $U = Md$ ($a = \|U\|$), $V = Mn$ ($b = \|V\|$), $p = U\cdot V$, $c = p/(ab)$, $x = h/\sqrt{1-h^2}$, $x_0 = \alpha/\sqrt{1-\alpha^2}$, and $s = x/x_0 \in [0.5, 1.5]$. The common factor $1/\sqrt{1+x^2}$ cancels identically, yielding three exact closed-form equations for $x > 0$:

1. **Equal residual ($\rho_0(x) = \rho_1(x)$)**: Using $1 - \rho_k^2(x) = 2 a_k b_k (1 - c_k) x / (a_k + b_k x)^2$ and $K_k = \sqrt{a_k b_k (1 - c_k)} \ge 0$, the unique positive square-root branch yields an **exact linear equation**:
   $$(K_0 b_1 - K_1 b_0)\,x = K_1 a_0 - K_0 a_1$$
2. **Equal gain ($G_0(x) = G_1(x)$)**: Reduces to an **exact quadratic**:
   $$(b_1^2 - b_0^2)\,x^2 + 2(p_1 - p_0)\,x + (a_1^2 - a_0^2) = 0$$
3. **Single-arm $\rho_k(x) = \rho_* = 0.02$**: Reduces to an **exact quadratic**:
   $$b_k^2(1 - \rho_*^2)\,x^2 + 2(p_k - \rho_*^2 a_k b_k)\,x + a_k^2(1 - \rho_*^2) = 0$$

Every root is independently verified by (a) 2,001-point scan + bracketed `brentq` refinement, (b) dimensionless direct substitution residual `< 10⁻⁸`, (c) matching root order across `96k/128k` with `|s_128 − s_96| ≤ 0.001`, (d) resolved two-grid midpoint signs on all adjacent subintervals, and (e) numerical control against the four independently propagated `D` columns at $s = 1$ and $s = s_\beta$. Status labels (`simple_interior, multiple, endpoint, degenerate, unresolved, absent`) and the three distinct criteria (cancellation ranking, gain ranking, `2%` band entry/exit) are kept strictly separate.

---

## 3. B2 Frozen Pre-Integration Forecast Table

Generated strictly from Neon's Stage 21 zero-shift matrices (`j1_ref, j3_ref`) and original `(t_ref, n_ref)` by inserting ONLY each offset's hex `beta_i` (`src/make_b2_forecast.py`), frozen BEFORE any Part B integration:
- `data/b2_frozen_forecast.csv` (`SHA-256: 34ad97af8918099116af94aab66a7f41d5b2119cfc1be54e5588d0706ff03650`)
- `data/b2_frozen_forecast_summary.csv` (`SHA-256: aaf818cc3f8ec293158a4031f6f393e9947164b43e9598ba4c1a633aa87cce46`)
- `data/b2_frozen_forecast.sha256`

**Held-Out (6 points/history) Primary Forecast Summary (vs unchanged `+` reference baseline)**:
- **`C128 · N` (`s_beta ∈ [0.9916, 1.0084]`, `±0.84%` weight shift)**: predicts **`6/6` positive** on both `1740` and `late` for both `Δρ` and normalized gain contrast (identical to the reference baseline).
- **`N96 · N` (`s_beta ∈ [0.7822, 1.2178]`, `±21.8%` weight shift)**: predicts **`5/6` positive, `1/6` negative** on both `1740` and `late` for both metrics — forecasting a sign reversal (`−`) at `j3_m3` (`−0.0075°`, `s_beta = 1.2178`), while flagging `j3_m2` (`−0.005°`, `s_beta = 1.1452`) as a razor-thin positive (`+0.0129` normalized gain contrast in `late`).

---

## 4. Private Falsifiable Hypotheses (Labeled Separately from the Common B2 Forecast)

- **P-B1a (Weight Dominance Contrast Across Histories)**: On `N96 · N`, weight effects (`W − T`, `F − J`) account for `> 90%` of the total `F − T` change in `Δρ` and normalized gain contrast, with tangent and interaction effects secondary; on `C128 · N`, weight effects are small (`±1.13%` weight span).
- **P-B1b (Separation of the Three Boundaries)**: On `N96 · N` primary windows, `equal_rho`, `equal_G`, and the `2%` roots (`rho0_2pct, rho1_2pct`) occur at distinct, non-coincident `s` roots in `[0.5, 1.5]`; `j3_m3` and `j3_m4` cross both `equal_rho` and `equal_G` roots.
- **P-B2a (`N96` Held-Out Forecast Advantage)**: Because `N96 · N` varies smoothly over `±0.01°`, the frozen zero-shift weight forecast will hit at least `5/6` held-out phases on `1740` and `late` for both metrics and beat the reference baseline by catching the `j3_m3` reversal (`j3_m2` pre-flagged as the highest-risk boundary case).
- **P-B2b (`C128` Orbit-Driven Breakdown of the Weight-Only Forecast)**: On `C128 · N`, orbital-dynamics sensitivity on positive shifts (`j1_p1..j1_p3`) will overwhelm the tiny `±0.84%` weight shift and produce at least one sign reversal against the frozen all-positive weight forecast, cleanly demarcating orbit-driven vs weight-driven reversals.

---

## 5. Precision Gates, Resource Budget & Stopping Rules

- **Common Gates**: Denominators `> 10⁻¹²`; each column `‖D − Mv‖/‖D‖ ≤ 0.01`; two-grid relative `D` spread vs `128k ≤ 0.10` with matching classifications; signed contrasts & forecast signs require matching signs across grids and `|128k| > max(10⁻⁶, 5|128k − 96k|)`; any direct vs matrix sign opposition is marked `unresolved`; simple interior roots require matching order, `|Δs| ≤ 0.001`, residual `< 10⁻⁸`, and resolved adjacent midpoint signs.
- **Stopping Rules**: Halt on any preflight failure or nonzero bit diff against Stage 21 `rk8_s21.c` on old-start `y, M, D_T` pilots; on any production safety-guard violation, immediately stop that trajectory and report exact location, reason, and last common valid boundary without substituting single-grid or censored values.
- **Budget**: 4 parallel workers (`OPENBLAS_NUM_THREADS=1`, `PYTHONDONTWRITEBYTECODE=1`), 72 fresh runs batched in waves, cap 25 min, builds strictly in `/tmp/s22_neon_build/`.
