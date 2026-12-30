# Round 05 Stage 19 Part B Preregistration (Neon Independent Variational & Cancellation-Origin Controls)

- **Timestamp (Perth time)**: `2026-12-30T17:50:00+08:00`
- **Prior Seal**: Part A independently verified and sealed in `seal_A_final.txt` (commit `64725d0`). Part B is designed and executed strictly independently without reading the other side's Stage 19 implementation, predictions, or outputs.
- **Scope**: Strictly `V1` Phase 9 (`p09`), 4 centers (`states.bin` zero-based rows `0, 33, 66, 99`: `C128_C`, `C128_N`, `N96_C`, `N96_N`), 2 grids (`96,000` and `128,000` steps/seg), 2 models (`Y` and `Y−10`), window `1720–1740` (`H = 15.496846586151104` yr), plus an analytic pure 2-body Kepler control at identical relative starts and elapsed times. `U1–U3` strictly isolated.

---

## 1. Common Propagation & Variational Design

- **Integrator (`src/rk8_var_s19.c`)**: Independent 13-stage explicit Cooper-Verner RK8 (`binary64`), full canonical L20 gradients in position and momentum, Kahan compensation applied only to the final step update and cleared per segment, compiled with `-fno-fast-math -ffp-contract=off`, `ep_double` at every RK stage, anchor high words at formal endpoints, and all uniform safety checks retained (`finite, prograde h > 0, 0 < a < 5 AU, e ≤ 0.44, r_bin/(2a) ≤ 0.21`).
- **Exact Variational Equations & Independent Column**: Compute the exact analytic L20 Hessian via **4-tangent forward-mode Automatic Differentiation (`Dual4`)** combined with the exact closed-form 3-body gravity Hessian, yielding machine-precision normalized canonical Jacobian $J_{\mathrm{norm}} = S^{-1}(\partial f/\partial y)S$ ($S = \mathrm{diag}(0.3, 0.3, 2\pi/\sqrt{0.3}, 2\pi/\sqrt{0.3})$). Simultaneously integrate $dM/dt = J_{\mathrm{norm}} M$ ($M(1720) = I_4$) and an independent tangent column $d\xi/dt = J_{\mathrm{norm}} \xi$ ($\xi(1720) = v$, planned direct unit vector from `pairs.csv`), logging symplectic defect $\|M^\top J M - J\|$, condition number $\kappa(M)$, self-consistency $\|\xi - Mv\|/\|\xi\|$, and absolute discrepancies near cancellation troughs.
- **Control Model `Y−10`**: Identical canonical start at `1720`, specified `11∶2` term always removed (`dw11 = -1`), and specified `10∶2` removal fraction $r(u)$ ramped smoothly from $0$ to $1$ over first-segment RK stage phase $u = (i + c_s)/n \in [0.45, 0.55]$ via $(1 - \cos(\pi(u - 0.45)/0.10))/2$ (`0` before, `1` after and on all subsequent segments; `dw10 = -r(u)`).
- **Saved Cadences**: All `16` variational runs store 21 edges and `256` right endpoints/seg (`5,120` pts) of raw states, `M`, and `ξ`; the 4 `Y`, `N96` runs (`C, N × 96k, 128k`) additionally store `6,400` right endpoints/seg across `1729→1731` (nested check across `64, 256, 1280, 6400`).

---

## 2. Preregistered Quantitative Predictions & Falsifiers

| ID | Quantitative Prediction | Operational Criterion | Falsifier |
|---|---|---|---|
| **P-B1** (Seg `1730` trough & finite-offset reconciliation) | On `Y, N96_C`, continuous variational column `ξ` at `6400`/seg in `[1729, 1731]` locates a converged, uncensored interior trough near `t ≈ 1729.98` with `96k` and `128k` agreeing within `≤ 1/256` seg in time and `≤ 10%` in depth; the Stage 18 finite-offset discrepancy at `1730.0` is explained by `O(ε²)` midpoint curvature and grid/rounding sensitivity on the steep wall next to the `10⁻⁴` trough | `|Δt_min| ≤ 1/256` seg, `|ΔG_min|/G_min ≤ 10%`, uncensored; grid direct-column diff `≤ 0.10`, `‖ξ − Mv‖/‖ξ‖ ≤ 0.01` | Grid disagreement `> 1/256` seg or `> 10%` depth, endpoint censoring, or failure of variational vs finite-offset separation |
| **P-B2** (Common phase-flow dominance & rank-1 shear collapse) | In `Y` across all 4 centers at `1740` and over `(1735, 1740]`, **both** `T = Mt` and `N = Mn` align strongly with the instantaneous normalized Kepler flow $\hat{f}_K = \mathrm{unit}(p, -r/|r|^3)$ (`proj²(T) ≥ 0.90` and `proj²(N) ≥ 0.90`), `[T, N]` has `σ₁/σ₂ ≥ 10`, `ρ = ‖A+B‖/(‖A‖+‖B‖) ≤ 0.02`, and `‖A+B‖²` is dominated by magnitude mismatch `(‖A‖−‖B‖)²`. Conversely, in analytic pure 2-body Kepler, `proj²(T) < 0.90` and `ρ > 0.02` | Phase dominance: both `proj² ≥ 0.90`; near cancellation: `ρ ≤ 0.02`; nonnegative decomposition reported separately | Any qualified `Y` center with `proj²(T) < 0.90` or `proj²(N) < 0.90`, `σ₁/σ₂ < 2`, or `ρ > 0.02` at `1740` / late window |
| **P-B3** (Early-to-late time-split transfer of `c*`) | Fitting $c^* = -\Sigma(T\cdot N)/\Sigma\|N\|^2$ strictly on `(1720, 1725]` (`1,280` right endpoints) and freezing it yields **`RMS_late(c*) / RMS_late(0) ≤ 0.05`** on `(1735, 1740]` for all 4 `Y` centers, with `c*/c₀ ∈ [0.8, 1.25]` | Transfer gate: `RMS_late(c*)/RMS_late(0) ≤ 0.05`; compare `c*, c₀, 0, −c₀` and retrospective `c_late_opt` | Any qualified `Y` center with `RMS_late(c*)/RMS_late(0) > 0.05` or `c*/c₀ ∉ [0.8, 1.25]` |
| **P-B4** (`Y−10` removal of specified `10∶2` term) | Hypothesizing that secular circumbinary quadrupole forcing (shared by `Y` and `Y−10`) dominates the secular frequency-gradient tilt rather than the single `10∶2` term, we predict near cancellation (`ρ ≤ 0.02`), phase dominance (`proj² ≥ 0.90`), and early-to-late transfer (`RMS_late(c*_{Y−10})/RMS_late(0) ≤ 0.05`) **survive in `Y−10`**, with transferred `Y` weight `c*_Y` giving `RMS_late(c*_Y)/RMS_late(0) ≤ 0.10` and `c*_{Y−10}/c*_Y ∈ [0.8, 1.25]` | Paired identical starts/grids separating base-orbit displacement from tangent-map change (`≥ 2×`/`≤ 0.5×` large; `0.8–1.25` close) | If `Y−10` breaks `ρ ≤ 0.02`, fails `RMS_late(c*_{Y−10})/RMS_late(0) ≤ 0.05`, or shifts `c*_{Y−10}/c*_Y` outside `[0.5, 2.0]` (demonstrating a major/decisive `10∶2` contribution!) |

---

## 3. Pre-Flight Validation, Stopping Conditions & Resource Budget

- **Mandatory Pre-Flight Checks (all must pass before launching 16 runs)**:
  1. `200` + `400` ephemeris seams & `336+528` probes (`0.0` error);
  2. Identity `M(1720) = I₄`, `ξ(1720) = v`;
  3. Forward-mode AD local Jacobian vs multi-step (`1e-5, 1e-6, 1e-7`) 4th-order central differences (`< 1e-10` rel err across `Y`, mid-ramp `u=0.50`, and full `Y−10`);
  4. Pure-Kepler RK8 variational kernel vs analytic Kepler STM across 20 segments (`< 1e-11` rel err);
  5. First-segment pilot and bitwise match of all 8 `Y` baselines against Stage 18 archived `Y` baselines.
- **Stopping & Unresolved Rules**: Retain any guard/timeout cutoffs; mark any cell `unresolved` if grid diff `> 0.10`, `‖ξ − Mv‖/‖ξ‖ > 0.01`, classification disagrees across grids, or denominator `≤ 10⁻¹²`.
- **Budget**: 4-core CPU; 16 variational runs (`35.84M` steps of 24-ODE RK8) expected `~4–6 min` wall (cap `15 min`), disk `~20 MB` (cap `100 MB`).
- **Frozen Source**: `src/rk8_var_s19.c`, `src/run_s19_b.py`.
