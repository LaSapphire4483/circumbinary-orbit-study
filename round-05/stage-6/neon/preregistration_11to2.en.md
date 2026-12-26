# Round 05 Stage 6 (Part 2) | Pre-Registered Protocol for R1 Revisit & Canonical 11:2 Causal Study (English, Neon Independent)

- **Version**: `v1.0-r5s6-p2-11to2-prereg`
- **Frozen At (Perth Time)**: 2026-12-26 17:02 AWST (UTC+08:00)
- **Synchronized Chinese Version**: [preregistration_11to2.zh.md](preregistration_11to2.zh.md)
- **Prerequisites**: Part 1 Group 4 adjudication is already sealed in `404f21c` ([seal_g4_final.txt](seal_g4_final.txt)); literature audit in [literature_11to2.en.md](literature_11to2.en.md); reserved unseen systems **`U1–U3` remain strictly untouched**.

---

## 1. Stage 5 `R1` Revisit First (`R1_v2`: Three Clocks, Fixed Probe Count, Exact Unreset `1,224`)

Before any variational growth comparison or Phases `0/15` extension, run [run_s6_p2_r1_revisit.py](src/run_s6_p2_r1_revisit.py) (keeping original Stage 5 `R1` scores strictly untouched):
1. **Separate Three Clocks**: Compare analytic complex-step Kepler against `kepler_ias15` and `kepler_whfast_dt` at (a) `t_target = seg_edges[k]`, (b) `t_recorded = sim.t`, and (c) `t_int_step = N_steps * dt`. Require `kepler_ias15` at `t_target` `< 10⁻⁶` and `kepler_whfast_dt` at `t_int_step` `< 10⁻⁶` in `max|Δln‖w‖|`.
2. **Exact Pre-Reset Stretch at `1,224` & Fixed Probe Count**: Fix every variational run to **2 probes `(s6, s30)`** (plus a dedicated 1-probe `s6` vs 2-probe `(s6, s30)` test on Phase 7 `IAS15 dx₀=0` to directly resolve the cross-review §2 probe-count question), saving the exact pre-reset cumulative stretch `bound_cl[1224]` directly with **zero interpolation**. Require `max s6 vs s30 rel diff < 10⁻⁴` across `780–1,224`, `1,230–1,500`, and `0–1,500` on ALL controls/anchors including `kepler_whfast_dt`, with `max_kick_j_err == 0.0` and `max_star_var == 0.0`.
3. **Gate-Triggered Extension**: Run [run_s6_p2_p0_p15_extension.py](src/run_s6_p2_p0_p15_extension.py) for Phases `0` and `15` native `IAS15` ONLY after `R1_v2` passes 100% and budget permits (explicitly marked as non-blind cross-phase verification).

---

## 2. Angles, Detuning & Residence Diagnostic (2A)

Sample Phase 7 under native `IAS15 (ε=10⁻⁹)` at `dt = 0.02 yr` over `0–23,245 yr`:
- Inner angle $\psi = 11\lambda_p - 2\lambda_b - 9\varpi_p$; outer angle $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ (correcting the Stage 5 §6.2 factor-of-2 typo: outer lock corresponds to $\langle\dot{\varpi}_p\rangle \approx n_{\mathrm{out}}$).
- Evaluate nonsingular variables $Z_{\mathrm{in},1} = e_p e^{i\psi}$, $Z_{\mathrm{in},2} = e_p^2 e^{i\psi}$, $(X, Y) = (e_p\cos(\theta/2), e_p\sin(\theta/2))$ across `dt ∈ {0.02, 0.05, 0.1} yr` and `W ∈ {50, 100, 200} yr`, flagging low-$e$ intervals ($e_p < 0.02, 0.05$). Quantify detuning, residence, and whether genuine libration occurs for `11:2` and neighbors `10:2, 12:2` (no causal inference from event order; year `12,000` is a window boundary only).

---

## 3. Canonical Single-Harmonic `[11:2](2)` Isolation & Pre-Validation Gates (2B)

- **Canonical Frame & Variables**: Binary-barycentric Cartesian canonical coordinates $(\mathbf{q}, \mathbf{p}) = (\mathbf{r}_p - \mathbf{r}_{bc}, \mathbf{v}_p - \mathbf{v}_{bc})$ with the **exact same 3-body external driver** (`S1, S2, Outer` + 1,500-segment homothety contractions) across all arms.
- **Exact Nonsingular Hansen Harmonic ($l \in \{2, 4, 6\}$)**: Using nonsingular $z_e = e_x + i e_y = e e^{i\varpi}$ and degree-16 Chebyshev fits to saddle-shifted Cauchy-contour Hansen functions $P_{l,k}(e^2) = X_k^{-(l+1),2}(e)/e^{|k-2|}$ (error `< 10⁻¹⁴` on $e \in [0, 0.45]$, exact $e \to 0$ limit):
  $$H_{k:2}(\mathbf{q}, \mathbf{p}; a_b, \lambda_b) = -\frac{G M_b}{a}\left[\frac{3}{16}\left(\frac{a_b}{a}\right)^2 P_{2,k}(e^2) + \frac{5}{256}\left(\frac{a_b}{a}\right)^4 P_{4,k}(e^2) + \frac{105}{32768}\left(\frac{a_b}{a}\right)^6 P_{6,k}(e^2)\right]\mathrm{Re}\!\left[z_e^{*(k-2)} e^{i(k\lambda - 2\lambda_b)}\right] \quad (k \ge 2)$$
- **Full Canonical Momentum-Dependence Handling**: For $H_w = H_{\mathrm{4body}} + (w - 1)\, H_{\mathrm{target}}(\mathbf{q}, \mathbf{p}, t)$, evaluate **BOTH** $\nabla_{\mathbf{p}} H_{\mathrm{target}}$ and $-\nabla_{\mathbf{q}} H_{\mathrm{target}}$ via exact C99 complex-step differentiation ($h = 10^{-30} i$):
  $$\dot{\mathbf{q}} = \mathbf{p} + (w - 1)\frac{\partial H_{\mathrm{target}}}{\partial \mathbf{p}}, \qquad \dot{\mathbf{p}} = \mathbf{a}_{\mathrm{4body}}(\mathbf{q}, t) - (w - 1)\frac{\partial H_{\mathrm{target}}}{\partial \mathbf{q}}$$
  paired against a `force_only` control omitting $\partial H/\partial \mathbf{p}$ to test canonical equivalence explicitly.
- **Six Frozen Pre-Validation Gates (`V1–V6`)**:
  - `V1` (Static Jacobi Conservation): Static 3-body `w=0` canonical flow preserves modified $C_{J,w}$ to `< 10⁻¹¹` relative drift (strictly outperforming `force_only`);
  - `V2` (Full Reconstruction Fidelity): `recon_w1` ($k \in [-4, 22]$) reproduces exact $V_{m=2}$ within `< 2×10⁻⁵` (`< 10⁻⁷` of total gravity), matches `6–11 kyr` mean precession within `< 0.05%`, and falls inside baseline FTLE realization band;
  - `V3` (Target Attenuation & Sideband Isolation): Resonant-angle torque projection confirms `≥ 95%` power attenuation on `[11:2](2)` at `w=0` (`70%–80%` at `w=0.5`) with `≤ ±5%` leakage on `9:2, 10:2, 12:2, 13:2`;
  - `V4` (Secular & Outer Drift): Over `6–11 kyr`, `w=0` and `sham` drift `< 0.5%` in $\langle\dot{\varpi}_p\rangle$, `< 50 yr` in evection crossing, and `< 10⁻⁴` in $a_p/a_{\mathrm{out}}$;
  - `V5` (Cross-Code Check): Unmodified C `RKF7(8)` agrees with native REBOUND `IAS15` realization distribution;
  - `V6` (Two Resolutions): All causal arms verified at both `rtol=1e-12, atol=1e-14` and `rtol=1e-13, atol=1e-15` (pre-seal unit test showed `1e-10` carries binary phase drift, so `1e-12` and `1e-13` are frozen).

---

## 4. Causal Arms & Separate Falsifiable Predictions (2C)

Paired across 4 Phase 7 physical starts (`dx₀ ∈ {0, +1e-10, −1e-10, +2e-10} AU`) × 2 tolerances (`1e-12, 1e-13`):
`baseline_4body`, `recon_w1`, `target_11to2_w0p5`, `target_11to2_w0`, `target_11to2_w2`, `sham_offres_11to2` (equal-RMS off-resonant phase-shifted sham), `ctrl_10to2_w0`, `ctrl_12to2_w0`, and `family_m2_w0` (whole-`m=2` family control, explicitly separated from single `11:2`).

| Causal Role | Observable 1: Perturbation Growth (`780–1,224`, Strictly Pre-Unlock, `1,230–1,500`) | Observable 2: Pre-Unlock Co-Rotating Geometry (`G_rot ≥ 1%`) | Observable 3: Outer Unlock (`t_unlock` & Capture Fate) |
| :--- | :--- | :--- | :--- |
| **Main Driver** | `w=0` reduces 4-start median FTLE on `780–1,224` & strictly pre-unlock by **`≥ 5×`** (toward static control) with monotonic `w=0.5`, while `sham` & `ctrl_10/12` remain in baseline band | `w=0` suppresses all pre-unlock `G_rot ≥ 1%` (`< 0.1%`), while `sham` still crosses `1%` | `w=0` delays unlock by **`> 1,500 yr`** or prevents unlock (`sustained_capture`) |
| **Amplifier** | `w=0` reduces median FTLE by **`1.5×–5×`** (and `w=2` increases by `≥ 1.3×`), outside baseline/`sham` spread while still `> 5×` above static control | `w=0` delays first `G_rot ≥ 1%` by **`> 500 yr`** or cuts pre-unlock peak by `≥ 2×` without eliminating it | `w=0` shifts median `t_unlock` later by **`300–1,500 yr`** beyond `sham` shift while still unlocking |
| **Concurrent / Non-Driver** | `w=0, 0.5, 2.0` and `sham` all stay inside the baseline 4-start realization band (`< 30%` median shift, no monotonic `w` trend) | `w=0` still crosses `G_rot ≥ 1%` pre-unlock within baseline/`sham` spread | `w=0` shows no systematic `t_unlock` separation from baseline/`sham` (`< 300 yr`) |

- **Budget & Stop Rule**: Hard cap **`20.0 min`** wall time (`17.5 min` stop line), every shell command `< 450 s`. If any `V1–V5` gate fails, halt causal attribution and deliver verified spectral, coefficient, and dynamical-limit results.
