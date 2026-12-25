# Round 05 Stage 2 | Independent Preregistration Protocol & Frozen Criteria (English, Neon Independent)

- **Protocol Version**: `v1.0-r5s2-neon-prereg`
- **Freeze Timestamp (Perth Time)**: 2026-12-25 20:50 AWST (UTC+08:00)
- **Shared Baseline Commit**: `c1b7c750cf129b18396461204252acab70bc7284` (Round 05 Stage 1 archive; current local HEAD `a40592f`)
- **Synchronized Chinese Version**: [preregistration.zh.md](preregistration.zh.md)
- **Prerequisite Literature & Errata**: [Bilingual Literature Audit](literature.en.md) · [Stage 1 Errata Table](errata_stage1.en.md)

---

## 1. Independence, Prior-Data Access, and Sealing Disclosure

1. **Known Data and Non-Blind Disclosure**:
   - All Round 05 Stage 1 archived materials (`3.5 AU`, `4.3 AU`, `5.2 AU` results from both teams, cross-review reports, and [states.csv](../../cross-review/followup/data/states.csv)) have been inspected prior to drafting this protocol.
   - **Original prediction `P-R5-5` (targeting `V1: 4.0 AU`) was already published in Stage 1 preregistration `c137fef`** and is known to both researchers. Therefore, `P-R5-5` is explicitly NOT claimed as a blind prediction, and `4.3 AU` post-hoc cases are explicitly classified as known baselines rather than out-of-sample tests.
   - **Boundary of Stage 2 Independence & Unseen Validation**: `V1 (4.0 AU)` has **never been run** in Rounds 01–04 or Round 05 Stage 1. No Stage 2 Codex code, protocol text, logs, or outputs have been inspected. Independence applies strictly to new Stage 2 methods, additional evaluation criteria, audited isolated code, minimal falsification controls, and newly computed outputs.
2. **Strict Sequential Local Sealing**:
   - **Seal 1 (`seal_prereg.txt`)**: Before running any Stage 2 physics integration, commit locally and record SHA-256 checksums of the bilingual protocol, literature review, Stage 1 errata table, and Stage 2 scripts.
   - **Seal 2 (`seal_v1_ode.txt`)**: Execute `V1 (4.0 AU)` calibration, 2D surface construction, 16-phase initial-state generation, and `M0`/`M2` (+ separate controls) ODE predictions first; seal all per-phase ODE outputs and initial Cartesian states locally and commit **before executing `M4` direct 4-body runs**. Zero tuning of `M0`/`M2`, surfaces, or thresholds is permitted after opening `M4` outcomes.
   - **Seal 3 (`seal_final.txt`)**: Seal all final data, figures, and bilingual reports locally without pushing unexchanged results to shared branches; report only completion status, Perth timestamps, local commit SHAs, and SHA-256 digests pending exchange.

---

## 2. Two Research Questions & Competing Explanations

### 2.1 Question 1 (Primary Validation `V1: 4.0 AU`): Can the frozen 2D model `M2` predict sustained capture and terminal eccentricity of direct 4-body integrations at the unrun 4.0 AU point?

System specification matches Stage 1 `Stage C`: circular binary (`m₁ = m₂ = 0.5 M☉`), coplanar massless planet, circular `m_out = 0.03 M☉` companion at `a_out = 4.0 AU`, adiabatic parameter `A = 6`, normalized initial eccentricity `e0_norm = 0.50`, undamped. Using `np.random.default_rng(2026122455)`, draw `(θ₀, λ_out,0, λ_b,0, M_p,0)` in that order per row, uniform in `[0°, 360°)`, indices `0–15`.

- **V1-H1 (2D Non-Separable Precession Generalization)**: At `4.0 AU` ($a_p/a_{b,\mathrm{res}} \approx 3.00$), the 2D non-separable precession surface $\omega_{\mathrm{4b}}(a_b, e)$ remains predictive; 1D factorized `M0` fails (`0/16` sustained) due to its frozen initial turnover, whereas `M2` captures the outward migration of $e_{\mathrm{turn}}(a_b)$ during binary shrinkage and agrees with `M4` within preregistered tolerances.
- **V1-H2 (Physical Breakdown Boundary Near Inner 5:1 MMR)**: Because `4.0 AU` lies close to the 5:1 inner binary MMR ($a_p/a_b = 2.924$), direct 4-body trajectories experience resonant scattering, high-eccentricity disruptions (`disruption`), or guiding-center drift not represented in the secular 2D surface, causing `M2` to diverge strongly from `M4` (`|ΔP_sust| > 0.35` or high disruption rate).
- **V1-H3 (1D Recovery or Numerical Non-Convergence)**: `M0` unexpectedly achieves `> 1/16` sustained capture, or `M4` classification labels flip under `IAS15`/`dt/2`/`cadence_4x` refinement.

### 2.2 Question 2 (Mechanism Test `I2: 4.3 AU`): What evidence distinguishes short-window initial-state matching ambiguity from dynamical influence of the inner ninth-order 11:2 harmonic?

For the known `4.3 AU` case at `a_b = 0.099606 AU, e = 0.225`, where both `Neon` (`0.7472 rad/yr`) and `Codex` (`0.6569 rad/yr`) `as_is` Cartesian states pass the same 50-binary-orbit short-window tolerance (`< 5e-5`), explicitly distinguishing outer evection $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ from the inner ninth-order harmonic $\psi = 11\lambda_p - 2\lambda_b - 9\varpi_p$:

- **I2-H1 (Short-Window Non-Injective Matching Ambiguity)**: At $e = 0.225$, the 50-binary-orbit (`~1.57 yr`) window is non-injective: the `Neon` and `Codex` `as_is` states possess **distinct exact CR3BP Jacobi constants $C_J$** and distinct long-term orbits $(R_g, e_{\mathrm{free}})$. Varying integrators, step sizes, windows, and frequency estimators on the identical Cartesian states leaves each precession rate essentially unchanged; matching long-window (`100 yr`) observables collapses the discrepancy (or cleanly isolates distinct energy branches).
- **I2-H2 (Causal Dominance of the Ninth-Order 11:2 Harmonic)**: The high-$e$ precession turnover and/or dual-rate split at `0.099606 AU` is causally driven by trapping/perturbation in the ninth-order 11:2 harmonic $\psi = 11\lambda_p - 2\lambda_b - 9\varpi_p$. Under this hypothesis, both the high-$e$ precession turnover and strong $\psi_0$-phase splitting appear at `0.099606 AU` and disappear at bracketing non-resonant separations (`ref_inner = 0.1008 AU`, `ref_outer = 0.0984 AU`).
- **I2-H3 (Composite Mechanism: Smooth Non-Resonant Turnover + Localized 11:2 Modulation + Short-Window Ambiguity)**: The high-$e$ precession turnover ($\mathrm{d}\omega/\mathrm{d}e < 0$) persists at both non-resonant references (driven by strong pericenter quadrupole/non-secular binary perturbations), while the 11:2 harmonic adds at most a localized secondary modulation near `0.099606 AU` and short-window non-injectivity amplifies the `e=0.225` split.

---

## 3. Isolated Code Audit, Interpolation Rules, and Unified Classifier

### 3.1 Documented Audit Fixes to Inherited `run_stageC_validation.py`

All Stage 2 code lives under `round-05/stage-2/neon/src/` and **never writes to `round-05/neon/`**. Seven audited changes are logged relative to the inherited Stage 1 script:

1. **Path Isolation**: All outputs redirect strictly to `round-05/stage-2/neon/data/` and `figures/`; `round-04/src/common_r4.py` is imported read-only for pure mathematical/integrator primitives.
2. **Two-Script Enforcement of Pre-M4 Sealing**: Split into `run_v1_ode.py` (calibration, 2D surface, 16-phase initial states, `M0`/`M2` + control ODEs → sealed in `seal_v1_ode.txt`) and `run_v1_4body.py` (`M4` direct 4-body + convergence runs reading sealed initial states).
3. **True Smoothed Classification & Unpadded Endpoint Reporting**: Actually compute `classify_evection_r4(..., smooth_window_pts=5)` (`15` for `n_out=2000`) for all ODE and 4-body runs instead of copying unsmoothed `outcome`; also log an unpadded trailing-window mean `e_final_sm_unpadded` alongside exact Round 04 `e_final` to avoid `np.convolve(..., mode='same')` boundary zero-padding bias in endpoint convergence comparisons.
4. **Measured ODE Timings**: Replace hardcoded `0.1` with actual per-trajectory `time.perf_counter()` wall durations.
5. **Implemented `IAS15` and Step/Cadence Refinement Checks**: Actually run `IAS15 (epsilon=1e-9, n_out=2000)` on `V1 p=0`, and both `whfast_dt_half (dt=6.25e-5, n_out=500)` and `cadence_4x (dt=1.25e-4, n_out=2000)` on `V1 p=0, 7, 15`.
6. **Full Solver, Grid, and Extrapolation Telemetry**: Log `sol.success`, `sol.status`, `t_final`, `common_endpoint_reached`, per-trajectory `(a_b, e^2)` clamp/extrapolation fractions, missing/NaN/disrupted surface knots, internal-NaN interpolation flags, and save full unwrapped $\theta_{\mathrm{unw}}(t)$ time series for all 16 phases.
7. **Strict Separation of Secondary Controls**: Frozen primary models are `M0_emp1D_r4` and `M2_emp2D_nonsep`. Separate controls (`M1_emp1D_unclamped` extended to `e=0.25` and `M_quad_ode` analytic quadrupole ODE) are logged in separate columns/rows and excluded from primary `P-R5-5` scoring; `M3` is omitted as a primary model.

### 3.2 Pre-Specified Interpolation & Extrapolation Rules (`V1`)

- **2D Surface Grid**: Identical to frozen `run_stageC_validation.py`: 7 binary separations (`linspace(ab_end_4b_cal - 0.0008, a_b0_4b_cal + 0.0005, 6)` union `ab_res_4b_mean`) × 12 eccentricities `[0.005, 0.015, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.225, 0.25]` (84 points).
- **`M0_emp1D_r4`**: Valid knots on `a_b == ab_res_4b_mean` with `e <= 0.20`, quadratic $e \to 0$ anchor from first 3 knots, `PchipInterpolator(e2, w)` clamped at $e_{\max}^2$ and scaled by $(a_b/a_{b,\mathrm{res}})^{\alpha_\omega}$.
- **`M2_emp2D_nonsep`**: Along each $a_b$ slice, linearly interpolate any internal `NaN` in $e^2$ (logged), linearly extrapolate trailing high-$e$ missing corners from the last two valid knots in $e^2$ (floored at `0.05 * w(e_min)`), construct bilinear `RegularGridInterpolator` over `(a_b, e^2)`, and clamp ODE queries to `[ab_min, ab_max] × [0, e2_max]` while logging exact clamp/extrapolation step fractions.

### 3.3 Unified Classifier, Failure, and Incomplete-Endpoint Handling

- Apply the exact Round 04 primary classification window (`classify_evection_r4`: final `10 T_lib_eval`, primary amplitude `< 160°`, unwrapped drift `< 320°`, `≥ 2` reversals, `e_floor = 1e-3`).
- Retain all 16 starting phases in every denominator; separately report `ever_captured`, `sustained_capture`, `temporary_capture`, `passage`, `disruption`, `indeterminate`, `unrun`, and worst-case bounds `[n_sust / 16, (n_sust + n_indet + n_unrun) / 16]`.
- **Common-Endpoint Integrity Rule**: Only trajectories satisfying `not disrupted`, `not indeterminate`, and `|t_final - t_end| <= 0.01 * t_end` enter the comparable-endpoint count $N_{\mathrm{comp}}$. If any of the 16 starts lacks a common terminal time (`N_comp < 16`), **never substitute an early-stopping value for the missing terminal endpoint**; mark the full-sample terminal-mean criterion **`Unevaluable`** and report the common-endpoint subset mean and paired MAE separately.

---

## 4. Frozen Quantitative Criteria (Original `P-R5-5` Scored Separately from New Stage 2 Criteria)

### 4.1 Original `P-R5-5` Criteria (Verbatim, Prior Access Disclosed)

Four-tier verdict scale: **Pass** / **Partial or Inconclusive** / **Falsified** / **Unevaluable**.

| ID | Criterion | Pass | Partial / Inconclusive | Falsified | Unevaluable |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **P-R5-5a** | `M0_emp1D_r4` sustained capture count (16 phases) | Point prediction `0/16`, tolerance `≤ 1/16` (`P_sust ≤ 0.0625`) | `n_sust(M0) ≤ 1` but uncertain/unrun upper bound exceeds `1/16` | `n_sust(M0) ≥ 2/16` (`P_sust ≥ 0.125`) | Solver failure or unrun cases prevent bounding |
| **P-R5-5b** | `M2_emp2D_nonsep` vs. `M4_4body_direct` sustained fraction (16 phases) | `|P_sust(M2) - P_sust(M4)| ≤ 0.25` **and** overlapping 95% Wilson CIs | `0.25 < |ΔP_sust| ≤ 0.35`, or `|ΔP_sust| ≤ 0.25` with uncertain/unrun bounds crossing tolerance | `|P_sust(M2) - P_sust(M4)| > 0.35` **and** disjoint 95% Wilson CIs | Unrun or uncertain cases prevent verdict |
| **P-R5-5c** | `M2` vs. `M4` whole-sample mean terminal eccentricity | All `16/16` reach common `t_end` **and** `|⟨e_final⟩_M2 - ⟨e_final⟩_M4| ≤ 0.04` | All `16/16` reach common `t_end`, `0.04 < |Δ⟨e_final⟩| ≤ 0.06` | All `16/16` reach common `t_end`, `|Δ⟨e_final⟩| > 0.06` | Any disruption/early stop/unrun causes `N_comp < 16` (**no early-stop substitution**) |

### 4.2 Additional Stage 2 Criteria (Scored Independently from `P-R5-5`)

| ID | Target & Comparison | Pre-Specified Quantitative Metric | Explicit Counterexample / Falsifier |
| :--- | :--- | :--- | :--- |
| **S2-V1-1** | `V1` phase-by-phase fidelity (`M2` vs. `M4`) | Report per-index agreement, missed captures (`M4=1, M2=0`), false captures (`M4=0, M2=1`), paired MAE on common-endpoint pairs (target `≤ 0.045`), and exact McNemar $p$. **Explicit disclaimer: neither overlapping Wilson CIs nor a large $p$-value demonstrates model equivalence.** | Total missed + false captures `> 6/16` or common-endpoint paired MAE `> 0.065` (even if aggregate means cancel). |
| **S2-V1-2** | `V1` numerical convergence (**labels & endpoints judged separately**) | **(a) Label stability**: `100%` primary label match on `p=0` (`IAS15`, `dt/2`, `cadence_4x`) and `p=7, 15` (`dt/2`, `cadence_4x`), for raw and smoothed labels. **(b) Endpoint convergence**: report raw instantaneous `e_final` and unpadded smoothed `e_final_sm_unpadded` relative errors separately (target `< 3%` on unpadded smoothed). | Any primary label or disruption flip across refinements, or `e_final_sm_unpadded` relative error `≥ 5%`. |
| **S2-I2-1** | `I2 (4.3 AU)` `e=0.225` exact Cartesian replay & long-window rematch | **(a) Same-state replay**: across `WHFast (1.25e-4, 6.25e-5)` and `IAS15 (1e-9, 1e-11)` and 4 windows (`1.57, 100, 288, 1000 yr`), precession rate for each fixed Cartesian state varies by `< 0.003 rad/yr`, while exact CR3BP Jacobi constant $C_J$ differs significantly between the two starts (`|\Delta C_J / C_J| > 10^{-4}`). **(b) Long-window rematching**: matching `100 yr` $(a_g, e_{\mathrm{free}})$ from both seeds tests whether residual precession gap collapses below `0.01 rad/yr` (all failed matches retained). | Discrepancy (`0.747` vs. `0.657 rad/yr`) vanishes under estimator/window/step changes, or identical $C_J$ (`< 10^{-6}`) yields distinct long-term precession rates. |
| **S2-I2-2** | `I2 (4.3 AU)` minimal 11:2 ninth-order harmonic causality falsification control | Pre-specified 3-radius sweep (`ref_inner = 0.1008 AU`, `target_11to2 = 0.099606 AU`, `ref_outer = 0.0984 AU`) × 6 eccentricities (`0.10..0.225`) over `288 yr` (`IAS15`, `Δt ≤ 0.04 yr` to prevent $\psi$ aliasing), plus 4-phase $\psi_0 \in \{0^\circ, 90^\circ, 180^\circ, 270^\circ\}$ sweep at $e = 0.175, 0.20$ across all 3 radii, plus migrating 4-body `I2 p=0` (`IAS15`) $\psi(t)$ vs. $\theta(t)$ audit. | **Falsifiers of pure 11:2 causality**: (1) high-$e$ precession turnover ($\mathrm{d}\omega/\mathrm{d}e < 0$) already appears at both non-resonant references (where $\psi$ circulates freely `> 20` cycles); (2) at fixed long-window invariants, $\psi_0$-phase spread at `0.099606 AU` is `< 0.015 rad/yr` (or no larger than non-resonant controls); (3) migrating 4-body `p=0` crosses `0.099606 AU` without sustained $\psi$-libration. |

---

## 5. Compute Budget, Checkpoints, and Stopping Margin

- **Free Local Hardware & Speed Estimate**: 4-core `Intel Xeon Platinum 8581C @ 2.10 GHz`. Scaling from Stage 1 (`4.3 AU`, `27.6 kyr`, `~85 s/run`), `V1 (4.0 AU)` (`t_end ≈ 22 kyr`) is estimated at `~68 s/run` for `WHFast (1.25e-4)` and `~185 s` for `IAS15 (1e-9)`.
- **Checkpointed Stage Plan**:
  1. Checkpoint 1 (`run_v1_ode.py` + `seal_v1_ode.txt`): **~1.5–2.0 min**;
  2. Checkpoint 2 (`run_v1_4body.py --mode main`, 16 phases across 4 cores, incremental CSV every 4 runs): **~4.5–5.5 min**;
  3. Checkpoint 3 (`run_v1_4body.py --mode conv`, 7 convergence runs across 4 cores): **~4.0–5.0 min**;
  4. Checkpoint 4 (`run_i2_mechanism.py`, Parts 1–3): **~3.0–4.0 min**;
  5. Checkpoint 5 (figures, bilingual reports, final local seal): **~1.0 min**.
  - **Estimated Total**: **~14.0–17.5 min**.
- **Hard Stage 2 Cap & Stopping Margin**:
  - **Total Compute Budget Cap**: **24.0 minutes** cumulative wall time;
  - **Early-Stopping Margin**: **4.0 minutes** (halt any non-primary exploratory sub-tasks if elapsed reaches **20.0 minutes**, prioritizing `V1` primary validation, `V1` convergence, `I2` exact state replay, failure logs, and final sealing).
  - Unrun or failed work must be listed explicitly without altering thresholds, windows, or phase IDs; no parameter scans beyond `V1 (4.0 AU)` and `I2 (4.3 AU)` are permitted.
