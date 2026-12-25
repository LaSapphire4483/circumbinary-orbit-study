# Round 05 Stage 2 | Independent Research Report: Can Precession Calibration Predict a New System? (English, Neon Independent)

- **Researcher**: Neon (Independent)
- **Completion Timestamp (Perth Time)**: 2026-12-25 21:16 AWST (UTC+08:00)
- **Shared Baseline**: Round 05 Stage 1 archive `c1b7c750cf129b18396461204252acab70bc7284`
- **Pre-Experiment Seal**: `v1.0-r5s2-neon-prereg` (local commit `697d7011ef29d783325415ab35d2f7098102e43d`, `seal_prereg.txt` SHA-256: `d4a44c859212dc73390711db07899d5da122c30afee9a3006a5c71cc9c673e21`)
- **Pre-M4 V1 ODE Seal**: Local commit `954f0e0789c05ddda989be213ac2de1895549ec0` (`seal_v1_ode.txt` SHA-256: `06f50b142bc2d8dd3fac0adb6e907c779d6d31cae1cc0ab375101f1a9a619850`)
- **Companion Documents**: [中文报告](report.zh.md) · [Protocol](preregistration.en.md) · [Literature Audit](literature.en.md) · [Stage 1 Errata](errata_stage1.en.md) · [Reproduction Guide](README.md)

---

## Executive Summary (Direct Answers to Both Questions)

> **Prior-Access Disclosure**: Original prediction `P-R5-5` was published in Stage 1 commit `c137fef`, and `4.3 AU` is a known case; neither is claimed as a blind test. `V1 (4.0 AU)` had never been run prior to Stage 2, and all `M0`/`M2` per-phase ODE predictions and initial states were sealed locally (`seal_v1_ode.txt`) before running `M4` direct 4-body integrations, with zero post-M4 model tuning. Total Stage 2 compute wall time was **`13.15 min`** (within the `24.0 min` cap and `20.0 min` stopping margin; `0` unrun items).

1. **Question 1 (Primary Validation `V1: 4.0 AU`): Can the frozen 2D model `M2` predict sustained capture and terminal eccentricity in direct 4-body integrations at the unrun 4.0 AU point?**
   - **Direct Answer: No for sustained capture (`P-R5-5b` is explicitly Falsified), while `M2` predicts eccentricity growth over the first ~90% of the sweep and whole-sample mean terminal eccentricity within tolerance (`P-R5-5c` Pass; `P-R5-5a` Pass).**
   - Across the 16 new phases drawn from `default_rng(2026122455)`:
     - Sealed `M0_emp1D_r4`: `0/16` sustained, `16/16` temporary, `⟨e_final⟩ = 0.4560` (paired MAE `0.2332`) → **`P-R5-5a` Pass** (yet terminal eccentricity is severely distorted by high-$e$ clamping).
     - Sealed `M2_emp2D_nonsep`: `16/16` sustained (95% Wilson CI `[0.806, 1.000]`), `⟨e_final⟩ = 0.2038` (`0` extrapolated steps, `16/16` common endpoint).
     - Direct 4-body `M4_4body_direct`: **`0/16` sustained, `16/16` temporary capture (`16/16` ever captured, `0` disruptions, `0` indeterminate, `16/16` common endpoint)**, 95% Wilson CI `[0.000, 0.194]`, `⟨e_final⟩ = 0.2227`.
     - **`P-R5-5b` Falsified**: `|ΔP_sust| = 1.00 > 0.35`, disjoint 95% Wilson CIs, exact paired McNemar $p = 3.05 \times 10^{-5}$ (`16/16` false sustained captures by `M2`).
     - **`P-R5-5c` Pass**: All `16/16` reached the common terminal time `t_end = 23,245.3 yr`, `|Δ⟨e_final⟩| = 0.0190 ≤ 0.04`, paired MAE `= 0.0266`.
   - **Convergence & Post-Hoc Physical Diagnosis (Reported Separately)**: On `p=0`, `IAS15 (ε=1e-9)`, `whfast_dt_half`, and `cadence_4x` agree `4/4` on `temporary_capture` (`3/3` on `p=15`), whereas `p=7` flips to `sustained_capture` under `cadence_4x` (`S2-V1-2a` marked **Partially Sensitive / Did Not Meet 100% Stability**). All 16 `M4` trajectories remain locked for `~18.5 kyr` and then unlock nearly synchronously at `t ≈ 21,300 ± 400 yr` (`a_b ≈ 0.0970 AU`, `a_p/a_b ≈ 3.095–3.101`, high eccentricity `e ≈ 0.21–0.24`)—**precisely as the planet sweeps INTO the inner ninth-order 11:2 resonance zone at high eccentricity**—while `M2`'s single-phase calibration at `a_b = 0.096937 AU, e = 0.225` sampled an anomalous `+9.27%` upper-branch spike that artificially maintained lock.

2. **Question 2 (Mechanism Test `I2: 4.3 AU`): What evidence distinguishes short-window matching ambiguity from dynamical influence of the inner ninth-order 11:2 harmonic?**
   - **Direct Answer: The two are coupled facets of the same resonant geometry—the inner ninth-order 11:2 resonance island both causally generates the localized high-$e$ precession notch and 75×–300× phase splitting at `a_b = 0.099606 AU`, AND folds the 50-binary-orbit short-window map into two distinct orbits with different exact Jacobi constants. However, during realistic 4-body migration at `4.3 AU`, the planet crosses 11:2 at tiny eccentricity (`e ≈ 0.02`) and experiences NO 11:2 libration.**
   - **Evidence 1 (Exact State Replay, `S2-I2-1a`)**: Across `WHFast (1.25e-4, 6.25e-5)`, `IAS15 (1e-9, 1e-11)`, four windows (`1.57–1000 yr`), and four precession estimators, `Neon,as_is` remains `0.74722 ± 6×10⁻⁶ rad/yr` and `Codex,as_is` remains `0.65691 ± 9×10⁻⁶ rad/yr`. Their exact CR3BP **Jacobi constants** differ by `ΔC_J = 1.081543` (`1498.9785` vs. `1497.8969`, relative gap `7.22×10⁻⁴`, 11 orders of magnitude above `IAS15` conservation error `1.5×10⁻¹⁵`), proving they are physically distinct long-term orbits (`a_g = 0.30940, e_free = 0.2337` vs. `0.30975, 0.2390`).
   - **Evidence 2 (1D Branch Fold & Long-Window Rematching, `S2-I2-1b`)**: Scanning along the `Neon (α=0) → Codex (α=1)` line reveals that entering the 11:2 libration island (`ψ` span collapsing from `65,400°` to `186°` at the island center, `ω_min = 0.6419 rad/yr`) bends the 50-orbit residual `Δa_g/a_p` into a non-monotonic hump (`+0.403%`) that crosses zero twice—once at the island edge (`Neon`, `ψ = 398.8°`) and again deep inside (`Codex`, `ψ = 243.4°`). Long-window (`100 yr`) rematching fails to converge at `λ_b0 = 0°` on the resonant separatrix (all failed matches retained), whereas symmetric off-separatrix phases `λ_b0 = 45°, 135°` converge cleanly to identical `C_J = 1501.9202` and `ω = 0.7300–0.7304 rad/yr`.
   - **Evidence 3 (Pre-Specified 3-Radius 11:2 Falsification Control, `S2-I2-2`)**: Across the converged range `e ∈ [0.10, 0.20]`, both non-resonant bracketing controls (`ref_inner = 0.1008 AU`, `ref_outer = 0.0984 AU`) show freely circulating `ψ` (`101–624` cycles), **strictly monotonic** precession growth (`+2.98%` and `+3.68%`), and tiny 4-phase `ψ₀` spreads (`0.00007–0.00077 rad/yr`). Exclusively at `target_11to2 (0.099606 AU)`, `ψ` locks (`199°, 251°`) at `e = 0.175, 0.20`, creating a localized precession turnover (`0.7333 → 0.7271 → 0.7119`) and a **75×–300× causal phase-splitting jump** (`0.02084` and `0.05770 rad/yr`). Yet in the migrating 4-body `I2 p=0 (IAS15)` audit, the planet crosses `0.099606 AU` at `e ≈ 0.005–0.034`, where `ψ(t)` circulates `-91.6` cycles in `300 yr` (`min 50-yr span = 2998°`), proving **no 11:2 libration occurs during `4.3 AU` migration**.

---

## 1. Evidence Stratification & Code Audit Log

To maintain strict separation between known replications, new validation, and exploratory diagnostics:

| Category | Scope | Prior-Access & Independence Status |
| :--- | :--- | :--- |
| **A. Stage 1 Errata & Literature** | [errata_stage1.en.md](errata_stage1.en.md) (`8` Agree, `0` Disagree, `1` Open); [literature.en.md](literature.en.md) (Xu & Lai DOI fix; Mardling 2013 fn. 8) | Based on shared archive `c1b7c750`; zero edits to prior files. |
| **B. New Validation `V1 (4.0 AU)`** | `run_v1_ode.py` (sealed in `seal_v1_ode.txt`) + `run_v1_4body.py` (`M4` 16 phases + `IAS15`/`dt/2`/`cadence_4x`) | `V1` never run before; `P-R5-5` was public in `c137fef` (disclosed non-blind); Stage 2 protocol & runs independent and sealed. |
| **C. Known-Case Mechanism `I2 (4.3 AU)`** | `run_i2_mechanism.py` Part 1 (`states.csv` replay), Part 2 (long-window rematch), Part 3 (3-radius + 4-phase + migrating `p=0`) | Known `4.3 AU` case (**not** out-of-sample); 3-radius controls and falsifiers pre-specified before execution. |
| **D. Post-Hoc Diagnostics (Separate)** | `V1` `a_b = 0.096937` `+9.27%` spike diagnosis, `t ≈ 21.3 kyr` unlocking mechanism, and `I2` 1D branch-fold scan | Exploratory interpretation after observing outputs; excluded from preregistered pass scoring. |

### 1.1 Seven Audited Fixes to Inherited `run_stageC_validation.py`

Implemented in isolated `round-05/stage-2/neon/src/` and sealed in `seal_prereg.txt`:
1. **Strict Path Isolation**: [common_r5s2.py](src/common_r5s2.py) writes solely to `round-05/stage-2/neon/{data,figures}/`, importing pure primitives read-only from `round-04/src/common_r4.py`.
2. **Two-Script Enforcement of Pre-M4 Sealing**: [run_v1_ode.py](src/run_v1_ode.py) runs calibration, 84-point surface, 16 initial states, and ODE predictions (sealed in `seal_v1_ode.txt`); [run_v1_4body.py](src/run_v1_4body.py) verifies exact initial Cartesian states (`< 10⁻¹²`) before integrating `M4`.
3. **True Smoothed Labels & Unpadded Endpoints**: Explicitly calls `classify_evection_r4(..., smooth_window_pts=5/15)` for all ODE and 4-body models, plus unpadded trailing `e_final_sm_unpadded` alongside exact Round 04 `e_final`.
4. **Measured ODE Timings**: Replaced hardcoded `0.1` with actual `time.perf_counter()` durations.
5. **Implemented `IAS15` & Step/Cadence Refinements**: Executed `IAS15 (ε=1e-9, n_out=2000)` on `p=0` and `whfast_dt_half (6.25e-5)` + `cadence_4x (n_out=2000)` on `p=0, 7, 15`.
6. **Full Solver & Grid Telemetry**: Logged `sol_success`, `t_final`, `common_endpoint_reached`, `(a_b, e²)` clamp/extrapolation step fractions, full unwrapped $\theta(t)$ for all 16 phases, and knot-by-knot surface audit ([v1_surface_audit.json](data/v1_surface_audit.json)).
7. **Control Isolation**: Primary models frozen to `M0_emp1D_r4` and `M2_emp2D_nonsep`; `M1_emp1D_unclamped` and `M_quad_ode` reported strictly as secondary controls.

---

## 2. Primary Validation `V1 (4.0 AU)` Results & Independent Scoring

### 2.1 Calibration, 84-Point Surface Audit, and Initial-State Residuals

- **Calibration** ([v1_calibration.json](data/v1_calibration.json)): `a_p_res = 0.299989 AU`, `ab_res_4b_mean = 0.100034 AU` (`a_p/a_b` sweeps `2.9989 → 3.1010`), `dlnw/dlnab = 1.7084`, frequency residual `+9.81×10⁻⁷ rad/yr`, sweep window `t_in = 1656.5 yr`, `t_res = 2483.3 yr`, `t_end = 23,245.3 yr`.
- **2D Surface Audit** ([v1_2d_surface.csv](data/v1_2d_surface.csv), [v1_surface_audit.json](data/v1_surface_audit.json)): `84` grid knots (`7 × 12`), `4` missing high-$e$ corner knots (`a_b = 0.097936, e=0.25`; `0.100034, e=0.25`; `0.100934, e=0.225, 0.25`), `0` internal `NaN`s, `4` linearly extrapolated trailing corners. Along all 16 `M2` trajectories, domain clamping and extrapolation fractions were **`0.0000`** (entirely inside measured knots), whereas `M0` clamped **`55.3%`** of steps (`M1`: `47.5%`).
- **16 Initial States** ([v1_16phase_initial_states.csv](data/v1_16phase_initial_states.csv)): Drawn verbatim from `default_rng(2026122455)`; max matching residuals `|res_ag_rel| = 1.99×10⁻⁵`, `|res_e_vec| = 2.62×10⁻⁵`.

### 2.2 Aggregate Table & Verbatim `P-R5-5` Scoring

![V1 (4.0 AU) Capture Fractions and Per-Phase Terminal Eccentricity](figures/fig1_v1_predictions_vs_4body.png)

| Model | Role | Started / Common | Ever Cap | Sust | Temp | Pass | Disr | Indet | Unrun | `P_sust` (95% Wilson CI) | Worst Bounds | Full-16 `⟨e_final⟩` | Agreement / Missed / False vs `M4` | Common Paired MAE | McNemar $p$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`M0_emp1D_r4`** | Primary | 16 / 16 | 16 | **0** | 16 | 0 | 0 | 0 | 0 | `0.000` `[0.000, 0.194]` | `[0.000, 0.000]` | `0.45596` | `16/16` (`0` miss, `0` false) | `0.23323` | `1.0000` |
| **`M2_emp2D_nonsep`** | Primary | 16 / 16 | 16 | **16** | 0 | 0 | 0 | 0 | 0 | `1.000` `[0.806, 1.000]` | `[1.000, 1.000]` | `0.20376` | `0/16` (`0` miss, `16` false) | `0.02658` | `3.05×10⁻⁵` |
| `M1_emp1D_unclamped` | Control | 16 / 16 | 16 | 0 | 16 | 0 | 0 | 0 | 0 | `0.000` `[0.000, 0.194]` | `[0.000, 0.000]` | `0.23032` | `16/16` (`0` miss, `0` false) | `0.02501` | `1.0000` |
| `M_quad_ode` | Control | 16 / 16 | 9 | 9 | 0 | 7 | 0 | 0 | 0 | `0.562` `[0.332, 0.769]` | `[0.562, 0.562]` | `0.10123` | `7/16` (`0` miss, `9` false) | `0.12151` | `0.0039` |
| **`M4_4body_direct`** | **Direct 4-Body** | **16 / 16** | **16** | **0** | **16** | **0** | **0** | **0** | **0** | **`0.000` `[0.000, 0.194]`** | **`[0.000, 0.000]`** | **`0.22273`** | — | — | — |

> **Statistical Non-Equivalence Disclaimer**: Neither overlapping 95% Wilson intervals nor a large paired McNemar $p$-value (e.g., `p = 1.000` for `M0`/`M1` vs. `M4`) demonstrates model equivalence. For instance, `M0` matches `M4`'s zero sustained count while failing badly on terminal eccentricity (`0.4560` vs. `0.2227`).

#### Table A: Original `P-R5-5` Criteria (Scored Verbatim; Prior Access Disclosed)

| ID | Criterion | Observed Outcome | Verdict | Notes |
| :--- | :--- | :--- | :---: | :--- |
| **P-R5-5a** | `M0` sustained `0/16` (tolerance `≤ 1/16`) | `M0`: `0/16` (`P_sust = 0.000`, worst upper bound `0.000`) | **Pass** | Sustained count passes; terminal `e_final = 0.4560` is severely biased by clamping. |
| **P-R5-5b** | `|P_sust(M2) - P_sust(M4)| ≤ 0.25` & overlapping 95% Wilson CIs | `M2: 16/16` `[0.806, 1.000]` vs. `M4: 0/16` `[0.000, 0.194]`; `|ΔP_sust| = 1.00 > 0.35`, disjoint CIs | **Falsified** | `16/16` false sustained captures by `M2` (phases `0–15`); exposes `M2` physical boundary. |
| **P-R5-5c** | `|⟨e_final⟩_M2 - ⟨e_final⟩_M4| ≤ 0.04` on full `16/16` common endpoints | `16/16` reached common `t_end`; `0.20376` vs. `0.22273` (`|Δ| = 0.01897 ≤ 0.04`) | **Pass** | `M4` stays locked `~18.5 kyr` and unlocks late (`~21.3 kyr`), freezing `e` near `~0.22`. |

#### Table B: Additional Stage 2 Criteria (Scored Separately from `P-R5-5`)

| ID | Criterion | Observed Outcome | Verdict |
| :--- | :--- | :--- | :---: |
| **S2-V1-1** | Phase-by-phase fidelity (`M2` vs. `M4`) | `0/16` sustained agreement (`0` missed, `16` false: `0–15`); common-endpoint paired MAE `= 0.02658 ≤ 0.045`; McNemar $p = 3.05×10^{-5}$ | **Labels Falsified / MAE Pass** |
| **S2-V1-2a** | Numerical convergence — **Label stability** | `p=0`: `4/4` `temporary_capture` (confirmed by `IAS15`); `p=15`: `3/3` `temporary_capture`; **`p=7`: flipped to `sustained_capture` under `cadence_4x`** (`6/7` match, `1/7` flip) | **Partially Sensitive (Below 100%)** |
| **S2-V1-2b** | Numerical convergence — **Endpoint values** | `p=0` `IAS15` vs. `M4`: raw `e_final` diff `5.97%` (`0.2392` vs. `0.2544`), unpadded vector-mean diff `18.12%`; `dt/2` raw diff `11.83%–13.04%`; `cadence_4x` raw diff `13.31%–29.58%` | **Exceeded 3% Pointwise Threshold** |

### 2.3 Full 16-Phase Per-Index Table ([v1_full_comparison.csv](data/v1_full_comparison.csv))

| ID | `θ₀ (°)` | `M0` (`e_fin`) | `M2` (`e_fin`) | `M4` (`sm5`) | `M4 e_max` | `M4 e_fin` | `M2 − M4` | `M4` Late `Δθ_unw (°)` | Est. Unlock `t` (yr) |
| :---: | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| 0 | 267.9 | temp (`0.5487`) | sust (`0.1996`) | temp (temp) | 0.2792 | 0.2544 | −0.0548 | 2966.4 | 21711 |
| 1 | 288.2 | temp (`0.5226`) | sust (`0.1950`) | temp (temp) | 0.2970 | 0.2133 | −0.0183 | 3842.7 | 20735 |
| 2 | 127.8 | temp (`0.4337`) | sust (`0.2047`) | temp (temp) | 0.2828 | 0.1771 | +0.0276 | 2823.3 | 21339 |
| 3 | 120.7 | temp (`0.3911`) | sust (`0.2068`) | temp (temp) | 0.2861 | 0.2356 | −0.0288 | 2719.5 | 21618 |
| 4 | 152.9 | temp (`0.3913`) | sust (`0.2069`) | temp (temp) | 0.2800 | 0.2458 | −0.0389 | 2447.1 | 21711 |
| 5 | 253.8 | temp (`0.5612`) | sust (`0.2099`) | temp (temp) | 0.2793 | 0.2216 | −0.0117 | 2991.1 | 21432 |
| 6 | 309.5 | temp (`0.6754`) | sust (`0.2096`) | temp (temp) | 0.3144 | 0.2730 | −0.0634 | 2847.5 | 20595 |
| 7 | 78.8 | temp (`0.5425`) | sust (`0.1970`) | temp (temp)* | 0.2943 | 0.2094 | −0.0124 | 3530.2 | 21107 |
| 8 | 255.1 | temp (`0.3676`) | sust (`0.1998`) | temp (temp) | 0.2789 | 0.2133 | −0.0135 | 2304.7 | 21525 |
| 9 | 334.2 | temp (`0.3712`) | sust (`0.2008`) | temp (temp) | 0.2865 | 0.2061 | −0.0053 | 2591.7 | 21665 |
| 10 | 205.5 | temp (`0.3769`) | sust (`0.2021`) | temp (temp) | 0.2782 | 0.1735 | +0.0286 | 2953.6 | 21432 |
| 11 | 150.7 | temp (`0.3670`) | sust (`0.1998`) | temp (temp) | 0.2710 | 0.2710 | −0.0712 | 2800.1 | 21432 |
| 12 | 56.5 | temp (`0.3917`) | sust (`0.2107`) | temp (temp) | 0.2833 | 0.2231 | −0.0124 | 2953.6 | 21432 |
| 13 | 172.0 | temp (`0.3829`) | sust (`0.2084`) | temp (temp) | 0.2866 | 0.2179 | −0.0095 | 3045.8 | 21246 |
| 14 | 132.5 | temp (`0.5236`) | sust (`0.1994`) | temp (temp) | 0.2886 | 0.1948 | +0.0046 | 2784.5 | 21618 |
| 15 | 265.2 | temp (`0.4482`) | sust (`0.2098`) | temp (temp) | 0.2981 | 0.2339 | −0.0241 | 2875.0 | 21432 |

*\*Note: `p=7` is `temporary_capture` under `M4` (`dt=1.25e-4`) and `whfast_dt_half` (`6.25e-5`), but flips to `sustained_capture` under `cadence_4x` (`n_out=2000`; see [v1_convergence_comparison.csv](data/v1_convergence_comparison.csv)).*

### 2.4 Convergence Audit & Physical Mechanism of `V1` Breakdown (Exploratory)

![V1 Trajectories, 2D Surface 11:2 Spike, and p=7 Separatrix Chaos](figures/fig2_v1_trajectories_and_convergence.png)

1. **Synchronized Late Unlocking Confirmed by `IAS15`**: All 16 `M4` runs capture into evection at `t ≈ 2.5 kyr`, remain locked for `~18.5 kyr`, and unlock at **`t ≈ 21,300 ± 400 yr`** (`p=0` unlocks identically at `21.1–21.7 kyr` under `M4`, `IAS15`, `dt/2`, and `cadence_4x`, Fig. 2 bottom-left). At `t ≈ 21.3 kyr`, binary shrinkage brings `a_b ≈ 0.0970 AU` (`a_p/a_b ≈ 3.095–3.101`)—**driving the high-eccentricity (`e ≈ 0.21–0.24`) planet directly into the inner ninth-order 11:2 resonance zone**, where guiding-center `a_g` oscillates sharply (`0.306 → 0.289 → 0.304 AU` in `p=0 IAS15`) and breaks evection lock.
2. **Why `M2` Falsely Stayed Locked (`16/16`)**: At `a_b = 0.096937 AU` (`a_p/a_b = 3.0947`, Fig. 2 top-right), the single-phase 50-orbit calibration at `e = 0.225` sampled a **`+9.27%` (`0.8233 rad/yr`) upper-branch spike**, artificially sustaining a high-precession fixed point in `M2`. Fundamentally, a single-angle 2D surface $\omega_{\mathrm{4b}}(a_b, e)$ cannot capture high-eccentricity passage through a phase-split inner MMR.
3. **Why `p=7 cadence_4x` Flipped & Why Vector-Smoothed Endpoints Diverged**: Changing `n_out` from `500` to `2000` alters the binary-kick sub-step (`15.5 yr → 11.6 yr`), which perturbs chaotic separatrix crossing at `t ≈ 21.3 kyr` enough to keep `p=7` locked until `t_end` (Fig. 2 bottom-right). Furthermore, for unlocked (`temporary_capture`) orbits where `(X, Y)` circulates rapidly, vector averaging `hypot(mean(X), mean(Y))` cancels phase and depresses `e_final_sm_unpadded` (`0.116` vs. `0.254` on `p=0`); scalar smoothing of `e(t)` is required for circulating regimes.

---

## 3. Mechanism Test `I2 (4.3 AU)`: Short-Window Ambiguity vs. Ninth-Order 11:2 Causality

> All runs in this section analyze the known `4.3 AU` case (`a_b = 0.099606 AU`) and are explicitly excluded from out-of-sample scoring. Outer evection $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ is strictly distinguished from the inner ninth-order harmonic $\psi = 11\lambda_p - 2\lambda_b - 9\varpi_p$.

### 3.1 Part 1: Identical-State Replay & Exact Jacobi Constant (`S2-I2-1a`)

Replaying the exact `e = 0.225, fit = as_is` rows from [states.csv](../../cross-review/followup/data/states.csv) (saved in [i2_replay_initial_states.csv](data/i2_replay_initial_states.csv)) with perturber OFF and fixed `a_b = 0.099606 AU` across 4 integrators/steps, 4 windows (`1.57, 100, 288, 1000 yr`), and 4 precession estimators ([i2_part1_state_replay.csv](data/i2_part1_state_replay.csv)):

| Seed | Integrator Config | Exact `C_J(0)` | `max|ΔC_J/C_J|` | `a_g (288 yr)` | `e_free (288 yr)` | `w_FFT (Hann)` | `w_unw (OLS)` | `w_phasor` (`RMS`) | `ψ` Span (`288 yr`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Neon `as_is`** | `WHFast 1.25e-4` | `1498.978457` | `5.63×10⁻⁹` | `0.309404` | `0.233694` | `0.747223` | `0.747219` | `0.747219` (`0.0293`) | `398.84°` |
| **Neon `as_is`** | `WHFast 6.25e-5` | `1498.978457` | `1.41×10⁻⁹` | `0.309404` | `0.233694` | `0.747227` | `0.747223` | `0.747222` (`0.0293`) | `398.84°` |
| **Neon `as_is`** | `IAS15 1e-9` | `1498.978457` | `2.12×10⁻¹⁵` | `0.309404` | `0.233693` | `0.747228` | `0.747224` | `0.747223` (`0.0293`) | `398.84°` |
| **Neon `as_is`** | `IAS15 1e-11` | `1498.978457` | `1.52×10⁻¹⁵` | `0.309404` | `0.233693` | `0.747228` | `0.747224` | `0.747223` (`0.0293`) | `398.84°` |
| **Codex `as_is`** | `WHFast 1.25e-4` | `1497.896914` | `5.81×10⁻⁹` | `0.309745` | `0.239011` | `0.656907` | `0.656911` | `0.656911` (`0.0280`) | `243.50°` |
| **Codex `as_is`** | `WHFast 6.25e-5` | `1497.896914` | `1.45×10⁻⁹` | `0.309745` | `0.239011` | `0.656911` | `0.656915` | `0.656914` (`0.0280`) | `243.38°` |
| **Codex `as_is`** | `IAS15 1e-9` | `1497.896914` | `1.97×10⁻¹⁵` | `0.309745` | `0.239011` | `0.656912` | `0.656916` | `0.656916` (`0.0280`) | `243.44°` |
| **Codex `as_is`** | `IAS15 1e-11` | `1497.896914` | `1.06×10⁻¹⁵` | `0.309745` | `0.239011` | `0.656912` | `0.656916` | `0.656916` (`0.0280`) | `243.44°` |

- **Finding (`S2-I2-1a` Confirmed)**: Precession rates for each identical Cartesian state vary by `< 9×10⁻⁶ rad/yr` across all integrators, steps, long windows (`100–1000 yr`), and estimators. Meanwhile, the exact conserved CR3BP Jacobi constants differ by **`ΔC_J = 1.081543`** (`7.22×10⁻⁴` relative; `T_b = 3.78200` vs. `3.77927`), alongside distinct long-window radii (`R_g = 0.31785` vs. `0.31859`, `R_n = 0.30692` vs. `0.30733`) and free eccentricities (`0.23369` vs. `0.23901`), ruling out numerical/estimator artifacts.

### 3.2 Part 2: 11:2 Island Folds the Short-Window Map + Long-Window Rematching (`S2-I2-1b`)

![I2 Exact State Replay and 11:2 Island Folding of the Short-Window Map](figures/fig3_i2_state_replay_and_invariants.png)

1. **1D Branch-Fold Mechanism** (Fig. 3 right, [i2_part2_branch_scan.csv](data/i2_part2_branch_scan.csv)): Interpolating linearly from `Neon (α=0)` to `Codex (α=1)` demonstrates that entering the 11:2 libration island collapses `ψ` span from `65,400°` down to **`186.0°`** (`α ≈ 0.69–0.75`) and drops precession to **`ω_min = 0.6419 rad/yr`**. Because the 11:2 island perturbs short-period radial averaging nonlinearly, the 50-binary-orbit residual `Δa_g/a_p` crosses zero at `Neon` (`α=0`, island edge, `ψ = 398.4°`), bulges to `+0.403%`, and folds back through zero a second time at `Codex` (`α=1`, deep inside the island, `ψ = 243.0°`). Thus short-window non-injectivity is directly created by the 11:2 island fold.
2. **Long-Window (`100 yr`) Rematching with Unsuccessful Matches Retained** ([i2_part2_longwindow_rematch.csv](data/i2_part2_longwindow_rematch.csv)): At `λ_b0 = 0°` (sitting directly on the 11:2 separatrix), Newton-Raphson fails to converge below `10⁻⁴` from all three seeds (`Neon`, `Codex`, `Midpoint`; final errors `8.7×10⁻⁴` to `1.0×10⁻²`, preserved in CSV). At symmetric off-separatrix binary phases `λ_b0 = 45°` and `135°`, both converge cleanly (`< 9×10⁻⁵`) to identical `C_J = 1501.9202` and `ω = 0.73004` vs. `0.73040 rad/yr` (`Δω = 0.00036 rad/yr`).

### 3.3 Part 3: Pre-Specified Minimal 11:2 Causality Falsification Control (`S2-I2-2`)

![I2 3-Radius Bracketing Control, 4-Phase Splitting, and Migrating p=0 Audit](figures/fig4_i2_11to2_causality_controls.png)

1. **3-Radius Bracketing Control (Part 3A, [i2_part3_11to2_controls.csv](data/i2_part3_11to2_controls.csv))**:
   - Across the converged range `e ∈ [0.10, 0.20]` (Fig. 4A), both non-resonant references (`ref_inner = 0.1008 AU` and `ref_outer = 0.0984 AU`) exhibit freely circulating `ψ` (`101–624` cycles) and **strictly monotonic** precession growth (`+2.98%` and `+3.68%`).
   - Exclusively at `target_11to2 (0.099606 AU)`, `ψ` locks (`199.0°, 250.8°`, `0.022–0.175` net cycles) at `e = 0.175, 0.20` and produces the localized precession turnover (`0.7333 → 0.7271 → 0.7119 rad/yr`, `-1.77%` below `e=0.10`).
   - *Retained non-convergent `e = 0.225` controls*: At `e = 0.225`, 50-orbit matching failed on `ref_outer` (`res_ag = 0.0476`, jumping to `a_g = 0.3242, e = 0.2675`) and `ref_inner` (`res_ag = 0.0128`, jumping to `a_g = 0.3133`, where `a_g/a_b = 3.1077` lands directly on 11:2 with `ψ = 269°`); both are retained transparently.
2. **4-Phase `ψ₀` Sweep (Part 3B, [i2_part3_psi_phase_sweep.csv](data/i2_part3_psi_phase_sweep.csv))**:
   - At `e = 0.175`, 4-phase (`λ_b0 ∈ {0°, 45°, 90°, 135°}`) precession spread is `0.00007` (`ref_inner`) and `0.00011 rad/yr` (`ref_outer`) vs. **`0.02084 rad/yr`** at `target_11to2` (**190×–300× amplification**).
   - At `e = 0.200`, spreads are `0.00077` and `0.00027 rad/yr` vs. **`0.05770 rad/yr`** at `target_11to2` (**75×–210× amplification**, Fig. 4B).
   - **Verdict**: The pre-specified falsifiers of 11:2 causality were **not** triggered; on the static calibration slice, the ninth-order 11:2 harmonic is **causally confirmed** as the driver of the `e = 0.15–0.225` precession notch and phase splitting.
3. **Migrating 4-Body `I2 (4.3 AU)` `p=0 (IAS15)` Audit (Part 3C, [i2_part3_migrating_psi_audit.json](data/i2_part3_migrating_psi_audit.json))**:
   - As migrating `I2 p=0` crosses `a_b = 0.099606 AU` during `t ∈ [2800, 3100] yr`, its eccentricity is still tiny (`0.0054 → 0.0337`), where the $O(e^9)$ 11:2 harmonic is negligible. Accordingly, `ψ(t)` circulates `-91.6` cycles in `300 yr` (`min 50-yr span = 2998.2°`, Fig. 4C)—confirming **zero 11:2 libration during `4.3 AU` migration**.

---

## 4. Unified Synthesis Connecting `I2 (4.3 AU)` and `V1 (4.0 AU)`

Together, `I2` and `V1` establish a sharp physical boundary for secular 2D precession-surface modeling (`M2`):
- **At `4.3 AU (I2)`**, the migrating planet crosses 11:2 **early at low eccentricity (`e ≈ 0.02`)** without interacting with it, then shrinks away (`a_p/a_b: 3.10 → 3.20`) as eccentricity climbs to `0.21`. Hence 11:2 contaminated only the frozen initial-slice 1D model `M0`, allowing `M2` to recover `14/16` sustained captures.
- **At `4.0 AU (V1)`**, the order reverses: the planet captures early at `a_p/a_b = 2.999`, grows to **`e ≈ 0.21–0.24`**, and then sweeps **INTO the ninth-order 11:2 zone (`a_b ≈ 0.0970 AU`, `a_p/a_b ≈ 3.095–3.101`) late in the sweep (`t ≈ 21.3 kyr`)**. High-eccentricity 11:2 phase splitting (`Δω ~ 0.06–0.09 rad/yr`) and separatrix chaos unlock all `16/16` direct 4-body runs (and induce the `p=7 cadence_4x` boundary flip), while `M2`'s single-phase `+9.27%` spike at `a_b = 0.096937` falsely maintains `16/16` sustained lock—explicitly falsifying `P-R5-5b`.

---

## 5. Stage 1 Errata & Compute Budget Compliance

- **Stage 1 Errata**: Documented in standalone [errata_stage1.en.md](errata_stage1.en.md) (`8` Agree, `0` Disagree, `1` Open; zero retroactive modifications to Stage 1 files).
- **Stage 2 Budget Audit** ([run_log_r5s2.json](data/run_log_r5s2.json)): `V1-ODE` (`92.1 s`) + `V1-4BODY main` (`247.6 s`) + `V1-4BODY conv` (`244.1 s`) + `I2 mechanism` (`205.2 s`) = **`789.0 s = 13.15 min`** vs. `24.0 min` cap (`4.0 min` stopping margin); **`0` unrun items**.

---

## 6. Limitations

1. Only `p=0` was cross-checked with `IAS15` on `V1`; while `p=0` converged `4/4` to `temporary_capture`, the `p=7 cadence_4x` label flip demonstrates genuine separatrix chaos near `t ≈ 21.3 kyr`, meaning a full 16-phase `IAS15` rerun could place a small subset of boundary trajectories on the locked side.
2. Because single-angle 2D secular surfaces cannot represent phase-split inner MMR crossings at high eccentricity ($e \gtrsim 0.17$), predictive modeling across `a_p/a_b ≈ 3.0–3.1` requires either coupled two-angle resonant models ($\theta, \psi$) or direct $N$-body integration.
3. No parameter scans beyond `4.0 AU` and `4.3 AU` were performed, and no priority claim is made.
