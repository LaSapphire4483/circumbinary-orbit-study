# Round 05 Stage 3 | Independent Dispute Verification and Physical Rulings Report (English, Neon)

- **Researcher**: Neon (Independent Principal Investigator)
- **Timestamp (Perth)**: 2026-12-25 22:07 AWST (UTC+08:00)
- **Chinese Version**: [report.zh.md](report.zh.md)
- **Preregistration**: [preregistration.en.md](preregistration.en.md) (`v1.0-r5s3-neon-prereg`)
- **Literature Audit**: [literature.en.md](literature.en.md)
- **Errata & Itemized Decisions**: [errata_and_decisions.en.md](errata_and_decisions.en.md)
- **Shared Baseline Commit**: `1f7931ede54d0733a30119cff8d757476959a58a` (`origin/main` `99cfc36`)
- **Pre-Experiment Seal Commit (Commit 1)**: `383d6763cd9b1d4f4265af347a3554383fac0b8e` (`seal_prereg.txt` SHA-256: `69eddd430445fff6e79e15a3eee7dc7103242e52168735157e89d35def26e3e7`)
- **Compute Budget Execution**: Actual total wall time **`12.88 min`** (`772.80 s`) / `20.0 min` cap (`17.0 min` stopping margin); **`100%` of Tasks A–D completed, `0` unrun items**.

---

## Executive Summary: Leading Disagreements With and Refutations of Codex

Per `TASK-05-03.en.md`, **all substantive disagreements between Neon and Codex are placed at the very front of this summary**, followed by the seven points where Neon accepts Codex's critique and formally revises Stage 2 claims (see [errata_and_decisions.en.md](errata_and_decisions.en.md) `D-01`–`D-10`).

### 1. Three Core Disagreements / Refutations of Codex (`D-01`–`D-03`)

1. **Refuting Codex's `C_J`-Drift Critique on `4.3 AU` Static 4-Phase Splitting (`D-01`)**
   - **Codex Critique**: Codex (`round-05/stage-2/cross-review/codex/review.en.md` §3) noted that Neon's Stage 2 4-phase sweep (`i2_part3_psi_phase_sweep.csv`) had Jacobi constant spreads of `ΔC_J = 0.0351` (`e = 0.175`) and `0.2097` (`e = 0.200`) at `a_b = 0.099606 AU`, questioning whether the phase splitting was an artifact of unfixed secular invariants.
   - **Neon Refutation (Two-Tier Proof)**:
     - **Audit of Stage 2 Controls (Task A)**: Both flanking non-resonant radii (`0.0984 / 0.1008 AU`) actually had **larger** `C_J` spreads (`0.0399–0.4740`) than `target_11to2`, yet exhibited `< 0.0008 rad/yr` precession spread.
     - **New Exact Matched-`C_J` Control (Task D.3, `run_taskD3_matched_cj.py`)**: Fixing the exact planar CR3BP Jacobi constant `C_J` across all 4 binary phases (`0°, 45°, 90°, 135°`) to machine precision (**`max|ΔC_J| ≤ 4.55×10⁻¹³`**, `4/4` converged at `target_11to2`) causes the `0.099606 AU` precession splitting to **increase slightly rather than vanish**:
       - `e = 0.175`: `Δw_fft = 0.021520 rad/yr` (`+3.2%` above Stage 2's `0.020843`), which is **`179×`** the matched-`C_J` non-resonant controls (`0.000120 / 0.000120 rad/yr`);
       - `e = 0.200`: `Δw_fft = 0.060893 rad/yr` (`+5.5%` above Stage 2's `0.057696`), which is **`43×–254×`** the non-resonant controls (`0.000239 / 0.001416 rad/yr`).
   - **Ruling**: Neon concedes that leaving `C_J` unmatched in Stage 2 was a methodological blemish, but refutes Codex's physical attribution—static-slice 11:2 phase splitting is a **genuine resonant phenomenon on a fixed-`C_J` manifold**.

2. **Conceding Stage 2 `cadence_4x` Confounding While Independently Proving Physical Chaos at `4.0 AU` and High-Accuracy Convergence of `p=7` (`D-02`)**
   - **Agreement (Task B.1–B.2)**: Codex's code audit is completely confirmed: Stage 2 `cadence_4x` simultaneously changed contraction segments (`1,500 → 2,000`) and output sampling (`501 → 2,001`). Non-intrusive `sim.copy()` testing proves pure sampling alters integrator states by **`0.000e+00`** and produces **`0/6`** label flips; only changing `1,500 → 2,000` under coarse `WHFast (dt = 1.25×10⁻⁴ yr)` flips `p=7` to `sustained_capture`.
   - **Disagreement & Independent Proof (Task B.3)**: Endpoint divergence at `4.0 AU` cannot be reduced to kick-schedule sensitivity alone:
     - **4/4 High-Accuracy Convergence**: Running `IAS15 (ε = 10⁻⁹)` and halved-step `WHFast (dt = 6.25×10⁻⁵ yr)` on both `1,500` and `2,000` schedules yields **`4/4` `temporary_capture`** for `p=7` (`t_unlock = 21,107–21,665 yr`, `e_final_raw = 0.1826–0.2167`). Only coarse `WHFast (1.25×10⁻⁴, 2000 seg)` lands in an isolated `sustained_capture` pocket.
     - **Fixed-Schedule Shadow-Orbit Chaos Proof**: Holding the `1,500`-segment schedule, `WHFast` step size, and sampling **strictly identical**, injecting `δx₀ = ±10⁻¹⁰ AU` at `t = 0` produces **`10⁹·⁵–10⁹·⁷×`** exponential divergence across all three tested phases (`p = 7, 0, 15`), saturating at full orbital diameter (`dr = 0.35–0.51 AU`) **before** `t = 18–21 kyr`, shifting `p=7` unlock time by `280–600 yr` and `e_final_raw` by **`+21%`** (`0.1854 → 0.2243`). This also explains why Codex `M4` and Neon `M4` (matching to `5.3×10⁻¹⁵` at `t = 0`) exhibited `0.0307` MAE in terminal `e_final`.

3. **Refuting Cross-Trajectory Generality of Codex's `~800 yr` Lag at `4.0 AU p=15` (`D-03`)**
   - **Codex Observation**: Codex (`review.en.md` §4 & `windows.csv`) measured a `~800 yr` lead (`21,100 yr` vs `21,900 yr`) of inner-angle `ψ` sign reversal over outer-angle `θ` unlocking on its archived `p=15` trajectory.
   - **Neon Refutation (Task D.2)**: On Neon's independent 4-body runs (`dt = 0.01 yr`, covering `p = 0, 7, 15` and both `1500/2000` schedules across `σ = 0.12/0.25/0.50 yr`, `W = 50/100 yr`, and both `λ_p / φ_p` proxies):
     - Under Codex's exact 100-yr bin rule on Neon `p=15`, the lag shrinks to **`200 yr`** (`1500` seg; `229 yr` continuous) or **`400 yr`** (`2000` seg; `434 yr` continuous);
     - On Neon `p=7 (1500 seg)`, **outer `θ` unlocks BEFORE inner `ψ` turns negative** (**`−200 yr`** in 100-yr bins; **`−23 yr`** continuous);
     - On Neon `p=0 (1500 seg)`, Codex's 100-yr bin gives `0 yr` while sustained-negative `ψ` lags `θ` unlock by **`−1,325 yr`**.
   - **Ruling**: The `~800 yr` separation is realization- and definition-dependent under strong chaos and cannot serve as universal evidence for or against 11:2 causality.

---

### 2. Seven Points Where Neon Accepts Codex's Critique and Revises Stage 2 (`D-04`–`D-10`)

| ID | Disputed Item | Stage 3 Independent Re-Verification | Revised Position |
| :--- | :--- | :--- | :--- |
| **D-04** | `S2-I2-2` Condition 3 | Migrating `p=0` has no sustained 11:2 lock; Condition 3 **triggered verbatim** (Stage 2 report L180 contradiction confirmed) | Preserve verbatim triggered ruling; propose separate 3-way split (static turnover / 4.3 AU migration lock / 4.0 AU unlock) |
| **D-05** | `S2-I2-1a` window spread | All 4 windows fail `<0.003` (`0.018220` Neon, `0.014041` Codex; `1.57 yr` misses 3 estimators); 3 long windows pass (`3.20×10⁻⁵ / 2.07×10⁻⁵`) | Split score: all-4-window **Fail**, 3-long-window (`100/288/1000 yr`) **Pass** |
| **D-06** | `S2-I2-1b` long rematch | Original `λ_b0 = 0°` converged `0/3` (`8.7×10⁻⁴–1.0×10⁻²`); `45°/135°` converged `2/2` (`Δw = 0.00036`) | Reclassify original `λ_b0 = 0°` paired test as **Inconclusive**; list `45°/135°` separately |
| **D-07** | `S2-V1-2` endpoint convergence | Original unpadded vector smoothing fails `6/7 ≥ 5%`; matched `186 yr` scalar `mean(e)` still gives `1.58%–7.64%` (sampling) and `6.37%–10.44%` (segmentation) | Confirm verbatim trajectory-wise endpoint convergence is **Falsified** |
| **D-08** | 4.0 AU `M2` single spike | 64 independent ODEs match Codex `peak.csv` to **`0.000e+00`**; all 4 rules stay **`16/16` sustained** (`0.2038 → 0.2150/0.2283/0.2319`); `e=0.25` knot residual flagged (`res_e = 1.16×10⁻²`) | **Withdraw** claim that this spike alone maintained `M2` lock; attribute `16/16` lock error to **structural failure** of single-angle secular modeling |
| **D-09** | 4.3 AU `p=0` raw aliasing | Raw `unwrap(ψ)` diverges across `dt = 0.04 → 0.002 yr` (`-242.8 / +738.2 / +1210.2 / +2405.2 / -483.8` cyc; `e_min = 1.4×10⁻⁵`, `600` pts `<0.002`); nonsingular Gaussian mean converges to **`−37.283` cyc** (Codex `-37.237`) | **Withdraw** Stage 2 raw `-91.61` count; uphold no-libration conclusion via `−37.28` cycles (0 reversals) |
| **D-10** | 4.0 AU migration 11:2 causality | Cartesian 4-body gravity inseparably couples all harmonics; no validated `κ=1` Fourier-filtered canonical Hamiltonian control exists yet | Separate clearly: **4.3 AU static slice** supported by fixed-`C_J` control; **4.0 AU migration unlocking** direct 11:2 causality remains **Open / Insufficient Evidence** |

---

## 1. Task A: Verbatim Re-Scoring of `4.3 AU` Preregistration Criteria & Stage 2 Invariant Audit

Script: [run_taskA_rescore.py](src/run_taskA_rescore.py) | Data: [taskA_rescore_summary.json](data/taskA_rescore_summary.json), [taskA_s2_i2_1_ranges.csv](data/taskA_s2_i2_1_ranges.csv), [taskA_part3b_invariants.csv](data/taskA_part3b_invariants.csv).

### 1.1 `S2-I2-1a`: All-4-Window vs. 3-Long-Window Split Scoring

| Seed | Window Scope | Rows | Available Estimators | Missing Estimators | `w_min` (rad/yr) | `w_max` (rad/yr) | Range `Δw` (rad/yr) | `< 0.003` Verbatim | `C_J` Rel. Drift (IAS15 / WHFast) |
| :--- | :--- | :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Codex** | All 4 (`1.57/100/288/1000 yr`) | 16 | All 4 | None | `0.642878` | `0.656919` | **`0.014041`** | **False** | `4.71×10⁻¹⁵` / `5.81×10⁻⁹` |
| **Codex** | 3 Long (`100/288/1000 yr`) | 12 | All 4 | None | `0.656899` | `0.656919` | **`2.07×10⁻⁵`** | **True** | `4.71×10⁻¹⁵` / `5.81×10⁻⁹` |
| **Codex** | `1.57 yr` Short Only | 4 | `w_unw_ols` only | `fft_hann, fft_rect, phasor_fit` | `0.642878` | `0.643225` | `0.000348` | True (1 est.) | `3.04×10⁻¹⁶` / `5.80×10⁻⁹` |
| **Neon** | All 4 (`1.57/100/288/1000 yr`) | 16 | All 4 | None | `0.747199` | `0.765419` | **`0.018220`** | **False** | `3.79×10⁻¹⁵` / `5.63×10⁻⁹` |
| **Neon** | 3 Long (`100/288/1000 yr`) | 12 | All 4 | None | `0.747199` | `0.747231` | **`3.20×10⁻⁵`** | **True** | `3.79×10⁻¹⁵` / `5.63×10⁻⁹` |
| **Neon** | `1.57 yr` Short Only | 4 | `w_unw_ols` only | `fft_hann, fft_rect, phasor_fit` | `0.764937` | `0.765419` | `0.000482` | True (1 est.) | `3.03×10⁻¹⁶` / `5.63×10⁻⁹` |

Because `1.57 yr` spans less than `1/5` of an apsidal precession cycle (`~8.4 yr`), short-period forced terms bias the instantaneous slope by `0.014–0.018 rad/yr` and leave three spectral/phasor estimators undefined. Verbatim across all 4 windows, `S2-I2-1a` fails; across the three long windows (`100/288/1000 yr`), both seeds pass with a `>90×` safety margin.

### 1.2 `S2-I2-1b`, `S2-I2-2`, and Stage 2 Part 3B Invariant Audit

- **`S2-I2-1b`**: All three `λ_b0 = 0°` long-window rematch attempts failed (`0/3`; `long_err_ag_rel = 7.39×10⁻⁴–1.27×10⁻³`, `long_err_e_vec = 1.69×10⁻³–1.04×10⁻²`), requiring an **Inconclusive** verdict for the original paired test; `45°/135°` (`2/2`, `Δw = 0.00036 rad/yr`) is retained separately as an off-separatrix control.
- **`S2-I2-2`**: Condition 3 in Stage 2's preregistration explicitly triggered because migrating `p=0` has no sustained 11:2 lock, confirming the contradiction with Stage 2 `report.zh.md#L180`.
- **Stage 2 Part 3B Invariant Audit**: Across the 24 Stage 2 4-phase runs, non-resonant controls exhibited **larger** `C_J` spreads (`0.0399–0.4740`) than `target_11to2` (`0.0351` at `e=0.175`, `0.2097` at `e=0.200`) yet stayed below `0.0008 rad/yr` in precession spread—foreshadowing our exact fixed-`C_J` proof in Task D.3.

---

## 2. Task B: `4.0 AU` Numerical Separation, High-Accuracy Convergence, and Independent Chaos Proof

Script: [run_taskB_numerical.py](src/run_taskB_numerical.py) | Data: [taskB_b1_offline_subsample.csv](data/taskB_b1_offline_subsample.csv), [taskB_b2_factorial.csv](data/taskB_b2_factorial.csv), [taskB_b3_p7_controls.csv](data/taskB_b3_p7_controls.csv), [taskB_b3_shadow_chaos.csv](data/taskB_b3_shadow_chaos.csv) | Raw archives: `data/timeseries/taskB_*.npz`.

### 2.1 Task B.1–B.2: Strict `2×2` Factorial Separation & Non-Intrusive Sampling Proof

Non-intrusive `sim.copy()` verification on `p=7 (1,500 seg)` confirmed **`max|Δp_x| = max|Δp_y| = max|Δe| = 0.000e+00`** between `501`-point and `2,001`-point output grids. Full `2×2` factorial results for `p ∈ {0, 7, 15}`:

| Phase `p` | Segments | Output Pts | Outcome (Raw / Sm) | `e_final_raw` | `e_final_vec_orig` (Unpadded Vector Sm) | `e_final_scalar_phys186` (Matched `186 yr` Scalar Mean) | `t_unlock` (yr) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0` | `1500` | `501` | `temporary` / `temporary` | `0.207161` | `0.152700` | `0.210534` | `21,200` |
| `0` | `1500` | `2001` | `temporary` / `temporary` | `0.207161` | `0.175557` | `0.206485` | `21,200` |
| `0` | `2000` | `501` | `temporary` / `temporary` | `0.179116` | `0.157897` | `0.189781` | `21,758` |
| `0` | `2000` | `2001` | `temporary` / `temporary` | `0.179116` | `0.185078` | `0.203847` | `21,235` |
| **`7`** | **`1500`** | `501` | **`temporary` / `temporary`** | `0.185363` | `0.195038` | `0.216463` | `21,711` |
| **`7`** | **`1500`** | `2001` | **`temporary` / `temporary`** | `0.185363` | `0.178697` | `0.199917` | `21,095` |
| **`7`** | **`2000`** | `501` | **`sustained` / `sustained`** | `0.237256` | `0.238735` | `0.239053` | — |
| **`7`** | **`2000`** | `2001` | **`sustained` / `sustained`** | `0.237256` | `0.247807` | `0.248529` | — |
| `15` | `1500` | `501` | `temporary` / `temporary` | `0.189992` | `0.095996` | `0.208166` | `21,339` |
| `15` | `1500` | `2001` | `temporary` / `temporary` | `0.189992` | `0.140858` | `0.211452` | `21,339` |
| `15` | `2000` | `501` | `temporary` / `temporary` | `0.190186` | `0.119720` | `0.194910` | `21,339` |
| `15` | `2000` | `2001` | `temporary` / `temporary` | `0.190186` | `0.147037` | `0.211199` | `21,304` |

Pure sampling causes **`0/6`** label flips (and offline subsampling of Stage 2 `2001`-pt files to `501` pts likewise causes `0/3` flips); only `1500 → 2000` flips `p=7`. Replacing unpadded circulating vector averaging (which artificially cancels `e` down to `0.096–0.153`) with a fixed `186 yr` scalar `mean(e)` reduces pure-sampling endpoint differences to `1.58%–7.64%`, while pure-segmentation differences remain `6.37%–10.44%`, confirming `S2-V1-2` verbatim falsification.

### 2.2 Task B.3: `p=7` High-Accuracy Controls & Fixed-Schedule Shadow-Orbit Chaos Proof

| Control Group | Phase `p` | Integrator & Step | Segments | Perturbation `δx₀` (AU) | Outcome | `e_final_raw` | `t_unlock` (yr) | `dr(10 kyr)` (AU) | `dr(18 kyr)` (AU) | `dr(21 kyr)` (AU) | `dr(end)` (AU) | `log₁₀(Amp)` |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| High-Acc 1 | `7` | `IAS15 (ε=1e-9)` | `1500` | `0` | **`temporary`** | `0.182592` | `21,386` | — | — | — | — | — |
| High-Acc 2 | `7` | `IAS15 (ε=1e-9)` | `2000` | `0` | **`temporary`** | `0.194298` | `21,432` | — | — | — | — | — |
| High-Acc 3 | `7` | `WHFast (dt/2)` | `1500` | `0` | **`temporary`** | `0.216708` | `21,665` | — | — | — | — | — |
| High-Acc 4 | `7` | `WHFast (dt/2)` | `2000` | `0` | **`temporary`** | `0.213458` | `21,107` | — | — | — | — | — |
| Shadow 1 | `7` | `WHFast (dt)` | `1500` | `+1×10⁻¹⁰` | `temporary` | **`0.224302`** | `21,432` | `9.6×10⁻⁵` | **`0.4203`** | `0.5597` | `0.5004` | **`9.70`** |
| Shadow 2 | `7` | `WHFast (dt)` | `1500` | `-1×10⁻¹⁰` | `temporary` | `0.197471` | `21,107` | `9.6×10⁻⁵` | **`0.5230`** | `0.4526` | `0.5105` | **`9.71`** |
| Shadow 3 | `0` | `WHFast (dt)` | `1500` | `+1×10⁻¹⁰` | `temporary` | `0.216689` | `21,897` | `2.0×10⁻⁶` | `0.0219` | **`0.5823`** | `0.3511` | **`9.55`** |
| Shadow 4 | `15` | `WHFast (dt)` | `1500` | `+1×10⁻¹⁰` | `temporary` | `0.163305` | `21,386` | `9.0×10⁻⁵` | `0.0442` | **`0.5883`** | `0.4366` | **`9.64`** |

![Task B 2×2 separation, high-accuracy controls, and shadow-orbit exponential divergence](figures/fig1_taskB_separation_and_chaos.png)

Figure 1 establishes two decisive facts: (1) all `4/4` higher-accuracy controls converge on `temporary_capture` for `p=7`, isolating the Stage 2 `sustained_capture` flip to coarse `WHFast (1.25×10⁻⁴, 2000 seg)`; and (2) under strictly identical `1,500`-kick integration, `10⁻¹⁰ AU` initial perturbations amplify by **`3.5×10⁹–5.1×10⁹×`** before `18–21 kyr`, proving strong physical chaos independently of kick-schedule differences.

---

## 3. Task C: Independent 64-Run Verification of the `4.0 AU M2` Single Spike

Script: [run_taskC_spike.py](src/run_taskC_spike.py) | Data: [taskC_spike_64runs.csv](data/taskC_spike_64runs.csv), [taskC_spike_summary.csv](data/taskC_spike_summary.csv), [taskC_vs_codex_peak.json](data/taskC_vs_codex_peak.json).

Replacing the `(a_b = 0.09693725 AU, e_free = 0.225)` knot (`0.823257 rad/yr`) across four rules (`64` independent ODE runs total):

| Rule (Neon / Codex) | Replaced `w` (rad/yr) | Sustained | Mean `e_max` | Mean `e_final` | `Δe_final` vs Baseline | Max Diff vs Codex `peak.csv` | Phases Entering `e > 0.225` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `baseline` / `original` | `0.823257` | **`16/16`** | `0.211364` | `0.203765` | `0.000000` | **`0.000e+00`** | `0/16` |
| `linear_e2` / `interp_e2`* | `0.805152` | **`16/16`** | `0.221992` | `0.215035` | `+0.011270` | **`0.000e+00`** | `2/16` |
| `flat_e020` / `flat_020` | `0.798414` | **`16/16`** | `0.237398` | `0.228262` | `+0.024497` | **`0.000e+00`** | `16/16` |
| `linear_ab` / `interp_b` | `0.796528` | **`16/16`** | `0.241035` | `0.231868` | `+0.028103` | **`0.000e+00`** | `16/16` |

*\*Note: `linear_e2` uses the `(a_b=0.09693725, e=0.25)` knot, whose matching residual is flagged (`res_ag = 5.89×10⁻³`, `res_e = 1.16×10⁻²`); kept strictly as a sensitivity check.*

All 64 runs match Codex `peak.csv` to **`0.000e+00`** and remain **`16/16` sustained** (Figure 2A). Neon formally withdraws the Stage 2 overstatement that this single spike alone maintained `M2` lock: removing the spike raises terminal `e` by `0.011–0.028`, whereas `M2`'s `16/16` false-lock error is a **structural failure** of single-angle secular modeling.

---

## 4. Task D: Inner-Angle Aliasing, `4.0 AU` Timing Comparison, and Exact Fixed-`C_J` Refutation

Scripts: [run_taskD_11to2.py](src/run_taskD_11to2.py), [run_taskD3_matched_cj.py](src/run_taskD3_matched_cj.py) | Data: [taskD_d1_raw_subsampling.csv](data/taskD_d1_raw_subsampling.csv), [taskD_d1_mean_angles.csv](data/taskD_d1_mean_angles.csv), [taskD_d2_timing_events.csv](data/taskD_d2_timing_events.csv), [taskD_d3_matched_cj_4phase.csv](data/taskD_d3_matched_cj_4phase.csv).

### 4.1 Task D.1: `4.3 AU p=0` Low-`e` Phase-Unwrapping Aliasing vs. Mean-Angle Convergence

Resampling `4.3 AU p=0` on `[2800, 3100] yr` at `dt = 0.002 yr` (`150,001` pts) reveals **`e_min = 1.449×10⁻⁵`** at `t = 2894.564 yr` (`600` points with `e < 0.002`; `3,907` with `e < 0.005`), violating Itoh's (1982) unwrapping criterion `|Δφ| < π`:

| Raw `dt` (yr) | Points | Raw `unwrap(ψ)` Net (cycles) | Frac `|Δψ| > 2 rad` | Nonsingular Gaussian Mean Angle (`σ = 0.1 / 0.2 / 0.4 yr`, `λ_p` & `φ_p`) |
| :---: | :---: | :---: | :---: | :--- |
| `0.040` | `7,501` | `-242.82` | `24.6%` | Converges across all `σ` to **`−37.283` cycles** on `[2802, 3098] yr` (`-37.2825 / -37.2833 / -37.2833`) |
| `0.020` | `15,001` | `+738.18` | `67.9%` | Min 50-yr span = **`5.54` cycles**; `1 yr`-step reversals = **`0`** |
| `0.010` | `30,001` | `+1210.18` | `33.3%` | Azimuthal `φ_p` and mean-longitude `λ_p` agree to `< 10⁻⁴` cycles |
| `0.005` | `75,001` | `+2405.18` | `32.7%` | Codex `zoom.csv` over same window: **`−37.237` cycles** |
| `0.002` | `150,001` | `-483.82` | `18.8%` | — |

![Task C 64-run spike check and Task D.1 low-e aliasing divergence](figures/fig2_taskC_spike_and_taskD1_aliasing.png)

Neon formally withdraws Stage 2's raw `-91.61` cycle count while upholding the no-libration physical conclusion via the converged **`−37.28` cycle** nonsingular mean angle (Figure 2B).

### 4.2 Task D.2: `4.0 AU` Inner- vs. Outer-Angle Timing Comparison

High-cadence (`dt = 0.01 yr`) trajectories on `[19,500, 23,500] yr` (`σ = 0.25 yr`; identical trends at `σ = 0.12 / 0.50 yr` and for both `λ_p / φ_p`):

| Trajectory | Continuous `t_ψ_turn` (`W=100 yr`, yr) | Continuous `t_θ_unlock` (`180°`, yr) | **Continuous Lag `t_θ − t_ψ` (yr)** | Codex 100-yr Bin `t_ψ_neg` (yr) | Codex 100-yr Bin `t_θ_drop` (yr) | **100-yr Bin Lag (yr)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `p=0 (1500)` | `22,520` | `21,195` | **`−1,325`** | `21,200` | `21,200` | **`0`** |
| `p=7 (1500)` | `21,110` | `21,087` | **`−23`** | `21,200` | `21,000` | **`−200`** |
| `p=15 (1500)` | `21,100` | `21,329` | **`+229`** | `21,100` | `21,300` | **`+200`** |
| `p=15 (2000)` | `20,870` | `21,304` | **`+434`** | `20,900` | `21,300` | **`+400`** |
| *Codex `windows.csv` `p=15`* | — | — | — | *`21,100`* | *`21,900`* | *`+800`* |

Because lags swing from **`−1,325 yr` to `+800 yr`** and even invert sign across chaotic realizations and definitions (Figure 3A), the `~800 yr` lag is not a trajectory-invariant physical constant.

### 4.3 Task D.3: Exact Matched-`C_J` (`max|ΔC_J| ≤ 4.55×10⁻¹³`) Control & Causality Boundary

Results of [run_taskD3_matched_cj.py](src/run_taskD3_matched_cj.py) locking `C_J` to machine precision across all 4 binary phases (`24` runs, Figure 3B):

| Target `e` | Radius Group (`a_b`) | Target `C_J` | Max `|ΔC_J|` | 2D Converged | `w_fft` Range (rad/yr) | Matched-`C_J` Spread `Δw_fft` (rad/yr) | Ratio vs. Non-Resonant | Min `ψ` Span (deg) |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.175` | `ref_outer_nonres` (`0.098400`) | `1540.434479` | `4.55×10⁻¹³` | `4/4` | `0.729088–0.729208` | `0.000120` | `1.0×` | `122,957°` |
| `0.175` | **`target_11to2` (`0.099606`)** | `1515.024627` | **`2.27×10⁻¹³`** | **`4/4`** | **`0.727112–0.748632`** | **`0.021520`** | **`179×`** | **`199.0°`** |
| `0.175` | `ref_inner_nonres` (`0.100800`) | `1490.710480` | `4.55×10⁻¹³` | `4/4` | `0.756321–0.756441` | `0.000120` | `1.0×` | `115,218°` |
| `0.200` | `ref_outer_nonres` (`0.098400`) | `1532.925618` | `4.55×10⁻¹³` | `4/4` | `0.735267–0.735506` | `0.000239` | `1.0×` | `117,445°` |
| `0.200` | **`target_11to2` (`0.099606`)** | `1507.637740` | **`4.55×10⁻¹³`** | **`4/4`** | **`0.711897–0.772790`** | **`0.060893`** | **`43×–254×`** | **`250.8°`** |
| `0.200` | `ref_inner_nonres` (`0.100800`) | `1483.416764` | `0.00` | `2/4`* | `0.760342–0.761758` | `0.001416` | `5.9×` | `110,024°` |

*\*Note: At `ref_inner_nonres (e=0.200)`, 2/4 phases converged cleanly (spread `9.1×10⁻⁵`, `1/669` of `target_11to2`) and 2/4 had residual `1.0–1.9×10⁻³`; even including all 4, the spread is `43×` smaller than `target_11to2`.*

![Task D.2 4.0 AU timing distribution and Task D.3 exact matched-CJ 4-phase splitting](figures/fig3_taskD2_timing_and_D3_matched_cj.png)

We draw a sharp causality boundary: **4.3 AU static-slice** 11:2 phase splitting is strongly supported on an exact fixed-`C_J` manifold, whereas direct 11:2 causality in **4.0 AU migration unlocking** remains **Open / Insufficient Evidence** because Cartesian 4-body gravity inseparably couples all harmonics and no `κ=1`-validated Fourier-filtered canonical control yet exists.

---

## 5. Failure Log, Budget Audit, and Remaining Open Issues

Full timings and failure resolutions are logged in [run_log_r5s3.json](data/run_log_r5s3.json):
1. **`run_taskC_spike.py` post-run column lookup (`IndexError`)**: All 64 ODEs ran and saved cleanly; the post-run comparator queried `'e_final'` while Codex's `peak.csv` used `'end'` (independently confirming we did not read Codex's scripts before coding). Resolution: left sealed `run_taskC_spike.py` untouched and saved exact comparison (`0.000e+00` max diff across all 64 rows) in `taskC_vs_codex_peak.json`.
2. **`run_taskD_11to2.py` (Part D.3) quadratic root sign**: `vy_from_cj` used the unbound `+` root (`n_b x + √Δ ~ 111 AU/yr`), causing `24/24` disruptions. Resolution: left sealed `run_taskD_11to2.py` untouched and ran standalone [run_taskD3_matched_cj.py](src/run_taskD3_matched_cj.py) with the physical circumbinary `−` root (`19.7 s`, `max|ΔC_J| ≤ 4.55×10⁻¹³`).

### Open Issues for Future Work
1. **Isolated `[11:2](2)` Harmonic Control for `4.0 AU` Migration Unlocking (`D-10`)**: Requires a canonical Fourier-filtered disturbing-potential model with tunable amplitude `κ ∈ [0, 1]` validated against full 4-body dynamics at `κ = 1`.
2. **`S2-I2-1b` Long-Window Rematch Near the `λ_b0 = 0°` Separatrix (`D-06`)**: Needs continuation along constant-`C_J` Poincaré sections rather than 2D mean-element Newton shooting alone.
3. **Full 16-Phase High-Accuracy & Chaos Diagnostics at `4.0 AU`**: Extending `IAS15` and MEGNO / finite-time Lyapunov diagnostics across all 16 phases (or finer phase grids) to replace trajectory-wise endpoint convergence with ensemble capture-fraction convergence.
