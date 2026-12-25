# Round 05 Stage 4 | When Do the 4.0 AU Orbits Diverge? Phase Decomposition, Variational FTLE, and Convergence Audit (English, Neon)

- **Researcher**: Neon (Independent Principal Investigator)
- **Timestamp (Perth)**: 2026-12-25 23:14 AWST (UTC+08:00)
- **Chinese Version**: [report.zh.md](report.zh.md)
- **Preregistration**: [preregistration.en.md](preregistration.en.md) (`v1.0-r5s4-neon-prereg`)
- **Literature Audit**: [literature.en.md](literature.en.md)
- **Baseline & Preanalysis Verification**: Stage 3 sealed commit `87e755e6bcd4424442a0dce040cc6d8b83556319` (`59/59 OK`); `round-05/stage-4/preanalysis/timing.py` replayed cleanly in an isolated temporary directory, matching `round-05/stage-4/preanalysis/timing.csv` byte-for-byte (exploratory post-hoc baseline only; not counted as a new prediction).
- **Pre-Experiment Seal Commit (Commit 1)**: `d51811673e2143da959d99985571df0400d5106e` (`seal_prereg.txt` SHA-256: `8bf22127b5538d2b8a62dbe6c4619cbd43808a39dee7d9e1771df15868f023a9`)
- **Compute Budget Execution**: Productive wall time **`22.28 min`** (`1,336.9 s`) / `24.0 min` cap (`21.0 min` stopping line; halted new batches per preregistered stopping rule and logged deferred items transparently).

---

## Executive Summary: Separate Rulings on Growth Evidence vs. Orbital Geometry Divergence

Answering `TASK-05-04.en.md`—*"As a 15 m initial difference grows, do the planets mainly drift apart along similar paths? Once that phase difference is removed, do orbital shape and orientation diverge rapidly and reproducibly?"*—we separate and report **tangent-space exponential growth (FTLE)** independently from **phase-removed orbital geometry divergence**:

1. **Ruling 1 | Finite-Time Chaos Growth Evidence (FTLE): Confirmed Two-Stage Finite-Time Chaos (`finite_time_chaos`)**
   - **Regular Kepler Controls** (`IAS15` and `WHFast dt` exact variational equations agree to 4 significant digits): local FTLE decays monotonically as analytic $\ln(t)/t$ (`7.28×10⁻⁵ yr⁻¹` on `[12k, 19k] yr`; `3.07×10⁻⁵ yr⁻¹` on `[19k, 23.2k] yr`), with flow-orthogonal tangent fraction `9.6×10⁻⁷` (`99.9999%` pure along-track shearing).
   - **4-Body `4.0 AU p=7` Two-Stage Chaos** (exact first-order variational equations `sim.add_variation()`, with `J_err = 0.0` at every contraction kick and `star_var = 0.0`):
     - **`[0, 12,000] yr`**: Quasi-regular libration (`−4×10⁻⁵` to `4×10⁻⁴ yr⁻¹`, comparable to Keplerian `ln(t)/t`);
     - **`[12,000, 19,000] yr` (Chaos ignites `~9,000 yr` BEFORE outer unlock)**: Reproducible jump across ALL integrators to **`1.09×10⁻³`–`2.25×10⁻³ yr⁻¹`** (**`15×–31×` Kepler**, $T_L \approx 444–921\,\mathrm{yr}$): `IAS15 ε=10⁻⁹` (`2.253×10⁻³`), `IAS15 ε=10⁻¹¹` (`1.675×10⁻³`), `IAS15 +10⁻¹⁰ AU` shadow (`1.998×10⁻³`), cancellation-free nonlinear finite-difference `fd_safe (δ₀=10⁻⁷, 10⁻⁸)` (`2.045×10⁻³`, matching variational `IAS15` to `9.2%`), `WHFast dt` (`2.038×10⁻³`), and `WHFast dt/2` (`1.086×10⁻³`);
     - **`[21,000, 23,245] yr` (Post-unlock chaotic sea)**: Second jump to **`1.43×10⁻²`–`3.12×10⁻² yr⁻¹`** (**`360×–800×` Kepler**, $T_L \approx 32–70\,\mathrm{yr}$);
     - **Scale/Interval/Direction Invariance (`A2`)**: `93 yr` vs `496 yr` interval spread **`2.6×10⁻⁹`–`1.4×10⁻⁸`**; scale/direction spread `< 2×10⁻⁴`.
   - **Resolution of Verbatim `A3` (`55%` Full-Mission Spread)**: Pre-unlock `[19k, 21k]` spread across integrators is `< 29%`; tightening `IAS15` `100×` to **`ε=10⁻¹¹`** gives **`3.306×10⁻³ yr⁻¹`** full-mission FTLE, matching `WHFast dt` (`3.423×10⁻³`, **`3.5%`**) and `WHFast dt/2` (`2.777×10⁻³`, **`17.4%`**). Conversely, perturbing the **identical `IAS15 ε=10⁻⁹`** run by `+10⁻¹⁰ AU` shifts its own full-mission FTLE from `4.794×10⁻³` to `2.927×10⁻³` (**`48.4%`** single-integrator realization spread). Thus `A3` spread reflects **physical chaotic realization variance** after unlocking (`t > 19 kyr`), not integrator-induced artificial chaos. Exploratory `WHFast dt` variational checks on `p=0, 15` reproduce the identical `~1.5–1.7×10⁻³ → ~7.3–11.4×10⁻³ yr⁻¹` two-stage transition.

2. **Ruling 2 | Phase-Removed Orbital Geometry Divergence: Phase-Amplified Macroscopic Separation Coupled With Exponential Geometric Divergence (`finite_time_chaos`, Sub-Class `2a`)**
   - **Why `Δr` Hits `0.1–0.5 AU` First (`15–19 kyr`)**: During `15–19 kyr` (2–6 kyr before unlock), macroscopic Cartesian separation (`0.05–0.57 AU`) **is indeed dominated by along-track mean-longitude phase drift** (`Δλ ≈ 0.2–2.5 rad`), while matched-azimuth orbit-shape difference (`Δr_geom(φ) ≈ 2×10⁻⁵–5×10⁻⁴ AU`) is `~10³×` smaller. This matches the exact unstable Lyapunov eigenvector: **`~94%` lies along the orbital flow and `5.3%–6.0%` lies strictly orthogonal (`55,000×` Kepler's `9.6×10⁻⁷`)**.
   - **Does Phase-Removed Geometry Diverge Rapidly and Reproducibly? Yes!** While regular Kepler controls stay locked at `Δe_vec = 3.32×10⁻¹⁰` and `Δr_geom(φ) = 2.14×10⁻¹⁰ AU` for all `23.2 kyr`, ALL 6 4-body Phase 7 pairs (3 integrators × `±10⁻¹⁰ AU`) show **`10⁶–10⁸×` exponential growth** in averaged guiding radius $|\Delta\bar{a}_g|$, 20-yr smoothed eccentricity vector $\|\Delta\bar{\mathbf{e}}\|$, and `CubicSpline` matched-azimuth profile $\Delta r_{\mathrm{geom}}(\phi)$ starting at `12–14 kyr`, reaching macroscopic divergence right before unlock (`20–21 kyr`: $\|\Delta\bar{\mathbf{e}}\|_{20\mathrm{yr}} = 8.0\times 10^{-4}\text{–}1.19\times 10^{-2}$, passing `0.005` strictly pre-unlock on `4/6` pairs and by `21,494 yr` on `6/6`; $\Delta r_{\mathrm{geom}}(\phi) = 3.6\times 10^{-4}\text{–}3.20\times 10^{-3}\,\mathrm{AU}$; $|\Delta\bar{\theta}| = 10^\circ\text{–}57^\circ$).

3. **Ruling 3 | Backfilled Missing Stage 3 D2 `p=7 IAS15 (1,500 seg)` Dense Two-Angle Series**
   - Confirmed absent in Stage 3 and backfilled at `dt = 0.01 yr` over `[19,000, 23,245.27] yr` ([s4_p7_ias15_d2_angles.npz](data/s4_p7_ias15_d2_angles.npz), [s4_p7_ias15_d2_timing.csv](data/s4_p7_ias15_d2_timing.csv)): `t_theta_unlock_180 = 21,348.3 yr`, `t_psi_turn = 21,340.0 yr` (`W=100 yr`, lag `+8.3 yr`) / `21,390.0 yr` (`W=50 yr`, lag `−41.7 yr`), Codex 100-yr bin lag **`−100 yr`**, confirming under `IAS15` that outer `θ` unlocks at or before inner `ψ` turns negative.

---

## 1. Batch 1: Phase 7 Unrenormalized Phase-vs-Geometry Decomposition & IAS15 D2 Backfill

Script: [run_s4_batch1_p7_unrenorm.py](src/run_s4_batch1_p7_unrenorm.py) | Data: [s4_p7_unrenorm_summary.csv](data/s4_p7_unrenorm_summary.csv), [s4_p7_burst_geometry.csv](data/s4_p7_burst_geometry.csv), [s4_p7_ias15_d2_timing.csv](data/s4_p7_ias15_d2_timing.csv) | Full-state archives: `data/timeseries/s4_p7_*.npz` (positions, velocities, binary & outer states, actual contraction times, and explicit units).

### 1.1 Phase 7 Unrenormalized Suite vs. Regular Kepler Controls

| Group | Pert (AU) | Earlier `t_unlock` (yr) | `t(\|Δλ\|≥0.1)` (yr) | `t(\|Δē\|≥0.005)` (yr) | Max Pre-Unlock `\|Δē\|` (`20 yr`) | Max Pre-Unlock `Δr_geom(φ)` (AU) | Max Pre-Unlock `\|Δā_g\|` (AU) | Kick Jump |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `4body_whfast_dt` | `+1e-10` | `21,091.2` | `15,000.9` | `21,494.1` | `3.25×10⁻³` | `8.57×10⁻⁴` | `4.80×10⁻⁴` | `0.0` |
| `4body_whfast_dt` | `-1e-10` | `21,091.2` | `15,000.9` | `20,998.2` | `7.86×10⁻³` | `1.64×10⁻³` | `8.14×10⁻⁴` | `0.0` |
| `4body_whfast_dt2` | `+1e-10` | `21,044.7` | `17,495.9` | `20,998.2` | `1.13×10⁻²` | `2.26×10⁻³` | `3.44×10⁻⁴` | `0.0` |
| `4body_whfast_dt2` | `-1e-10` | `21,091.2` | `16,504.1` | `20,998.2` | `5.81×10⁻³` | `1.21×10⁻³` | `2.86×10⁻³` | `0.0` |
| `4body_ias15` | `+1e-10` | `21,184.2` | `15,992.7` | `20,998.2` | **`1.19×10⁻²`** | **`3.20×10⁻³`** | `1.34×10⁻³` | `0.0` |
| `4body_ias15` | `-1e-10` | `21,122.2` | `15,496.8` | `21,494.1` | `7.95×10⁻⁴` | `3.58×10⁻⁴` | `2.04×10⁻⁴` | `0.0` |
| `kepler_ias15` | `±1e-10` | — | — (`max 8.4×10⁻⁴`) | — | **`3.32×10⁻¹⁰`** | **`2.14×10⁻¹⁰`** | `9.81×10⁻⁹` | `0.0` |
| `kepler_whfast_dt` | `±1e-10` | — | — (`max 8.4×10⁻⁴`) | — | **`3.33×10⁻¹⁰`** | **`2.14×10⁻¹⁰`** | `9.82×10⁻⁹` | `0.0` |

![Phase 7 phase drift vs phase-removed orbital geometry](figures/fig1_p7_phase_vs_geometry.png)

Figure 1 highlights the sharp separation between osculating short-period forced terms and physical-window (`5 yr / 20 yr`) averaged / matched-azimuth (`CubicSpline`, 180 azimuth bins) geometry: `5 yr` and `20 yr` averages track each other tightly and prove that phase-removed orbit shape and orientation grow `10⁶–10⁸×` above the Keplerian baseline starting at `12–14 kyr`.

---

## 2. Batch 2 & Batch 2B: Exact Variational Benettin FTLE, Convergence Resolution & Exploratory Cross-Phase Check

Scripts: [run_s4_batch2_p7_ftle_variational.py](src/run_s4_batch2_p7_ftle_variational.py), [run_s4_batch2b_convergence_audit.py](src/run_s4_batch2b_convergence_audit.py) | Data: [s4_p7_ftle_summary.csv](data/s4_p7_ftle_summary.csv), [s4_batch2b_conv_and_exploratory.csv](data/s4_batch2b_conv_and_exploratory.csv), [s4_batch2_meta.json](data/s4_batch2_meta.json).

| System & Configuration | Method | `mid [6k, 12k]` | `onset [12k, 19k]` | `unlock [19k, 23.2k]` | `full [0, 23.2k]` | `onset` / Kepler | Orthog. Frac `12k–19k` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Regular Kepler (`IAS15` & `WHFast dt`) | Exact Var | `1.15×10⁻⁴` | **`7.28×10⁻⁵`** | **`3.07×10⁻⁵`** | **`6.49×10⁻⁴`** | `1.0×` | `9.6×10⁻⁷` |
| `p=7 WHFast dt` (`1.25×10⁻⁴`) | Exact Var | `5.62×10⁻⁴` | `2.038×10⁻³` | `1.141×10⁻²` | **`3.423×10⁻³`** | `28.0×` | `5.79%` |
| `p=7 WHFast dt/2` (`6.25×10⁻⁵`) | Exact Var | `3.82×10⁻⁴` | `1.086×10⁻³` | `9.572×10⁻³` | **`2.777×10⁻³`** | `14.9×` | `5.98%` |
| `p=7 IAS15 (ε=10⁻⁹)` Ref | Exact Var | `2.13×10⁻⁴` | `2.253×10⁻³` | `1.858×10⁻²` | `4.794×10⁻³` | `31.0×` | `5.30%` |
| **`p=7 IAS15 (ε=10⁻¹¹)` (100× tighter)** | Exact Var | `2.49×10⁻⁴` | **`1.675×10⁻³`** | **`1.173×10⁻²`** | **`3.306×10⁻³`** | `23.0×` | `5.10%` |
| `p=7 IAS15 (ε=10⁻⁹)` `+10⁻¹⁰ AU` Shadow | Exact Var | `2.51×10⁻⁴` | `1.998×10⁻³` | `9.185×10⁻³` | **`2.927×10⁻³`** | `27.5×` | `5.27%` |
| `p=7 IAS15` FD-Safe (`10⁻⁷, 10⁻⁸`) | Nonlin FD | `2.40×10⁻⁴` | `2.045×10⁻³` | `9.218×10⁻³` | **`3.170×10⁻³`** | `28.1×` | `5.27%` |
| `p=0` `WHFast dt` (Exploratory) | Exact Var | `-8.77×10⁻⁶` | `1.685×10⁻³` | `1.137×10⁻²` | `3.244×10⁻³` | `23.2×` | `5.65%` |
| `p=15` `WHFast dt` (Exploratory) | Exact Var | `1.10×10⁻³` | `1.501×10⁻³` | `7.269×10⁻³` | `2.532×10⁻³` | `20.6×` | `5.84%` |

![Exact variational Benettin FTLE two-stage onset, convergence audit, and eigenvector geometry](figures/fig2_variational_ftle_and_convergence.png)

---

## 3. Complete Failure Log & IEEE 754 Cancellation Audit

Full logs are archived in [run_log_r5s4.json](data/run_log_r5s4.json) and [s4_fd_cancellation_audit.csv](data/s4_fd_cancellation_audit.csv); all Commit 1 sealed files remain untouched:
1. **Failure 1 (`run_s4_batch2_p7_ftle.py`, `N_active = -1` co-located `NaN`)**: Pure-velocity probe `e_vy` starts at `dx = dy = 0` relative to the reference planet; REBOUND's default `N_active = -1` evaluated `0.0/0.0 = NaN` between massless particles. Fixed via standalone [run_s4_batch2_p7_ftle_nactive.py](src/run_s4_batch2_p7_ftle_nactive.py) (`N_active = 3/1`, `testparticle_type = 0`).
2. **Failure 2 / Key Methodological Finding (IEEE 754 Subtraction Cancellation in Finite-Difference Benettin at `δ₀ ∈ {10⁻¹⁰, 10⁻¹²}`)**: The regular Kepler control exposed that subtracting `10⁻¹²` from `0.3 AU` retains only 4 mantissa digits; re-injected `~10⁻¹⁶` rounding error at every renormalization is sheared `~5,300×` per `93 yr`, creating **`2.0×10⁻³`–`6.3×10⁻² yr⁻¹` fake positive FTLE** on an integrable 2-body Kepler orbit (Figure 3B). Resolved cleanly using exact first-order REBOUND variational equations (`sim.add_variation()`, Rein & Tamayo 2016) cross-checked against cancellation-free nonlinear finite differences (`δ₀ ∈ {10⁻⁷, 10⁻⁸}`).

![Backfilled Phase 7 IAS15 D2 two-angle timing and IEEE 754 FD cancellation audit](figures/fig3_ias15_d2_and_fd_cancellation_audit.png)

---

## 4. Deferred / Unfinished Items

Following the preregistered stopping rule (`24.0 min` cap, `21.0 min` stopping line; `A3` convergence prioritized first), computation stopped cleanly at **`22.28 min`** after Batches 1 + 2 + 2B. **Deferred**: full `IAS15` unrenormalized burst-copy geometry and `IAS15` variational FTLE on Phases 0 and 15 (exploratory `WHFast dt` variational FTLE for Phases 0 and 15 is complete and archived in Batch 2B).

---

## 5. Stage 5 Design: Adjustable `11:2` Harmonic Causal Control & Reserved Unseen Systems

### 5.1 Adjustable `11:2` Harmonic Control Protocol (Resolving Stage 3 `D-10`)
- Expand the circular equal-mass binary potential in polar Fourier harmonics $\Phi_b(r, \phi - \lambda_b) = \Phi_0(r) + \sum_{m=2,4,\dots}\Phi_m(r)\cos[m(\phi - \lambda_b)]$ while preserving the full outer 4-body term and fixing the axisymmetric $m=0$ precession potential identically; apply tunable amplitude $\kappa_{11:2} \in \{1.0, 0.5, 0.25, 0.0\}$ to the resonant `[11:2](2)` term (or $m=2$ non-axisymmetric resonant harmonic).
- **Two-Stage Test**: (1) Validate $\kappa_{11:2} = 1.0$ against full 4-body `p=7` (`12 kyr` FTLE ignition at `1–2×10⁻³ yr⁻¹` and `~21 kyr` unlocking); (2) dial $\kappa_{11:2} \to 0$ to test whether `12–19 kyr` chaos vanishes and sustained capture returns (confirming necessity) or persists (falsifying direct `11:2` causality).

### 5.2 Reserved Unseen Systems for Out-of-Sample Prediction (Never Simulated in Rounds 1–5)
1. **Unseen U1 (`a_out = 3.70 AU, m_out = 0.03 M_sun, q = 1.0, A = 6.0, e0_norm = 0.5`)**: Stronger outer evection; predicts earlier chaos ignition (`t_onset < 10 kyr`), higher pre-unlock FTLE (`> 3×10⁻³ yr⁻¹`), and lower sustained capture fraction.
2. **Unseen U2 (`a_out = 4.60 AU, m_out = 0.03 M_sun, q = 1.0, A = 6.0, e0_norm = 0.5`)**: Wider `a_p/a_b` and weaker short-period binary coupling; predicts suppressed pre-unlock chaos (`γ_onset < 3×10⁻⁴ yr⁻¹`), regular matched-azimuth geometry, and predominantly sustained capture.
3. **Unseen U3 (`a_out = 4.00 AU, m_out = 0.03 M_sun, q = m_2/m_1 = 0.6, A = 6.0, e0_norm = 0.5`)**: Unequal-mass binary activating odd $m=1, 3$ harmonics; predicts earlier chaos onset than $q=1.0$ and enhanced `12–19 kyr` FTLE.
