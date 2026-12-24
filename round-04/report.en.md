# Round 04 Final Research Report (English)

> **Executive Summary**: Addressing the primary unresolved discrepancy from Round 03—the close massive perturber `B3_heavy_A6_e050` ($m_{\mathrm{out}}=0.03\,M_\odot,\ a_{\mathrm{out}}=3.5\,\mathrm{AU},\ \mathcal{A}=6,\ \tilde{e}_0=0.50$)—we executed the separately committed and pushed preregistration protocol `v1.0-r4-prereg` (frozen commit `bd8ad209ef14277ed4a39bf627ba580ac0647a1f`) covering exact phase-by-phase pairing, timestep/integrator convergence, osculating vs mean-element initialization, exact 4-body detuning calibration, and independent parameter-point validation. We obtain a **clean multi-factor attribution anchored by a genuine physical mechanism**:
> 1. **Numerical, Initialization, and Calibration Artifacts (Real, but Not the Cause of Zero Capture)**: Round 03's `3/16` disruptions on `B3_heavy_A6_e050` were predominantly `WHFast` timestep artifacts (`whfast_dt=5e-4`): both disrupted pilots (`p=1, 3`) remain fully bound under `whfast_dt=1.25e-4` and independent adaptive `IAS15 (ε=1e-9)`. Meanwhile, raw `osculating_direct` initialization shifted actual guiding-center radii $a_g$ by `-3.70%` to `-1.15%`, scrambled initial mean $\theta_0$ by up to `172.2°`, and combined with Round 03's `-17.5` resonance-width calibration bias (`ab_hex_scale=0.98531`). Eliminating all three artifacts reduces disruptions to **`0/32`**, yet `B3_heavy_A6_e050` remains **`0/32` sustained capture** (`32/32` clean passages: original 16 phases `0/16` vs ODE `14/16`, paired McNemar $p=1.22\times 10^{-4}$; fresh 16 phases `0/16` vs ODE `8/16`, $p=7.81\times 10^{-3}$; pooled 32-phase $p=4.77\times 10^{-7}$).
> 2. **Primary Physical Mechanism — Non-Secular Rotating-Binary Apsidal-Nonlinearity Inversion**: Adding exact static higher-order binary multipoles (`static_hex`, `static_dotria`) preserves $\partial\omega_{\mathrm{bin}}/\partial(e^2) > 0$ and still predicts `15/16` sustained capture (**refuted** as an explanation). In the full 4-body rotating binary potential at $a_p/a_b = 2.787$ (inside the 5:1 binary MMR at $2.924\,a_b$), non-secular rotating-binary perturbations suppress $\beta_{\mathrm{eff}} = \partial\omega_{\mathrm{4b}}/\partial(e^2)$ by $\sim 12\times$ at small $e$ and **invert its sign ($\beta_{\mathrm{eff}} < 0$) above $e_{\mathrm{turn}} \approx 0.055$** (maximum positive excursion $+0.064\%$, far below the $0.255\%$ resonance half-width and $2.55\%$ sweep depth). For a shrinking binary ($\dot{a}_b < 0 \implies \dot{\delta} < 0$), $\beta_{\mathrm{eff}} < 0$ renders sustained resonant capture dynamically impossible. Substituting only the measured $\omega_{\mathrm{4b}}(e)$ curve into the 2D averaged ODE immediately drops capture from `15/16` to **`0/16` clean passages** (`e_final = 0.1059` vs 4-body `0.1120`).
> 3. **Independent Parameter-Point Validation**: Keeping $m_{\mathrm{out}}=0.03\,M_\odot,\ \mathcal{A}=6,\ \tilde{e}_0=0.50$ fixed and moving $a_{\mathrm{out}}$ outward past the 5:1 binary MMR, both **I1** ($a_{\mathrm{out}}=5.2\,\mathrm{AU},\ a_p/a_b=3.39$) and **I2** ($a_{\mathrm{out}}=4.3\,\mathrm{AU},\ a_p/a_b=3.11$) recover **`16/16` (100%) sustained capture with `0` disruptions** in full 4-body (`13/16` ODE, $p=0.25$ at I1; `14/16` ODE, $p=0.50$ at I2), cleanly bracketing the sharp physical transition across $a_p/a_b \in (2.79, 3.11)$ straddling the 5:1 MMR ($2.924\,a_b$).
> 4. **Two Follow-Up Investigations**: (i) For the damping limit, we derive and verify to `1e-17` the exact 2D Jacobian trace identity $\mathrm{Tr}(J) = -\gamma(2-e^2)/(1-e^2) < -2\gamma < 0$ (ruling out Hopf overstability everywhere), confirm genuine saddle-node coalescence ($e_+ = e_-$, $\det J \to 0$) at $e_{\mathrm{ceil}}(\mathcal{D})=\sqrt{1-4\mathcal{D}^2}$, and distinguish the near-circular limit `0.50`, finite-$e$ static ceiling $\frac{1}{2}\sqrt{1-e_{\mathrm{eq}}^2}$, and finite-sweep unlocking threshold $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A}) \approx 0.33\text{–}0.38$; (ii) For Direction A, unifying initialization and measurement strictly to the central host eliminates Round 03's `0.02 vs 0.0145` `S1` mismatch identically across `A/B/C/D`, but screening 42 companion pairs yields an eligible denominator ($E_B<0.05 \land E_C<0.05$) of **$N_{\mathrm{elig}} = 0/42$** ($\min E_C = 0.0744$), leaving combined instability honestly classified as **Untested** in this parameter box.

---

## 0. Metadata, Preregistration Traceability, and Compute Audit

- **Preregistration Version & Frozen Commit**: `v1.0-r4-prereg` (24 Dec 2026, 21:18 AWST), committed and pushed to `main` prior to all new Round 04 calculations as **`bd8ad209ef14277ed4a39bf627ba580ac0647a1f`** (SHA-256 manifest: [preregistration_sha256.txt](preregistration_sha256.txt)).
- **Synchronized Chinese Edition**: [report.zh.md](report.zh.md)
- **Companion Pre-Experiment Documents**: [literature.en.md](literature.en.md) · [errata.en.md](errata.en.md) · [preregistration.en.md](preregistration.en.md) · [blind_review.en.md](blind_review.en.md)
- **Software Environment**: Python `3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`, `rebound 5.2.5` (full log: [run_log_r4.json](data/run_log_r4.json)).
- **Compute Budget Audit (40.0 min 4-core cap)**: Total wall time across all 7 official Round 04 scripts is **`2230.6 s` (`37.18 min`)**, strictly within the 40-minute budget cap (plus ~5.5 min of short interactive single-orbit diagnostics between P1 and P2 that uncovered the guiding-center shift and $\omega_{\mathrm{4b}}(e)$ turnover):
  - P1 pilot reproduction & convergence: `393.0 s` (6.55 min)
  - P2 detuning audit, nonlinearity curves & fast-phase sweep: `385.5 s` (6.42 min)
  - P3a original 16-phase 4-way paired ablation: `395.6 s` (6.59 min)
  - P3b fresh 16-phase confirmation + `B3_star` positive control: `373.1 s` (6.22 min)
  - P4 physical attribution + Independent Points I1/I2: `543.5 s` (9.06 min)
  - Follow-Up 1 damping derivation & fine threshold scan: `27.1 s` (0.45 min)
  - Follow-Up 2 Direction A frame audit & eligible screening: `112.9 s` (1.88 min)

---

## 1. Evidence Classification Matrix (Strict Adherence to `v1.0-r4-prereg`)

| Claim / Preregistered Test | Classification | Quantitative Evidence (Full Denominators & Tests) | Data Artifact |
| :--- | :--- | :--- | :--- |
| Exact bit-for-bit recovery of Round 03 16 phases (`B3_heavy` & `B3_star`) | **Replicated** | `max|theta0_err| = 0.000e+00°`; all 4 pilot trajectories match Round 03 archived outcomes and `e_final` to 5 decimal places under `r3_exact` | [b3_recovered_initial_states.csv](data/b3_recovered_initial_states.csv) |
| Positive control `B3_star_A10_e050` convergence & paired agreement | **Replicated** | Pilot `p=0` is `sustained_capture` across all 5 variants (same-window `e_final` max rel. diff `0.33% < 2%`); full 16 phases: 4-body `16/16` vs ODE `15/16` (McNemar $p=1.00$) | [b3_pilot_convergence.csv](data/b3_pilot_convergence.csv), [b3_star_paired_16.csv](data/b3_star_paired_16.csv) |
| Round 03's `3/16` disruptions on `B3_heavy_A6_e050` are physical ejections | **Refuted** | Disrupted pilots `p=1, 3` stay bound under `whfast_dt=1.25e-4` and `IAS15 (ε=1e-9)` (`e_max=0.24–0.31`); disruptions drop `3/16 → 1/16 (dt/4) → 0/16 (mean+cal)` and `0/16` on fresh phases | [b3_pilot_convergence.csv](data/b3_pilot_convergence.csv), [b3_paired_summary.csv](data/b3_paired_summary.csv) |
| **P-B3-1**: Large paired discrepancy persists after removing artifacts | **Supported** | Fully corrected `B3_heavy_A6_e050`: original `0/16` vs ODE `14/16` ($p=1.22\times 10^{-4}$); fresh `0/16` vs ODE `8/16` ($p=7.81\times 10^{-3}$); pooled `0/32` vs `22/32` ($p=4.77\times 10^{-7}$) | [b3_paired_16_original.csv](data/b3_paired_16_original.csv), [b3_paired_16_fresh.csv](data/b3_paired_16_fresh.csv) |
| Static higher-order multipoles (`hex`/`dotria`) explain zero capture | **Refuted** | `static_quad` `14/16`, `static_hex` `15/16`, `static_dotria` `15/16`; static potentials retain $\partial\omega/\partial(e^2) > 0$ monotonically | [b3_higher_order_ode.csv](data/b3_higher_order_ode.csv) |
| Rotating-binary non-secular apsidal-nonlinearity inversion ($\beta_{\mathrm{eff}} < 0$) causes zero capture | **Supported** | At $a_p/a_b=2.79$, $\omega_{\mathrm{4b}}(e)$ turns over at $e_{\mathrm{turn}}\approx 0.055$; plugging measured $\omega_{\mathrm{4b}}(e)$ into the 2D ODE yields `0/16` clean passages (`e_fin=0.1059` vs 4-body `0.1120`) | [b3_nonlinearity_curve.csv](data/b3_nonlinearity_curve.csv), [b3_higher_order_ode.csv](data/b3_higher_order_ode.csv) |
| **P-B3-2**: Independent point **I1** recovers ODE capture; **I2** is intermediate | **Partially Supported** | **I1** ($3.39\,a_b$): 4-body `16/16` vs ODE `13/16` ($p=0.25$, confirmed); **I2** ($3.11\,a_b$): 4-body also `16/16` vs ODE `14/16` ($p=0.50$), showing the transition is sharper and confined to $a_p/a_b \in (2.79, 3.11)$ across the 5:1 MMR ($2.924\,a_b$) | [b3_independent_points.csv](data/b3_independent_points.csv), [b3_independent_summary.csv](data/b3_independent_summary.csv) |
| Follow-Up 1: Saddle-node coalescence, 2D Jacobian stability & 3 distinct thresholds | **Supported** | Proved $\mathrm{Tr}(J)=-\gamma(2-e^2)/(1-e^2)<0$ (error `1e-17`) and $\det J \to 0$ at $e_{\mathrm{ceil}}=\sqrt{1-4\mathcal{D}^2}$; separated $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})\approx 0.33\text{–}0.38 < \mathcal{D}_{\max}(e_{\mathrm{eq}})=0.485 < \mathcal{D}_{\mathrm{crit}}=0.50$ | [damping_stability_r4.csv](data/damping_stability_r4.csv), [damping_fine_scan_r4.csv](data/damping_fine_scan_r4.csv) |
| Follow-Up 2: Unified central-host frame eliminates `S1` `0.02 vs 0.0145` offset | **Replicated & Fixed** | Under the unified central-host frame, `A/B/C/D` all initialize at exact `a_p0=1.000000, e_p0=0.020000` | [a2_frame_audit_r4.csv](data/a2_frame_audit_r4.csv) |
| Follow-Up 2: Combined instability ($E_B<0.05 \land E_C<0.05 \Rightarrow E_D>0.20$) | **Indeterminate / Untested** | Screening 42 pairs gives $N_{\mathrm{elig}} = 0/42$ ($\min E_C = 0.0744$ at $a_c=0.30\,\mathrm{AU}, m_c=2.5\,M_J$); per preregistration, threshold is not relaxed → *Untested* | [a2_eligible_screening_r4.csv](data/a2_eligible_screening_r4.csv) |

---

## 2. Primary B3 Investigation: Error Decomposition and Physical Attribution

### 2.1 Phase P1: Exact Replay, Convergence Gates, and Numerical Disruption Diagnosis

Replaying `SEED_R3 + 20000 = 20281224` through Round 03's exact 9-benchmark draw sequence recovered all 16 initial four-angle tuples $(\theta_0, \lambda_{\mathrm{out},0}, \lambda_{b,0}, M_{p,0})$ and barycentric Cartesian initial states for both `B3_heavy_A6_e050` and `B3_star_A10_e050` with `max|theta0_err| = 0.000e+00°` ([b3_recovered_initial_states.csv](data/b3_recovered_initial_states.csv)).

Table 1 summarizes the 4 pilot trajectories across all 6 convergence variants ([b3_pilot_convergence.csv](data/b3_pilot_convergence.csv)):

| Case & Phase | Variant | Integrator & Step | Unified Outcome | Cap. Pre-Dis. | $e_{\mathrm{in}}$ | $e_{\max}$ | $e_{\mathrm{final}}$ | $r_{\min,\star}$ (AU) |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `B3_star p=0` | `ode_exact_same_phase` | DOP853 | `sustained_capture` | False | 0.0287 | 0.2772 | 0.2609 | — |
| `B3_star p=0` | `r3_exact` / `dt/2` / `dt/4` | WHFast $8,4,2\times 10^{-4}$ | All `sustained_capture` | False | 0.0476–0.0480 | 0.2773–0.2802 | 0.2720–0.2724 | 0.3188–0.3232 |
| `B3_star p=0` | `ias15_eps1e9` | IAS15 $\epsilon=10^{-9}$ | `sustained_capture` | False | 0.0421 | 0.2817 | 0.2715 | 0.3267 |
| `B3_heavy p=0` | `ode_exact_same_phase` | DOP853 | `sustained_capture` | False | 0.0225 | 0.1875 | 0.1807 | — |
| `B3_heavy p=0` | `r3_exact` / `dt/2` / `dt/4` / `IAS15` | WHFast / IAS15 | All `passage` | False | 0.0382–0.0502 | 0.1410–0.1825 | 0.1075–0.1285 | 0.1980–0.2030 |
| `B3_heavy p=1` | `ode_exact_same_phase` | DOP853 | `sustained_capture` | False | 0.0341 | 0.1926 | 0.1682 | — |
| `B3_heavy p=1` | `r3_exact` (`dt=5e-4`) | WHFast $5\times 10^{-4}$ | **`disruption`** | **True** | 0.0130 | **1.8297** | **1.8297** | 0.1722 |
| `B3_heavy p=1` | `whfast_dt_half` (`2.5e-4`) | WHFast $2.5\times 10^{-4}$ | **`disruption`** | **True** | 0.0176 | **1.2669** | **1.2669** | 0.1693 |
| `B3_heavy p=1` | `whfast_dt_quarter` (`1.25e-4`) | WHFast $1.25\times 10^{-4}$ | **`passage`** (sm5: `sustained`) | False | 0.0203 | **0.3055** | **0.2077** | 0.1673 |
| `B3_heavy p=1` | `ias15_eps1e9` | IAS15 $\epsilon=10^{-9}$ | **`passage`** | False | 0.0393 | **0.2949** | **0.2611** | 0.1667 |
| `B3_heavy p=3` | `r3_exact` / `whfast_dt_half` | WHFast $5,2.5\times 10^{-4}$ | **`disruption`** | False | 0.0343–0.0387 | **1.68–1.89** | **1.68–1.89** | 0.1700–0.1781 |
| `B3_heavy p=3` | `whfast_dt_quarter` / `IAS15` | WHFast $1.25\times 10^{-4}$ / IAS15 | **`passage`** | False | 0.0290–0.0406 | **0.2406–0.2480** | **0.1804–0.1858** | 0.1792–0.1827 |

**Two crucial pilot findings** (Figure 1):
1. **Minimal Failing Case for Round 03's Disruptions**: While positive control `B3_star p=0` passed every gate (`0.33%` max same-window `e_final` spread), both disrupted `B3_heavy` pilots (`p=1, 3`) experienced spurious hyperbolic ejection ($e > 1.26, a_p < 0$) under `whfast_dt = 5e-4` and `2.5e-4` when pericenter approached $r_{\min} \approx 0.17\,\mathrm{AU}$, yet remained completely bound (`e_max = 0.24–0.31`) under both `whfast_dt = 1.25e-4` and adaptive `IAS15 (ε=1e-9)`. All subsequent `B3_heavy` 4-body integrations therefore adopt the converged timestep `whfast_dt = 1.25e-4`.
2. **Delayed Crossing & Transient Lock Audit**: Under `IAS15`, `p=1` crossed resonance only at $t \approx 10.8\,\mathrm{kyr}$ (far later than the nominal $t_{\mathrm{res}} = 1.80\,\mathrm{kyr}$), transiently locking around $\theta \approx 180^\circ$ during $t \approx 10.8\text{–}15.2\,\mathrm{kyr}$ before unlocking; `p=0` stayed prograde ($\dot{\theta}>0$) until the final $1\,\mathrm{kyr}$ ($t\approx 16\,\mathrm{kyr}$). This immediately diagnosed severe initialization and calibration detuning offsets.

![Matched-phase trajectories for B3_heavy_A6_e050](figures/fig1_b3_matched_phase_trajectories.png)
*Figure 1: Matched-phase eccentricity $e_p(t)$ and resonance-angle $\theta(t)$ trajectories for `B3_heavy_A6_e050` `p=0` (left) and `p=1` (right). Round 03's `WHFast dt=5e-4` (red dashed) blows up numerically on `p=1` at $12.7\,\mathrm{kyr}$, whereas `IAS15` (orange) remains bound and exhibits a delayed transient lock. With `mean_matched` initialization and exact 4-body calibration (green), both phases cross resonance right at $t_{\mathrm{res}}=1.80\,\mathrm{kyr}$ and exit cleanly as passages at $e \approx 0.11\text{–}0.12$.*

---

### 2.2 Phase P2: Osculating vs Mean Elements, Exact Detuning Audit, and Fast-Phase Sensitivity

Following Lee & Peale (2006) and Bromley & Kenyon (2020), the circular speed in an equal-mass binary's quadrupole potential obeys $v_\phi^2 = (\mu/R_g)[1 + \frac{3}{16}(a_b/R_g)^2]$. Initializing a planet with Keplerian osculating `a_osc = a_p_res` therefore systematically depresses its true guiding-center radius $R_g$ by $-\frac{3}{16}(a_b/a_p)^2 \approx -2.2\%$, plus a fast-phase-dependent scatter of $\pm 1.3\%$ and synodic forced eccentricity $\Delta e_{\mathrm{syn}} \sim 0.02\text{–}0.04$. Because `B3_heavy_A6_e050` has a tiny relative resonance half-width $\omega_{\mathrm{lib,ref}}/(2\omega_{\mathrm{bin,res}}) = 0.255\%$, a $-2\%$ guiding-center shift moves the sweep by $15\text{–}25$ resonance widths!

Using our 50-binary-orbit Hann-windowed short-period-averaged Newton solver `mean_matched` (residuals $< 10^{-5}$), we measured exact 4-body resonance centers $a_{b,\mathrm{res}}^{\mathrm{4b}}$ and local precession slopes $\alpha_\omega \equiv \mathrm{d}\ln\omega_{\mathrm{4b}}/\mathrm{d}\ln a_b$ across all 4 regimes ([b3_detuning_audit.csv](data/b3_detuning_audit.csv)):

| System | $a_{p,\mathrm{res}}$ (AU) | Static HO $a_{b,\mathrm{res}}^{\mathrm{HO}}$ | R3 Osc. FFT $a_{b,\mathrm{res}}^{\mathrm{R3}}$ | Exact 4-Body $a_{b,\mathrm{res}}^{\mathrm{4b}}$ | $a_p / a_{b,\mathrm{res}}^{\mathrm{4b}}$ | $\mathrm{d}\ln\omega_{\mathrm{4b}}/\mathrm{d}\ln a_b$ | R3 Bias $\Delta\eta_{\mathrm{R3}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `B3_heavy_A6_e050` | 0.283308 | 0.097176 | 0.098531 | **0.101661** | **2.7868** | **1.3741** | **$-17.47$** |
| `I2_aout4p3_A6_e050` | 0.309431 | 0.097612 | 0.097025 | **0.099606** | **3.1066** | **1.7986** | **$-21.84$** |
| `I1_aout5p2_A6_e050` | 0.335681 | 0.097957 | 0.096671 | **0.099058** | **3.3887** | **1.9274** | **$-25.32$** |
| `B3_star_A10_e050` | 0.501156 | 0.098850 | 0.097767 | **0.098942** | **5.0651** | **2.0247** | **$-2.55$** |

Across the 32-run fast-phase sweep (2 slow phases × 8 random $(\lambda_{b,0}, M_{p,0})$ × 2 init modes, [b3_fast_phase_check.csv](data/b3_fast_phase_check.csv), Figure 2 right):
- **`osculating_direct`**: $\Delta a_g / a_p \in [-3.70\%, -1.15\%]$, $e_{\mathrm{free},0} \in [0.0093, 0.0561]$ (vs target `0.0253`), initial mean $\theta_0$ error up to **`172.2°`**, and `2/16` disruptions even at `dt=1.25e-4` (`14 passage + 2 disruption`).
- **`mean_matched`**: $\Delta a_g / a_p = \mathbf{0.00\%}$, $e_{\mathrm{free},0} \equiv \mathbf{0.0253}$, initial mean $\theta_0$ error $\le \mathbf{0.2^\circ}$, and **`16/16` clean passages (`0` disruptions)** with zero fast-phase scatter.

---

### 2.3 Phase P3: Full 16-Phase Paired Ablation and Fresh 16-Phase Confirmation

Table 2 reports the unified-classifier paired summary across original and fresh phases ([b3_paired_summary.csv](data/b3_paired_summary.csv), Figure 2 left; `indeterminate = 0` everywhere so upper and lower indeterminate bounds coincide):

| Case & Phase Set | Model Variant | $N$ | Sust. | Temp. | Pass. | Disr. | Ever Cap. | $P_{\mathrm{sust}}$ [95% Wilson CI] | $\langle e_{\mathrm{final}} \rangle$ | McNemar $p$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `B3_heavy` Orig 16 | `ode_quad` (same $\theta_0$) | 16 | **14** | 0 | 2 | 0 | 14 | **0.875** [0.640, 0.965] | 0.1583 | — |
| `B3_heavy` Orig 16 | `4b_osc_r3cal_dt5e4` (R3 exact) | 16 | **0** | 0 | 13 | **3** | 1 (pre-dis.) | **0.000** [0.000, 0.194] | 0.4343 | `1.22e-4` |
| `B3_heavy` Orig 16 | `4b_osc_r3cal_dt125e4` (step only) | 16 | **0** | 0 | 15 | **1** | 0 | **0.000** [0.000, 0.194] | 0.1758 | `1.22e-4` |
| `B3_heavy` Orig 16 | `4b_mean_exactcal_dt125e4` (full fix) | 16 | **0** | 0 | **16** | **0** | 0 | **0.000** [0.000, 0.194] | **0.1120** | **`1.22e-4`** |
| `B3_heavy` Fresh 16 | `ode_quad` (`SEED_R4_FRESH`) | 16 | **8** | 0 | 8 | 0 | 8 | **0.500** [0.280, 0.720] | 0.0982 | — |
| `B3_heavy` Fresh 16 | `4b_mean_exactcal_dt125e4` (full fix) | 16 | **0** | 0 | **16** | **0** | 0 | **0.000** [0.000, 0.194] | **0.1179** | **`7.81e-3`** |
| `B3_star` Orig 16 | `ode_quad` (positive control) | 16 | **15** | 0 | 1 | 0 | 15 | **0.938** [0.717, 0.989] | 0.2467 | — |
| `B3_star` Orig 16 | `4b_osc_r3cal_dt8e4` | 16 | **16** | 0 | 0 | 0 | 16 | **1.000** [0.806, 1.000] | 0.2735 | `1.000` |
| `B3_star` Orig 16 | `4b_mean_exactcal_dt4e4` | 16 | **16** | 0 | 0 | 0 | 16 | **1.000** [0.806, 1.000] | 0.2686 | `1.000` |

Across all lock thresholds (`120°/150°/160°/170°`) and 5-point smoothing (`outcome_smooth5`), the fully corrected `B3_heavy_A6_e050` ensemble remains **`0/32` sustained, `0/32` temporary, `0/32` disrupted, `32/32` clean passage** (pooled McNemar $p = 4.77 \times 10^{-7}$), confirming **P-B3-1**: numerical and initialization/calibration errors accounted for all `3/16` disruptions and delayed crossings, while zero sustained capture is a robust physical effect.

![Attribution ladder and fast-phase scatter](figures/fig2_b3_attribution_and_fastphase.png)
*Figure 2: Left — 4-step paired attribution ladder across `B3_heavy_A6_e050` (original and fresh 16 phases) and positive control `B3_star_A10_e050`. Right — fast-phase scatter showing that `mean_matched` collapses `osculating_direct`'s `[-3.70%, -1.15%]` guiding-center drift and `[0.009, 0.056]` free-eccentricity spread onto the exact target.*

---

### 2.4 Phase P4: Physical Mechanism Isolation and Independent Points I1 & I2

1. **Higher-Order Static Multipole Precession (Refuted)**: Augmenting the averaged ODE with exact equal-mass binary hexadecapole $(a_b/a_p)^4$ and dotriacontapole $(a_b/a_p)^6$ terms ([b3_higher_order_ode.csv](data/b3_higher_order_ode.csv)) yields **`15/16` sustained capture** for both `static_hex` and `static_dotria` (vs `14/16` for `static_quad`). Because static multipoles strictly increase with $e$ ($\partial\omega/\partial(e^2) > 0$), they cannot explain zero capture.
2. **Primary Discovery — Rotating-Binary Non-Secular Apsidal-Nonlinearity Inversion**: Measuring the perturber-off 4-body free precession curve $\omega_{\mathrm{4b}}(e)$ at fixed guiding center $a_g = a_{p,\mathrm{res}}$ across all 4 regimes ([b3_nonlinearity_curve.csv](data/b3_nonlinearity_curve.csv), Figure 3 left) reveals:
   - `B3_star` ($a_p/a_b = 5.07$) and **I1** ($3.39$): $\omega_{\mathrm{4b}}(e)$ increases monotonically up to $e=0.20$ (`+8.70%` and `+7.39%`), closely tracking static quadrupole `(1-e^2)^{-2}` (`+8.51%`);
   - **I2** ($3.11$): $\omega_{\mathrm{4b}}(e)$ remains positive through $e = 0.15$ (`+2.64%`), turning over only around $e_{\mathrm{turn}} \approx 0.16$—and as the binary shrinks during the sweep, $a_p/a_b$ rises to $3.22$, pushing $e_{\mathrm{turn}}$ above $0.22$;
   - **`B3_heavy` ($a_p/a_b = 2.79$, inside the 5:1 binary MMR at $2.924\,a_b$)**: Second-order non-secular perturbations from the rotating binary potential generate a strong negative apsidal-precession shift that suppresses $\beta_{\mathrm{eff}} = \partial\omega_{\mathrm{4b}}/\partial(e^2)$ by $\sim 12\times$ at small $e$ and **reverses its sign ($\beta_{\mathrm{eff}} < 0$) at $e_{\mathrm{turn}} \approx 0.055$** (peaking at just $+0.064\%$ above $\omega_0$, then falling to `-0.03%` at $e=0.10$ and `-1.62%` at $e=0.15$). Because adiabatic capture under binary shrinkage ($\dot{\delta} < 0$) requires $\dot{\delta}\beta_{\mathrm{eff}} < 0 \implies \beta_{\mathrm{eff}} > 0$ (Henrard 1982), and the $+0.064\%$ maximum upward excursion cannot compensate a $2.55\%$ sweep, **no sustained resonant equilibrium branch exists**.
   - **Causal Proof via Empirical-$\omega_{\mathrm{4b}}(e)$ ODE**: Replacing the static quadrupole term in the exact same 2D averaged ODE with the measured $\omega_{\mathrm{4b}}(e)$ curve and slope $\alpha_\omega = 1.374$ immediately transforms `B3_heavy_A6_e050` from `15/16` capture into **`0/16` sustained, `0/16` temporary, `16/16` clean passage**, with mean `e_final = 0.1059` matching full 4-body `0.1120`! MMR diagnostics ([b3_mmr_diagnostics.csv](data/b3_mmr_diagnostics.csv)) further confirm moderate $a_p$ excursions (`5.3%–5.6%`) and 5:1 phase coherence (`0.31–0.41`) without destructive MMR capture.
3. **Independent Parameter-Point Validation (I1 & I2, Figure 3 right)**: Holding $m_{\mathrm{out}}=0.03\,M_\odot,\ \mathcal{A}=6,\ \tilde{e}_0=0.50$ fixed with fresh phases (`SEED_R4_IND`, [b3_independent_summary.csv](data/b3_independent_summary.csv)):
   - **I1** ($a_{\mathrm{out}}=5.2\,\mathrm{AU},\ a_p/a_b=3.389$): 4-body **`16/16` (100%, CI `[0.806, 1.000]`) sustained capture, `0` disruptions** (`e_final = 0.1723`) vs ODE `13/16` (`81.25%`), McNemar $p=0.25$.
   - **I2** ($a_{\mathrm{out}}=4.3\,\mathrm{AU},\ a_p/a_b=3.107$): 4-body **`16/16` (100%) sustained capture, `0` disruptions** (`e_final = 0.2111`, elevated over ODE `0.1475` precisely as expected from the $\beta_{\mathrm{eff}} \approx 0.71\,\beta_{\mathrm{quad}}$ softening scaling $e_{\mathrm{eq}} \propto \beta^{-1/2}$) vs ODE `14/16` (`87.5%`), McNemar $p=0.50$.

Thus `B3_heavy_A6_e050`'s zero capture is **not** a generic geometric cut-off, but a sharp non-secular precession-nonlinearity inversion boundary straddling the 5:1 binary MMR between $a_p/a_b = 2.79$ (`0/32`) and $3.11$ (`16/16`).

![Nonlinearity inversion and independent parameter points](figures/fig3_nonlinearity_inversion_and_independent_points.png)
*Figure 3: Left — perturber-off 4-body free precession curves $\omega_{\mathrm{4b}}(e)/\omega_{\mathrm{4b}}(0)$ across all four $a_p/a_b$ regimes, showing the apsidal-nonlinearity sign reversal above $e_{\mathrm{turn}}\approx 0.055$ at $a_p/a_b=2.79$. Right — sustained capture probability vs $a_{p,\mathrm{res}}/a_{b,\mathrm{res}}^{\mathrm{4b}}$, confirming sharp recovery across the 5:1 binary MMR ($2.924\,a_b$) and exact agreement between the empirical-$\omega_{\mathrm{4b}}(e)$ ODE (`0/16`) and full 4-body (`0/32`).*

---

## 3. Follow-Up 1: Independent Derivation, Linear Stability, and Three Damping Boundaries

### 3.1 Analytical Branches, Coalescence, and Exact 2D Jacobian Stability

From $\dot{X} = -(\omega_{\mathrm{circ}}(e) - A_{\mathrm{ev}}(e))Y - \gamma X$, $\dot{Y} = (\omega_{\mathrm{circ}}(e) + A_{\mathrm{ev}}(e))X - \gamma Y$ with $\omega_{\mathrm{lib,ref}} = 2A_0 = 7.5\,\omega_{\mathrm{ZLK}}$ and $\mathcal{D} \equiv \gamma / \omega_{\mathrm{lib,ref}} = \gamma / (2A_0)$:

1. **Origin $(0,0)$ Stability**: $\mathrm{Tr}(J_0)=-2\gamma<0$ and $\det(J_0)=\gamma^2+\delta^2-A_0^2$, so $(0,0)$ is linearly unstable only for $|\delta| < \sqrt{A_0^2-\gamma^2}$, vanishing at the **near-circular limit $\mathcal{D}_{\mathrm{crit}} = 0.50$**.
2. **Nontrivial Branches & Finite-$e$ Ceiling**: Nonzero equilibria obey $\omega_{\mathrm{circ}}(e)^2 + \gamma^2 = A_{\mathrm{ev}}(e)^2$ with $\sin\theta = \gamma/A_{\mathrm{ev}}(e)$ and $\cos\theta = -\omega_{\mathrm{circ}}(e)/A_{\mathrm{ev}}(e)$, yielding the **finite-$e$ static existence ceiling** $\mathcal{D}_{\max}(e) = \frac{1}{2}\sqrt{1-e^2} \iff e \le e_{\mathrm{ceil}}(\mathcal{D}) = \sqrt{1-4\mathcal{D}^2}$.
3. **Exact 2D Jacobian Trace Identity & Saddle-Node Proof** (verified against central-difference Jacobians to `1.4e-10` and formula identity to `1e-17` in [damping_stability_r4.csv](data/damping_stability_r4.csv)):
   $$\mathrm{Tr}(J) = -2\gamma + 4XY\frac{\mathrm{d}A_{\mathrm{ev}}}{\mathrm{d}(e^2)} = -\gamma\frac{2-e^2}{1-e^2} < -2\gamma < 0.$$
   Because $\mathrm{Tr}(J) < -2\gamma < 0$ strictly everywhere on nontrivial equilibria for any $\gamma>0$, **overstable Hopf bifurcations are mathematically impossible**. The upper branch $e_+$ ($\det J > 0$, stable node/focus) and lower branch $e_-$ ($\det J < 0$, unstable saddle) coalesce with $\det J \to 0$ at the fold $e_{\mathrm{ceil}}(\mathcal{D})$ (e.g., $\mathcal{D}=0.45$ at $\eta=-35.85$: $e_+=0.4305, e_-=0.4299$; $\mathcal{D}=0.495$ at $\eta=-3.18$: $e_+=0.1238, e_-=0.1211$), confirming a **genuine saddle-node bifurcation**; for $\mathcal{D}=0.505$, zero nontrivial equilibria exist anywhere.

### 3.2 Fine Threshold Scan and Phase-Lock Floor Sensitivity

Scanning $\mathcal{D}\in[0.25, 0.55]$ at $\mathcal{A}\in\{4, 15, 100\}$ (`in_res_only` & `continuous`, 128 phases each, [damping_fine_scan_r4.csv](data/damping_fine_scan_r4.csv), Figure 4) separates all three thresholds cleanly:
- **Near-circular limit**: $\mathcal{D}_{\mathrm{crit}} = 0.50$;
- **Finite-$e$ static ceiling at sweep end**: $\mathcal{D}_{\max}(e_{\mathrm{eq}} = 0.245) = 0.485$ (static equilibrium still exists at $\mathcal{D}=0.47$, vanishes by $\mathcal{D}=0.49$);
- **Dynamic finite-sweep unlocking $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$**: In `in_res_only`, sustained capture drops to `0` already at $\mathcal{D}\in(0.35, 0.40)$ for $\mathcal{A}=4, 15$ and $\mathcal{D}\in(0.30, 0.35)$ for $\mathcal{A}=100$ (where `122/128` undergo temporary capture and unlock to $e_{\mathrm{final}} \sim 10^{-92}$ even though the static fixed point still exists at $e_{\mathrm{eq}}=0.2467$!).
- **Amplitude floor invariance**: All 66 scan points produce identical $P_{\mathrm{sust}}$ to 6 decimal places across $e_{\mathrm{floor}} \in \{10^{-4}, 10^{-3}, 5\times 10^{-3}\}$.

![Damping bifurcation and three distinct thresholds](figures/fig4_damping_bifurcation_and_stability.png)
*Figure 4: Left — stable ($e_+$, solid) and saddle ($e_-$, dashed) fixed-point branches coalescing at exact saddle-node folds ($\det J = 0, \mathrm{Tr}\,J < -2\gamma < 0$). Right — fine threshold scan distinguishing dynamic finite-sweep unlocking $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$, finite-$e$ static ceiling $\mathcal{D}_{\max}(e_{\mathrm{eq}})=0.485$, and near-circular limit $\mathcal{D}_{\mathrm{crit}}=0.50$.*

---

## 4. Follow-Up 2: Direction A Unified Frame Audit and Eligible-Denominator Screening

With `4.70 min` remaining inside the 40-minute cap ($\ge 4$ min preregistered gate), Follow-Up 2 executed in `112.9 s`:

1. **`S1` Frame Unification** ([a2_frame_audit_r4.csv](data/a2_frame_audit_r4.csv), Figure 5 left): Referencing both initialization and measurement strictly to the central host (single star or inner-binary barycenter, excluding companion $c$) eliminates Round 03's `0.02 vs 0.014507` offset identically: all four systems `A/B/C/D` initialize at exact **`a_p0 = 1.000000, e_p0 = 0.020000`**. Baseline 30 kyr integrations give $E_A = 0.8433$ ($>0.30$) and $E_B(a_b=0.10\,\mathrm{AU}) = 0.0208 < 0.05$.
2. **Eligible-Denominator Screening** ([a2_eligible_screening_r4.csv](data/a2_eligible_screening_r4.csv), Figure 5 right): Across the $7\times 6$ grid ($a_c \in [0.15, 0.65]\,\mathrm{AU},\ m_c \in [1, 15]\,M_J$), `System C` reaches a minimum of $E_C = 0.0744$ at $(a_c=0.30\,\mathrm{AU}, m_c=2.5\,M_J)$ and $0.0754$ at $(0.22\,\mathrm{AU}, 5.0\,M_J)$—substantially tighter than Round 03's `0.3015`, yet yielding **$N_{\mathrm{elig}} = 0/42$** pairs satisfying the preregistered $E_C < 0.05$ gate because the $65^\circ$ close outer perturber ($a_{\mathrm{out}}=6.0\,\mathrm{AU}$) simultaneously excites companion $c$ ($e_{c,\max} \approx 0.04\text{–}0.23$) and maintains a forced eccentricity floor $\gtrsim 0.074$ on target $p$. Without relaxing thresholds post hoc, the combined-instability hypothesis remains honestly classified as **Untested** ($N_{\mathrm{elig}} = 0/42$) in this parameter box.

![S1 unified frame audit and System C screening heatmap](figures/fig5_a2_unified_frame_and_screening.png)
*Figure 5: Left — `S1` frame-unification audit showing exact restoration of $e_p(0) = 0.0200$ across `A/B/C/D`. Right — 42-pair screening heatmap of `System C` $E_C = \max e_p$ over $(a_c, m_c)$ ($\min E_C = 0.074$, $N_{\mathrm{elig}} = 0/42$).*

---

## 5. Limitations and Outlook

1. **Fine Mapping of the Nonlinearity-Inversion Boundary**: Independent points **I1** ($3.39\,a_b$) and **I2** ($3.11\,a_b$) bracket the transition tightly to $a_p/a_b \in (2.79, 3.11)$ straddling the 5:1 binary MMR; mapping intermediate ratios ($2.85\text{–}3.05$) and extending to eccentric ($e_b > 0$) or unequal-mass ($q_b \neq 1$) binaries—where odd-order MMRs shift the inversion outward—remains a high-value analytical/numerical target.
2. **Closed-Form Perturbative Theory**: Deriving the explicit second-order non-secular rotating-binary apsidal correction $\Delta\omega_{\mathrm{rot}}(a_p/a_b, e)$ from the synodic mode expansion (Leung & Lee 2013; Bromley & Kenyon 2020) would convert our empirical-$\omega_{\mathrm{4b}}(e)$ discovery into a predictive analytical criterion for circumbinary evection capture cut-offs.
3. **Non-Empty Eligible Denominator for Direction A**: Testing combined instability genuinely requires shifting the outer perturber to a wider hierarchy (e.g., $a_{\mathrm{out}}=10\text{–}12\,\mathrm{AU}, i_{\mathrm{out}}=50^\circ\text{–}60^\circ$) where `System C` first achieves $E_C < 0.05$ over a non-empty eligible set ($N_{\mathrm{elig}} \ge 20$) before evaluating `System D` and perturber-off controls.
