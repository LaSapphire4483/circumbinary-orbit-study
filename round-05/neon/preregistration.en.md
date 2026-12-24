# Round 05 Stage 1 | Independent Preregistration & Frozen Predictions (English, Neon Independent)

- **Version**: `v1.0-r5-neon-prereg`
- **Freeze Timestamp (Perth Time)**: 24 December 2026, 23:30 AWST (UTC+08:00)
- **Baseline Commit**: `fd36966cad590ff7a6de966f60f75e9f10ab57e0` (Round 04 archive)
- **Synchronized Chinese Edition**: [preregistration.zh.md](preregistration.zh.md)
- **Independence & Data-Peek Statement**: Written and frozen independently without accessing any Round 05 materials from the other researcher and prior to running any new Round 05 calculations. Round 04 archived results (`3.5 AU`, `4.3 AU`, `5.2 AU`) are explicitly labeled as **Replication Baselines** and never as blind predictions. Section 3 additionally seals quantitative predictions for one brand-new unseen validation point **`V1` ($a_{\mathrm{out}} = 4.0\,\mathrm{AU}$)** prior to execution.

---

## 1. Four Competing Explanations (Physical Modeling vs Numerical Methodology)

To diagnose why the Round 04 empirical 1D averaged ODE (`0/16` sustained, `14/16` temporary, `2/16` passage) disagrees with direct 4-body integration (`16/16` sustained) at `I2` ($4.3\,\mathrm{AU}$), we formulate four distinct competing hypotheses:

1. **H1 (Primary Physical/Modeling Hypothesis — Non-Separability of $\omega_{\mathrm{4b}}(a_b, e)$ & Moving Turnover During Binary Shrinkage)**:
   - Mechanism: Round 04's `empirical_w4b` forced a separable factorization $\omega_{\mathrm{emp}}(a_b, e) = \omega_{\mathrm{4b}}(a_{b,\mathrm{res}}, e)\cdot(a_b/a_{b,\mathrm{res}})^{\alpha_\omega}$, freezing the precession-turnover eccentricity at its initial $a_{b,\mathrm{res}}=0.0996\,\mathrm{AU}$ value ($e_{\mathrm{turn}}\approx 0.155$, peak upward excursion `+2.64%`), which cannot match a `-5.23%` sweep drop. In real 4-body evolution, binary shrinkage raises $a_p/a_b$ from `3.096` to `3.201` (moving away from the 5:1 binary MMR at $2.924\,a_b$ and increasing pericenter ratio $q/a_b$). Because non-secular negative precession weakens steeply with increasing $a_p/a_b$, the true 2D surface $\omega_{\mathrm{4b}}(a_b, e)$ is **non-separable**: $e_{\mathrm{turn}}(a_b)$ shifts upward faster than $e(t)$ grows, preserving $\partial\omega_{\mathrm{4b}}/\partial(e^2) > 0$ and the resonant fixed point all the way to $e_{\mathrm{final}} \approx 0.21$.
2. **H2 (1D Upper-$e$ Clamp / Sparse-Knot Interpolation Artifact)**:
   - Mechanism: Round 04 clamped `e2 <= 0.20^2` on an 11-knot grid. If unclamping and refining the fixed-$a_{b,\mathrm{res}}$ 1D curve alone restores sustained capture, H2 is supported and H1 is refuted.
3. **H3 (Guiding-Center Adiabatic Drift $R_g(t)$ & Finite-$a_p/a_{\mathrm{out}}$ Outer-Perturber Coupling)**:
   - Mechanism: As $a_b$ shrinks, adiabatic drift of the planet's mean guiding center $R_g(t)$ (or binary-planet energy exchange) and finite-$a_p/a_{\mathrm{out}}=0.072$ outer-perturber corrections to $A_{\mathrm{ev}}^{\mathrm{4b}}$ or $\omega_{\mathrm{circ}}^{\mathrm{4b}}$ alter effective detuning and the capture basin (potentially explaining why `p=2, 8` are `passage` in the 1D ODE yet `sustained_capture` in 4-body).
4. **H4 (Numerical Step / Cadence / Osculating-vs-Mean Classifier / Phase-Convention Artifact — Null Methodological Hypothesis)**:
   - Mechanism: Direct 4-body's `16/16` sustained capture is an artifact of `whfast_dt=1.25e-4`, `n_out=500`, osculating-vs-mean classifier bias, or a phase-convention discrepancy.

---

## 2. Minimal Discriminating Experiment & Pilot Protocol

Following `TASK-05.en.md` §3 strictly (no large unguided scans):

1. **Stage A (16-Phase Audit & 5-Trajectory Pilot Convergence)**:
   - Audit all 16 original phases, initial conditions, and event labels of `I2 (4.3 AU)`, `3.5 AU`, and `5.2 AU` (replication baseline).
   - Run the exact mandated **5 pilot trajectories**: `I2 (4.3 AU)` **1st, 8th, and 16th** phases sorted by `phase_idx` ascending (`phase_idx = 0, 7, 15`), plus `3.5 AU` `phase_idx = 0` and `5.2 AU` `phase_idx = 0`.
   - Test all 5 pilots across: (i) `r4_exact` replication; (ii) halved step (`whfast_dt/2`); (iii) 4× cadence (`n_out=2000`); (iv) independent adaptive `IAS15 (ε=1e-9)`; (v) unified classifier on both raw osculating and short-period-smoothed mean elements, checking phase convention $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ and actual guiding-center $R_g(t)$ and $n_{\mathrm{mean}}(t)$ evolution.
2. **Stage B (Minimal Discriminating Ablation: 1D vs Unclamped 1D vs 2D Non-Separable vs 2D + $R_g$ Drift)**:
   - Measure the true 2D perturber-off precession surface $\omega_{\mathrm{4b}}(a_b, e)$ at `I2 (4.3 AU)` (6 values of $a_b \in [0.0955, 0.1005]\,\mathrm{AU}$ × 13 eccentricities $e \in [0.005, 0.28]$) plus perturber-on spot checks at sweep endpoints, and corresponding 2D endpoint surfaces for the `3.5 AU` and `5.2 AU` controls.
   - Evaluate all 16 original phases of `I2` (and 16 phases of `3.5 AU` and `5.2 AU`) through the identical unified classifier across 5 progressive models:
     - `M0_emp1D_r4`: exact Round 04 factorized 1D empirical ODE replication;
     - `M1_emp1D_unclamped`: unclamped/refined fixed-$a_{b,\mathrm{res}}$ 1D curve (**tests H2**);
     - `M2_emp2D_nonsep`: true 2D non-separable $\omega_{\mathrm{4b}}(a_b, e)$ averaged ODE (**tests H1**);
     - `M3_emp2D_plus_Rg`: `M2` augmented with 4-body-measured $R_g(t)$ drift and effective resonant amplitude (**quantifies H3**);
     - `M4_4body_direct`: full 4-body direct integration baseline (**tests H4** via Stage A pilots).
3. **Stage C (Sealed New Validation Point `V1: a_out = 4.0 AU`)**:
   - Strictly after Stages A & B pass gates, generate 16 brand-new phases with `SEED_R5_VAL = 2026122455` at unseen intermediate point **`V1` ($a_{\mathrm{out}}=4.0\,\mathrm{AU},\ m_{\mathrm{out}}=0.03\,M_\odot,\ \mathcal{A}=6,\ \tilde{e}_0=0.50$, expected $a_p/a_{b,\mathrm{res}} \approx 3.00$)** and compare `M0_emp1D_r4`, `M2_emp2D_nonsep`, and `M4_4body_direct`.

---

## 3. Frozen Quantitative Predictions, Tolerances, and Falsifiers

All outcomes separately report **eccentricity growth** ($\Delta e = e_{\max}-e_0,\ \langle e_{\mathrm{final}}\rangle$), **ever captured**, **sustained capture**, **disruption**, and **indeterminate** (preserving all starts in denominators with upper/lower bounds).

| Prediction ID | Target Comparison | Frozen Quantitative Prediction & Tolerance | Explicit Falsifier |
| :--- | :--- | :--- | :--- |
| **P-R5-1 (Tests H4)** | 5 pilots (`I2 p=0,7,15`, `3.5 p=0`, `5.2 p=0`) across `dt/2`, `n_out=2000`, `IAS15`, smoothed classifier | All 3 `I2` pilots remain `sustained_capture` across all variants with same-window `e_final` agreement `< 3%`; `3.5 p=0` stays `passage`; `5.2 p=0` stays `sustained_capture` | If any `I2` pilot loses sustained capture or disrupts under `IAS15` or `dt/2`, H4 is supported; halt expansion and archive minimal failing case |
| **P-R5-2 (Tests H2)** | `I2 (4.3 AU)` `M1_emp1D_unclamped` vs `M0_emp1D_r4` (16 phases) | Unclamping/refining the fixed-$a_{b,\mathrm{res}}$ 1D curve alone still yields **`0/16` sustained capture** (`P_sust ≤ 0.125`, `≥ 12/16` temporary capture) | If `M1_emp1D_unclamped` alone raises `I2` sustained capture to `≥ 10/16` (`≥ 62.5%`), H1 is refuted in favor of H2 |
| **P-R5-3 (Tests H1)** | `I2 (4.3 AU)` `M2_emp2D_nonsep` vs `M4_4body_direct` (16 phases) | Using the true 2D non-separable $\omega_{\mathrm{4b}}(a_b, e)$ surface raises `I2` sustained capture from `0/16` to **`≥ 12/16` (`≥ 75%`)**, overlapping 4-body `16/16` 95% Wilson CI `[0.806, 1.000]` (`|ΔP_sust| ≤ 0.25`) with `⟨e_final⟩` within `0.211 ± 0.035`; controls stay `0/16` (`3.5 AU`) and `≥ 13/16` (`5.2 AU`) | If `M2_emp2D_nonsep` still yields `≤ 6/16` (`≤ 37.5%`) sustained capture at `I2`, H1 alone is falsified; escalate to H3 or non-averaged short-period locking |
| **P-R5-4 (Tests H3)** | Direct 4-body $R_g(t)$ drift & `p=2, 8` residual at `I2` | True guiding-center drift satisfies $|\Delta R_g / R_g| < 0.8\%$ (the `+0.5%` $\langle a_{\mathrm{osc}}\rangle$ rise is mainly coordinate/quadrupole shift); `M3_emp2D_plus_Rg` shifts capture counts by `≤ 3/16` relative to `M2` | If $|\Delta R_g / R_g| > 1.5\%$ and `M3` succeeds only after including $R_g(t)$ drift while `M2` fails, H3 is the primary cause |
| **P-R5-5 (Sealed New Point `V1: 4.0 AU`)** | Brand-new unseen point `V1` (`SEED_R5_VAL=2026122455`, 16 fresh phases) | At $a_{\mathrm{out}}=4.0\,\mathrm{AU}$ ($a_p/a_{b,\mathrm{res}}\approx 3.00$, just outside 5:1 MMR $2.924\,a_b$): (a) factorized 1D `M0` gives **`0/16` sustained capture** (`P_sust ≤ 0.0625`); (b) 2D non-separable `M2` and full 4-body `M4` have **overlapping 95% Wilson CIs (`|ΔP_sust| ≤ 0.25`)** and `|Δ⟨e_final⟩| ≤ 0.04` | If `M2` and `M4` diverge strongly at `V1` (`|ΔP_sust| > 0.35`, non-overlapping CIs, e.g. 4-body disruption or unlocking near 5:1 MMR), this directly establishes the inner validity limit of the 2D averaged model ($a_p/a_b \lesssim 3.0$) |

---

## 4. Error Sources, Compute Budget, and Stopping Rules

- **Error Sources**: (1) Binomial finite-sample uncertainty on $N=16$ phases (95% Wilson CIs & exact paired McNemar test); (2) FFT peak broadening and `mean_matched` residuals when $e > 0.22$ approaches the circumbinary instability edge; (3) synodic oscillations in osculating vs mean elements at $a_p/a_b \approx 3.0\text{–}3.2$ (controlled via dual raw/smoothed classification).
- **Compute Budget**: Free 4-core CPU budget capped at **18 minutes total wall time** (each command $\le 6$ min with incremental CSV checkpoints): Stage A (~5–6 min), Stage B (~5 min), Stage C (~4–5 min), plotting/reporting (~1 min).
- **Stopping Rules**: (1) Halt expansion immediately and save a minimal failing case if Stage A fails to replicate Round 04 or if `IAS15` refutes sustained capture at `I2`; (2) stop cleanly at 18 min and mark unexecuted modules *Unrun*; (3) do not launch broad parameter sweeps beyond the four designated $a_{\mathrm{out}}$ values (`3.5, 4.0, 4.3, 5.2 AU`).
