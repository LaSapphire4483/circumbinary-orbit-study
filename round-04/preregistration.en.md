# Round 04 Preregistration Protocol (English)

- **Version**: `v1.0-r4-prereg` (committed and pushed separately prior to any new Round 04 computations)
- **Freeze Timestamp**: 24 December 2026, 21:18 AWST (Australia/Perth, UTC+08:00)
- **Baseline Commit**: `c11be88d1dd117934244fbd70e173a1381b2cb13` (on top of Round 03 archive `de6d6c89` and `TASK-04`)
- **Synchronized Chinese Edition**: [preregistration.zh.md](preregistration.zh.md)
- **Companion Pre-Experiment Documents**: [literature.en.md](literature.en.md) · [errata.en.md](errata.en.md) · [blind_review.en.md](blind_review.en.md) · [TASK-04.en.md](../TASK-04.en.md)
- **Data-Peek Disclosure**: Prior to freezing this protocol, Round 03 archived datasets (`round-03/data/b3_4body_statistics.csv`, `b3_4body_summary.csv`, `b1_holdout_eval.csv`, `a1_four_system_matched.csv`, `a2_combined_instability_scan.csv`, and `A1_S1_*` time series) were inspected strictly for reproduction and error-attribution design. All fresh confirmation phases, independent parameter points, and follow-up datasets use brand-new independent random seeds and will be generated strictly after this preregistration commit is pushed. Any later revision must retain `v1.0-r4-prereg` verbatim and specify data already seen.

---

## 0. Global Conventions, Seeds, and Compute Budget

- **Units**: $\mathrm{AU}$, Julian years ($\mathrm{yr}$), solar masses ($M_\odot$), $G = 4\pi^2\,\mathrm{AU}^3\,\mathrm{yr}^{-2}\,M_\odot^{-1}$, $M_\oplus = 3.0034896\times 10^{-6}\,M_\odot$, $M_J = 9.547919\times 10^{-4}\,M_\odot$.
- **Resonance-Angle Convention**: Primary evection angle $\theta \equiv 2(\varpi_p - \lambda_{\mathrm{out}}) \in [0^\circ, 360^\circ)$, nonsingular eccentricity vector $(X, Y) = (e_p\cos(\varpi_p-\lambda_{\mathrm{out}}), e_p\sin(\varpi_p-\lambda_{\mathrm{out}}))$.
- **Deterministic Random Seeds**:
  - Exact recovery of original 16 phases: Round 03 `SEED_R3 + 20000 = 20281224` with original `benchmarks` draw sequence (verified in read-only audit to match all 16 `theta0_deg` rows in `round-03/data/b3_4body_statistics.csv` to `0.000e+00`);
  - Fresh confirmation phases (16 phases): `SEED_R4_FRESH = 2026122404`;
  - Fast-phase sweep at fixed slow variables (8 fast phases/point): `SEED_R4_FAST = 2026122414`;
  - Independent parameter validation points (16 phases/point): `SEED_R4_IND = 2026122424`;
  - Follow-up damping & combined-instability runs: `SEED_R4_DAMP = 2026122434`, `SEED_R4_A2 = 2026122444`.
- **Compute Budget & Hard Stopping Rules**: Total 4-core wall-time cap is **40 minutes** (each command capped $\le 7$ min with incremental CSV checkpointing):
  1. Primary B3 pilot reproduction & numerical convergence suite (4 pilot trajectories + step/cadence/window/`IAS15` checks): **20% (~8 min)**;
  2. Primary B3 full 16-phase pairing (osculating + mean-matched + calibrated detuning + fast-phase sensitivity): **30% (~12 min)**;
  3. Primary B3 fresh 16-phase confirmation + higher-order precession / 4:1 & 5:1 MMR attribution + independent parameter points: **25% (~10 min)**;
  4. Follow-up 1 (damping limit independent derivation, linear stability, and fine numerical scan): **15% (~6 min)**;
  5. Follow-up 2 (Direction A frame unification, `S1` offset audit, and eligible-denominator screening—executed ONLY if items 1–4 finish within budget with $\ge 4$ min remaining): **10% (~4 min)**.
  - **Stopping Rules**: (a) If Phase P1 reproduction, positive control `B3_star_A10_e050`, or numerical convergence fails, halt expansion immediately and deliver a minimal failing case; (b) upon reaching the 40 min budget cap, stop cleanly, label unexecuted modules as *Unrun (budget cap)*, and report residual uncertainties.

---

## 1. Primary B3 Experiment: Phase-by-Phase Pairing & Causal Attribution

Target case: `B3_heavy_A6_e050` ($m_1=m_2=0.5\,M_\odot$ circular binary, $m_{\mathrm{out}}=0.03\,M_\odot$, $a_{\mathrm{out}}=3.5\,\mathrm{AU}$, $e_{\mathrm{out}}=0$, undamped, $\mathcal{A}=6$, $\tilde{e}_0=0.50 \implies e_0=0.025269$, $a_{p,\mathrm{res}}=0.283308\,\mathrm{AU}$). Positive control: `B3_star_A10_e050` ($m_{\mathrm{out}}=0.50\,M_\odot$, $a_{\mathrm{out}}=15.0\,\mathrm{AU}$, $\mathcal{A}=10$, $\tilde{e}_0=0.50$).

### 1.1 Four-Stage Execution Protocol

1. **Phase P1 (Exact Recovery, Pilot Reproduction, and Convergence Gates)**:
   - Export all 16 recovered four-angle tuples ($\theta_0, \lambda_{\mathrm{out},0}, \lambda_{b,0}, M_{p,0}$), resonance-angle convention, and initial barycentric Cartesian states for both `B3_heavy_A6_e050` and `B3_star_A10_e050` to `round-04/data/b3_recovered_initial_states.csv`.
   - Select 4 pilot trajectories: `B3_heavy_A6_e050` `phase_idx=0` (original `passage`), `phase_idx=1` (original `disruption` with `captured_before_disruption=True`), `phase_idx=3` (original `disruption` without prior capture), plus positive control `B3_star_A10_e050` `phase_idx=0` (original `sustained_capture`).
   - Run on all 4 pilots: (a) exact original workflow (`whfast_dt=5e-4`, `n_out=500`); (b) halved/quartered steps (`2.5e-4` and `1.25e-4`); (c) quadrupled cadence (`n_out=2000`) and doubled post-crossing window (`min_post_lib_cycles=24`, $\eta_{\mathrm{end}}=-16$); (d) independent high-precision adaptive `IAS15 (epsilon=1e-9)` integration (recording minimum binary-planet separation $r_{\min}$ and explicitly auditing `phase_idx=1`'s `captured_before_disruption` flag).
   - **Pass Gate**: Positive control stays `sustained_capture` across all variants with $e_{\mathrm{final}}$ agreement $< 2\%$; pilot labels agree across step halving and `IAS15` (up to any close-encounter disruption), otherwise halt and deliver minimal failing case.

2. **Phase P2 (Matched Slow Phase, Osculating vs Mean Elements, Detuning Audit, and Fast-Phase Check)**:
   - **Mean-Element Initialization (Lee & Peale 2006 / Bromley & Kenyon 2020)**: Around the circular equal-mass binary (perturber off), average short-period synodic oscillations over 50 binary orbits and iteratively adjust initial planet velocity to match target mean elements $(R_g = a_{p,\mathrm{res}}, e_{\mathrm{free}} = e_0, \varpi_{\mathrm{mean},0})$ (`mean_matched`), pairing directly against raw osculating Keplerian starts (`osculating_direct`). Measure actual perturber-off and perturber-on free precession, true 4-body resonance center $a_{b,\mathrm{res}}^{\mathrm{4b}}$, actual detuning $\delta(t)$, and drift rate $\dot{\delta}(t)$ to audit Round 03's `ab_hex_scale = 0.98531` and migration implementation.
   - **Fast-Phase Sensitivity**: Fixing slow variables $(\theta_0, e_{\mathrm{free},0})$ at 2 pilot phases (`phase_idx=0, 1`), vary 8 fast-phase pairs $(\lambda_{b,0}, M_{p,0})$ under both initializations and check whether initial states lie in the same resonance region.
   - **Single Unified Classifier**: Process both averaged and 4-body trajectories through one identical classifier, saving unwrapped $\theta_{\mathrm{unw}}$, $(X,Y)$, $a_p$, minimum separation $r_{\min}$, and event times. Report separately `ever_captured`, `sustained_capture`, `temporary_capture`, `disruption` (plus pre-disruption history), `passage`, and `indeterminate`, keeping all starts in the primary denominator with indeterminate upper/lower bounds and $120^\circ/150^\circ/160^\circ/170^\circ$ sensitivity.

3. **Phase P3 (Full 16-Phase Pairing + Fresh 16-Phase Confirmation)**:
   - Pair all 16 recovered `B3_heavy_A6_e050` phases across: (i) exact quadrupole averaged ODE (exact same 16 $\theta_0$); (ii) 4-body `osculating_direct` (original calibration); (iii) 4-body `mean_matched` + exact detuning calibration; (iv) positive control `B3_star_A10_e050` (exact same 16 $\theta_0$).
   - Confirm (i) vs (iii) on **16 fresh phases** (`SEED_R4_FRESH`). Report paired differences, 95% confidence intervals, exact McNemar test, and indeterminate bounds.

4. **Phase P4 (Physical Attribution & Independent Parameter Validation)**:
   - If initialization, calibration, or classification alone eliminates the gap ($|\Delta P| \le 0.15$ with overlapping 95% CIs), report that finding cleanly.
   - If a large paired discrepancy persists ($|\Delta P| > 0.25$), isolate three physical contributions in order:
     1. **Higher-Order Static Precession**: Augment the averaged ODE with exact static hexadecapole + dotriacontapole binary precession ($(a_b/a_p)^4, (a_b/a_p)^6$ with exact $(1-e^2)$ dependence) and test whether static higher-order precession explains the gap;
     2. **Short-Period Forcing & Nearby 4:1 ($2.52\,a_b$) / 5:1 ($2.92\,a_b$) Binary MMRs**: Track $\phi_{4:1} = 4\lambda_p - \lambda_b - 3\varpi_p$, $\phi_{5:1} = 5\lambda_p - \lambda_b - 4\varpi_p$, $a_p(t)$ jumps, and FFT power to identify which resonance crossing triggers eccentricity pumping or ejection;
     3. **Independent Parameter-Point Validation**: Test **2 independent parameter points** keeping $m_{\mathrm{out}}=0.03\,M_\odot, \mathcal{A}=6, \tilde{e}_0=0.50$ fixed while varying $a_{\mathrm{out}}$ (16 fresh phases each):
        - **Independent Point I1 (outside both 4:1 and 5:1 MMRs)**: $a_{\mathrm{out}}=5.2\,\mathrm{AU} \implies a_{p,\mathrm{res}} \approx 0.336\,\mathrm{AU}$ ($a_{p,\mathrm{res}}/a_b = 3.36$, sweep $a_p/a_b \in [2.95, 3.60]$ completely avoids 4:1 & 5:1 MMRs);
        - **Independent Point I2 (crosses 5:1 MMR only, avoids 4:1)**: $a_{\mathrm{out}}=4.3\,\mathrm{AU} \implies a_{p,\mathrm{res}} \approx 0.310\,\mathrm{AU}$ ($a_{p,\mathrm{res}}/a_b = 3.10$, sweep $a_p/a_b \in [2.70, 3.35]$ crosses 5:1 but avoids 4:1).

### 1.2 Falsifiable Predictions & Rejection Conditions

- **P-B3-1 (Attribution Split)**: `osculating_direct` introduces fast-phase-dependent synodic kicks into $e_{\mathrm{in}}$; `mean_matched` + exact detuning calibration removes initialization bias, yet if 4:1/5:1 binary MMR interference dominates at $a_{\mathrm{out}}=3.5\,\mathrm{AU}$, a persistent paired gap ($|\Delta P| > 0.30$) will remain. **Rejection**: If switching to `mean_matched` + exact calibration/classification alone raises 4-body sustained capture on `B3_heavy_A6_e050` to $\ge 50\%$ (overlapping ODE 95% CI), physical resonance disruption is refuted as the primary cause and the Round 03 discrepancy is attributed to initialization/calibration artifacts.
- **P-B3-2 (Independent-Point Validation)**: If 4:1/5:1 binary MMRs cause the gap, **I1** (avoiding both) will recover ODE-consistent sustained capture (overlapping 95% CI, 0 disruptions), while **I2** (crossing 5:1 only) will show intermediate behavior. **Rejection**: If **I1** still exhibits $<20\%$ capture or substantial disruption, a 4:1/5:1 MMR explanation is refuted.

---

## 2. Follow-Up 1: Independent Derivation & Linear Stability of the Damping Limit

- **Analytical Scope**:
  1. Independently derive dimensionless normalization, nontrivial fixed-point branches $e_\pm(\delta, \mathcal{D})$ ($\omega_{\mathrm{circ}}(e_\pm) = \pm\sqrt{A_{\mathrm{ev}}(e_\pm)^2 - \gamma^2}$), and trivial origin $(0,0)$ stability from $\dot{X} = -(\omega_{\mathrm{circ}}-A_{\mathrm{ev}})Y - \gamma X$, $\dot{Y} = (\omega_{\mathrm{circ}}+A_{\mathrm{ev}})X - \gamma Y$;
  2. Compute the $2\times 2$ Jacobian trace $\mathrm{Tr}(J) = -2\gamma < 0$ and determinant $\det(J)$ explicitly, proving whether the two nontrivial branches coalesce with stability exchange ($\det J = 0$, genuine saddle-node) at $\gamma = A_{\mathrm{ev}}(e) \iff \mathcal{D} = \frac{1}{2}\sqrt{1-e^2}$, and verifying absence of overstable Hopf bifurcations ($\mathrm{Tr}(J) < 0$ everywhere for $\gamma > 0$);
  3. Distinguish (i) finite-$e$ existence ceiling $\mathcal{D}_{\max}(e) = \frac{1}{2}\sqrt{1-e^2}$, (ii) near-circular limit $\mathcal{D}_{\mathrm{crit}} = 0.50$, and (iii) finite-sweep unlocking threshold $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$.
- **Numerical Scope**:
  - Fine scan across both sides of the threshold $\mathcal{D} \in \{0.25, 0.30, 0.35, 0.40, 0.44, 0.47, 0.49, 0.495, 0.505, 0.52, 0.55\}$ at $\mathcal{A} \in \{4, 15, 100\}$ (`in_res_only` & `continuous`);
  - Formalize phase-lock definition near $e\to 0$: enforce an amplitude floor $e_{\mathrm{floor}} = 10^{-3}$ below which angular libration is not counted as resonant lock (testing sensitivity across $e_{\mathrm{floor}} \in \{10^{-4}, 10^{-3}, 5\times 10^{-3}\}$).

---

## 3. Follow-Up 2: Combined Instability with Eligible Denominator Screening (Budget-Permitting)

Executed only if Primary B3 and Follow-Up 1 finish within budget with $\ge 4$ min remaining:
1. **Unified Reference Frame & `S1` Audit**: Align initialization and measurement strictly to the central host (single star or inner-binary barycenter) across all four systems `A/B/C/D`, eliminating Round 03's `0.02` vs `0.014508` discrepancy in `S1`.
2. **Eligible-Pair Screening**: Holding target ($a_p=1.0\,\mathrm{AU}, e_{p,0}=0.02, m_p=1\,M_\oplus$) and outer perturber ($m_{\mathrm{out}}=0.01\,M_\odot, a_{\mathrm{out}}=6.0\,\mathrm{AU}, i_{\mathrm{out}}=65^\circ, e_{\mathrm{out}}=0$, giving $E_A \approx 0.843$) fixed, scan interior companions ($a_c \in [0.15, 0.65]\,\mathrm{AU}$, $m_c \in [1, 15]\,M_J$) to locate eligible pairs satisfying BOTH **$E_B < 0.05$ AND $E_C < 0.05$**, counting the eligible denominator $N_{\mathrm{elig}}$.
3. **Testing `D` & Perturber-Off Controls**: Only on eligible pairs, test whether $E_D > 0.20$ (or disruption); every hit undergoes perturber-off `D_no_outer`, 4 independent phases, and minimum-separation close-encounter checks. Report $N_{\mathrm{elig}}$ and hits explicitly; if $N_{\mathrm{elig}} = 0$, conclude *untested*.
