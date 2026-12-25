# Round 05 Stage 4 | Primary Literature Audit on Finite-Time Chaos, Phase Dephasing, and Orbital Geometry Divergence (English, Neon)

- **Audit Timestamp (Perth)**: 2026-12-25 22:22 AWST (UTC+08:00)
- **Chinese Version**: [literature.zh.md](literature.zh.md)
- **Task Brief**: [TASK-05-04.en.md](../../../TASK-05-04.en.md)
- **Baseline**: Stage 3 sealed commit `87e755e6bcd4424442a0dce040cc6d8b83556319`; shared exploratory preanalysis `23f5cfbad11bfa3be78a0d266843d250e0e03855`

---

## 1. Scope of Literature Review

Stage 4 addresses three foundational methodological and dynamical questions:
1. **Separating regular Keplerian phase shearing from genuine finite-time exponential chaos**: Neither a large terminal Cartesian distance ratio ($|\Delta \mathbf{r}|/|\Delta \mathbf{r}_0| \sim 10^{9.7}$) nor a single positive finite-time growth rate suffices to prove strong chaos.
2. **Unbiased finite-time Lyapunov exponent (FTLE) estimation under discrete contraction kicks**: Accounting rigorously for identical external forcing and the exact linearized action of every contraction map on massless test-particle perturbations.
3. **Removing orbital phase lag to test geometric divergence**: Distinguishing osculating from averaged orbital elements, using nonsingular eccentricity vectors near circularity, and comparing orbit shape and orientation at matched orbital azimuth.

---

## 2. Primary Literature Matrix

| ID | Primary Reference | Core Result / Method | Direct Design Constraint for Stage 4 |
| :--- | :--- | :--- | :--- |
| **L1** | **Benettin, Galgani, Giorgilli & Strelcyn (1980)**, *Meccanica*, 15, 9–20 & 21–30 (*Lyapunov Characteristic Exponents for smooth dynamical systems and for Hamiltonian systems, Parts 1 & 2*) | Standard periodic-renormalization method: propagate neighboring orbits or tangent vectors alongside the reference, renormalize dimensionless phase-space deviations back to $\delta_0$ every $\Delta T$, and accumulate $\gamma(t) = t^{-1}\sum_k \ln(\|\mathbf{w}_k\|/\delta_0)$ without finite-domain saturation. | We run massless Benettin shadows inside the **same externally driven simulation**, specifying explicit $(L_0, V_0)$ scales, testing two $\delta_0$ ($10^{-10}, 10^{-12}$), two intervals ($\approx 93, 496\,\mathrm{yr}$), and three directions, while keeping separate unrenormalized shadows for unlock timing. |
| **L2** | **Skokos (2010)**, *Lecture Notes in Physics*, 790, 63–135 (*The Lyapunov Characteristic Exponents and Their Computation*, arXiv:0811.0882) | Demonstrates that finite-time Lyapunov estimates on regular integrable orbits decay as $\gamma_{\mathrm{reg}}(t) \propto \ln(t)/t \to 0$ yet remain strictly positive over finite windows; requires direct comparison with regular controls plus step/integrator/scale invariance checks. | Directly anchors our 4-way classification matrix (`phase_drift_only`, `finite_time_chaos`, `method_sensitive`, `indeterminate`) benchmarked against a matched-scale regular Kepler control. |
| **L3** | **Cincotta & Simó (2000)**, *A&AS*, 147, 205–228; **Cincotta, Giordano & Simó (2003)**, *Physica D*, 182, 151–178 (*MEGNO*) | Mean Exponential Growth factor of Nearby Orbits ($\langle Y \rangle \to 2$ regular, $\langle Y \rangle \sim (\gamma/2) t$ chaotic); emphasizes that discrete mappings require propagating the exact tangent Jacobian across every kick. | Motivates explicit verification of `_apply_binary_homothety`: because the homothety rescales only the equal-mass binary about its conserved barycenter, its Jacobian on massless planet perturbations is identically $\mathbf{J}_{\mathrm{kick}}|_{\mathrm{planet}} = \mathbf{I}_4$ (numerically asserted to `0.0` at every kick). |
| **L4** | **Mikkola & Innanen (1999)**, *Celest. Mech. Dyn. Astron.*, 74, 59–67; **Rein & Tamayo (2016)**, *MNRAS*, 459, 2275–2285 (*Second-order variational equations for N-body simulations*) | Symplectic tangent maps and variational equations in REBOUND; highlights that particle ordering in `WHFast` Jacobi coordinates defines each test particle's central-mass reference frame. | Pre-coding invariant test caught a critical pitfall: placing massless shadows *after* the outer companion shifts their WHFast Jacobi central mass from $1.0$ to $1.03\,M_\odot$; placing all massless shadows *before* the outer companion (`indices 2..2+K`, outer at `3+K`) yields bit-for-bit `0.0` invariance on both `WHFast` and `IAS15`. |
| **L5** | **Laskar (1990)**, *Icarus*, 88, 266–291; **Laskar (1993)**, *Physica D*, 67, 257–281 (*Frequency analysis for multi-dimensional systems*) | In integrable/regular systems, an action offset $\delta I$ creates a frequency offset $\delta\omega$ causing secular phase shearing $\Delta\lambda \propto t$ while orbital actions/geometry remain invariant; true chaos drives irreversible diffusion in actions and fundamental frequencies. | Underpins Stage 4's decomposition of total Cartesian separation $\Delta r$ into mean-longitude phase drift $\Delta\lambda$ vs. phase-removed geometric divergence ($\Delta\bar{a}_g$, $\|\Delta\bar{\mathbf{e}}\|$, and matched-azimuth orbit-shape RMS $\Delta r_{\mathrm{geom}}(\phi)$). |
| **L6** | **Murray & Holman (1997)**, *AJ*, 114, 1246–1259 (*Diffusive Chaos in the Outer Asteroid Belt*); **Holman & Murray (1996)**, *AJ*, 112, 1278 | Shows how overlapping resonant sub-multiplets drive chaotic eccentricity diffusion, distinguishes short-period osculating oscillations from averaged secular geometry, and stresses cross-checking symplectic vs. adaptive integrators against numerical chaos. | Drives our dual osculating/averaged reporting, nonsingular eccentricity vectors $(e\cos\varpi, e\sin\varpi)$, identical physical filtering windows, and 3-way cross-check (`WHFast dt`, `WHFast dt/2`, `IAS15 ε=10⁻⁹`). |

---

## 3. Direct Impact on Stage 4 Preregistered Protocol

1. **Jacobi-Splitting Cleanliness**: All massless Benettin shadows are inserted immediately after the reference planet and strictly *before* the outer companion (`0.0` reference drift confirmed on `WHFast` and `IAS15`).
2. **Explicit Kick-Jacobian Audit**: Every `_apply_binary_homothety` call asserts zero direct displacement of planet/shadow states ($\mathbf{J}_{\mathrm{kick}}|_{\mathrm{planet}} = \mathbf{I}_4$).
3. **Dual-Track Separation**: (a) Separate unrenormalized runs measure event timing and phase-vs-geometry divergence across all 3 integrators + regular Kepler control; (b) shared-forcing Benettin runs measure unsaturated FTLE across 2 scales × 2 intervals × 3 directions × 3 integrators + regular Kepler control.
4. **Decoupled Reporting**: Phase-space exponential growth (FTLE) and phase-removed geometric divergence (`a_g`, `e_vec`, matched-azimuth shape) are scored and reported separately.
