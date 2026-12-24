# Round 04 Result-Free Blind-Review & Verification Package (English)

- **Version**: `v1.0-r4-blind` (strictly result-free; synchronized Chinese edition: [blind_review.zh.md](blind_review.zh.md))
- **Purpose**: Enables an independent reviewer to verify Round 04 computations using any equivalent integrator or analytical method without exposure to Round 04 outcomes.

---

## 1. Units, Physical Model, and Reference Frame

- Units: $\mathrm{AU}$, Julian years ($\mathrm{yr}$), $M_\odot$, $G = 4\pi^2\,\mathrm{AU}^3\,\mathrm{yr}^{-2}\,M_\odot^{-1}$.
- Coplanar four-body system: equal-mass circular binary ($m_1 = m_2 = 0.5\,M_\odot$, homothetic exponential shrinkage $a_b(t) = a_{b,0}\exp(t/\tau_{ab})$, $\tau_{ab} < 0$), test planet ($m_p = 0$) at nominal resonance $a_{p,\mathrm{res}}$, and circular outer perturber ($m_{\mathrm{out}}, a_{\mathrm{out}}, e_{\mathrm{out}} = 0$).
- Averaged reference equations in nonsingular variables $(X, Y) = (e\cos\theta_1, e\sin\theta_1)$, $\theta_1 = \varpi_p - \lambda_{\mathrm{out}}$, primary resonant angle $\theta = 2\theta_1$:
  $$\dot{X} = -(\omega_{\mathrm{circ}} - A_{\mathrm{ev}})Y - \gamma X, \qquad \dot{Y} = +(\omega_{\mathrm{circ}} + A_{\mathrm{ev}})X - \gamma Y$$
  $$\omega_{\mathrm{circ}}(e, t) = \frac{w_{\mathrm{bin}}(t)}{(1-e^2)^2} + \frac{3}{4}w_{\mathrm{zlk}}\sqrt{1-e^2} - n_{\mathrm{out}}, \qquad A_{\mathrm{ev}}(e) = \frac{15}{4}w_{\mathrm{zlk}}\sqrt{1-e^2}$$
  with $w_{\mathrm{bin}} = \frac{3}{16}n_p(a_b/a_p)^2$, $w_{\mathrm{zlk}} = n_p(m_{\mathrm{out}}/M_b)(a_p/a_{\mathrm{out}})^3$, $n_{\mathrm{out}} = \sqrt{G(M_b+m_{\mathrm{out}})/a_{\mathrm{out}}^3}$, and $\omega_{\mathrm{lib,ref}} = \frac{15}{2}w_{\mathrm{zlk,res}}$.

---

## 2. Independent Verification Tasks

### Task 1: Compact Heavy-Perturber Paired Attribution (Primary)
- **Target case**: $m_{\mathrm{out}} = 0.03\,M_\odot$, $a_{\mathrm{out}} = 3.5\,\mathrm{AU}$, $a_{b,\mathrm{res}} = 0.10\,\mathrm{AU} \implies a_{p,\mathrm{res}} = 0.283308\,\mathrm{AU}$, $\mathcal{A} = 6$, $\tilde{e}_0 = 0.50 \implies e_0 = 0.025269$, undamped ($\gamma = 0$), sweep window $\eta \in [+3.0, -10.0]$ with $\ge 12\,T_{\mathrm{lib,ref}}$ post-crossing.
- **Positive control**: $m_{\mathrm{out}} = 0.50\,M_\odot$, $a_{\mathrm{out}} = 15.0\,\mathrm{AU}$, $a_{p,\mathrm{res}} = 0.501156\,\mathrm{AU}$, $\mathcal{A} = 10$, $\tilde{e}_0 = 0.50$.
- **Independent parameter points**: Holding $m_{\mathrm{out}} = 0.03\,M_\odot, \mathcal{A} = 6, \tilde{e}_0 = 0.50$, test **I1** ($a_{\mathrm{out}} = 5.2\,\mathrm{AU}$) and **I2** ($a_{\mathrm{out}} = 4.3\,\mathrm{AU}$).
- **Checks**:
  1. Pair identical 16 slow phases $\theta_0$ across the averaged ODE, direct osculating four-body initialization, and mean-element-matched four-body initialization (after removing short-period synodic terms);
  2. Apply a single classifier (unwrapped libration half-amplitude $< 160^\circ$ and net drift $< 320^\circ$, with $120^\circ/150^\circ/170^\circ$ sensitivity) separating `ever_captured`, `sustained_capture`, `temporary_capture`, `disruption` (with prior capture logged separately), `passage`, and `indeterminate`;
  3. Cross-check close encounters and label-changing trajectories with an independent adaptive high-precision integrator.

### Task 2: 2D Damped Evection Stability & Unlocking Limit
- Independently solve all fixed-point branches of $(\dot{X}, \dot{Y})$, compute the $2\times 2$ Jacobian trace and determinant, test branch coalescence and stability exchange, and compare the finite-$e$ ceiling $\sqrt{1-e^2}/2$, near-circular limit `0.5`, and actual finite-sweep unlocking point.

### Task 3: Direction A Frame Alignment & Eligible-Denominator Screening (Optional)
- In a unified central-host frame with fixed target ($a_p = 1.0\,\mathrm{AU}, e_{p,0} = 0.02, m_p = 1\,M_\oplus$) and outer perturber ($m_{\mathrm{out}} = 0.01\,M_\odot, a_{\mathrm{out}} = 6.0\,\mathrm{AU}, i_{\mathrm{out}} = 65^\circ, e_{\mathrm{out}} = 0$), screen for eligible pairs where BOTH $E_B < 0.05$ AND $E_C < 0.05$, and only on eligible pairs test whether $E_D > 0.20$ with perturber-off `D` controls.
