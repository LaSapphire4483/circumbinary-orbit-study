# Stage 10 Part 2 Literature Review: Timing, Duration, and Phase Mechanisms in the Edge-1300 Reversal

- **Date (Perth)**: 2026-12-27 AWST (+0800)
- **Target Question**: When removing the binary `10:2` harmonic starting at edge `1300` of `V1` Phase 9 (`p09`), instantaneous removal `(m=0, w=0)` unlocks early at edge `1377`, whereas a one-segment half-cosine fade `(m=0.5, w=1)` unlocks late at edge `1390`, bracketing the unmodified baseline (`1384–1387`). From Hamiltonian and celestial-mechanics literature, what distinguishable physical or numerical mechanisms can drive this `+13`-segment (`~+201.5 yr`) sign reversal?

## 1. Core Literature Context

1. **Adiabatic vs Sudden Switching and Separatrix Crossings**
   - Classical Hamiltonian adiabatic theory (Kruskal 1962; Henrard 1982; Neishtadt 1986; Cary, Escande & Tennyson 1986) and modern dynamical-transition control analyses (*Phys. Rev. E* 98, 052216 [2018]; *Phys. Rev. E* 107, 034209 [2023]) show that a system's response to a time-varying perturbation parameter $\lambda(t)$ in $H(\mathbf{q}, \mathbf{p}, \lambda(t))$ depends fundamentally on the switching duration $T_{\mathrm{sw}}$ relative to orbital/resonant timescales $T_{\mathrm{orb}}$:
     - **Sudden / impulsive limit ($T_{\mathrm{sw}} \ll T_{\mathrm{orb}}$)**: Canonical coordinates $(\mathbf{q}, \mathbf{p})$ remain continuous across the step. Because our canonical harmonic modification $H_{\mathrm{mod}}(\mathbf{q}, \mathbf{p}, t)$ depends on momentum, physical velocity $\mathbf{v}_{\mathrm{phys}} = \mathbf{p} + \partial H_{\mathrm{mod}}/\partial \mathbf{p}$ undergoes a discrete jump $\Delta\mathbf{v}$ at the switch instant $t_m$, causing an instantaneous osculating element kick $(\Delta a, \Delta e, \Delta\varpi_p)$ whose sign and amplitude depend sensitively on the orbital and resonant phase $\psi_{10}(t_m)$ at $t_m$.
     - **Gradual / adiabatic limit ($T_{\mathrm{sw}} \gg T_{\mathrm{orb}}$)**: Over one segment (`15.497 yr`, ~`80` planet orbits and ~`430` binary orbits) or half a segment (`7.748 yr`, ~`40` planet orbits), there is zero velocity discontinuity; fast oscillatory kicks average out over dozens of orbits, leaving a smooth integrated forcing history and slow adiabatic/secular drift.
2. **Multi-Resonance Chaotic Sensitivity and Time-State Co-Variation**
   - In multi-resonance planetary systems near chaotic layers or separatrices (Chirikov 1979; Lichtenberg & Lieberman 1992; Holman & Murray 1996; Murray & Holman 1997; Batygin, Morbidelli & Holman 2015; Malhotra review), trajectories exhibit finite-time Lyapunov divergence and nonlinear, potentially non-monotone escape-time sensitivity to small action or phase perturbations prior to outer-angle ($2(\varpi_p - \lambda_{\mathrm{out}})$) unlocking.
   - Crucially, along a single non-autonomous trajectory near edge `1300`, time $t$ and orbital state $(\mathbf{q}(t), \mathbf{p}(t))$ strictly co-vary: shifting the midpoint $m$ simultaneously changes (a) the slow secular epoch ($a_b(t)$, outer evection phase, slow $e$ envelope) and (b) the fast resonant phases $\psi_{10}(t_m), \psi_{11}(t_m)$.

## 2. Four Competing Explanations for the Edge-1300 Reversal

| Mechanism Class | Physical / Mathematical Hypothesis | Diagnostic Signature in the 10-Arm Matrix |
|---|---|---|
| **A. Midpoint-Dominated (Epoch Shift)** | The primary difference between `(0.5, 1)` and `(0, 0)` is delaying the mean removal epoch by `+0.5` seg (`+7.75 yr`) into a different slow state | `|T(0.5, 0) - T(0, 0)|` accounts for most of `T(0.5, 1) - T(0, 0)`, AND `T(m, 0.5) ≈ T(m, 0)` across all `m ∈ {0.25, 0.5, 0.75}` |
| **B. Duration-Dominated (Impulse vs Taper)** | The discrete velocity jump $\Delta\mathbf{v}$ / step spectrum differs systematically from a multi-orbit smooth taper regardless of within-segment midpoint | `|T(0.5, 1) - T(0.5, 0)|` accounts for most of the gap, AND `T(m, 0.5) - T(m, 0)` separates consistently in the same direction across all `m ∈ {0.25, 0.5, 0.75}` |
| **C. Phase-Sensitive / Path-Dependent Chaos** | Phase-dependent $\Delta\mathbf{v}(\psi_{10}(t_m))$ and/or chaotic amplification of coupled timing-history differences prevents clean separation into a single factor | `T(m, 0)` varies non-monotonically across `m ∈ {0, 0.25, 0.5, 0.75, 1}` (possibly crossing baseline), and/or `T(m, 0.5) - T(m, 0)` flips sign or changes strongly with `m` |
| **D. Numerical / Step-Boundary Artifact (To Exclude)** | Unaligned within-segment switch discontinuities, unintended extra binary contraction, or adaptive step-reset drift | Disagreement between fixed-step `rk8_64k` and tight adaptive `tol13`, or non-zero binary contraction mismatch at edge `1301` |

## 3. Experimental Design Constraints

1. **Eliminate Artifacts (Exclude D)**: Align all within-segment switch instants (`m` and `m ± w/2`) strictly to exact RK step boundaries with zero extra binary homothety contraction (unit-tested to `|d_bin(1301) - d_bin_base(1301)| < 1e-15`), and cross-check every arm across three independent settings (`tol12`, `tol13`, `rk8_64k`).
2. **Test Path Dependence (Separate A, B, C)**: Evaluate both the `m = 0.5` decomposition $T(0.5,1)-T(0,0) = [T(0.5,0)-T(0,0)] + [T(0.5,1)-T(0.5,0)]$ AND the three matched-midpoint duration contrasts `T(m, 0.5) - T(m, 0)` at `m ∈ {0.25, 0.5, 0.75}`.
3. **Direct Switch-Window Diagnostics**: Record dense `[1299, 1303]` traces (`sub = 16,000` pts/seg, `0.354 d`) measuring exact $\Delta\mathbf{v}$, instantaneous $(\Delta a, \Delta e, \Delta\theta_{\mathrm{out}})$, inner angles $\psi_{10}, \psi_{11}$, and post-crossing returns; if matched ramps and steps still diverge strongly or `T(m, 0)` oscillates non-monotonically, invoke a strictly budgeted follow-up probe distinguishing instantaneous $\Delta\mathbf{v}$, short-timescale orbital phase, and multi-orbit forcing history.

## Key References
- Chirikov, B. V. (1979), *Physics Reports*, 52, 263–379.
- Henrard, J. (1982), *Celestial Mechanics*, 27, 3–22.
- Neishtadt, A. I. (1986), *Sov. J. Plasma Phys.*, 12, 568–573.
- Cary, J. R., Escande, D. F., & Tennyson, J. L. (1986), *Phys. Rev. A*, 34, 4256–4275.
- Lichtenberg, A. J., & Lieberman, M. A. (1992), *Regular and Chaotic Dynamics*, Springer.
- Holman, M. J., & Murray, N. W. (1996), *AJ*, 112, 1278; Murray, N. W., & Holman, M. J. (1997), *AJ*, 114, 1246.
- Batygin, K., Morbidelli, A., & Holman, M. J. (2015), *ApJ*, 799, 120.
- Post-adiabatic separatrix control: *Phys. Rev. E* 98, 052216 (2018); *Phys. Rev. E* 107, 034209 (2023).
