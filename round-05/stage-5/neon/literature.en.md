# Round 05 Stage 5 | Targeted Literature Audit and Contrary Evidence Log (English, Neon)

- **Audit Timestamp (Perth)**: 2026-12-26 13:25 AWST (UTC+08:00)
- **Chinese Version**: [literature.zh.md](literature.zh.md)
- **Purpose**: Address three specific methodological boundaries raised in Stage 4 cross-review: (1) contrary evidence showing positive finite-time Lyapunov exponents (FTLE) in non-autonomous/transiently forced systems do not automatically imply asymptotic chaos; (2) ensemble/realization FTLE distributions in mixed phase spaces; and (3) separating the full $m=2$ azimuthal binary potential from a single Hansen-coefficient resonant harmonic.

---

## 1. Search Queries & Access Scope Log

| ID | Exact Query (2026-12-26 Google Web Search) | Access Scope |
| :--- | :--- | :--- |
| **Q1** | `"finite-time Lyapunov exponent" "non-autonomous" OR "transient" "regular" OR "chaos" Hamiltonian` | Abstracts & open arXiv/book excerpts (`Phys. Rev. E 78, 066204 (2008)`; `arXiv:physics/9803006`; `Predictability of Chaotic Dynamics` §3.3) |
| **Q2** | `"Hansen coefficients" "circumbinary" "mean motion resonance" OR "disturbing function"` | Abstracts & open arXiv full-text snippets (`Mardling 2013` / `arXiv:1308.0607`; `Laskar & Boué 2010` citations; `MNRAS 487, 3288 (2019)`; `arXiv:2605.05470` §§5.2–5.5) |
| **Q3** | `"realization" OR "ensemble" "finite-time Lyapunov" "distribution" Hamiltonian chaos` | Abstracts & open arXiv full-text snippets (`arXiv:nlin/0312037`; `arXiv:1809.01671`; `arXiv:2606.23501`; `Chaos 29, 063130 (2019)`) |
| **Q4** | `"non-normal" OR "transient growth" "finite-time Lyapunov" misleading chaos` | Abstracts & open arXiv full-text snippets (`arXiv:2604.07051`; `SIAM J. Appl. Dyn. Syst.` / `10.1137/23M1606903`) |

---

## 2. Primary Sources, Methods, and Contrary Evidence

| ID | Reference | Core Result / Formulation | Contrary Evidence & Stage 5 Constraint |
| :--- | :--- | :--- | :--- |
| **L1** | **Benettin et al. (1980)**, *Meccanica*, 15, 9–30; **Skokos (2010)**, *Lect. Notes Phys.*, 790, 63–135; **Rein & Tamayo (2016)**, *MNRAS*, 459, 2275 | Periodic-renormalization tangent dynamics; finite-difference perturbations are bounded below by floating-point cancellation and above by nonlinear saturation. | **Constraint**: Rescaling initial norm in a homogeneous linear variational ODE cannot validate finite differences; independent nonlinear finite-difference cross-checks at cancellation-free scales (`10⁻⁷, 10⁻⁸`) and analytic Kepler benchmarks are mandatory. |
| **L2** | **Vallejo & Sanjuán (2017)**, *Predictability of Chaotic Dynamics* (Springer); **arXiv:2606.23501 (2026)**; **Phys. Rev. E 78, 066204 (2008)** | **Contrary Evidence**: In mixed Hamiltonian phase spaces (stickiness, separatrix crossings, transient chaos), single-trajectory FTLEs follow broad non-Gaussian realization distributions; finite-time positive FTLE can reflect transient hyperbolicity rather than asymptotic ergodic chaos. | **Stage 5 Correction**: (a) One shadow (`N=1`) cannot prove realization variance dominates; Stage 5 uses a crossed physical-start × solver-accuracy design reporting paired distributions. (b) In a finitely forced migrating system, claims are restricted to finite-time instability/chaos evidence, never asymptotic ergodicity. |
| **L3** | **arXiv:2604.07051 (2026)**; **Farrell & Ioannou (1996)** transient non-normal growth | **Contrary Evidence**: Multi-mode oscillatory coupling can yield transient positive local stretching even in globally stable regimes. | **Stage 5 Constraint**: Pair both **analytic Kepler** and **four-body without contraction (`static`)** controls; excess growth must survive across two fixed segment windows (`780–1,224` & `1,230–1,500`) and be corroborated by phase-removed geometry divergence. |
| **L4** | **Mardling (2013)**, *MNRAS*, 435, 2187 (`arXiv:1308.0607`); **Laskar & Boué (2010)**, *A&A*, 522, A60; **Sutherland & Kratter (2019)**, *MNRAS*, 487, 3288; **arXiv:2605.05470 (2026)** | Polar multipole expansion $\Phi_b(r,\phi-\lambda_b)=\Phi_0(r)+\sum_{m\ge 2}\Phi_m(r)\cos[m(\phi-\lambda_b)]$ requires **Hansen coefficients** $X_k^{-(l+1),m}(e)$ to isolate individual resonant harmonics $\cos[k\lambda_p - m\lambda_b - (k-m)\varpi_p]$. | **Stage 5 Causal-Design Correction**: Scaling the full $m=2$ azimuthal mode alters the entire $k:2$ family (`3:2, 5:2, 7:2, 9:2, 11:2, 13:2...`) simultaneously. Our Stage 5 causal protocol isolates `[11:2](2)` via Hansen expansion, adds sideband leakage and precession/resonance drift audits, and includes a sham intervention. |
