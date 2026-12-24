# Round 03 Independent Blind-Review Package (English)

- **Date**: 24 December 2026 (Australia/Perth, UTC+8)
- **Chinese Version**: [blind_review.zh.md](blind_review.zh.md)
- **Purpose**: Self-contained specification of scientific questions, physical assumptions, initial conditions, metrics, classification rules, and error tolerances for independent replication—strictly omitting conclusions, predictions, code, and integrator choices.

---

## 1. Scientific Questions

1. **Direction B (Probabilistic Evection Capture & Disk Damping)**: In a coplanar circumbinary system (circular equal-mass shrinking binary) perturbed by a circular outer body spanning planetary, brown-dwarf, and stellar masses across the evection resonance $\dot{\varpi}_{p,\text{free}}=n_{\text{out}}$, what is the phase-averaged resonant capture probability $P_{\text{capture}}$ under a strict libration classifier? Do dimensionless parameters $(\mathcal{A}, \mathcal{D}, \tilde{e}_0)$ predict capture probabilities for a held-out companion mass group? How does gas-disk eccentricity damping act differently before crossing versus inside resonance?
2. **Direction A (Four-System Comparison at Matched Precession: A/B/C/D)**: Under identical inclined giant-planet perturbation, when a central binary (System B) and a single star plus an interior companion planet (System C) induce equal nominal quadrupolar apsidal precession at the target planet's orbit, do they provide equivalent near-circularity protection? When both are combined (System D), do regimes exist where B and C individually keep $e_{\max}<0.05$ yet D develops $e_{\max}>0.20$ or instability?
3. **Boundary Supplements (Module M)**: (i) 300 kyr eccentricity and survival at the inner window edge $a_b\in\{0.022, 0.025, 0.030\}\,\text{AU}$ plus chaos diagnostics across the full window; (ii) shift of the dynamic Laplace instability inclination $i_{\text{crit}}$ during binary shrinkage ($a_b:0.05\to 0.01\,\text{AU}$) with migration speed, finite planet mass, and binary eccentricity; (iii) continuous outer eccentricity $e_{\text{out}}\in[0, 0.5]$ comparison of single vs circular/eccentric binaries, including orbital-flip checks relative to total angular momentum.

---

## 2. Physical Assumptions, Units, and Reference Frames

- **Units**: $\text{AU}$, Julian years ($\text{yr}$), $M_\odot$, with $G=4\pi^2\,\text{AU}^3\,\text{yr}^{-2}\,M_\odot^{-1}$, $M_\oplus=3.0034896\times 10^{-6}\,M_\odot$, $M_J=9.547919\times 10^{-4}\,M_\odot$.
- **Dynamics**: Pure Newtonian point-mass gravity (with coplanar quadrupole averaged Hamiltonian comparison in Direction B), supplemented by smooth exponential semi-major axis decay $\dot{a}_b/a_b=1/\tau_{ab}<0$ and linear eccentricity damping $-\mathbf{e}/\tau_e(t)$.
- **Frames & Elements**: System barycentric frame; inner planetary osculating elements computed relative to the inner host barycenter with $\mu_{\text{eff}}=G(M_c+m_p)$; outer body uses Jacobi elements. Inclinations and orbital flips must explicitly specify the reference axis ($\hat{\mathbf{z}}$, $\hat{\mathbf{L}}_{\text{out}}$, or $\hat{\mathbf{L}}_{\text{tot}}$).

---

## 3. Initial Conditions and Parameter Matrices

### 3.1 Direction B: Evection Resonance

- Equal-mass circular binary: $m_1=m_2=0.5\,M_\odot$, $\eta=0.25$, exact resonance at $a_{b,\text{res}}=0.10\,\text{AU}$.
- Four outer-companion groups ($i_{\text{out}}=0^\circ, e_{\text{out}}=0$, extended to $e_{\text{out}}=0.2, 0.4$):
  1. `planet_0.01`: $m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, a_{p,\text{res}}=0.357888\,\text{AU}$
  2. `heavy_0.03`: $m_{\text{out}}=0.03\,M_\odot, a_{\text{out}}=3.5\,\text{AU}, a_{p,\text{res}}=0.283308\,\text{AU}$
  3. `bd_0.05_holdout` (holdout): $m_{\text{out}}=0.05\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, a_{p,\text{res}}=0.355950\,\text{AU}$
  4. `star_0.50`: $m_{\text{out}}=0.50\,M_\odot, a_{\text{out}}=15.0\,\text{AU}, a_{p,\text{res}}=0.501156\,\text{AU}$
- Dimensionless parameters:
  $$\delta = w_{\text{bin}}+\frac{3}{4}w_{\text{zlk}}-n_{\text{out}},\quad \omega_{\text{lib,ref}}=\frac{15}{2}w_{\text{zlk,res}},\quad \mathcal{A}=\frac{\omega_{\text{lib,ref}}^2}{|\dot{\delta}|_{\text{res}}},\quad \mathcal{D}=\frac{1}{\tau_e\omega_{\text{lib,ref}}},\quad e_{\text{scale}}=\sqrt{\frac{15w_{\text{zlk,res}}}{4w_{\text{bin,res}}}}.$$
- Undamped scaling grid: $\mathcal{A}\in[0.5, 100]$ (16 log-spaced points) $\times \tilde{e}_0 = e_0/e_{\text{scale}}\in\{0.20, 0.50, 0.85, 1.20\}$; start at $\eta_0=2\delta_0/\omega_{\text{lib,ref}}=+4.0$, integrate to $\eta_{\text{end}}\le -12.0$ and $\ge 15\,T_{\text{lib,ref}}$ post-crossing.
- Switched damping grid (`none`, `pre_only`, `in_res_only`, `continuous`): smooth switch $S_{\text{pre}}(t)=\frac{1}{2}[1-\tanh((t-t_{\text{sw}})/w_{\text{sw}})]$ at $t_{\text{sw}}=t(\eta=+1.5)$, $w_{\text{sw}}=0.25\,T_{\text{lib,ref}}$; $\mathcal{D}\in\{0,0.005,0.02,0.05,0.15,0.40,1.0\}$, $\mathcal{A}\in\{4,15,50\}$, $\tilde{e}_0\in\{0.35, 1.1\}$.
- Phase ensembles: $\ge 64$ independent random initial phases in averaged runs (refined to 256–512 across transitions); 16–24 random phases per four-body N-body benchmark point.

### 3.2 Direction A: Four Systems at Matched Precession

- Shared baseline: target $a_p=1.0\,\text{AU}, e_{p,0}=0.02, i_{p,0}=0^\circ, m_p\in\{0,1,10\}\,M_\oplus$; perturber $m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, i_{\text{out}}=65^\circ, e_{\text{out}}\in\{0,0.3\}$; duration $T=60\,\text{kyr}$ (key points extended to $150\,\text{kyr}$).
- Four architectures: A (single $1\,M_\odot$), B (circular equal-mass binary $a_b$), C (single + interior planet $m_c, a_c, e_{c,0}=0.01, i_{c,0}=0^\circ$), D (binary + interior planet).
- A1 matched-precession ladder ($3\eta(a_b/a_p)^2=(m_c/M_\star)\alpha_c b_{3/2}^{(1)}(\alpha_c)$, calibrated with perturber off):
  - `S1`: $a_b=0.10, a_c=0.50, m_c=5.813\times 10^{-3}\,M_\odot$
  - `S2`: $a_b=0.05, a_c=0.50, m_c=1.453\times 10^{-3}\,M_\odot$
  - `S3`: $a_b=0.035, a_c=0.60, m_c=3.658\times 10^{-4}\,M_\odot$
  - `S4`: $a_b=0.025, a_c=0.60, m_c=1.866\times 10^{-4}\,M_\odot$
- A2 combined-instability grid: $a_b\in\{0.06, 0.10, 0.14, 0.18\}\,\text{AU}$, $a_c\in\{0.42, 0.48, 0.54, 0.60, 0.63, 0.68, 0.72\}\,\text{AU}$ ($a_c>3.2\,a_b$), $m_c\in\{0.3, 1.0, 3.0\}\,M_J$; pair every candidate with perturber-off System D.

### 3.3 Module M: Boundary Supplements

- M1: 300 kyr integrations at $a_b\in\{0.022, 0.025, 0.030\}\,\text{AU}$ ($65^\circ$) + chaos mapping across $a_b\in[0.005, 0.50]\,\text{AU}$ ($60\,\text{kyr}$ and $150\,\text{kyr}$ boundary check).
- M2: Binary shrinkage $a_b:0.05\to 0.01\,\text{AU}$ over $i_{\text{out}}\in[55^\circ, 82^\circ]$, varying shrinkage duration ($20, 50, 100, 200\,\text{kyr}$), $m_p\in\{0,100\,M_\oplus,3\,M_J\}$, and $e_b\in\{0,0.2,0.4\}$.
- M3: $e_{\text{out}}\in\{0, 0.1, 0.2, 0.3, 0.4, 0.5\}$ at $i_{\text{out}}=65^\circ$ for single star, circular equal-mass binary, and equal/unequal eccentric binaries ($e_b=0.3$) over $60\,\text{kyr}$.

---

## 4. Metrics, Classification Rules, and Error Standards

- **Evection five-outcome classification (mutually exclusive precedence)**: (1) `disruption` ($e\ge 0.90$, collision, or escape; also log prior lock); (2) `sustained_capture` (over a late window spanning $\ge 10$ local libration periods, unwrapped $\theta=2(\varpi_p-\lambda_{\text{out}})$ stays within half-amplitude $<160^\circ$ of its circular mean with no $360^\circ$ circulation; damped-equilibrium tracking permitted at strong damping; report sensitivity at $120^\circ/150^\circ/160^\circ/170^\circ$); (3) `temporary_capture` (locked $\ge 3$ local libration periods post-entry then unlocked); (4) `passage` (continuous circulation); (5) `indeterminate` (insufficient span or numerical ambiguity). Report denominators, indeterminate fractions, and 95% Wilson intervals.
- **Direction A metrics**: Matched $e_{p,\max}$, $q_{\min}$, escape/close-encounter time, $I_e=E_D-E_B-E_C+E_A$, paired criterion ($E_B,E_C<0.05$ and $E_D>0.20$), and spectral/resonant-angle diagnostics.
- **Numerical tolerances**: Conservative N-body runs must preserve $|\Delta E/E_0|<10^{-10}$ and $|\Delta\mathbf{L}|/|\mathbf{L}_0|<10^{-11}$; step-halving or tightened-tolerance error on $e_{\max}$ must be $<10^{-4}$ for non-chaotic orbits; ensemble probabilities evaluated with 95% Wilson intervals.
