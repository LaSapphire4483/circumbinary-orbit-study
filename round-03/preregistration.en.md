# Round 03 Preregistration Protocol (English)

- **Version**: `v1.0-prereg` (frozen prior to Round 03 code/simulations)
- **Freeze Timestamp**: 24 December 2026 (Australia/Perth, UTC+8)
- **Baseline Repository Commit**: `453001d` (all Round 03 code and numerical runs start strictly after this file is saved)
- **Chinese Version**: [preregistration.zh.md](preregistration.zh.md)
- **Supporting Documents**: [literature.en.md](literature.en.md) · [errata.en.md](errata.en.md) · [review.en.md](review.en.md) · [TASK-03.md](../TASK-03.md)

---

## 0. Units, Reference Frames, Budget, and Global Conventions

- **Units**: Astronomical units ($\text{AU}$), Julian years ($\text{yr}$), solar masses ($M_\odot$), with $G=4\pi^2\,\text{AU}^3\,\text{yr}^{-2}\,M_\odot^{-1}$, $M_\oplus=3.0034896\times 10^{-6}\,M_\odot$, $M_J=9.547919\times 10^{-4}\,M_\odot$.
- **Frames & Osculating Elements**: All N-body simulations run in the system barycentric frame. Osculating elements of inner planets are computed relative to the inner central host (single star or inner-binary barycenter, using $\mu_{\text{eff}}=G(M_c+m_p)$); outer perturbers use Jacobi hierarchy elements. Every inclination or orbital-flip statement explicitly specifies the reference axis (fixed $\hat{\mathbf{z}}$, instantaneous $\hat{\mathbf{L}}_{\text{out}}$, and total $\hat{\mathbf{L}}_{\text{tot}}$) and checks projection sign changes.
- **Decoupled Metrics**: Every experiment reports separately (i) *near-circularity* (strict $e_{\max}<0.05$, loose $e_{\max}<0.10$), (ii) *binding* ($a>0, e<1$, no star collision/close encounter), (iii) *finite-time survival* (no escape over $T_{\text{end}}$ and $|\Delta a/a_0|<0.20$), and (iv) *chaos diagnostics* (REBOUND MEGNO $\langle Y\rangle$: quasi-periodic $\approx 2$, chaotic $\gg 2$; finite-time survival is never extrapolated to permanent stability).
- **Provisional Compute Budget (to be adjusted after timing pilot and logged)**: Four-body evection capture statistics **40%**, Direction A four-system comparison **25%**, MEGNO & 300 kyr integrations **15%**, boundary checks ($i_{\text{crit}}$ shifts & continuous $e_{\text{out}}$) **10%**, validation & convergence **10%**.
- **Random Seeds**: Master seed fixed at `SEED_R3 = 20261224`; each task derives deterministic sub-seeds (`SEED_R3 + task_offset`).

---

## 1. Direction B Preregistration: Probabilistic Evection Capture, Disk Damping, and Cross-Mass Scaling

### 1.1 Exact Reference Evection Equations and Dimensionless Parameters

For a coplanar ($I=0$) circular equal-mass binary ($m_1=m_2=0.5\,M_\odot, \eta=0.25$), inner planet ($a_p$), and circular outer perturber ($m_{\text{out}}, a_{\text{out}}$), the corrected exact averaged evection equations (fixing `E2-Code`, see [errata.en.md](errata.en.md)) in nonsingular variables $(X,Y)=(e\cos\theta_1, e\sin\theta_1)$ with $\theta_1=\varpi_p-\lambda_{\text{out}}$ and primary resonant angle $\theta\equiv 2(\varpi_p-\lambda_{\text{out}})=2\theta_1$ are:
$$\dot{X} = -(\omega_{\text{circ}} - A_{\text{ev}})Y - \frac{X}{\tau_e(t)}, \qquad \dot{Y} = +(\omega_{\text{circ}} + A_{\text{ev}})X - \frac{Y}{\tau_e(t)}$$
$$\omega_{\text{circ}} = \frac{w_{\text{bin}}}{(1-e^2)^2} + \frac{3}{4}w_{\text{zlk}}\sqrt{1-e^2} - n_{\text{out}}, \qquad A_{\text{ev}} = \frac{15}{4}w_{\text{zlk}}\sqrt{1-e^2}$$
with $w_{\text{bin}}=\frac{3}{4}n_p\eta(a_b/a_p)^2$, $w_{\text{zlk}}=n_p(m_{\text{out}}/M_b)(a_p/a_{\text{out}})^3$, and $n_{\text{out}}=\sqrt{G(M_b+m_{\text{out}})/a_{\text{out}}^3}$.

- **Free detuning & exact resonance**:
  $$\delta(t) \equiv \dot{\varpi}_{p,\text{free}}(e=0,t) - n_{\text{out}} = w_{\text{bin}}(t) + \frac{3}{4}w_{\text{zlk}} - n_{\text{out}}, \qquad \delta(t_{\text{res}}) = 0 \;\text{at}\; a_{b,\text{res}}=0.10\,\text{AU}.$$
- **Reference libration frequency (away from the zero-frequency separatrix limit $\eta=\pm 1$)**: Evaluated at the exact deep-resonance reference state $\eta_{\text{ref}}=0$ ($\theta=\pi, \Theta=1/2$) of the Xu & Lai (2016) Hamiltonian $K=\eta\Theta+\Theta^2+\Theta\cos\theta$:
  $$\omega_{\text{lib,ref}} \equiv \left.\omega_{\text{lib}}\right|_{\eta=0} = \frac{15}{2}w_{\text{zlk,res}} = 2A_{\text{ev,res}}, \qquad T_{\text{lib,ref}} = \frac{2\pi}{\omega_{\text{lib,ref}}}.$$
- **Dimensionless parameters & characteristic eccentricity**:
  $$\epsilon_{\text{res}} = \frac{3}{4}\frac{w_{\text{zlk,res}}}{w_{\text{bin,res}}}, \qquad e_{\text{scale}} = \sqrt{5\epsilon_{\text{res}}}, \qquad \tilde{e}_0 = \frac{e_0}{e_{\text{scale}}}, \qquad \tilde{e}_{\text{in}} = \frac{e(t_{\text{in}})}{e_{\text{scale}}}$$
  $$\mathcal{A} = \frac{\omega_{\text{lib,ref}}^2}{|\dot{\delta}|_{\text{res}}} = \frac{2}{|d\eta/d\tau|_{\text{res}}}, \qquad \mathcal{D} = \frac{1}{\tau_e\,\omega_{\text{lib,ref}}}, \qquad \Gamma_{\text{mig/dmp}} = \frac{|\tau_{\text{mig}}|}{\tau_e}$$
  where entry time $t_{\text{in}}$ is defined by $\eta(t_{\text{in}})\equiv 2\delta(t_{\text{in}})/\omega_{\text{lib,ref}} = +1$. Sweep direction is explicitly logged (`capture_dir`: $\dot{\delta}<0$; `passage_dir`: $\dot{\delta}>0$).

Exact analytical reference scales for the four outer-mass groups ($a_{b,\text{res}}=0.10\,\text{AU}$):

| Group | $m_{\text{out}}\,(M_\odot)$ | $a_{\text{out}}\,(\text{AU})$ | $a_{p,\text{res}}\,(\text{AU})$ | $\epsilon_{\text{res}}$ | $e_{\text{scale}}$ | $T_{\text{lib,ref}}\,(\text{yr})$ | Role |
|---|---|---|---|---|---|---|---|
| `planet_0.01` | 0.01 | 6.0 | 0.357888 | $1.087\times 10^{-4}$ | 0.02332 | 13,451.5 | Calibration/Training |
| `heavy_0.03` | 0.03 | 3.5 | 0.283308 | $5.108\times 10^{-4}$ | 0.05054 | 1,263.7 | Calibration/Training |
| `bd_0.05_holdout` | 0.05 | 6.0 | 0.355950 | $5.291\times 10^{-4}$ | 0.05143 | 2,712.3 | **Blind Holdout** |
| `star_0.50` | 0.50 | 15.0 | 0.501156 | $1.873\times 10^{-3}$ | 0.09678 | 2,536.8 | Calibration/Training |

### 1.2 Unified Event Classifier and Classification Precedence (Frozen)

- **Integration span & cadence**: Binary shrinkage starts at $\eta_0=+4.0$, sweeps through $\eta=+1$ ($t_{\text{in}}$) and $\eta=0$ ($t_{\text{res}}$), and ends when both (i) $\eta_{\text{end}}\le -12.0$ and (ii) $t_{\text{end}}-t_{\text{res}}\ge \max(15\,T_{\text{lib,ref}}, \Delta t_{\text{sweep}})$, guaranteeing $\ge 10$ resolvable local libration periods in the late lock window $W_{\text{late}}=[t_{\text{end}}-10\,T_{\text{lib,local}}, t_{\text{end}}]$ to exclude slow circulation. Output cadence $\Delta t_{\text{samp}}\le T_{\text{lib,ref}}/30$.
- **Unwrapping & lock criterion**: Compute unwrapped $\theta_{\text{unw}}(t)$ for $\theta=2\operatorname{atan2}(Y,X)$. In $W_{\text{late}}$, estimate the libration center $\bar{\theta}$ via circular mean, compute max half-amplitude $A_\theta = \max_{W_{\text{late}}}|\operatorname{wrap}(\theta-\bar{\theta})|$ and net unwrapped drift $|\Delta\theta_{\text{unw}}|$. Primary lock requires $A_\theta<160^\circ$ and $|\Delta\theta_{\text{unw}}(W_{\text{late}})|<320^\circ$; all tables additionally report sensitivity at **$120^\circ, 150^\circ, 160^\circ, 170^\circ$**. Under strong damping ($\mathcal{D}>0.05$), lock may also be established by damped-equilibrium tracking ($|\mathbf{e}-\mathbf{e}_{\text{eq,damp}}|<0.25\,|\mathbf{e}_{\text{eq,damp}}|$ and $|\dot{\theta}_{\text{ev}}|<0.2\,\omega_{\text{lib,ref}}$) and flagged `damped_equilibrium=True`.
- **Five mutually exclusive primary outcomes (strict precedence; full event history preserved)**:
  1. `disruption`: $e\ge 0.90$, collision, or escape (also log `captured_before_disruption=True` if locked $\ge 3\,T_{\text{lib,local}}$ beforehand);
  2. `sustained_capture`: not disrupted, locked throughout $W_{\text{late}}$;
  3. `temporary_capture`: not disrupted and unlocked in $W_{\text{late}}$, but locked continuously for $\ge 3\,T_{\text{lib,local}}$ (with $\ge 2$ angle reversals) after $t_{\text{in}}$ before escaping;
  4. `passage`: not disrupted, continuous circulation without $\ge 3\,T_{\text{lib,local}}$ temporary lock;
  5. `indeterminate`: insufficient post-crossing span ($<10\,T_{\text{lib,local}}$), numerical error, or near-circular ambiguity.
  - Always report full denominator $N_{\text{total}}$, indeterminate fraction $f_{\text{indet}}$, $P_{\text{capture}}=N_{\text{sustained}}/N_{\text{total}}$, upper bound $P_{\text{cap,upper}}=(N_{\text{sustained}}+N_{\text{cap\_then\_disrupt}})/N_{\text{total}}$, and 95% Wilson confidence intervals.

### 1.3 Direction B Sub-Experiments and Falsifiable Predictions

- **B0 (Trajectory-by-trajectory audit of Round 02 non-monotonicity)**: Re-integrate all 88 Round 02 points comparing (i) legacy `15/8` + early-stop + `RK45 1e-7`, (ii) legacy `15/8` without early-stop + `DOP853 1e-11/1e-13`, (iii) exact `15/4` + `DOP853 1e-11/1e-13`, and (iv) refined 60-point transition grid with old vs new classifier. **Prediction H-B0**: Non-monotonicity stems jointly from single-phase separatrix sensitivity (amplified by $\Theta_0\sim O(1)$) and the legacy `15/8` $4\times$ timescale bias; no fractality claim will be made without multi-resolution scaling evidence.
- **B1 (Cross-mass dimensionless scaling & blind holdout test)**: On the 3 training groups (`planet_0.01`, `heavy_0.03`, `star_0.50`), scan $\mathcal{A}\in[0.5,100]$ (16 log-spaced values) $\times \tilde{e}_0\in\{0.20,0.50,0.85,1.20\}$ at $\mathcal{D}=0$, plus fixed physical $e_0=0.02$. Use 64 random phases baseline, refining to 256 in transitions ($0.05<P<0.95$) and 512 at critical points (plus shifted regular-grid check). **Prediction H-B1**: Blind holdout `bd_0.05_holdout` matches the master curve with $\text{MAE}\le 0.04$ and max residual $|\Delta P|\le 0.08+\text{Wilson}_{95}$; systematic deviations $>0.10$ beyond 95% CI reject universal dimensionless collapse and trigger residual analysis against $m_{\text{out}}/M_b$, $\epsilon_{\text{res}}$, and $L_{\text{out}}/L_b$.
- **B2 (Four-mode disk damping separation)**: Compare `none`, `pre_only`, `in_res_only`, and `continuous` using smooth $\tanh$ switch $S_{\text{pre}}(t)=\frac{1}{2}[1-\tanh((t-t_{\text{sw}})/w_{\text{sw}})]$ at $t_{\text{sw}}=t(\eta=+1.5)$, $w_{\text{sw}}=0.25\,T_{\text{lib,ref}}$, across $\mathcal{D}\in\{0,0.005,0.02,0.05,0.15,0.40,1.0\}$, $\mathcal{A}\in\{4,15,50\}$, $\tilde{e}_0\in\{0.35, 1.1\}$. **Prediction H-B2**: At $\tilde{e}_0=1.1$, weak/moderate `pre_only` and `continuous` damping raise $P_{\text{capture}}$ by $\ge 20$ percentage points by lowering $\tilde{e}_{\text{in}}<1$, while strong `in_res_only`/`continuous` damping ($\mathcal{D}\gtrsim 0.3\text{–}1.0$) caps $e_{\text{eq,damp}}$ or breaks lock. Failure to raise $P_{\text{capture}}$ by $\ge 10$ points in `pre_only` or absence of high-$\mathcal{D}$ capping/unlocking falsifies H-B2.
- **B3 (Four-body multi-phase N-body checks + $e_{\text{out}}$ extension)**: Run 16–24 random phases per benchmark point in full 4-body WHFast (homothetic migration + split-step eccentricity damping) across training and holdout points, plus $e_{\text{out}}\in\{0, 0.2, 0.4\}$ checks tracking $2\varpi_p-2\lambda_{\text{out}}$, $2\varpi_p-\lambda_{\text{out}}-\varpi_{\text{out}}$, and $2\varpi_p-3\lambda_{\text{out}}+\varpi_{\text{out}}$.

---

## 2. Direction A Preregistration: Four Systems at Matched Precession (A / B / C / D)

- **Shared Setup**: Target at $a_p=1.0\,\text{AU}, e_{p,0}=0.02, i_{p,0}=0^\circ$ with $m_p\in\{0, 1, 10\}\,M_\oplus$; perturber at $m_{\text{out}}=0.01\,M_\odot, a_{\text{out}}=6.0\,\text{AU}, i_{\text{out}}=65^\circ, e_{\text{out}}\in\{0, 0.3\}$. Paired phases over $T_{\text{end}}=60\,\text{kyr}$ (extended to $150\,\text{kyr}$ for key boundary/instability cases) across System A (single), B (binary), C (single + interior planet), and D (binary + interior planet).
- **A1 (Matched precession across strong and weak regimes)**: Match $3\eta(a_b/a_p)^2=(m_c/M_\star)\alpha_c b_{3/2}^{(1)}(\alpha_c)$ across four regimes:
  - `S1` (strong): $a_b=0.10, a_c=0.50 \implies m_c=5.813\times 10^{-3}\,M_\odot$ ($L_c/L_p(10M_\oplus)=136.9$, $L_c/L_{\text{out}}=0.168$);
  - `S2` (intermediate): $a_b=0.05, a_c=0.50 \implies m_c=1.453\times 10^{-3}\,M_\odot$ ($L_c/L_p=34.2$, $L_c/L_{\text{out}}=0.042$);
  - `S3` (weak, moderate $L_c/L_p$): $a_b=0.035, a_c=0.60 \implies m_c=3.658\times 10^{-4}\,M_\odot$ ($L_c/L_p=9.43$, $L_c/L_{\text{out}}=0.0116$);
  - `S4` (near-edge weak, low $L_c/L_p$): $a_b=0.025, a_c=0.60 \implies m_c=1.866\times 10^{-4}\,M_\odot$ ($L_c/L_p=4.81$, $L_c/L_{\text{out}}=0.0059$).
  Calibrate free precession and mismatch with perturber turned off ($20\,\text{kyr}$, target mismatch $<5\%$). **Prediction H-A1**: While B and C agree closely in `S1` ($e_{\max}<0.05$), finite angular-momentum feedback and perturber-forced excitation of the interior planet make $E_C$ exceed $E_B$ by $>0.05$ in `S3`/`S4` or at $e_{\text{out}}=0.3$. Uniform $|E_C-E_B|<0.02$ across all regimes falsifies H-A1.
- **A2 (Combined instability search)**: Compute secondary diagnostic $I_e = E_D - E_B - E_C + E_A$ and test strict paired criterion **$E_B<0.05$ AND $E_C<0.05$ AND $E_D>0.20$ (or disruption)** across $a_b\in\{0.06, 0.10, 0.14, 0.18\}\,\text{AU}$, $a_c\in\{0.42, 0.48, 0.54, 0.60, 0.63, 0.68, 0.72\}\,\text{AU}$ ($a_c>3.2\,a_b$), $m_c\in\{0.3, 1.0, 3.0\}\,M_J$. Every candidate with $E_D>0.20$ must be paired with **perturber-off System D** to isolate intrinsic instability, verified across 4 phases and $m_p\in\{1,10\}\,M_\oplus$, and diagnosed via FFT frequencies and resonant angles ($\Delta\varpi, \phi_{\text{MMR}}$).

---

## 3. Errata-Driven Boundary Supplements (Module M)

- **M1**: 300 kyr direct WHFast integrations at inner-edge $a_b\in\{0.022, 0.025, 0.030\}\,\text{AU}$ ($65^\circ$) + full-window REBOUND MEGNO map across $a_b\in[0.005, 0.50]\,\text{AU}$ ($60\,\text{kyr}$ + $150\,\text{kyr}$ boundary check).
- **M2**: Dynamic Laplace $i_{\text{crit}}$ shift scan ($i_{\text{out}}\in[55^\circ, 82^\circ]$) during $a_b:0.05\to 0.01\,\text{AU}$ under varying migration rates ($20, 50, 100, 200\,\text{kyr}$), finite planet mass ($0, 100\,M_\oplus, 3\,M_J$), eccentric binary ($e_b=0, 0.2, 0.4$), and 4-body mutual precession.
- **M3**: Continuous $e_{\text{out}}\in\{0, 0.1, 0.2, 0.3, 0.4, 0.5\}$ ($65^\circ$) comparing single star, equal circular binary, and equal/unequal eccentric binaries ($e_b=0.3$), checking orbital-flip sign changes explicitly against $\hat{\mathbf{L}}_{\text{out}}$ and $\hat{\mathbf{L}}_{\text{tot}}$.

---

## 4. Pre-Production Validation Gates (Must All PASS)

1. **V-R3-1**: Exact `A_ev=15/4` vs legacy `15/8` vs full 4-body N-body resonant libration period $T_{\text{lib}}$ ($<5\%$ error for exact model).
2. **V-R3-2**: Synthetic trajectory unit tests for all 5 classifier categories + slow-circulation trap (100% accuracy).
3. **V-R3-3**: Four-body split-step eccentricity damping accuracy ($<10^{-5}$ against analytic exponential decay) and step-halving convergence.
4. **V-R3-4**: MEGNO benchmark verification ($\langle Y\rangle\in[1.9,2.1]$ for deep quasi-periodic orbits; $\langle Y\rangle\gg 10$ for $a_b=0.49\,\text{AU}$ chaotic escape).
5. **V-R3-5**: Perturber-off free-precession calibration and energy/angular-momentum conservation ($|\Delta E/E_0|<10^{-10}$) for Direction A.

---

## 5. Deviation Policy

This protocol (`v1.0-prereg`) is frozen before Round 03 simulations begin. Any post-pilot budget adjustments or exploratory follow-ups will be logged separately in *Deviations from Preregistration* and *Exploratory Findings* without modifying this frozen record.
