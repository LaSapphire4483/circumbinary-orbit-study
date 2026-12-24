# Round 04 Bilingual Literature Review & Alternative Explanations (English)

- **Search Date**: 24 December 2026 (Australia/Perth, UTC+8, 21:10 AWST)
- **Synchronized Chinese Edition**: [literature.zh.md](literature.zh.md)
- **Objective**: Addressing [TASK-04.en.md](../TASK-04.en.md)'s primary question—why the averaged evection model and full four-body N-body integration disagree sharply on sustained capture for the compact heavy perturber (`B3_heavy_A6_e050`)—we survey English and Chinese primary and follow-up literature on evection resonance, breakdown of single averaging, circumbinary short-period forcing, mean-versus-osculating orbital element transformations, and dissipative resonant locking, cataloguing the strongest competing explanations and open evidence gaps.

---

## 1. Search Queries and Execution Log

| ID | Language | Query | Source / Engine | Date (Perth) |
|---|---|---|---|---|
| Q1 | English | `"evection resonance" "single averaging" OR "short-period" OR "mean elements" circumbinary OR moon` | Google Web / OUP / arXiv | 2026-12-24 |
| Q2 | English | `"circumbinary" "forced eccentricity" "mean" "osculating" Leung Lee OR Moriwaki Nakagawa OR Bromley Kenyon` | Google Web / arXiv HTML | 2026-12-24 |
| Q3 | English | `"single averaging" "double averaging" "Brown" OR "evection" "Luo" "Katz" "Dong" 2016 OR "Grishin" 2018 OR "Tremaine" 2023` | Google Web / OUP / arXiv | 2026-12-24 |
| Q4 | English | `"Goldreich" "Schlichting" 2014 "overstable" resonance capture damping` | Google Web / arXiv / OUP | 2026-12-24 |
| Q5 | English | `"evection" "tidal" OR "damping" "capture" "Touma" "Wisdom" 1998 OR "Rufu" "Canup" 2020 OR "Ward" 2020` | Google Web / PMC / arXiv | 2026-12-24 |
| Q6 | Chinese | `"出差共振" OR "环双星" "平根数" OR "瞬时根数" OR "短周期" 天文学报 OR 轨道动力学` | Google Web / PMO / CAS | 2026-12-24 |
| Q7 | Chinese | `刘林 平根数 瞬时根数 轨道 天文学报` and `龚衍晓 季江徽 环双星 行星` | Google Web / AAS / PMO | 2026-12-24 |

---

## 2. Core Literature, Identifiers, and Reading Scope

| Topic | Reference | DOI / arXiv / Venue | Actual Reading Scope | Direct Relevance to Round 04 |
|---|---|---|---|---|
| Foundational evection & circumbinary theory | **Touma & Wisdom (1998)**, *AJ*, 115, 1653; **Xu & Lai (2016)**, *MNRAS*, 459, 2925 | `10.1086/300312`; `10.1093/mnras/stw863` (`arXiv:1602.02096`) | Full HTML of Xu & Lai (Eqs. 1–63 verified in R3); Touma & Wisdom via abstract & cross-citation check | Singly averaged quadrupole evection Hamiltonian $K = \eta\Theta + \Theta^2 + \Theta\cos\theta$, adiabatic capture thresholds, and logarithmic separatrix period divergence |
| Failure of averaged evection models under neighboring perturbations | **Frouard, Fouchard & Vienne (2010, 2011)**, *A&A*, 515, A54 / 532, A44; **MNRAS (2026)** `stag1602` | `10.1051/0004-6361/200913830`; `10.1093/mnras/stag1602` | Abstract, introduction, and §2.3 non-Keplerian dynamics excerpts | Demonstrates that purely averaged analytical models miss additional dynamical perturbations and non-Keplerian distortions inside the evection zone; numerical surfaces of section / full integrations are required to verify resonant location and behavior |
| Breakdown of single averaging & Brown's Hamiltonian | **Luo, Katz & Dong (2016)**, *MNRAS*, 458, 3060; **Tremaine (2023)**, *MNRAS*, 522, 937; **Grishin (2024)**, *MNRAS*, 533, 497; **Lei & Grishin (2025)**, *MNRAS*, 540, 2422 | `arXiv:1601.04073`; `arXiv:2303.00790`; `arXiv:2405.05315`; `arXiv:2505.13780` (`10.1093/mnras/staf843`) | Abstracts, §1–2 introductions, and key scaling excerpts ($\epsilon_{\mathrm{SA}}$ and inner-period $\varepsilon_{22}$) | In mildly/low-hierarchy triples, not only outer-period terms ($\epsilon_{\mathrm{SA}}$) break double averaging, but nonlinear inner-orbit short-period variations ($\varepsilon_{22}$, Lei & Grishin 2025) also break single averaging |
| Circumbinary short-period forcing & mean-vs-osculating elements | **Lee & Peale (2006)**, *Icarus*, 184, 573; **Leung & Lee (2013)**, *ApJ*, 763, 107; **Bromley & Kenyon (2015)**, *ApJ*, 806, 98; **Bromley & Kenyon (2020)**, *AJ*, 161, 31 | `arXiv:1503.03876v3`; `arXiv:2011.13376v1` | **Full HTML read** of `arXiv:2011.13376v1` §I–III.4, Eqs. (1)–(14), Figs. 1–6 | Explicitly separates guiding-center radius $R_g$, free eccentricity $e_{\mathrm{free}}$, and synodic forced modes ($C_k, D_k$) around circular/eccentric binaries; proves raw osculating Keplerian elements near $R_g \sim 2.5\text{–}3.0\,a_b$ carry $\sim 1\%$ guiding-center error and $\sim 0.01\text{–}0.04$ spurious free eccentricity, with prominent resonance spikes at the 5:1 commensurability ($2.92\,a_b$) |
| Circumbinary forced eccentricity & MMR overlap ejection | **Moriwaki & Nakagawa (2004)**, *ApJ*, 609, 1065; **Mudryk & Wu (2006)**, *ApJ*, 639, 423; **Holman & Wiegert (1999)**, *AJ*, 117, 621; **Lubow (2022)**, *MNRAS*, 516, 5446 | `arXiv:astro-ph/0409248`; `arXiv:astro-ph/0504493`; `arXiv:2209.06307v1` | Abstracts and analytical formula excerpts ($j:1$ sub-resonance overlap & forced eccentricity) | Overlap of $j:1$ binary mean-motion resonances (e.g., 4:1 at $2.52\,a_b$, 5:1 at $2.92\,a_b$) drives chaotic diffusion and strongly phase-dependent ejection times near the binary instability edge |
| Dissipative resonance locking & overstable librations | **Goldreich & Schlichting (2014)**, *AJ*, 147, 32; **Deck & Batygin (2015)**, *ApJ*, 810, 119; **Delisle et al. (2015)**, *A&A*, 579, A128; **Xu & Lai (2017)**, *MNRAS*, 468, 3223; **Xu, Lai & Morbidelli (2018)**, *MNRAS*, 481, 1538; **Lin, Liu & Zheng (2025)** | `arXiv:1308.4688`; `arXiv:1503.05953`; `arXiv:1611.08605`; `arXiv:1805.07501`; `arXiv:2501.12650v2` | Abstracts and stability characteristic-polynomial excerpts | In semi-major-axis-coupled MMRs, damped equilibria can destabilize via Hopf/overstable bifurcations before vanishing; thus our 2D fixed-$a_p$ damped evection system requires independent fixed-point branch coalescence and Jacobian eigenvalue verification |
| Tidal/dissipative evection & quasi-resonance limit cycles | **Ćuk & Stewart (2012)**, *Science*, 338, 1047; **Wisdom & Tian (2015)**, *Icarus*, 256, 138; **Ward, Canup & Rufu (2020)**, *JGR Planets*, 125; **Rufu & Canup (2020)**, *JGR Planets*, 125 | `arXiv:2008.02968v1`; `PMC7545365` | Abstracts, introductions, and tidal evolution excerpts | Under strong dissipation, evection can transition into quasi-resonant limit cycles or unlock early during finite-rate migration rather than strictly at a static equilibrium threshold |
| Chinese celestial mechanics & circumbinary studies | **Liu, L. (2025)**, *Acta Astron. Sin.*, 66(1); **Gong, Y.-X. & Ji, J.-H. (2017)**, PMO/*AJ*; **Xin, Y. et al. (2023)**, *Acta Astron. Sin.* | `10.15940/j.cnki.0001-5245.2025.01.011`; `pmo.cas.cn/xwzx/twkx/201711/t20171101_4882836.html` | Abstracts, tables of contents, and PMO release text | Liu's non-singular quasi-mean element formalism emphasizes separating short-period terms from mean elements under strong perturbations; Gong & Ji analyze circumbinary resonance capture and scattering near the inner instability zone |

---

## 3. Strongest Competing Alternative Explanations for `B3_heavy_A6_e050`

Before proposing any geometric validity boundary, the literature mandates testing and isolating **six competing hypotheses** in strict order:

1. **H1 (Unmatched Phase / Sample-Size Discrepancy)**: Round 03 compared 256 averaged phases (`190/256`) against 16 different four-body phases (`0/16`). Exact phase-by-phase pairing on the recovered 16 slow phases $\theta_0$ must come first.
2. **H2 (Osculating vs Mean Element Initialization Bias, Bromley & Kenyon 2020)**: At the `B3_heavy_A6_e050` start $a_p/a_{b0} \approx 2.46$, raw osculating Keplerian initialization $(a_{p,\mathrm{res}}, e_0)$ introduces a $\sim 1\%$ guiding-center shift $R_g \neq a_{\mathrm{Kep}}$ and a fast-phase-dependent synodic free-eccentricity kick $\Delta e_{\mathrm{syn}} \sim 0.02\text{–}0.05$, potentially inflating $e_{\mathrm{free}}$ far beyond $0.5\,e_{\mathrm{scale}}$ or shifting initial states into different resonance regions.
3. **H3 (Free-Precession Calibration & Detuning Drift Mismatch)**: Round 03's single perturber-off `t=300 yr, e_cal=0.05` FFT yielded `ab_hex_scale = 0.98531`. Residual calibration error or unmodeled outer-perturber frequency shifts could displace the true 4-body resonance outside the intended $\eta \in [+3, -10]$ window or alter the actual detuning rate $|\dot{\delta}|$.
4. **H4 (Classification, Cadence, or Integrator Convergence Error)**: Round 03 used `n_out=500`, `whfast_dt=5e-4`, and `kick_dt_yr`, with 1/3 disruptions flagged `captured_before_disruption=True`. Insufficient cadence, step size during close passages, or window length could misclassify captures as passages or trigger spurious numerical disruption.
5. **H5 (Higher-Order Static Binary Precession)**: At $a_b/a_p \approx 0.35\text{–}0.40$, hexadecapole ($(a_b/a_p)^4$) and higher-order $(1-e^2)$-dependent precession terms modify both the resonance location and nonlinear separatrix curvature / adiabaticity beyond the pure quadrupole formula.
6. **H6 (Circumbinary Short-Period Forcing & Nearby 4:1 / 5:1 Binary MMRs, Mudryk & Wu 2006 / Bromley & Kenyon 2020)**: During `B3_heavy_A6_e050` shrinkage, $a_p/a_b$ sweeps from `2.46` directly across the **4:1 binary MMR (`2.520`)**, the evection resonance (`2.83`), and the **5:1 binary MMR (`2.924`)**. Even after exact mean-element matching and detuning calibration, 4:1 / 5:1 MMR kicks and resonance overlap can physically pump eccentricity, spoil capture, or eject the planet.

---

## 4. Remaining Evidence Gaps

1. **No phase-paired error-attribution study exists for circumbinary evection capture**: While Xu & Lai (2016), Bromley & Kenyon (2020), and Mudryk & Wu (2006) treat averaged evection, mean-vs-osculating circumbinary elements, and binary MMR overlap separately, no study quantitatively decomposes how much of an averaged-vs-4-body capture gap arises from initialization, calibration, numerics, classification, higher-order precession, versus 4:1/5:1 MMR interference.
2. **Rigorous bifurcation & stability analysis of 2D damped evection**: Existing dissipative-resonance stability theory (Goldreich & Schlichting 2014 et al.) focuses on 3D semi-major-axis-coupled MMRs (exhibiting overstable Hopf bifurcations). The fixed-$a_p$ 2D damped evection system requires an independent derivation of fixed-point branch coalescence, Jacobian eigenvalues, finite-$e$ vs $e\to 0$ limits, and finite-sweep unlocking behavior.
