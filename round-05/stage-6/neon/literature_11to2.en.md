# Round 05 Stage 6 (Part 2) | Targeted Literature Audit on 11:2 Resonance Causality (English, Neon Independent)

- **Search Window (Perth Time)**: 2026-12-26 16:17–16:55 AWST (UTC+08:00)
- **Synchronized Chinese Version**: [literature_11to2.zh.md](literature_11to2.zh.md)
- **Reading Scope**: Bilingual Chinese + English searches (MNRAS, arXiv, NJU celestial mechanics archives, CAS conference abstracts); restricted to abstracts, tables of contents, open-access full-text excerpts, and first-principles formula verification.

---

## 1. Recorded Search Queries

| ID | Query | Language / Scope | Key Primary Sources & Contrary Mechanisms |
| :---: | :--- | :--- | :--- |
| `Q1` | `"Hansen coefficients" circumbinary mean motion resonance multipole expansion Mardling 2013` | EN / MNRAS & arXiv | Mardling (2013, MNRAS 435:2187) spherical-harmonic & Hansen expansions; Quillen et al. (2017) Pluto-Charon circumbinary MMR instabilities |
| `Q2` | `Mardling 2013 "Hansen" circumbinary mean motion resonance MNRAS` | EN / MNRAS | Sutherland & Kratter (2019, MNRAS 487:3288) high-order binary-planet resonance overlap; Lee & Peale (2006) quadrupole frequency shifts; Martin & Fitzmaurice (2022, MNRAS 512:602) |
| `Q3` | `Xu Lai 2016 "evection resonance" circumbinary OR Touma Wisdom 1998 "evection"` | EN / MNRAS & arXiv | Touma & Wisdom (1998) lunar evection resonance; Xu & Lai (2016, MNRAS 459:2925) circumbinary evection resonance Hamiltonian theory; Xu & Lai (2019/2021) ivection |
| `Q4` | `"osculating elements" "canonical" momentum dependent perturbing potential N-body symplectic resonant harmonic isolation` | EN / MNRAS & arXiv | Pichierri & Morbidelli (2020, MNRAS 494:4950) **secondary resonances** between synodic and libration frequencies; Amato et al. (2018); Lara et al. (2013) |
| `Q5` | `"secondary resonances" OR "homoclinic" chaos evection resonance separatrix planetary` | EN / MNRAS & arXiv | Tremaine (2023) & Brown (1936) second-order quadrupole-quadrupole coupling (Brown's Hamiltonian); Lei & Gong (2022), Huang & Lei (2024), Zhao et al. (2024) secondary resonances & bifurcations |
| `Q6` | `环双星行星 出差共振 平运动共振 混沌 文献` / `"天文学进展" OR "天文学报" "环双星" 行星 动力学 共振` / `"雷汉伦" OR "周济林" OR "季江徽"` | ZH / Chinese astronomy journals & NJU archives | Sun & Zhou (1998, J. Nanjing Univ.) symplectic global validity; Fu & Sun (1998/1999) near-integrable conservative maps & chaotic diffusion; Lei et al. (2022–2024) hierarchical secondary resonances |

---

## 2. Synthesis & Competing Physical Hypotheses

1. **Static `4.3 AU` Slice vs Contracting `4.0 AU` System**:
   - In Stage 3's static `4.3 AU` circular restricted 3-body slice (fixed Jacobi constant $C_J$), `11:2` phase splitting was rigorously verified (`43×–254×` above non-resonant references).
   - In the contracting `4.0 AU` 4-body system, the binary continuously shrinks ($a_b: 0.1004 \to 0.0967\,\mathrm{AU}$) while the planet is simultaneously locked in evection resonance ($\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$, $\langle\dot{\varpi}_p\rangle \approx n_{\mathrm{out}}$, $e_p \approx 0.17$–$0.24$), with $n_b/n_p \approx 5.3$–$5.8$ straddling `11:2` and neighboring `10:2`/`12:2`. Static phase splitting cannot be extrapolated to prove `11:2` drives late-time `4.0 AU` chaos or unlock.
2. **Single-Harmonic `[11:2](2)` Structure & Canonical Momentum Dependence**:
   - For an equal-mass circular binary ($m=0,2,4,\dots$), a single $k:2$ harmonic has resonant angle $\psi_{k:2} = k\lambda_p - 2\lambda_b - (k-2)\varpi_p$ and Hansen amplitude $X_k^{-(l+1),2}(e_p) \propto e_p^{|k-2|}$.
   - **Critical Canonical Requirement**: Because osculating $(a, e, M, \varpi)$ depend on BOTH $\mathbf{q}$ and $\mathbf{p}$, injecting $-\nabla_{\mathbf{q}} H_{11:2}$ alone while omitting $+\nabla_{\mathbf{p}} H_{11:2}$ in $\dot{\mathbf{q}}$ breaks Hamiltonian structure and violates Jacobi-constant conservation in the static limit. We therefore implement the **full canonical Hamilton's equations** $(\dot{\mathbf{q}} = \mathbf{p} + \Delta w\,\nabla_{\mathbf{p}} H_{\mathrm{target}},\; \dot{\mathbf{p}} = \mathbf{a}_{\mathrm{4body}} - \Delta w\,\nabla_{\mathbf{q}} H_{\mathrm{target}})$ using exact complex-step differentiation in C99 and validate it directly against static $C_J$ conservation and full-sum reconstruction.
3. **Three Explicit Contrary / Competing Mechanisms**:
   - **Contrary A (Multi-harmonic `m=2` web / neighboring `10:2`, `12:2`)**: Per Sutherland & Kratter (2019), overlapping high-order binary MMRs at $e \sim 0.2$ may generate chaos collectively; removing `[11:2](2)` alone may leave growth unchanged while removing the whole `m=2` family suppresses it.
   - **Contrary B (Secondary evection-libration resonances & separatrix homoclinic tangle)**: Per Pichierri & Morbidelli (2020) and Huang & Lei (2024), secondary resonances between synodic/short-period forcing and secular libration — or non-autonomous crossing of the evection separatrix — can generate chaos without any single high-order MMR driving it.
   - **Contrary C (Mildly hierarchical quadrupole-quadrupole coupling / Brown's Hamiltonian)**: Per Tremaine (2023), at $a_b/a_p \approx 0.32$, second-order coupling between binary and outer quadrupole terms can destabilize evection lock even if `[11:2](2)` is absent.
