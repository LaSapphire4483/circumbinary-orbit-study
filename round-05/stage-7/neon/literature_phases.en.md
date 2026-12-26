# Round 05 Stage 7 (Part 2: Multi-Phase Study) | Literature & Counterexample Review (English Edition, Neon Independent)

- **Version**: `v1.0-r5s7-p2-lit`
- **Timestamp (Perth)**: `2026-12-26 21:18 AWST` (UTC+08:00)
- **Synchronized Chinese Edition**: [literature_phases.zh.md](literature_phases.zh.md)
- **Prerequisite Seal Verified**: Part 1 (`1A` + `1B`) verdicts and evidence sealed locally at commit `47a676b` (`seal_p1_final.txt` 50/50 OK).

---

## 1. Relevant Dynamical Literature

Part 2 addresses one focused scientific question: **When the initial orbital phase is changed, does weakening the inner binary `11:2` term (`[11:2](2)`) still delay outer evection unlock? On which phases is the change tiny, reversed, or undecidable before run end?** Three lines of celestial-mechanics literature directly frame this question:

1. **Evection Resonance Capture and Eccentricity Excitation in Circumbinary Systems**
   - **Touma & Wisdom (1998)** established the canonical evection resonance ($\dot{\varpi}_p \approx n_{\mathrm{out}}$, resonant angle $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$) for secular–orbital eccentricity pumping.
   - **Xu & Lai (2016, MNRAS 459, 2925)** derived the doubly-averaged quadrupole Hamiltonian for circumbinary planets around shrinking binaries, showing structural equivalence to a second-order mean-motion resonance (MMR) and deriving the adiabatic capture timescale $T_{\min}$. Crucially, doubly averaging over fast longitudes $(\lambda_p, \lambda_b)$ omits higher-order inner-binary MMR harmonics such as `[11:2](2)` and `[10:2](2)`, leaving open how inner-MMR coupling modifies evection escape.
   - **Spalding, Batygin & Adams (2016)** likewise demonstrated that evection-driven eccentricity growth destabilizes migrating orbits sensitively depending on background perturbations.

2. **Non-Adiabatic Separatrix Crossing and Phase-Dependent Impulsive Kicks**
   - **Borderies & Goldreich (1984)** and **Batygin (2015, MNRAS 451, 2589)** proved that when a system with finite action/eccentricity crosses a resonant separatrix, adiabatic invariance breaks down and crossing becomes **probabilistic and phase-sensitive**, delivering an impulsive jump whose sign and magnitude depend on the resonant angle at encounter even without permanent capture.
   - Applied to our shrinking-binary sweep across `[11:2](2)`, both the inner resonant angle $\psi_{11:2} = 11\lambda_p - 2\lambda_b - 9\varpi_p$ and the instantaneous evection libration phase/amplitude at entry govern the kick vector—meaning uniform response across all initial phases should NOT be assumed a priori.

3. **Resonance Overlap and Phase-Induced Spread in Instability Times**
   - **Mudryk & Wu (2006, ApJ 639, 423)** showed that near binary resonance-overlap boundaries, varying **only the initial orbital phase** spreads planet ejection times over nearly two orders of magnitude (`50–4,000` binary orbits) depending on whether libration carries the orbit into overlapping sub-resonances.
   - **Quarles et al. (2021)** similarly documented strong initial mean-anomaly dependence of MMR-driven eccentricity excitation and escape times in hierarchical systems.

---

## 2. Known Counterexamples & Failure Modes (Through Stage 7 Part 1)

Four empirical counterexamples and constraints from prior stages directly inform Part 2:

1. **Very Late Unlock Counterexample (Stage 6 Cross-Review & Stage 7 Part 1A Confirmed)**:
   - Even on calibration Phase `7`, removing `[11:2](2)` does **not permanently lock** evection: Part 1A.2 confirmed at both `tol12` and `tol13` that once reaching seg `1,488` (`e_p ≈ 0.30–0.43`), `off` unlocks cleanly at `23,118–23,121 yr` with zero guard hits and identical canonical/physical velocity circulation.
   - Simultaneously, Part 1A.1/1A.3 showed **long-range chaotic arrival sensitivity**: a `6.9×10⁻¹¹ AU` micro-perturbation at seg `1,231` flips whether `off` hits that late escape corridor before `23,245.27 yr`.
2. **Pre-Intervention Phase Heterogeneity (Stages 2–4)**:
   - Across `V1`'s 16 initial phases, some phases may never capture into evection, unlock before seg `1,230` (`19,061 yr`), or remain locked in `base` past `23,245.27 yr` (right-censored). Pooling ineligible or censored phases with eligible ones would distort statistics; they must be strictly separated.
3. **Physical Possibility of Null/Tiny or Reversed Responses**:
   - Because resonant kicks are signed and high-$e$ trajectories are chaotic, removing `[11:2](2)` on a particular phase could yield negligible change (`|Δt| < 300 yr`) or even **accelerate unlock (`Δt < 0`, reversal)** if `[11:2](2)` happened to steer `base` away from an earlier separatrix lobe or if removing it shifts phase into another destabilizing channel.
4. **Integrator Noise Lesson from Part 1A**:
   - Part 1A revealed that 20D variational finite differences triggered `1.85M–2.53M` step rejections at `rtol = 1e-13`. Part 2 therefore uses pure **16D physical integration** (`use_var_20d=0`) across both `1e-12` and `1e-13`, logging guard hits, accepted/rejected steps, binary phase drift, and censoring bounds.

---

## 3. Design Implications for Part 2 Pre-Registration

These findings directly shape [preregistration_phases.en.md](preregistration_phases.en.md):
- Replace binary "permanent lock" language with **paired unlock delay $\Delta t = t_{\mathrm{unlock}}(\text{arm}) - t_{\mathrm{unlock}}(\text{base})$** plus exact right/left censoring bounds;
- Screen all 16 `V1` phases on `0 → 1,230` first, keep primary `p0, p15` (own histories + Codex Stage 5 `32000/64000` archives + separate full-run `0 → 1,500`), expand across `[1–6, 8–14]` in predetermined order, keep `p7` calibration-only, and keep **`U1–U3` strictly untouched**;
- Use five arms (`base`, `w=0.5`, `w=0`, equal-amplitude off-resonant `sham`, neighboring `ctrl_10to2_w0`) × two tolerances (`1e-12, 1e-13`) to separate genuine resonant `[11:2](2)` causality from generic perturbation reshuffling.
