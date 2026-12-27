# Round 05 Stage 9 Part 2 Literature Review & Counterexample Framework: Intervention Timing Sensitivity and Resonance Overlap

**Researcher**: Neon (Independent Principal Investigator)  
**Task Brief**: `TASK-05-09.en.md` (Part 2, Phase 9 of `V1` only; `U1–U3` strictly sealed)

---

## 1. Key Literature Synthesis

### 1.1 Separatrix-Crossing Phase Sensitivity and Timing-Dependent Sign Reversal
- **Cary, Escande & Tennyson (1986, *Phys. Rev. A* 34, 4256; *Phys. Rev. Lett.* 56, 2117)** and **Neishtadt (1986, *Fiz. Plazmy* 12, 992)** showed that in slowly varying Hamiltonian systems, the jump in adiabatic invariant and capture/escape outcome at a separatrix crossing depend sensitively on the **fast phase at separatrix arrival**, with sequential crossings displaying exponential sensitivity to upstream phase accumulation (**Cary & Skodje 1988, *PRL* 61, 1795**).
- Applied to `p09`, removing `10:2` (`5:1`) far upstream (`seg 1,230`, ~2,400 yr before baseline lock loss) alters the non-resonant forced eccentricity and phase history accumulated before encountering the `11:2` separatrix, whereas removing the identical harmonic locally (`seg 1,381`, ~62 yr before loss) perturbs only the local separatrix escape flux. Consequently, early and late application of the same harmonic removal can plausibly produce **opposite signs** (acceleration vs delay/avoidance).

### 1.2 Abrupt Canonical Switching vs Smooth Adiabatic Ramping
- Under a canonical modification $H = H_0 + H_{\mathrm{mod}}(q, p, t)$, holding $(q, p)$ fixed across an abrupt switch imparts an instantaneous physical velocity jump $\Delta\mathbf{v} = \partial H_{\mathrm{mod}}/\partial\mathbf{p}$. Part 1 measured $|\Delta\mathbf{v}|/|\mathbf{v}| \approx 1.09 \times 10^{-3}$ for `p09 no10` at `seg 1,381` ($\Delta e = -1.35 \times 10^{-3}$, $\Delta\theta = -0.74^\circ$).
- Comparing an abrupt switch against a smooth $C^1$ one-segment ramp (`~15.5 yr`, ~280 binary orbits, $\Delta\mathbf{v}(t_0) = 0$) and an amplitude-matched detuned switching control (`sham`) directly separates impulsive switching kicks from genuine resonant dynamics.

### 1.3 Resonance Overlap (Chirikov Criterion), Validity Boundaries, and Counterexamples
- **Chirikov (1979, *Phys. Rep.* 52, 263)** and **Wisdom (1980, *AJ* 85, 1122)** linked adjacent resonance overlap ($S \ge 1$) to global chaos, extended to binaries and eccentric planets by **Mudryk & Wu (2006, *ApJ* 639, 423)** and **Hadden & Lithwick (2018, *AJ* 156, 95)**.
- Three crucial literature counterexamples bound any overlap claim:
  1. **Bounded chaos (Murray 1992; Gladman 1993; Tsiganis et al. 2002)**: $S > 1$ does not guarantee rapid escape or lock loss; orbits can remain stably locked inside a bounded chaotic layer.
  2. **Strong single resonances in equal-mass binaries (Morais & Giuppone 2012, *MNRAS* 424, 52)**: For $\mu \sim 1$ binaries, a single resonance coupled with secular evection forcing can drive instability without requiring overlap with adjacent MMRs.
  3. **Retained vs bare resonance widths**: In the single-harmonic pendulum approximation, a harmonic retained at weight $w_k$ has nominal half-width scaled by $\sqrt{w_k}$; a removed harmonic ($w_k = 0$) has strictly zero retained width and cannot be assigned its unmodified (bare) width as evidence of physical overlap.

---

## 2. Pre-Registered Falsification & Counterexample Criteria

1. **Counterexample A (Refuting Switch-Timing Sign Reversal)**:
   - If extended tracking to edge `1,500` across starts `1230, 1300, 1360, 1381` fails to yield **both-tolerance-consistent, identifiable opposite signs** for `no10 - base` between early and late starts, **no sign reversal may be claimed**.
   - If a 1-segment smooth $C^1$ ramp eliminates the early/late contrast, or if amplitude-matched detuned switching controls (`sham`) reproduce the same directional contrast, the effect must be attributed (in whole or in part) to impulsive switching rather than resonant `10:2` competition.
2. **Counterexample B (Refuting Transient Chirikov Overlap as Causal Trigger)**:
   - **Necessity refutation**: Under `no10`, `w_10 = 0` so the retained `10:2` half-width is strictly `0`; if `1230_no10` still unlocks (even earlier than baseline) while $S_{10,11}^{\mathrm{ret}} \ll 1$ and $S_{11,12}^{\mathrm{ret}} < 1$ prior to loss, then `10:2–11:2` overlap is **directly refuted as a necessary trigger**.
   - **Sufficiency refutation**: If non-unlocking controls (`no11`, `no10_half11`, `half11`) display equal or stronger pre-loss $S^{\mathrm{ret}} > 1$ episodes than unlocking trajectories, or if $S^{\mathrm{ret}} > 1$ occurs only **after** outer lock loss (or only as sub-week osculating spikes), then transient Chirikov overlap **must be rejected** as a causal explanation of lock loss.
