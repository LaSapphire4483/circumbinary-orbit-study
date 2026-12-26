# Round 05 Stage 8 (Part 2: Strength Response & Neighbouring-Harmonic Competition) | Literature & Counterexample Review (English Edition, Neon Independent)

- **Version**: `v1.0-r5s8-p2-lit`
- **Timestamp (Perth)**: `2026-12-26 23:12 AWST` (UTC+08:00)
- **Synchronized Chinese Edition**: [literature_strength_competition.zh.md](literature_strength_competition.zh.md)
- **Prerequisite Seal Verified**: Part 1 (`1A` + `1B`) passed all gates and was sealed locally at commit `bc8dda9` (`seal_p1_final.txt` 52/52 OK). `V1` only; reserved **`U1–U3` remain strictly sealed**.

---

## 1. Original Literature Context

Part 2 investigates two coupled dynamical questions: (i) **When the retained fraction $w_{11} \in [0, 1]$ of the inner-binary `11:2` term is varied finely, does outer evection unlock delay vary monotonically with a reproducible threshold interval, or exhibit plateaus, reversals, and non-monotone chaotic jumps?** and (ii) **Within the equal-mass binary $m = 2$ multipole family, do the immediate neighbours `10:2` (the leading $m = 2$ harmonic of `5:1`) and `12:2` (the leading $m = 2$ harmonic of `6:1`) compete, substitute, or overlap nonlinearly with `11:2`?** Key original sources:

1. **Chirikov Overlap Criterion and High-Order Circumbinary Resonance Widths**
   - **Chirikov (1979, Physics Reports 52, 263)** and **Wisdom (1980, AJ 85, 1122)** formulated the resonance-overlap criterion: global chaos emerges when the sum of adjacent resonant half-widths $\Delta a_1 + \Delta a_2$ approaches their separation $|a_1 - a_2|$ ($S = (\Delta a_1 + \Delta a_2)/|a_1 - a_2| \gtrsim 1$). In the pendulum approximation, the separatrix semi-major axis half-width of harmonic $k$ scales with square root of amplitude, $\Delta a_k / a = \sqrt{(16/3)\,|A_k(e,\alpha)|} \propto \sqrt{w_k}$.
   - **Mardling (2013, MNRAS 435, 2187)** and **Sutherland & Kratter (2019, MNRAS 487, 3288)** analyzed high-order circumbinary resonances; Sutherland & Kratter explicitly noted that the ninth-order **`11:2`** resonance sits directly between the **`5:1` (`10:2`)** and **`6:1` (`12:2`)** binary resonances, with rapidly growing eccentricity-dependent widths that interact with binary-driven secular eccentricity oscillations.

2. **Sub-Resonance Overlap, Fractal Stability Borders, and Non-Monotone Sensitivity**
   - **Mudryk & Wu (2006, ApJ 639, 423)** showed that equal-mass binary instability boundaries are jagged in eccentricity and orbital phase due to sub-resonance overlap, producing multi-order-of-magnitude swings in escape times.
   - **Popova & Shevchenko (2012, 2013)** and **Shevchenko (2015, ApJ 799, 8)** demonstrated fractal borders of circumbinary chaotic zones—implying that sweeping a harmonic weight $w$ over a finite horizon need not be monotone, and a single jump cannot by itself establish a physical critical point.

3. **Distinguishing Genuine Libration/Overlap from Mere Harmonic Perturbation**
   - **Lari, Saillenfest & Grassi (2024, Cel. Mech. Dyn. Astron. 136, 24)** and **Hadden & Tamayo (2024, arXiv:2410.21748)** emphasize that transient angle excursions or trajectory shifts under harmonic removal do not prove resonant capture or overlap without direct evidence of sustained angular libration $\psi_k$, frequency detuning $\dot{\psi}_k$, analytic widths $\Delta a_k$, and residence times.

---

## 2. Purposive Counterexamples Motivating Stage 8 Part 2

Our three target `V1` phases—**Phases `1`, `6`, and `9`**—are **purposively selected** (never interpreted as natural prevalence) to probe three distinct Stage 7/8 anomalies:
1. **Phase `1` (Neighbour Mimicry)**: In Stage 7 (`tol12`), removing neighbouring `10:2` yielded `> +2,262.5 yr` delay—exceeding target `11:2` removal's exact `+1,968.1 yr` (which unlocked late at seg `1,481`). Full `2×2` factorial competition at validated `L = 20` is required to test additivity vs genuine interaction.
2. **Phase `6` (Spatial Order Sensitivity)**: Stage 8 Part 1 proved that on seg `1,451 → 1,467`, raising spatial order `L = 6 → 8..20` (`~10⁻⁴` amplitude) alone shifted unlock 4 segments (`61.99 yr`) earlier under an exact `0.0`-diff common driver; Part 2 runs at validated `L = 20` and compares `L = 6` vs `L = 20` separately from seg `1,230`.
3. **Phase `9` (Sham Lock in Codex & Mixed Neighbour Sign in Neon)**: Codex's non-target sham stayed locked on Phase `9`, whereas Neon's `w = 0.5` gave moderate delay (`+620/+775 yr`) and `ctrl_10to2_w0` reversed (`-682/-697 yr`).
4. **Coarse Weight Grid & Censoring in Factorials**: Three weights (`0, 0.5, 1`) in Stage 7 cannot distinguish a smooth curve, a true threshold, or chaotic scatter; and right-censoring at `23,245.27 yr` requires reporting one-sided bounds, half-strength companion cells (`w_11 = 0.5`), and explicitly window-limited Restricted Time Locked (`RTL`) interactions.
