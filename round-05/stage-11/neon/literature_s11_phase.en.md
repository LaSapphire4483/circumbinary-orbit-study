# Round 5 Stage 11 Part 2 Literature Review: Phase Sensitivity, Escape-Time Windows, and Impulsive Switching

- **Date (Perth)**: 2026-12-27 AWST (+0800)
- **Core Research Question**: Around edge `1300.5` of `V1` Phase 9 (`p09`), why does delaying an instantaneous `10:2` removal by only `~16.98 days` (`m = 0.500 → 0.503`) change the long-term verdict from censored `> 1500` to early unlocking at `1375` (`> 125` segments / `> 1,937 yr` lower bound)? What distinct dynamical structures and counterexamples appear in Hamiltonian and celestial-mechanics literature?

## 1. Core Literature Context

1. **Escape Basins, Fractal Boundaries, and Chaotic Scattering Windows**
   - Hamiltonian escape and chaotic-scattering studies (Bleher, Grebogi, Ott & Brown 1988; Aguirre, Viana & Sanjuán 2009 *Rev. Mod. Phys.*; Zotos 2015 *arXiv:1505.03968*, *arXiv:1511.04889*; basin entropy in non-twist maps *Phys. Rev. E* 97, 012214 [2018] & *PMC10453735*; noise-activated escape *arXiv:2110.07284*) identify three distinguishable local structures along a 1D parameter cut near a chaotic saddle or sticky KAM layer:
     - **Single continuous locked/smooth interval**: trajectories inside a coherent stability pocket remain uniformly locked (or show smooth monotone crossing times) across an entire contiguous interval;
     - **Multiple disjoint windows / alternating bands**: a 1D cut intersecting folded stable manifolds or fast resonant phase nodes produces alternating locked and fast-unlocking intervals separated by sharp cliffs;
     - **Isolated numerically unresolved outliers**: knife-edge trajectories sensitive to `O(10⁻⁹)` FP64 roundoff (as diagnosed for `ramp010_m050` in Part 1).
2. **Impulsive Velocity Kicks vs Short/Multi-Orbit Smooth Tapers Near a Separatrix**
   - Adiabatic separatrix-crossing theory (Henrard 1982; Neishtadt 1986; Cary, Escande & Tennyson 1986) and modern MMR phase-space analyses (Malhotra review; *arXiv:1211.3078*; *arXiv:2410.21748*; *Phys. Rev. Accel. Beams* 27, 124001 [2024]) separate three distinct perturbation regimes at edge `1300.5` (where binary period $P_b \approx 7.83$ d, planet period $P_p \approx 43.3$ d, and $\psi_{10}$ circulation period $\approx 41$ d):
     - **Instantaneous step ($w = 0$)**: introduces a discrete physical velocity jump $\Delta\mathbf{v} = \partial H_{\mathrm{mod}}/\partial \mathbf{p}|_{t_m}$ oscillating on the fast orbital/resonant timescale;
     - **Binary-orbit smooth taper ($w = 0.002$ seg $\approx 11.3$ d $\approx 1.45\,P_b$, $0.26\,P_p$)**: eliminates $\Delta\mathbf{v} \equiv 0$ and averages binary phase while staying localized at the planet's orbital phase near $t_m$;
     - **Multi-orbit smooth taper ($w = 0.02$ seg $\approx 113$ d $\approx 2.6\,P_p$)**: eliminates $\Delta\mathbf{v} \equiv 0$ and averages fast planetary/resonant phases, isolating the slow removal epoch.
3. **Co-Variation Along a Single Orbit & Counterexample Discipline**
   - Shifting switch time $t_m$ along one non-autonomous trajectory co-varies $\lambda_p$, $\lambda_b$, $\varpi_p$, $\psi_{10}$, $\psi_{11}$, and osculating $(a, e)$. Stage 10 already found a similar-$\psi_{10}$, opposite-outcome pair (`step_m025` at $\psi_{10} = -9.7^\circ$ locked `> 1500` vs `step_m100` at $\psi_{10} = -8.8^\circ$ crossing at `1417`). Part 2 therefore explicitly tests (a) fine interval topology, (b) $\Delta\mathbf{v}$ vs localized phase vs multi-orbit smooth controls, and (c) `±1` planet-orbit (`~42.5 d`) phase-recurrence counterexamples.

## 2. Key References
- Bleher, S., Grebogi, C., Ott, E., & Brown, R. (1988), *Phys. Rev. A*, 38, 930.
- Henrard, J. (1982), *Celest. Mech.*, 27, 3; Neishtadt, A. I. (1986), *Sov. J. Plasma Phys.*, 12, 568; Cary, J. R., Escande, D. F., & Tennyson, J. L. (1986), *Phys. Rev. A*, 34, 4256.
- Aguirre, J., Viana, R. L., & Sanjuán, M. A. F. (2009), *Rev. Mod. Phys.*, 81, 333–386.
- Zotos, E. E. (2015), *arXiv:1505.03968* & *arXiv:1511.04889*.
- Mugnaine, M. et al. (2018/2023), *Phys. Rev. E* 97, 012214 & *PMC10453735*.
- Seoane, J. M. & Sanjuán, M. A. F. (2021), *arXiv:2110.07284*.
- MMR phase-space & separatrix framework: *arXiv:1211.3078*; *arXiv:2410.21748*; Malhotra review.
