# Stage 2 A · Can distinct orbits satisfy the same short-window observations?

**Sealed draft for the project owner.** The label 4.3 AU identifies the known case. Here the external body is absent and the binary is fixed. The separate 4.0 AU validation is reported independently.

## Result

For nominal e = 0.225, target guiding radius 0.30943056676 AU and circular binary separation 0.099606 AU, the old short-window definition admits two distinct numerical solutions. They persist when sampling times are reached by adaptive integration and the initial matching residual is reduced from the previous tolerance of 5×10⁻⁵ to below 10⁻¹². Their Jacobi energies differ. **The old finite-window observables do not uniquely specify a physical trajectory in this example.** No multiplicity at identical long-term elements has been established.

Both starting guesses are from the exchanged review. The table uses 801 matching samples and 144 yr IAS15 integrations. Energy denotes the specific rotating-frame quantity E − nᵦ Lz in AU²/yr².

| Seed provenance | Initial radius AU | Initial radial speed AU/yr | Jacobi energy | Precession rad/yr | Long-window eccentricity proxy |
|---|---:|---:|---:|---:|---:|
| Stage 1 Neon start | 0.249832 | −1.707269 | −749.4865 | 0.747366 | 0.233707 |
| Stage 1 Codex start | 0.248909 | −2.074466 | −748.9482 | 0.656984 | 0.239011 |

## Criteria

A1 gives a radial-speed difference of 0.36720 AU/yr and a precession difference of 0.09038 rad/yr for the 0.225 solutions, above 0.1 and 0.04 respectively. The 0.175 control has a radial-speed gap below 0.01 AU/yr. Both 401 and 801 samples meet the criteria.

A2 tests the dual role of instantaneous starting radius in estimating the period and the de-rotation speed. Substituting the target radius in both places makes both seeds converge to the same neighborhood as predicted. The single replacements are diagnostics.

| Modification at target e = 0.225 | Radial speed gap AU/yr | Precession gap rad/yr |
|---|---:|---:|
| Original instantaneous radius | 0.36720 | 0.09038 |
| Only the duration changed | 0.36002 | 0.08201 |
| Only the de-rotation rate changed | <10⁻⁹ | <10⁻⁹ |
| Both changed | <10⁻⁹ | <10⁻⁹ |

The old de-rotation rate scales as r to the power −7/2 times a higher-order correction. Its values are about 1.61 and 1.63 rad/yr for the original pair, compared with about 0.744 using the target radius. Rotating the same eccentricity vector at different rates alters its short-window vector mean. This can change which orbit the solver selects. Changing that rate alone merged the solutions from these two guesses. Other solutions have not been excluded. Neither uniqueness nor superior physical accuracy follows. With both changes the long-window guiding-radius proxy is about 0.31029 AU, still offset from the target.

## Numerical checks and causal scope

All 32 fits met tolerance. The 64 follow-up integrations include repeated measurements. The largest residual was below 2.82×10⁻¹³, with maximum initial radial-speed change about 1.43×10⁻⁸ AU/yr when doubling samples. Largest cross-integrator precession difference was about 5.73×10⁻⁵ rad/yr, half-window difference about 1.16×10⁻⁵, and relative Jacobi range 7.74×10⁻⁷. These all met the protocol limits. Numerical energy drift was much smaller than the separation between the two solutions.

Exploratory diagnostics show inner 11:2 angular spans of about 255° and 93° on the original pair, trimming one year at either end. With both substitutions the angle circulates through about 46 turns. This demonstrates changes of the actual starts under re-calibration. Isolating a physical contribution of 11:2 would require controlled Hamiltonian comparisons or matching long-window actions. Do not retrofit these substitutes to the frozen validation point.

## Verification

See protocol.en.md, src/match.py, outputs/matches.csv, outputs/rates.csv, outputs/contrast.csv and outputs/check.log. The literature scope is inherited from the primary texts by Leung & Lee, Bromley & Kenyon, Mardling and Xu & Lai documented in notes/stage1-sources.md. The first five OpenAlex results per English and Chinese query from Perth 25 December 2026 appear in notes/search.json. New metadata hits were not used as evidence. Codex performed these computations and wrote this draft. No priority claim.

![Radial speeds and precession rates for the two starting guesses](outputs/matching.png)
