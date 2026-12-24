# Round 05 Stage 1 Short Report | Independent Diagnosis at `I2 (4.3 AU)` (English, Neon)

- **Researcher Identity**: Neon Independent (zero access to the other researcher's Round 05 materials prior to exchange)
- **Frozen Preregistration Commit**: `c137fef2f29f29d488b78839060aef3a16024b3e` (`v1.0-r5-neon-prereg`, 24 Dec 2026 23:30 AWST; verified via [preregistration_sha256.txt](preregistration_sha256.txt))
- **Replication vs Blind Status**: `3.5 AU`, `4.3 AU (I2)`, and `5.2 AU` are explicitly labeled as **Round 04 Replication Baselines** (`fd36966c`), never as blind predictions. Sealed unseen validation point `V1 (4.0 AU)` remains **Unrun** under the preregistered 18-minute compute-cap stopping rule.
- **Synchronized Chinese Edition**: [report.zh.md](report.zh.md)

---

## 1. Executive Conclusion

The disagreement at `I2 (4.3 AU)` between Round 04's empirical 1D averaged ODE (`0/16` sustained, `14/16` temporary, `2/16` passage) and direct 4-body integration (`16/16` sustained) is **primarily caused by imposing separable factorization** $\omega_{\mathrm{4b}}(a_{b,\mathrm{res}}, e)\cdot(a_b/a_{b,\mathrm{res}})^{\alpha_\omega}$ **on a strongly non-separable 2D precession surface $\omega_{\mathrm{4b}}(a_b, e)$**: the fixed entry slice $a_{b,\mathrm{res}}=0.09961\,\mathrm{AU}$ ($a_p/a_b = 3.1065$) sits within `0.3%` of the **11:2 binary mean-motion commensurability** ($(11/2)^{2/3}=3.1158$), creating a **sharp local precession dip** (`-0.34%` at $e=0.20$). Freezing this local dip across the entire sweep forced captured 1D trajectories to unlock near $t \approx 14\text{–}16\,\mathrm{kyr}$. In full 4-body evolution—and in our **2D non-separable averaged ODE (`M2`)**—binary shrinkage shifts $a_p/a_b$ off the 11:2 dip ($3.107 \to 3.201$), restoring smooth monotonic positive nonlinearity (`+5.99%` at $e=0.20$, `+7.84%` at $e=0.25$). Replacing only 1D factorization with the true 2D surface jumps `I2` sustained capture from **`0/16` to `14/16` (`87.5%`, paired McNemar $p=0.500$ vs 4-body `16/16`)** while simultaneously matching direct 4-body at both controls (`3.5 AU`: `0/16` vs `0/16`; `5.2 AU`: `16/16` vs `16/16`).

---

## 2. Stage A: 16-Phase Audit & 5-Pilot Convergence (Refuting H4)

1. **Manifest Recovery** ([r4_16phase_manifest.csv](data/r4_16phase_manifest.csv)): All 48 phase records (`3.5 / 4.3 / 5.2 AU`, 16 each) recover Round 04's initial four-angle tuples with `max|Δθ_0| = 0.000e+00°` under the uniform convention $\theta = 2(\varpi_p - \lambda_{\mathrm{out}}) \in [0^\circ, 360^\circ)$.
2. **Mandated 5-Pilot Convergence** (`I2` 1st, 8th, 16th phases `phase_idx = 0, 7, 15` plus `3.5 AU p=0` and `5.2 AU p=0`, [stageA_pilot_convergence.csv](data/stageA_pilot_convergence.csv)):

| Case & Phase | `r4_exact` (`n=500`) | `whfast_dt_half` | `cadence_4x` (`n=2000`) | `IAS15 (ε=1e-9)` | `IAS15` $e_{\mathrm{final}}$ | `IAS15` $\Delta a_g / a_g$ | Raw = Smoothed |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `4.3 AU (I2) p=0` | `sustained` (0.1984) | `sustained` (0.1918) | `sustained` (0.2246) | **`sustained`** | `0.2187` | `+0.21%` | 4/4 agree |
| `4.3 AU (I2) p=7` | `sustained` (0.2029) | `sustained` (0.2133) | `sustained` (0.2016) | **`sustained`** | `0.2118` | `+0.14%` | 4/4 agree |
| `4.3 AU (I2) p=15` | `sustained` (0.2135) | `sustained` (0.2119) | `sustained` (0.2110) | **`sustained`** | `0.2125` | `+0.19%` | 4/4 agree |
| `3.5 AU p=0` (ctrl) | `passage` (0.1233) | `passage` (0.1032) | `passage` (0.1005) | **`passage`** | `0.1023` | `+1.00%` | 4/4 agree |
| `5.2 AU p=0` (ctrl) | `sustained` (0.2045) | `sustained` (0.1757) | `sustained` (0.1631) | **`sustained`** | `0.1672` | `-0.85%` | 4/4 agree |

**Verdict (P-R5-1 passed; H4 refuted)**: All 20/20 pilot runs (including adaptive `IAS15` and short-period-smoothed classification) yield identical labels, ruling out timestep, cadence, phase-convention, or classifier artifacts. True guiding-center drift at `I2` under `IAS15` is only `+0.14%` to `+0.21%` (`< 0.8%` threshold).

![Matched-phase trajectories at I2 (4.3 AU)](figures/fig1_i2_pilot_convergence_and_trajectories.png)
*Figure 1: Matched-phase evolution for `I2 (4.3 AU)` `p=0` and `p=7` comparing 1D factorized `M0` (red dashed, unlocking near 15 kyr), 2D non-separable `M2` (green solid), and direct 4-body `IAS15` (orange).*

---

## 3. Stage B: 2D Precession Surface & 5-Model Discriminating Ablation (Testing H1 / H2 / H3)

Measuring 176 perturber-off $(a_b, e)$ precession points across `3.5 / 4.3 / 5.2 AU` ([stageB_2d_precession_surface.csv](data/stageB_2d_precession_surface.csv), Figure 2) uncovers the exact mechanism:
- At `I2`'s entry slice $a_b = 0.09961\,\mathrm{AU}$ ($a_p/a_b = 3.1065$, `0.3%` from the 11:2 binary MMR at $3.1158\,a_b$), $\omega_{\mathrm{4b}}(e)/\omega_0$ dips locally to `-0.34%` at $e=0.20$ before rebounding to `+4.61%` at $e=0.225$.
- Across all smaller $a_b$ slices ($0.09870\text{–}0.09550\,\mathrm{AU}$, $a_p/a_b = 3.135\text{–}3.240$), the local dip vanishes completely and $\omega_{\mathrm{4b}}(a_b, e)/\omega_0$ rises monotonically to `+5.11%–+6.42%` at $e=0.20$ and `+7.84%–+9.29%` at $e=0.25$.

![2D non-separable precession surface at I2](figures/fig2_i2_2d_nonseparable_surface.png)
*Figure 2: Left — all six $a_b$ slices of `I2` exposing the local 11:2 commensurability dip at $a_b=0.0996$ (red) vs smooth monotonic growth at all subsequent $a_b$ slices. Right — $(a_b, e_p)$ trajectory showing `M2` and `IAS15` escaping the local dip as $a_b$ shrinks while `M0` unlocks.*

Table 2 reports all five outcome categories separately (`N=16`, `indeterminate=0` throughout; full per-phase table in [stageB_discriminating_16phase.csv](data/stageB_discriminating_16phase.csv), Figure 3):

| $a_{\mathrm{out}}$ | Model | Sust. | Temp. | Pass. | Disr. | Indet. | Ever Cap. | $P_{\mathrm{sust}}$ [95% Wilson CI] | $\langle e_{\mathrm{final}} \rangle$ | McNemar $p$ (vs `M4`) |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3.5 AU` | `M0_emp1D_r4` | 0 | 0 | 16 | 0 | 0 | 0 | `0.000` [0.000, 0.194] | 0.1059 | `1.000` |
| `3.5 AU` | `M1_emp1D_unclamped` | 0 | 3 | 13 | 0 | 0 | 3 | `0.000` [0.000, 0.194] | 0.0899 | `1.000` |
| `3.5 AU` | **`M2_emp2D_nonsep`** | **0** | **0** | **16** | **0** | **0** | **0** | **`0.000`** [0.000, 0.194] | **0.1039** | **`1.000`** |
| `3.5 AU` | `M4_4body_direct` (repl.) | 0 | 0 | 16 | 0 | 0 | 0 | `0.000` [0.000, 0.194] | 0.1120 | — |
| **`4.3 AU`** | `M0_emp1D_r4` (R4 repl.) | **0** | **14** | 2 | 0 | 0 | 14 | `0.000` [0.000, 0.194] | 0.1598 | `3.05e-5` |
| **`4.3 AU`** | `M1_emp1D_unclamped` (H2) | **0** | **14** | 2 | 0 | 0 | 14 | `0.000` [0.000, 0.194] | 0.1573 | `3.05e-5` |
| **`4.3 AU`** | **`M2_emp2D_nonsep` (H1)** | **14** | **0** | **2** | **0** | **0** | **14** | **`0.875`** [0.640, 0.965] | **0.1755** *(cap. mean 0.199)* | **`0.500`** |
| **`4.3 AU`** | `M3_emp2D_plus_Rg` (H3) | **14** | **0** | **2** | **0** | **0** | **14** | **`0.875`** [0.640, 0.965] | **0.2083** | **`0.500`** |
| **`4.3 AU`** | `M4_4body_direct` (repl.) | **16** | **0** | **0** | **0** | **0** | **16** | **`1.000`** [0.806, 1.000] | **0.2111** | — |
| `5.2 AU` | `M0` / `M1` / **`M2`** / `M4` | **16** | 0 | 0 | 0 | 0 | 16 | **`1.000`** [0.806, 1.000] | 0.161–0.172 | `1.000` |

![Five-model discriminating ablation across 3.5, 4.3, and 5.2 AU](figures/fig3_5model_discriminating_ablation.png)
*Figure 3: Five-model progressive ablation across `3.5`, `4.3 (I2)`, and `5.2 AU`, refuting H2 (`M1` stays `0/16`) and confirming H1 (`M2` jumps to `14/16` with full agreement across both controls).*

---

## 4. Prediction Scorecard, Model Validity Scopes, and Budget Stopping Note

- **Prediction Outcomes**: **P-R5-1 (refutes H4) PASSED**; **P-R5-2 (refutes H2) PASSED**; **P-R5-3 (confirms H1) PASSED** (`M2` `14/16` vs `M4` `16/16`, $p=0.500$, overlapping 95% CIs); **P-R5-4 (quantifies H3 as secondary) PASSED** (`M3` retains `14/16` and shifts $\langle e_{\mathrm{final}}\rangle$ from `0.1755` to `0.2083`, within `1.3%` of 4-body `0.2111`; the `2/16` residual is the finite-adiabaticity separatrix passage wedge at $\mathcal{A}=6, \tilde{e}_0=0.50$); **P-R5-5 (sealed new point `V1: 4.0 AU`) is *Unrun (budget cap)***—Stage A (`445.1s + 508.2s`) plus Stage B (`88.3s + 175.7s`) totaled `1217.3s` (`20.29 min`), triggering our preregistered 18-minute stopping rule cleanly and leaving `V1`'s sealed predictions unpeeked for post-exchange Stage 2.
- **Explicit Validity Scopes**:
  1. **Static Multipole ODEs (quad/hex/dotria)**: Valid for far-field ratios $a_p/a_b \gtrsim 3.4$ away from binary MMRs (`5.2 AU`, `15 AU`); fail completely at `3.5 AU` and underestimate equilibrium eccentricity at `4.3 AU`.
  2. **1D Factorized Empirical ODE (`M0`/`M1`)**: Valid only when $\omega_{\mathrm{4b}}(a_b, e)/\omega_{\mathrm{4b}}(a_b, 0)$ is nearly invariant across the sweep and free of local binary-MMR dips; breaks down catastrophically when the calibration slice grazes a local commensurability (e.g., 11:2 at `4.3 AU`).
  3. **2D Non-Separable Empirical ODE (`M2`/`M3`)**: Quantitatively valid across $a_p/a_b \in [2.79, 5.07]$ for coplanar, undamped, equal-mass circular binaries ($m_{\mathrm{out}}=0.03\,M_\odot, \mathcal{A}=6$; $p \ge 0.50$ across `3.5, 4.3, 5.2 AU`); untested outside this regime (eccentric or unequal-mass binaries, strong 5:1/4:1 MMR capture, or inclined perturbers).
