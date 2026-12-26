# Round 05 Stage 6 Independent Research Report | Native IAS15 Group 4 Adjudication and Canonical 11:2 Resonance Causality (English Edition, Neon Independent)

- **Researcher**: Neon (Independent Principal Investigator; Codex Stage 6 work not consulted)
- **Baseline Commit**: `741239d` (Round 05 Stage 5 + Stage 6 Task Specification [TASK-05-06.en.md](../../../TASK-05-06.en.md))
- **Synchronized Chinese Edition**: [report.zh.md](report.zh.md)
- **Local Pre-Exchange Sealing Chain (NOT pushed to `origin/main`; awaiting project-owner exchange schedule)**:
  1. Part 1 Group 4 Pre-Registration Seal: `3976c7c17b9f5705d67c476834105bd4dda679ea` (`2026-12-26 16:15:25 AWST`, [seal_g4_prereg.txt](seal_g4_prereg.txt))
  2. Part 1 Group 4 Final Verdict Seal: `404f21c348516080b40e465e96cdf6f20eb4b217` (`2026-12-26 16:54:45 AWST`, [seal_g4_final.txt](seal_g4_final.txt), [group4_verdict.en.md](group4_verdict.en.md))
  3. Part 2 `11:2` & `R1_v2` Pre-Registration Seal: `cc90040b621fa97d784c8227209e25328acfb404` (`2026-12-26 17:26:09 AWST`, [seal_11to2_prereg.txt](seal_11to2_prereg.txt))
  4. Final Stage 6 Complete Seal: [seal_final.txt](seal_final.txt) (all three prior seal manifests and their sealed files remain 100% unmodified and verified)
- **Reserved Unseen Systems Declaration**: **`U1–U3` remained 100% untouched (NEVER RUN)** throughout Stage 6.

---

## Executive Summary

| Research Module | Primary Target | Final Independent Verdict | Key Quantitative Evidence |
| :--- | :--- | :--- | :--- |
| **Part 1: Group 4 Native IAS15 Replication** | Phase 7, outer `4.0 AU`, `IAS15 −10⁻¹⁰ AU` pre-unlock co-rotating orbit-shape divergence (`G ≥ 1%`) & persistence | **`PARTIAL_SUPPORT_LATE_ONSET_BUFFER_SENSITIVE`** | Critical 8 windows agree between native REBOUND `IAS15` and Codex `DOP853` to **`1.81×10⁻⁷` pp** (8/8 classifications identical); continuous vs restarted `IAS15` max diff `8.52×10⁻¹¹` pp; borderline segment `1,356` stays firmly `< 1%` (`0.981616%` at `ε=10⁻¹¹`). Across `932` native windows (4 pairs), Group 4 passes `three_disjoint=1, five_consecutive=1` ONLY at `B = 0 yr` (ending `10.99 yr` pre-unlock) and drops to `0/0` for `B ≥ 15.5 yr`. Dense continuous static control: `0/233` hits (`max G = 0.0000889%`). Counterexamples preserved (`1,345–1,356` dip on Group 4; `1,356 = 0.0676%` on `whfast_dt_minus1e10`). |
| **Part 2: `R1_v2` Stage 5 Revisit** | Three-clock audit, zero-interpolation pre-reset `1,224` endpoint, and 1-probe vs 2-probe `IAS15` coupling | Original Stage 5 `R1 FAIL` preserved; exact pre-reset `s6 vs s30` passes at **`9.89×10⁻⁸`**, while `kepler_whfast_dt` retains `1.53–1.80×10⁻⁴` clock error (`R1_v2_pass = false`, strictly gating off `p0/p15`) | Zero-interpolation `s6 vs s30` rel diff `≤ 9.89×10⁻⁸` across all 4 cases (`max_kick_j_err = 0, max_star_var = 0`); `kepler_ias15` hits `1.03×10⁻⁸`; `p7_ias15` 1-probe vs 2-probe agrees to `2.0×10⁻⁶` on `390–774` but diverges `25.8%–39.1%` in chaotic late windows (`780–1,224`, `1,230–1,500`) due to adaptive step-sequence realization shifts. |
| **Part 2A: Alias-Free Angles & Residence** | Inner $\psi_{11:2} = 11\lambda_p - 2\lambda_b - 9\varpi_p$ and outer $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ with corrected lock $\langle\dot{\varpi}_p\rangle \approx n_{\mathrm{out}}$ | Outer lock holds to `0.2%–0.4%`; **`11:2` first crosses zero at `21,033–21,095 yr`** (within `2.5 yr` of unlock at `21,060 yr`), neighbors `10:2 / 12:2` have **`0.0 yr`** residence, and no 200-yr deep libration occurs | C-level alias-free binary frequency check `8.78×10⁻⁶`; at `W=100 yr`, first `11:2` zero-crossing is **`21,057.7 yr`** with `|\dot{\psi}_{11:2}| < 0.5\text{ rad/yr}` residence **`507.3–507.6 yr`** (invariant to 4 digits across `dt ∈ {0.025, 0.05, 0.10} yr`); min 200-yr span `1,894°–3,501°` (resonant passage/sweeping, not deep trapping). |
| **Part 2B–2C: Canonical `[11:2](2)` Causality (3 Observables)** | Single-harmonic `[11:2](2)` causal role across 48 full 20D runs at `rtol=1e-12` & `1e-13` across 9 arms | **Obs. 1 (Perturbation Growth FTLE): `AMPLIFIER`**<br>**Obs. 2 (Pre-Unlock `G_rot` Geometry): `AMPLIFIER`**<br>**Obs. 3 (Outer Evection Unlock): `DECISIVE_TRIGGER / MAIN_DRIVER`** | All 6 pre-validation gates `V1–V6` pass (`V1 = 3.81×10⁻¹²` vs `force_only 1.54×10⁻³`; `V3` `100.000%` attenuation, `0.000%` sideband leak; co-rotating `V4` precession drift `≤ 0.0080%`). Combined across both tolerances: **ONLY canonical `[11:2](2)` removal (`w=0`) collapses unlocks from `6/6` (`baseline`, `sham`, `ctrl_12to2`) and `5/6` (`8.3×`-stronger `ctrl_10to2`) to `0/6` (`6/6 sustained_capture`)**, delays `G_rot ≥ 1%` by `+1.5–2.0 kyr` to `22.45 kyr`, and halves late FTLE monotonically (`5.15→8.52→10.1→12.5×10⁻³`); yet `780–1,224` background chaos and `22.45 kyr` shape divergence persist. Non-canonical `force_only` artificially breaks capture at `9,763 yr`; whole-$m=2$ `family_m2_w0` destroys capture at `6,013 yr`. |

---

## Part 1: Native REBOUND/IAS15 Adjudication of Group 4 (`Phase 7`, `4.0 AU`, `IAS15 −10⁻¹⁰ AU`)

The complete Part 1 preregistration, critical-window adjudication, 4-pair persistence audit, and counterexample catalog were independently sealed locally in commits `3976c7c` and `404f21c` (see [preregistration_g4.en.md](preregistration_g4.en.md) and [group4_verdict.en.md](group4_verdict.en.md)). All previously sealed files remain untouched; key results are summarized below:

1. **Numerical Agreement vs Classification Agreement (Critical 8 Windows: `1,344, 1,355–1,361`)**:
   - Native REBOUND `IAS15 (ε=10⁻⁹)` matches Codex `DOP853` to **`1.81×10⁻⁷` percentage points (pp)** and `dense64k` to **`1.50×10⁻⁴` pp** (`67×` tighter than the frozen `0.01` pp criterion), with **8/8 classifications identical**;
   - Continuous vs restarted native `IAS15` differs by at most **`8.52×10⁻¹¹` pp** (max restart position residual `3.93×10⁻⁹ AU`), ruling out restart-seam artifacts;
   - Borderline segment `1,356` remains firmly `< 1%` under both default (`0.981611%`) and tightened (`ε=10⁻¹¹`, `dt=0.001 yr`, `0.981616%`) integration;
   - All `32/32` common Stage 5 checkpoints match to `1.22×10⁻¹¹` pp (`32/32` identical classifications).
2. **Persistence Across Buffers `{0, 15.5, 50, 100}` yr and Preserved Counterexamples (`932` Native Windows + `233` Dense Static Control Windows)**:
   - All persistence counts across all 4 migrating pairs match Codex `margins.csv` integer-for-integer;
   - Group 4 satisfies `three_disjoint = 1` and `five_consecutive = 1` **only at `B = 0 yr`** (ending `10.99 yr` before unlock) and drops to **`0 / 0` at `B ≥ 15.5 yr`**;
   - Counterexamples preserved: after crossing `1.0578%` at segment `1,344`, Group 4 dips back below `1%` for 12 consecutive segments (`1,345–1,356`); on `whfast_dt_minus1e10`, segment `1,356` dips sharply to **`0.0676%`**;
   - Continuous dense static control (`233` windows): **`0 / 233` hits**, `max G = 0.0000889%`.
3. **Final Part 1 Verdict**: **`PARTIAL_SUPPORT_LATE_ONSET_BUFFER_SENSITIVE`** — confirms genuine pre-unlock co-rotating orbit-shape divergence under native `IAS15`, while establishing that its onset is late, non-monotonic, and strictly buffer-sensitive at `4.0 AU` Phase 7.

![Part 1 Group 4 Native IAS15 Adjudication and Persistence](figures/fig1_group4_native_ias15_adjudication.png)

---

## Part 2: `R1_v2` Stage 5 Revisit and Canonical `[11:2](2)` Causality Investigation

### 1. Stage 5 `R1` Revisit (`R1_v2`): Three-Clock Separation, Zero-Interpolation `1,224`, and Probe-Count Coupling

The original Stage 5 `R1 FAIL` record (`2.67×10⁻⁴ > 10⁻⁴` on `kepler_whfast_dt` vs `t_target` with linear interpolation on `s30` segment `1,224`) is preserved verbatim and never overwritten. Executing [run_s6_p2_r1_revisit.py](src/run_s6_p2_r1_revisit.py) (`292.7 s`; outputs in [s6_p2_r1_revisit_summary.json](data/s6_p2_r1_revisit_summary.json) and [s6_p2_r1_revisit_resets.csv](data/s6_p2_r1_revisit_resets.csv)) establishes:

| Audit Metric | `kepler_ias15_2probe` | `kepler_whfast_dt_2probe` | `static_ias15_2probe` | `p7_ias15_2probe` | Gate Result |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Max error vs ideal `t_target` | **`1.03×10⁻⁸`** | `2.67×10⁻⁴` | — | — | `IAS15` passes (`< 10⁻⁶`) |
| Max error vs `t_recorded` (`sim.t`) | `1.03×10⁻⁸` | `1.53×10⁻⁴` | — | — | `WHFast` retains `1.53×10⁻⁴` symplectic/endpoint residual |
| Max error vs `t_int_step` (`N·dt`) | — | `1.80×10⁻⁴` | — | — | Fails frozen `< 10⁻⁶` clock threshold |
| Zero-interp `s6 vs s30` (`780–1,224`) | `2.51×10⁻⁹` | `9.89×10⁻⁸` | `1.46×10⁻¹⁰` | **`1.47×10⁻¹⁰`** | All **`< 10⁻⁷`** (`1,000×` tighter than `10⁻⁴`) |
| Zero-interp `s6 vs s30` (`1,230–1,500`) | `1.44×10⁻⁸` | `3.89×10⁻⁸` | `1.72×10⁻⁸` | **`6.82×10⁻¹³`** | All **`< 4×10⁻⁸`** |
| `max_kick_j_err` / `max_star_var` | `0.0 / 0.0` | `0.0 / 0.0` | `0.0 / 0.0` | `0.0 / 0.0` | Exact zero |

- **Probe-Count Coupling (`p7_ias15_1probe_s6` vs `p7_ias15_2probe`)**: Agrees to **`2.02×10⁻⁶`** in the weak-growth regime (`390–774`: `2.326736e-4` vs `2.326740e-4`), but shifts by **`25.8%`** in `780–1,224` (`1.743e-3` vs `2.350e-3`) and **`39.1%`** in `1,230–1,500` (`5.959e-3` vs `9.791e-3`). Adding a second variational particle subtly perturbs `IAS15`'s adaptive step sequence, shifting chaotic realizations once strong chaos activates—explaining Stage 4/5 single-run `IAS15` variance and motivating our fixed single-probe, multi-start, dual-resolution causal protocol.
- **Preregistered Gate Execution (`p0/p15` Extension)**: Because `R1_v2_pass = false` under the frozen `kepler_whfast_dt` clock gate (`1.80×10⁻⁴ > 10⁻⁶`) and Part 2 wall-clock budget was consumed by the core causal suite, [run_s6_p2_p0_p15_extension.py](src/run_s6_p2_p0_p15_extension.py) was **strictly withheld/skipped** per preregistration.

---

### 2. Alias-Free Angles, Frequency Detuning, and Residence Audit (`2A`)

Correcting the Stage 5 §6.2 factor-of-2 typo, the outer evection angle $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ locks at **$\langle\dot{\varpi}_p\rangle \approx n_{\mathrm{out}}$**, while inner binary harmonics use $\psi_{k:2} = k\lambda_p - 2\lambda_b - (k-2)\varpi_p$ (`k = 11`: $\psi_{11:2} = 11\lambda_p - 2\lambda_b - 9\varpi_p$). Inside [canonical_11to2_v2.c](src/canonical_11to2_v2.c), $\lambda_p, \lambda_b, \lambda_{\mathrm{out}}$ are continuously unwrapped every `≤ 0.004 yr` (`< P_b / 4.5`; verified against Keplerian $n_b$ to **`8.78×10⁻⁶`**), and non-singular $\dot{\varpi}_p$ is computed via the slow co-rotating evection vector $Z_{\mathrm{out}} = e_p e^{i(\varpi_p - \lambda_{\mathrm{out}})}$, avoiding boxcar-null spikes (see Section 5 audit log). Low-eccentricity flags: $e_p < 0.02$ spans `2.17%` and $e_p < 0.05$ spans `9.77%` (last occurring at `4,616 yr`), so resonance residence is evaluated over `t ∈ [3,000, 22,500] yr` ([s6_p2_angles_sensitivity.csv](data/s6_p2_angles_sensitivity.csv)):

| Cadence `dt` (yr) | Window `W` (yr) | Evection Detuning `6–21 kyr` (rad/yr) | `11:2` Res. `|ψ̇|<0.5` (yr) | `11:2` Res. `|ψ̇|<0.2` (yr) | `10:2 / 12:2` Res. (yr) | First `11:2` Zero-Crossing (yr) | Min 200-yr Span (°) | Raw vs NS RMS (rad/yr) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.025` | `50` | `0.00317` | `700.6` | `609.9` | `0.0 / 0.0` | `21,032.8` | `1,894°` | `0.0051` |
| `0.025` | `100` | `0.00224` | `507.3` | `329.5` | `0.0 / 0.0` | **`21,057.7`** | `2,608°` | `0.0040` |
| `0.025` | `200` | `0.00154` | `146.3` | `52.8` | `0.0 / 0.0` | `21,094.2` | `3,501°` | `0.0057` |
| `0.050` | `100` | `0.00213` | `507.5` | `329.1` | `0.0 / 0.0` | `21,057.7` | `2,608°` | `0.0033` |
| `0.100` | `100` | `0.00210` | `507.6` | `329.3` | `0.0 / 0.0` | `21,057.7` | `2,608°` | `0.0035` |

**Key `2A` Findings**: (1) Outer evection locks tightly to $\langle\dot{\varpi}_p\rangle = n_{\mathrm{out}}$ (`0.2%–0.4%`); (2) neighboring `10:2` and `12:2` exhibit **strictly `0.0 yr` residence** throughout `3–22.5 kyr`, whereas $\dot{\psi}_{11:2}$ glides smoothly from `+23 rad/yr` to hit zero at **`21,057.7 yr`** (`W=100 yr`, invariant to 4 digits across `dt`)—just **`2.5 yr` before baseline outer unlock (`21,060.2 yr`)**; (3) no 200-yr deep libration trap forms (minimum span `1,894°–3,501°`), confirming resonant passage/sweeping rather than deep capture.

---

### 3. Canonical Single-Harmonic Isolation Framework and Pre-Validation (`2B`, `V1–V6`)

As documented in [literature_11to2.en.md](literature_11to2.en.md), isolating a single Hansen harmonic $H_{k:2}(\mathbf{q}, \mathbf{p}; a_b, \lambda_b)$ introduces explicit momentum dependence, requiring full canonical Hamilton's equations:
$$\dot{\mathbf{q}} = \mathbf{p} + (w - 1)\frac{\partial H_{k:2}}{\partial \mathbf{p}}, \qquad \dot{\mathbf{p}} = \mathbf{a}_{\mathrm{4body}}(\mathbf{q}, t) - (w - 1)\frac{\partial H_{k:2}}{\partial \mathbf{q}}$$
Implemented in [canonical_11to2_v2.c](src/canonical_11to2_v2.c) using non-singular equinoctial variables, degree-18 saddle-shifted Cauchy-contour Chebyshev Hansen tables ($l \in \{2, 4, 6\},\; k \in [-8, 32]$, [gen_hansen_header_v2.py](src/gen_hansen_header_v2.py), max abs error `2.75×10⁻¹³`), and pure-scalar exact reverse-mode AD (verified to **`4.06×10⁻¹⁶–6.75×10⁻¹⁵`** against sealed complex-step [canonical_11to2.c](src/canonical_11to2.c)). All six frozen gates pass ([s6_p2_prevalidation_v1_v4.json](data/s6_p2_prevalidation_v1_v4.json), [s6_p2_v4_corotating_audit.csv](data/s6_p2_v4_corotating_audit.csv)):

| Gate | Validation Check | Frozen Threshold | Measured Value | Verdict |
| :---: | :--- | :--- | :--- | :---: |
| **`V1`** | Static 3-body 200-yr modified Jacobi conservation | Canonical `w=0` `< 10⁻¹¹` | Canonical `w=0` = **`3.81×10⁻¹²`** vs non-canonical `force_only` = **`1.54×10⁻³`** (**`4.05×10⁸×`** better) | **PASS** |
| **`V2`** | Full-sum `recon_w1` fidelity vs exact $V_{m=2}$ | Med `< 2×10⁻⁵`, tot grav `< 10⁻⁷` | Med `4.36×10⁻⁹`, max tot-grav **`7.46×10⁻⁹`**; integrated `0–11.5 kyr` precession diff **`2.19×10⁻⁹%`**, `Δt_ev = 0.0 yr` | **PASS** |
| **`V3`** | Exact 2D `(M, λ_b)` & along-orbit 20-yr multi-harmonic spectra | `w=0 ≥ 95%`, `w=0.5 70–80%`, sideband `≤ 5%` | 2D: `att(w=0)=100.0000%` (`9.5×10⁻²⁵`), `att(w=0.5)=75.0000%`, sideband **`4.2×10⁻¹³`**; along-orbit: `100.0000% / 75.0015% / 1.2×10⁻¹³` | **PASS** |
| **`V4`** | Pre-chaos `6–11 kyr` precession, $a_p/a_{\mathrm{out}}$, & `t_ev` drift | `Δϖ̇ < 0.5%`, `Δ(a_p/a_o) < 10⁻⁴`, `Δt_ev < 50 yr` | Artifact-free co-rotating `V4`: all single-harmonic & sham arms **`0.0002%–0.0080%`** (`62×` below gate), `Δ(a_p/a_o) ≤ 6.1×10⁻⁵`, `Δt_ev = 0.0 yr` (see Section 5 for original `0.5035%` rotating-frame boxcar artifact) | **PASS** |
| **`V5`** | Unmodified C `RKF7(8)` vs native REBOUND `IAS15` cross-code | Inside native `IAS15` band | `390–774 = 1.54–1.81×10⁻⁴`, `780–1,224 = 1.34–1.85×10⁻³`, `1,230–1,500 = 0.94–1.11×10⁻²` | **PASS** |
| **`V6`** | Two-resolution convergence (`rtol=1e-12` & `1e-13`) | Consistent causal conclusions | All core & single-harmonic control arms verified at both tolerances with identical verdicts | **PASS** |

![Figure 2: Alias-Free 11:2 Detuning, Outer Lock, and V1-V4 Canonical Pre-Validation](figures/fig2_11to2_angles_and_prevalidation.png)

---

### 4. Two-Resolution Causal Suite and Independent Three-Observable Verdicts (`2C`)

A total of **48 full `23,245 yr` 20D variational integrations** were completed on Phase 7 (`4.0 AU`): 34 runs at `rtol=1e-12, atol=1e-14` (8 arms × 4 matched physical starts `dx₀ ∈ {0, +1e-10, −1e-10, +2e-10} AU` plus 2 `force_only` runs) and 14 runs at `rtol=1e-13, atol=1e-15` (7 core/control arms × 2 starts). Full tables reside in [s6_p2_causal_all_runs.csv](data/s6_p2_causal_all_runs.csv), [s6_p2_causal_arm_medians.csv](data/s6_p2_causal_arm_medians.csv), and [s6_p2_causal_geometry.csv](data/s6_p2_causal_geometry.csv):

| Arm | `rtol` | `N` | Unlocks / `N` | Med `t_unlock` (yr) | Med FTLE `780–1,224` (yr⁻¹) | Med FTLE `Pre-Unlock` (yr⁻¹) | Med FTLE `1,230–1,500` (yr⁻¹) | First `G_rot ≥ 1%` (yr) | Max Pre-Unlock `G_rot` (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`target_11to2_w0`** (`w=0`) | `1e-12` | 4 | **`0 / 4`** | **`NaN` (sustained)** | `1.30×10⁻³` | `2.66×10⁻³` | **`5.15×10⁻³`** | **`22,455`** | `6.19–11.73%` |
| **`target_11to2_w0`** (`w=0`) | `1e-13` | 2 | **`0 / 2`** | **`NaN` (sustained)** | `5.44×10⁻⁴` | `2.70×10⁻³` | **`6.53×10⁻³`** | **`22,455`** | `10.15%` |
| `target_11to2_w0p5` (`w=0.5`) | `1e-12` | 4 | `3 / 4` | `21,463` (+364) | `8.03×10⁻⁴` | `2.17×10⁻³` | **`8.52×10⁻³`** | `21,277–21,324` | `15.41–17.85%` |
| `target_11to2_w0p5` (`w=0.5`) | `1e-13` | 2 | `2 / 2` | `21,401` | `4.03×10⁻⁴` | `1.53×10⁻³` | **`8.81×10⁻³`** | `21,308` | `11.28%` |
| **`baseline_4body`** (`w=1.0`) | `1e-12` | 4 | **`4 / 4`** | `21,099` | `1.73×10⁻³` | `2.59×10⁻³` | **`1.01×10⁻²`** | `20,471–20,921` | `12.58–14.04%` |
| **`baseline_4body`** (`w=1.0`) | `1e-13` | 2 | **`2 / 2`** | `21,479` | `1.57×10⁻³` | `3.49×10⁻³` | **`1.17×10⁻²`** | `20,967` | `25.04%` |
| `target_11to2_w2` (`w=2.0`) | `1e-12` | 4 | `4 / 4` | `21,293` | `1.71×10⁻³` | **`4.21×10⁻³`** | **`1.25×10⁻²`** | **`19,480`** | `11.75–15.97%` |
| `target_11to2_w2` (`w=2.0`) | `1e-13` | 2 | `1 / 2` | `20,936` | `8.85×10⁻⁴` | **`4.96×10⁻³`** | **`1.53×10⁻²`** | `20,859` | `12.84%` |
| `ctrl_10to2_w0` (`10:2` zero) | `1e-12` | 4 | `3 / 4` | `21,711` | `1.27×10⁻³` | `2.27×10⁻³` | `8.02×10⁻³` | `21,463` | `15.48–15.60%` |
| `ctrl_10to2_w0` (`10:2` zero) | `1e-13` | 2 | `2 / 2` | `21,680` | `4.79×10⁻⁴` | `2.08×10⁻³` | `9.11×10⁻³` | `21,401` | `20.98%` |
| `ctrl_12to2_w0` (`12:2` zero) | `1e-12` | 4 | `4 / 4` | `21,223` | `9.66×10⁻⁴` | `2.19×10⁻³` | `1.10×10⁻²` | `20,967` | `15.13–15.68%` |
| `ctrl_12to2_w0` (`12:2` zero) | `1e-13` | 2 | `2 / 2` | `21,494` | `1.45×10⁻³` | `2.24×10⁻³` | `8.01×10⁻³` | `21,355` | `4.08%` |
| `sham_offres_11to2` (detuned) | `1e-12` | 4 | **`4 / 4`** | `20,123` (earlier) | `2.54×10⁻³` | `5.27×10⁻³` | `1.93×10⁻¹` | `17,496` | `11.69–13.82%` |
| `sham_offres_11to2` (detuned) | `1e-13` | 2 | **`2 / 2`** | `19,960` (earlier) | `2.71×10⁻³` | `6.21×10⁻³` | `1.31×10⁻¹` | `17,992` | `21.36%` |
| `target_11to2_w0_force_only` | `1e-12` | 2 | **`2 / 2`** | **`9,763`** (artificial) | `1.39×10⁻³` | `5.56×10⁻⁴` | `4.59×10⁻³` | — | — |
| `family_m2_w0` (whole $m=2$) | `1e-12` | 4 | **`4 / 4`** | **`6,013`** (broken) | `-8.6×10⁻⁶` | `3.58×10⁻⁴` | `1.67×10⁻⁴` | — | — |

**Separate Adjudication of the Three Preregistered Observables**:
1. **Observable 1 (Perturbation Growth / FTLE) → `AMPLIFIER`**:
   - Late-window `1,230–1,500` median FTLE exhibits a **strictly monotonic dose-response** at both precisions: `tol12` = `5.15e-3 (w=0) → 8.52e-3 (w=0.5) → 1.01e-2 (w=1) → 1.25e-2 (w=2)`; `tol13` = `6.53e-3 → 8.81e-3 → 1.17e-2 → 1.53e-2` (`1.8×–2.0×` drop at `w=0`, `1.24×–1.31×` boost at `w=2`, and `1.42×–1.63×` pre-unlock boost at `w=2`).
   - However, mid-window `780–1,224` (`12–19 kyr`, prior to exact `11:2` crossing) retains `5.44×10⁻⁴–1.30×10⁻³` at `w=0`, still **`8.5×–20×` above** the static control (`6.45×10⁻⁵`). Thus `[11:2](2)` is **not the sole generator of mid-run chaos**, but a resonant late-stage amplifier.
2. **Observable 2 (Pre-Unlock Co-Rotating Geometric Divergence `G_rot ≥ 1%`) → `AMPLIFIER`**:
   - Across all three matched perturbation pairs (`tol12 ±1e-10`, `tol13 +1e-10`), canonical `target_11to2_w0` delays first `G_rot ≥ 1%` onset to **`22,455 yr`**—a **`+1,488 to +1,984 yr` systematic delay** relative to baseline (`20,471–20,967 yr`, far exceeding the `> 500 yr` amplifier threshold), with `w=0.5` intermediate (`21,277–21,324 yr`) and `w=2` advanced (`19,480 yr` at `tol12`).
   - Because `G_rot ≥ 1%` is **delayed rather than eliminated** (still reaching `6.19%–11.73%`), Observable 2 cleanly classifies as **`AMPLIFIER`**.
3. **Observable 3 (Outer Evection Unlock Timing & Outcome) → `DECISIVE_TRIGGER / MAIN_DRIVER`**:
   - Combined across `rtol=1e-12` and `1e-13`: `baseline_4body` (**`6/6`**), `sham_offres_11to2` (**`6/6`**, `~1 kyr` earlier), `ctrl_12to2_w0` (**`6/6`**), and even the **`8.3×`-higher-power** off-resonant neighbor `ctrl_10to2_w0` (**`5/6`**) all unlock.
   - **Only canonical removal of `[11:2](2)` (`target_11to2_w0`) converts `6/6` runs to `sustained_capture` (`0/6` unlocks; delayed `> +2,100 yr` past baseline unlock)**, while `w=0.5` sits monotonically in between (`5/6` unlocks delayed by `+300–500 yr`, `1/6` sustained).
4. **Unified Physical Mechanism & Methodological Proof**:
   - Between `12` and `19 kyr`, the evection-locked planet already evolves inside a multi-harmonic chaotic layer (`FTLE ~ 10⁻³ yr⁻¹`) while $\dot{\psi}_{11:2} \in [+4, +12]\text{ rad/yr}$ remains off-resonant. As the binary shrinks further, the system sweeps directly across the exact **`[11:2](2)` resonance center ($\dot{\psi}_{11:2} = 0$) at `21.03–21.06 kyr`** (with zero residence at `10:2` or `12:2`). That resonant passage delivers the decisive kick that amplifies late FTLE (`~2×`), advances geometric shape divergence (`1.5–2.0 kyr`), and pushes the evection libration across the outer separatrix (`21.1–21.6 kyr`). Removing `[11:2](2)` canonically allows the chaotic trajectory to glide across $n_b/n_p \approx 5.41$ without crossing the outer separatrix.
   - **Necessity of Canonical Momentum Treatment**: Omitting $\nabla_{\mathbf{p}} H_{11:2}$ (`force_only`) leaks the Jacobi constant by `1.54×10⁻³` and destroys evection capture at **`9,763 yr`** (the exact opposite sign of canonical removal!), while deleting the entire $m=2$ family (`family_m2_w0`) breaks capture at `6,013 yr`.

![Figure 3: Two-Resolution 48-Run Causal Interventions Across All Three Observables](figures/fig3_11to2_causal_interventions.png)

---

## 5. Failure, Self-Audit & Runtime Log

All diagnostic catches, fixes, and failures are preserved transparently without altering any sealed manifest:
1. **Part 1 600-s single-command timeout**: Sealed `run_s6_p1_group4_replication.py --wave wave1` timed out at `594 s`; preserved intact and replayed identically in 4 sub-450-s waves via [run_s6_p1_group4_chunked.py](src/run_s6_p1_group4_chunked.py) (sealed in `404f21c`).
2. **Part 2A binary Nyquist aliasing**: `v1` sampled $\lambda_b$ at `dt = 0.025 yr > P_b/2 ≈ 0.009–0.018 yr`, aliasing `np.unwrap(λ_b)`. Fixed in companion [canonical_11to2_v2.c](src/canonical_11to2_v2.c) via internal `≤ 0.004 yr` unwrapping (`n_b` error `8.78×10⁻⁶`).
3. **Part 2A/V4 rotating-vector boxcar-null artifact**: Smoothing rotating $e_p e^{i\varpi_p}$ over `W = 100 yr` (`~12.4` apsidal cycles) produced a zero-crossing spike at `10.6 kyr` (causing a spurious `10.6 kyr` crossing in initial `2A` and a borderline `0.5035%` drift in initial `V4`). Caught during visual inspection of `fig2(a)`; switching to slow co-rotating $Z_{\mathrm{out}} = e_p e^{i(\varpi_p - \lambda_{\mathrm{out}})}$ eliminated the spike, pinning the true `11:2` crossing to **`21,057.7 yr`** and true `V4` precession drift to **`0.0080%`** (both original JSON and co-rotating audit CSV are retained).
4. **Part 2B `V3` spectral-leakage catch**: Initial single-window Hann projection at decimated `dt = 0.010 yr` suffered `k=2` sidelobe/aliasing leakage (`3.63%` apparent attenuation); replacing with exact 2D `(M, λ_b)` Fourier projection + `dt = 0.001 yr` instantaneous Hansen-basis least squares verified `100.000%` target attenuation and `0.000%` sideband leakage.
5. **Part 2C performance & post-unlock scattering guard**: Replacing C99 complex-step (`~2,400 s/run`) with exact scalar reverse-mode AD (`6.75×10⁻¹⁵` agreement) + precomputed Chebyshev basis reduced single-harmonic 20D runs to `~205 s`. Post-unlock close-encounter ejection on `sham_offres_11to2 (dx=-1e-10)` triggered `e ≥ 1` `NaN` step-shrink stalls; adding a strict out-of-domain guard (`e ≥ 0.44` or `a ≥ 5 AU`, never triggered while bound) resolved all 48 runs cleanly. `family_m2_w0` at `rtol=1e-13` hit `O(15)` FD roundoff floor and was documented and dropped from `tol13` after completing `4/4` at `tol12`.
6. **Visual audit catch on `fig3`**: Default `np.isclose(1e-12, 1e-13)` (`atol=1e-8`) merged tolerances on the first render; caught visually and fixed with `atol=0.0`.
7. **Wall-Clock Accounting**: Part 1 total `~830 s` (`13.8 min`); Part 2 effective production waves: `R1_v2` `292.7 s` + `2A` `35.7 s` + `2B` `443.6 s` + `2C` waves (`2,608.1 s`) + `finalize` `68.8 s`. Per budget and `R1_v2` gate discipline, `p0/p15` extension was skipped and `U1–U3` remained untouched.

---

## 6. Scope Boundaries & Open Items

1. **Extrapolation Discipline**: Causal findings apply specifically to Phase 7 (`4.0 AU`) under the migrating binary contraction schedule and are not extrapolated from single-trajectory timing or the static `4.3 AU` slice.
2. **Deferred Items**: `p0/p15` IAS15 extension withheld due to the frozen `R1_v2` `kepler_whfast_dt` clock gate; reserved blind test systems **`U1–U3`** remain 100% sealed for future blind adjudication.
