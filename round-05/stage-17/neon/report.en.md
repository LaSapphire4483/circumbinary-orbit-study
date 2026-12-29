# Round 05 Stage 17 · Independent Research Report (Neon): Why Do Two Orbits Respond Differently to Tiny Differences?

[中文](report.zh.md) · [Directory Index](README.md) · [Part A Verdict (Sealed)](verdict_A.en.md) · [Part B Preregistration (Sealed)](preregistration_B.en.md) · [Stage 16 Addendum](corrections/stage16_addendum.en.md)

- **Completion Timestamp (Perth)**: `2026-12-29 22:41 AWST` (UTC+8)
- **Pinned References**: Task baseline `c5fe463`; Stage 16 archive `6823085bdf3bfd39706551ad0fc30fde175c77d6`; Stage 17 common inputs `fc843c5cd0cf3b10f101196a91744f1b008fcec2`; `stage-12/shared` (`0001785`); `stage-15/shared` (`a355493`, `anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`).
- **Sealing Chain**: `seal_A_prereg.txt` (`7c70204`) → `seal_A_final.txt` (`a858e13`, Part A sealed before Part B) → `seal_B_prereg.txt` (`faba947`, Part B preregistration & frozen code verified) → `seal_final.txt` (covering every file under `round-05/stage-17/neon/` except itself).
- **Scope & Isolation**: Strictly `V1` Phase 9 (`p09`), arm `Y` (`dw10 = 0, dw11 = -1`), with Stage 16 arm `D` retained only as descriptive comparison; `U1–U3` strictly isolated; writes confined solely to `round-05/stage-17/neon/`.

---

## 0. Executive Summary

Working strictly independently of Codex's new Stage 17 runs, Neon completed Part A's four archival/independent verifications (including a 32-run independent RK8+Kahan rerun of Codex's P5 radial perturbation counterexample) followed by all **144 Part B trajectories totaling `537,600,000` steps** (B1: `16` state-exchange paths, `250.88M` steps; B2: `128` four-axis perturbation paths, `286.72M` steps) plus an exact analytical pure-Keplerian phase-shear control. Four primary quantitative results emerge:

1. **Part A Fully Replicates All Targets & Independently Confirms Codex's P5 Counterexample Under RK8+Kahan**:
   - A1 reproduces every cell of the `~16×` ratio table (`96k`: `0.730 / 16.656 / 1.190 / 16.071`; `128k`: `0.719 / 16.421 / 1.173 / 15.846`) along with position/momentum components, `64/256`/seg cadences, and robust medians (`1720–1740` median ratios `13.71–15.09×`); A2 reproduces `Y C128` step-count peaks (Codex `27.594°`, Neon `2.460°`) and Codex P4 (`3/4` preregistered on Codex, `2/4` retrospectively on Neon); A3 matches Codex's archived P5 rescoring (L1) and Neon's independent 32-run RK8+Kahan rerun (L3) to **6–7 significant figures** (`< 5×10⁻⁶` relative), confirming edge-1520 radial momentum `D > Y` (`10342.9` vs `4151.8–4156.5`, `2.49×`) and `Y` radial position `ε=10⁻⁷` midpoint nonlinearity (`0.1478 > 0.10`); A4 documents two Stage 16 prose/comment errata with zero numerical impact in a dedicated bilingual addendum while preserving all Stage 16 seals unchanged.
2. **Part B1 State Exchange Shows Nearly 100% of Both the `1720–1740` `~16.4×` Contrast and the `1884` `36.69°` Split Is Already Encoded in the Inherited Edge-1720 State Difference**:
   - All 4 native `128k` controls match Neon's Stage 16 archives **bit-for-bit (`0` ULP)** across every edge, every `256`/seg sample, and guards; all 16 B1 trajectories finish to `1900` with `0` guards, `0` timeouts, `0` common-check violations, and `0` crossings of `±180°` across all 4 boundary clocks and `64/256`/seg dense observables (right-censored).
   - Evolving the swapped `C` vs `N` handoff states at `1720` (`d = 2.545×10⁻⁶`) under Neon RK8 alone reproduces `d(1740) = 4.36305×10⁻⁵` (`C128`) and `2.6560×10⁻⁶` (`N96`), yielding ratio **`16.4270`** (**99.97%** of Stage 16's cross-solver `16.4214`), and reproduces **`36.6837°`** at edge `1884` (**99.992%** of Stage 16's `36.6865°`; the `1800` handoff reproduces **`36.68645°`**, **99.9999%**).
   - By contrast, holding any `1720` or `1800` handoff fixed and changing only Neon RK8's step count (`128k − 96k`) produces peak canonical gaps of merely **`0.000580°`** (`C128`, `C`-source) and **`0.0000336°`** (`C128`, `N`-source) through `1900` — **`4.8–6.0` orders of magnitude smaller** than the source-swap effect. On `N96`, source swaps peak at `0.0694°` (`1720`) and `0.0704°` (`1800`), with step-count gaps `< 5.8×10⁻⁵°`.
3. **Part B2 Local Response `M(1740)` Reveals a Striking Reversal: `N96` Has `2.39×` *Larger* Isotropic Local Sensitivity `S` Than `C128`**:
   - At the primary endpoint `1740`, isotropic RMS gain `S = ‖M‖_F / 2` and max singular value `σ_max = ‖M‖_2` pass every quality gate cleanly across both orbits, sources, step counts, and perturbation sizes (`S` size `max/min ≤ 1.000050`, grid `max/min = 1.000000`, all-axis midpoint ratios `≤ 0.00531`):
     - **`C128`**: `S = 15,474.2 – 15,477.2` (`σ_max = 30,948 – 30,954`)
     - **`N96`**: `S = 36,948.4 – 36,950.4` (`σ_max = 73,897 – 73,901`)
   - The matched ratio **`S(C128) / S(N96) = 0.4188`** (`256`/seg window RMS ratio `0.4028`) **directly refutes** the hypothesis that `C128` amplifies generic multi-directional perturbations more strongly than `N96` across `1720–1740`.
4. **Directional Alignment `A` (`~49–60×` Larger in `C128`) Drives the Contrast, While `N96`'s Primary-Endpoint Two-Amplitude Gate Failure Has an Exact Mathematical Cause**:
   - Both `M(1740)` matrices are overwhelmingly dominated by a rank-1 Keplerian phase-shear singular mode (`σ_1 / σ_2 ≈ 2.4×10⁴` and `1.8×10⁴`), and the exact analytical 2-body Keplerian control yields even larger isotropic shear (`S_Kep = 58,755` for `C128`, `45,848` for `N96`).
   - At edge `1720`, even though `N96` has a larger 4D state gap (`3.541×10⁻⁶` vs `2.545×10⁻⁶`), its semimajor-axis (energy) difference `|Δa_p|` is **`59.6×` smaller** than `C128`'s (`1.475×10⁻⁹ AU` vs `8.790×10⁻⁸ AU`). Consequently, `v_C128` projects `49–60×` more strongly onto the dominant shear vector (`|v_1^T v| = 5.53×10⁻⁴` vs `9.15×10⁻⁶ – 1.13×10⁻⁵`). Even under pure integrable 2-body Keplerian motion, the exact same `1720` difference vectors yield `A_Kep(C128)/A_Kep(N96) = 46.8×` and `G_Kep` ratio `60.0×`.
   - **Strict Frozen-Gate Adjudication**: At primary endpoint `1740`, `C128` passes all quality gates (`G = 16.95–17.17`, size `max/min = 1.0097 ≤ 1.10`, reconstruction residual `0.0014–0.0114 ≤ 0.20`), whereas **`N96` fails the two-amplitude `G` consistency gate (`1.77–1.95 > 1.10`) and `10⁻⁷` reconstruction gate (`0.77–0.98 > 0.20`) and is formally classified as UNRESOLVED at primary endpoint `1740`**.
   - **Exact SVD Diagnosis of the Unresolved Gate**: Because `v_N96` is orthogonal to the `σ_1 = 73,897` shear mode to `10⁻⁵` (true `G_N96 ≈ 0.75`), the `O(ε²)` cubic finite-difference arc-curvature bias in central differences at `ε = 10⁻⁷` (`O(σ_1³ ε² / 6) ~ O(1)`, witnessed directly by `det(M)` scaling exactly `100×` from `100.0 → 9,882.9`, just as pure Kepler scales `-40.3 → -4,130`) swamps `G_N96 ≈ 0.75`. At `ε = 10⁻⁸` alone, `N96` passes reconstruction cleanly (`0.098–0.114 ≤ 0.20`) with `A(C128)/A(N96) = 49.1–60.5×`; across the continuous early passing window **`1721–1726`** (all 4 cells pass every gate), `S(C128)/S(N96)` stays `0.14–0.68` while `A(C128)/A(N96)` rises monotonically from `4.35×` to **`43.86×`**. Per task rules, small-amplitude and early passing diagnostics are reported separately without overriding the primary-endpoint unresolved status.

---

## 1. Part A Independent Verification Summary (Sealed Prior to Part B in `seal_A_final.txt`)

Full tables and three-layer evidence separation (L1 archival rescoring / L2 archival integrity & source audit / L3 independent Neon RK8 rerun) are archived in [`verdict_A.en.md`](verdict_A.en.md) and [`corrections/stage16_addendum.en.md`](corrections/stage16_addendum.en.md):

- **A1 (L1 + L2, [`a1_window_table.csv`](data/a1_window_table.csv), [`a1_canonical_angles.csv`](data/a1_canonical_angles.csv))**: All 8 target ratios match to `< 0.0005`; on `128k`, `C128` grows `17.14×` (`2.545381e-6 → 4.362987e-5`) while `N96` contracts `0.750×` (`3.540767e-6 → 2.656893e-6`); `1720–1740` position (`15.844`), momentum (`15.847`), and median (`13.710`) ratios all confirm the contrast; edge-1740 gap (`0.000473°`), edge-1884 angles (`+14.300° / −22.387°`), and `N96` peak (`0.07035°`) match verbatim.
- **A2 (L1, [`a2_step_count_gaps.csv`](data/a2_step_count_gaps.csv), [`a2_p4_audit.csv`](data/a2_p4_audit.csv))**: `Y C128` step-count peaks match (`27.5942°` Codex, `2.4599°` Neon); Codex P4 scores `3/4` on Codex (preregistered) and `2/4` retrospectively on Neon.
- **A3 (L1 & L3 separated, [`a3_p5_summary_1520.csv`](data/a3_p5_summary_1520.csv))**: L1 matches archived P5 (`Y 4151.8–4156.5`, `D 10342.9`, `Y` radial-pos midpoint `0.1478 > 0.10`); L3 independent Neon RK8+Kahan 32-run rerun (after 4/4 bitwise `0`-ULP baseline check) agrees to **6–7 significant figures** (`< 5×10⁻⁶` relative: `Y 4151.84–4156.49`, `D 10342.91–10342.92`, midpoint `0.147784`).
- **A4 (L1 + L2, [`a4_audit.csv`](data/a4_audit.csv))**: Codex `X 128k` velocity return narrows from coarse `32k` `59.786–60.140 d` (straddling `P₀ = 60.0167 d`) to every-step `59.91877–60.00721 d` (`13.66 min` strictly below `P₀`). Stage 16 [`run_s16_b.py`](../../stage-16/neon/src/run_s16_b.py#L76) computed exact `math.sqrt(G_ASTRO / 0.3) = 11.471474419090953 AU/yr` (`0.0` diff from `2π/√0.3`), confirming `11.471589/11.4716` was purely a prose/comment typo with zero numerical impact.

![Stage 17 Part A Independent Verification Audit](figures/fig1_s17_partA_audit.png)

---

## 2. Common Input Checks, Ephemeris Integrity & Environment (`mode check`)

Prior to any Part B integration, [`run_s17_b.py check`](src/run_s17_b.py) verified all shared inputs and archived results in [`b_setup_checks.json`](data/b_setup_checks.json) and [`b_pilot_controls.csv`](data/b_pilot_controls.csv):

- **Stage 17 Shared Inputs**: `MANIFEST.sha256` passed; `verify_starts.py ../../stage-16` verified all 8 rows of `starts.bin` (SHA-256 `0b4330f7bea34c0e89a89b08434b6c833c9c6ed7b8f2f6932105b3649d93b2bc`) bitwise against Stage 16 edges and 256th dense samples; reconstructing `design.py` in a temporary directory matched `plan.csv`, `perturbed.bin` (SHA-256 `bbd4628673933bd7fc1ea8dac50f6415a14c1a44febaaa19a0ce8916fecad715`), and `perturbed.csv` **byte-for-byte**.
- **Ephemeris Seams & Probes**: `stage-12/shared` and `stage-15/shared` manifests passed; `anchors.bin` SHA-256 matched; edge-`1500` main and finer high/low-word seams matched bitwise; all `336 + 528` `ep_double` probes had max absolute error **`0.0`**; all `400` `.cells` verified (`baabc520ec72c9924e273cacd79e547e57d94bd5e306916528fe6f8351fc28a0`).
- **4/4 Native `128k` Controls ([`b1_native_controls_verify.csv`](data/b1_native_controls_verify.csv))**: Both first-segment pilots and full `1720–1900` / `1800–1900` runs matched Neon's Stage 16 archives **bit-for-bit (`0` ULP)** across every edge, every `256`/seg sample, and guards.
- **Environment & Wall-Clock**: Linux `x86_64` (4 cores), `gcc 13.3.0` (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`), Python `3.12.16` (`numpy 2.5.5`, `pandas 3.1.2`, `matplotlib 3.11.2`). Total `537,600,000` steps completed in **`14.89 min`** (`b1_1720: 285.2 s`, `b1_1800: 158.8 s`, `b2_96k: 191.0 s`, `b2_128k: 258.4 s`) with `0` guards and `0` timeouts.

### Orbital Element & Angle Conventions
Elements are computed in the binary-barycentric frame (`μ = G_ASTRO = 4π²`) from canonical `(q, p)`: semimajor axis `a_p = (2/r − ‖p‖²/μ)⁻¹`, eccentricity vector `(e_x, e_y) = (p_y h/μ − q_x/r, −p_x h/μ − q_y/r)`, mean longitude `λ_p = atan2(q_y/a_p + e_y + β S_e e_x, q_x/a_p + e_x − β S_e e_y) − S_e` (unwrapped from handoff), and resonant angle `2(ϖ_p − λ_out)` unwrapped continuously along `0→1500` (Stage 14) + `1500→handoff` (Stage 16 `128k`, handoff counted once) + `handoff→1900` minus the `6000–12000 yr` median; `phys_raw` adds the `∂H_11/∂p` momentum-derivative correction.

---

## 3. Part B1 Results: Controlled State Exchange at Edges 1720 & 1800 (16 Paths)

### 3.1 Classification & Common Checks ([`b1_common_checks.csv`](data/b1_common_checks.csv), [`b1_events.csv`](data/b1_events.csv), [`b1_dense_diagnostics.csv`](data/b1_dense_diagnostics.csv))
All 16 paths completed to `1900` with `0` guards, `0` timeouts, `0` common-check violations (`a_p ∈ [0.275, 0.351] AU`, `e_can ≤ 0.369`, `e_phys ≤ 0.371`), and **`0` crossings of `±180°`** across all 4 boundary clocks (`raw` to `1900`, `med3` to `1899`, `persist3` to `1898`, `phys_raw` to `1900`) and `64/256`/seg dense observables (all right-censored). Peak `256`/seg excursions reach `60.2356°` canonical (`C128_1800_C_base_96000` at `1875.183594`) and `61.2268°` velocity (`C128_1720_C_base_128000` at `1875.183594`; max span `0.3348` turns).

### 3.2 Source-Swap (`C − N`) vs Step-Count (`128k − 96k`) Multi-Observable Contrasts ([`b1_contrasts.csv`](data/b1_contrasts.csv))

| Contrast | Seed | Handoff | Fixed | Window | End `d_4D` | `256`/seg `d_4D` RMS | Peak `|Δθ_can|` (Edge) | Peak `|Δλ_p|` (°) | Peak `|Δa_p|` (AU) | Peak `‖Δe‖` | First `>1°/5°/10°/30°/90°` |
|---|---|---:|---|---|---:|---:|---:|---:|---:|---:|---|
| Source `C−N` | `C128` | `1720` | `128k` | `1720–1740` | `4.3631e-5` | `3.5744e-5` | `0.002023°` (`1736`) | `0.002797` | `2.925e-6` | `9.422e-6` | none |
| Source `C−N` | `C128` | `1720` | `128k` | `1720–1900` | `2.8507e-1` | `3.6819e-1` | **`36.6837°`** (`1884`) | **`36.1206`** | `3.069e-2` | `9.782e-2` | `1835 / 1846 / 1852 / 1881 / —` |
| Source `C−N` | `C128` | `1800` | `128k` | `1800–1820` | `2.5356e-3` | `3.7286e-3` | `0.3221°` (`1804`) | `0.2763` | `3.297e-4` | `1.207e-3` | none |
| Source `C−N` | `C128` | `1800` | `128k` | `1800–1900` | `2.8522e-1` | `4.9407e-1` | **`36.6865°`** (`1884`) | **`36.1287`** | `3.070e-2` | `9.783e-2` | `1835 / 1846 / 1852 / 1881 / —` |
| Step `128k−96k` | `C128` | `1720` | `C` src | `1720–1900` | `8.9605e-6` | `4.1510e-6` | **`0.000580°`** (`1875`) | `0.000530` | `4.427e-7` | `2.077e-6` | none |
| Step `128k−96k` | `C128` | `1720` | `N` src | `1720–1900` | `2.6320e-8` | `4.9589e-7` | **`0.0000336°`** (`1881`) | `0.000053` | `7.921e-8` | `2.264e-7` | none |
| Step `128k−96k` | `C128` | `1800` | `C` src | `1800–1900` | `1.8689e-7` | `1.1591e-7` | `0.0000120°` (`1875`) | `0.000011` | `9.200e-9` | `4.319e-8` | none |
| Source `C−N` | `N96` | `1720` | `128k` | `1720–1740` | `2.6560e-6` | `2.2553e-6` | `0.0000485°` (`1721`) | `0.000157` | `2.900e-8` | `1.516e-7` | none |
| Source `C−N` | `N96` | `1720` | `128k` | `1720–1900` | `1.9581e-3` | `4.1676e-4` | **`0.06944°`** (`1895`) | `0.1109` | `2.518e-5` | `1.945e-4` | none |
| Source `C−N` | `N96` | `1800` | `128k` | `1800–1900` | `1.9854e-3` | `5.6688e-4` | **`0.07041°`** (`1895`) | `0.1125` | `2.553e-5` | `1.972e-4` | none |
| Step `128k−96k` | `N96` | `1720` | `N` src | `1720–1900` | `1.6172e-6` | `3.4361e-7` | `0.0000573°` (`1895`) | `0.000092` | `2.091e-8` | `1.605e-7` | none |

In the fixed-solver (`Neon RK8`) `2×2` `source × step_count` factorial ([`b1_factorial_2x2.csv`](data/b1_factorial_2x2.csv)), the source contrast (`36.684°` on `C128`; `0.0694–0.0704°` on `N96`) dominates both step-count effects and interaction `I = a−b−c+d` (`≤ 5.8×10⁻⁴°`) by `3–6` orders of magnitude across all four cells. Overlapping `1800–1900` windows are not counted as independent evidence; cross-solver `CC/CN/NC/NN` awaits post-seal review.

![Stage 17 Part B1 Controlled State Exchange](figures/fig2_s17_partB1_exchange.png)

---

## 4. Part B2 Results: 4-Axis Perturbation Matrix `M(t)`, `S` vs `A` & Pure Kepler Control

All `128/128` B2 runs (`1720→1740`) completed 20 segments with `0` guards and `0` timeouts. Full outputs reside in [`b2_response_1740.csv`](data/b2_response_1740.csv), [`b2_quality_gates.csv`](data/b2_quality_gates.csv), [`b2_c128_over_n96_ratios.csv`](data/b2_c128_over_n96_ratios.csv), [`b2_kepler_control_1740.csv`](data/b2_kepler_control_1740.csv), and supplementary [`b2_svd_diagnostic.csv`](data/b2_svd_diagnostic.csv).

### 4.1 Primary Endpoint `1740` Local Response & Quality Gates (Neon RK8)

| Seed | Src | Grid | `ε` | `S = ‖M‖_F/2` | `σ_max` | `det(M)` | `G = ‖Mv‖` | `A = G/S` | Actual `‖Δ‖` | `‖Mδ‖` | Recon Res (`≤0.20`) | Max Mid (`≤0.10`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C128` | `C` | `96k` | `1e-8` | `15,477.16` | `30,954.31` | `12.43` | `17.1130` | `1.106e-3` | `4.363e-5` | `4.356e-5` | `0.00164` (PASS) | `0.000531` (PASS) |
| `C128` | `C` | `96k` | `1e-7` | `15,476.67` | `30,953.34` | `1,142.83` | `16.9489` | `1.095e-3` | `4.363e-5` | `4.314e-5` | `0.01143` (PASS) | `0.005304` (PASS) |
| `C128` | `C` | `128k` | `1e-8` | `15,477.16` | `30,954.31` | `12.42` | `17.1109` | `1.106e-3` | `4.363e-5` | `4.355e-5` | `0.00176` (PASS) | `0.000531` (PASS) |
| `C128` | `C` | `128k` | `1e-7` | `15,476.67` | `30,953.34` | `1,142.84` | `16.9487` | `1.095e-3` | `4.363e-5` | `4.314e-5` | `0.01144` (PASS) | `0.005304` (PASS) |
| `C128` | `N` | `128k` | `1e-8` | `15,474.68` | `30,949.36` | `12.42` | `17.1645` | `1.109e-3` | `4.363e-5` | `4.369e-5` | `0.00137` (PASS) | `0.000531` (PASS) |
| `C128` | `N` | `128k` | `1e-7` | `15,474.19` | `30,948.39` | `1,142.56` | `17.0032` | `1.099e-3` | `4.363e-5` | `4.328e-5` | `0.00833` (PASS) | `0.005305` (PASS) |
| `N96` | `C` | `128k` | `1e-8` | **`36,948.36`** | **`73,896.72`** | `100.02` | `0.6764` | `1.831e-5` | `2.656e-6` | `2.395e-6` | `0.09826` (PASS) | `0.000366` (PASS) |
| `N96` | `C` | `128k` | `1e-7` | **`36,950.22`** | **`73,900.44`** | `9,882.88` | `1.3190` | `3.570e-5` | `2.656e-6` | `4.670e-6` | **`0.77254` (FAIL)** | `0.003657` (PASS) |
| `N96` | `N` | `128k` | `1e-8` | **`36,948.50`** | **`73,897.00`** | `100.01` | `0.8344` | `2.258e-5` | `2.656e-6` | `2.954e-6` | `0.11238` (PASS) | `0.000366` (PASS) |
| `N96` | `N` | `128k` | `1e-7` | **`36,950.36`** | **`73,900.72`** | `9,882.67` | `1.4769` | `3.997e-5` | `2.656e-6` | `5.229e-6` | **`0.97881` (FAIL)** | `0.003657` (PASS) |

### 4.2 Frozen Quality Gates ([`b2_quality_gates.csv`](data/b2_quality_gates.csv)) & `C128 / N96` Ratios ([`b2_c128_over_n96_ratios.csv`](data/b2_c128_over_n96_ratios.csv))

- **Isotropic Sensitivity `S` (ALL gates pass on all 4 cells)**: `S(C128) / S(N96) = 0.4188` across all 8 `(source, grid, ε)` pairs (`σ_max` ratio `= 0.4188`; `256`/seg RMS ratio `= 0.4028`). **`N96` is `2.388×` more sensitive than `C128` to isotropic perturbations on `1720–1740`.**
- **Directional Factor `A` & Gain `G` (Primary `1740` UNRESOLVED under 2-size gate; `1e-8` & early `1721–1726` reported separately)**:
  - **Primary `1740`**: `N96` fails the two-amplitude `G` consistency (`1.77–1.95 > 1.10`) and `1e-7` reconstruction (`0.77–0.98 > 0.20`) gates → formally **UNRESOLVED** at primary endpoint `1740`.
  - **Smaller amplitude `ε = 10⁻⁸` alone**: Both `C128` (`0.0014–0.0018`) and `N96` (`0.098–0.114`) pass reconstruction `≤ 0.20`, yielding **`A(C128)/A(N96) = 49.05–60.46×`** and `G(C128)/G(N96) = 20.54–25.33×` (`256`/seg RMS: `A` ratio `51.35–58.38×`, `G` ratio `20.68–23.52×`).
  - **Early all-gates-passing window (`1721–1726`, [`b2_early_gates_edges.csv`](data/b2_early_gates_edges.csv))**: `C128` passes all gates on all 20 edges (`1721–1740`); `N96` passes all gates continuously through edge `1726` (`G` size `max/min ≤ 1.065`, `1e-7` recon `≤ 0.125`), where `S(C128)/S(N96) ∈ [0.143, 0.677]` while `A(C128)/A(N96)` rises steadily from `4.35×` (`1721`) to **`43.86×` (`1726`)**.
  - **SVD Mechanism ([`b2_svd_diagnostic.csv`](data/b2_svd_diagnostic.csv))**: At `1720`, `|Δa_p|` is `59.6×` smaller in `N96` (`1.475e-9 AU` vs `8.790e-8 AU`), making `v_N96` orthogonal to the rank-1 `σ_1 = 73,897` shear vector to `~10⁻⁵`. At `ε = 10⁻⁷`, the `O(σ_1³ ε² / 6) ~ O(1)` cubic finite-difference arc-curvature bias (verified by `det(M)` scaling exactly `100×` ∝ `ε²`) swamps `G_N96 ≈ 0.75`.

### 4.3 Analytical Pure Keplerian Phase-Shear Control & Stage 16 `D` Reference

- **Pure Keplerian Control ([`b2_kepler_control_1740.csv`](data/b2_kepler_control_1740.csv))**: At `1740` (`ε = 10⁻⁸`), pure 2-body Keplerian motion produces `S_Kep(C128) = 58,755` (`3.80×` full `Y`), `S_Kep(N96) = 45,849` (`1.24×` full `Y`), `S_Kep` ratio `1.281`, **`A_Kep(C128)/A_Kep(N96) = 46.8×`**, and `G_Kep` ratio **`60.0×`** — showing that `O(10⁴)` finite-time `S` and `~50×` directional contrast both arise naturally from integrable orbital-period phase shear acting on the `59.6×` semimajor-axis gap at `1720`.
- **Stage 16 `D` Descriptive Comparison ([`b_stage16_D_descriptive.csv`](data/b_stage16_D_descriptive.csv))**: Cross-solver `128k` `d` on `D` remains tiny (`C128`: `2.401e-7` at `1720` → `8.056e-9` at `1740`, window RMS `1.110e-7`; `N96`: `2.607e-8` → `1.185e-8`, window RMS `1.983e-8`).

![Stage 17 Part B2 Local Response and Kepler Control](figures/fig3_s17_partB2_response.png)

---

## 5. Adjudication of Preregistered Predictions & Interpretive Boundaries

1. **P-B1 (Native Bitwise & Uncrossed Classification)**: **Supported** (4/4 native controls `0`-ULP exact; 144/144 runs `0` guards/`0` timeouts/`0` common-check violations; 16/16 B1 paths uncrossed across all 4 clocks & `64/256`/seg).
2. **P-B2 (B1 Source Swap vs Step Count)**: **Supported** (`C128` source swap reproduces `36.684°`/`36.686°` vs step count `≤ 0.000580°`; `N96` stays `≤ 0.0704°`; phase separation far exceeds orbital-shape change).
3. **P-B3 (B2 Quality Gates, `S` vs `A` & Kepler Control)**: **Partially supported, partially revised**: pure Keplerian `S_Kep ~ O(10⁴)` is supported; all-4-cells gate pass at `1740` is **falsified** on `N96` (`G` 2-size & `1e-7` reconstruction fail due to `O(σ_1³ ε²)` cubic bias on `G ≈ 0.75`); isotropic sensitivity `S` is **decisively reversed** (`S(C128)/S(N96) = 0.4188`); directional alignment `A` (`43.86×` at `1726` all-gates-passing; `49.1–60.5×` at `1740` `ε=10⁻⁸`; `46.8×` in pure Kepler) explains the `~16×` contrast while primary-endpoint `1740` `A` remains strictly labeled unresolved pending post-seal cross-review.
4. **P-B4 (Boundaries)**: Single-team sealed Neon RK8 archive; cross-solver `CC/CN/NC/NN` awaits post-seal exchange. Finite-time amplification (smaller than pure 2-body Keplerian shear) neither establishes long-term chaos nor isolates `10∶2`.
