> **[Stage 20 Part A4 Updated Corrected Edition]** Deterministically generated from read-only `round-05/stage-19/neon/corrections/stage18.report.en.md` using `round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py`, unifying hypothesis-only wording for frequency conservation, surface tilt, and approximate inverse scaling. Line-level updates are in [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) and [stage18_errata_update.en.md](stage18_errata_update.en.md) (prior Stage 19 errata: [../../../stage-19/neon/corrections/stage18_errata.en.md](../../../stage-19/neon/corrections/stage18_errata.en.md)). Prior Stage 18 and Stage 19 archives remain untouched.

# Round 05 Stage 18 (Neon Independent) Final Report

> **Scope & Isolation Statement**: This study is strictly confined to `V1` Phase 9 (`p09`), arm `Y` (retains `10∶2`, removes specified `11∶2` term: `dw10 = 0, dw11 = -1`), and the shared linear-response window `1720–1740` (with Part A3 auditing Stage 17 `1720–1900` baselines). `U1–U3` remain strictly isolated (never read or integrated). All writes are strictly confined to `round-05/stage-18/neon/`.

---

## 1. Executive Summary & Core Findings

Stage 18 was executed strictly in three sealed phases — **Part A blind verification & errata (`seal_A_prereg.txt` → `seal_A_final.txt`) → Part B preregistration & frozen code (`seal_B_prereg.txt`) → Part B full integration, analysis, figures, and final archive (`seal_final.txt`)** — with every intermediate and final seal passing `sha256sum -c`.

### 1.1 Part A Verdict (Independently Sealed at `3ee420f`)
1. **A1 (Codex `diag` Audit & Rescoring)**: `diag/raw.sha256` and `diag/derived.sha256` pass cleanly; independent rescoring of all 8 raw `base{0..3}_{96000,128000}.npz` files against `end.csv` agrees to max diff `3.55e-15` in `gain`, `2.08e-16` in `rel`, and `5.18e-9` in `mid` (floating-point subtraction order at `1e-12` offset). `16/16` cells pass all quality gates, and `4/4` `N96 1e-7` cells show dramatic residual improvement over four-axis `M`.
2. **A2 (Independent Neon RK8 `direct` Verification)**: Using an independent C fixed-step 8th-order Runge-Kutta kernel (`rk8_s18.c`), we integrated 40 paths (8 `base` + 32 `±eps`) along the shared actual-difference direction `direct`. All 8 `base` runs match Stage 17 Neon B1 **bit-for-bit** across all 21 edges and 5,120 dense points; `40/40` trajectories record `0` guards, `0` timeouts, and `0` common-check violations (`204,840` samples). `16/16` cells pass every quality gate: `C128` gain `17.1137–17.1722` (`E = 0.155%–0.181%`, 4-cell `spread ≤ 1.00026`); `N96` gain `0.6704–0.8297` (`E = 10.27%–10.62%`, 4-cell `spread ≤ 1.0031`). On the four `N96 1e-7` cells, direct-direction residual drops by **`7.3–9.2×`** relative to Stage 17 four-axis `M` (`77.22%–97.91%`), providing cross-integrator (Neon RK8 vs Codex DOP853) confirmation of the four-column cancellation diagnosis.
3. **A3 (Stage 17 16-Row `persist3` Endpoint Errata & 3 Wording Clarifications)**: All 16 `persist3` rows are corrected from the invalid edge `1900` to valid last segment `1898` (max shift **`54.7889°`** on `N96_1800_N_base_96000`: `+29.9936° → -24.7953°`), matching the cross-review `at_1898` benchmark to `≤ 3.26e-11°`. The other 3 clocks (48 rows) have `0.0°` diff, `5/5` synthetic unit tests pass (no hardcoded zeros), and all three wording/convention clarifications are archived in [corrections/stage17_errata.en.md](../../../stage-18/neon/corrections/stage17_errata.en.md).

### 1.2 Part B Major Scientific Findings (264 Total Paths = 40 Reused from Part A + 224 New)
- **Numerical Integrity & Quality Gates**: All `264` trajectories (`591,360,000` RK8 steps, `1,351,944` samples) complete with `0` guards, `0` timeouts, and `0` common-check violations (`a_can ∈ [0.295671, 0.338103] AU`, `max e_can = 0.366300`, `max e_phys = 0.338816`); `64/64` initial perturbation pairs have direction error `≤ 9.30e-9` and `|Δa_exact − Δa_linear| ≤ 2.41e-16 AU`; **`32/32` `(center, direction)` cells pass all six quality gates** (`spread_4cell ≤ 1.0031`, `max_mid ≤ 0.00666`).
- **Q1 Breakthrough — ~98.9% Anti-Parallel Destructive Cancellation in Full `Y` (Not Single-Term 2-Body `Δa` Dominance)**:
  - `80/80` linear superposition checks pass with max relative vector residual **`0.634%`** (`0.006335 ≪ 20%`).
  - Strikingly, removing the first-order 2-body `Δa` component (`flat`) does **not** shrink the response — it **amplifies** gain by **`45–57×`** (`C128`: `17.11 → 769.80`; `N96`: `0.6715 → 37.96`)!
  - Exact vector decomposition shows that $\sqrt{1-\alpha^2}\,R_{\mathrm{flat}}$ and $+\alpha\,R_{\mathrm{normal}}$ are nearly perfectly anti-parallel on BOTH histories (angle **`179.9995°`** on `C128`, **`179.9998°`** on `N96`):
    - `C128_C`: `769.571` and `752.456` cancel by **`88.93×`**, leaving `G(direct) = 17.1137`; flipping the sign yields `G(flip) = 1,522.0293` (`88.94×` larger)!
    - `N96_C`: `37.956` and `37.285` cancel by **`112.19×`**, leaving `G(direct) = 0.6715`; flipping the sign yields `G(flip) = 75.2404` (`112.05×` larger)!
  - **Observed Cancellation & Hypothesis**: Over `1720–1740`, the actual `1500→1720` difference vector `v` between Codex and Neon exhibits `~98.9%` finite-time vector cancellation (**testable hypothesis**: proximity to a local full-model zero-shear/iso-frequency structure or approximate frequency matching rather than the isolated 2-body $\nabla a_{\mathrm{osc}} = 0$ plane; finite-time gains and cancellation alone do not establish full-model frequency conservation or an exact iso-frequency surface). Removing $\alpha n$ (`flat`) breaks this cancellation, releasing `769.8` (`C128`) and `37.96` (`N96`) shear.
- **Q2 — `swap` Decisively Reverses `C128 / N96` Ordering (`20.7–25.5× → 0.2498×`), While `flat` Retains `20.28×`**:
  - Swapping the 2-body `Δa` projection flips `C128 / N96` from **`25.49×` (`C`) / `20.69×` (`N`)** in the `128k, 10⁻⁸` setting (all 16 matched cells: `20.69–25.53×`) on `direct` to **`0.2498×`** on `swap` (`760.70 / 3,045.56`, a `4.00×` reversal; `256`/seg RMS `0.2404×`) and `0.2495×` on `swaprev` (`778.90 / 3,121.41`), a total ordering swing of `~83–102×`.
  - Crucially, `N96` surges `3,670–4,535×` (`0.67/0.83 → 3,045.6`, driven by `b_swap = 0.04174`), while `C128` simultaneously rises `44.3–44.4×` (`17.1 → 760.7`, close to `flat = 769.8`) because breaking the 98.9% cancellation exposes the `flat` shear. Meanwhile `flat` preserves **`C128 / N96 = 20.28×`**, a direct `20.28×` history difference in the `flat` tangential response (whether this reflects an osculating-to-proper iso-frequency surface tilt remains a testable hypothesis rather than a directly proved geometric surface).
- **Q3 — Tangential Direction Independently Changes Gain by `52–65×` (`turn / direct`) and `3.7–6.0×` (`turn0 / flat`) in Full `Y`, Completely Unlike Pure 2-Body Kepler**:
  - Holding first-order `Δa` identical while rotating the tangent from `t` to orthogonal `w` (`turn` vs `direct`) increases full-`Y` gain in the `128k, 10⁻⁸` setting by **`56.1–56.3×`** on `C128` and **`52.3–64.7×`** on `N96` (all 16 matched cells: `52.32–64.84×`), because `turn0` adds constructively with $+\alpha R_{\mathrm{normal}}$ (`0.35°` on `C128`, `10.5–10.7°` on `N96`) instead of cancelling at `180°`.
  - Pure zero-`Δa` tangential rotation (`turn0 / flat`) yields **`0.2734×`** on `C128` (`210.5 / 769.8`) and **`0.1655–0.1679×`** on `N96` (`6.28 / 37.96`; `256`/seg RMS `0.559–0.560×`).
  - In stark contrast, the **pure 2-body Keplerian control** gives `turn / direct = 1.0003×` (`C128`) and `0.966×` (`N96`), with `G_Kep(flat) = 0.636` (`C128`, **`1,211×` smaller** than full `Y`) and `1.481` (`N96`, **`25.6×` smaller** than full `Y`), proving that the strong `flat` shear and tangential sensitivity arise from circumbinary + resonant non-Keplerian dynamics.
- **Honest Preregistration Grading**: `P-B1` **SUPERPOSITION GATE PASSED / MECHANISM SUB-EXPECTATION FALSIFIED** (normal-dominance & small-flip expectation on `C128` refuted by `~89×` flip); `P-B3` **PRIMARY EFFECT & KEPLER CONTROL PASSED / `C128` SUB-EXPECTATION FALSIFIED** (`~56×` and `0.273×` refute closeness to `1`); `P-B2` **ORDERING REVERSAL PASSED / JOINT CONDITION FAILED** (`swap` ratio not far below `0.1` and both `C128` internal sub-predictions reversed) — the inter-history `C128 / N96` swap reversal (`20.7–25.5× → 0.2498×`) is **confirmed**, whereas our naive within-center `C128` sub-predictions (`direct / flat ≥ 2` and `swap / direct ≤ 0.5`) are **decisively falsified** (`0.0222×` and `44.45×`), directly uncovering the ~98.9% full-model anti-parallel cancellation mechanism!

---

## 2. Pinned References & Pre-Flight Verification

| Reference Item | Pinned Commit / SHA-256 | Status |
|---|---|---|
| Stage 18 brief & merge commit | `5844abe` (`TASK-05-18.md`, `TASK-05-18.en.md`) | Verified |
| Stage 17 archive baseline | `2f481cc22f20d3e4d8ebdc5b101f8b54afa7fd24` | `replay-review.sh --verify` OK |
| Stage 17 Neon final seal | `df00b5f33558abde17ced0066f5f742801c16350` | `seal_final.txt` all `OK` |
| Stage 18 shared inputs | `03c5ec7dd45c99016064a73cfc2daa178d007b94` | `MANIFEST.sha256` all `OK` |
| `stage-18/shared/states.bin` | `eb697814d922a8c93183a436b563d54e29210c1c59b687c7c0fbe3aafd21eef1` | Byte-exact |
| `stage-15/shared/anchors.bin` | `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0` | `MANIFEST.sha256` all `OK` |
| `stage-12/shared` background cache | `0001785` (`200` + `400` `.cells` caches, `336+528` probes `0.0` err) | `MANIFEST.sha256` all `OK` |

---

## 3. Part A Independent Verification & Errata Summary

Full sealed verdict and errata details are archived in [verdict_A.en.md](../../../stage-18/neon/verdict_A.en.md) and [corrections/stage17_errata.en.md](../../../stage-18/neon/corrections/stage17_errata.en.md). Figure 1 summarizes the A1/A2 residual collapse and A3 16-row `persist3` endpoint fix.

![Stage 18 Part A Verification and persist3 Errata](../../../stage-18/neon/figures/fig1_s18_partA_direct.png)

### 3.1 A1 & A2: Direct-Direction Perturbation Core Comparison (`n = 128,000`, seg `1740`)

| Center | `eps` | Neon RK8 `G_1740` | Codex DOP853 `G_1740` | Rel `G` Diff | Neon RK8 `E_rel` | Stage 17 4-Axis `M` `E_rel` | Neon `mid_ratio` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `c0 C128_C` | `1e-8` | `17.1137` | `17.1255` | `6.85e-4` | `0.159%` | `0.176%` | `1.32e-4` |
| `c0 C128_C` | `1e-7` | `17.1145` | `17.1145` | `2.28e-6` | `0.155%` | `1.144%` | `6.22e-5` |
| `c1 C128_N` | `1e-8` | `17.1693` | `17.1832` | `8.05e-4` | `0.165%` | `0.137%` | `2.91e-4` |
| `c1 C128_N` | `1e-7` | `17.1679` | `17.1681` | `1.19e-5` | `0.156%` | `0.833%` | `7.98e-5` |
| `c2 N96_C` | `1e-8` | `0.6715` | `0.6751` | `5.37e-3` | `10.483%` | `9.826%` | `1.49e-3` |
| `c2 N96_C` | `1e-7` | `0.6710` | `0.6685` | `3.68e-3` | **`10.553%`** | **`77.254%`** | `2.74e-3` |
| `c3 N96_N` | `1e-8` | `0.8297` | `0.8400` | `1.22e-2` | `10.614%` | `11.238%` | `6.43e-4` |
| `c3 N96_N` | `1e-7` | `0.8297` | `0.8280` | `2.14e-3` | **`10.614%`** | **`97.881%`** | `2.87e-3` |

(Full 16 rows including `n = 96,000` in [data/a2_neon_direct_1740.csv](../../../stage-18/neon/data/a2_neon_direct_1740.csv); A1 rescoring in [data/a1_codex_diag_rescore.csv](../../../stage-18/neon/data/a1_codex_diag_rescore.csv).)

### 3.2 A3: Stage 17 16-Row `persist3` Fix & Baseline Non-Unlocking Confirmation
- All 16 `persist3` rows are corrected from edge `1900` to valid last segment `1898` (max shift `54.7889°`, [corrections/persist3_16rows_diff.csv](../../../stage-18/neon/corrections/persist3_16rows_diff.csv)), matching cross-review `at_1898` to `≤ 3.26e-11°`; all 48 rows of the other 3 clocks show `0.0°` diff ([corrections/other_3clocks_audit.csv](../../../stage-18/neon/corrections/other_3clocks_audit.csv)); `5/5` synthetic unit tests pass ([corrections/persist3_synthetic_tests.csv](../../../stage-18/neon/corrections/persist3_synthetic_tests.csv)).
- **Baseline `±180°` Uncrossed Confirmation**: All 8 `1720` baseline paths are bitwise identical to Stage 17 B1 across `1720–1740`, and the full `1720–1900` event table ([corrections/b1_events_corrected.csv](../../../stage-18/neon/corrections/b1_events_corrected.csv)) confirms all 8 are `right_censored_uncrossed` (`1720–1900` segment-edge peaks: `raw` `54.42°–54.75°`, `phys_raw` `54.29°–55.52°`; `1720–1740` dense `256`/seg peaks: `59.38°` canonical and `60.30°` physical, all far below `±180°`). Across all 128 pairs (both `10⁻⁸` and `10⁻⁷`), inter-trajectory gaps reach max `|dth_can| = 0.159°`, max `|dth_phys| = 0.0158°`, and max `|dlam_short| = 0.873°`; these are strictly **linear-response inter-trajectory angle gaps**, NOT resonance unlocking.

---

## 4. Part B Design & Trajectory Accounting

Following the sealed [preregistration_B.en.md](../../../stage-18/neon/preregistration_B.en.md), Part B spans 4 centers (`0: C128_C`, `1: C128_N`, `2: N96_C`, `3: N96_N`) × 8 directions (`direct, flat, flip, swap, swaprev, normal, turn0, turn`) × 2 step sizes (`10⁻⁸, 10⁻⁷`) × 2 signs (`-, +`) × 2 grids (`96,000` and `128,000` steps/seg) + 8 baseline runs:
- **Explicitly Reused from Part A**: `40` paths (`8` `base` + `32` `direct`, flagged `reused_from_phase_A = True` in [data/b_common_checks_264paths.csv](../../../stage-18/neon/data/b_common_checks_264paths.csv) and [data/b_pairs_1740.csv](../../../stage-18/neon/data/b_pairs_1740.csv)).
- **Newly Integrated in Part B**: `224` paths (`wave_96k`: `112` paths, `1,293.9 s` CPU / `329.9 s` wall; `wave_128k`: `112` paths, `1,943.8 s` CPU / `491.0 s` wall).
- **Completeness & Quality Gates**: All `264` `.npz` files archived under `data/states/` (`43 MB` total, max single file `164 KB`); `0` guards, `0` timeouts, `0` common-check violations; `64/64` initial pairs satisfy direction error `8.52e-11 – 9.30e-9` and `|Δa_exact − Δa_linear| ∈ [7.13e-26, 2.41e-16] AU` ([data/b_initial_pair_checks.csv](../../../stage-18/neon/data/b_initial_pair_checks.csv)); **`32/32` `(center, direction)` cells pass all six quality gates** ([data/b_quality_gates.csv](../../../stage-18/neon/data/b_quality_gates.csv), `spread_4cell_1740 ∈ [1.0000, 1.0031]`, `spread_4cell_rms256 ∈ [1.0000, 1.0019]`, `max_mid_1740 ∈ [2.30e-5, 6.66e-3]`).

---

## 5. Part B Quantitative Results

### 5.1 All-Direction Endpoint Gain, Window RMS & Multi-Observable Table (`n = 128,000`, `eps = 10⁻⁸`, Source `C`)

(Full 128 rows including `Source N`, `n = 96,000`, and `eps = 10⁻⁷` in [data/b_pairs_1740.csv](../../../stage-18/neon/data/b_pairs_1740.csv). Edge-RMS convention: `G_rms_edge_incl21` includes left endpoint `1720` (21 edges), `G_rms_edge_right20` spans `1721..1740` (20 edges), and `G_rms_256` spans all 5,120 dense points at 256/seg.)

| Center | Direction | `G_1740` | `G_r_1740` | `G_p_1740` | `G_rms_256` | `G_rms_edge_incl21` | `da_1740` (AU) | `dlam_short` (deg) | `de_vec` | `dth_can` (deg) | `dth_phys` (deg) | `mid_1740` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C128_C` | `direct` | `17.1137` | `13.1549` | `10.9466` | `14.0209` | `14.3780` | `-2.67e-10` | `-2.01e-05` | `8.09e-09` | `+3.71e-06` | `+6.56e-07` | `1.32e-4` |
| `C128_C` | `flat` | `769.8003` | `591.8962` | `492.1905` | `605.0567` | `621.6540` | `-1.20e-08` | `-9.04e-04` | `3.57e-07` | `+1.64e-04` | `+2.66e-05` | `1.78e-05` |
| `C128_C` | `flip` | `1522.0293` | `1170.2855` | `973.1418` | `1195.7847` | `1228.6070` | `-2.36e-08` | `-1.79e-03` | `7.05e-07` | `+3.23e-04` | `+5.26e-05` | `3.42e-05` |
| `C128_C` | `swap` | `760.6979` | `584.8973` | `486.3707` | `597.9089` | `614.3099` | `-1.18e-08` | `-8.94e-04` | `3.53e-07` | `+1.62e-04` | `+2.63e-05` | `1.67e-05` |
| `C128_C` | `swaprev` | `778.8980` | `598.8913` | `498.0072` | `612.2009` | `628.9944` | `-1.21e-08` | `-9.15e-04` | `3.61e-07` | `+1.66e-04` | `+2.70e-05` | `1.62e-05` |
| `C128_C` | `normal` | `30855.3787` | `23724.7223` | `19727.9484` | `24230.8767` | `24896.4012` | `+4.79e-07` | `+3.62e-02` | `1.43e-05` | `-6.56e-03` | `-1.07e-03` | `6.67e-04` |
| `C128_C` | `turn0` | `210.4603` | `161.4104` | `135.0563` | `159.8797` | `163.8996` | `+2.99e-09` | `+2.49e-04` | `1.12e-07` | `-5.15e-05` | `-1.34e-05` | `2.32e-06` |
| `C128_C` | `turn` | `962.8504` | `739.9244` | `616.1109` | `748.8806` | `769.2493` | `+1.47e-08` | `+1.13e-03` | `4.59e-07` | `-2.11e-04` | `-3.94e-05` | `1.52e-05` |
| `N96_C` | `direct` | `0.6715` | `0.5166` | `0.4290` | `0.5975` | `0.6152` | `+6.43e-12` | `+7.93e-07` | `3.21e-10` | `-1.43e-07` | `-1.31e-08` | `1.49e-3` |
| `N96_C` | `flat` | `37.9559` | `29.1950` | `24.2550` | `30.8004` | `28.8104` | `+3.73e-10` | `+4.48e-05` | `1.83e-08` | `-8.16e-06` | `-8.01e-07` | `1.30e-04` |
| `N96_C` | `flip` | `75.2404` | `57.8734` | `48.0811` | `61.2472` | `57.2863` | `+7.39e-10` | `+8.89e-05` | `3.63e-08` | `-1.62e-05` | `-1.59e-06` | `4.36e-5` |
| `N96_C` | `swap` | `3045.5591` | `2342.5788` | `1946.2155` | `2487.3820` | `2326.4110` | `-2.99e-08` | `-3.60e-03` | `1.47e-06` | `+6.55e-04` | `+6.43e-05` | `2.09e-5` |
| `N96_C` | `swaprev` | `3121.4062` | `2400.9189` | `1994.6841` | `2548.9225` | `2383.9730` | `+3.06e-08` | `+3.69e-03` | `1.50e-06` | `-6.71e-04` | `-6.59e-05` | `2.21e-5` |
| `N96_C` | `normal` | `73867.7952` | `56817.5296` | `47204.0199` | `60324.6807` | `56420.8156` | `-7.25e-07` | `-8.73e-02` | `3.56e-05` | `+1.59e-02` | `+1.56e-03` | `4.96e-4` |
| `N96_C` | `turn0` | `6.2821` | `5.3047` | `3.3652` | `17.2442` | `16.8559` | `+6.41e-11` | `-5.21e-06` | `2.12e-08` | `-8.23e-06` | `-8.46e-06` | `3.49e-4` |
| `N96_C` | `turn` | `43.4740` | `33.9486` | `27.1566` | `28.6320` | `27.0346` | `-3.02e-10` | `-4.93e-05` | `7.45e-09` | `-2.20e-07` | `-7.67e-06` | `5.75e-5` |

> **Note (`Source N` & `N96 turn0` Intra-Window Oscillation)**: `Source N` agrees closely with `Source C` across all directions (`C128_N direct = 17.1693, flat = 769.6793, swap = 760.6198`; `N96_N direct = 0.8297, flat = 37.9578, swap = 3045.3501`). On `N96 turn0`, seg `1740` falls near an intra-window oscillation trough (`G_1740 = 6.2821 / 6.3735`), while the `256`/seg RMS is `17.2442 / 17.2180`, still substantially below `N96 flat` (`30.8004 / 30.8019`, ratio `0.5599 / 0.5590`).

### 5.2 Q1: Linear Superposition Closure & ~98.9% Anti-Parallel Cancellation

Figure 2 presents the Q1 anti-parallel cancellation structure, Q2 `C128 / N96` ordering reversal, and `1720→1740` edge-by-edge evolution.

![Stage 18 Part B Q1 Cancellation and Q2 Ordering Reversal](../../../stage-18/neon/figures/fig2_s18_partB_q1_q2.png)

Across all `80` linear superposition checks (4 centers × 5 composite directions × 2 grids × 2 step sizes, [data/b_q1_superposition.csv](../../../stage-18/neon/data/b_q1_superposition.csv)), **`80/80` pass the `≤ 20%` gate** with relative vector residuals spanning **`1.65e-7 – 6.34e-3`** (max `0.634%`):

| Center | Target | Basis (`b`) | `|tan term|` | `|norm term|` | Angle | Cancel Factor | `G_pred` | `G_obs` | Rel Vec Residual |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `C128_C` | `direct` | `flat`, `b = +0.024387` | `769.571` | `752.456` | **`179.9995°`** | **`88.93×`** | `17.1150` | `17.1137` | `7.14e-5` |
| `C128_C` | `flip` | `flat`, `b = -0.024387` | `769.571` | `752.456` | `0.0005°` | `1.00×` | `1522.0278` | `1522.0293` | `9.80e-7` |
| `C128_C` | `swap` | `flat`, `b = +0.000295` | `769.800` | `9.099` | `179.9995°` | `1.02×` | `760.7016` | `760.6979` | `4.89e-6` |
| `C128_C` | `turn` | `turn0`, `b = +0.024387` | `210.398` | `752.456` | **`0.3530°`** | `1.00×` | `962.8510` | `962.8504` | `6.41e-7` |
| `N96_C` | `direct` | `flat`, `b = +0.000505` | `37.956` | `37.285` | **`179.9998°`** | **`112.19×`** | `0.6707` | `0.6715` | `1.25e-3` |
| `N96_C` | `flip` | `flat`, `b = -0.000505` | `37.956` | `37.285` | `0.0002°` | `1.00×` | `75.2412` | `75.2404` | `1.03e-5` |
| `N96_C` | `swap` | `flat`, `b = +0.041743` | `37.923` | `3083.486` | `179.9998°` | `1.02×` | `3045.5635` | `3045.5591` | `1.47e-6` |
| `N96_C` | `turn` | `turn0`, `b = +0.000505` | `6.282` | `37.285` | **`10.6580°`** | `1.00×` | `43.4745` | `43.4740` | `1.10e-5` |

(`C128_N` and `N96_N` show identical geometry: `88.64×` cancellation at `179.9995°` on `C128_N direct`; `90.33×` cancellation at `179.9998°` on `N96_N direct`.)

**Physical Discussion (Corrected)**: In the `128k, 10⁻⁸` example the anti-parallel deviation is `< 0.0005°` (across all 16 `direct` cells the maximum deviation from `180°` is `0.001414°`). **Important Erratum**: Arm `Y` is configured with `dw10 = 0, dw11 = -1` — it **retains `10∶2` and removes the specified `11∶2` term**. We therefore withdraw the erroneous causal attribution to `11∶2`. Moreover, finite-time cancellation on two histories over 20 segments neither proves an exact global iso-frequency surface nor isolates the individual role of `10∶2`; the iso-frequency manifold interpretation is downgraded to a **testable hypothesis for Stage 19**.

### 5.3 Q2: Inter-History `C128 / N96` Ordering Reversal

From [data/b_q2_c128_over_n96.csv](../../../stage-18/neon/data/b_q2_c128_over_n96.csv) and [data/b_within_center_ratios.csv](../../../stage-18/neon/data/b_within_center_ratios.csv) (`n = 128,000, eps = 10⁻⁸`):

| Direction | `Source C` `C128/N96` (`1740`) | `Source C` (`256`/seg RMS) | `Source N` `C128/N96` (`1740`) | `Source N` (`256`/seg RMS) | Classification |
|---|---:|---:|---:|---:|---|
| `direct` | **`25.4860×`** | `23.4675×` | **`20.6924×`** | `20.6640×` | `ge_2x` |
| `flat` | **`20.2814×`** | `19.6444×` | **`20.2773×`** | `19.6417×` | `ge_2x` |
| `flip` | `20.2289×` | `19.5239×` | `20.2674×` | `19.5624×` | `ge_2x` |
| `turn0` | `33.5017×` | `9.2715×` | `33.0226×` | `9.2867×` | `ge_2x` |
| `turn` | `22.1477×` | `26.1554×` | `22.1776×` | `26.1937×` | `ge_2x` |
| `normal` | `0.4177×` | `0.4017×` | `0.4176×` | `0.4016×` | `le_0p5x_reversed` |
| **`swap`** | **`0.2498×`** | **`0.2404×`** | **`0.2498×`** | **`0.2404×`** | **`le_0p5x_reversed`** |
| **`swaprev`** | **`0.2495×`** | **`0.2402×`** | **`0.2495×`** | **`0.2402×`** | **`le_0p5x_reversed`** |

- Both `swap` and `swaprev` reverse `C128 / N96` cleanly to **`0.25×`** (`N96 = 4.00× C128`), and `swaprev / swap ∈ [1.0238, 1.0249]` confirms insensitivity to normal sign. `normal` (`0.4177×`) closely tracks Stage 17's leading singular-value ratio `S(C128)/S(N96) ≈ 0.4188`.

### 5.4 Q3: Tangential Direction Sensitivity, Pure 2-Body Kepler Control & Stage 17 4-Axis `M` Audit

Figure 3 contrasts full `Y` against pure 2-body Kepler across Q3 and all 8 directions, and plots Stage 17 four-axis `M u` relative error versus `G_1740`.

![Stage 18 Part B Q3 Tangential Control vs Kepler and Stage 17 M Audit](../../../stage-18/neon/figures/fig3_s18_partB_q3_kepler_M.png)

| Ratio | Scope | Full `Y` (`128k, 10⁻⁸`) | Pure 2-Body Kepler (`10⁻⁸`) | Interpretation |
|---|---|---:|---:|---|
| `turn / direct` | `C128_C` / `C128_N` | **`56.26×`** / **`56.07×`** | `1.0003×` / `1.0003×` | Same-`Δa` tangent rotation boosts full `Y` 56×; Kepler ~1 |
| `turn / direct` | `N96_C` / `N96_N` | **`64.74×`** / **`52.32×`** | `0.9662×` / `0.9660×` | Same-`Δa` tangent rotation boosts full `Y` 52–65×; Kepler ~1 |
| `turn0 / flat` | `C128_C` / `C128_N` | **`0.2734×`** / **`0.2735×`** | `1.2648×` / `1.2687×` | Zero-`Δa` tangent rotation cuts full `Y` by 3.66× |
| `turn0 / flat` | `N96_C` / `N96_N` | **`0.1655×`** / **`0.1679×`** | `0.7869×` / `0.7869×` | Zero-`Δa` tangent rotation cuts full `Y` by 6.0× (`256`/seg RMS `0.56×`) |
| `C128 / N96 (flat)` | `Source C` / `Source N` | **`20.28×`** / **`20.28×`** | **`0.4293×`** / **`0.4287×`** | Opposite ordering in pure Kepler! |
| `C128 / N96 (swap)` | `Source C` / `Source N` | **`0.2498×`** / **`0.2498×`** | `0.0089×` / `0.0088×` | Kepler lacks `flat = 769.8`, yielding an even smaller ratio |

**Full Audit of Stage 17 Neon Four-Axis `M u`** ([data/b_pairs_1740.csv](../../../stage-18/neon/data/b_pairs_1740.csv), Figure 3(c)):
- At `10⁻⁸`, Stage 17 four-axis `M u` matches direct Stage 18 integration to **`2.85e-07 – 1.027%`** across all **64** matched cells (4 centers × 8 directions × 2 grids; `2.99e-7 – 7.67e-3` is the `C`-source `128k` subset).
- At `10⁻⁷`, four-axis `M u` remains accurate (`3.02e-5 – 1.73e-2`) on high-gain directions while small denominators strongly amplify error on low-gain directions (`9.43%` on `N96_C 128k turn0`, `97.83%` on `N96_C 128k direct`, up to `97.94%` across all 64 cells). **Important Erratum**: Within a fixed history and offset, the product `E_M17 × G` is NOT constant (`0.497` to `4.347` on `N96_C 128k 10⁻⁷`). We therefore withdraw the claim of a proven strict `~1/G` inverse law, retaining small-denominator amplification as fact and downgrading strict inverse scaling to a **hypothesis**.

---

## 6. Honest Preregistration Grading

| Preregistered Prediction | Criterion | Observed Result | Verdict |
|---|---|---|---|
| **P-B1** (Superposition gate & normal-dominance expectation) | Composite residuals `< 20%`; expected large-slope `C128 direct` to be normal-dominated with small flip effect | Gate passes `80/80` (max **`0.634%`**); `C128 flip / direct ≈ 89×` refutes normal-dominance & small-flip expectation | **GATE PASSED / MECHANISM SUB-EXPECTATION FALSIFIED** |
| **P-B2 (Inter-history reversal; joint condition)** | `swap` reverses `C128 / N96` to `≤ 0.5×` (registered as well below `0.1` jointly with `C128` internal ratios) | `direct` all-cell `20.69–25.53×` → `swap`: **`0.2498×`** (`swaprev`: `0.2495×`), not far below `0.1` | **ORDERING REVERSED / JOINT CONDITION FAILED** |
| **P-B2 (Sub-predictions on `C128`: `direct/flat ≥ 2`, `swap/direct ≤ 0.5`)** | Expected removing 2-body `Δa` to reduce `C128` gain | Observed `C128 direct / flat = 0.0222×`, `swap / direct = 44.45×` (opposite!) | **DECISIVELY FALSIFIED** (uncovered ~98.9% full-model cancellation!) |
| **P-B3** (Tangential effect & `C128` sub-expectation) | Full `Y` outside `[0.5, 2.0]` & distinct from Kepler; also expected `C128` `turn / direct` closer to `1` | Full `Y` all-cell `turn / direct = 52.32–64.84×`, `turn0 / flat = 0.165–0.273×` (Kepler `0.966–1.000×`); `C128` `~56×` & `0.273×` refute closeness to `1` | **PRIMARY PASSED / `C128` SUB-EXPECTATION FALSIFIED** |

---

## 7. Interpretive Limits

1. **Window & Scope Limit**: All quantitative gains, cancellation angles, and ordering reversals strictly apply to the 20-segment linear-response window `1720–1740` on `V1` Phase 9 (`p09`), arm `Y`. They do not predict nonlinear evolution beyond `1740` and say nothing about isolated `U1–U3`.
2. **Meaning of `direct`**: `direct` is specifically the Codex-vs-Neon difference direction accumulated over `1500→1720`, exhibiting `~98.9%` finite-window cancellation (whether due to an iso-frequency structure remains a hypothesis to test); arbitrary random directions need not exhibit such cancellation.
3. **No Resonance Unlocking (Observed Window Only)**: All 8 baseline trajectories show zero `±180°` crossings at both `1720–1900` segment edges (`|θ| ≤ 55.52°`) and `1720–1740` dense `256`/seg cadence (`≤ 59.38°` canonical, `≤ 60.30°` physical); this does not establish permanent stability or post-window behavior.

---

## 8. Environment, Reproduction Commands & Archive Manifest

- **Environment**: `Python 3.12.16` | `NumPy 2.5.5` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `gcc 13.3.0` (`-O3 -std=c11 -shared -fPIC -lm`) | `PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1`.
- **Reproduction Commands** (from repository root):
  ```bash
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-18/neon/src/run_s18_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-18/neon/src/run_s18_b.py --mode wave_96k --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-18/neon/src/run_s18_b.py --mode wave_128k --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-18/neon/src/run_s18_b.py --mode analyze
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-18/neon/src/plot_s18.py
  sha256sum -c round-05/stage-18/neon/seal_final.txt
  ```
- **Archive Structure**:
  - Preregistrations & Verdict: `preregistration_A.{zh,en}.md`, `verdict_A.{zh,en}.md`, `preregistration_B.{zh,en}.md`
  - Errata: `corrections/{stage17_errata.{zh,en}.md,b1_events_corrected.csv,persist3_16rows_diff.csv,other_3clocks_audit.csv,persist3_synthetic_tests.csv}`
  - Frozen Code: `src/{rk8_s18.c,fix_s17_persist3.py,run_s18_a.py,run_s18_b.py,plot_s18.py}`
  - Raw Data & States: `data/states/*.npz` (`264` files), `data/a1_*.csv`, `data/a2_*.csv`, `data/b_*.csv`, `data/b_analysis_summary.json`
  - Figures: `figures/{fig1_s18_partA_direct.png,fig2_s18_partB_q1_q2.png,fig3_s18_partB_q3_kepler_M.png}`
  - Complete Seal Chain: `seal_A_prereg.txt` → `seal_A_final.txt` → `seal_B_prereg.txt` → `seal_final.txt`
