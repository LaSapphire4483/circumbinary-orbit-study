# Round 05 Stage 19 (Neon Independent) Final Report

> **Timestamp (Perth time)**: `2026-12-30T18:14:00+08:00`
> **Scope & Isolation Statement**: Strictly confined to `V1` Phase 9 (`p09`), shared `1720` centers (`states.bin` zero-based rows `0, 33, 66, 99`), and window `1720–1740` (`H = 15.496846586151104` yr). Model `Y` retains `10∶2` and removes the specified `11∶2` term (`dw10 = 0, dw11 = -1`); control `Y−10` starts from the identical canonical state, keeps `11∶2` removed, and smoothly ramps removal of `10∶2` over first-segment RK phase `u ∈ [0.45, 0.55]`. `U1–U3` strictly isolated. All writes strictly confined to `round-05/stage-19/neon/`; archived files strictly read-only.

---

## 1. Executive Summary & Answers to the Three Core Questions

Stage 19 followed the strict sealed sequence — **Part A preregistration (`d21924c`) → Part A verification, errata & sealed verdict (`64725d0`) → Part B preregistration (`ff429d5`) → Part B variational integration, analysis, figures & final seal** — with zero access to the other side's Stage 19 implementation.

### 1.1 Part A Verification & Stage 18 Errata (Full Sealed Details in [verdict_A.en.md](verdict_A.en.md))
- **Native Replay (`native_replay`)**: Unmodified `stage-18/neon/src/rk8_s18.c` replayed all `20` `N96` paths (`4` baselines + `16` `direct` signed runs) with **`20/20` bitwise zero difference** and `0` guards.
- **Seg `1730` Discrepancy Reproduction (`archived_rescore`)**: Independently recomputed from Codex and Neon raw `.npz` states: `N96, C, 128k, 10⁻⁷, 1730` gives Codex `G = 0.000936`, `mid = 0.936545` vs Neon `G = 0.001990`, `mid = 0.554682`, **fully reproducing the `2.126×` discrepancy** (`≤ 3.33e-16` max `G/E` diff vs 64 `matched.csv` rows; `0` flag mismatches vs `unresolved.csv`). Switching midpoint arithmetic order (`sum_first` vs `sub_first`) changes `mid` by at most `2.14e-6` with **`0` gate flips**.
- **Stage 18 Report Corrections (A4)**: All `16` raw-state midpoints (`C, 128k, 10⁻⁸`) match sealed CSV within `2.17e-19`, confirming all `8` replacements in `report_fixes.csv`. Complete corrected reports ([corrections/stage18.report.zh.md](corrections/stage18.report.zh.md), [corrections/stage18.report.en.md](corrections/stage18.report.en.md), 23 line edits each, all 58 relative links verified OK) withdraw the erroneous `11∶2` attribution, downgrade iso-frequency and strict `1/G` claims to hypotheses, restore all-grid bounds and historical-zero-aligned `256`/seg baseline angle peaks (`59.379025° / 60.299674°`), and transparently preserve all failed sub-predictions. Original Stage 18 files remain untouched.

### 1.2 Part B Core Findings (`16/16` Variational Runs Qualified, `0` Safety Violations)
Using exact 4-tangent forward-mode Automatic Differentiation (`Dual4`) for the canonical L20 Hessian plus exact closed-form 3-body Hessian in 13-stage RK8+Kahan (`dM/dt = J_norm M`, `dξ/dt = J_norm ξ`):
- **Numerical Fidelity**: Pre-flight AD vs 4th-order CD matches to `2.32e-12` (`h=1e-4`), local symplecticity `8.22e-17`; pure-Kepler RK8 vs analytic STM matches to `2.00e-9` across 20 segs; `8/8` `Y` baselines match Stage 18 **bit-for-bit**; `4/4` `6,400`/seg fine arrays nest `256`/seg with **`0.0` diff**; **`16/16` runs pass every qualification gate** (`symp ≤ 1.05e-5`, `col_vs_Mv_rel ≤ 8.03e-7`, `grid_96k_vs_128k_rel ≤ 2.93e-10`).
- **Question 1 (Do both terms respond along a common phase direction?) — YES, with `≥ 99.7%` Rank-1 Phase-Flow Collapse**:
  - Across all 4 centers of `Y` at seg `1740`, squared projections of BOTH `T = Mt` and `N = Mn` onto the instantaneous normalized Kepler flow $\hat{f}_K = \mathrm{unit}(p, -r/|r|^3)$ are **`0.99966` (`C128`) and `0.99961` (`N96`)** (`0.99770 / 0.99773` on late window `(1735, 1740]`), far above `0.90`; singular-value ratios of `[T, N]` reach **`4.60×10⁶` (`C128`) and `6.72–6.86×10⁸` (`N96`)**.
  - On `1740` and `(1735, 1740]`, `ρ = ‖A+B‖/(‖A‖+‖B‖) ∈ [0.00813, 0.01143]` (`≤ 0.02` everywhere), with **`99.44%–100.00%`** of residual energy `‖A+B‖²` coming from magnitude mismatch `(‖A‖ − ‖B‖)²` rather than angular misalignment.
  - **Analytic Pure Kepler Control**: Surprisingly, pure 2-body Kepler ALSO yields `proj²(T) = 0.99185 / 0.99953` and `proj²(N) = 1.00000` at `1740` (**falsifying our `P-B2` sub-prediction that Kepler `proj²(T) < 0.90`**), yet exhibits ZERO cancellation (`ρ_Kepler = 0.99956–0.99999`) because `‖A‖ ~ 0.64–1.48 ≪ ‖B‖ ~ 46–2866`.
- **Question 2 (Which weight minimizes net response, and does it transfer forward?) — Transfers cleanly on `C128`, FAILS `≤ 0.05` on `N96` due to `~11.5%` Weight Drift**:
  - Fitting `c* = −Σ(T·N)/Σ‖N‖²` strictly on `(1720, 1725]` (`1,280` right endpoints) and freezing it on `(1735, 1740]`:
    - **`C128` (`Y`)**: `c* = 0.025399` (`c*/c₀ = 1.0412`) achieves **`RMS(c*)/RMS(0) = 0.01774 ≤ 0.05` (PASS)**, vs late optimum `c_opt = 0.024956` (`0.00020`).
    - **`N96` (`Y`)**: `c* = 0.000460` (`c*/c₀ = 0.9109`), because `N96` does not even enter `ρ ≤ 0.02` until `t = 1725.25–1725.53` (after the early window!). The optimal weight drifts `+11.5%` to `c_opt = 0.000513` in `(1735, 1740]`, leaving early-fitted **`RMS(c*)/RMS(0) = 0.10379 > 0.05` (FAILS universal `P-B3`!)**, whereas `c₀ = 0.000505` yields `0.01613 / 0.02031` and `c_opt` yields `0.00122`. This directly demonstrates finite-time drift of the optimal cancelling weight, ruling out a strictly constant global tangent ratio.
- **Question 3 (Does near cancellation survive removal of the specified `10∶2` term?) — Splits sharply by history: DESTROYED at `direct` on `N96` (`ρ` surges `12–15×`), while rank-1 cancellation survives at a shifted weight (`+1–3×10⁻⁴`)**:
  - Paired identical-start `Y` vs `Y−10` runs show large base-orbit displacement (`dy_1740 = 2.35–2.55`) and tangent-map change (`dM_rel = 1.61–2.04`), with striking history divergence at `direct` (`c₀`):
    - **`C128` (`Y−10`)**: `ρ(1740) = 0.01747 / 0.01751` (still `≤ 0.02`, `85.5%` residence), `c*_{Y−10} = 0.025386` vs `c*_Y = 0.025399` (`0.9995×`), and transferred `Y` weight gives `0.00490`!
    - **`N96` (`Y−10`)**: `ρ(1740)` surges **`12.2–14.9×`** to **`0.13283 / 0.13494`** (destroying `ρ ≤ 0.02`; residence collapses from `72.3–73.7%` to `2.5–2.6%`, `G_direct` jumps `18.5–22.6×` to `15.16 / 15.37`, and `Y`-weight transfer degrades to `0.3000`), **falsifying universal `P-B4`**!
    - **Unifying Quantitative Explanation**: Rank-1 phase collapse STILL holds in `N96 Y−10` (`proj² = 0.9983 / 0.9981`, `σ₁/σ₂ = 4.35×10⁵`), and the retrospective late optimum `c_opt(Y−10) = 0.000657` still cancels by **`141×`** (`R(opt)/R(0) = 0.00707`). Removing `10∶2` shifts `c_opt` by a comparable absolute amount on both histories (`+0.00032` on `C128`, `+0.000144` on `N96`) — only `1.3%` of `C128`'s `c₀ = 0.02439`, but **`28.5%`** of `N96`'s tiny `c₀ = 0.000505`, selectively breaking `N96`'s fixed-`c₀` cancellation!

---

## 2. Pre-Flight Validation & Variational Quality

- **Pre-Flight** ([data/b_preflight_checks.json](data/b_preflight_checks.json)): `200+400` ephemeris seams `0.0` diff, `336+528` probes `0.0` err; `Dual4` AD vs 4th-order CD `2.32e-12` (`h=1e-4`), `1.29e-11` (`1e-5`), `1.08e-10` (`1e-6`), `1.27e-9` (`1e-7`), local symplecticity `8.22e-17`; pure-Kepler RK8 vs analytic complex-step STM `max_y = 3.18e-10`, `max_M_rel = 2.00e-9`; 1-seg pilot bitwise identical to Stage 18.
- **16-Run Variational Quality** ([data/b_variational_quality.csv](data/b_variational_quality.csv)): `0` guards and `0` safety violations across `81,936` samples; at `1740`, `symp ≤ 1.05e-5`, `cond(M) ∈ [9.58e8, 9.62e9]`, `col_vs_Mv_rel ≤ 8.03e-7` (at deep trough `Y c2 1730`: `col_abs = 2.46e-8`, `col_rel = 1.30e-5`), `grid_96k_vs_128k_rel ≤ 2.93e-10` (`1.03e-8` at `1730`). **`16/16` qualified across `1730, 1740, late, rms5120`.**

---

## 3. B1: Seg `1730` Discrepancy Decomposition & `[1729, 1731]` Cadence Convergence

Figure 1 displays the `6,400`/seg variational troughs and the exact seg `1730.0` decomposition.

![Stage 19 Part B1 High-Cadence Trough and Seg 1730 Decomposition](figures/fig1_s19_b1_trough_1730.png)

### 3.1 `[1729, 1731]` Nested Cadence Table (`Y, N96, n = 128,000`, full data in [data/b1_trough_cadences.csv](data/b1_trough_cadences.csv))

| Center | Cadence/seg | Earliest `t_min` | `G_min(ξ)` | `G(M v_real8)` | `G_prev` | `G_next` | Secondary Trough `sec1` | Censoring | `96k` vs `128k` Gate |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| `c2 (C)` | `64` | `1729.9843750` | `0.0004685` | `0.0006024` | `0.001548` | `0.001892` | `0.00429 @ 1730.04688` | Uncensored | — |
| `c2 (C)` | `256` | `1729.9804688` | `0.0003724` | `0.0002798` | `0.000974` | `0.000468` | `0.00171 @ 1730.00391` | Uncensored | — |
| `c2 (C)` | `1280` | `1729.9820313` | `0.0002618` | `0.0002938` | `0.000291` | `0.000294` | `0.00144 @ 1729.96172` | Uncensored | — |
| **`c2 (C)`** | **`6400`** | **`1729.9818750`** | **`0.0002617`** | `0.0002809` | `0.000264` | `0.000262` | `0.00144 @ 1729.96156` | **Uncensored** | **`Δt = 0.0`, rel `2.26e-9` (PASS)** |
| **`c3 (N)`** | **`6400`** | **`1729.2653125`** | **`0.0003041`** | `0.0004135` | `0.000307` | `0.000306` | `0.00176 @ 1729.23703` | **Uncensored** | **`Δt = 0.0`, rel `4.86e-8` (PASS)** |

### 3.2 Seg `1730` & `1740` Four-Factor Decomposition ([data/b1_1730_1740_decompose.csv](data/b1_1730_1740_decompose.csv))
- At `c2 (N96_C) 1730.0`: continuous linear `G_ξ = 0.001892` (`96k` vs `128k` diff `1.03e-8`), where `‖A‖ ≈ ‖B‖ ≈ 21.39` (`ρ = 0.00004`, immediately beside the `‖A‖ − ‖B‖` sign-crossing trough at `1729.981875`).
- Initial-byte rounding shifts `G` to `0.002115` (`+2.23e-4`, `+11.8%`) at `10⁻⁸` and `0.001919` (`+2.69e-5`, `+1.4%`) at `10⁻⁷`; Neon `128k` finite-offset nonlinearity adds `4.49e-5` (`10⁻⁸` → `0.002160`) and `7.09e-5` (`10⁻⁷` → `0.001990`), whereas any `~5×10⁻⁵` relative solver/offset shift in `|A| ≈ |B| ≈ 21.39` moves Codex `128k 10⁻⁷` to `0.000936` (`2.13×` swing).
- Provider shift separates `c3`'s trough (`1729.2653`, `G_ξ(1730) = 0.092837`) from `c2` (`1729.9819`), with the actual finite handoff gap trough sitting squarely between them (`0.00029 @ 1729.6055`, `G_act(1730) = 0.04736`). At `1740.0`, all estimates agree within `≤ 0.1%`.

---

## 4. B2: Phase-Flow Dominance, Timing & Pure Kepler Control

Figure 2 summarizes `ρ(t)`, `[T, N]` singular-value collapse, phase-flow alignment, and nonnegative residual shares (full tables: [data/b2_geometry_summary.csv](data/b2_geometry_summary.csv), [data/b2_geometry_edges.csv](data/b2_geometry_edges.csv), [data/b2_timing_rho002.csv](data/b2_timing_rho002.csv), [data/b2_kepler_control.csv](data/b2_kepler_control.csv)).

![Stage 19 Part B2 Phase-Flow Collapse, Cancellation Timing and Residual Anatomy](figures/fig2_s19_b2_geometry_timing.png)

| Model | Center | Window | `‖A‖` | `‖B‖` | `‖A+B‖` | `ρ` | `180°−θ` | `shMag` | `shAng` | `σ₁/σ₂` | `proj²(T)` | `proj²(N)` | `ρ_flip` | `ρ_turn` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Y` | `C128_C` | `1740` | `769.57` | `752.46` | `17.114` | **`0.01124`** | `0.00050°` | `1.0000` | `0.0000` | `4.60e6` | **`0.99966`** | **`0.99966`** | `1.0000` | `1.0000` |
| `Y` | `C128_C` | `late` | `1020.34` | `997.36` | `22.977` | **`0.01139`** | `0.01142°` | `0.9999` | `0.0001` | `2.01e5` | **`0.99770`** | **`0.99770`** | `1.0000` | `0.9995` |
| `Y` | `N96_C` | `1740` | `37.96` | `37.29` | `0.671` | **`0.00892`** | `0.00017°` | `1.0000` | `0.0000` | `6.72e8` | **`0.99961`** | **`0.99961`** | `1.0000` | `0.9979` |
| `Y` | `N96_C` | `late` | `50.88` | `50.06` | `0.821` | **`0.00813`** | `0.06979°` | `0.9944` | `0.0056` | `1.60e6` | **`0.99773`** | **`0.99773`** | `1.0000` | `0.5243` |
| `Y−10` | `C128_C` | `1740` | `1261.00` | `1217.70` | `43.301` | **`0.01747`** | `0.02621°` | `0.9998` | `0.0002` | `8.66e4` | **`0.99750`** | **`0.99746`** | `1.0000` | `0.9955` |
| `Y−10` | `N96_C` | `1740` | `64.65` | `49.49` | `15.162` | **`0.13283`** | `0.19959°` | `0.9998` | `0.0002` | `4.35e5` | **`0.99834`** | **`0.99805`** | `1.0000` | `0.7393` |
| `Kepler` | `C128_C` | `1740` | `0.64` | `2865.68` | `2865.04` | `0.99956` | — | — | — | `2.04e6` | `0.99185` | `1.00000` | — | — |
| `Kepler` | `N96_C` | `1740` | `1.48` | `46.28` | `47.77` | `0.99999` | — | — | — | `2.86e6` | `0.99953` | `1.00000` | — | — |

- **`ρ ≤ 0.02` Residence (`dense_256`, `5,120` pts, `128k`)**: `Y C128_C/N`: first `1720.9375`, `83.4%/83.3%`, max run `16.379` segs (`15/14` exits); `Y N96_C/N`: first `1725.531/1725.25`, `72.3%/73.7%`, max run `14.461/14.742` segs (`1` exit); `Y−10 C128_C/N`: first `1722.355`, `85.5%/85.3%`, max run `16.402/16.348` segs (`85/88` threshold crossings); **`Y−10 N96_C/N`**: collapses to **`2.6%/2.5%`**, max run **`0.492/0.480` segs** (`7/6` exits, `6/5` re-entries).

---

## 5. B3: Time-Split Transfer & Paired `Y` vs `Y−10` Controls

Figure 3 shows early-to-late transfer ratios, weight drift, and paired `Y` vs `Y−10` shifts (full tables: [data/b3_timesplit_fit.csv](data/b3_timesplit_fit.csv), [data/b3_y_vs_y10_paired.csv](data/b3_y_vs_y10_paired.csv)).

![Stage 19 Part B3 Time-Split Transfer and Paired Y vs Y-10 Controls](figures/fig3_s19_b3_timesplit_y10.png)

| Model | Center | `c₀` | Early `c*` | Late `c_opt` | `c*/c₀` | `RMS(c*)/RMS(0)` | `RMS(c₀)/RMS(0)` | `RMS(c_opt)/RMS(0)` | `Y`-Weight `RMS(c*_Y)/RMS(0)` | Gate `≤ 0.05` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Y` | `C128_C` | `0.024394` | `0.025399` | `0.024956` | `1.0412` | **`0.01774`** | `0.02252` | `0.00020` | `0.01774` | **PASS** |
| `Y` | `C128_N` | `0.024392` | `0.025399` | `0.024956` | `1.0413` | **`0.01774`** | `0.02259` | `0.00020` | `0.01774` | **PASS** |
| `Y` | `N96_C` | `0.000505` | `0.000460` | `0.000513` | `0.9109` | **`0.10379`** | `0.01613` | `0.00122` | `0.10379` | **FAIL** |
| `Y` | `N96_N` | `0.000503` | `0.000460` | `0.000513` | `0.9148` | **`0.10378`** | `0.02031` | `0.00122` | `0.10378` | **FAIL** |
| `Y−10` | `C128_C` | `0.024394` | `0.025386` | `0.025276` | `1.0407` | **`0.00440`** | `0.03493` | `0.00079` | **`0.00490`** | **PASS** |
| `Y−10` | `C128_N` | `0.024392` | `0.025386` | `0.025277` | `1.0407` | **`0.00440`** | `0.03501` | `0.00079` | **`0.00489`** | **PASS** |
| `Y−10` | `N96_C` | `0.000505` | `0.000571` | `0.000657` | `1.1321` | **`0.13013`** | `0.23155` | `0.00707` | **`0.30003`** | **FAIL** |
| `Y−10` | `N96_N` | `0.000503` | `0.000571` | `0.000657` | `1.1370` | **`0.13012`** | `0.23484` | `0.00705` | **`0.30003`** | **FAIL** |

---

## 6. Honest Preregistration Grading

| Prediction | Key Observed Evidence | Verdict |
|---|---|---|
| **P-B1** (Seg `1730` trough & FD decomposition) | `6400`/seg troughs agree identically across `96k/128k` (`Δt=0`, rel depth `2.26e-9 / 4.86e-8`, uncensored); cleanly isolates `11.8%` byte-rounding and steep-wall sensitivity at `1730.0` | **CONFIRMED** |
| **P-B2** (Phase-flow dominance, rank-1 collapse & Kepler control) | All 4 `Y` centers have `proj² ≥ 0.9977`, `σ₁/σ₂ ≥ 2×10⁵`, `ρ ≤ 0.0114`, `shMag ≥ 99.4%`; Kepler has `ρ ≈ 1.000`; **Kepler sub-prediction `proj²(T) < 0.90` FALSIFIED** (`0.9919 / 0.9995`) | **PRIMARY CONFIRMED / KEPLER SUB-PREDICTION FALSIFIED** |
| **P-B3** (Universal early-to-late transfer `≤ 0.05`) | `C128` passes (`0.01774`), but **`N96` fails (`0.10379 / 0.10378 > 0.05`)** due to `+11.5%` weight drift from `(1720,1725]` to `(1735,1740]` | **UNIVERSAL CLAIM FALSIFIED** |
| **P-B4** (Universal survival under `Y−10`) | `C128` survives (`ρ = 0.0175`, `c10/cY = 0.9995`, transfer `0.0049`), but **`N96` breaks `ρ ≤ 0.02` (`ρ = 0.1328/0.1349`, `12–15×`) and `Y`-transfer (`0.3000`)** while retaining rank-1 cancellation at `+28%` shifted `c_opt = 0.000657` | **UNIVERSAL CLAIM FALSIFIED (`10∶2` shifts `c_opt` by `~1–3×10⁻⁴`)** |

---

## 7. Interpretive Limits & Boundaries

1. **Finite-Window Scope**: Results apply strictly to `V1` Phase 9 over `1720–1740`. The `+11.5%` weight drift on `N96` demonstrates that finite-time rank-1 phase cancellation does not prove an exact global iso-frequency surface.
2. **Prohibited Extrapolations**: Do not infer permanent stability, chaos, true-solution error, planetary unlocking, or a unique single-resonance mechanism from this window.
3. **Discrete Troughs ≠ Continuous Zeros**: The converged `6400`/seg minima (`2.62×10⁻⁴` and `3.04×10⁻⁴`) are strictly positive finite minima, not continuous zeros.

---

## 8. Environment, Replay Entry Points & Seal Chain

- **Environment**: `Python 3.12.16` | `NumPy 2.5.5` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `gcc 13.3.0` (`-O3 -std=c11 -fno-math-errno -ffp-contract=off -fno-fast-math`).
- **Replay Commands** (from repo root):
  ```bash
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-19/neon/src/run_s19_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-19/neon/src/fix_s18_reports_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-19/neon/src/run_s19_b.py --mode preflight
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-19/neon/src/run_s19_b.py --mode run_96k --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-19/neon/src/run_s19_b.py --mode run_128k --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-19/neon/src/run_s19_b.py --mode analyze
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-19/neon/src/plot_s19.py
  sha256sum -c round-05/stage-19/neon/seal_final.txt
  ```
- **Seal Chain**: `seal_A_prereg.txt` → `seal_A_final.txt` → `seal_B_prereg.txt` → `seal_final.txt`.
