# Round 05 Stage 15 Final Independent Report (Neon)

[中文报告](report.zh.md) · [Stage Directory](README.md) · [Part A Preregistration](preregistration_A.en.md) · [Part A Verdict](verdict_A.en.md) · [Part B Preregistration](preregistration_B.en.md) · [Revised Stage 14 Report (EN)](corrections/stage14.report.en.md)

- **Scope & Isolation**: Round 05 Stage 15 (Neon Independent), strictly restricted to V1 Phase 9 (`p09`); `U1–U3` remain strictly isolated; all Stage 14 files and manifests remain strictly read-only; all deliverables reside under `round-05/stage-15/neon/`.
- **Pinned Input Commits**:
  - Task baseline: `1b39e68` ([`TASK-05-15.en.md`](../../../TASK-05-15.en.md))
  - Stage 14 archive: `f3e5d25` ([`round-05/stage-14/`](../../stage-14/README.md))
  - Shared 3-body ephemeris (`1300..1500`): `0001785` ([`round-05/stage-12/shared/`](../../stage-12/shared/README.md))
  - Extended shared 3-body ephemeris (`1500..1900`): `a355493` ([`round-05/stage-15/shared/`](../shared/README.md), `anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`)
- **Sealing Chain (AWST, UTC+8)**:
  - Part A Preregistration ([`seal_A_prereg.txt`](seal_A_prereg.txt)): commit `162e4e9`, `2026-12-28T23:06:37+08:00`, SHA-256 `69fabc480c6a6633d47f0fba1980b2123bed4a5b1a570c7c0466682e558b8d8b`
  - Part A Verdict & Corrections ([`seal_A_final.txt`](seal_A_final.txt)): commit `7088d5e`, `2026-12-28T23:13:15+08:00`, SHA-256 `e39b9e774efe10a35c2dbefa9fa876b98e01e7ea81e8aa0c1cd20735010e06a3`
  - Part B Preregistration & Self-Contained Code ([`seal_B_prereg.txt`](seal_B_prereg.txt)): commit `f10b4c0`, `2026-12-28T23:26:11+08:00`, SHA-256 `4c6e12f58a76875721610adc0a3eacfcea089cffc2e9bc14dfdf3ba0ffd6dd4a`

---

## 0. Executive Summary

1. **Part A (Independent Verification & Six Stage 14 Errata, Sealed in `7088d5e`)**:
   - Independent rescoring of all 16 Stage 14 trajectories across `1`, `32 (even)`, `32 (odd)`, and `64` samples/segment (both canonical momentum and physical velocity) matched cross-review [`sampling.csv`](../../stage-14/cross-review/sampling.csv) **64/64** (max peak difference `7.03×10⁻¹⁰°`) and [`cadence-offset.csv`](../../stage-14/cross-review/cadence-offset.csv) **48/48**, with `0` integer-boundary returns.
   - Confirmed all six numeric errors in Stage 14 Neon report Section 3.1 (`max |phys − can|`) originated from manual transcription errors against an already-exact `b_events.csv`, and archived complete revised copies, errata tables, and verifiable diffs under [`corrections/`](corrections/) while keeping Stage 14 strictly read-only. See [`verdict_A.en.md`](verdict_A.en.md).
2. **Part B1 (High-Cadence 32,000/seg Short Replays — What Do Brief Returns Mean?)**:
   - All 4 short replays (`F [1382,1386]` and `X [1421,1425]` × `96k, 128k`) matched Neon's Stage 14 boundary states and `64`/seg samples **bit-for-bit** (`max_diff = 0.0`) with `0` common-check violations.
   - **Direct Answer to B1**: The brief returns seen at `64`/seg are **not sustained recovery or physical resonant recapture; they are fast oscillations riding atop a steady negative secular drift (`F: −3.37°/yr`, `X: −3.33°/yr`) across `-180°`**. Hann-windowed FFT of the detrended residual (`raw_32k − boxcar_5P0`) cleanly identifies two driving frequencies: (i) planetary orbital-period osculating `ϖ_p` modulation at `P₁ = 60.87 days = 1.014 P₀` (amplitude `9.84°–10.27°`), and (ii) a binary-quadrupole `2λ_b` sideband pair at `P₂ ≈ 8.70 days` and `P₃ ≈ 10.15 days` (amplitudes `2.58°–3.12°`, frequency spacing exactly `f₁ = 6.000 cyc/yr`, shifting upward together by `+0.049 cyc/yr` from `F` to `X` as the binary contracts).
   - Sampling at `64`/seg (`Δt ≈ 88.5 days ≈ 1.47 P₀`) severely undersamples these oscillations and artificially inflates the apparent longest inside span to `176.88 days = 2.95 P₀`. Once resolved (`8,000 → 16,000 → 32,000`/seg), `F` converges cleanly to `91` returns (longest inside `59.26 days = 0.987 P₀ < 1 P₀`) and `X` (canonical) converges to `100–102` returns (longest `58.90 days = 0.981 P₀ < 1 P₀`, median return duration just `4.78 days`). Under `1 P₀` (`339` samples) and `5 P₀` (`1,697` samples) centered boxcar smoothing, returns on `X` drop to **`0`** on both channels, and `F` drops to `2` tiny grazes on `5 P₀` (longest `33.08 days = 0.55 P₀`, max inside margin just `0.27°`), with smooth, jump-free `a_p` and `e_p` throughout.
3. **Part B2 (Extended 400-Segment Continuations of `Y` and `D`, `1500 → 1900`)**:
   - All prerequisite checks passed bit-for-bit (`stage-12/15` manifests, `anchors.bin` SHA-256, main & finer `1500` high/low-word seams, `400` `.cells` checksums, `6,336/6,336` `probes.csv` `ep_double` hex values, and `4/4` native `1499→1500` restarts).
   - **All 4 extended paths (`Y = drop11`, `D = both` × `96k, 128k`) completed all 400 segments to segment `1900` (`≈ 29,444.01 yr`) with `0` internal guards, `0` timeouts, `0` escapes, and `0` common saved-sample violations**.
   - **Non-Crossing & Tightened Lower Bounds**: Both `Y` and `D` remain **strictly uncrossed through `1900`** on all four boundary clocks (`raw`, `med3`, `persist3`, `phys_raw`) and on `64` and `256`/seg dense diagnostics. Over `1500..1900`, `256`/seg peaks are only `59.79°` (`128k`) / `59.91°` (`96k`) for `Y` (smaller than `1300..1500`'s `77.00°` boundary / `86.76°` dense peak) and `45.86°` (`128k`) / `45.87°` (`96k`) for `D`; peak eccentricities remain well below `0.44` (`e_max(256) = 0.3687` for `Y`, `0.3074` for `D`). Holding historical `F = 1384, X = 1423` fixed on the extended `Y`/`D` shared valid support tightens lower bounds from Stage 14's `Y−F > 116, D−X > 77` (`~3×`) to **`Y−F > 516` (`> 13.2× (X−F)`)** and **`D−X > 477` (`> 12.2× (X−F)`)** (`med3`: `>515 / >476`; `persist3`: `>514 / >475`). Because both `Y` and `D` remain right-censored, **`D−Y` and interaction `I = (D−Y) − (X−F)` remain strictly unknown (unordered)**.
   - **Unexpected Finding & Explicit Falsification of Preregistered P-B2b**: Even while `Y` stays strictly bounded within `|Δθ| ≤ 60°` over `1500..1900`, its `96k` vs `128k` separation crosses `1°` at segment `1507`, `5°` at `1533`, `10°` at `1549`, and reaches `58.85°` at `1899` — **explicitly falsifying our preregistered P-B2b (`< 5°` / `< 10°`)**. In stark contrast, `D` (removing both `10:2` and `11:2`) stays tightly phase-locked across all 600 segments (`9,298 yr`), with `max |θ_128k − θ_96k| = 1.9305°` at `1873` and `0.0806°` at `1900`. Retaining `10:2` in `Y` thus drives **bounded intra-island chaotic phase dephasing** (pointwise phase beyond `~1549` is step-sensitive, though macroscopic confinement and non-crossing agree across grids), whereas removing both `10:2` and `11:2` suppresses this Lyapunov dephasing by more than an order of magnitude.

---

## 1. Part A Verification & Stage 14 Corrections Summary

All Part A raw-data rescoring, audit verification, and report corrections were completed and sealed in [`seal_A_final.txt`](seal_A_final.txt) (commit `7088d5e`) strictly before starting Part B; see [`verdict_A.en.md`](verdict_A.en.md) and [`fig1_s15_partA_returns_errata.png`](figures/fig1_s15_partA_returns_errata.png) for full forensic details:

1. **Cadence Rescoring (`1`, `32 even/odd`, `64`/seg)**: Independently verified all 16 Stage 14 trajectories using official `anchors.bin` high words at segment boundaries and separate canonical vs physical-velocity (`p + ∂H_mod/∂p`) channels. Confirmed `0` boundary returns, `2` returns on `F` & `X` at 32-even, `6` (`F`, first `1383.21875`) and `8` (`X`, first `1422.625`; `7` on Codex 128k owing to a `0.40°–0.61°` threshold-straddling difference at `1422.765625`, with all 4 `X` paths returning at `1423.046875` and re-exiting at `1423.0625`) at `64`/seg, and phase-shifted counts (`F = 1`, `X = 3` / `2`) on 32-odd — matching `sampling.csv` (`64/64`) and `cadence-offset.csv` (`48/48`).
2. **Six Stage 14 Numeric Errata & Three Phrasing Tighteners**: Recomputed `max |phys − can|` across all `1300..1500` boundaries, confirming all 6 transcription errors in Stage 14 Neon report Section 3.1 (`X: 3.643→3.673 @1423, 3.671→4.217 @1445`; `Y: 1.199→3.167 @1474, 1.199→3.193 @1474`; `D: 2.863→2.867 @1468, 2.862→2.867 @1468`, matching `report-check.csv` to `≤ 2.56×10⁻¹³°`) alongside `X` cross-grid `0.0310°` at `1423` (`max 0.1283°` at `1409`), `Y` boundary margin `≈ 103°`, explicit separation of boundary vs intra-segment peaks (`Y: 77.00° vs 86.76°`; `D: 47.67° vs 53.28°`), integer-boundary scope of the `~3×` bound, and unknown interaction labeling.
3. **Complete Revised Copies (Original Archive Read-Only)**: Delivered [`corrections/stage14.report.zh.md`](corrections/stage14.report.zh.md), [`corrections/stage14.report.en.md`](corrections/stage14.report.en.md), [`corrections/errata_table.md`](corrections/errata_table.md), [`corrections/errata_table.csv`](corrections/errata_table.csv), and unified diffs (`stage14.report.{zh,en}.diff`) with all relative links verified.

---

## 2. Part B Setup Verification & Implementation

Part B is executed by self-contained [`src/extended_rk8_s15b.c`](src/extended_rk8_s15b.c) and [`src/run_s15_b.py`](src/run_s15_b.py), compiled without fast-math or implicit FMA contraction (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`). Verification records are stored in [`data/b_setup_checks.json`](data/b_setup_checks.json) and [`data/b2_native_1499_1500.csv`](data/b2_native_1499_1500.csv):

| Verification Check | Status | Quantitative Result |
|---|---|---|
| `stage-12/shared` & `stage-15/shared` `MANIFEST.sha256` | **PASS** | All checksums verified |
| Extended `anchors.bin` SHA-256 | **EXACT** | `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0` |
| `1500` high/low-word seam (main `anchors.bin` & `finer.bin`) | **BITWISE EXACT** | `a12[-1] == a15[0]` and `f12[-1] == f15[0]` (both words) |
| Independently expanded 400 `.cells` & `validate.py` | **PASS** | `400/400 OK`; `max_pos_au = 1.22×10⁻²⁰`, `max_rel_E = 1.00×10⁻²⁷` |
| `stage-15/shared/probes.csv` `ep_double` hex check | **BITWISE EXACT** | `6,336 / 6,336` (`528×12` exact hex double matches) |
| Native `1499→1500` restarts (`Y, D × 96k, 128k`) | **BITWISE EXACT** | `max_edge1500_diff = 0.0`, `max_64dense_diff = 0.0` (4/4) |
| Guard implementation differences | **DOCUMENTED** | Internal RK-stage guard preserves Stage 14 (`nonfinite`, `inv_a ≤ 0.2`, `u = e² ≥ 0.25` i.e. `e ≥ 0.5`); Stage 15 common saved-sample checks (`finite`, `h > 0`, `0 < a < 5 AU`, `e ≤ 0.44`, `r_bin/(2a) ≤ 0.21`) run independently in C over every saved sample |

---

## 3. Part B1 Results: Brief Returns Are Fast Oscillations, Not Sustained Recovery

### 3.1 Bitwise Replay Verification & Cadence Convergence (`64 → 32,000`/seg)

All 4 short replays (`F [1382,1386]` and `X [1421,1425]` × `96k, 128k`) finished in `0.91–3.71 s`, matching Stage 14 edges and `64`/seg samples bit-for-bit (`max_diff = 0.0`, [`data/b1_replay_verify.csv`](data/b1_replay_verify.csv)), with shared-edge winding error `≤ 1.14×10⁻¹²°` and `0` common-check violations. Results from [`data/b1_cadence_convergence.csv`](data/b1_cadence_convergence.csv) (`128k`, raw subsampling without interpolation):

| Arm & Channel | Cadence (/seg) | First-Exit Bracket `[prev, pos]` | Last Exit | Returns | Longest Inside (days / `P₀` / `H`) | Max Inside Margin (°) |
|---|---:|---|---:|---:|---:|---:|
| `F` can (`= vel`) | `64` | `[1383.203125, 1383.218750]` | `1383.484375` | `6` | `176.88` / `2.947` / `0.03125` | `20.10` |
| `F` can (`= vel`) | `2,000` | `[1383.078000, 1383.078500]` | `1383.555500` | `77` | `118.86` / `1.981` / `0.02100` | `36.48` |
| `F` can (`= vel`) | `8,000` | `[1383.067750, 1383.067875]` | `1383.555125` | `91` | `59.43` / `0.990` / `0.01050` | `36.48` |
| `F` can (`= vel`) | `16,000` | `[1383.067750, 1383.067812]` | `1383.555063` | `91` | `59.43` / `0.990` / `0.01050` | `36.48` |
| `F` can (`= vel`) | `32,000` | `[1383.067781, 1383.067812]` | `1383.555031` | `91` | `59.26` / `0.987` / `0.01047` | `36.50` |
| `X` canonical | `64` | `[1422.609375, 1422.625000]` | `1423.062500` | `8` | `176.88` / `2.947` / `0.03125` | `22.59` |
| `X` canonical | `2,000` | `[1422.485000, 1422.485500]` | `1423.047500` | `87` | `59.43` / `0.990` / `0.01050` | `36.21` |
| `X` canonical | `8,000` | `[1422.485250, 1422.485375]` | `1423.047250` | `100` | `58.72` / `0.978` / `0.01038` | `36.45` |
| `X` canonical | `16,000` | `[1422.485312, 1422.485375]` | `1423.047188` | `101` | `59.08` / `0.984` / `0.01044` | `36.68` |
| `X` canonical | `32,000` | `[1422.485312, 1422.485344]` | `1423.047188` | `102` | `58.90` / `0.981` / `0.01041` | `36.68` |
| `X` velocity | `64` | `[1422.609375, 1422.625000]` | `1423.062500` | `8` | `176.88` / `2.947` / `0.03125` | `22.49` |
| `X` velocity | `8,000` | `[1422.420875, 1422.421000]` | `1423.058000` | `111` | `120.28` / `2.004` / `0.02125` | `42.03` |
| `X` velocity | `32,000` | `[1422.420938, 1422.420969]` | `1423.100969` | `115` | `120.28` / `2.004` / `0.02125` | `42.19` |

The `96k` runs exhibit nearly identical convergence (`F`: `6 → 77 → 91 → 91 → 91`; `X` canonical: `8 → 86 → 100 → 101 → 101`; `X` velocity: `8 → 93 → 112 → 113 → 113`). Zero returns are truncated by window boundaries (`n_trunc = 0`), and the median individual return lasts only **`4.78 days`** ([`data/b1_all_events.csv`](data/b1_all_events.csv)).

### 3.2 `1 P₀` & `5 P₀` Centered Boxcar Smoothing, Residual Spectrum & Element Smoothness

At `32,000`/seg (`Δt ≈ 0.1769 days`), the nearest odd sample widths for `P₀ = √(0.3³) yr ≈ 60.02 days` are **`339` samples (`0.9991 P₀`)** and **`1,697` samples (`5.0014 P₀`)**, leaving incomplete edge windows `NaN`. From [`data/b1_smoothing_summary.csv`](data/b1_smoothing_summary.csv) and [`data/b1_spectrum_summary.csv`](data/b1_spectrum_summary.csv) (`128k`):

| Arm & Channel | Filter | Width (pts) | First Exit | Last Exit | Returns | Longest Inside (days / `P₀`) | Max Inside Margin (°) | Mean Drift (°/yr) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `F` can (`= vel`) | `raw_32k` | `1` | `1383.067812` | `1383.555031` | `91` | `59.26` / `0.987` | `36.50` | `-3.365` |
| `F` can (`= vel`) | `boxcar_1P0` | `339` | `1383.320094` | `1383.366469` | `5` | `118.16` / `1.969` | `0.82` | `-3.365` |
| `F` can (`= vel`) | `boxcar_5P0` | `1697` | `1383.343406` | `1383.353969` | `2` | `33.08` / `0.551` | `0.27` | `-3.365` |
| `X` canonical | `raw_32k` | `1` | `1422.485344` | `1423.047188` | `102` | `58.90` / `0.981` | `36.68` | `-3.334` |
| `X` canonical | `boxcar_1P0` | `339` | `1422.739219` | `1422.739219` | **`0`** | `0.00` / `0.000` | `0.00` | `-3.334` |
| `X` canonical | `boxcar_5P0` | `1697` | `1422.749687` | `1422.749687` | **`0`** | `0.00` / `0.000` | `0.00` | `-3.334` |
| `X` velocity | `raw_32k` | `1` | `1422.420969` | `1423.100969` | `115` | `120.28` / `2.004` | `42.19` | `-3.372` |
| `X` velocity | `boxcar_1P0` | `339` | `1422.738406` | `1422.738406` | **`0`** | `0.00` / `0.000` | `0.00` | `-3.372` |
| `X` velocity | `boxcar_5P0` | `1697` | `1422.746219` | `1422.746219` | **`0`** | `0.00` / `0.000` | `0.00` | `-3.372` |

- **Spectral Mechanism** (Hann-windowed real FFT of demeaned valid interior residual `raw_32k − boxcar_5P0`, no zero padding):
  - **Rank 1**: `f₁ = 6.0000 cyc/yr` (`P₁ = 60.87 days = 1.014 P₀`), amplitude **`9.84°`** (`F`), **`10.27°`** (`X` canonical), **`11.14°`** (`X` velocity) — osculating pericenter modulation at the planetary orbital period.
  - **Ranks 2 & 3**: `41.967 cyc/yr` (`8.70 days`, `3.12°`) and `35.967 cyc/yr` (`10.16 days`, `2.58°`) on `F`; `42.016 cyc/yr` (`8.69 days`, `3.07°`) and `36.016 cyc/yr` (`10.14 days`, `2.82°`) on `X` canonical. Their spacing equals `f₁ = 6.000 cyc/yr` identically, and both shift upward by `+0.049 cyc/yr` between `1383` and `1422` as the inner binary contracts — uniquely identifying them as the inner-binary quadrupole (`2λ_b`) forcing sidebands.
  - **Element Smoothness**: Throughout both 4-segment windows, `e_p` and `a_p` stay smooth and bounded (`F`: `e ∈ [0.1922, 0.3271]`, `a ∈ [0.2979, 0.3343] AU`; `X` canonical: `e ∈ [0.2063, 0.3393]`, `a ∈ [0.2971, 0.3355] AU`), with no dynamical signature of resonant recapture.
- **Preregistration Audit (B1)**:
  - **H-B1a Strongly Supported**: Zero canonical returns reach `1 P₀` (max `0.987 P₀` on `F`, `0.981 P₀` on `X`, i.e., `~0.010 H`). On `X` velocity, 3 raw returns exceed `1 P₀` (max `2.004 P₀ = 0.021 H`) because `∂H_10/∂p` slightly amplifies the `1 P₀` ripple (`11.14°` vs `10.27°`), yet `1 P₀` and `5 P₀` boxcars drive `X` returns to `0` on both channels; `F`'s 2 residual `5 P₀` grazes have margin `≤ 0.27°` and duration `0.55 P₀`.
  - **H-B1b Supported with One Minor Benchmark Miss**: Cadence convergence at `8k–32k` is crisp (`F: 91`, `X` canonical: `100–102`), and `F` cross-grid difference is `0.0113°`, whereas `X` cross-grid difference reaches `0.6555°` (canonical) / `0.5909°` (velocity) ([`data/b1_cross_grid.csv`](data/b1_cross_grid.csv)), slightly above our preregistered `< 0.5°` benchmark without affecting any qualitative or smoothing conclusion.
  - **Conceptual Separation**: The `1 P₀` / `5 P₀` boxcars and `1 P₀` / `1 H` thresholds are diagnostic conventions. Threshold crossing (`±180°`), brief oscillatory returns, multi-`P₀`/`1 H` confinement, and physical resonant recapture are strictly separated; only the first two occur here.

![Stage 15 B1 High-Cadence Returns, Boxcar Smoothing & Spectral Diagnosis](figures/fig2_s15_partB1_returns.png)

---

## 4. Part B2 Results: Extended 400-Segment Continuations of `Y` and `D` (`1500 → 1900`)

### 4.1 Completion, Four-Clock Scoring & Dense Diagnostics

All 4 extended paths (`Y = drop11`, `D = both` × `96k, 128k`) were integrated in two bitwise-identical 200-segment waves (`1500→1700` and `1700→1900`, exact because Kahan error resets at every segment boundary) and stitched into [`data/b2_states/`](data/b2_states/), keeping segment `1500` exactly once when splicing onto `1300..1500`. All 4 paths reached `1900` (`≈ 29,444.01 yr`) with **`0` internal guards, `0` timeouts, `0` physical escapes, and `0` common saved-sample violations** ([`data/b2_events.csv`](data/b2_events.csv), [`data/b2_common_checks.csv`](data/b2_common_checks.csv), [`data/b2_dense_diagnostics.csv`](data/b2_dense_diagnostics.csv)):

| Steps/seg | Arm | End Edge (Status) | Guards / Common Viols | 4 Clocks (`raw` / `med3` / `persist3` / `phys`) | `1300–1900` Edge Peak (° @edge) | `1500–1900` 256/seg Peak (can / vel °) | End Angle `@1900` (can / vel °) | Peak `e_p` (edges / 256/seg) | `max \|phys−can\|` (° @edge) |
|---:|---|---|---:|---|---:|---:|---:|---:|---:|
| `96k` | `Y (drop11)` | `1900` (completed) | `0` / `0` | All uncrossed (`0` returns) | `77.001` (`@1343`) | `59.910` / `60.687` | `+29.995` / `+30.441` | `0.3617` / `0.3685` | `3.657` (`@1744`) |
| `128k` | `Y (drop11)` | `1900` (completed) | `0` / `0` | All uncrossed (`0` returns) | `77.001` (`@1343`) | `59.789` / `60.216` | `-16.489` / `-15.680` | `0.3550` / `0.3687` | `3.767` (`@1682`) |
| `96k` | `D (both)` | `1900` (completed) | `0` / `0` | All uncrossed (`0` returns) | `47.669` (`@1431`) | `45.873` / `48.695` | `-23.205` / `-24.700` | `0.2948` / `0.3074` | `3.745` (`@1890`) |
| `128k` | `D (both)` | `1900` (completed) | `0` / `0` | All uncrossed (`0` returns) | `47.669` (`@1431`) | `45.860` / `48.453` | `-23.286` / `-24.848` | `0.2948` / `0.3074` | `3.860` (`@1890`) |

Shared-boundary winding errors between `256`/seg dense unwrapping and full boundary history are `≤ 9.48×10⁻¹²°`; both `64`/seg and `256`/seg diagnostics confirm zero crossings across `1500..1900`, with `a_p ∈ [0.2954, 0.3389] AU` (`Y`) and `[0.2989, 0.3276] AU` (`D`).

### 4.2 Extended-Window Bounds & Inference Boundaries

Two observational supports are strictly separated:
- **Complete 4-arm shared window**: remains `1300..1500` (original calibration period); we do NOT assume `F` or `X` lacks post-1500 returns.
- **Extended `Y`/`D` shared valid window (`1500..1900`)**: holding historical `F = 1384` and `X = 1423` fixed yields the following exact/bounded contrasts ([`data/b2_extended_effects.csv`](data/b2_extended_effects.csv), identical across `96k` and `128k`):

| Clock | Common Valid Cutoff | Fixed `F` | Fixed `X` | `Y` | `D` | `X − F` | `Y − F` | `D − X` | `D − Y` | `I = (D−Y)−(X−F)` | `Y` vs `D` Ordering |
|---|---:|---:|---:|---|---|---:|---|---|---|---|---|
| `raw` / `phys_raw` | `1900` | `1384` | `1423` | `>1900` | `>1900` | `39` | **`>516`** | **`>477`** | unknown (double-censored) | unknown (double-censored) | unordered |
| `med3` (reserves 1) | `1899` | `1384` | `1423` | `>1899` | `>1899` | `39` | **`>515`** | **`>476`** | unknown (double-censored) | unknown (double-censored) | unordered |
| `persist3` (reserves 2) | `1898` | `1384` | `1423` | `>1898` | `>1898` | `39` | **`>514`** | **`>475`** | unknown (double-censored) | unknown (double-censored) | unordered |

- At integer boundaries, removing `11:2` now delays first crossing by **`> 516` segments (`> 13.2× (X−F)`, `> 7,996 yr`)**, and removing both delays first crossing relative to `X` by **`> 477` segments (`> 12.2× (X−F)`, `> 7,392 yr`)**.
- **Strict Qualifications**: (1) Non-crossing through segment `1900` (`≈ 29,444.01 yr`) **does not imply permanent stability**; (2) binary contraction beyond segment `1500` is **model extrapolation**; (3) because both `Y` and `D` remain right-censored, neither `Y` vs `D` ordering nor the sign of `I` can be resolved here.

### 4.3 Cross-Grid Sensitivity & Unexpected Dynamical Contrast (Falsification of P-B2b)

Inspection of `|θ_128k − θ_96k|` in [`data/b2_trajectories.csv`](data/b2_trajectories.csv) (Figure 3, Panel c) reveals a striking dynamical dichotomy:

| Segment Window | `Y` max `\|Δθ\|` (`128k` edge) | `D` max `\|Δθ\|` (`128k` edge) | `Y` max `\|θ_128k − θ_96k\|` | `D` max `\|θ_128k − θ_96k\|` |
|---|---:|---:|---:|---:|
| `1300–1500` | `77.00°` | `47.67°` | `0.6078°` | `0.0210°` |
| `1500–1600` | `54.17°` | `42.71°` | **`30.7219°`** | `0.0938°` |
| `1600–1700` | `54.78°` | `43.18°` | **`28.3660°`** | `0.3521°` |
| `1700–1800` | `54.38°` | `42.36°` | **`33.4481°`** | `0.3319°` |
| `1800–1900` | `58.93°` | `43.94°` | **`58.8541°`** (`@1899`) | `1.9305°` (`@1873`, `0.0806° @1900`) |

- **Explicit Falsification of P-B2b**: `Y`'s cross-grid divergence crosses `1°` at segment `1507`, `5°` at `1533`, and `10°` at `1549`, tripping our preregistered `> 10°` falsifier. Accordingly, **pointwise phase of `Y` beyond `~1549` is explicitly classified as numerically step-sensitive** — and in upcoming cross-review against Codex (DOP853), large pointwise phase differences on `Y` over `1550–1900` are dynamically expected rather than indicative of a bug.
- **Physical Interpretation**: Exponential error growth in `Y` (`10⁻⁶° → 10¹°` over `1385 → 1549`) saturates at the `~60°` libration island diameter rather than triggering escape (`|Δθ| ≤ 60°`, `e ≤ 0.369` on both `96k` and `128k`). In contrast, `D` (with both `10:2` and `11:2` removed) remains phase-coherent to `≤ 1.93°` across 600 segments (`9,298 yr`). Thus, even though removing `11:2` alone prevents unlocking through `29.4 kyr`, **retaining the `10:2` harmonic in `Y` sustains markedly stronger bounded intra-island chaotic phase sensitivity** than `D`.

![Stage 15 B2 Extended Y and D Evolution, Eccentricity & Cross-Grid Sensitivity](figures/fig3_s15_partB2_extended.png)

---

## 5. Environment, Reproduction Commands & Deviations Log

- **Environment**: `Linux-6.18.65-x86_64-with-glibc2.39`, `gcc (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0`, `Python 3.12.16` (see [`requirements.txt`](requirements.txt) and [`data/b_setup_checks.json`](data/b_setup_checks.json)).
- **Failures & Preregistration Deviations**:
  1. Zero run failures, zero internal guards, zero timeouts, zero physical escapes, zero common-check violations.
  2. Two preregistered numerical benchmarks exceeded and documented transparently: (a) B1 `X` cross-grid max difference `0.656°` vs `< 0.5°` benchmark in P-B1b (no qualitative impact); (b) B2 `Y` cross-grid divergence exceeding `10°` from segment `1549` onward (falsifying P-B2b pointwise phase convergence and revealing `10:2`-driven bounded intra-island chaotic dephasing).
- **End-to-End Reproduction Commands** (from repository root):
  ```bash
  # 1) Independently expand shared ephemerides & run validator
  python3 round-05/stage-12/shared/expand.py --out /tmp/s12_ephem_cache
  python3 round-05/stage-15/shared/expand.py --out /tmp/s15_ephem_cache
  python3 round-05/stage-15/shared/validate.py --cache /tmp/s15_ephem_cache

  # 2) Part A independent verification & figure
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/run_s15_a.py
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/plot_s15_a.py

  # 3) Part B full checks, B1 32k/seg replays, B2 two-wave 400-seg continuations, analysis & figures
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/run_s15_b.py --mode check
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/run_s15_b.py --mode b1 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/run_s15_b.py --mode b2_wave1 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/run_s15_b.py --mode b2_wave2 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/run_s15_b.py --mode analyze_b2
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-15/neon/src/plot_s15_b.py

  # 4) Verify final archive manifest
  sha256sum -c round-05/stage-15/neon/seal_final.txt
  ```
