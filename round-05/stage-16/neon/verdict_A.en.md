# Round 05 Stage 16 Part A Independent Verdict (Neon)

[中文首判](verdict_A.zh.md) · [Part A Preregistration](preregistration_A.en.md) · [Stage 15 Statement Corrections](corrections/stage15_corrections.en.md)

- **Seal Status**: This document is Stage 16 **Part A independent verdict** (NOT the final Stage 16 seal), sealed locally in [`seal_A_final.txt`](seal_A_final.txt) strictly prior to Part B preregistration and crossed continuations. Part A preregistration was previously sealed in [`seal_A_prereg.txt`](seal_A_prereg.txt) (commit `7064b83`, AWST `2026-12-29T20:15:35+08:00`).
- **Overall Verdict**: **All key technical findings of the Stage 15 cross-review across A1–A4 are independently confirmed with zero substantive disagreement; we formally acknowledge and correct six overstated or imprecise statements in Neon's Stage 15 report under [`corrections/stage15_corrections.en.md`](corrections/stage15_corrections.en.md) while keeping all Stage 15 archives and seals strictly read-only.**

---

## 1. Three Strictly Separated Evidence Layers

Summary digest: [`data/a_verification_summary.json`](data/a_verification_summary.json).
1. **Layer 1 — Archival Rescoring**: Read all 16 archived Stage 15 raw `.npz` files (8 B1 + 8 B2) directly and scored them using Neon's independent C observer [`src/rk8_s16a.c`](src/rk8_s16a.c).
2. **Layer 2 — Original-Code Every-Step Replays**: Replayed `F 1383`, `X 1422`, and `X 1423` (12 segment-runs total): 6 Neon runs with Neon's original RK8+Kahan (`neon_rk8_original_replay`) and 6 Codex runs separately labeled (`codex_sealed_stage15_replay`) using Codex's unmodified archived Stage 15 `stage.c`. **All `12/12` replays matched every `32,000` common point and right edge bit-for-bit (`max_diff = 0.0`)** ([`data/a3_everystep_replay_verify.csv`](data/a3_everystep_replay_verify.csv)).
3. **Layer 3 — Independent Every-Step Scoring & Offset Sweep**: Independently scored all 12 every-step trajectories with our C observer, verifying all **`200/200`** rows of `post-late.csv` to `max |Δθ| = 9.081×10⁻¹⁰°` ([`data/a3_post_late_verify.csv`](data/a3_post_late_verify.csv)) and sweeping all starting origin offsets at `32k/16k/8k/2k` ([`data/a3_offset_sweep.csv`](data/a3_offset_sweep.csv)).

---

## 2. Detailed Independent Audit (A1–A4)

### A1: Archival Rescoring of 8 B1 States, ~2-Day Return & Recapture Assessment
- **Bitwise Match**: All `8/8` Stage 15 B1 files match Stage 14 edges and `64`/seg samples bit-for-bit (`max_diff = 0.0`, [`data/a1_bitwise_vs_s14.csv`](data/a1_bitwise_vs_s14.csv)); full cadence and transition records are archived in [`data/a1_cadence_summary.csv`](data/a1_cadence_summary.csv) and [`data/a1_all_transitions_32k.csv`](data/a1_all_transitions_32k.csv).
- **Canonical `X` Return near `1423.046875`** ([`data/a1_x1423_return.csv`](data/a1_x1423_return.csv)): At `32k`/seg, `N96`, `N128`, and `C96` contain `10` consecutive inside samples (`1423.046875..1423.04715625`), spanning `[1.592, 1.946]` days (depth `1.657°–1.702°`), while `C128` contains `11` (`1423.04684375..1423.04715625`), spanning `[1.769, 2.123]` days (depth `1.940°`). At every-step resolution ([`data/a3_everystep_x_summary.csv`](data/a3_everystep_x_summary.csv)), the bracket across all four trajectories narrows to `1.680–1.946` days.
- **Boxcar Smoothing & Drift Separation** ([`data/a1_smoothing.csv`](data/a1_smoothing.csv)): For `P₀ = √(0.3³) yr ≈ 60.017 days`, centered `1 P₀` (`339` pts) and `5 P₀` (`1,697` pts) means yield **`0`** returns on `X` across both teams and clocks, and `2` shallow grazes on `F` (`5 P₀`, max depth `0.272°–0.306°`, upper bracket `33.25–35.55 days`). Raw 4-segment endpoint drift (`F: -3.365°/yr`, `X: -3.319 to -3.334°/yr`) is cleanly separated from `5 P₀` last-segment OLS slope (`F: -2.308 to -2.310°/yr`, `X: -2.499 to -2.503°/yr`).
- **Physical Verdict**: Brief returns across the artificial `±180°` threshold (hours to ~2 days) **do not warrant physical resonant recapture**; once fast oscillations are filtered at `1 P₀ / 5 P₀`, the angle crosses smoothly with no sustained phase locking or dynamical recapture in `a_p, e_p`.

### A2: Full `P-B1b` Audit & the 243-Day Last-Crossing Dispute
Independent recomputation ([`data/a2_pb1b_audit.csv`](data/a2_pb1b_audit.csv)) matches `B1-preregistered.csv` **16/16 on counts and 16/16 on pass/fail flags** (`max_gap_diff = 8.58×10⁻¹²°`):

| Path | `8k / 16k / 32k` Counts (Span) | First Range (d) | Last 3-Rate / `8k→32k` (d) | Grid Peak (°) | `P-B1b` (`count/first/last/gap`) |
|---|---:|---:|---:|---:|---|
| `N F 96k/128k` (can=vel) | `91 / 91 / 91` (`0`) | `0.354` | `0.531` / `0.531` | `0.0113` | `T / T / T / T` |
| `N X 96k` canonical | `100 / 101 / 101` (`1`) | `0.177` | `0.354` / `0.354` | `0.6555` | `T / T / T / F` |
| `N X 128k` canonical | **`100 / 101 / 102` (`2`)** | `0.177` | `0.354` / `0.354` | `0.6555` | **`F` / `T` / `T` / `F`** |
| `N X 96k` velocity | `112 / 113 / 113` (`1`) | `0.177` | `0.000` / `0.000` | `0.5909` | `T / T / T / F` |
| **`N X 128k` velocity** | **`111 / 114 / 115` (`4`)** | `0.177` | **`243.390` / `243.213`** | `0.5909` | **`F` / `T` / `F` / `F`** |
| `C F 128k` (retrospective) | `89 / 90 / 91` (`2`) | `0.354` | `0.531` / `0.531` | `0.1162` | `F / T / T / T` (retro) |
| `C X 96k/128k` (retro) | can `100×3`, `97/98/98`; vel `111×3`, `113/114/114` | `0.177–0.354` | `0.000–0.531` | `3.1026` / `2.7863` | `gap_ok = F` (retro) |

- **Exact Distinction of the Two `~243-Day` Values**: For `N X 128k` velocity, last exits are `8k: 1423.058000`, `16k: 1423.101000`, `32k: 1423.10096875`. Thus the 3-rate range `max − min = 0.043000 seg ≈ 243.390 days`, whereas the `8k`-to-`32k` endpoint difference `= 0.04296875 seg ≈ 243.213 days`. Canonical first/last ranges (`0.177–0.531 days`) pass `H/8000 = 0.7075 days` yet exceed Neon Stage 15's "`< 0.1 days`" prose (logged in Correction C1). Applying `P-B1b` to Codex is explicitly retrospective.

### A3: Every-Step Replays, Five-Hour Shallow Visit & Origin-Offset Sweep
- **Five-Hour Visit Independently Confirmed** ([`data/a3_late_visit_all4.csv`](data/a3_late_visit_all4.csv)):
  - On Neon `128k X` velocity ONLY, there are exactly **`5` consecutive inside step endpoints** (`1423.1009140625`, `.100921875`, `.1009296875`, `.1009375`, `.1009453125`), flanked by outside endpoints `1423.10090625` (`-180.00837°`) and `1423.100953125` (`-180.01058°`).
  - Maximum depth is **`0.025578°`** at `1423.1009296875` (`-179.97442°`). Assuming no missed sub-step recrossing, the duration bracket is **`4.245–6.368 hours`** (`4` to `6` steps at step resolution `H/128000 ≈ 1.061 hours`).
  - The other three velocity paths never enter (`N96: -180.0393°`, `C96: -180.1329°`, `C128: -180.4518°`), and all four canonical paths stay deeply outside (`≤ -182.562°`). Every-step sampling also narrows Codex `128k` velocity's longest inside span to `59.919–60.007 days`.
- **Origin-Offset Sweep** ([`data/a3_offset_sweep.csv`](data/a3_offset_sweep.csv)): Because `5` consecutive steps lie inside, `32k` (stride `4`) detects on **`4/4`** offsets (standard right-endpoint `shift = 0` catches a singleton at `1423.1009375`), `16k` (stride `8`) detects on **`5/8`** offsets (standard hits), `8k` (stride `16`) detects on **`5/16`** offsets (standard misses, creating the `243-day` jump!), and `2k` (stride `64`) detects on **`5/64`** offsets (standard misses).

### A4: Stage 15 `Y`/`D` Separation & Attribution Limits
- **48/48 Exact Match with `B-separation.csv`** (`max_diff = 1.21×10⁻¹¹°`, [`data/a4_yd_separation_audit.csv`](data/a4_yd_separation_audit.csv)):
  - **Edges vs `256`/seg Peaks**: `Y Neon` `58.854° @1899` (edge) vs `85.075° @1899.51953125` (`256`/seg); `Y Codex` `34.681° @1824` vs `43.925° @1810.9296875`; `D Neon` `1.930° @1873` vs `3.106° @1854.96484375`; `D Codex` `34.216° @1877` vs `37.203° @1682.40625`.
  - **Cross-Code `Y 96k` at `1899.51953125`**: Codex `-53.3607°` vs Neon `+38.5024°` → **`91.8631°`** (boundary peak `74.400° @1894`).
  - **`Y` Velocity Peaks Exceed `60°`** ([`data/a4_yd_peaks_audit.csv`](data/a4_yd_peaks_audit.csv)): `N96: 60.687°`, `N128: 60.216°`, `C96: 61.334°`, `C128: 61.226°` (and Codex canonical `60.169° / 60.236°`); `≤ 60°` cannot be stated as an all-observable bound.
  - **Attribution Verdict on `D` (`1.93°` vs `34.22°`)**: **Cannot isolate the role of `10:2`.** Neon's small `1.93°` `D` cross-grid gap did not replicate on Codex (`34.22°`, crossing `10°` at `1656`), and edge-`1500` handoff starts inherited unequal differences (`N: 0.161°/0.021°` vs `C: 0.783°/0.281°`). Neon's Stage 15 causal/Lyapunov attribution is formally retracted in [`corrections/stage15_corrections.en.md`](corrections/stage15_corrections.en.md) and deferred to Part B's controlled crossed matrix.

![Stage 16 Part A Audit: Five-Hour Grazing Visit, Origin-Offset Sweep & Y/D Separation](figures/fig1_s16_partA_fivehour_audit.png)
