# Round 05 Stage 16 Final Independent Report (Neon)

[中文报告](report.zh.md) · [Stage Directory](README.md) · [Part A Preregistration](preregistration_A.en.md) · [Part A Verdict](verdict_A.en.md) · [Stage 15 Corrections](corrections/stage15_corrections.en.md) · [Part B Preregistration](preregistration_B.en.md)

- **Scope & Isolation**: Round 05 Stage 16 (Neon Independent), V1 Phase 9 (`p09`) only; `U1–U3` strictly isolated; all prior stages and shared directories read-only; all writes strictly inside `round-05/stage-16/neon/`.
- **Pinned Inputs & Digests**:
  - Task baseline: `ccce8ca` ([`TASK-05-16.en.md`](../../../TASK-05-16.en.md))
  - Stage 15 archive: `111a2c2` ([`round-05/stage-15/`](../../stage-15/README.md))
  - Stage 16 handoff: `337ed28` ([`round-05/stage-16/shared/states.bin`](../shared/README.md), 256 bytes, SHA-256 `ac14051cbe3fda276e565ea73d90d8c40ac5aee27b6c01542023f6784c3e3324`)
  - Shared ephemerides: original `0001785` and extension `a355493` (extension `anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`; `H = 15.496846586151104 yr`, retaining the contraction extrapolation)
- **Local Seal Chain (AWST, UTC+8)**:
  - Part A Preregistration ([`seal_A_prereg.txt`](seal_A_prereg.txt)): commit `7064b83`, `2026-12-29T20:15:35+08:00`, SHA-256 `023e234eb8d758327f90849c1ac0672222d04aaa1b4266fa3b1f04427b3f50b2`
  - Part A Verdict & Stage 15 Corrections ([`seal_A_final.txt`](seal_A_final.txt), 26 files): commit `f4d791a`, `2026-12-29T20:21:20+08:00`, SHA-256 `5a2b9e0007cad9c222acd584b074d54f5589cfddf005545060938dab635a469a`
  - Part B Preregistration & 16-Path Code ([`seal_B_prereg.txt`](seal_B_prereg.txt)): commit `c2f1413`, `2026-12-29T20:26:04+08:00`, SHA-256 `457ad490f34015d68a73515ff683382c84b1319f1be186aa5c02c69aa6ea18a3`

---

## 0. Executive Summary

1. **Part A (Sealed at `f4d791a` — Full Verification of Five-Hour Return, 243-Day Cadence Dispute & Six Stage 15 Corrections)**:
   - Strictly separating archival rescoring, original-code every-step replays (`12/12` segments bitwise exact at all `32,000` common points: 6 Neon RK8 + 6 separately labeled Codex sealed `stage.c`), and independent C scoring: matched `B1-preregistered.csv` **16/16** (`max_gap_diff = 8.58×10⁻¹²°`), `post-late.csv` **200/200** (`max |Δθ| = 9.08×10⁻¹⁰°`), and `B-separation.csv` **48/48** (`max_diff = 1.21×10⁻¹¹°`).
   - Confirmed `5` consecutive inside step endpoints (`1423.1009140625..1423.1009453125`, depth `0.025578°`, `4.245–6.368 hr` bracket assuming no missed sub-step recrossing) solely on Neon `128k X` velocity. Full origin-offset sweep confirmed detection fractions `4/4` (`32k`, standard hits singleton), `5/8` (`16k`, std hits), `5/16` (`8k`, std misses), and `5/64` (`2k`, std misses), explaining the **`243.390-day`** 3-rate range (**`243.213-day`** `8k`-vs-`32k` difference).
   - Verified `Y 96k` cross-code `91.863°` at `1899.51953125` and `Y` velocity peaks reaching `61.334°` (`> 60°`), and issued all six formal corrections to Neon's Stage 15 report under [`corrections/stage15_corrections.en.md`](corrections/stage15_corrections.en.md) (including retracting the uncontrolled `10:2`/Lyapunov attribution). See [`verdict_A.en.md`](verdict_A.en.md).
2. **Part B (16 Controlled Crossed Continuations at Edge 1500 — Resolving `D` `1.93°` vs `34.22°` and Late `Y` Amplification)**:
   - All 16 paths (`2 arms × 4 edge-1500 starts × 2 future grids`) ran all 400 segments (`1500→1900`) under Neon RK8+Kahan, **including full 400-segment bitwise replay of all 4 native controls (`401` edges + `400×256` dense samples exact, zero reuse)**. All 16 paths completed `1900` with **`0` internal guards, `0` timeouts, `0` escapes, `0` common-check violations, and `0` crossings** on all four boundary clocks and at `64`/`256`/seg (`e_max(256) ≤ 0.3687` on `Y`, `≤ 0.3082` on `D`).
   - **Decisive 7-Order-of-Magnitude Attribution on `D` (`both`, P-B2 Strongly Confirmed)**:
     - Holding the edge-`1500` state fixed and varying only Neon's future step size (`96k → 128k`) yields tiny pure future-grid separations across all 400 segments: **`3.58×10⁻⁶°`** (`D-C96`), **`7.95×10⁻⁸°`** (`D-C128`), **`9.28×10⁻⁸°`** (`D-N96`), **`2.81×10⁻⁸°`** (`D-N128`), with interaction `|I| ≤ 3.58×10⁻⁶°`.
     - Conversely, keeping Neon RK8 fixed and swapping only **Codex's `D-C96` vs `D-C128` edge-1500 starts** (initial gap `0.281°`, normalized state distance `0.01114`) yields **`34.21603° @1877`** (`end 15.15092°`, `RMS 11.20010°`, first exceedance of `1°/10°/30°` at `1572/1656/1742`) — **matching Codex's Stage 15 DOP853 `34.21600° @1877` to `3×10⁻⁵°`!** Origin-program swaps `D N96−C96` (`32.8965° @1746`) and `D N128−C128` (`32.1451° @1877`) are identical across `96k` and `128k` future grids and match Stage 15 cross-code separations to `~10⁻⁵°`.
     - **Clear Resolution**: Nearly 100% of the Stage 15 `D` contrast (`1.93°` Neon vs `34.22°` Codex) arose from the **inherited edge-1500 start offset (`0.281°` vs `0.021°`, `13.8×` larger in normalized 4D state space)** amplified over 400 segments, NOT from post-1500 step-grid error or post-1500 RK8 vs DOP853 integrator differences.
   - **Two-Regime Attribution & Late Future-Grid Eruption on `Y` (`drop11`, P-B3 Strongly Confirmed)**:
     - Over the first 300 segments (`1500–1800`), `Y` is likewise dominated by inherited edge-1500 offsets (`|c−a|`, `|d−b| > 30°`, whereas pure future-grid `|b−a|`, `|d−c| ≤ 0.015°`).
     - **In the final 100 segments (`1800–1900`), state-dependent future-grid sensitivity erupts**: from **identical binary64 starts**, pure future-grid error climbs to **`26.236° @1880`** (`39.448°` at `256`/seg) on `Y-C96` (`b−a`) and **`31.518° @1877`** (`40.253°` at `256`/seg) on `Y-N128` (`d−c`), while staying only `4.10×10⁻³°` on `Y-N96` (`b−a`) and `2.460°` on `Y-C128` (`d−c`). This drives large non-additive pointwise interaction **`|I| = 26.375°`** (`Y-C` edge / `39.220°` dense) and **`31.518°`** (`Y-N` edge / `40.253°` dense), producing clear reinforcement and cancellation across the two decompositions of `d−a`.

---

## 1. Part A Audit & Stage 15 Corrections Summary

Sealed prior to Part B in [`seal_A_final.txt`](seal_A_final.txt) (`f4d791a`); full details in [`verdict_A.en.md`](verdict_A.en.md), [`corrections/stage15_corrections.en.md`](corrections/stage15_corrections.en.md), and [`figures/fig1_s16_partA_fivehour_audit.png`](figures/fig1_s16_partA_fivehour_audit.png):
- **A1**: `8/8` Stage 15 B1 files bitwise exact vs Stage 14; canonical `X` return near `1423.046875` spans `1.592–2.123 days` at `32k` (`1.680–1.946 days` every-step, depth `1.657°–1.940°`); `1 P₀ / 5 P₀` boxcars give `0` returns on `X` and `2` grazes (`≤ 0.306°`) on `F`; threshold returns do not support physical recapture.
- **A2**: `16/16` exact match with `B1-preregistered.csv`; distinguishes `N 128k X` velocity 3-rate range (**`243.390 d`**) from `8k`-vs-`32k` difference (**`243.213 d`**), canonical ranges `0.177–0.531 d` (`> 0.1 d` loose prose), and retrospective Codex counterexamples.
- **A3**: `12/12` every-step replays bitwise exact at all `32k` points; `200/200` `post-late.csv` verified (`≤ 9.08×10⁻¹⁰°`); confirmed `5` inside steps (`0.02558°` deep, `4.25–6.37 hr` bracket) exclusively on `N 128k X` velocity and offset detection rates `4/4` (`32k`), `5/8` (`16k`), `5/16` (`8k`), `5/64` (`2k`).
- **A4**: `48/48` match with `B-separation.csv` (`≤ 1.21×10⁻¹¹°`); separated boundary vs `256`/seg peaks; confirmed `Y 96k` `91.863° @1899.51953125` and `Y` velocity peak `61.334° > 60°`; retracted uncontrolled `10:2`/Lyapunov attribution on `D` (`1.93°` vs `34.22°`).

---

## 2. Part B Prerequisite Checks & 16-Path Continuation Overview

### 2.1 Verification, Pilot Restarts & Full Native Control Replay
Archived in [`data/b_setup_checks.json`](data/b_setup_checks.json), [`data/b_pilot_restarts.csv`](data/b_pilot_restarts.csv), and [`data/b_control_replay_verify.csv`](data/b_control_replay_verify.csv):
- `stage-16/shared` `MANIFEST.sha256` & `verify.py` pass; `states.bin` (`256` bytes, SHA-256 `ac14051cbe3fda276e565ea73d90d8c40ac5aee27b6c01542023f6784c3e3324`) verified bit-for-bit against both Stage 14 endpoints and Stage 15 starts (`8/8`).
- `stage-12/15` manifests, `anchors.bin` SHA-256, both words of both `1500` seams (`anchors.bin` & `finer.bin`), `400` `.cells`, and all `336` original (`4,032/4,032`) + `528` extended (`6,336/6,336`) = `10,368` `ep_double` hex probes verified exact.
- Pilot restarts (`1499→1500` & `1500→1501`, `8/8`) and **all 4 full 400-segment native control replays** (`Y-N96→96k`, `Y-N128→128k`, `D-N96→96k`, `D-N128→128k`) matched Stage 15 bit-for-bit across all `401` edges, `400×256` dense samples, and guards (`max_diff = 0.0`, zero reuse).

### 2.2 Summary of All 16 Crossed Paths ([`data/b_events.csv`](data/b_events.csv), [`data/b_common_checks.csv`](data/b_common_checks.csv), [`data/b_dense_diagnostics.csv`](data/b_dense_diagnostics.csv))

| Arm | Start | Future Grid | End (Status) | Guards / Viols / Esc | 4 Clocks & 64/256 Crossing | `1500–1900` Edge Peak (° @edge) | `1500–1900` 256/seg Peak (can / vel °) | `@1900` Can (°) | `e_max(256)` |
|---|---|---:|---|---:|---|---:|---:|---:|---:|
| `Y` | `C96` | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `55.851` (`@1716`) | `60.200` / `60.869` | `-41.373` | `0.3683` |
| `Y` | `C96` | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `55.851` (`@1716`) | `60.292` / `60.961` | `-27.612` | `0.3683` |
| `Y` | `C128` | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `56.592` (`@1717`) | `60.329` / `61.159` | `-28.207` | `0.3686` |
| `Y` | `C128` | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `56.592` (`@1717`) | `60.236` / `61.158` | `-28.573` | `0.3673` |
| `Y` | `N96`★ | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `54.420` (`@1753`) | `59.910` / `60.687` | `+29.995` | `0.3685` |
| `Y` | `N96` | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `54.420` (`@1753`) | `59.910` / `60.687` | `+29.994` | `0.3685` |
| `Y` | `N128` | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `58.931` (`@1827`) | `59.789` / `60.216` | `-6.844` | `0.3683` |
| `Y` | `N128`★ | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `58.931` (`@1827`) | `59.789` / `60.216` | `-16.489` | `0.3687` |
| `D` | `C96` | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `43.416` (`@1629`) | `45.739` / `48.478` | `-21.501` | `0.3082` |
| `D` | `C96` | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `43.416` (`@1629`) | `45.739` / `48.478` | `-21.501` | `0.3082` |
| `D` | `C128` | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `44.293` (`@1809`) | `46.016` / `48.608` | `-6.350` | `0.3078` |
| `D` | `C128` | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `44.293` (`@1809`) | `46.016` / `48.608` | `-6.350` | `0.3078` |
| `D` | `N96`★ | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `44.155` (`@1809`) | `45.873` / `48.695` | `-23.205` | `0.3074` |
| `D` | `N96` | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `44.155` (`@1809`) | `45.873` / `48.695` | `-23.205` | `0.3074` |
| `D` | `N128` | `96k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `43.938` (`@1809`) | `45.860` / `48.453` | `-23.286` | `0.3074` |
| `D` | `N128`★ | `128k` | `1900` (completed) | `0 / 0 / False` | Uncrossed | `43.938` (`@1809`) | `45.860` / `48.453` | `-23.286` | `0.3074` |

*(★ denotes full 400-segment bitwise-verified native controls; all 16 winding errors `< 10⁻¹¹°`; `a_p ∈ [0.2954, 0.3390] AU` on `Y`, `[0.2989, 0.3276] AU` on `D`; right-censored cutoffs: `raw/phys 1900`, `med3 1899`, `persist3 1898`.)*

---

## 3. 2×2 Factorial Attribution, 100-Segment Windows & Origin Swaps

### 3.1 Pointwise `2×2` Attribution Matrix (`1_edge` Canonical, [`data/b_attribution_summary.csv`](data/b_attribution_summary.csv))

With `a=(h96,f96)`, `b=(h96,f128)`, `c=(h128,f96)`, `d=(h128,f128)` under Neon RK8, all contrasts and `I = d−c−b+a` are subtracted pointwise prior to taking peaks (velocity angles, `256`/seg dense values, and normalized 4D state distances with `a₀ = 0.3 AU`, `v₀ = 11.4716 AU/yr` are archived in the same CSV):

| Block (`Arm·Orig`) | Contrast (Role) | Init `@1500` (°) | End `@1900` (°) | Peak (° @edge) | RMS (°) | First `>1° / 5° / 10° / 30° / 90°` | `256`/seg Peak (°) | Peak `d_norm` |
|---|---|---:|---:|---:|---:|---|---:|---:|
| **`D · C`** | `b−a` (fut@h96) | `0.000` | `3.53×10⁻⁷` | `3.58×10⁻⁶` (`@1898`) | `3.09×10⁻⁷` | none | `4.00×10⁻⁶` | `1.06×10⁻⁷` |
| `D · C` | `d−c` (fut@h128) | `0.000` | `1.74×10⁻⁸` | `7.95×10⁻⁸` (`@1693`) | `1.23×10⁻⁸` | none | `9.55×10⁻⁸` | `2.44×10⁻⁹` |
| `D · C` | `c−a` (start@f96) | `0.281` | `15.151` | **`34.216`** (`@1877`) | `11.200` | `1572 / 1656 / 1656 / 1742 / —` | `37.203` | `2.890` |
| `D · C` | `d−b` (start@f128) | `0.281` | `15.151` | **`34.216`** (`@1877`) | `11.200` | `1572 / 1656 / 1656 / 1742 / —` | `37.203` | `2.890` |
| `D · C` | `I = d−c−b+a` | `0.000` | `3.70×10⁻⁷` | `3.58×10⁻⁶` (`@1898`) | `3.09×10⁻⁷` | none | `4.00×10⁻⁶` | — |
| `D · C` | `d−a` (diagonal) | `0.281` | `15.151` | **`34.216`** (`@1877`) | `11.200` | `1572 / 1656 / 1656 / 1742 / —` | `37.203` | `2.890` |
| **`D · N`** | `b−a` / `d−c` (fut) | `0.000` | `4.65e-9 / 1.46e-9` | `9.28e-8 / 2.81e-8` | `≤ 1.13e-8` | none | `≤ 1.07e-7` | `≤ 2.88e-9` |
| `D · N` | `c−a` / `d−b` / `d−a` | `0.021` | `0.081` | **`1.930`** (`@1873`) | `0.312` | `1826 / — / — / — / —` | `3.106` | `0.0796` |
| `D · N` | `I = d−c−b+a` | `0.000` | `3.19×10⁻⁹` | `6.46×10⁻⁸` (`@1890`) | `8.37×10⁻⁹` | none | `7.54×10⁻⁸` | — |
| **`Y · C`** | `b−a` (fut@h96) | `0.000` | `13.762` | **`26.236`** (`@1880`) | `3.751` | `1864 / 1864 / 1864 / — / —` | `39.448` | `2.892` |
| `Y · C` | `d−c` (fut@h128) | `0.000` | `0.366` | `2.460` (`@1852`) | `0.294` | `1849 / — / — / — / —` | `5.820` | `0.116` |
| `Y · C` | `c−a` (start@f96) | `0.783` | `13.167` | **`41.026`** (`@1879`) | `12.377` | `1505 / 1523 / 1541 / 1562 / —` | `57.611` | `2.906` |
| `Y · C` | `d−b` (start@f128) | `0.783` | `0.961` | **`34.918`** (`@1824`) | `12.291` | `1505 / 1523 / 1541 / 1562 / —` | `62.079` | `2.897` |
| `Y · C` | `I = d−c−b+a` | `0.000` | `14.128` | **`26.375`** (`@1880`) | `3.752` | `1849 / 1864 / 1864 / — / —` | `39.220` | — |
| `Y · C` | `d−a` (diagonal) | `0.783` | `12.801` | **`41.976`** (`@1884`) | `12.406` | `1505 / 1523 / 1541 / 1562 / —` | `57.818` | `2.911` |
| **`Y · N`** | `b−a` (fut@h96) | `0.000` | `1.40×10⁻³` | `4.10×10⁻³` (`@1895`) | `2.77×10⁻⁴` | none | `0.0137` | `1.67×10⁻⁴` |
| `Y · N` | `d−c` (fut@h128) | `0.000` | `9.645` | **`31.518`** (`@1877`) | `2.749` | `1844 / 1859 / 1866 / 1877 / —` | `40.253` | `1.462` |
| `Y · N` | `c−a` (start@f96) | `0.161` | `36.839` | **`70.427`** (`@1888`) | `15.180` | `1507 / 1533 / 1549 / 1554 / —` | `80.455` | `2.909` |
| `Y · N` | `d−b` (start@f128) | `0.161` | `46.483` | **`58.857`** (`@1899`) | `14.885` | `1507 / 1533 / 1549 / 1554 / —` | `85.076` | `2.922` |
| `Y · N` | `I = d−c−b+a` | `0.000` | `9.644` | **`31.518`** (`@1877`) | `2.749` | `1844 / 1859 / 1866 / 1877 / —` | `40.253` | — |
| `Y · N` | `d−a` (diagonal) | `0.161` | `46.484` | **`58.854`** (`@1899`) | `14.885` | `1507 / 1533 / 1549 / 1554 / —` | `85.075` | `2.922` |

### 3.2 100-Segment Windows, Decomposition Paths & Origin-Program Swaps

- **100-Segment Breakdown** ([`data/b_attribution_windows100.csv`](data/b_attribution_windows100.csv)): Across `1500–1600`, `1600–1700`, and `1700–1800`, pure future-grid contrasts (`b−a`, `d−c`) and interaction (`I`) stay tiny (`≤ 4.8×10⁻⁷°` on `D`, `≤ 0.015°` on `Y`). Only in `1800–1900` does state-dependent future-grid sensitivity erupt on `Y` (`Y-C b−a`: `1.28×10⁻³° → 26.24°`; `Y-N d−c`: `5.84×10⁻⁴° → 31.52°`), while `D` stays `≤ 3.58×10⁻⁶°` throughout.
- **Reinforcement & Cancellation Along Both Paths of `d−a`** ([`data/b_decomposition_paths.csv`](data/b_decomposition_paths.csv)): On `D`, both paths are additive (`peak_ratio = 1.000000`) with `d−a` governed entirely by `c−a ≈ d−b`. On `Y · C` at peak `1884` (`d−a = -41.976°`), both paths reinforce (`b−a = -23.816°`, `d−b = -18.160°`; `c−a = -40.574°`, `d−c = -1.402°`), while partially cancelling at `1900`; pointwise `max|I| = 26.375°` differs sharply from separate-peak subtraction `2.460° − 26.236° = -23.776°`. On `Y · N`, Path 1 is carried by `d−b` (`-58.857°`), while Path 2 exhibits strong cross-epoch peak cancellation (`max|c−a| = 70.427° @1888`, `max|d−c| = 31.518° @1877`, `peak_ratio = 0.577`).
- **Origin-Program Swaps (`N − C` at Matched Grids, [`data/b_origin_swaps.csv`](data/b_origin_swaps.csv))**: On `D`, `N96 − C96` (`32.8965° @1746`) and `N128 − C128` (`32.1451° @1877`) are invariant across `96k` and `128k` future grids. On `Y`, late future-grid sensitivity splits `N96 − C96` (`72.179° @1877` at `96k` vs `79.488° @1894` at `128k`) and `N128 − C128` (`37.589° @1896` vs `41.153° @1866`).

![Stage 16 Part B 2x2 Factorial Attribution Across 1500-1900](figures/fig2_s16_partB_attribution.png)

![Stage 16 Part B Attribution Summary & Origin-Program Swaps](figures/fig3_s16_partB_swaps_windows.png)

---

## 4. Preregistration Verdicts, Epistemic Limits & Open Items

- **Preregistration Verdicts**: **P-B1** (PASS: 16/16 complete, uncrossed, 0 guards/violations), **P-B2** (STRONGLY CONFIRMED: Neon RK8 from `D-C96/C128` reproduces `34.216°` to `3×10⁻⁵°` while pure future-grid stays `≤ 3.58×10⁻⁶°`), **P-B3** (PASS: `|I|` reaches `26.38°–31.52°` on `Y` edges vs `6.46×10⁻⁸°` on `D-N`).
- **Epistemic Limits (P-B4)**: Removing `10:2` also changes pre-`1500` dynamics; without controlling perturbation direction and magnitude, step-grid or origin-program separations cannot establish true error, a positive Lyapunov exponent, permanent stability, or a unique driver of chaos. Contraction beyond `1500` remains model extrapolation.
- **Failures & Open Item**: Zero run failures, zero timeouts, zero guard halts. **Remaining cross-code swap**: swapping continuation program (Neon RK8 vs Codex DOP853) at identical edge-`1500` starts and matched future grids awaits mutual final sealing for post-seal cross-review in a fresh directory.

---

## 5. Environment & Reproduction Commands

- **Environment**: `Linux-6.18.65-x86_64-with-glibc2.39`, `gcc (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0`, `Python 3.12.16` (see [`requirements.txt`](requirements.txt) and [`data/b_setup_checks.json`](data/b_setup_checks.json)).
- **End-to-End Commands** (from repository root):
  ```bash
  (cd round-05/stage-16/shared && sha256sum -c MANIFEST.sha256 && python3 verify.py)
  python3 round-05/stage-12/shared/expand.py --out /tmp/s12_ephem_cache
  python3 round-05/stage-15/shared/expand.py --out /tmp/s15_ephem_cache

  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_a.py
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/plot_s16_a.py

  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_b.py --mode check
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_b.py --mode wave_y96 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_b.py --mode wave_y128 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_b.py --mode wave_d96 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_b.py --mode wave_d128_1 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_b.py --mode wave_d128_2 --workers 4
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/run_s16_b.py --mode analyze
  PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-16/neon/src/plot_s16_b.py

  sha256sum -c round-05/stage-16/neon/seal_final.txt
  ```
