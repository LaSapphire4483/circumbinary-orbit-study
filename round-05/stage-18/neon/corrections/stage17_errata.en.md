# Stage 17 Neon Archive Errata & Methodological Clarifications (Stage 18 Part A3)

[中文](stage17_errata.zh.md) · [Full Corrected Table (64 rows)](b1_events_corrected.csv) · [16-Row persist3 Diff](persist3_16rows_diff.csv) · [Other 3 Clocks Audit (48 rows)](other_3clocks_audit.csv) · [Synthetic Unit Tests](persist3_synthetic_tests.csv) · [Fixed Scorer](../src/fix_s17_persist3.py)

> [!IMPORTANT]
> This addendum is archived under `round-05/stage-18/neon/corrections/`. All sealed Stage 17 files and manifests (`round-05/stage-17/neon/seal_*.txt`, pinned at `df00b5f33558abde17ced0066f5f742801c16350` / `2f481cc22f20d3e4d8ebdc5b101f8b54afa7fd24`) remain **strictly read-only**.

---

## 1. Correction of 16 `persist3` Rows in Stage 17 `b1_events.csv` & Removal of Hardcoded Zero Counts

### 1.1 Root Cause in Stage 17 Code
In [`round-05/stage-17/neon/src/run_s17_b.py`](../../../stage-17/neon/src/run_s17_b.py), the `persist3` branch of `score_crossings()` had two defects:
1. **Unaligned `final_deg`**: Although `valid_last_seg` was correctly truncated to `1898.0` (reserving a 2-segment right margin), `final_deg` returned `series_deg[-1]` (edge `1900`) instead of `s[-1]` (edge `1898`).
2. **Hardcoded zero counts**: When crossed, the `persist3` branch hardcoded `n_returns = 0` and `n_reexits = 0` rather than tracking state transitions.

### 1.2 Fixed Scorer & Synthetic Unit Test Suite
[`../src/fix_s17_persist3.py`](../src/fix_s17_persist3.py) (`score_clock_fixed`) resolves both issues:
- Marks each 3-point persistent triplet `[i, i+1, i+2]` by its **first index `i`**, requiring `|θ| > 180°` at all three points, and logs the 3-point sign pattern (`first_cross_signs`, e.g., `+++`, `---`, `+-+`).
- Sets `final_deg = series_deg[-3]` aligned with `valid_last_seg = 1898` and evaluates peak magnitude/epoch over the valid prefix `[0 .. N-3]`.
- Eliminates hardcoded zeros: counts every `True → False` transition of the valid first-point boolean stream as a return (`return_stream_segs`) while also recording the actual raw-angle edge where `|θ| ≤ 180°` occurred (`return_raw_segs`), and counts `False → True` transitions as re-exits (`reexit_stream_segs`).
- **5 Synthetic Unit Tests ([`persist3_synthetic_tests.csv`](persist3_synthetic_tests.csv), `5/5 PASS`)**: positive crossing/return/re-exit (`+++`, 2 returns, 1 re-exit), negative crossing/return/re-exit (`---`, 2 returns, 1 re-exit), mixed-sign triplet (`+-+`), `< 3`-point uncrossed tail above `180°`, and length-2 short series.

### 1.3 Verification of All 16 `persist3` Rows & All 48 Other-Clock Rows
Re-scoring all 16 Stage 17 Neon B1 raw `.npz` files from scratch:
- **16 `persist3` rows ([`persist3_16rows_diff.csv`](persist3_16rows_diff.csv))**: Corrected `final_deg` (`1898`) matches [`stage-17/cross-review/persist3_alignment.csv`](../../../stage-17/cross-review/persist3_alignment.csv) `at_1898` to **`≤ 3.26×10⁻¹¹°`**. Max absolute correction is **`54.788938°`** (`N96_1800_N_base_96000`: `+29.993633° → -24.795305°`, matching `54.78894°`). Without hardcoded zeros, all 16 paths independently confirm `0` crossings, `0` returns, `0` re-exits, unchanged peaks/locations, and unchanged right-censored classification.
- **Other 3 clocks (48 rows: `raw, med3, phys_raw`, [`other_3clocks_audit.csv`](other_3clocks_audit.csv))**: Exact **`0.0°`** difference in `final_deg` and `peak_abs_deg` across all 48 rows; `48/48` crossing flags match verbatim.

---

## 2. Three Methodological & Wording Clarifications

1. **Left-Endpoint Inclusion in Boundary RMS**: Stage 17 Neon `b1_contrasts.csv` computed boundary RMS over right endpoints (`d[1:]`, omitting the left boundary), whereas Codex and the cross-review primary tables included the left boundary (`d[0:]`, e.g., 21 points on `1720–1740`), creating up to `0.04235°` difference before convention alignment (`< 1.3×10⁻¹²°` after alignment). All Stage 18 tables explicitly state left-endpoint inclusion (`21` inclusive edges vs `5,120` right-endpoint dense samples).
2. **Numerical Reproduction Ratio vs Causal Share**: Stage 17 Neon cited `99.992%` for the `1720` source-swap gap (`36.68365°`) divided by the Stage 16 cross-solver gap (`36.68649°`). As shown by the `2×2` cross-solver decomposition (`CC, CN, NC, NN`), along `CC−NC + NC−NN` the source term (`36.68678°`) slightly *exceeds* the total gap (`36.68649°`) because the remaining term (`-0.000291°`) partially cancels. Because decomposition terms can add or cancel, such percentages are strictly **path-specific numerical reproduction ratios**, NOT exact causal shares.
3. **Two Perturbation Sizes Cannot Establish an Exact Quadratic Law**: Stage 17 Neon described the `10×` step-size scaling of `det(M)` and `σ_4` as "exact `100×` ∝ `ε²`". Actual Neon ratios are `98.80–98.82×` (`det(M)`) and `102.64–102.66×` (`σ_4`) on `N96`, and `91.96–92.00×` / `91.54–91.57×` on `C128`. This should be described strictly as **near-quadratic scaling (`~92–103×`)**; two amplitudes alone cannot verify an exact power law or separate roundoff from higher-order nonlinearity.
