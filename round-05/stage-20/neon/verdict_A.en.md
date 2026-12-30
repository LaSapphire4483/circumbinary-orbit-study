# Round 05 Stage 20 Part A Independent Verification Verdict & Errata Summary

- **Timestamp (Perth time)**: `2026-12-30T20:54:00+08:00`
- **Part A Preregistration Seal**: `412e734` (`seal_A_prereg.txt` passes `sha256sum -c` with zero edits to frozen scripts; `src/fix_s18_s19_reports_v2.py` was added alongside untouched `fix_s18_s19_reports.py` solely to fix a two-character Chinese substring match at Stage 19 L38 `局部哈密顿辛性` and one max-cell label `N96_N`, without modifying any computation or sealed file)
- **Pinned References & Scope**: Stage 19 release `d235ec8ec47542856ae71ce753ef48c3b36cb9e9` (`replay-review.sh --verify` OK), Neon Stage 19 seal `fde00b61340e814775a8211fbb3f2fc35dc308c9`, shared inputs `03c5ec7dd45c99016064a73cfc2daa178d007b94`; strictly `V1` Phase 9, `1720–1740` (`H = 15.496846586151104` yr × `365.25` d/yr = `5660.223215591691` d/seg). `U1–U3` strictly isolated.

---

## 1. Layered Verdict Summary

| Evidence Layer | Audit Item | Key Measured Outcome | Verdict |
|---|---|---|---|
| `archived_rescore` | **A1a Raw-Array Rescore** | Independently recomputed `Y, N96` (`C/N × 96k/128k`) from raw Codex & Neon Stage 19 `.npz` on closed `[1729, 1731]` at `64, 256, 1280, 6400`/seg: `0` initial-byte diffs, `0.0` `6400→256` nesting diff; `32/32` rows match `B_dips.csv` with `Δt = 0`, max `|ΔG| = 0.000e+00`, and exact local-minima counts | **FULLY CONFIRMED** |
| `native_replay` | **A1b Native Replay** | Unmodified `stage-19/neon/src/rk8_var_s19.c` replayed Neon's 4 `Y, N96` runs from `1720` to `1740` (`49.4–68.7 s`/run): `4/4` completed with `0` guards and `total_diff_bits = 0` (`uint64` bitwise identity) across all 9 arrays (`y/M/xi` edges, dense, fine) | **BITWISE REPRODUCED** |
| `archived_rescore` | **A2 ~41-Day Lag Audit** | Matches `posthoc_minima.csv` on `8/8` rows (`Δt = 0`, `ΔG = 0.000e+00`). Provider `N` minimum `1729.2653125` lags equal-length bracket `1729.25796875–1729.258125` by **`40.68–41.57` days** (neighbor-extended **`39.80–42.45` days**, uncensored); provider `C` minimum `1729.981875` starts its bracket `1729.981875–1729.98203125` (sample lag `-0.88–0.00` days; neighbor-extended `-1.77–+0.88` days, uncensored) | **FULLY CONFIRMED (distinct from ~11.10-yr `C` vs `N` provider gap)** |
| `archived_rescore` | **A3 Sections 5–6 Numerical & Event Fixes** | Fixed 20 swapped Codex `stats` rows (`20/20` match `A_telemetry.csv`); refuted Stage 19 Section 3.2 `≤ 0.1%` claim at `1740` vs `‖D‖` (Neon `N96 128k` max `0.1017%`, both grids `0.2745%`; Codex both grids `3.8601%`); dual-definition `‖D‖` vs `‖A+B‖` ratios match `gain_definition.csv` to `0.0`; restored all `85/88` untruncated `Y−10 C128` exits/re-entries with both residence duration formulas and censoring | **AUDITED & CORRECTED** |
| `archived_rescore` | **A4 Tableau, Guards, 7 Preflight Versions & Reports** | Exact rational Butcher tree audit confirms `200/200` order-1..8 conditions exact and `286/286` order-9 trees fail → corrected to **13-stage explicit 8th-order Fehlberg 7/8-type** method; post-hoc 5-guard stage check `0` hits across 16 runs; 7 preflight commits (`d7375ac`→`ff429d5`) transparently scored against BOTH original (`8` failures, flagged as protocol deviation) and amended limits (all pass); full corrected Stage 19 + updated Stage 18 reports under `corrections/` pass **`140/140` relative link checks (`0` broken)** | **COMPLETED & VERIFIED** |

---

## 2. A1 & A2 Key Quantitative Results (Layers Separated)

### 2.1 `6400`/seg Equal-Length Bracket vs Minimum Lag (`archived_rescore`, [data/a2_posthoc_lag_verify.csv](data/a2_posthoc_lag_verify.csv))

| Impl | Provider | Grid `n` | Global Min `t_min` (Neighbors) | `G_min = ‖D‖` | `d = ‖A‖−‖B‖` Bracket | Sample Lag (days) | Neighbor Range (days) | Censoring | Diff vs `posthoc_minima.csv` |
|---|---|---:|---|---:|---|---:|---:|---|---:|
| `C` | `N96 · C` | `96k/128k` | `1729.9818750` (`1729.98171875, 1729.98203125`) | `0.00026167` | `1729.9818750–1729.98203125` | `-0.88 – 0.00` | `-1.77 – +0.88` | none | `0.0` |
| `N` | `N96 · C` | `96k/128k` | `1729.9818750` (`1729.98171875, 1729.98203125`) | `0.00026167` | `1729.9818750–1729.98203125` | `-0.88 – 0.00` | `-1.77 – +0.88` | none | `0.0` |
| `C` | `N96 · N` | `96k/128k` | `1729.2653125` (`1729.26515625, 1729.26546875`) | `0.00030415` | `1729.25796875–1729.2581250` | **`40.68 – 41.57`** | **`39.80 – 42.45`** | none | `0.0` |
| `N` | `N96 · N` | `96k/128k` | `1729.2653125` (`1729.26515625, 1729.26546875`) | `0.00030415` | `1729.25796875–1729.2581250` | **`40.68 – 41.57`** | **`39.80 – 42.45`** | none | `0.0` |

- **Inter-provider separation (distinct comparison)**: Provider `C` vs `N` troughs are separated by `0.7165625` seg = `4,055.90` days = **`11.1044` yr**, completely distinct from the ~41-day within-provider offset on `N`.
- **Both runner-up definitions (`6400`/seg)**: Unfiltered strict local minima give `1729.9896875` (`C`, `G = 0.000470`) and `1729.25796875` (`N`, sitting right at the left edge of the equal-length bracket!); requiring `≥ 0.02`-seg separation (`50|k − k_min| ≥ cadence`) gives `1729.9615625` (`C`, `G = 0.001438`) and `1729.23703125` (`N`, `G = 0.001759`). Full tables: [data/a1_trough_cadences_rescore.csv](data/a1_trough_cadences_rescore.csv), [data/a1_all_local_minima.csv](data/a1_all_local_minima.csv), [data/a1_all_equal_length_brackets.csv](data/a1_all_equal_length_brackets.csv).

### 2.2 Neon Native Replay (`native_replay`, [data/a1_neon_native_replay.csv](data/a1_neon_native_replay.csv))
- All four `Y, N96` runs (`C/N × 96k/128k`) completed 20 segments (`1,920,000 / 2,560,000` steps) with `0` guards and **`total_diff_bits = 0, max_abs_diff = 0.0`** across all 9 archived arrays.

---

## 3. A3 & A4 Errata & Verification Checklist

1. **Swapped Codex `stats` (20 rows)** ([corrections/a_telemetry_fixed.csv](corrections/a_telemetry_fixed.csv)): Fixed `run_s19_a.py` L235–236 column swap to `(steps, guard_flag, peak_e)` per `driver.py` L51; `20/20` rows match `A_telemetry.csv` (`1,920,000 / 2,560,000` steps, `0` guards).
2. **`1740` FD vs Independent Column `‖D‖`** ([corrections/b1_1740_fd_vs_D_fixed.csv](corrections/b1_1740_fd_vs_D_fixed.csv)): Withdrawn universal `≤ 0.1%` claim. Breakdown:
   - Neon `N96 128k` max = **`0.1017%`** (`N96_C, 128k, 10⁻⁸`); Neon `N96` both grids max = **`0.2745%`** (`N96_N, 96k, 10⁻⁸`);
   - Codex `N96` both grids max = **`3.8601%`** (`N96_C, 96k, 10⁻⁸`; `128k` max `1.2696%` on `N96_N, 10⁻⁸`);
   - All 16 `C128` cells are `≤ 0.0895%`.
3. **8 Intervention Ratios (`‖D‖` vs `‖A+B‖`)** ([corrections/b3_intervention_ratios_fixed.csv](corrections/b3_intervention_ratios_fixed.csv)): Max `|ratio_D − ratio_AB| = 1.82772e-5` (`N96_C 96k`); `0.0` discrepancy vs `gain_definition.csv` on all 8 rows (plus late-window `(1735, 1740]` ratios).
4. **Untruncated `Y−10` Events & Dual Residence Durations** ([corrections/b2_timing_rho002_fixed.csv](corrections/b2_timing_rho002_fixed.csv), [corrections/b2_episodes_full.csv](corrections/b2_episodes_full.csv)): All `85/88` departures and re-entries restored for `Y−10 C128` (`8/8` match `truncated_events.csv`), reporting both `last − first` and `count × spacing` with explicit censoring.
5. **RK8 Tableau & Stage Guards** ([corrections/rk8_tableau_order_audit.csv](corrections/rk8_tableau_order_audit.csv), [corrections/stage_guard_audit.csv](corrections/stage_guard_audit.csv)): Exact rational Butcher tree audit verifies `200/200` order-1..8 conditions and `286/286` order-9 failures (Fehlberg 7/8-type, NOT Cooper–Verner); post-hoc 5-guard stage check confirmed `0` hits across all 16 Stage 19 runs; Stage 20 Part B enforces all 5 guards at every RK stage.
6. **Seven Preflight Revisions** ([corrections/preflight_threshold_audit.csv](corrections/preflight_threshold_audit.csv), [corrections/preflight_timeline_7versions.csv](corrections/preflight_timeline_7versions.csv)): Full timeline `d7375ac`→`ff429d5` (UTC & Perth); scored against original `d7375ac` limits, `8` items failed (CD4 `1e-6/1e-7`, Kepler `4096/96k`, 1-seg pilot `symp1/col_rel`, flagged transparently as a protocol deviation), while all pass amended `ff429d5` limits and common task gates.
7. **Corrected Reports & Link Verification**: Complete bilingual corrected reports ([stage19.report.zh.md](corrections/stage19.report.zh.md), [stage19.report.en.md](corrections/stage19.report.en.md), [stage18.report.zh.md](corrections/stage18.report.zh.md), [stage18.report.en.md](corrections/stage18.report.en.md)), line diffs, and errata delivered under `corrections/`; [corrections/link_audit.csv](corrections/link_audit.csv) confirms **`140/140` relative links resolve cleanly (`0` broken)** with `0` edits to historical files.
