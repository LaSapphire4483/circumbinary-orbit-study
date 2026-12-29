# Round 05 Stage 18 · Part A Independent Verification & Correction Verdict (Neon)

[中文](verdict_A.zh.md) · [Part A Preregistration](preregistration_A.en.md) · [Stage 17 Errata & Clarifications](corrections/stage17_errata.en.md) · [Part A Summary JSON](data/a_verification_summary.json)

- **Sealing Timestamp (Perth)**: `2026-12-30 00:22 AWST` (UTC+8)
- **Preregistration Seal Baseline**: `e14cfe8` (`seal_A_prereg.txt`, including the blind pre-run cwd fix for `diag/raw.sha256`; zero code changes during execution, all files in `seal_A_prereg.txt` remain bitwise `OK`).
- **Reuse & Non-Revision Statement**: All 40 Phase A trajectories (`8 base + 32 direct`, `89,600,000` steps) completed cleanly with `0` guards, `0` timeouts, `0` common-check violations, and `8/8` bitwise matches vs Stage 17 Neon B1; they will be explicitly reused by identical `plan.csv` `id` in Phase B (not counted as new independent runs). New Stage 18 Part A evidence does **NOT** retroactively revise Stage 17's primary verdict.

---

## 0. Executive Summary & Strict Evidence-Layer Separation

| Item | Evidence Layer | Verdict | Key Quantitative Findings | Archived Data |
|---|---|---|---|---|
| **Pre-flight** | **L2** (archive/shared/seams/probes/pilots) | **ALL PASS** | `replay-review.sh --verify` OK; `stage-18/shared` manifest & `design.py` byte-exact (`states.bin` `eb697814...eef1`); `1500` main & finer hi/lo seams `0` diff; `200+400` `.cells` OK; `336+528` probes `0.0` err; `8/8` `base` 1st-seg pilots bitwise `0` diff | [`a_pilot_base_controls.csv`](data/a_pilot_base_controls.csv), [`a_verification_summary.json`](data/a_verification_summary.json) |
| **A1** Rescore Codex 8 post-hoc `diag/` `.npz` files | **L1** (raw-array rescore) + **L2** (`raw/derived.sha256`; **Codex DOP853 NOT rerun**) | **Exact reproduction of `end.csv`** | Hashes OK; sign alignment `> 0.999999`; `gain` diff `≤ 3.55×10⁻¹⁵`, `rel` diff `≤ 2.08×10⁻¹⁶`, `mid` diff `≤ 5.18×10⁻⁹` (float subtraction order only); `16/16` cells pass; `4/4` `N96` `10⁻⁷` cells improve over 4-axis residual | [`a1_codex_diag_rescore.csv`](data/a1_codex_diag_rescore.csv) |
| **A2** Independent Neon RK8 computation of all 40 Phase A paths (`8 base + 32 direct`) | **L2** (8 `base` 20-seg bitwise check) + **L3** (independent Neon RK8 32 `direct`, scored vs Neon's own `Δ`) | **P-A2 FULLY SUPPORTED (`16/16` pass; `4/4` `N96` `10⁻⁷` improved)** | `8/8` `base` match Stage 17 B1 bit-for-bit across all 21 edges & 5,120 dense pts; `40/40` `0` guards / `0` violations; `C128` `G = 17.1137–17.1722` (`E = 0.155%–0.182%`, spread `≤ 1.00026`); `N96` `G = 0.6704–0.8297` (`E = 10.27%–10.62%`, spread `≤ 1.0031`); `N96` `10⁻⁷` residual drops `7.3–9.2×` (`77.22%–97.91% → 10.55%–10.62%`) | [`a2_base_bitwise_verify.csv`](data/a2_base_bitwise_verify.csv), [`a2_neon_direct_1740.csv`](data/a2_neon_direct_1740.csv), [`a2_neon_direct_gates.csv`](data/a2_neon_direct_gates.csv) |
| **A3** Stage 17 `b1_events.csv` 16 `persist3` rows correction | **L1 + L2** (re-scored from raw Stage 17 `.npz` + 5 synthetic tests) | **16 rows corrected, 48 other-clock rows `0.0°` diff, 3 clarifications archived** | New `final_deg` (`1898`) matches cross-review `at_1898` to `≤ 3.26×10⁻¹¹°`; max abs correction **`54.788938°`**; without hardcoded zeros all 16 confirm `0` crossings/`0` returns/`0` re-exits; `5/5` synthetic unit tests pass | [`persist3_16rows_diff.csv`](corrections/persist3_16rows_diff.csv), [`b1_events_corrected.csv`](corrections/b1_events_corrected.csv), [`stage17_errata.en.md`](corrections/stage17_errata.en.md) |

---

## 1. A1 & A2 Detailed Comparison: Neon Independent RK8+Kahan vs Codex Reference

All 40 Phase A trajectories completed in `144.4 s` on 4 cores (`0` guards, `0` timeouts, `0/204,840` common-check violations). Per-center Neon RK8 gate summary at edge `1740` (scored strictly against Neon's own `Δ`, [`a2_neon_direct_gates.csv`](data/a2_neon_direct_gates.csv)):

| Center | Seed | Src | Neon `G` Range | 4-Cell Spread (`≤1.10`) | Size / Grid Spread | Max Mid (`≤0.10`) | Min Signal (`>10⁻¹²`) | Max `E` (`≤0.20`) | `10⁻⁷` `E` vs S17 4-Axis `E` | Status |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | `C128` | `C` | `17.1137–17.1145` | `1.000045` | `1.000045 / 1.000025` | `0.000160` | `3.423e-7` | `0.159%` | `0.155–0.158%` vs `1.14%` | **ALL PASS** |
| 1 | `C128` | `N` | `17.1678–17.1722` | `1.000257` | `1.000257 / 1.000165` | `0.000291` | `3.434e-7` | `0.181%` | `0.156–0.157%` vs `0.83%` | **ALL PASS** |
| 2 | `N96` | `C` | `0.6704–0.6718` | `1.001974` | `1.001974 / 1.000781` | `0.003401` | `1.343e-8` | `10.62%` | `10.55–10.62%` vs `77.2%` | **ALL PASS** |
| 3 | `N96` | `N` | `0.8272–0.8297` | `1.003101` | `1.002883 / 1.003100` | `0.005756` | `1.654e-8` | `10.61%` | `10.59–10.61%` vs `97.9%` | **ALL PASS** |

Neon RK8+Kahan independently replicates Codex's post-hoc direct-perturbation finding with even tighter `N96` spread (`1.0020 / 1.0031` vs Codex `1.0468 / 1.0175`) and lower max residual (`10.62%` vs `14.01%`), confirming `4/4` dramatic `N96` `10⁻⁷` improvement (`7.3–9.2×`) over Stage 17's 4-axis column combination. Transparently noted: at `10⁻⁸`, 4 cells (`C128 N` and `N96 C`) have marginally higher direct `E` than 4-axis `E` (by `0.03%–0.66%`), all well below `20%`.

---

## 2. A3 Completion & Sealing Status

All 16 `persist3` rows are corrected (`max = 54.788938°`, matching cross-review `at_1898` to `≤ 3.26×10⁻¹¹°`), all 48 other-clock rows match to `0.0°`, 5/5 synthetic unit tests pass, and all three methodological clarifications are archived in [`corrections/stage17_errata.en.md`](corrections/stage17_errata.en.md). Part A is now sealed locally as `seal_A_final.txt` and committed prior to Part B preregistration.
