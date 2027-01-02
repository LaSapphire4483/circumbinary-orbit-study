# Stage 21 & Stage 20 Errata and Technical Audit Summary (Stage 22 Part A)

This directory contains the revised editions of `round-05/stage-21/neon/report.{zh,en}.md` and `round-05/stage-21/neon/corrections/stage20.report.{zh,en}.md`, together with line diffs, regenerated numeric/prose rounding checks, and link audits. All original files remain untouched.

## Summary of Corrections

1. **Stage 20 Revised Report Line 23 (`N96` 1740 `a₁` Swap & `C128` `ρ` Upper Bounds)**:
   - Recomputed directly from raw Stage 20 `.npz`: `N96 · C` is `37.956 → 39.416 → 64.651` (`37.956056, 39.415801, 64.650803`), `N96 · N` is `37.956 → 39.414 → 64.650` (`37.955987, 39.414414, 64.650103`).
   - Replaced loose 4-decimal bounds `≤ 0.0174` (en, true max `0.01743891`) and `≤ 0.0178` (zh, true max `0.01781546`) with 5-decimal exact upper bounds.
2. **Stage 21 `P-B2c` Narrowing**:
   - Confirmed on both raw archives that on `N96 · N, ΔM = −0.01°`, `T` and `F` keep the same `+` sign for `Δq` while reversing both `Δρ` and `ΔG` (`late`: `0.848% → 13.197%` for `T` vs `11.718% → 0.697%` for `F`), moving `4/33` (`1740`) and `5/33` (`late`) eligible nonzero combos across `2%`. Narrowed `P-B2c` small-offset agreement strictly to `Δq` and `C(q)`.
3. **`j1_w−` Three-Arm Separation, 4 Ineligible `ρ₁` Entries & Non-Overclaiming**:
   - Separated `r00` (safety-guard stop) from `r16, r32` (cross-grid spread failure `grid_D_rel > 0.10`), replaced all 4 ineligible `ρ₁ = 1.0000` cells in Tables 4.1–4.2 with explicit `ineligible` tags, removed all physical escape/chaos wording, and added Section 2.3 documenting both teams' guard times, step accounting, last common complete boundary (`1726`), and first `>10%` spread times.
4. **Four Technical Audits Added in Section 2.3**:
   - Interim `seal_A_final.txt` 2 absent `.pyc` caches vs `192/192` intact `seal_final.txt`;
   - Cross-version diffs (`≤ 2.94e-10` / `≤ 6.93e-11`) vs 8 same-version `rk8_s21.c` 10-seg prefix controls (`0` diff bits);
   - Endpoint high-word (`anchors.bin`) vs `ep_double(256/256)` audit (`max |Δproj²| = 6.66e-16`, `0` class changes);
   - Dual preflight decisions preserved side by side across all 18 original probes (original absolute: `1/5/4` failures; amended relative: `18/18` pass).

- Revised Reports: [stage21.report.zh.md](stage21.report.zh.md) · [stage21.report.en.md](stage21.report.en.md) · [stage20.report.zh.md](stage20.report.zh.md) · [stage20.report.en.md](stage20.report.en.md)
- Audit Tables: [stage21_report_line_diffs.csv](stage21_report_line_diffs.csv) · [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv) · [corrections_numeric_audit.csv](corrections_numeric_audit.csv) · [corrections_prose_audit.csv](corrections_prose_audit.csv) · [corrections_link_audit.csv](corrections_link_audit.csv)
