# Round 05 Stage 19 — Neon Independent Archive

Strict scope: `V1` Phase 9 (`p09`), shared `1720` centers (`states.bin` rows `0, 33, 66, 99`), models `Y` (`dw10=0, dw11=-1`) and `Y−10` (`dw11=-1`, smooth first-segment `u ∈ [0.45, 0.55]` removal of `10∶2`), window `1720–1740`. `U1–U3` strictly isolated.

## Key Documents
- **Final Reports**: [report.zh.md](report.zh.md) | [report.en.md](report.en.md)
- **Part A Preregistration & Sealed Verdict**: [preregistration_A.zh.md](preregistration_A.zh.md) | [preregistration_A.en.md](preregistration_A.en.md) | [verdict_A.zh.md](verdict_A.zh.md) | [verdict_A.en.md](verdict_A.en.md)
- **Stage 18 Corrected Reports & Errata**: [corrections/stage18.report.zh.md](corrections/stage18.report.zh.md) | [corrections/stage18.report.en.md](corrections/stage18.report.en.md) | [corrections/stage18_errata.zh.md](corrections/stage18_errata.zh.md) | [corrections/stage18_errata.en.md](corrections/stage18_errata.en.md) | [corrections/stage18_report_line_diffs.csv](corrections/stage18_report_line_diffs.csv)
- **Part B Preregistration**: [preregistration_B.zh.md](preregistration_B.zh.md) | [preregistration_B.en.md](preregistration_B.en.md)

## Directory Layout
- `src/` — Part A driver (`run_s19_a.py`), deterministic Stage 18 report correction scripts (`fix_s18_reports.py`, `fix_s18_reports_v2.py`), Part B exact `Dual4` AD variational C engine (`rk8_var_s19.c`), Part B driver & analyzer (`run_s19_b.py`), figure generator (`plot_s19.py`).
- `corrections/` — Complete corrected Stage 18 bilingual reports (with verified relative links), line-level diff log, and bilingual errata.
- `data/` — Part A verification CSVs/JSON (`a_*`), Part B pre-flight/quality/B1/B2/B3 CSVs/JSON (`b_*`, `b1_*`, `b2_*`, `b3_*`), and `data/states/` containing all `16` compressed `.npz` variational trajectories (edges, `256`/seg dense, and `6,400`/seg fine over `1729→1731` for `Y, N96`).
- `figures/` — `fig1_s19_b1_trough_1730.png`, `fig2_s19_b2_geometry_timing.png`, `fig3_s19_b3_timesplit_y10.png`.
- `logs/` — Full execution logs (`part_a.log`, `part_b_preflight.log`, `part_b_96k.log`, `part_b_128k.log`, `part_b_analyze.log`).
- `seal_A_prereg.txt`, `seal_A_final.txt`, `seal_B_prereg.txt`, `seal_final.txt` — Complete cryptographic SHA-256 seal chain (verify from repository root with `sha256sum -c`).
