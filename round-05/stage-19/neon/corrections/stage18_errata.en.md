# Stage 18 Neon Report Formal Errata (Stage 19 Part A4 Corrections)

> The original sealed files `round-05/stage-18/neon/report.{zh,en}.md` and `seal_final.txt` remain strictly read-only and unmodified. Complete corrected reports are archived here: [stage18.report.zh.md](stage18.report.zh.md) and [stage18.report.en.md](stage18.report.en.md), generated deterministically by [../src/fix_s18_reports.py](../src/fix_s18_reports.py), with exact line-level before/after records in [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv).

## 1. Eight Midpoint-Ratio Replacements in Section 5.1 (`C` Source, `128k`, `10⁻⁸`)

| Seed | Direction | Printed (Erroneous) | Raw Recomputed (`sum_first`) | Raw Recomputed (`sub_first`) | Replacement | Cross-Review Match |
|---|---|---:|---:|---:|---:|---|
| `C128_C` | `flat` | `4.19e-5` | `1.779898681609e-05` | `1.779898681609e-05` | **`1.78e-05`** | Exact match |
| `C128_C` | `flip` | `4.29e-5` | `3.421593514752e-05` | `3.421593630213e-05` | **`3.42e-05`** | Exact match |
| `C128_C` | `swap` | `4.14e-5` | `1.667072660746e-05` | `1.667072759971e-05` | **`1.67e-05`** | Exact match |
| `C128_C` | `swaprev` | `4.24e-5` | `1.615548732372e-05` | `1.615549287701e-05` | **`1.62e-05`** | Exact match |
| `C128_C` | `normal` | `2.65e-4` | `6.666336134619e-04` | `6.666336136031e-04` | **`6.67e-04`** | Exact match |
| `C128_C` | `turn0` | `2.30e-5` | `2.319056658395e-06` | `2.319056658395e-06` | **`2.32e-06`** | Exact match |
| `C128_C` | `turn` | `4.19e-5` | `1.516000242571e-05` | `1.516000242571e-05` | **`1.52e-05`** | Exact match |
| `N96_C` | `flat` | `7.36e-5` | `1.299101108307e-04` | `1.299101108307e-04` | **`1.30e-04`** | Exact match |

(All other 8 midpoints for `C` source, `128k`, `10⁻⁸` were already correct; full 16-row raw audit in [../data/a_16midpoints_audit.csv](../data/a_16midpoints_audit.csv).)

## 2. Attribution Withdrawal, Hypothesis Downgrades & Sections 5–6 Audit Fixes

1. **Withdrawal of `11∶2` Attribution**: Arm `Y` uses `dw10 = 0, dw11 = -1` (retaining `10∶2` and **removing the specified `11∶2` term**). Causal attribution to `11∶2` in Section 5.2 is withdrawn.
2. **Downgrade of Iso-Frequency Surface & Strict `1/G` Law to Hypotheses**: Finite-window cancellation cannot prove an exact iso-frequency surface, and `E_M17 × G` varies substantially across directions at fixed history/offset; both are downgraded to hypotheses.
3. **Ranges, Counts, Rounding & Dense Angle Cadence**: Fixed `N96_C swap` rounding (`1.03× → 1.02×` from `1.024904`); added full-grid upper bounds (`25.53×`, `64.84×`), all-64-cell `10⁻⁸` four-axis error (`2.85e-7 – 1.027%`), max anti-parallel deviation (`0.001414°`), all-offset inter-trajectory angle gap bounds (`0.159° / 0.0158° / 0.873°`), and dense `256`/seg baseline angle peaks (`59.38° / 60.30°`).
4. **Transparent Preregistration Grading**: Separated passed gates from falsified mechanism sub-expectations across `P-B1`, `P-B2` (joint condition failed), and `P-B3`, retaining all refuted sub-predictions.
