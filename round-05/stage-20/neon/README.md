# Round 05 Stage 20 — Neon Independent Archive

- **Reports**: [report.zh.md](report.zh.md) · [report.en.md](report.en.md)
- **Part A Preregistration & Verdict**: [preregistration_A.zh.md](preregistration_A.zh.md) · [preregistration_A.en.md](preregistration_A.en.md) · [verdict_A.zh.md](verdict_A.zh.md) · [verdict_A.en.md](verdict_A.en.md)
- **Stage 18 & 19 Corrections**: [corrections/](corrections/) (`stage19.report.{zh,en}.md`, `stage18.report.{zh,en}.md`, errata, line diffs, fixed CSVs, `link_audit.csv`)
- **Part B Preregistration**: [preregistration_B.zh.md](preregistration_B.zh.md) · [preregistration_B.en.md](preregistration_B.en.md)
- **Source Code**:
  - `src/run_s20_a.py` (frozen Part A audit & native replay)
  - `src/fix_s18_s19_reports.py` (frozen) & `src/fix_s18_s19_reports_v2.py` (Stage 18/19 correction generator)
  - `src/rk8_s20.c` (frozen 13-stage Fehlberg 7/8 RK8+Kahan kernel, 5 stage guards, 32k/native B1 sampler, 80-ODE coupled two-path propagator)
  - `src/run_s20_b.py` (frozen) & `src/run_s20_b_v2.py` (Part B driver with dual original/amended pilot logging)
  - `src/plot_s20.py` (3 publication-grade figures under `figures/`)
- **Data**: `data/states/` (24 `.npz` standalone variational runs, incl. 32,000/seg & native-step B1 arrays), `data/twopath/` (8 `.npz` coupled 80-ODE runs), and all Part A / B CSV & JSON outputs.
- **Seal Chain**: `seal_A_prereg.txt` → `seal_A_final.txt` → `seal_B_prereg.txt` → `seal_final.txt`. Verify via `sha256sum -c round-05/stage-20/neon/seal_final.txt` from the repository root.
