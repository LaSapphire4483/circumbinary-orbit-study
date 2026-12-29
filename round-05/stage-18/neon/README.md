# Round 05 Stage 18 — Neon Independent Archive

Strict scope: `V1` Phase 9 (`p09`), arm `Y` (`dw10 = 0, dw11 = -1`), window `1720–1740` (Part A3 audits Stage 17 `1720–1900` baselines). `U1–U3` strictly isolated.

## Key Documents
- **Final Reports**: [report.zh.md](report.zh.md) | [report.en.md](report.en.md)
- **Part A Preregistration & Sealed Verdict**: [preregistration_A.zh.md](preregistration_A.zh.md) | [preregistration_A.en.md](preregistration_A.en.md) | [verdict_A.zh.md](verdict_A.zh.md) | [verdict_A.en.md](verdict_A.en.md)
- **Stage 17 `persist3` Errata & Clarifications**: [corrections/stage17_errata.zh.md](corrections/stage17_errata.zh.md) | [corrections/stage17_errata.en.md](corrections/stage17_errata.en.md)
- **Part B Preregistration**: [preregistration_B.zh.md](preregistration_B.zh.md) | [preregistration_B.en.md](preregistration_B.en.md)

## Directory Layout
- `src/` — Independent C RK8 kernel (`rk8_s18.c`), `persist3` correction & synthetic test module (`fix_s17_persist3.py`), Part A driver (`run_s18_a.py`), Part B driver & analyzer (`run_s18_b.py`), figure generator (`plot_s18.py`).
- `corrections/` — Corrected 64-row Stage 17 event table (`b1_events_corrected.csv`), 16-row `persist3` diff (`persist3_16rows_diff.csv`), 48-row other-clock zero-diff audit (`other_3clocks_audit.csv`), `5/5` synthetic tests (`persist3_synthetic_tests.csv`), bilingual errata notes.
- `data/` — Part A verification CSVs (`a1_*`, `a2_*`), Part B analysis CSVs & JSON (`b_*`), and `data/states/` containing all `264` archived `.npz` trajectories (`40` explicitly reused from Part A + `224` newly integrated in Part B).
- `figures/` — `fig1_s18_partA_direct.png`, `fig2_s18_partB_q1_q2.png`, `fig3_s18_partB_q3_kepler_M.png`.
- `seal_A_prereg.txt`, `seal_A_final.txt`, `seal_B_prereg.txt`, `seal_final.txt` — Complete cryptographic SHA-256 seal chain (verify from repository root with `sha256sum -c`).
