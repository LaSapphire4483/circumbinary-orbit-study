# Round 05 Stage 17 · Neon Independent Archive

[中文报告](report.zh.md) · [English Report](report.en.md) · [A 首判 (中文)](verdict_A.zh.md) · [Part A Verdict (EN)](verdict_A.en.md) · [Stage 16 Addendum (中文)](corrections/stage16_addendum.zh.md) · [Stage 16 Addendum (EN)](corrections/stage16_addendum.en.md)

## Directory Layout

- **Preregistrations & Seals**:
  - `preregistration_A.{zh,en}.md` & `seal_A_prereg.txt` — Part A preregistration & pre-run seal.
  - `verdict_A.{zh,en}.md` & `seal_A_final.txt` — Sealed Part A independent verification verdict (completed prior to Part B).
  - `preregistration_B.{zh,en}.md` & `seal_B_prereg.txt` — Part B preregistration & frozen code seal.
  - `seal_final.txt` — Complete SHA-256 manifest of `round-05/stage-17/neon/` (excluding itself).
- **Stage 16 Bilingual Errata (Stage 16 Seals Unmodified)**:
  - `corrections/stage16_addendum.{zh,en}.md`, `corrections/stage16_addendum.csv`
- **Source Code (`src/`)**:
  - `src/rk8_s17a.c`, `src/run_s17_a.py`, `src/plot_s17_a.py` — Part A verification, 32-run independent RK8 P5 rerun, and Figure 1.
  - `src/rk8_s17b.c`, `src/run_s17_b.py` — Part B RK8+Kahan engine (`check`, `b1_1720`, `b1_1800`, `b2_96k`, `b2_128k`, `analyze`).
  - `src/diag_s17_b2_svd.py`, `src/plot_s17_b.py` — Supplementary SVD/early-gate diagnostic and Figures 2 & 3.
- **Data (`data/`)**:
  - Part A: `a1_edges_d.csv`, `a1_window_table.csv`, `a1_canonical_angles.csv`, `a2_step_count_gaps.csv`, `a2_p4_audit.csv`, `a3_p5_all_edges.csv`, `a3_p5_summary_1520.csv`, `a3_rk8_states/*.npz` (8 files = 32 trajectories), `a4_audit.csv`, `a_verification_summary.json`.
  - Part B: `b_setup_checks.json`, `b_pilot_controls.csv`, `runlog_*.csv`, `b1_states/*.npz` (16 paths), `b2_states/*.npz` (128 paths), `b1_native_controls_verify.csv`, `b1_common_checks.csv`, `b1_events.csv`, `b1_dense_diagnostics.csv`, `b1_contrasts.csv`, `b1_factorial_2x2.csv`, `b1_edge_trajectories.csv`, `b2_response_1740.csv`, `b2_response_all_edges.csv`, `b2_axis_midpoints.csv`, `b2_window_rms_256.csv`, `b2_quality_gates.csv`, `b2_c128_over_n96_ratios.csv`, `b2_kepler_control_1740.csv`, `b2_kepler_control_edges.csv`, `b2_svd_diagnostic.csv`, `b2_early_gates_edges.csv`, `b_stage16_D_descriptive.csv`, `b_analysis_summary.json`.
- **Figures (`figures/`)**:
  - `fig1_s17_partA_audit.png`, `fig2_s17_partB1_exchange.png`, `fig3_s17_partB2_response.png`.
- **Environment**: `requirements.txt`.
