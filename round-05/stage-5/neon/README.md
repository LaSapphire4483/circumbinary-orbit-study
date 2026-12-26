# Round 05 Stage 5 — Neon Independent Verification & Governance Archive

- **Shared Baseline**: `0302fcb97f15dfad965246e7454f45154f9d6356`
- **Commit 1 (Pre-Experiment Seal)**: `953de4c734385b7aeb12cf2ed51183a9ee51666f` ([seal_prereg.txt](seal_prereg.txt))
- **Scope Boundary**: All Stage 5 Neon deliverables reside strictly under `round-05/stage-5/neon/`. No files outside this directory were modified, and reserved unseen systems `U1–U3` remain strictly untouched.

## Directory Layout

- **Governance & Reports (Bilingual)**
  - [dispute_table.zh.md](dispute_table.zh.md) / [dispute_table.en.md](dispute_table.en.md) — Independent adjudication of Stage 4 disputes (`S5-D01`–`S5-D11`) & 4 separate physical verdicts.
  - [literature.zh.md](literature.zh.md) / [literature.en.md](literature.en.md) — Targeted literature audit (queries, access scope, and contrary evidence).
  - [preregistration.zh.md](preregistration.zh.md) / [preregistration.en.md](preregistration.en.md) — Frozen Stage 5 revised protocol (`v1.0-r5s5-neon-prereg`, sealed before new numerical runs).
  - [report.zh.md](report.zh.md) / [report.en.md](report.en.md) — Complete Stage 5 final report (dual Stage 4 / Stage 5 scoring, 3-regime ANOVA, missed-kick & dual-frame geometry audit, and Hansen `[11:2](2)` causal control design).
- **Source Code (`src/`)**
  - [src/run_s5_part1_audit_s4.py](src/run_s5_part1_audit_s4.py) — Independent Stage 4 raw-archive recomputation (`seal_prereg.txt`).
  - [src/common_s5.py](src/common_s5.py) — Analytic complex-step Kepler tangent propagator, kick-consistent dual-frame burst diagnostic, exact shared-boundary variational runner, and cancellation-free static FD check (`seal_prereg.txt`).
  - [src/run_s5_part2_p7_verification.py](src/run_s5_part2_p7_verification.py) — Monolithic Phase 7 verification script (`seal_prereg.txt`).
  - [src/run_s5_part2_chunked.py](src/run_s5_part2_chunked.py) — Thin chunked wave wrapper importing the exact unmodified functions from `common_s5.py` and `run_s5_part2_p7_verification.py` to stay under the VM's 600-s single-command timeout.
  - [src/run_s5_part3_p0_p15_ias15.py](src/run_s5_part3_p0_p15_ias15.py) — Gate-triggered Phases 0 & 15 `IAS15` extension (`seal_prereg.txt`; honestly halted on `R1` gate & budget stop line).
  - [src/analyze_and_plot_r5s5.py](src/analyze_and_plot_r5s5.py) — Generates [data/run_log_r5s5.json](data/run_log_r5s5.json) and all 3 publication figures.
- **Data (`data/` & `data/timeseries/`)**
  - Part 1 audit: `s5_part1_audit_summary.json`, `s5_part1_var_recomputed.csv`, `s5_part1_b1_b2_audit.csv`, `s5_part1_matched_slopes.csv`.
  - Part 2 verification: `s5_part2_p7_crossed_var.csv`, `s5_part2_static_fd_safe.csv`, `s5_part2_p7_dualframe_summary.csv`, `s5_part2_p7_dualframe_bursts.csv`, `s5_part2_missed_kick_audit.csv`, `s5_part2_meta.json`, plus compressed `.npz` / burst-meta archives in `data/timeseries/`.
  - Part 3 gate log & master summary: `s5_part3_meta.json`, `run_log_r5s5.json`.
- **Figures (`figures/`)**
  - [figures/fig1_p7_crossed_variance_and_controls.png](figures/fig1_p7_crossed_variance_and_controls.png)
  - [figures/fig2_missed_kick_and_dualframe_geometry.png](figures/fig2_missed_kick_and_dualframe_geometry.png)
  - [figures/fig3_p7_cumulative_stretch_and_kepler_audit.png](figures/fig3_p7_cumulative_stretch_and_kepler_audit.png)

## Verification & Replay Commands

From repository root (`/home/antigravity/LaSapphire4483/circumbinary-orbit-study`):

```bash
# 1. Verify pre-experiment seal (Commit 1) and final seal (Commit 2)
sha256sum -c round-05/stage-5/neon/seal_prereg.txt
sha256sum -c round-05/stage-5/neon/seal_final.txt

# 2. Replay Stage 4 raw-archive audit (Part 1, < 5 s)
python3 round-05/stage-5/neon/src/run_s5_part1_audit_s4.py

# 3. Replay Phase 7 verification (Part 2; monolithic on unbounded shells, or chunked waves under 10-min limit)
python3 -u round-05/stage-5/neon/src/run_s5_part2_p7_verification.py

# 4. Evaluate Part 3 gate & regenerate figures + master run log
python3 -u round-05/stage-5/neon/src/run_s5_part3_p0_p15_ias15.py
python3 -u round-05/stage-5/neon/src/analyze_and_plot_r5s5.py
```
