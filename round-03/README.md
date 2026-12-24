# Round 03 Reproducibility Package / 第三轮可复现研究材料

- **主报告 / Research Reports**: [report.zh.md](report.zh.md) (中文完整版) · [report.en.md](report.en.md) (Complete English Edition)
- **前置文献与勘误 / Literature & Errata**: [literature.zh.md](literature.zh.md) · [literature.en.md](literature.en.md) · [errata.zh.md](errata.zh.md) · [errata.en.md](errata.en.md)
- **冻结预注册与盲审包 / Frozen Preregistration (`v1.0-prereg`) & Blind Review**: [preregistration.zh.md](preregistration.zh.md) · [preregistration.en.md](preregistration.en.md) · [preregistration_sha256.txt](preregistration_sha256.txt) · [blind_review.zh.md](blind_review.zh.md) · [blind_review.en.md](blind_review.en.md) · [preparation.md](preparation.md)
- **独立复核意见 / Reviewer Feedback**: [review.zh.md](review.zh.md) · [review.en.md](review.en.md) · [TASK-03.md](../TASK-03.md)

---

## Environment Setup / 运行环境

Tested on Ubuntu 24.04 (Linux x86_64) with Python `3.12.16` and `gcc` (optional C accelerator for `B1/B2` 256–512 phase ensembles; `evection_r3.py` automatically compiles `src/evection_kernel.c` if `gcc` is present and falls back cleanly to vectorized NumPy RK4 otherwise):

```bash
pip install -r round-03/requirements.txt
# Optional manual compile of C-RK4 accelerator (auto-compiled on import if omitted):
gcc -O3 -shared -fPIC round-03/src/evection_kernel.c -lm -o round-03/src/libevection_r3.so
```

---

## Exact Reproduction Order / 完整复现执行顺序

Run from the repository root (`circumbinary-orbit-study/`):

```bash
# 0. Verify frozen preregistration SHA-256 hashes (pre-experiment audit)
sha256sum -c round-03/preregistration_sha256.txt

# 1. Pre-production 7-gate validation suite + timing pilot (MUST pass 7/7)
python3 round-03/src/run_validation_r3.py

# 2. Direction B: B0 audit, B1 cross-mass scaling & blind holdout, B2 4-mode damping, B3 4-body multi-phase
python3 round-03/src/run_b_experiments.py --stage b0
python3 round-03/src/run_b_experiments.py --stage b1
python3 round-03/src/run_b_experiments.py --stage b2
python3 round-03/src/run_b_experiments.py --stage b3 --n-phases-main 16 --n-phases-eout 12

# 3. Direction A: A1 matched-precession A/B/C/D comparison, A2 combined-instability scan & perturber-off controls
python3 round-03/src/run_a_and_boundary.py --stage a1
python3 round-03/src/run_a_and_boundary.py --stage a2_scan
python3 round-03/src/run_a_and_boundary.py --stage a2_verify

# 4. Module M: 300 kyr inner-edge, 60/150 kyr MEGNO chaos map, dynamic Laplace i_crit shifts, continuous e_out & flips
python3 round-03/src/run_a_and_boundary.py --stage m1_inner
python3 round-03/src/run_a_and_boundary.py --stage m1_megno60
python3 round-03/src/run_a_and_boundary.py --stage m1_megno150
python3 round-03/src/run_a_and_boundary.py --stage m2_part1
python3 round-03/src/run_a_and_boundary.py --stage m2_part2
python3 round-03/src/run_a_and_boundary.py --stage m3

# 5. Master number verification & publication figures (Figures 1-6)
python3 round-03/src/verify_all_numbers_r3.py
python3 round-03/src/analyze_and_plot_r3.py
```

---

## Directory Manifest / 文件清单

- `round-03/src/`
  - `evection_r3.py` — Exact `15/4` averaged evection ODE (plus legacy `15/8` audit mode), switched 4-mode gas-disk damping, exact damped equilibrium solver, unified 5-outcome libration classifier (`120°/150°/160°/170°`), Wilson 95% CI, C-RK4 auto-loader.
  - `evection_kernel.c` — C99 RK4 ensemble kernel (`1.73e-6` max error vs `DOP853`).
  - `model_r3.py` — REBOUND `5.2.5` full N-body engines (`WHFast` homothetic shrinkage + split-step eccentricity damping, `MERCURIUS` + `WHFast` Direction A four-system engine, `WHFast safe_mode=1` MEGNO engine, adaptive-timestep dynamic Laplace 4-body runner).
  - `run_validation_r3.py` — 7-gate pre-production validation suite & timing pilot.
  - `run_b_experiments.py` — Direction B driver (`B0`, `B1`, `B2`, `B3`) with resume/checkpoint support.
  - `run_a_and_boundary.py` — Direction A (`A1`, `A2`) and Module M (`M1`, `M2`, `M3`) driver with incremental CSV checkpointing.
  - `verify_all_numbers_r3.py` — Automated audit script generating `data/summary_tables_r3.txt`.
  - `analyze_and_plot_r3.py` — Generates all 6 multi-panel publication figures in `figures/`.
- `round-03/data/`
  - `validation_r3_results.csv`, `timing_pilot_r3.csv`, `summary_tables_r3.txt`
  - `b0_nonmonotonic_audit.csv`, `b0_transition_fine.csv`
  - `b1_cross_mass_scaling.csv`, `b1_holdout_eval.csv`, `b1_fixed_e002_scan.csv`, `b1_regular_grid_check.csv`
  - `b2_damping_mechanisms.csv`
  - `b3_4body_statistics.csv`, `b3_4body_summary.csv`
  - `a1_precession_calibration.csv`, `a1_four_system_matched.csv`
  - `a2_combined_instability_scan.csv`, `a2_raw_jobs.csv`, `a2_candidates_verified.csv`
  - `m1_inner_edge_300kyr.csv`, `m1_megno_window_map.csv`
  - `m2_laplace_icrit_shifts.csv`
  - `m3_continuous_eout.csv`
  - `timeseries/` — Key N-body time series (`A1`, `A2` perturber-off controls, `M1` 300 kyr inner-edge runs).
- `round-03/figures/`
  - `fig1_r3_b0_audit_and_erratum.png`
  - `fig2_r3_b1_cross_mass_holdout.png`
  - `fig3_r3_b2_damping_saddle_node.png`
  - `fig4_r3_b3_4body_and_eout.png`
  - `fig5_r3_dirA_matched_combined.png`
  - `fig6_r3_moduleM_megno_laplace_eout.png`
