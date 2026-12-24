# Round 05 Stage 1 — Neon Independent Research Package

- **Preregistration**: `v1.0-r5-neon-prereg` (frozen commit `c137fef2f29f29d488b78839060aef3a16024b3e`, 24 Dec 2026 23:30 AWST)
- **Baseline**: Round 04 (`fd36966cad590ff7a6de966f60f75e9f10ab57e0`)
- **Independence**: Completed independently without inspecting the other researcher's Round 05 work; ready for mutual exchange after both predictions are frozen.

## Reproduction Commands (from repository root)

```bash
sha256sum -c round-05/neon/preregistration_sha256.txt
python3 round-05/neon/src/run_stageA_pilots.py --mode whfast
python3 round-05/neon/src/run_stageA_pilots.py --mode ias15
python3 round-05/neon/src/run_stageB_discriminating.py
python3 round-05/neon/src/analyze_and_plot_r5.py
# Note: Stage C (run_stageC_validation.py, sealed point V1 = 4.0 AU) was intentionally deferred
# under the preregistered 18-minute compute-cap stopping rule after Stage A+B (20.29 min).
```

## Key Deliverables

- Reports: [report.zh.md](report.zh.md) · [report.en.md](report.en.md)
- Frozen Pre-Experiment Package: [literature.zh.md](literature.zh.md) · [literature.en.md](literature.en.md) · [preregistration.zh.md](preregistration.zh.md) · [preregistration.en.md](preregistration.en.md) · [preregistration_sha256.txt](preregistration_sha256.txt)
- Data & Audit Tables: [r4_16phase_manifest.csv](data/r4_16phase_manifest.csv) · [stageA_pilot_convergence.csv](data/stageA_pilot_convergence.csv) · [stageB_2d_precession_surface.csv](data/stageB_2d_precession_surface.csv) · [stageB_discriminating_16phase.csv](data/stageB_discriminating_16phase.csv) · [stageB_discriminating_summary.csv](data/stageB_discriminating_summary.csv) · [run_log_r5_neon.json](data/run_log_r5_neon.json) · [summary_tables_r5_neon.txt](data/summary_tables_r5_neon.txt)
- Figures: [fig1](figures/fig1_i2_pilot_convergence_and_trajectories.png) · [fig2](figures/fig2_i2_2d_nonseparable_surface.png) · [fig3](figures/fig3_5model_discriminating_ablation.png)
