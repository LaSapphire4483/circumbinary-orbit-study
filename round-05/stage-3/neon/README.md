# Round 05 Stage 3 — Neon Independent Dispute Verification Archive

This directory contains Neon's complete, reproducible Round 05 Stage 3 independent dispute verification (`TASK-05-03.md` / `TASK-05-03.en.md`) built on the exchanged Stage 2 baseline commit `1f7931ede54d0733a30119cff8d757476959a58a` (`origin/main` `99cfc36`). No historical files outside `round-05/stage-3/neon/` were modified.

## Directory Layout

- **Reports & Governance**:
  - `report.zh.md` / `report.en.md`: Bilingual Stage 3 final reports (leading with disagreements with Codex).
  - `errata_and_decisions.zh.md` / `errata_and_decisions.en.md`: Bilingual 10-item ruling table (`D-01`–`D-10`).
  - `preregistration.zh.md` / `preregistration.en.md`: Pre-experiment frozen plan (`v1.0-r5s3-neon-prereg`, sealed at Commit 1 `383d6763cd9b1d4f4265af347a3554383fac0b8e`).
  - `literature.zh.md` / `literature.en.md`: Bilingual literature audit.
  - `seal_prereg.txt`: Pre-experiment SHA-256 manifest (`69eddd430445fff6e79e15a3eee7dc7103242e52168735157e89d35def26e3e7`).
  - `seal_final.txt`: Final Stage 3 SHA-256 manifest covering all files in `round-05/stage-3/neon/` (excluding `seal_final.txt`).
  - `requirements.txt`: Exact Python/OS environment versions.
- **Code (`src/`)**:
  - `run_taskA_rescore.py`: Task A verbatim rescore (`S2-I2-1a/1b`, `S2-I2-2`) & Stage 2 Part 3B invariant audit.
  - `run_taskB_numerical.py`: Task B.1 offline subsampling, B.2 `2×2` factorial + non-intrusive `sim.copy()` test, B.3 `p=7` high-accuracy controls (`IAS15`, `WHFast dt/2`) & fixed-schedule shadow-orbit chaos test.
  - `run_taskC_spike.py`: Task C 64-run `M2` single-spike replacement sweep (`baseline`, `linear_e2`, `linear_ab`, `flat_e020`).
  - `run_taskD_11to2.py`: Task D.1 `4.3 AU p=0` low-`e` aliasing & nonsingular mean-angle check; Task D.2 `4.0 AU` high-cadence inner/outer-angle timing comparison.
  - `run_taskD3_matched_cj.py`: Standalone corrected Task D.3 exact fixed-`C_J` (`max|ΔC_J| ≤ 4.55×10⁻¹³`) 4-phase sweep using the physical circumbinary minus-root (preserving sealed `run_taskD_11to2.py` unchanged).
  - `analyze_and_plot_r5s3.py`: Rebuilds `figures/fig1–fig3` and `data/run_log_r5s3.json`.
- **Data (`data/`)**: All CSVs, JSON summaries, `run_log_r5s3.json`, and raw `.npz` trajectories (`data/timeseries/`).
- **Figures (`figures/`)**: `fig1_taskB_separation_and_chaos.png`, `fig2_taskC_spike_and_taskD1_aliasing.png`, `fig3_taskD2_timing_and_D3_matched_cj.png`.

## Verification & Replay Commands

Run all commands from the repository root (`/home/antigravity/LaSapphire4483/circumbinary-orbit-study`):

```bash
# 1. Verify pre-experiment and final SHA-256 seals
sha256sum -c round-05/stage-3/neon/seal_prereg.txt
sha256sum -c round-05/stage-3/neon/seal_final.txt

# 2. Replay all Stage 3 computations (~12.9 min total wall time)
python3 round-05/stage-3/neon/src/run_taskA_rescore.py
python3 round-05/stage-3/neon/src/run_taskB_numerical.py --part b1
python3 round-05/stage-3/neon/src/run_taskB_numerical.py --part b2
python3 round-05/stage-3/neon/src/run_taskB_numerical.py --part b3
python3 round-05/stage-3/neon/src/run_taskC_spike.py
python3 round-05/stage-3/neon/src/run_taskD_11to2.py --part d1
python3 round-05/stage-3/neon/src/run_taskD_11to2.py --part d2
python3 round-05/stage-3/neon/src/run_taskD3_matched_cj.py

# 3. Regenerate all 3 figures and run log
python3 round-05/stage-3/neon/src/analyze_and_plot_r5s3.py
```
