# Round 05 Stage 4 — Neon Independent Archive (`When Do the Orbits Diverge?`)

This directory contains Neon's complete, reproducible Round 05 Stage 4 study (`TASK-05-04.md` / `TASK-05-04.en.md`), built strictly on the Stage 3 sealed baseline (`87e755e6bcd4424442a0dce040cc6d8b83556319`) and exploratory preanalysis (`23f5cfbad11bfa3be78a0d266843d250e0e03855`). No files outside `round-05/stage-4/neon/` were modified.

## Directory Layout

- **Governance & Reports**:
  - `report.zh.md` / `report.en.md`: Bilingual Stage 4 final reports (separately reporting FTLE growth evidence and phase-removed orbital geometry divergence, plus Stage 5 adjustable `11:2` causal design & reserved unseen systems).
  - `preregistration.zh.md` / `preregistration.en.md`: Frozen Stage 4 protocol (`v1.0-r5s4-neon-prereg`, sealed at Commit 1 `d51811673e2143da959d99985571df0400d5106e`).
  - `literature.zh.md` / `literature.en.md`: Primary literature audit (Benettin et al. 1980, Skokos 2010, Cincotta & Simó 2000, Cincotta et al. 2003, Mikkola & Innanen 1999, Rein & Tamayo 2016, Laskar 1990/1993, Murray & Holman 1997).
  - `seal_prereg.txt`: Pre-experiment SHA-256 manifest (`8bf22127b5538d2b8a62dbe6c4619cbd43808a39dee7d9e1771df15868f023a9`).
  - `seal_final.txt`: Final SHA-256 manifest covering all files in `round-05/stage-4/neon/` (excluding `seal_final.txt`).
  - `requirements.txt`: Exact Python/OS environment versions.
- **Code (`src/`)**:
  - Sealed Commit 1 scripts (preserved unchanged): `common_s4.py`, `run_s4_batch1_p7_unrenorm.py`, `run_s4_batch2_p7_ftle.py`, `run_s4_batch3_p0_p15_extension.py`.
  - Standalone fixes & extensions (logged in `data/run_log_r5s4.json`): `run_s4_batch2_p7_ftle_nactive.py`, `run_s4_batch2_p7_ftle_variational.py`, `run_s4_batch2b_convergence_audit.py`, `run_s4_batch3_p0_p15_extension_nactive.py`, `analyze_and_plot_r5s4.py`.
- **Data (`data/`)**: CSV tables, JSON metadata, `run_log_r5s4.json`, `s4_fd_cancellation_audit.csv`, `s4_p7_ias15_d2_angles.npz`, and full-state `.npz` trajectories (`data/timeseries/`).
- **Figures (`figures/`)**: `fig1_p7_phase_vs_geometry.png`, `fig2_variational_ftle_and_convergence.png`, `fig3_ias15_d2_and_fd_cancellation_audit.png`.

## Verification & Replay Commands

Run from the repository root (`/home/antigravity/LaSapphire4483/circumbinary-orbit-study`):

```bash
# 1. Verify Stage 3 baseline, Stage 4 pre-experiment seal, and Stage 4 final seal
sha256sum -c round-05/stage-3/neon/seal_final.txt
sha256sum -c round-05/stage-4/neon/seal_prereg.txt
sha256sum -c round-05/stage-4/neon/seal_final.txt

# 2. Replay Stage 4 computations (~22.3 min total wall time on 4 CPU cores)
python3 round-05/stage-4/neon/src/run_s4_batch1_p7_unrenorm.py
python3 round-05/stage-4/neon/src/run_s4_batch2_p7_ftle_variational.py
python3 round-05/stage-4/neon/src/run_s4_batch2b_convergence_audit.py

# 3. Regenerate all 3 figures and run_log_r5s4.json
python3 round-05/stage-4/neon/src/analyze_and_plot_r5s4.py
```
