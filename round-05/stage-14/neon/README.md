# Round 05 Stage 14 — Neon Independent Archive

Sealed two-stage independent study for `TASK-05-14.md` / `TASK-05-14.en.md` (V1 Phase 9 `p09` only; `U1–U3` strictly isolated).

## Directory Layout

- **Part A (Sealed BEFORE Part B at `seal_A_final.txt`)**:
  - `preregistration_A.{zh,en}.md`, `seal_A_prereg.txt`: Preregistration & audit driver seal (`src/run_s14_a.py`).
  - `verdict_A.{zh,en}.md`, `seal_A_final.txt`: Independent verification of all 32 Stage 13 trajectories (A1–A3) and 8/8 bitwise isolated Codex `NP/NK` replays (A4).
  - `data/a_archive_checks.json`, `data/a_32_rescore.csv`, `data/a1_crossover_did.csv`, `data/a1_single_factor.csv`, `data/a2_closer_starts.csv`, `data/a3_compensation_limits.csv`, `data/a3_k_sets.json`, `data/a4_codex_replay.csv`, `data/a4_replay_log.txt`, `data/a4_replay_states/*.npz`.
  - `figures/fig1_s14_partA_audit.png` (`src/plot_s14_a.py`).
- **Part B (Compensated 2×2 `10:2 × 11:2` Factorial Experiment)**:
  - `preregistration_B.{zh,en}.md`, `seal_B_prereg.txt`: Preregistration & engine seal (`src/factorial_rk8_s14b.c`, `src/run_s14_b.py`).
  - `data/b_setup_checks.json`, `data/b_unit_tests.json`, `data/b_s12_agreement.csv`, `data/b_events.csv`, `data/b_factorial_interaction.csv`, `data/b_trajectories.csv`, `data/b_harmonics.csv`, `data/b_states/b14_*.npz` (8 compensated trajectories: 201 edges `1300..1500`, `200×64` interior samples, uniform guard/step telemetry).
  - `figures/fig2_s14_partB_factorial.png`, `figures/fig3_s14_partB_harmonics_grid.png` (`src/plot_s14_b.py`).
- **Final Synthesis & Checksums**:
  - `report.zh.md`, `report.en.md`, `requirements.txt`, `seal_final.txt` (verified from repository root).

## Reproducibility Commands (Run from Repository Root)

```bash
# 1. Verify all checksum seals
sha256sum -c round-05/stage-14/neon/seal_A_prereg.txt
sha256sum -c round-05/stage-14/neon/seal_A_final.txt
sha256sum -c round-05/stage-14/neon/seal_B_prereg.txt
sha256sum -c round-05/stage-14/neon/seal_final.txt

# 2. Ensure Stage 12 shared .cells cache exists at /tmp/s12_ephem_cache

# 3. Re-run Part A audit & figure
PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-14/neon/src/run_s14_a.py --mode all --cache /tmp/s12_ephem_cache
PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-14/neon/src/plot_s14_a.py

# 4. Re-run Part B unit tests, 8 compensated factorial paths, analysis & figures
PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-14/neon/src/run_s14_b.py --mode check --cache /tmp/s12_ephem_cache
PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-14/neon/src/run_s14_b.py --mode run_96k --workers 4 --cache /tmp/s12_ephem_cache
PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-14/neon/src/run_s14_b.py --mode run_128k --workers 4 --cache /tmp/s12_ephem_cache
PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-14/neon/src/run_s14_b.py --mode analyze --cache /tmp/s12_ephem_cache
PYTHONDONTWRITEBYTECODE=1 python3 round-05/stage-14/neon/src/plot_s14_b.py
```
