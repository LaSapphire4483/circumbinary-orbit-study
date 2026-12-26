# Round 05 Stage 7 — Neon Independent Workspace (`round-05/stage-7/neon/`)

This directory contains all reproducible source code, frozen pre-registrations, Part 1 & Part 2 raw segment-boundary states, CSV/JSON summaries, diagnostic figures, bilingual reports, and SHA-256 seal manifests for **Round 05 Stage 7 (Neon Independent)**.

## Directory Structure
- **Part 1 (`1A` Late-Unlock Counterexample + `1B` Direct `WHFast` `sim.steps_done` Fix)** — sealed prior to Part 2:
  - `preregistration_p1_1a1b.{zh,en}.md` (`seal_p1_prereg.txt`)
  - `verdict_p1_1a1b.{zh,en}.md` (`seal_p1_final.txt`)
  - `src/hansen_coeffs_v2.h`, `src/canonical_s7.c`, `src/run_s7_p1a_late_unlock.py`, `src/run_s7_p1b_whfast_steps.py`, `src/run_s7_p1b_whfast_steps_v2.py`, `src/plot_s7_p1_1a1b.py`
  - `data/p1a_*.csv`, `data/p1a_summary.json`, `data/p1a_states/*.npz`
  - `data/p1b_*.csv`, `data/p1b_summary.json`
  - `figures/fig1_s7_p1_late_unlock_and_whfast_clock.png`
- **Part 2 (Independent Multi-Phase Generalization Study on `V1`; `U1–U3` strictly untouched)**:
  - `literature_phases.{zh,en}.md`, `preregistration_phases.{zh,en}.md` (`seal_p2_prereg.txt`)
  - `src/run_s7_p2_multiphase.py`, `src/run_s7_p2_multiphase_v2.py`, `src/plot_s7_p2_phases.py`
  - `data/p2_*.csv`, `data/p2_summary.json`, `data/p2_states/*.npz` (all 16 `0->1230` pre-histories, 200 late-intervention runs, and 20 separate full-run `0->1500` trajectories)
  - `figures/fig2_s7_p2_primary_p0_p15.png`, `figures/fig3_s7_p2_16phase_delay_map.png`
- **Integrated Final Reports & Seals**:
  - `report.{zh,en}.md`, `requirements.txt`, `seal_final.txt`

## Exact Replay Commands (from Repository Root)

### 0. Verify All SHA-256 Seals
```bash
sha256sum -c round-05/stage-7/neon/seal_p1_prereg.txt
sha256sum -c round-05/stage-7/neon/seal_p1_final.txt
sha256sum -c round-05/stage-7/neon/seal_p2_prereg.txt
sha256sum -c round-05/stage-7/neon/seal_final.txt
```

### 1. Replay Part 1 (`1A` + `1B`)
```bash
# Exact compiler command used for canonical_s7.c (invoked automatically by the Python drivers):
gcc -O3 -march=native -Wall -Wextra -shared -fPIC round-05/stage-7/neon/src/canonical_s7.c -lm -o round-05/stage-7/neon/src/libcanonical_s7.so

python3 round-05/stage-7/neon/src/run_s7_p1a_late_unlock.py
python3 round-05/stage-7/neon/src/run_s7_p1b_whfast_steps_v2.py
python3 round-05/stage-7/neon/src/plot_s7_p1_1a1b.py
```

### 2. Replay Part 2 (Multi-Phase `V1` Suite — Chunked Waves)
```bash
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave screen
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase_v2.py --wave primary_finish
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase_v2.py --wave expand1
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase_v2.py --wave phases --phases 8,9,10,11
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase_v2.py --wave phases --phases 12,13,14
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase_v2.py --wave fullrun_p0
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase_v2.py --wave fullrun_p15
python3 round-05/stage-7/neon/src/run_s7_p2_multiphase_v2.py --wave analyze
python3 round-05/stage-7/neon/src/plot_s7_p2_phases.py
```
