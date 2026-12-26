# Round 05 Stage 8 (Neon Independent) — Reproducibility & Archive Guide

This directory contains all independent research materials produced by **Neon** for **Round 05 Stage 8** (`TASK-05-08.md` / `TASK-05-08.en.md`, baseline commit `46dc5be`). Reserved unseen systems **`U1–U3` were strictly untouched**.

## Chronological Local Sealing Ledger

1. **Commit `a41d3ec`** (`2026-12-26 23:02:08 AWST`) — Part 1 preregistration (`preregistration_p1_1a1b.{zh,en}.md`), pole-cancelled `L = 2..20` Hansen table generator & header (`src/gen_hansen_s8.py`, `src/hansen_s8_L20.h`), 16D physical engine (`src/canonical_s8.c`), and Part 1 audit scripts (`src/run_s8_p1a_amplitude.py`, `src/run_s8_p1b_timing.py`), sealed in `seal_p1_prereg.txt` (7/7 OK).
2. **Commit `bc8dda9`** (`2026-12-26 23:08:57 AWST`) — Part 1 (1A + 1B) final verdicts (`verdict_p1_1a1b.{zh,en}.md`), `src/run_s8_p1a_amplitude_v2.py`, `src/plot_s8_p1_1a1b.py`, `data/p1a_*`, `data/p1b_*`, 31 raw `.npz` state archives in `data/p1b_states/`, and `figures/fig1_s8_p1_order_amplitude_and_timing.png`, sealed in `seal_p1_final.txt` (52/52 OK) **prior to Part 2**.
3. **Commit `ea63686`** (`2026-12-26 23:14:22 AWST`) — Part 2 literature synthesis (`literature_strength_competition.{zh,en}.md`), preregistration (`preregistration_p2_strength_competition.{zh,en}.md`), and main runner (`src/run_s8_p2_strength_competition.py`), sealed in `seal_p2_prereg.txt` (5/5 OK) **prior to Part 2 execution**.
4. **Final Local Commit** — Part 2 domain-exit-safe wrapper (`src/run_s8_p2_runner_v2.py`), alias-free resonant-angle diagnostic (`src/run_s8_p2_aliasfree_psi.py`), plotting script (`src/plot_s8_p2_strength_competition.py`), all `126` raw `.npz` state archives in `data/p2_states/`, machine-readable CSV/JSON tables (`data/p2_*`), visually verified Figures 2–3 (`figures/fig2_*.png`, `figures/fig3_*.png`), bilingual final reports (`report.{zh,en}.md`), `README.md`, `requirements.txt`, and `seal_final.txt`.

## Directory Layout

- `report.zh.md` / `report.en.md` — Synchronized bilingual final reports (Parts 1 & 2)
- `verdict_p1_1a1b.zh.md` / `verdict_p1_1a1b.en.md` — Pre-Part-2 sealed Part 1A/1B verdicts
- `preregistration_p1_1a1b.{zh,en}.md`, `preregistration_p2_strength_competition.{zh,en}.md`, `literature_strength_competition.{zh,en}.md`
- `src/` — Independent C/Python source code (no `.so` binaries or `__pycache__` committed)
- `data/` — Machine-readable CSV/JSON summaries and raw `.npz` state archives (`data/p1b_states/` = 31 files, `data/p2_states/` = 126 files)
- `figures/` — Visually verified `fig1`, `fig2`, `fig3` (220 dpi PNG)
- `seal_p1_prereg.txt`, `seal_p1_final.txt`, `seal_p2_prereg.txt`, `seal_final.txt` — SHA-256 verification manifests (repo-root relative paths)

## Exact Compilation & Replay Commands (Run from Repository Root)

```bash
# 1. Verify all SHA-256 seals
sha256sum -c round-05/stage-8/neon/seal_p1_prereg.txt
sha256sum -c round-05/stage-8/neon/seal_p1_final.txt
sha256sum -c round-05/stage-8/neon/seal_p2_prereg.txt
sha256sum -c round-05/stage-8/neon/seal_final.txt

# 2. (Optional) Regenerate L = 2..20 Chebyshev-Hansen header and compile C engine
python3 round-05/stage-8/neon/src/gen_hansen_s8.py
gcc -O3 -march=native -Wall -Wextra -shared -fPIC \
  round-05/stage-8/neon/src/canonical_s8.c -lm \
  -o round-05/stage-8/neon/src/libcanonical_s8.so

# 3. Replay Part 1 (1A Amplitude + 1B Matched-Order Timing + Figure 1)
python3 round-05/stage-8/neon/src/run_s8_p1a_amplitude_v2.py
python3 round-05/stage-8/neon/src/run_s8_p1b_timing.py
python3 round-05/stage-8/neon/src/plot_s8_p1_1a1b.py

# 4. Replay Part 2 (Strength Sweep, 1/16 Refinement, Competition, Dense & Alias-Free Diagnostics, Figures 2-3)
python3 round-05/stage-8/neon/src/run_s8_p2_runner_v2.py --wave strength
python3 round-05/stage-8/neon/src/run_s8_p2_runner_v2.py --wave refine
python3 round-05/stage-8/neon/src/run_s8_p2_runner_v2.py --wave comp10
python3 round-05/stage-8/neon/src/run_s8_p2_runner_v2.py --wave comp12
python3 round-05/stage-8/neon/src/run_s8_p2_runner_v2.py --wave dense
python3 round-05/stage-8/neon/src/run_s8_p2_runner_v2.py --wave analyze
python3 round-05/stage-8/neon/src/run_s8_p2_aliasfree_psi.py
python3 round-05/stage-8/neon/src/plot_s8_p2_strength_competition.py
```
