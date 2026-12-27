# Round 05 Stage 9 (Neon Independent) — Reproducibility & Archive Guide

Independent research archive for **Round 05 Stage 9** (`TASK-05-09.md` / `TASK-05-09.en.md`, baseline commit `280ad72`, pinned Stage 8 inputs `a254c6f`). Reserved unseen systems **`U1–U3` remain strictly untouched**.

## Chronological Local Sealing Ledger (AWST)

1. **Commit `89181ef`** (`2026-12-27 11:56:06 AWST`) — Part 1 preregistration (`preregistration_p1_last4.{zh,en}.md`) and replication script (`src/run_s9_p1_last4.py`), sealed in `seal_p1_prereg.txt` (3/3 OK).
2. **Commit `8072998`** (`2026-12-27 12:01:34 AWST`) — Part 1 results (`data/p1_*`, 33 raw `.npz` states in `data/p1_states/`), plotting script (`src/plot_s9_p1_last4.py`), visually verified `figures/fig1_s9_p1_last4_replication.png`, and independent bilingual verdicts (`verdict_p1_last4.{zh,en}.md`), sealed in `seal_p1_final.txt` (46/46 OK) **prior to Part 2**.
3. **Commit `c1ca2a9`** (`2026-12-27 12:07:54 AWST`) — Post-seal Part 1 comparison table (`data/p1_postseal_diff_vs_s8_crossreview.csv`) + Part 2 literature synthesis (`literature_timing_overlap.{zh,en}.md`), preregistration (`preregistration_p2_timing_overlap.{zh,en}.md`), `C^1`-ramp C engine (`src/canonical_s9.c`), and Part 2 runner (`src/run_s9_p2_timing_overlap.py`), sealed in `seal_p2_prereg.txt` (6/6 OK) **prior to Part 2 execution**.
4. **Final Local Commit** — All `64` Part 2 state archives + `10` dense overlap traces in `data/p2_states/`, machine-readable CSV/JSON summaries (`data/p2_*`), plotting script (`src/plot_s9_p2_timing_overlap.py`), visually verified Figures 2–3 (`figures/fig2_*.png`, `figures/fig3_*.png`), bilingual final reports (`report.{zh,en}.md`), `README.md`, `requirements.txt`, and `seal_final.txt`.

## Exact Verification, Compilation & Replay Commands (From Repository Root)

```bash
# 1. Verify all SHA-256 seals
sha256sum -c round-05/stage-9/neon/seal_p1_prereg.txt
sha256sum -c round-05/stage-9/neon/seal_p1_final.txt
sha256sum -c round-05/stage-9/neon/seal_p2_prereg.txt
sha256sum -c round-05/stage-9/neon/seal_final.txt

# 2. Compile Stage 8 & Stage 9 C engines (zero warnings)
gcc -O3 -march=native -Wall -Wextra -shared -fPIC \
  round-05/stage-8/neon/src/canonical_s8.c -lm \
  -o round-05/stage-8/neon/src/libcanonical_s8.so
gcc -O3 -march=native -Wall -Wextra -shared -fPIC \
  round-05/stage-9/neon/src/canonical_s9.c -lm \
  -o round-05/stage-9/neon/src/libcanonical_s9.so

# 3. Replay Part 1 (Final 4-Segment Replication + Figure 1)
python3 round-05/stage-9/neon/src/run_s9_p1_last4.py
python3 round-05/stage-9/neon/src/plot_s9_p1_last4.py

# 4. Replay Part 2 (Phase 9 Timing, Smooth Ramps, Detuned Shams, Corrected Overlap + Figures 2-3)
python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave core
python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave ramp_sham
python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave overlap
python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave analyze
python3 round-05/stage-9/neon/src/plot_s9_p2_timing_overlap.py
```
