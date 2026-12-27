# Round 05 Stage 10 — Neon Independent Study (`round-05/stage-10/neon/`)

Independent execution of `TASK-05-10.md` / `TASK-05-10.en.md` on `V1` Phase 9 (`p09`) only (`U1–U3` strictly sealed and untouched).

## Reports & Seals

- Final bilingual reports: [report.zh.md](report.zh.md) · [report.en.md](report.en.md)
- Part 1 (strictly blinded until Commit 2):
  - Preregistration (Commit 1 `fdfda64`): [preregistration_p1_1360.zh.md](preregistration_p1_1360.zh.md) · [preregistration_p1_1360.en.md](preregistration_p1_1360.en.md) · [seal_p1_prereg.txt](seal_p1_prereg.txt)
  - Blinded verdict (Commit 2 `c0af710`, untouched): [verdict_p1_1360.zh.md](verdict_p1_1360.zh.md) · [verdict_p1_1360.en.md](verdict_p1_1360.en.md) · [seal_p1_final.txt](seal_p1_final.txt)
  - Post-seal diff vs Stage 9 cross-review (opened strictly after Commit 2): [postseal_diff_p1_vs_s9.zh.md](postseal_diff_p1_vs_s9.zh.md) · [postseal_diff_p1_vs_s9.en.md](postseal_diff_p1_vs_s9.en.md)
- Part 2 (Edge 1300 Midpoint $m$ vs Duration $w$ Decomposition):
  - Literature review & preregistration (Commit 3 `33e080f`): [literature_1300_timing.zh.md](literature_1300_timing.zh.md) · [literature_1300_timing.en.md](literature_1300_timing.en.md) · [preregistration_p2_1300.zh.md](preregistration_p2_1300.zh.md) · [preregistration_p2_1300.en.md](preregistration_p2_1300.en.md) · [seal_p2_prereg.txt](seal_p2_prereg.txt)
  - Final manifest (Commit 4): [seal_final.txt](seal_final.txt)

## Reproducibility Commands

Run from repository root (`/home/antigravity/LaSapphire4483/circumbinary-orbit-study`):

```bash
# Part 1: Edge-1360 single-pass dense counterexample verification & Figure 1
python3 round-05/stage-10/neon/src/run_s10_p1_1360.py
python3 round-05/stage-10/neon/src/plot_s10_p1_1360.py

# Part 2: Unit tests, 10-arm x 3-setting primary matrix, dense switch window, conditional probes, Figures 2 & 3
python3 round-05/stage-10/neon/src/run_s10_p2_unit_check.py
python3 round-05/stage-10/neon/src/run_s10_p2_1300.py --mode main --settings tol12,tol13 --workers 4
python3 round-05/stage-10/neon/src/run_s10_p2_1300.py --mode main --settings rk8_64k --workers 4
python3 round-05/stage-10/neon/src/analyze_s10_p2_1300.py --mode summarize --settings tol12,tol13,rk8_64k
python3 round-05/stage-10/neon/src/analyze_s10_p2_1300.py --mode switch
python3 round-05/stage-10/neon/src/analyze_s10_p2_1300.py --mode probe --settings tol13,rk8_64k --workers 4
python3 round-05/stage-10/neon/src/fix_p2_tables.py
python3 round-05/stage-10/neon/src/plot_s10_p2_1300.py

# Verify all SHA-256 manifests
sha256sum -c round-05/stage-10/neon/seal_p1_prereg.txt
sha256sum -c round-05/stage-10/neon/seal_p1_final.txt
sha256sum -c round-05/stage-10/neon/seal_p2_prereg.txt
sha256sum -c round-05/stage-10/neon/seal_final.txt
```

## Directory Layout

- `src/`: `canonical_s10.c`, `run_s10_p1_1360.py`, `plot_s10_p1_1360.py`, `run_s10_p2_1300.py`, `run_s10_p2_unit_check.py`, `analyze_s10_p2_1300.py`, `fix_p2_tables.py`, `plot_s10_p2_1300.py`
- `data/`: CSV event/overlap/cadence/decomposition/switch/probe tables, unit-check JSONs, raw `.npz` states (`p1_states/`, `p2_states/`)
- `figures/`: `fig1_s10_p1_1360_counterexample.png`, `fig2_s10_p2_1300_decomposition.png`, `fig3_s10_p2_switch_diagnostics.png`
