# Round 05 Stage 11 — Neon Independent Study (`round-05/stage-11/neon/`)

Independent execution of `TASK-05-11.md` / `TASK-05-11.en.md` on `V1` Phase 9 (`p09`) only (`U1–U3` strictly closed and untouched).

## Reports & Seals (Verification Root: Repository Root)

- Final bilingual reports: [report.zh.md](report.zh.md) · [report.en.md](report.en.md)
- Part 1 (strictly blinded until Commit 2):
  - Preregistration (Commit 1 `7e28ea0`): [preregistration_p1.zh.md](preregistration_p1.zh.md) · [preregistration_p1.en.md](preregistration_p1.en.md) · [seal_p1_prereg.txt](seal_p1_prereg.txt)
  - Blinded first verdict (Commit 2 `79466aa`, untouched): [verdict_p1.zh.md](verdict_p1.zh.md) · [verdict_p1.en.md](verdict_p1.en.md) · [seal_p1_final.txt](seal_p1_final.txt)
  - Post-seal diff vs Stage 10 Codex & cross-review (opened strictly after Commit 2): [postseal_diff_p1_vs_s10.zh.md](postseal_diff_p1_vs_s10.zh.md) · [postseal_diff_p1_vs_s10.en.md](postseal_diff_p1_vs_s10.en.md)
- Part 2 (Independent Phase-Sensitivity Investigation):
  - Literature review & preregistration (Commit 3 `8a58c54`): [literature_s11_phase.zh.md](literature_s11_phase.zh.md) · [literature_s11_phase.en.md](literature_s11_phase.en.md) · [preregistration_p2.zh.md](preregistration_p2.zh.md) · [preregistration_p2.en.md](preregistration_p2.en.md) · [seal_p2_prereg.txt](seal_p2_prereg.txt)
  - Final manifest (Commit 4): [seal_final.txt](seal_final.txt)

## Reproducibility Commands

Run from repository root (`/home/antigravity/LaSapphire4483/circumbinary-orbit-study`):

```bash
# Part 1: Unit test, Stage 10 Sec 4.1 audit, 42 primary + 4 refinement runs, Figure 1
python3 round-05/stage-11/neon/src/run_s11_p1.py --mode unit
python3 round-05/stage-11/neon/src/audit_s10_sec41.py
python3 round-05/stage-11/neon/src/run_s11_p1.py --mode run --settings tol12,tol13,tol14 --workers 4
python3 round-05/stage-11/neon/src/run_s11_p1.py --mode run --settings rk8_64k,rk8_96k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p1.py --mode run --settings rk8_128k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p1.py --mode run --settings rk8_160k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p1.py --mode run --arms ramp050_m025,ramp010_m050 --settings tol145,rk8_192k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p1.py --mode summarize --settings tol12,tol13,tol14,tol145,rk8_64k,rk8_96k,rk8_128k,rk8_160k,rk8_192k
python3 round-05/stage-11/neon/src/plot_s11_p1.py

# Part 2: 13-point scan, 4 held-out samples, 3-level bisection + 160k check, 7 mechanistic controls, Figures 2 & 3
python3 round-05/stage-11/neon/src/run_s11_p2.py --mode scan --settings rk8_96k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p2.py --mode scan --settings rk8_128k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p2.py --mode holdout --settings rk8_96k,rk8_128k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p2.py --mode bisect --m_left 0.5025 --m_right 0.5030 --workers 4
python3 round-05/stage-11/neon/src/run_s11_p2.py --mode controls --settings rk8_96k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p2.py --mode controls --settings rk8_128k --workers 4
python3 round-05/stage-11/neon/src/run_s11_p2.py --mode summarize
python3 round-05/stage-11/neon/src/plot_s11_p2.py

# Verify all four SHA-256 manifests (from repository root)
sha256sum -c round-05/stage-11/neon/seal_p1_prereg.txt
sha256sum -c round-05/stage-11/neon/seal_p1_final.txt
sha256sum -c round-05/stage-11/neon/seal_p2_prereg.txt
sha256sum -c round-05/stage-11/neon/seal_final.txt
```
