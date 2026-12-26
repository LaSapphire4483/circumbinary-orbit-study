# Round 05 Stage 6 (Neon Independent) — Reproducibility & Sealing Guide

All Stage 6 Neon research materials are self-contained inside `round-05/stage-6/neon/`. Reserved unseen test systems **`U1–U3` were NEVER run**.

## 1. Directory Inventory
- **Reports & Pre-Registrations (Bilingual)**
  - Final integrated reports: `report.zh.md`, `report.en.md`
  - Part 1 (Group 4 native `IAS15`): `preregistration_g4.{zh,en}.md`, `group4_verdict.{zh,en}.md`
  - Part 2 (`11:2` causality & `R1_v2`): `literature_11to2.{zh,en}.md`, `preregistration_11to2.{zh,en}.md`
- **Sealing Manifests (SHA-256)**
  - `seal_g4_prereg.txt` (sealed at commit `3976c7c`, pre-experiment)
  - `seal_g4_final.txt` (sealed at commit `404f21c`, Part 1 complete)
  - `seal_11to2_prereg.txt` (sealed at commit `cc90040`, Part 2 pre-experiment)
  - `seal_final.txt` (final complete Stage 6 seal; all prior manifests verified 100% intact)
- **Source Code (`src/`)**
  - Part 1: `run_s6_p1_group4_replication.py` (sealed baseline), `run_s6_p1_group4_chunked.py` (sub-450s chunked driver), `plot_s6_p1_group4.py`
  - Part 2 (sealed v1 originals, untouched): `gen_hansen_header.py`, `hansen_coeffs.h`, `canonical_11to2.c`, `run_s6_p2_r1_revisit.py`, `run_s6_p2_11to2_causal.py`, `run_s6_p2_p0_p15_extension.py`
  - Part 2 (production v2 companions & plotting): `gen_hansen_header_v2.py`, `hansen_coeffs_v2.h`, `canonical_11to2_v2.c`, `run_s6_p2_11to2_causal_v2.py`, `plot_s6_p2_11to2.py`
- **Data (`data/`) & Figures (`figures/`)**
  - Part 1 CSV/JSON: `s6_p1_*.csv`, `s6_p1_group4_summary.json`
  - Part 2 CSV/JSON: `s6_p2_r1_revisit_*`, `s6_p2_angles_*`, `s6_p2_prevalidation_v1_v4.json`, `s6_p2_v4_corotating_audit.csv`, `s6_p2_causal_*`
  - Publication Figures: `figures/fig1_group4_native_ias15_adjudication.png`, `figures/fig2_11to2_angles_and_prevalidation.png`, `figures/fig3_11to2_causal_interventions.png`

## 2. Exact Replay Commands (from Repository Root)

```bash
# Verify all SHA-256 seals
sha256sum -c round-05/stage-6/neon/seal_g4_prereg.txt
sha256sum -c round-05/stage-6/neon/seal_g4_final.txt
sha256sum -c round-05/stage-6/neon/seal_11to2_prereg.txt
sha256sum -c round-05/stage-6/neon/seal_final.txt

# Part 1: Group 4 native REBOUND/IAS15 replication & persistence
python3 -u round-05/stage-6/neon/src/run_s6_p1_group4_chunked.py --wave ias15_pairs
python3 -u round-05/stage-6/neon/src/run_s6_p1_group4_chunked.py --wave whfast_pairs
python3 -u round-05/stage-6/neon/src/run_s6_p1_group4_chunked.py --wave cont_g4_sens
python3 -u round-05/stage-6/neon/src/run_s6_p1_group4_chunked.py --wave cont_static
python3 -u round-05/stage-6/neon/src/run_s6_p1_group4_chunked.py --wave finalize
python3 round-05/stage-6/neon/src/plot_s6_p1_group4.py

# Part 2: Build C99 canonical reverse-mode AD library (strict IEEE-754)
python3 round-05/stage-6/neon/src/gen_hansen_header_v2.py
gcc -O3 -march=native -fno-math-errno -fno-trapping-math -Wall -Wextra -shared -fPIC \
  round-05/stage-6/neon/src/canonical_11to2_v2.c -lm \
  -o round-05/stage-6/neon/src/libcanonical11to2_v2.so

# Part 2A/2B/2C: R1_v2 revisit, alias-free angles, V1-V4 pre-validation, 48-run causal suite & plots
python3 -u round-05/stage-6/neon/src/run_s6_p2_r1_revisit.py
for w in angles prevalidate t12_core1 t12_core2 t12_ctrl1 t12_ctrl2 t13_a t13_b t13_c force_only finalize; do
  python3 -u round-05/stage-6/neon/src/run_s6_p2_11to2_causal_v2.py --wave "$w"
done
python3 round-05/stage-6/neon/src/plot_s6_p2_11to2.py
```
