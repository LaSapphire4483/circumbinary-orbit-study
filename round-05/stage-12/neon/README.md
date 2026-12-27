# Round 5 Stage 12 — Neon Independent Archive

- **Task brief**: `TASK-05-12.md` / `TASK-05-12.en.md` (baseline `ec7517b`, shared ephemeris `0001785`)
- **Scope**: V1 phase 9 (`p09`) only; `U1–U3` strictly closed; `round-05/stage-12/shared/` unmodified.

## Directory Layout

- **Reports & Verdicts (bilingual)**:
  - `report.zh.md`, `report.en.md` — Final comprehensive Stage 12 report (Parts A & B)
  - `verdict_A.zh.md`, `verdict_A.en.md` — Independently sealed Part A first verdict (prior to opening Part B)
  - `preregistration_A.{zh,en}.md`, `preregistration_B.{zh,en}.md` — Frozen pre-run registrations
  - `literature_B.{zh,en}.md` — Numerical-error & chaotic orbit-integration literature review
- **Source Code (`src/`)**:
  - `canonical_s12_a.c`, `run_s12_a.py`, `plot_s12_a.py` — Part A (A1 three-layer verification + A2 14-run shape suite)
  - `planet_ephem_s12b.c`, `run_s12_b.py`, `analyze_s12_b_full.py`, `plot_s12_b.py` — Part B (4-tier planet-only integration on shared ephemeris)
- **Data (`data/`)**:
  - Part A: `a_env_check.json`, `a1_*.csv`, `a2_*.csv`, `a1_replay_states/` (4 `.npz`), `a1_neon_states/` (8 `.npz`), `a2_neon_states/` (14 `.npz`)
  - Part B: `b_ephem_check.json`, `b_common_ep_double_events.csv`, `b_pairwise_comparisons.csv`, `b_segregated_ep_extended.csv`, `b_perturbation_ftle.csv`, `b_budget_stops.json`, `b_states/` (22 `.npz`), `b_segregated_states/` (11 `.npz`)
- **Figures (`figures/`)**:
  - `fig1_s12_partA_verification.png` — Part A1 (Codex replay & Neon RK8) & A2 (matched-shape verification)
  - `fig2_s12_partB_ephem_convergence.png` — Part B unanimous convergence, Kahan suppression & divergence milestones
  - `fig3_s12_partB_error_lyapunov.png` — Per-edge error growth, resonant-chaos burst FTLE & `ep_extended` convergence
- **Seals (all verified from repository root via `sha256sum -c`)**:
  - `seal_A_prereg.txt`, `seal_A_final.txt`, `seal_B_prereg.txt`, `seal_final.txt`
