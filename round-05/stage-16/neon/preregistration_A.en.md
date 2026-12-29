# Round 05 Stage 16 Part A Preregistration (Neon Independent Verification)

- **Phase & Scope**: Round 05 Stage 16 Part A (independent verification of the five-hour shallow return, 243-day last-crossing cadence dispute, full `P-B1b` audit, and Stage 15 `Y`/`D` separation & phrasing corrections)
- **Independent Investigator**: Neon (writes strictly restricted to `round-05/stage-16/neon/`; all archived stages and shared directories read-only; V1 Phase 9 only; `U1–U3` strictly isolated)
- **Pinned Inputs**:
  - Task specification: [`TASK-05-16.en.md`](../../../TASK-05-16.en.md) (commit `ccce8ca`)
  - Stage 15 archive & cross-review: [`round-05/stage-15/`](../../stage-15/README.md) (commit `111a2c2`)
  - Shared ephemerides: [`stage-12/shared/`](../../stage-12/shared/README.md) (`0001785`) and [`stage-15/shared/`](../../stage-15/shared/README.md) (`a355493`)

---

## 1. Known Cross-Review Targets (Treated Strictly as Values to Audit)

The numerical values below come from the archived Stage 15 cross-review ([`review.en.md`](../../stage-15/cross-review/review.en.md), [`B1-preregistered.csv`](../../stage-15/cross-review/B1-preregistered.csv), [`post-late.csv`](../../stage-15/cross-review/post-late.csv), [`B-separation.csv`](../../stage-15/cross-review/B-separation.csv)) and are treated strictly as targets to independently test:

1. **A1 (Archival Rescoring of 8 B1 Trajectories)**: `F [1382,1386]` and `X [1421,1425]` (`C, N × 96k, 128k`) bitwise exact against Stage 14 edges & `64`/seg samples; canonical `X` return near `1423.046875` spanning roughly `1.59–2.12 days` (depth `~1.66°–1.94°`); `1 P₀` (`339` pts) and `5 P₀` (`1,697` pts) boxcar means giving `0` returns on `X` (both clocks) and `2` on `F` (`5 P₀`); separation of raw endpoint drift from `5 P₀` last-segment OLS slope (`~ -2.31`, `-2.50°/yr`).
2. **A2 (`P-B1b` Audit)**: Over `8k, 16k, 32k`, count range `≤ 1`, first/last range `≤ H/8000 ≈ 0.7075 days`, cross-grid peak `< 0.5°`. Targets: Neon `X 128k` canonical counts `100/101/102` (span `2`), velocity counts `111/114/115` (span `4`), velocity last exits `1423.058000 / 1423.101000 / 1423.10096875` (3-rate range `≈ 243.39 days`, `8k`-vs-`32k` endpoint difference `≈ 243.21 days`); canonical first/last ranges (`~0.18 / 0.35 days` on `X`, `0.35 / 0.53 days` on `F`) exceeding Neon Stage 15's `< 0.1 days` summary; cross-grid peaks (`N X: 0.656° / 0.591°`; retrospective Codex counterexamples `C F 128k: 89/90/91`, `C X: 3.103° / 2.786°`).
3. **A3 (Every-Step Replays & Five-Hour Visit)**: Restart `F 1383`, `X 1422`, `X 1423` (12 segment-runs total: Neon RK8 primary; Codex sealed Stage 15 `stage.c` labeled separately), verifying bitwise match at all `32k` common points. Audit `post-late.csv` independently: Neon `128k X` velocity `5` consecutive inside step endpoints (`1423.1009140625 .. 1423.1009453125`, adjacent outside `.10090625` & `.100953125`), max depth `≈ 0.02558°`, bracket `≈ 4.25–6.37 hours` (assuming no missed sub-step recrossing), confirming the other 3 velocity paths and all 4 canonical paths stay outside; sweep all sampling origin offsets at `32k/16k/8k/2k`.
4. **A4 (Stage 15 `Y`/`D` Separation & Attribution Limits)**: Audit boundary vs `256`/seg peaks separately, verify `Y 96k` cross-code difference `≈ 91.86°` at `1899.51953125` (Codex `-53.36°` vs Neon `+38.50°`), verify `Y` velocity peaks exceeding `60°` (up to `61.33°`), and evaluate whether `D`'s `1.93°` (Neon) vs `34.22°` (Codex) can isolate the role of `10:2`.

---

## 2. Evidence Layers, Tolerances & Failure Criteria

- **Three Strictly Separated Evidence Layers**:
  1. **Archival Rescoring**: Read archived Stage 15 raw `.npz` states directly and score via independent C observer [`src/rk8_s16a.c`](src/rk8_s16a.c) (A1, A2, A4).
  2. **Original-Code Every-Step Replays**: Replay Neon's 6 segment-runs with Neon's original RK8+Kahan; separately replay Codex's 6 segment-runs using Codex's unmodified sealed Stage 15 `stage.c`, explicitly labeled `codex_sealed_stage15_replay` (A3).
  3. **Independent Every-Step Scoring & Offset Sweep**: Score all 12 every-step trajectories with our independent C observer, audit all 200 rows of `post-late.csv`, and sweep all sampling origin offsets.
- **Tolerances & Rationale**:
  - Bitwise exact (`max_diff == 0.0`) against Stage 14 `64`/seg & edges and against Stage 15 `32k` common points on every-step replays — precludes any floating-point drift.
  - Shared-edge winding error `< 1×10⁻⁹°` — rules out any `360°` unwrapping mismatch.
  - Floating-point comparison tolerance vs cross-review CSVs (`B1-preregistered.csv`, `post-late.csv`, `B-separation.csv`): `< 1×10⁻⁸°` (binary64 trig rounding ceiling); any larger difference or flag disagreement is preserved verbatim and investigated.
- **Failure Criteria**: Any non-zero bitwise replay diff, winding error `≥ 1×10⁻⁹°`, unexpected guard hit, or non-finite state.

---

## 3. Resource Budget & Stopping Rules

- **Budget**: `< 60 s` CPU wall time and `< 1 GB` RAM for complete A1–A4 execution in [`src/run_s16_a.py`](src/run_s16_a.py).
- **Stopping Rules**: Immediate abort with failure log if any bitwise assertion fails or wall time exceeds `300 s`; upon clean pass, produce bilingual verdict, `corrections/` package, Part A figure, and local `seal_A_final.txt` before registering Part B.
