# Round 05 Stage 14 Part A Preregistration (Neon Independent Audit)

- **Stage & Baseline**: Round 05 Stage 14 — Part A (independent audit of Stage 13 archive `4fc7101bf377836184c3b3da185cdf1a8e3dc7d3`; current baseline `1c0b834`).
- **Scope & Isolation**: Strictly limited to the 32 sealed Stage 13 continuations of V1 Phase 9 (`p09`), `L=20` `10:2`-removed arm. **`U1–U3` remain strictly closed.** Complete and locally seal Part A (`seal_A_final.txt`) BEFORE starting Part B's four compensated `10:2 × 11:2` integrations.

---

## 1. Registered Prior Knowledge (Before Independent Audit)

From the published [TASK-05-14.en.md](../../../TASK-05-14.en.md) and [Stage 13 Cross-Review](../../stage-13/cross-review/review.en.md):
1. Ordinary 2×2 crossover (`CP/NP × Codex/Neon`): `128k` first crossings `(1424, 1423)` and `(1423, 1423)`; `96k` first crossings `(1423, 1426)` and `(1423, 1423)`, all negative; `(Neon − Codex)` then `(NP − CP)` difference-in-differences reported as `+1` and `-3` boundaries and `+104.08°` and `-135.56°` at edge `1423`.
2. Closer-starts counterexample: Fixed Neon `96k` ordinary continuation, `CP_96000` vs `NP_96000` edge-`1301` gap `~3.603e-12 AU` (position) and `~1.644e-10 AU/yr` (momentum), yielding `1426` vs `1423` (3-boundary discrepancy).
3. Limits of compensation: Original `6` K-to-K, all `8` K-to-K, and all `16` K-ending continuations reported with `1423` spreads near `0.14°`, `0.40°`, and `4.88°`, minimum negative-crossing overshoot near `24.42°`, and `128k NK` edge-`1500` unwrapped difference near `828.49°` between the two compensated solvers.

---

## 2. Preregistered Hypotheses, Justified Tolerances & Pass Criteria

| Audit Item | Preregistered Hypothesis & Pass Criterion | Tolerance & Justification |
|---|---|---|
| **Manifests & Ephemeris** | Stage 13 Codex/Neon/Cross-review, Stage 12/13 shared manifests, and all `200` `.cells` pass `sha256sum -c` | Exact `SHA-256` match (`0` tolerance) ensuring uncorrupted pinned inputs. |
| **32-Path Independent Rescore (A1–A3)** | Neon's independent reader/scorer reproduces all 32 raw trajectories (16 Codex + 16 Neon) across all 4 clocks (`raw`, `med3`, `persist3`, `phys_raw`), returns, recrossings, guards, cutoffs (`1500/1499/1498/1500`), 2×2 DiD metrics, closer-starts gap, and 6/8/16 K-set summaries | Exact (`0`) tolerance on integer boundary indices, signs, and counts; `<= 1e-9°` tolerance against cross-review angles (accounting for `1–2 ULP` transcendental rounding differences across independent readers). |
| **Isolated Codex NP/NK Replay (A4)** | In an isolated copy of `round-05/stage-13/codex` with empty `data/` and `EP12`, `CACHE12`, `SRC12` set, run `integrate.preflight()` then `integrate.job((n, 1, deadline))` for `n ∈ {96000, 128000}` (replaying all 8 `NP/NK × P/K` paths) | Primary test: **exact bitwise equality (`0.0` max diff)** on `state` (`200×4`), `dense` (`199×64×4`), and `records` (`199×3`) given x86_64 + `-ffp-contract=off -fno-fast-math`. Any non-zero difference has its first mismatch location and magnitude logged verbatim without suppression. |

---

## 3. Evidence Tiers, Budget, Guards & Stopping Rules

- **Three Strict Evidence Tiers**: (1) Independent raw-archive rescoring (`archive_rescore`); (2) Original Codex code isolated replay (`codex_isolated_replay`); (3) Independent-algorithm comparison (Neon explicit RK8 vs Codex `DOP853`).
- **Compute Budget & Guards**: `check + rescore` `< 25 s`; `replay` (2 parallel jobs: `96k` and `128k`, `team=1`) `~230–300 s` with `deadline = monotonic + 520 s` (well below `600 s` per-command cap). Any failed or timed-out replay is retained with full logs.
- **Stopping Rule**: Stop Part A immediately after completing all 32 rescores, A1–A3 checks, all 8 A4 replays, and figure verification, then seal `seal_A_final.txt` locally.
