# Round 05 Stage 22 Part A Independent Preregistration (Neon)

- **Registration Timestamp (Perth Time)**: `2027-01-02T14:52:00+08:00`
- **Baseline Commits & Shared Inputs**:
  - Stage 21 archive & cross-review: `398a5616088257cd24c61b4a8dee7a1cf211c8df` (`bash round-05/stage-21/replay-review.sh --verify` passed, all 397 files verified)
  - Stage 22 shared inputs: `2864e14faf278c50d11c6f2d28173f113563beb1` (`round-05/stage-22/shared/MANIFEST.sha256` and `python3 prepare.py` passed)
- **Scope & Isolation**:
  - Strictly limited to `V1` Phase 9 (`p09`) on `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr).
  - `U1–U3` remain sealed; all prior stages (`stage-01`..`stage-21`) and `stage-22/shared/` are strictly read-only; all new Neon outputs live exclusively under `round-05/stage-22/neon/`.
  - Complete Part A verification, report corrections, and commit `seal_A_final.txt` strictly before registering or running Part B. Zero new-offset integrations in Part A.

---

## 1. Part A Verification & Correction Objectives

### A1. Independent Raw-Archive Rescoring (`archived_rescore`)
- **Sources**: Read directly from both Codex and Neon Stage 21 raw `.npz` arrays (and their verified reused Stage 20 / Stage 19 archives, never summary CSVs) across the reference starts (`j0_ref..j3_ref`) and all 12 nonzero phase offsets (`j1_mS±, j1_mL±, j1_w±, j3_mS±, j3_mL±, j3_w±`) at `96k, 128k` for retained (`r00`), half (`r16`), and full removal (`r32`).
- **Windows**: Separately report primary observations `1740` (single point) and `late` (`(1735, 1740]`, 1,280 points), alongside auxiliary `1730`, `full` (`(1720, 1740]`, 5,120 points), and all 21 individual segment boundaries (`1720..1740`).
- **Direction Comparison**: Tabulate `q, ρ, G, a₁, b₁, δ`, squared Kepler phase projections (`phaseA, phaseB`), two-grid spread (`grid_D_rel`), contrasts (`Δq, Δρ, ΔG`, `F − T`), and gate decisions for both transported `T = (t, α)` (direct column `D` checked against `Mv`) and fixed original `F = (u, β)` (reconstructed from `M v₀`, explicitly labeled as same-matrix reconstruction, not new integrations).
- **2% Crossing Audit**: Independently verify whether among the `33` eligible nonzero offset–arm combinations (`12 × 3 − 3` ineligible `j1_w−` arms), switching between `T` and `F` moves **`4/33`** at `1740` and **`5/33`** in `late` across the `ρ = 2%` classification line; list the complete crossing table and all excluded/unresolved cases.

### A2. Deep Verification of the `N96 · N`, `ΔM = −0.01°` (`j3_mS−`) Counterexample & Native Replay
- **Archived Rescore**:
  - Verify on both archives whether in `late` (and `1740`), from `r00` to `r32`, `T` rises from `~0.848%` to `~13.197%` while `F` drops from `~11.718%` to `~0.697%`, with `Δq` keeping the same sign (`+`) while both `Δρ` and `ΔG` reverse sign.
  - On each stored `M` (both teams, `96k/128k`, `r00/r16/r32`), separately swap the normal weight (`α → β`, `W = (t, β)`) and unit tangent (`t → u`, `J = (u, α)`): verify the `+29.03%` weight increase, the arm-independent shift `q(W) − q(T) = ½ ln[(1 − β²)/(1 − α²)] − ln(β/α) ≈ −0.254898`, and compare `W` (weight-only) vs `J` (tangent-only).
  - Derive the shift identity analytically and state its exact applicability conditions.
- **Native Replay (`native_replay`)**:
  - Compile unmodified Stage 21 `round-05/stage-21/neon/src/rk8_s21.c` into `/tmp/s22_neon_build/librk8_s21_orig.so`, replay `j3_mS−` from `1720` across all 6 runs (`r00, r16, r32 × 96k, 128k`), and compare every sample of `y_edges, M_edges, xi_edges, y_dense, M_dense, xi_dense` against Neon's archived Stage 21 `.npz` files (IEEE-754 `uint64` diff bits; expected `0`).
  - Strictly separate `archived_rescore`, `native_replay`, and Part B's `new_independent_columns`.

### A3. Report Corrections Package & Technical Audits
- **Read-only Originals**: Keep `round-05/stage-21/neon/report.{zh,en}.md` and `round-05/stage-21/neon/corrections/stage20.report.{zh,en}.md` intact; write revised editions, line-by-line diffs, regenerated tables, prose numeric checks, and rounding/link audits under `round-05/stage-22/neon/corrections/`.
- **Stage 20 Revision**: Fix swapped `N96 · C` (`37.956 → 39.416 → 64.651`) vs `N96 · N` (`37.956 → 39.414 → 64.650`) 1740 `a₁` values on line 23 (both zh/en), and tighten the inaccurate `≤ 0.0174` (en, true `0.01743891`) and `≤ 0.0178` (zh, true `0.01781546`) prose upper bounds.
- **Stage 21 Revision**:
  - Narrow `P-B2c`'s small-offset agreement to `Δq` / `C(q)` and document the `N96 · N, ΔM = −0.01°` reversal in `Δρ`, `ΔG`, and `2%` classification;
  - Separate all three `j1_w−` arms (`r00` guard-stopped vs `r16, r32` cross-grid failure), mark the 4 ineligible `ρ₁` comparisons as `unresolved / ineligible`, tabulate both teams' actual guard trigger times, failed step counts, last common complete boundary (`1726`), first `>10%` spread times, and `r16/r32` spreads, and remove any inference of physical escape or chaos;
  - Audit and tabulate: (1) the two absent `.pyc` cache entries in interim `seal_A_final.txt` vs intact `192/192` final seal; (2) cross-version last-bit differences (4 `r16` + 8 first-10-seg prefixes) AND same-version `rk8_s21.c` first-10-seg controls (8 runs, expected `0` diff bits); (3) endpoint high-word (`anchors.bin`) vs `ep_double(256/256)` differences and full phase-projection recomputation; (4) all 18 original preflight probes scored under both original absolute gates (`1/5/4` failures) and amended relative gates (`0` failures), preserving both decisions.

---

## 2. Frozen Scripts, Precision Gates, Resource Limits & Stopping Conditions

- **Frozen Scripts**:
  - `round-05/stage-22/neon/src/run_s22_a.py`
  - `round-05/stage-22/neon/src/fix_s21_s20_reports.py`
- **Gates**: `0` guard hits and `0` IEEE-754 diff bits on all 6 native replays and all 8 same-version prefix controls; `100%` of regenerated report table cells `last_digits ≤ 0.5`; `0` prose numeric errors; `0` broken relative links.
- **Strongest Counterexample / Stopping Rules**: If `j3_mS−` fails to exhibit simultaneous `Δρ, ΔG` reversal between `T` and `F` on either raw archive, or any native replay / same-version prefix control shows nonzero diff bits, halt and report the discrepancy in `verdict_A` without masking it.
- **Resource Budget**: Up to 4 worker processes (`OPENBLAS_NUM_THREADS=1`, `PYTHONDONTWRITEBYTECODE=1`), wall-clock cap 15 min, all `.so` builds strictly inside `/tmp/s22_neon_build/`.
