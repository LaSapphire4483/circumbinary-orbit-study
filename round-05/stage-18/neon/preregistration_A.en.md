# Round 05 Stage 18 · Part A Preregistration (Neon Independent Verification & Stage 17 Endpoint Corrections)

[中文](preregistration_A.zh.md) · [Task Specification](../../../TASK-05-18.en.md) · [Stage 17 Cross-Review](../../stage-17/cross-review/review.en.md) · [Shared Inputs](../shared/README.md)

- **Registration Time (Perth)**: `2026-12-30 00:17 AWST` (UTC+8)
- **Pinned References**: Task commit `5844abe`; Stage 17 archive `2f481cc22f20d3e4d8ebdc5b101f8b54afa7fd24`; Neon Stage 17 final `df00b5f33558abde17ced0066f5f742801c16350`; Stage 18 common inputs `03c5ec7dd45c99016064a73cfc2daa178d007b94` (`states.bin` SHA-256 `eb697814d922a8c93183a436b563d54e29210c1c59b687c7c0fbe3aafd21eef1`, 132 states, 64 pairs, 264 paths, 591,360,000 steps); `stage-12/shared` (`0001785`) and `stage-15/shared` (`a355493`, `anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`).
- **Scope & Code Freeze**: Strictly `V1` Phase 9 (`p09`), arm `Y` (`dw10 = 0, dw11 = -1`); `U1–U3` isolated; writes confined to `round-05/stage-18/neon/`; `PYTHONDONTWRITEBYTECODE=1`. [`src/rk8_s18.c`](src/rk8_s18.c), [`src/fix_s17_persist3.py`](src/fix_s17_persist3.py), and [`src/run_s18_a.py`](src/run_s18_a.py) are compile-, AST-, and synthetic-test verified and sealed in `seal_A_prereg.txt` before execution. Part A will be sealed (`seal_A_final.txt`) strictly before Part B is preregistered.

---

## 1. Strict Separation of Three Evidence Layers & Non-Run Disclosures

1. **L1 · Archival Raw-Array Rescoring**: Direct evaluation of `round-05/stage-17/codex/diag/base{0..3}_{96000,128000}.npz` and Codex's Stage 17 B1 controls to verify [`end.csv`](../../stage-17/codex/diag/end.csv).
2. **L2 · Archive Integrity & Bitwise Baseline Replay**: SHA-256 checks (`raw.sha256`, `derived.sha256`, `replay-review.sh --verify`, `stage-18/shared/{MANIFEST.sha256,design.py}`, `stage-12/15` seams/probes/cells) plus bitwise comparison of Neon's 8 `base` trajectories (`1720→1740`) against Neon's own Stage 17 B1. **Explicit non-run disclosure**: SHA-256 verification confirms version identity only; Neon does **NOT** rerun Codex's DOP853 solver.
3. **L3 · Independent Neon RK8 Computation**: Reading the exact 32-byte binary64 rows from [`states.bin`](../shared/states.bin), Neon's independent C11 RK8+Kahan engine ([`src/rk8_s18.c`](src/rk8_s18.c)) integrates all 32 `direct` paths (plus 8 `base` paths = 40 Phase A paths, `89,600,000` steps) and scores them against Neon's own `Δ`. New Part A evidence does **NOT** retroactively alter Stage 17's primary verdict.

---

## 2. Targets, Tolerances & Falsifiers

### A1 · Rescoring Codex's Post-Hoc Direct Perturbation Diagnostic (L1 + L2)
- Verify `raw.sha256` & `derived.sha256`, sign ordering (`(z_+ − z_-)/h · v > 0.999999`), and match `gain`, `rel`, `mid` in `end.csv` to `≤ 10⁻¹²`.
- Check all 16 cells against `mid ≤ 0.10`, `signal > 10⁻¹²`, 4-cell center `spread ≤ 1.10`, `E ≤ 0.20`, and verify all 4 `N96` `10⁻⁷` cells improve over Codex's 4-axis residual.

### A2 · Independent Neon RK8 Computation of All 40 Phase A Paths (L2 + L3)
- **Pre-flight & Bitwise Gates**: All shared manifests, `replay-review.sh --verify`, `1500` high/low seams, `200+400` `.cells`, `336+528` zero-error probes, and 8/8 `base` trajectories (first-segment pilot AND full 20 segments: edges, `256`/seg dense, guards) must match Neon Stage 17 B1 **bit-for-bit (`0` ULP)**.
- **Independent Prediction (P-A2)**: Reference Codex ranges: `C128` `17.113–17.183`, `N96` `0.645–0.840`, max vector residuals `~0.25%` and `14.01%`. Neon predicts: (1) all 40 paths complete with `0` guards, `0` timeouts, `0` common-check violations; (2) all 16 Neon RK8 `direct` cells pass `mid ≤ 0.10`, `signal > 10⁻¹²`, center 4-cell and separate size/grid `max/min G ≤ 1.10`, and `E ≤ 0.20` (against Neon's own `Δ`); (3) all 4 `N96` `10⁻⁷` cells strictly improve over Neon's Stage 17 4-axis `M` residual (`0.772–0.979`); (4) matched Neon vs Codex `G` agrees within `< 1%` on `C128` and `< 10%` on `N96`.
- **Falsifier**: Any `base` bit mismatch halts immediately; any failed gate or unimproved `N96` `10⁻⁷` cell falsifies P-A2 and is preserved verbatim.

### A3 · Correction of Stage 17 `b1_events.csv` 16 `persist3` Rows & Three Clarifications
- Re-score all 16 Stage 17 Neon B1 raw `.npz` trajectories using [`src/fix_s17_persist3.py`](src/fix_s17_persist3.py), archiving the full corrected 64-row table, 16-row `persist3` diff table, 48-row audit of the other 3 clocks, synthetic unit tests (positive/negative crossings, returns/re-exits, mixed-sign triplets, `< 3`-point tails; no hardcoded zero counts; recording both valid-stream returns and actual raw-angle return epochs), and bilingual errata.
- Tolerance: new `persist3` `final_deg` (`1898`) agrees with [`persist3_alignment.csv`](../../stage-17/cross-review/persist3_alignment.csv) `at_1898` to `≤ 10⁻⁸°` (max absolute correction `≈ 54.78894°`, within `10⁻⁴°`); other 3 clocks match original table to `≤ 10⁻¹⁰°`.
- Explicitly document three clarifications in bilingual errata: (1) edge RMS left-endpoint inclusion vs exclusion; (2) numerical reproduction ratio vs causal share; (3) two amplitudes cannot establish an exact quadratic law.

---

## 3. Compute Budget & Failure Handling

- 40 Phase A paths (`89,600,000` steps), ~2.5–3.0 min on 4 cores (`120 s` per path, `600 s` total cap).
- All 40 verified Phase A trajectories may be explicitly reused by identical `id` in Phase B with declared provenance (not counted as new independent evidence). Any failure, guard, or timeout is preserved verbatim.
