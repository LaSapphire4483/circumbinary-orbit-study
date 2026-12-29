# Round 05 Stage 18 · Part B Preregistration (Neon Independent: Controlled Semimajor-Axis Slope & Tangential-Direction Experiments)

[中文](preregistration_B.zh.md) · [Task Specification](../../../TASK-05-18.en.md) · [Part A Verdict (Sealed)](verdict_A.en.md) · [Shared Inputs](../shared/README.md)

- **Registration Time (Perth)**: `2026-12-30 00:25 AWST` (UTC+8)
- **Prior Seal Baseline**: Part A independent verification and Stage 17 `persist3` corrections are sealed at `3ee420f` ([`seal_A_final.txt`](seal_A_final.txt), 63 files verified). This Part B preregistration is written and sealed (`seal_B_prereg.txt`) strictly after `seal_A_final.txt` and before any Phase B integration runs.
- **Shared Inputs & Declared Reuse**: Reads exact 32-byte binary64 rows from `round-05/stage-18/shared/states.bin` (SHA-256 `eb697814d922a8c93183a436b563d54e29210c1c59b687c7c0fbe3aafd21eef1`; 132 states, 64 pairs, 264 paths, 591,360,000 steps). The 40 verified Phase A trajectories (`8 base + 32 direct`, `89,600,000` steps) are explicitly reused by identical `plan.csv` `id` (not counted as new runs); Phase B executes **224 new trajectories** across 7 new directions (`flat, flip, swap, swaprev, normal, turn0, turn`; `501,760,000` new steps).
- **Frozen Code**: [`src/rk8_s18.c`](src/rk8_s18.c) (bitwise unchanged from `seal_A_final.txt`) and [`src/run_s18_b.py`](src/run_s18_b.py) are syntax- and compile-checked and sealed in `seal_B_prereg.txt` before execution.

---

## 1. Three Scientific Questions, Frozen Predictions & Falsifiers

Effect-size rubric fixed per [`TASK-05-18.en.md`](../../../TASK-05-18.en.md): `≥ 2×` (or reciprocal `≤ 0.5×`) is a notable effect; `[0.8, 1.25]` is close; other values are intermediate. All quality gates (`mid ≤ 0.10`, `signal > 10⁻¹²`, size/grid/4-cell `max/min G ≤ 1.10`) must pass to resolve a cell; a single passing counterexample refutes a universal claim.

### Question 1 (P-B1): Normal + Tangential Linear Superposition & Sign-Flip Sensitivity
- **Prediction P-B1**:
  1. Across all 4 centers, grids, and sizes, the linear superposition `√(1−b²) R_tan + b R_normal` (`tan = flat` for `direct/flip/swap/swaprev`; `tan = turn0` for `turn`) reconstructs all 5 composite directions within relative vector residual `≤ 0.20` on all quality-passing cells (`80/80`).
  2. Because the full time-varying `Y` model does not conserve 2-body osculating `a`, `R_flat` retains substantial non-zero amplitude after 20 segments. Consequently, in small-slope regimes (`N96 direct/flip`, `C128 swap/swaprev`), `√(1−b²) R_flat` and `b R_normal` have comparable norms and flipping the normal sign (`flip vs direct`, `swaprev vs swap`) produces clear constructive/destructive interference (`G` shifts noticeably), whereas large-slope cases (`C128 direct/flip`, `N96 swap/swaprev`) are normal-dominated.
- **Falsifier**: Any quality-passing cell with superposition residual `> 0.20` refutes universal 20-segment linearity and is documented verbatim.

### Question 2 (P-B2): Does Swapping the First-Order Semimajor-Axis Slope Invert the `C128 / N96` Gain Ordering?
- **Prediction P-B2**:
  1. In `direct`, `G(C128) / G(N96)` remains `≫ 2×` (`20.7–25.5×` from Part A).
  2. In `swap` (exchanging the per-unit-length semimajor-axis derivative `g·α` between `C128` and `N96`), **`N96`'s gain surges far above `C128`'s, decisively reversing the ordering to `G(C128) / G(N96) ≤ 0.5`** (likely `≪ 0.1`) consistently across matched sources, grids, and sizes.
  3. Within centers: `direct / flat ≥ 2×` and `swap / direct ≤ 0.5×` on `C128`; `swap / direct ≥ 2×` on `N96`. In `flat` (zero first-order `Δa`), the two distinct base orbits are not assumed to yield ratio `1.0`.
- **Falsifier**: Any quality-passing `swap` comparison with `G(C128) / G(N96) > 0.5`, or `C128 direct/flat < 2` or `N96 swap/direct < 2`, falsifies P-B2.

### Question 3 (P-B3): Independent Effect of Tangential Direction, Pure Kepler Control & Stage 17 4-Axis `M`
- **Prediction P-B3**:
  1. In full `Y`, non-Keplerian couplings over 20 segments cause orthogonal zero-slope tangents (`turn0` vs `flat`) to excite different subsequent semimajor-axis drifts, so `turn0 / flat` will depart strongly from `[0.8, 1.25]` (`≥ 2×` or `≤ 0.5×` on at least one history); on large-slope `C128`, `turn / direct` stays closer to `1`, while small-slope `N96` `turn / direct` exhibits stronger tangential modulation.
  2. Under integrable pure 2-body Keplerian motion, both `flat` and `turn0` conserve `a` identically (`G_Kep ~ O(1)`, much smaller than full `Y`), and large-slope `C128` `G_Kep(turn) / G_Kep(direct)` stays within `[0.8, 1.25]`.
  3. Stage 17 Neon's 4-column `M u` agrees closely with direct Stage 18 runs on high-gain directions (`normal`, `C128 direct/flip/turn`, `N96 swap/swaprev`) while exhibiting large `10⁻⁷` four-column cancellation error on low-gain near-orthogonal directions (`N96 direct/flip`, low-gain `flat/turn0`).
- **Falsifier**: If `turn0 / flat` and `turn / direct` both remain within `[0.8, 1.25]` across all 4 centers in full `Y`, P-B3's tangential-independence claim is falsified.

---

## 2. Compute Budget, Failure Handling & Interpretive Limits

- **Budget**: `224` new Phase B paths (`wave_96k`: `112` paths, `215.04M` steps; `wave_128k`: `112` paths, `286.72M` steps; `501.76M` new steps, ~13–14 min on 4 cores; `600 s` cap per wave). Combined with 40 reused Phase A paths = `264` paths / `591.36M` steps.
- **Failure Handling**: Clip to common valid cutoff and flag unresolved on any guard, timeout, or common-check failure; no selective reruns.
- **Scope Limits**: 20 segments (`~310 yr`), two retrospectively selected histories, shared ephemeris; cannot establish long-term chaos, true-solution error, or sole `10∶2` causality. Cross-solver comparisons await post-seal review.
