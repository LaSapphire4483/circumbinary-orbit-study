# Round 05 Stage 21 Part B Preregistration (Strength–Timing Sweep & Initial-Phase Sensitivity)

> **Preregistration Timestamp (Perth time)**: `2026-12-30T22:55:00+08:00`
> **Preceding Seal Chain**: Part A prereg `0d8dc70` → Part A verdict & corrections `2228b43` (`seal_A_final.txt` verified OK).
> **Authoritative Shared Inputs**: `round-05/stage-21/shared/{starts.bin, starts.csv, plan.csv}` (commit `166a929`, `MANIFEST.sha256` verified); `alpha` parsed exclusively via `float.fromhex(alpha_hex)`.
> **Scope & Isolation**: Strictly limited to `V1` Phase 9 (`p09`), `1720→1740`, and specified `10∶2` / `11∶2` terms. `U1–U3` remain sealed; prior directories and `shared/` are read-only; all writes live under `round-05/stage-21/neon/`.

---

## 1. Core Questions & Falsifiable Predictions (Frozen Prior to Execution)

### 1.1 B1: 7-Point Strength Curve, Curvature Decomposition & Early/Late Timing Interaction
- **Design**:
  - Zero-offset starts `j0_ref..j3_ref` across `7` removal strengths `λ ∈ {0, 1/32, 1/8, 1/4, 1/2, 3/4, 1}` (`r00, r01, r04, r08, r16, r24, r32`), switch `λ·g(s)` with half-cosine ramp `g(s)` on `s ∈ [0.45, 0.55]`.
  - On `j1_ref (C128 · N)` and `j3_ref (N96 · N)`, add `early = g(s) − g(s − 10)` (turns off at seg `1730`, `u ∈ [0.45, 0.55]`) and `late = g(s − 10)` (turns on at seg `1730`, `u ∈ [0.45, 0.55]`), forming a complete `2 × 2` timing factorial with `retained (r00)` and `full (r32)`.
  - **Strict Reuse Boundary**: Only the `20` rows of `plan.csv` with `allow_s20_reuse == 1` reuse Neon's own verified Stage 20 `.npz` arrays (recording SHA-256 and verifying bitwise initial-state identity); all **`116` remaining rows are freshly integrated** with `rk8_s21.c`, including the `4` mandatory half-strength replays (`j ∈ {1, 3}, λ = 1/2`) compared against Stage 20.
- **Falsifiable Predictions**:
  - **P-B1a (Steep small-`λ` rise, global concavity & single `ρ = 0.02` bracket)**: On `N96`, `q(λ)` and `ρ(λ)` increase monotonically across `[0, 1]` with steepest positive slope at small `λ` (`[0, 1/8]`), `ρ = 0.02` is bracketed uniquely in `(0, 1/4)`, and all three adjacent second differences `Δ²q` on `{0, 1/4, 1/2, 3/4, 1}` are resolved negative (globally concave); `C128` maintains `ρ ≤ 0.02` across all `7` strengths.
  - **P-B1b (Curvature origin: actual-length curvature dominates log-transform curvature)**: Decomposing `C(q) = C(ln a₁) − C(ln b₁)` into actual-length curvature `C_len(a₁) = ln[2a₁(1/2)/(a₁(0)+a₁(1))]` plus log-transform curvature `C_log(a₁) = ln[(a₁(0)+a₁(1))/(2√(a₁(0)a₁(1)))]` (and identically for `b₁`), we predict `ΔC_len = C_len(a₁) − C_len(b₁)` shares the sign of `C(q)` and accounts for **`> 70%`** of `C(q)`.
  - **P-B1c (`early` dominance & negative `early × late` interaction)**: On `j3_ref (N96 · N)` at `1740` and `late`, the first-10-segment exposure (`early`) drives most of the net shift (`|E_early| > |E_late|`) while adding the second 10 segments saturates, yielding a resolved negative interaction `I(q) = q(full) − q(early) − q(late) + q(retained) < 0`.

### 1.2 B2: Initial Orbital Phase Sensitivity (`ΔM` vs `Δϖ`) & Direction Control
- **Design**:
  - On `j1 (C128 · N)` and `j3 (N96 · N)` at fixed osculating `(a, e)` and ephemeris, test `6` phase shifts (`mS±`: `ΔM = ±0.01°`; `mL±`: `ΔM = ±9°, Δφ₁₀ = ±90°, Δθ = 0°`; `w±`: `Δϖ = ±45°, Δφ₁₀ = ±90°, Δθ = ±90°`) × `λ ∈ {0, 1/2, 1}` × `{96k, 128k}`.
  - Pair same-signed `Δφ₁₀ = ±90°` shifts `(mL−, w−)` and `(mL+, w+)` to isolate `Δφ₁₀` from `Δθ = 2Δϖ`.
  - **Direction control (zero extra integration)**: Reconstruct from the same `M` matrix using the unshifted `ref` Cartesian unit vector `v₀` projected onto the shifted normal `n`: `B' = (v₀ · n) M n`, `A' = M[v₀ − (v₀ · n) n]`.
- **Falsifiable Predictions**:
  - **P-B2a (Smooth local continuity at `±0.01°`)**: At `mS±`, both `j1` and `j3` preserve `q(λ)`, `C(q)`, and `ρ ≤ 0.02` classifications continuously relative to `ref`.
  - **P-B2b (Strong modulation at `±9° / ±45°` with non-equivalence of `ΔM` and `Δϖ`)**: Within matched `Δφ₁₀ = ±90°` pairs `(mL±, w±)`, `N96 · N` shows large resolved differences between `mL±` and `w±` in `Δq`, `C(q)`, and `ρ`, falsifying `φ₁₀` as a sole sufficient coordinate.
  - **P-B2c (Direction-control consistency)**: Primary transported `(A, B)` and fixed-direction control `(A', B')` agree on the qualitative sign of `λ` shifts and phase-sensitivity structure (ruling out pure basis-transport artifact).

---

## 2. Numerical Kernel, Pre-Flight Verification & Common Decision Gates
- **C Kernel ([src/rk8_s21.c](src/rk8_s21.c))**: 13-stage Fehlberg 7/8-type 8th-order RK8 + Kahan compensated summation (cleared every segment), single-pass shared-element `Dual4` forward-mode AD for `H₁₀, H₁₁` gradients and Hessians, and all 5 public guards enforced at every RK stage (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`).
- **Pre-Flight Checks (`--mode preflight`)**:
  1. `starts.bin` 16-record SHA-256 & hex identity check, `n, t, v` unit/orthogonality `< 2e-14`, osculating `(a, e, ΔM, Δϖ, Δφ₁₀, Δθ)` verification;
  2. Ephemeris `200 + 400` blocks, both seams `0` byte diff, `336 + 528` probes `0.0` error;
  3. Local `Dual4` RHS/Jacobian vs CD4 (`h = 1e-4..1e-7`), local symplecticity `< 1e-13`, and match vs Stage 20 `probe_rhs_jac_s20` `< 1e-14`;
  4. Schedule check verifying `early(s) + late(s) == full(s)` to `< 1e-15`;
  5. 20-seg Kepler variational check (`96k`: `max_y < 1e-9, max_M_rel < 1e-8`);
  6. 1-seg pilot on `j1_ref, j3_ref` (`r00, r16, r32, early, late`): bitwise match of `early == r32` and `late == r00` on seg 1720, `col_rel < 1e-8`, `symp < 1e-7`, `0` guards.
- **Common Gates**: Denominators `> 1e-12`; `‖D − Mv‖/‖D‖ ≤ 0.01`; `96k vs 128k` relative `D` diff `≤ 0.10` + matching classifications + absolute errors; resolved sign requires matching `96k/128k` sign AND `|val_128k| > max(1e-6, 5 × |val_128k − val_96k|)`; exact identity `ρ² = tanh²(q/2) + [1 − tanh²(q/2)] sin²(δ/2)`.

---

## 3. Frozen Files (`seal_B_prereg.txt`)
- [preregistration_B.zh.md](preregistration_B.zh.md)
- [preregistration_B.en.md](preregistration_B.en.md)
- [src/rk8_s21.c](src/rk8_s21.c)
- [src/run_s21_b.py](src/run_s21_b.py)
