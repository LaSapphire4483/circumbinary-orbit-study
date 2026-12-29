# Round 05 Stage 16 Part B Preregistration (Neon Independent)

- **Phase & Scope**: Round 05 Stage 16 Part B (8 edge-1500 handoff starts × 2 future grids = **16 controlled crossed continuations**, including full 400-segment replay of all 4 native controls, separating initial-state, future-grid, and origin-program effects)
- **Independent Investigator**: Neon (strictly independent of Codex; writes strictly under `round-05/stage-16/neon/`; V1 Phase 9 only; `U1–U3` isolated; no Part B results, code, figures, or conclusions exchanged prior to mutual final sealing)
- **Pinned Inputs & Prior Seal**:
  - Task specification: [`TASK-05-16.en.md`](../../../TASK-05-16.en.md) (commit `ccce8ca`)
  - Stage 16 Part A local verdict seal: [`seal_A_final.txt`](seal_A_final.txt) (commit `f4d791a`, AWST `2026-12-29T20:21:20+08:00`)
  - Stage 15 archive: `111a2c2`; Stage 16 handoff: `337ed28` ([`stage-16/shared/states.bin`](../shared/README.md), 256 bytes, SHA-256 `ac14051cbe3fda276e565ea73d90d8c40ac5aee27b6c01542023f6784c3e3324`)
  - Shared ephemerides: original `0001785` and extension `a355493` (`anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`; `H = 15.496846586151104 yr`, retaining the contraction extrapolation)

---

## 1. Research Questions & Falsifiable Predictions

In sealed Part A, we verified that `D`'s cross-grid boundary peak was `1.930°` in Neon vs `34.216°` in Codex, while the edge-`1500` starts already carried unequal inherited differences (`N: 0.161°/0.021°` vs `C: 0.783°/0.281°` for `Y/D`). Part B runs a `2 arms (Y, D) × 4 starts (C96, C128, N96, N128) × 2 future grids (96k, 128k) = 16`-path crossed matrix with Neon RK8+Kahan. Within each `(arm, origin_code)` `2×2` block, denoting `a=(hist 96, fut 96)`, `b=(hist 96, fut 128)`, `c=(hist 128, fut 96)`, `d=(hist 128, fut 128)`, we compute `b−a`, `d−c` (pure future-grid effects), `c−a`, `d−b` (pure historical-start effects), interaction `I = d−c−b+a`, and diagonal `d−a` pointwise BEFORE taking peaks, plus origin-program swaps (`N − C`) at matched historical and future grids.

1. **Prediction P-B1 (Macroscopic Non-Crossing & Guard Safety across All 16 Paths)**: All 16 continuations under Neon RK8+Kahan will complete segment `1900` with `0` internal guards, `0` timeouts, `0` escapes, and `0` common saved-sample violations (`e ≤ 0.44`, `r_bin/(2a) ≤ 0.21`), remaining uncrossed (`|Δθ| ≤ 180°`) on all four boundary clocks and at `64`/`256`/seg.
   - **Falsifier**: Any crossing `|Δθ| > 180°`, common-check violation, internal guard, or physical escape on any of the 16 paths.
2. **Prediction P-B2 (Inherited Edge-1500 Start Offset Dominates `D` Separation Over Future Step-Grid Error)**: On `D`, changing only Neon's future step size from an identical start (`|b−a|`, `|d−c|`) will produce much smaller separation over `1500→1900` than changing the inherited edge-1500 start (`|c−a|`, `|d−b|`). Specifically, launching Neon RK8 from **Codex's `D-C96` vs `D-C128`** starts (initial gap `0.281°`, ~13× larger than Neon's `0.021°`) is predicted to yield `O(10°–40°)` historical-start separation (`|c−a|`, `|d−b|`, comparable to Codex's Stage 15 `34.22°`), whereas holding `D-C96` or `D-C128` fixed and switching only Neon's future grid (`|b−a|`, `|d−c|`) will remain `< 5°`.
   - **Falsifier**: If pure future-grid contrasts `|b−a|` or `|d−c|` on `D` (from `C` starts) exceed `10°`, OR if historical-start contrasts `|c−a|` and `|d−b|` on `D` (from `C` starts) stay `< 5°` (implying Codex's `34.22°` arose from post-1500 DOP853 rather than the inherited start gap), P-B2 is falsified.
3. **Prediction P-B3 (Nonlinear Interaction `I` Contrast Between `Y` and `D`)**: On `Y`, once separations reach the `O(10°–60°)` libration scale, the pointwise interaction `|I = d−c−b+a|` will grow to `O(10°)` (non-additive regime with strong amplification or cancellation along the two paths of `d−a`), whereas on `D` from Neon starts (`N96/N128`), `|I|` will remain `< 2°`.
   - **Falsifier**: `|I| < 2°` throughout `1500–1900` on `Y`, or `|I| > 5°` on `D` (Neon starts).
4. **Epistemic Boundaries (P-B4)**: Removing `10:2` also changes pre-1500 dynamics; without controlling perturbation direction and magnitude, step-grid or cross-code separations cannot establish true error, a positive Lyapunov exponent, permanent stability, or a unique driver of chaos.

---

## 2. Observables, Normalized State Scales, Tolerances & Guards

- **Observables & Contrasts**:
  - Splice each continuation onto the matching `(source, arm, hist_steps)` Stage 14 history (keeping `1500` once), unwrap `2(ϖ_p − λ_out)`, subtract the `6000–12000 yr` median, and score all four clocks (`raw`, `med3` reserving 1 edge, `persist3` reserving 2 edges, `phys_raw`) plus `64` and `256`/seg dense series.
  - For every contrast (`b−a`, `d−c`, `c−a`, `d−b`, `I`, `d−a`, and the 8 origin-program swaps `N−C`), report at both `1`/seg (edges) and `256`/seg (dense), on both canonical and physical velocity clocks: initial (`@1500`), final (`@1900`), peak & location, RMS, first strict exceedance of `1°, 5°, 10°, 30°, 90°`, and 100-segment window breakdowns (`1500–1600`, `1600–1700`, `1700–1800`, `1800–1900`).
  - **Normalized 4D State Distance & Scales**: For inertial state difference `Δq = (Δx, Δy, Δp_x, Δp_y)`, compute `d_norm = √((Δx²+Δy²)/a₀² + (Δp_x²+Δp_y²)/v₀²)` with length scale `a₀ = 0.3 AU` and circular velocity scale `v₀ = √(μ/a₀) = 2π/√0.3 ≈ 11.471589 AU/yr`.
- **Tolerances & Rationale**:
  - `stage-16/shared/states.bin` digest, all 8 rows vs Stage 14 endpoints & Stage 15 starts, both words of both `1500` seams, original `336` + new `528` = `864×12 = 10,368` `ep_double` probes, `400` `.cells` hashes, pilot native restarts (`1499→1500` & `1500→1501`), and **full 400-segment replay of all 4 native controls** (401 edges + `400×256` dense samples): **bitwise exact (`max_diff == 0.0`)**.
  - Dense vs boundary shared-edge winding error: `< 1×10⁻⁹°`.
- **Guards**: Retain Neon's Stage 14/15 internal RK-stage guard (`nonfinite`, `inv_a ≤ 0.2`, `u = e² ≥ 0.25`) for exact control replay; independently run Stage 16 common saved-sample checks (`finite`, `h > 0`, `0 < a < 5 AU`, `e ≤ 0.44`, `r_bin/(2a) ≤ 0.21`) in C over every saved sample, separating completion, timeout, guard, and physical escape.

---

## 3. Compute Budget, Wave Plan & Timeout Handling

- **Sources & Compiler**: Self-contained [`src/rk8_s16b.c`](src/rk8_s16b.c) and [`src/run_s16_b.py`](src/run_s16_b.py), compiled with `-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror -shared -fPIC -lm`.
- **4-Core 5-Wave Budget (Full Replay of All 4 Native Controls, Zero Reuse)**:
  1. `wave_y96` (4× `Y` × 96k, 400 segs): `~325 s`
  2. `wave_y128` (4× `Y` × 128k, 400 segs): `~405 s`
  3. `wave_d96` (4× `D` × 96k, 400 segs): `~495 s`
  4. `wave_d128_1` (4× `D` × 128k, `1500→1700`, 200 segs): `~320 s`
  5. `wave_d128_2` (4× `D` × 128k, `1700→1900`, 200 segs, auto-stitched): `~320 s`
  - Splitting `D 128k` at edge `1700` is bit-for-bit identical to a single 400-segment run because Kahan compensation resets at every segment boundary, while keeping every wave safely under the `600 s` ceiling.
- **Timeout/Failure Policy**: Idempotent per-path `.npz` checkpoints; any timeout or guard halt is preserved verbatim with last complete boundary and reason; no failed or incomplete cells are omitted.
