# Round 05 Stage 15 Part B Preregistration (Neon Independent)

- **Phase & Scope**: Round 05 Stage 15 Part B (`B1` high-cadence short replays + `B2` extended 400-segment continuations)
- **Independent Investigator**: Neon (strictly independent of Codex; no Part B intermediate results, code, trajectories, figures, or conclusions exchanged prior to mutual final sealing)
- **Target & Isolation**: V1 Phase 9 (`p09`) ONLY; `U1–U3` remain strictly isolated; all Stage 14 files and manifests remain read-only; writes strictly restricted to `round-05/stage-15/neon/`.
- **Governing Specification**: [`TASK-05-15.en.md`](../../../TASK-05-15.en.md) (baseline commit `1b39e68`), [`round-05/stage-15/shared/README.md`](../shared/README.md) (extended ephemeris `a355493`)

---

## 1. Known Prior Information (As of Locally Sealed Part A `7088d5e`)

1. **Public Stage 14 Archive & Part A Independent Verification** (sealed in [`seal_A_final.txt`](seal_A_final.txt), SHA-256 `e39b9e774efe10a35c2dbefa9fa876b98e01e7ea81e8aa0c1cd20735010e06a3`):
   - **F (full gravity, `full`)**: First integer-boundary crossing at `1384` (negative), `0` boundary returns on `1300..1500`; 64/seg first crossing at `1383.21875`, with `6` brief returns near `1383–1384` (`2` at 32-even/seg).
   - **X (drop 10:2 only, `drop10`)**: First integer-boundary crossing at `1423` (negative), `0` boundary returns on `1300..1500`; 64/seg first crossing at `1422.625`, with `8` brief returns on Neon 96k/128k and Codex 96k (`7` on Codex 128k due to a `~0.4°–0.6°` single-sample threshold margin at `1422.765625`), and all four `X` trajectories returning at `1423.046875` and re-exiting at `1423.0625`; `2` returns at 32-even/seg.
   - **Y (drop 11:2 only, `drop11`)**: Uncrossed through `1500`; boundary peak `77.00°` (margin `≈ 103.0°` from `180°`), 64/seg intra-segment peak `86.76°`.
   - **D (drop both, `both`)**: Uncrossed through `1500`; boundary peak `47.67°`, 64/seg intra-segment peak `53.28°`.
   - **Six Stage 14 Errata**: Independently verified as manual transcription errors in Stage 14 Neon report Section 3.1 (underlying `b_events.csv` was already exact); complete revised copies, errata table, and diffs are archived under [`corrections/`](corrections/).
2. **Shared Ephemerides & Extrapolation Caveat**:
   - Original ephemeris `0001785` (`1300..1500`, 200 segments) and extended ephemeris `a355493` (`1500..1900`, 400 segments; new `anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`), segment length `H = 15.496846586151104 yr`. Segment `1900` corresponds to `≈ 29,444.01 yr`.
   - Explicit caveat: Continuing the binary mass and orbital contraction law beyond segment `1500` constitutes **model extrapolation** past the original calibration period and must not be equated with unconditional physical extrapolation.

---

## 2. Hypotheses & Falsifiable Predictions

### 2.1 B1: Are Brief Returns Fast Oscillations or Sustained Recovery?

- **Target Runs**: 4 four-segment replays restarted bit-for-bit from Neon's Stage 14 states: `F [1382, 1386]` and `X [1421, 1425]` at `N = 96,000` and `128,000` steps/segment, saving `32,000` equally spaced right-endpoint samples per segment (every 3 and 4 steps, respectively; cadence `Δt ≈ 4.843×10⁻⁴ yr ≈ 0.177 day`). Reference planetary period `P₀ = √(0.3³) yr ≈ 0.164317 yr ≈ 60.02 days`.
- **Hypothesis H-B1a (Fast-Oscillation Modulation vs Sustained Recovery)**: The multiple returns seen at `64/seg` are caused by fast `P₀`-scale (and shorter epicyclic/synodic) oscillations riding atop a slower secular drift of `2(ϖ_p − λ_out)` across `-180°`, rather than sustained `≥ 1 P₀` or `≥ 1 H` macroscopic recovery.
  - **Falsifiable Prediction P-B1a**: At `32,000/seg`, although raw return counts will increase once `64/seg` aliasing (`Δt ≈ 88.5 days ≈ 1.47 P₀`) is removed, (1) the longest continuous inside duration `|Δθ| ≤ 180°` will remain far shorter than `1 H` (expected `< 1 P₀` or only modestly above `1 P₀`), and (2) under centered boxcar smoothing of width `1 P₀` (`339` samples) and `5 P₀` (`1697` samples; incomplete edges left NaN), the `5 P₀` smoothed curve will cross smoothly with returns dropping to `0` (or at most tiny threshold grazing).
  - **Falsifier**: If `boxcar_5P0` exhibits substantial post-exit returns lasting `≥ 1 P₀` or `≥ 1 H`, or if `a_p` / `e_p` undergoes coherent transitions indicative of genuine dynamical recapture, H-B1a is falsified.
- **Hypothesis H-B1b (Cadence Convergence & Aliasing Mechanism)**: `64/seg` (`~1.47 P₀` spacing) undersamples `~1 P₀` oscillations below Nyquist, making `64` and `32`-sample counts phase-sensitive; subsampling the **same raw trajectory** at `64 → 2,000 → 8,000 → 16,000 → 32,000/seg` should converge cleanly well before `32,000/seg`.
  - **Falsifiable Prediction P-B1b**: Return counts at `8,000`, `16,000`, and `32,000/seg` agree within `≤ 1`, first-exit and last-exit epochs converge within `≤ 1/8000` seg (`≈ 0.71 day`), and `96k` vs `128k` differ by `< 0.5°` across both 4-segment windows.
  - **Falsifier**: Continued proliferation of returns from `16,000` to `32,000/seg` (indicating unresolved sub-hour chatter/numerical noise) or contradictory qualitative outcomes between `96k` and `128k`.
- **Conceptual Boundaries**: We strictly separate (1) crossing the artificial `|Δθ| = 180°` line, (2) brief raw/smoothed returns, (3) sustained angular confinement (`1 P₀` / `1 H` diagnostic thresholds), and (4) physical resonant recapture. Both the `1 P₀` / `5 P₀` boxcar widths and the `1 P₀` / `1 H` duration benchmarks are diagnostic conventions. A Hann-windowed FFT of the valid interior residual (`raw_32k − boxcar_5P0`) is included to quantify dominant fast-oscillation periods.

### 2.2 B2: Extending the Two Uncrossed Orbits (`Y` and `D`, 1500→1900)

- **Target Runs**: 4 extended continuations starting from Neon's Stage 14 segment `1500` state (`Y = drop11`, `D = both` × `96k, 128k`), integrating `400` segments (`1500.cells .. 1899.cells`) to `1900` or the last valid boundary before a guard, saving `256` equally spaced right-endpoint samples per segment plus complete boundaries, continuing past any first crossing, and keeping segment `1500` exactly once when splicing `1300..1500` with `1500..1900`.
- **Hypothesis H-B2a (Extended-Window Ordering & Censoring Structure)**: Because `Y` exhibited a substantially larger excursion on `1300..1500` (`77.00°` boundary / `86.76°` dense peak) than `D` (`47.67°` / `53.28°`), continuing contraction over `1500..1900` will most likely yield either (i) `Y` crossing before `D` (establishing `D − Y > 0`), or (ii) both remaining uncrossed through `1900` (tightening `Y − F > 516`, `D − X > 477` while leaving `D − Y` and `I` unknown).
  - **Falsifiable Prediction P-B2a**: If at least one of `Y` or `D` crosses within the shared valid window up to `1900`, `Y` is predicted to cross before `D` (`Y < D`), with neither arm experiencing physical escape (`a > 5 AU` or `e ≥ 1`).
  - **Falsifier**: `D` crossing strictly before `Y` (`D < Y`), or either arm tripping the common saved-sample check (`e > 0.44`, `r_bin/(2a) > 0.21`) or internal guard (`e ≥ 0.5`) prior to crossing.
- **Hypothesis H-B2b (Long-Horizon Step-Grid Stability & Clock Agreement)**: Prior to any chaotic separatrix encounter, explicit RK8+Kahan at `96k` and `128k` should remain tightly converged across the extended window.
  - **Falsifiable Prediction P-B2b**: Pre-crossing cross-grid separation `max |θ_128k − θ_96k| < 5°`; if a crossing occurs, `96k` and `128k` agree within `≤ 1` segment on primary crossing edge, and all four clocks (`raw`, `med3` reserving 1 edge, `persist3` reserving 2 edges, `phys_raw`) yield consistent `Y` vs `D` ordering.
  - **Falsifier**: Pre-crossing divergence `> 10°` between `96k` and `128k`, or contradictory crossing status/sign/ordering across grids or clocks.
- **Inference Boundaries**: Complete 4-arm shared observation remains strictly `1300..1500`. Over the extended `Y`/`D` common valid window, historical endpoints `F = 1384`, `X = 1423` are held fixed to compute values or directional bounds for `X−F`, `Y−F`, `D−X`, `D−Y`, and `I = (D−Y) − (X−F)`. Double-censored pairs are strictly reported as unknown/unordered. We never assume `F`/`X` have no post-1500 returns, nor equate non-crossing by `1900` with permanent stability.

---

## 3. Implementation, Guard Differences, Tolerances & Rationale

1. **Integrator & Observation Kernel**:
   - Sources: [`src/extended_rk8_s15b.c`](src/extended_rk8_s15b.c) and [`src/run_s15_b.py`](src/run_s15_b.py) (100% self-contained compilation; zero dependency on external stage shared libraries).
   - Compiler flags: `gcc -std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror -shared -fPIC -lm` (no fast-math, no implicit FMA contraction).
   - Scheme: Neon's Stage 14 explicit 13-stage Cooper-Verner RK8 (binary64), Kahan compensation applied ONLY to the final 4-component state update and cleared at every segment start; `L20` canonical field evaluated at identical `(q, p)` per stage; constant `dw10/dw11` (no ramp replay); official `ep_double` per stage.
   - Sampling interface: Strictly per [`round-05/stage-15/shared/README.md`](../shared/README.md) — interior samples `0 < j < M` call `ep_double(grid, j, 0.0, M, bg)`, while endpoints `j = 0, M` use official `anchors.bin` high words.
2. **Documented Guard Implementation Differences**:
   - **Neon internal RK-stage guard** (retained unchanged for bit-for-bit Stage 14 continuity): checks `nonfinite`, `inv_a ≤ 0.2` (`a ≤ 0` or `a ≥ 5 AU`), and `u = e² ≥ 0.25` (`e ≥ 0.5`) at every RK stage; stops immediately on hit, recording segment, step, reason, and last complete boundary.
   - **Stage 15 common saved-sample checks** (evaluated independently by `eval_dense_obs_s15b` at every saved sample — `32,000/seg` in B1, `256/seg` in B2): checks finiteness, prograde `h > 0`, `0 < a < 5 AU`, `e ≤ 0.44`, and `r_bin/(2a) ≤ 0.21`. Any breach before internal stop is recorded with exact sample epoch, reason, and last complete boundary prior to breach, and governs `yd_common_valid_cutoff`.
3. **Tolerances & Rationale**:
   - Stage 12/15 shared manifests, `anchors.bin` SHA-256, 400 `.cells` checksums, main & finer `1500` high/low-word seams, and all `528×12 = 6,336` `probes.csv` `ep_double` hex values: **exact bitwise match** (`0` mismatches).
   - Native `1499→1500` restarts (4 paths) and B1 `32,000/seg` replays vs Stage 14 edges & 64/seg samples: **exact bitwise match** (`max_diff == 0.0`), verifying zero floating-point drift from the Stage 14 engine.
   - Dense-vs-boundary unwrapping winding discrepancy at all shared integer edges: `< 1e-9°`, precluding any `360°` phase-splicing artifact.

---

## 4. Resource Budget & Stopping Rules

- **Budget**: 4-core CPU parallel execution; estimated `~30–60 s` for `check + b1`, `~310 s` for `b2_wave1` (`1500→1700`, 4 paths in parallel), `~310 s` for `b2_wave2` (`1700→1900`, 4 paths in parallel, auto-stitched into final 400-segment archives), and `~20 s` for `analyze_b2` (~11–13 min wall total). Because Kahan compensation resets at every segment boundary, splitting at integer edge `1700` is **bit-for-bit identical** to a single 400-segment run while staying well below the `600 s` command limit.
- **Stopping Rules**:
  1. Normal completion at segment `1900` (`400` segments completed; status `completed`);
  2. Immediate halt on any internal RK-stage guard hit, preserving last complete boundary, reason, and step count (status `guard`);
  3. Wave wall time `> 580 s` logged as `timeout` (never disguised as complete);
  4. Physical escape (`a ≤ 0`, `a > 5 AU`, or `e ≥ 1`) and common saved-sample violations (`e > 0.44`, `r_bin/(2a) > 0.21`, `h ≤ 0`) logged distinctly;
  5. No mid-run integrator modification, trajectory omission, or post-hoc path selection permitted.
