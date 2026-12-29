# Round 05 Stage 17 · Part B Preregistration (Neon Independent: B1 State Exchange & B2 4-Axis Perturbation Response)

[中文](preregistration_B.zh.md) · [Task Specification](../../../TASK-05-17.en.md) · [Part A Verdict (Sealed)](verdict_A.en.md) · [Common Inputs](../shared/README.md)

- **Registration Time (Perth)**: `2026-12-29 22:17 AWST` (UTC+8)
- **Prior Seal Baseline**: Part A was independently verified and sealed locally at `a858e13` ([`seal_A_final.txt`](seal_A_final.txt), 29 files verified). This Part B preregistration is drafted and sealed (`seal_B_prereg.txt`) strictly AFTER `seal_A_final.txt` and BEFORE any Part B check or integration executes.
- **Pinned References & Inputs**: Stage 16 archive `6823085bdf3bfd39706551ad0fc30fde175c77d6`; Stage 17 common inputs `fc843c5cd0cf3b10f101196a91744f1b008fcec2` (`starts.bin` SHA-256 `0b4330f7bea34c0e89a89b08434b6c833c9c6ed7b8f2f6932105b3649d93b2bc`, 64-row `perturbed.bin`, 144-job `plan.csv`); `stage-12/shared` (`0001785`) and `stage-15/shared` (`a355493`, `anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`).
- **Scope & Code Freeze**: Strictly `V1` Phase 9 (`p09`), arm `Y` (`dw10 = 0, dw11 = -1`); Stage 16 arm `D` retained only as descriptive comparison; `U1–U3` strictly isolated; Neon writes ONLY under `round-05/stage-17/neon/`. [`src/rk8_s17b.c`](src/rk8_s17b.c) (C11 `-O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`) and [`src/run_s17_b.py`](src/run_s17_b.py) are compile- and syntax-checked and frozen in `seal_B_prereg.txt` before execution.

---

## 1. Scientific Question & Experimental Design (Aligned with `plan.csv`)

Part A1 confirmed that on Stage 16 arm `Y` (`128k`), the cross-solver normalized state distance of `C128` grew `17.14×` from edge `1720` to `1740` (`2.5454×10⁻⁶ → 4.3630×10⁻⁵`) while `N96` contracted to `0.750×` (`3.5408×10⁻⁶ → 2.6569×10⁻⁶`), producing a `16.421×` boundary ratio (`15.846×` window RMS ratio). Part B separates three potentially coexisting mechanisms: **isotropic local sensitivity (`S`)**, **directional alignment of the inherited difference (`A`)**, and **newly introduced solver/step-count differences or nonlinearity**.

- **Normalization**: `a₀ = 0.3 AU`, `v₀ = 2π / √0.3 = 11.471474419090953 AU/yr`, 4D dimensionless state `z = (x/a₀, y/a₀, pₓ/v₀, pᵧ/v₀)`.
- **Fixed Numerical Protocol**: `H = 15.496846586151104 yr`; Neon explicit 13-stage Cooper–Verner RK8 (binary64), Kahan compensation on final 4-component step update only (cleared at each segment start); `ep_double` per stage, official high words at observed edges; L20 full canonical derivatives (`dw10 = 0, dw11 = -1`); saving all edges and `256` equidistant right endpoints/seg; C-level common checks (`finite`, prograde `h > 0`, `0 < a < 5 AU`, `e ≤ 0.44`, `r_bin/(2a) ≤ 0.21`) at every saved sample.
- **B1 (`16` paths, `250,880,000` steps)**:
  - All 8 binary rows in `starts.bin` (`{1720, 1800} × {C128, N96} × source {C, N}`, each carried at `128k` from `1500` to handoff) continued at `96k` and `128k` to `1900`.
  - First-segment pilot + full bitwise check (`0` ULP) of all 4 native `128k` controls (`native_for == N`) against Stage 16 Neon archives across all edges, all `256`/seg samples, and guards.
  - Exact history splicing (`0→1500` Stage 14 + `1500→handoff` Stage 16, counting handoff once); `2(ϖₚ−λₒᵤₜ)` unwrapped minus `6000–12000 yr` median; 4 boundary clocks (`raw`, `med3`, `persist3`, `phys_raw` with `0/1/2/0` edge margins), `64/256`/seg dual observables & turns, and first strict exceedances of `1°, 5°, 10°, 30°, 90°`.
  - Multi-observable contrasts (`Δr`, `Δp`, `d`, `Δλₚ`, `Δaₚ`, `‖Δe‖`, `Δθ_can`, `Δθ_phys`) across `1720–1740`, `1800–1820`, `1720–1900`, and shared `1800–1900`; fixed-solver `source × step_count` `2×2` pointwise factorial & cancellation paths (cross-solver `CC/CN/NC/NN` reserved for post-seal review). Overlapping `1800–1900` windows are NOT treated as two independent pieces of evidence.
- **B2 (`128` short paths `1720→1740`, `286,720,000` steps)**:
  - All 64 binary rows in `perturbed.bin` (`4` base states at `1720` × `4` axes `x, y, px, py` × `ε ∈ {10⁻⁸, 10⁻⁷}` × `±`) at `96k` and `128k` (`20` segs each), using B1's unperturbed `1720` trajectories as baselines.
  - Assemble `4×4` local response matrix `M(t)` dividing paired output difference by actual binary64 input difference on each axis; compute isotropic RMS gain `S = ‖M‖_F / 2`, max singular value `σ_max` (plus `σ_2..σ_4` and `det(M)`), directional linear gain `G = ‖Mv‖` along `v = δ/‖δ‖` (`δ = z_C(1720) − z_N(1720)`), direction factor `A = G / S`, and linear reconstruction residual `‖Mδ − Δ‖ / ‖Δ‖` at both `C` and `N` base points against B1's same-solver same-resolution difference `Δ`.
  - **Analytical Pure Keplerian Phase-Shear Control**: Exact planar 2-body barycentric Keplerian propagation (`μ = 4π²`) from the identical 4 base states and 64 perturbed states over `20` segments (`Δt = 1..20 H`) to quantify how much finite-time gain `S_Kep`, `σ_max,Kep`, `G_Kep`, `A_Kep` pure orbital period shear alone generates.

---

## 2. Frozen Predictions & Falsifiers (Neon Independent)

### P-B1 · Native Bitwise Integrity & Uncrossed Classification
- **Prediction**: `mode check` passes completely (manifests, `verify_starts.py`, temp-dir `design.py` byte match, `1500` high/low seams, `336+528` zero-error probes, `400` `.cells`, 4/4 native first-segment pilots). All 4 full native `128k` controls match Stage 16 Neon bit-for-bit (`0` ULP); all 16 B1 and 128 B2 paths finish with `0` guards, `0` timeouts, `0` common-check violations, and `0` crossings of `±180°` across all boundary clocks and `64/256`/seg dense observables (right-censored).
- **Falsifier**: Any `≥ 1 bit` native mismatch, guard hit, common-check violation, or `±180°` crossing falsifies P-B1.

### P-B2 · B1 Source-Swap vs Step-Count Attribution at 1720 & 1800
- **Prediction**: For `N96`, both handoff-source swaps (`C vs N`) and step-count changes (`96k vs 128k`) under Neon RK8 remain `< 0.5°` peak canonical gap through `1900` from both `1720` and `1800`. For `C128`, swapping the handoff source (`C vs N` at fixed Neon RK8 & grid) produces a large late-window canonical gap (`> 10°` by `1900` from both `1720` and `1800`, despite `d(1720) = 2.545×10⁻⁶`), exceeding the step-count effect on the `N` source, while orbital-shape differences (`|Δaₚ|`, `‖Δe‖`) remain much smaller than phase differences (`|Δλₚ|`, `|Δθ_can|`).
- **Falsifier**: If `C128` `C vs N` source swap stays `< 1°` to `1900` under Neon RK8, or if `N96` exceeds `1°`, P-B2 is falsified.

### P-B3 · B2 Quality Gates, `S` vs `A` Decomposition & Kepler Shear Control
- **Prediction**:
  1. All 4 `(seed, source)` configurations pass every quality gate at `1740` (`midpoint_ratio ≤ 0.10` on all 4 axes, `max/min ≤ 1.10` across sizes and grids separately for `S` and `G`, and `recon_residual ≤ 0.20` at both `C` and `N`).
  2. Because `N96`'s archived distance actually *contracted* (`0.750×`) on `1720→1740`, we predict **directional alignment `A` plays a major role (`A(C128) / A(N96) > 2.0`)**, while evaluating `S(C128) / S(N96)` cleanly against the frozen `2×` interpretation table (`> 2.0`, `[0.8, 1.25]`, or joint action).
  3. Pure 2-body Keplerian motion over `20` segments (`~310 yr ≈ 1,886` orbits) generates finite-time shear gain `S_Kep ~ O(10³–10⁴)`, comparable to or larger than the full model's `S`.
- **Falsifier**: Any failed quality gate invokes the unresolved/nonlinear classification; `S(C128)/S(N96) > 2.0` with `A(C128)/A(N96) ≤ 2.0` falsifies our `A > 2` prediction in favor of isotropic sensitivity.

### P-B4 · Frozen `2×` Interpretation Table & Boundaries
Adhere strictly to the frozen `2×` interpretation matrix in [`TASK-05-17.en.md`](../../../TASK-05-17.en.md): `S > 2×` supports greater multi-directional RMS response near `C128`; `S ∈ [0.8, 1.25]` with `A > 2×` and passing reconstruction supports directional alignment; both large allows joint contribution with factors listed separately (`G_C128/G_N96 = (S_C128/S_N96)(A_C128/A_N96)`); large solver effects, reversals, or failed reconstruction preserve all counterexamples and unresolved items. Finite-time amplification neither proves long-term chaos nor isolates `10∶2`.

---

## 3. Quality Thresholds, Compute Budget & Failure Handling

- **Frozen Quality Gates**: Midpoint ratio `≤ 0.10` on every axis; `max/min ≤ 1.10` separately across sizes (`10⁻⁸` vs `10⁻⁷`) and grids (`96k` vs `128k`) for both `S` and `G`; linear reconstruction residual `≤ 0.20`; small denominators (`< 10⁻¹²`) flagged as unresolved.
- **Compute Budget**: B1 = `250,880,000` steps (`b1_1720` `161.28M` + `b1_1800` `89.60M`, `~7 min` on 4 cores); B2 = `286,720,000` steps (`b2_96k` `122.88M` + `b2_128k` `163.84M`, `~8 min` on 4 cores); total **`537,600,000` steps** (`~15 min` total wall-clock).
- **Failure Handling**: Halt immediately on `check` or pilot mismatch; preserve partial common valid cutoffs and raw logs on any guard or timeout; no selective reruns.
