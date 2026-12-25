# Round 05 Stage 3 | Independent Dispute-Verification Preregistration Protocol (English, Neon)

- **Protocol Version**: `v1.0-r5s3-neon-prereg`
- **Freeze Timestamp (Perth Time)**: 2026-12-25 21:38 AWST (UTC+08:00)
- **Shared Baseline Commit**: `1f7931ede54d0733a30119cff8d757476959a58a` (exchanged Stage 2 archive & cross-review; brief commit `99cfc36`)
- **Synchronized Chinese Version**: [preregistration.zh.md](preregistration.zh.md)
- **Prerequisite Literature Audit**: [literature.en.md](literature.en.md)

---

## 1. Prior-Exposure Disclosure, Independence Boundary, and Verification Stance

1. **Prior Exposure**: Both teams have exchanged Stage 2 outputs and the [cross-review](../../stage-2/cross-review/review.en.md). Known facts include 48/48 primary label agreement at `4.0 AU` (`M0: 0/16`, `M2: 16/16`, `M4: 0/16` sustained) across the same 16 **paired** phases (not 32 independent samples), and Codex's challenges regarding `S2-I2-2` Condition 3, `S2-I2-1`, `V1 p=7 cadence_4x`, single-spike replacement, `4.3 AU` raw winding aliasing, and `4.0 AU` late-angle timing.
2. **Definition-First Implementation**: Prior to freezing this protocol and our Stage 3 scripts, **Codex's review scripts (`verify.py`, `peak.py`, `angles.py`, `zoom.py`) have NOT been inspected**. Every test is implemented strictly from the physical and mathematical definitions in [TASK-05-03.en.md](../../../TASK-05-03.en.md) first, and only compared row-by-row against Codex CSVs afterward.
3. **Adversarial Verification Stance**: Actively attempt to falsify both Neon's prior interpretations and Codex's counter-interpretations, issuing an explicit **Agree**, **Disagree**, or **Insufficient Evidence / Open** ruling for every item. Preserve all historical files untouched; keep thresholds and phase IDs fixed; restrict work to the existing `4.0 AU` and `4.3 AU` systems.

---

## 2. Competing Explanations, Quantitative Criteria, and Failure Handling (Tasks A–D)

### Task A: Verbatim Rescoring of `4.3 AU` Evidence

- **Competing Explanations**:
  - `A-H1 (Codex audit holds)`: `S2-I2-2` Condition 3 triggered verbatim; `S2-I2-1a` exceeds `0.003 rad/yr` when the `1.57 yr` window is included (with 3 estimators missing); `S2-I2-1b` original `λ_b0 = 0°` rematches failed `3/3` so the paired test is open; the 4-phase sweep did not hold `C_J` fixed.
  - `A-H2 (Original report stands)`: Recalculated CSV quantities refute these claims.
- **Rules**: Score verbatim against [Stage 2 protocol lines 88–91](../../stage-2/neon/preregistration.zh.md#L88-L91) without retroactive editing. If a criterion conflated distinct physical claims (static turnover vs. migration libration vs. evection unlocking), preserve the original score and propose a separate revised criterion. Report `i2_part1_state_replay.csv` ranges both across all 4 windows and across the 3 long windows (`100, 288, 1000 yr`), identify missing `1.57 yr` estimators, check all three `λ_b0 = 0°` rematches (marking original paired test *Open/Inconclusive* if unmatched, separating `45°/135°`), and audit exact `C_J`, `a_g`, `R_g`, and `e_free` spreads in `i2_part3_psi_phase_sweep.csv`.

### Task B: Separating Contraction Segmentation from Output Sampling at `4.0 AU` (`p=7` primary, `p=0, 15` controls)

- **Competing Explanations**:
  - `B-H1 (Pure sampling artifact)`: Holding contraction times fixed, changing output cadence (`501` vs. `2001` pts) flips `p=7`.
  - `B-H2 (Pure kick-schedule numerical sensitivity without chaos)`: Changing contraction segmentation (`1500` vs. `2000` segments) flips `p=7`, but under a fixed `1500`-segment schedule an infinitesimal perturbation ($\delta x_0 = \pm 10^{-10}\,\mathrm{AU}$) exhibits no exponential divergence ($|\delta r(t_{\mathrm{end}})| < 10^{-4}\,\mathrm{AU}$, identical label).
  - `B-H3 (Independently evidenced separatrix chaos)`: Flip originates from contraction segmentation (not sampling) **AND** under strictly fixed `1500` segments and identical `WHFast` step, $\delta x_0 = \pm 10^{-10}\,\mathrm{AU}$ grows exponentially by $> 10^6\times$ (shifting unlock timing or flipping label), corroborated by `IAS15` and `WHFast dt/2` repeats on `p=7`.
- **Procedure**:
  1. Subsample existing 2,001-point `v1_conv_p{0,7,15}_cadence_4x.npz` every 4th point (501 pts retaining both endpoints) and rescore with Round 04 classifier.
  2. Integrate `1500`-segment and `2000`-segment schedules once each (`WHFast dt = 1.25e-4`) using **non-intrusive observation via `sim.copy()`** so extra observations NEVER alter contraction times, step sequence, or integrator state (verified to `< 10⁻¹⁴` against zero-observation runs, with exact contraction update counts logged), then subsample offline for a clean `2 × 2` comparison (`{1500, 2000} × {501, 2001}`).
  3. Run `IAS15 (ε=1e-9)` and `WHFast dt/2 (6.25e-5)` on `p=7` (for both `1500` and `2000` schedules), plus $\delta x_0 = \pm 10^{-10}\,\mathrm{AU}$ shadow-orbit chaos tests on `p=7, 0, 15` (fixed `1500` schedule).
  4. Report raw endpoints, verbatim `S2-V1-2` rescoring (`3%` target, `5%` falsification line using original smoothing), and matched-physical-window (`~186 yr`: `5` pts at `501` vs. `17` pts at `2001`) unpadded vector-mean AND scalar `mean(e)` relative differences.

### Task C: Single-Spike (`a_b = 0.09693725094615752 AU, e = 0.225`) Sensitivity Test

- **Competing Explanations**:
  - `C-H1 (Codex reproduction holds)`: Replacing only this single knot via `linear_e2`, `linear_ab`, or `flat_e020` still yields `16/16` sustained captures in `M2` for all 4 sets—refuting Neon's Stage 2 overstatement that this spike alone maintains lock while quantifying its eccentricity shift.
  - `C-H2 (Divergence)`: Independent runs disagree with `cross-review/peak.csv`, requiring first-divergence localization.
- **Procedure**: Run `4 × 16 = 64` frozen `M2` trajectories from `v1_2d_surface.csv`, reporting substituted knot values, `e = 0.25` calibration residual, labels, peaks, endpoints, late angular spans, and `(a_b, e²)` cell visits; compare row-by-row with `peak.csv` (tolerance `10⁻⁶`). Treat all substitutions strictly as sensitivity tests, not physical ground truth.

### Task D: Concomitant Phenomenon vs. Direct Causality of 11:2

- **D1 (`4.3 AU p=0` Aliasing & Nonsingular Mean-Angle Winding)**: Fix contraction times, sample `2,800–3,100 yr` densely (`Δt = 0.002 yr`, `IAS15 ε=1e-9`), subsample offline at `0.04, 0.02, 0.01, 0.005, 0.002 yr`, compare raw `unwrap(ψ)` winding counts, and compute mean angles via Gaussian-smoothed `(e cos ϖ, e sin ϖ)` and detrended unwrapped longitudes (`σ ∈ {0.1, 0.2, 0.4} yr`, `2 yr` edge trim → `[2802, 3098] yr`). Log low-$e$ (`e < 0.002`) singularities, reversals, and min 50-yr spans; compare on matched window with `zoom.csv`. Score winding convergence separately from sustained libration.
- **D2 (`4.0 AU p=0, 7, 15` Late Inner/Outer Timing)**: Pre-specify Neon event definitions prior to inspecting `angles.py`: non-intrusive `Δt = 0.01 yr` over `t ∈ [19000, 23245.3] yr` (fixed `1500` kicks, plus `p=7 IAS15` and `p=15 2000`-kick check); Gaussian smoothing `σ ∈ {0.12, 0.25, 0.50} yr`; $t_{\psi,\mathrm{turn}}$ = first `t ≥ 19,500 yr` where rolling `50/100 yr` $\Delta\psi/\Delta t$ crosses from positive to negative for `≥ 100 yr`; $t_{\theta,\mathrm{unlock}}$ = first `t ≥ 19,500 yr` where $\theta_{\mathrm{mean}}$ departs `> 180°` from `[19000, 20000] yr` libration center (plus `> 360°` and 100-yr bin `> 180°` drop matching `windows.csv`). Audit sensitivity of the `~800 yr` lag at `p=15`.
- **D3 (Isolated Causal Control vs. Open Verdict)**:
  - **Static-slice matched-$C_J$ control**: Test Codex's `C_J`-drift critique on Stage 2 `Part 3B` by holding exact `C_J` constant (`ΔC_J < 10⁻⁷`) across 4 binary phases (`0°, 45°, 90°, 135°`) at `0.099606 AU` vs. `0.1008` and `0.0984 AU` (`e = 0.175, 0.20`).
  - **Full 4-body migration causality**: Because Cartesian point-mass gravity inseparably couples all Fourier harmonics, attenuating 11:2 alone while retaining all other terms and matched long-term elements is not currently available without a validated canonical Fourier-filtered disturbing potential; document the exact missing control and explicitly leave `4.0 AU` migration causality **Open / Undetermined**.

---

## 3. Compute Budget, Priority Order, and Stopping Rules

- **Free Hardware**: 4-core `Intel Xeon Platinum 8581C`.
- **Priority Order & Estimates**: Task A (`< 0.1 min`) → Task B (`~7.0 min`) → Task C (`< 0.1 min`) → Task D (`~3.3 min`) → Figures & reports (`~1.0 min`). Estimated total `~11.5 min`.
- **Hard Cap & Margin**: **`20.0 min`** hard cap with **`3.0 min`** stopping margin (halt lower-priority tasks at `17.0 min`, logging any unrun cases explicitly; never alter phases or thresholds).
