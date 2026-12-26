# Round 05 Stage 5 | Revised Preregistered Research Protocol (English, Neon Independent)

- **Version**: `v1.0-r5s5-neon-prereg`
- **Freeze Timestamp (Perth)**: 2026-12-26 13:26 AWST (UTC+08:00)
- **Chinese Version**: [preregistration.zh.md](preregistration.zh.md)
- **Phase 7 Dispute Table**: [dispute_table.en.md](dispute_table.en.md) (recomputed from raw Stage 4 archives)
- **Literature Audit**: [literature.en.md](literature.en.md)
- **Brief & Shared Baseline**: [TASK-05-05.en.md](../../../TASK-05-05.en.md) (baseline `0302fcb97f15dfad965246e7454f45154f9d6356`)
- **Independence & Scoring Rule**: This protocol, dispute table, literature audit, and all Stage 5 scripts are sealed locally in Commit 1 before any new numerical runs. Original Stage 4 and revised Stage 5 criteria are scored strictly separately. Phase 7 replays are replications; Phases 0 and 15 already have partial public WHFast data and are explicitly non-blind cross-phase extensions. Reserved unseen systems `U1–U3` remain completely untouched.

---

## 1. Rationale for Revisions

1. **Kick-Consistent Observational Copies & Reference-Frame Reconciliation**: Stage 4's `22 yr` observational copies omitted scheduled `15.50 yr` binary contractions, and inertial-frame 20-yr averaging (~2.5 apsidal precessions) attenuated evection-locked apsidal rotation by `~8×`. Stage 5 applies ALL scheduled contractions in observational copies, pairs kick-on vs. kick-off bursts on Phase 7 to quantify missed-kick bias directly, and computes **both** inertial-frame and **outer-companion co-rotating** ($\phi_{\mathrm{rot}} = \phi_p - \lambda_{\mathrm{out}}$) matched-azimuth geometry.
2. **Dual Regular Controls & Exact Shared Segment Windows**: Benchmark against both **analytic Kepler propagation** (exact Kepler equation + complex-step tangent map) and the **four-body system without contraction (`static`, `tau_ab = ∞`)**, reporting original windows first and exact shared segment-boundary windows **`780–1,224`**, **`1,230–1,500`**, and **`0–1,500`** with actual durations, cumulative log stretches, and control errors.
3. **Crossed Physical-Start × Solver-Accuracy Matrix**: Replace Stage 4's single-shadow realization check (`N=1`) with a crossed **`4 physical starts (δx₀ ∈ {0, +1e-10, −1e-10, +2e-10} AU) × 3 solver resolutions (WHFast dt, WHFast dt/2, IAS15 ε=1e-9)`** matrix (+ `IAS15 ε=1e-11` anchors at `dx₀ = 0, +1e-10 AU`) to decompose numerical vs. realization scatter via paired distributions.

---

## 2. Fixed Setup, Normalization, and Shared Forcing

- **Fixed Physics**: Exact archived Cartesian starts (`v1_16phase_initial_states.csv`), `v1_calibration.json` (`m_1=m_2=0.5 M_sun`, `m_p=0`, `m_out=0.03 M_sun`, `a_out=4.0 AU`, `1,500` uniform binary homothety segments, `t_end = 23245.269879 yr`), units `AU / yr / M_sun / rad`.
- **Normalization & Direction**: $L_0 = 0.2999893525\,\mathrm{AU}$, $V_0 = \sqrt{G\cdot 1.0/L_0} = 11.47198137\,\mathrm{AU/yr}$, initial perturbation strictly along `x`: $(L_0, 0, 0, 0)$.
- **Rescaling Map & Shared Forcing**: Variational probes share the identical 3-body massive driver (`S1, S2, Outer`); `_apply_binary_homothety` rescales only the binary relative vector about its conserved barycenter ($\mathbf{J}_{\mathrm{kick}}|_{\mathrm{planet}} = \mathbf{I}_4$, asserted to `0.0` at every kick). Unreset `±10⁻¹⁰ AU` trajectories are integrated separately.
- **Two Reset Intervals**: `6 seg` (`92.98 yr`) and `30 seg` (`464.91 yr`), recording exact unreset instantaneous cumulative log stretch at exact segment boundaries `390, 774, 780, 1224, 1230, 1500`.

---

## 3. Budgeted Batch Plan (4 CPU Cores)

- **Hard Wall-Clock Cap**: `26.0 min`; **Stopping Margin**: `3.0 min` (do not launch new batches beyond `23.0 min` elapsed; document any deferred items).

### Batch 2 (`run_s5_part2_p7_verification.py`, est. `~13.5 min`) — Phase 7 Controls, Missed-Kick Audit & Crossed Matrix
1. **Dual Controls & Numerical Checks (2A)**: Analytic Kepler + complex-step tangent vs. numerical `IAS15` & `WHFast dt` variational Kepler; four-body **static** control (`IAS15` variational `s6/s30`, unreset `ref/±1e-10 AU`, and cancellation-free `δ₀ ∈ {10⁻⁷, 10⁻⁸}` FD check).
2. **Kick-Consistent Geometry & Missed-Kick Audit (2B)**: Unreset `ref, ±1e-10 AU` (`IAS15 ε=1e-9` & `WHFast dt`) with kick-consistent observational bursts across 34 checkpoints plus paired kick-on vs. kick-off bursts on `[18k, 21.5k]` yr.
3. **Crossed `4 Starts × 3 Solvers` + `IAS15 ε=1e-11` Matrix (2C)**: `14` variational runs (`s6 + s30` on `dx₀=0`, `s6` on shadows) reporting exact `780–1,224`, `1,230–1,500`, and `0–1,500` paired distributions and variance decomposition.

### Batch 3 (`run_s5_part3_p0_p15_ias15.py`, est. `~6.8 min`, Gate-Triggered) — Phases 0 & 15 `IAS15` Extension
- Executed **only if** Batch 2 passes `R1 + R2` below and remaining budget `> 4.0 min`: `IAS15 (ε=1e-9)` variational (`s6 + s30`) + unreset `ref, ±1e-10 AU` with kick-consistent dual-frame geometry on `phase_idx = 0` and `15`, paired against existing Stage 4 `WHFast dt` runs.

---

## 4. Revised Criteria, Tolerances, and Falsifiers (Scored Separately from Stage 4)

- **R1 (Numerical Self-Checks)**: (1) Numerical vs. analytic Kepler variational cum-log error `< 10⁻⁴`, rate error `< 10⁻⁶ yr⁻¹`; (2) `max_kick_j_err == 0.0`, `max_star_var == 0.0`; (3) `s6` vs `s30` reset-interval relative diff `< 1%` on `780–1,224`, `1,230–1,500`, `0–1,500`. **Falsifier**: Any failure halts extension to Phases 0 & 15.
- **R2 (Phase 7 Excess Growth & Crossed Variance Decomposition)**:
  1. All 14 migrating runs in the crossed matrix exceed BOTH analytic Kepler and static 4-body controls by `> 10×` (`780–1,224`) and `> 100×` (`1,230–1,500`).
  2. **Variance Decomposition Falsifier**: Compare within-solver across-start std $\sigma_{\mathrm{real}}$ vs. within-start across-solver std $\sigma_{\mathrm{num}}$ (plus paired distributions). Realization-variance dominance/parity requires $\sigma_{\mathrm{real}}/\sigma_{\mathrm{num}} \ge 1.0$ and `IAS15 10⁻⁹ vs 10⁻¹¹` paired differences within the same-solver physical-start distribution; if $\sigma_{\mathrm{num}} > 2\sigma_{\mathrm{real}}$, realization-variance dominance is **falsified**.
- **R3 (Revised Kick-Consistent & Dual-Frame Geometry)**: Report position `D ≥ 0.1 AU`, rotating-frame `Δr_geom,rot/a_p ≥ 1%`, inertial `‖Δē‖ > 0.005`, and outer unlock separately. **Missed-kick flag**: `> 10%` shift or any `B1/B2` flip at `20,998 yr` flags Stage 4 missed-kick bias. **Control falsifier**: Any `≥ 1%` crossing on analytic Kepler or static 4-body invalidates the geometry threshold.
- **R4 (Phases 0 & 15 `IAS15` Extension)**: `IAS15` variational growth exceeds both controls by `> 10× / > 100×` and agrees with exploratory `WHFast dt` within the Phase 7 crossed paired spread; `±10⁻¹⁰ AU` shadows show position crossing before rotating-frame geometry crossing well above the static control.
