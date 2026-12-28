# Round 05 Stage 14 Part B Preregistration (Neon Independent Compensated 10:2 × 11:2 Factorial)

- **Prerequisite Seal**: Part A first independent verdict sealed locally at `b286dbbb02d2f29a8aca0bf608e69a11dd6d9e4b` (`seal_A_final.txt` SHA-256: `418fa8c4fcc8bcce7ef66136ce3c22bb8ea4f6eaae4ce710bac5db3ff5efd09b`).
- **Scope & Isolation**: Strictly limited to V1 Phase 9 (`p09`); **`U1–U3` remain strictly isolated**; no post-selection of phase or step grid.

---

## 1. Experimental Design (Matched 2 × 2 Factorial × 2 Grids = 8 Compensated Paths)

| Arm | 10:2 (`k=10, m=8`) | 11:2 (`k=11, m=9`) | `dw10` | `dw11` |
|---|---|---|---:|---:|
| `full` | keep | keep | `0.0` | `0.0` |
| `drop10` | remove | keep | `-1.0` | `0.0` |
| `drop11` | keep | remove | `0.0` | `-1.0` |
| `both` | remove | remove | `-1.0` | `-1.0` |

- **Common Start & Ephemeris**: All four arms start from original gravity `states[70]` at edge `1300` (`round-05/stage-12/codex/inputs/p2_p09_L20_w11_1000_tol13.npz`, verified bit-for-bit against Neon Stage 8) spliced to identical pre-`1300` history (never the intervened `1301` handoff). Ephemeris pinned at `round-05/stage-12/shared/` (`0001785`), `ep_double` at every internal RK stage, official `anchors.bin` high words at boundaries, binary contraction included.
- **Synchronous Smooth Ramp**: Both selected harmonics fade synchronously in segment `1300` from `0.45H` to `0.55H` (`left = 9N/20`, `span = N/10`), removed fraction `0` before, `(1 − cos(πu))/2` during, and `1` after. For `both`, derivatives of `10:2` and `11:2` in position and momentum are evaluated at the identical RK stage state and summed.
- **Integrator & Compensation**: Neon's explicit 13-stage RK8 (`binary64`, [`factorial_rk8_s14b.c`](src/factorial_rk8_s14b.c)) on `96,000` and `128,000` steps/segment (`8` paths total, including freshly integrated compensated `full`). Kahan compensation is applied only to the final 4-component update at every step across all 4 arms and cleared at each segment start; fast-math and FP contraction are disabled. Continuous propagation over `200` segments (`1300 → 1500` or last complete boundary before a uniform guard) with `64` evenly spaced samples/segment including the right endpoint; never reset the planet.
- **Uniform Guards**: Evaluated identically across all 4 arms (including `full`): `bit 1` (non-finite state), `bit 2` (`inv_a <= 0.2`, i.e., `a >= 5 AU` or unbound), `bit 4` (`u = e^2 >= 0.25`, i.e., `e >= 0.5`). Record exact reasons, step counts, censoring, and timeouts.

---

## 2. Justified Verification Tolerances

| Check | Tolerance | Justification |
|---|---|---|
| `MANIFEST.sha256`, `200 .cells`, `336×12 probes.csv` | `0` (exact hex match) | Confirms exact ephemeris and compiled evaluator fidelity. |
| Zero-intervention identity (`dw10=0, dw11=0`) | `0.0` (exact) | Guarantees zero spurious perturbation in `full`. |
| Single vs combined linear vector-field superposition | Relative error `< 1e-12` | Sum of individual fields at identical stage state up to binary64 rounding. |
| Central finite-difference gradients (`eps=1e-7`) for `k=10 (m=8)` & `k=11 (m=9)` + phase check | Gradient rel. err `< 1e-7`; phase err `< 1e-12 rad` | Optimal binary64 central-FD truncation/roundoff balance (`~1e-9`–`1e-8`); catches any index, power, or sign defect. |
| Sample-by-sample agreement of `drop10` & `full` vs Stage 12 Neon K archives | `0.0` (bitwise match across `201` edges & `12,800` dense samples) | Exact FP operation order, ramp, and per-segment Kahan preserved; any non-zero difference is located and retained. |

---

## 3. Preregistered Predictions, Interaction Regimes & Falsifiers (Frozen Pre-Run)

On each grid, denote `F = T(full)`, `X = T(drop10)`, `Y = T(drop11)`, `D = T(both)`. Removing `10:2` gives `X − F` and `D − Y`; removing `11:2` gives `Y − F` and `D − X` (positive = later); interaction `I = D − X − Y + F` (positive = joint removal later than additive):

1. **H1 (Baseline Fidelity & Internal Grid Consistency)**: `F = 1384 (-1)` and `X = 1423 (-1)` (`X − F = +39` segments / `+604.38 yr`) match Stage 12 Neon K bit-for-bit on both grids; `Y` and `D` are compared across `96k` and `128k` and across all 4 clocks (`raw`, `med3`, `persist3`, `phys_raw`), retaining any discordance, returns, or censoring verbatim.
2. **H2 (Single-Removal Direction of `11:2`)**: Quantitatively test whether full synchronous removal of `11:2` alone (`Y − F`) advances (`< 0`), delays (`> 0`), or leaves unchanged (`|Y − F| <= 1`) the crossing relative to `full` (`1384`).
3. **H3 (Three Competition Regimes & Falsifier)**:
   - *Opposite single effects*: `(X − F)(Y − F) < 0`.
   - *Conditional sign reversal*: `(X − F)(D − Y) < 0` or `(Y − F)(D − X) < 0`.
   - *Nonadditivity alone*: Same signs across conditional slices with `|I| > 2` segments (no-missed-pulse sampling-resolution benchmark, kept strictly distinct from numerical integration error).
   - *Falsifier*: If `|I| <= 2` segments across all 4 clocks and both grids with no opposite single effects and no conditional sign reversal, then `10:2` and `11:2` act nearly additively on `T` under this setup.
4. **H4 (Pre-Crossing Trajectory & Harmonic Diagnostics)**: Track `θ_X − θ_F`, `θ_Y − θ_F`, `θ_D − θ_F`, and `I_θ(s)` before the earliest crossing, plus `10:2` and `11:2` envelope strengths (`~e^8` vs `~e^9`) and formal phases on the common window, explicitly stating sampling, aliasing, and small-`e` limits and never inferring capture, overlap, direct energy exchange, or long-term stability from `T` or `I` alone.

---

## 4. Compute Budget & Stopping Rules

- **Budget**: `run_96k` (4 cores, `~170 s`) and `run_128k` (4 cores, `~225 s`), well below the `600 s` command cap, with resume caching.
- **Stopping Rule**: Stop immediately once all 8 trajectories finish `200` segments or hit a uniform guard; retain all discordant, censored, or returned outcomes without post-selection.
