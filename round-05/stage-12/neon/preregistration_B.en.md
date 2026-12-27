# Round 5 Stage 12 · Part B Preregistration (Neon Independent)

**Prior seal**: Part A bilingual first verdict sealed locally at commit `203f32a71ed6c59b6d950d22fc7138d782fe5f85` (`seal_A_final.txt` SHA-256: `06375c831c1fe168574e0c649514c6f8dd4a617239c10b7e9f69011456f86e21`).  
**Shared background baseline**: `round-05/stage-12/shared/` (commit `0001785`); production `anchors.bin` SHA-256 verified as `93cb90f83ad87dcb386016f766df70b208c6ca5754fffc52ea50197de9b9bdf9`; all 15 manifest entries, 200 polynomial blocks (`cells.sha256`), and 336 `probes.csv` checks verified OK.  
**Isolation**: V1 `p09` only; `U1–U3` strictly closed; `round-05/stage-12/shared/` and earlier archives untouched; prior Stage 11 readings (`1423`, `1477`, censored) are explicitly NOT targets for Part B.

---

## 1. Core Scientific Questions & Strategy

With the binary and outer companion motion prescribed identically via `ep_double` (completely eliminating solver-specific massive-body drift):
1. **Can numerical integration of the massless planet alone (ordinary vs Kahan compensation, explicit RK8 vs implicit symplectic Gauss–Legendre, step-size choice) still produce opposite directions, shifted crossing edges, or censored outcomes?**
2. Holding the `ep_double` background input strictly fixed, if we upgrade ONLY the planet arithmetic from 53-bit `double` to **80-bit `long double` (64-bit mantissa)** and **128-bit `__float128` (113-bit mantissa)**, does the planet trajectory converge across step sizes and word lengths to a single reference path?
3. In a strictly segregated control evaluating the same 200 polynomial blocks via `ep_extended` (~`4.3e-16 AU` tighter background evaluation), does background evaluation precision itself alter the outcome? What is the planet's finite-time Lyapunov timescale $T_L$ on the prescribed background?

---

## 2. Mandatory Pre-Run Consistency Gate (`--mode check`)

1. Compile `src/planet_ephem_s12b.c` using the exact shared flags (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -lquadmath -lm`) and verify ALL **336 rows × 12 fields = 4,032 hexadecimal binary64 values** in `probes.csv` via our own `libplanet_ephem_s12b.so::probe_ep_double` with **0 bit mismatch**.
2. Verify `anchors.bin` edge-1300 high words match `states[70, :3]` bitwise and that `ep_double(grid_1300, 0, 0, 96000)` matches post-opening-contraction `anchors[1]` high words (confirming zero extra contraction).
3. Never integrate the three massive bodies; score all edges by combining official `anchors.bin` high words `q64` with the continuously evolved inertial planet state. Segregate any branch failing consistency checks.

---

## 3. Four-Tier Experimental Matrix (32 Independent 4D Planet Runs)

### 3.1 Tier 1 — Common Minimum Matrix + Step Refinement (`ep_double`, `rk8_d`, 12 runs)
- `base` (unmodified gravity, `dw10 = 0`): `96k`, `128k` × (`ordinary`, `kahan`) (4 runs).
- `w10` (`m = 0.50, w = 0.10` standard cosine ramp, `dw10 = -1`): `96k`, `128k`, `160k`, `192k` × (`ordinary`, `kahan`) (8 runs).
- Kahan compensation applies only to the planet's final position/momentum update per step and resets each segment.

### 3.2 Tier 2 — Independent Symplectic Solver Family (`ep_double`, `gl6_d`, 6 runs)
- **3-stage 6th-order Symplectic Implicit Gauss–Legendre IRK (`gl6_d`)**, iterated to fixed-point convergence per Hairer, McLachlan & Razakarivony (2008) ($\max|\Delta Z| \le 10^{-16}$ or non-decreasing increment, max 16 iterations):
  - `base`: `128k` × (`ordinary`, `kahan`) (2 runs).
  - `w10`: `96k`, `128k` × (`ordinary`, `kahan`) (4 runs).

### 3.3 Tier 3 — Planet Word-Length Upgrade on IDENTICAL `ep_double` Background (6 runs)
- Keep every internal stage background evaluation strictly on official `ep_double` while upgrading only planet arithmetic, stages, and Hansen $H_{10, L20}$ evaluation:
  - `rk8_ld` (80-bit `long double`, 64-bit mantissa, $\varepsilon = 1.084\times10^{-19}$): `base 128k`, `w10` `96k / 128k / 160k` (4 runs).
  - `rk8_q128` (128-bit `__float128`, 113-bit mantissa, $\varepsilon = 1.926\times10^{-34}$): `w10` `96k / 128k` (2 runs).

### 3.4 Tier 4 — Strictly Segregated Controls (8 runs, kept separate from `ep_double` table)
- **Tier 4a (Altered background evaluation precision, `ep_extended`, 4 runs)**: `rk8_ld` with `ep_extended` (`hi + lo` long-double polynomial evaluation) on `base 128k` and `w10` `96k / 128k / 160k`, testing whether the `~4.3e-16 AU` evaluation rounding itself shifts the decision.
- **Tier 4b (ULP initial perturbation & FTLE probe, 4 runs)**: On `w10` `rk8_ld + ep_extended 128k`, perturb $x_p(1300)$ by $\delta x_0 \in \{-10^{-15}, +10^{-15}, -10^{-13}, +10^{-13}\}\ \mathrm{AU}$ to measure exponential divergence and effective Lyapunov time $T_L$.

---

## 4. Hypotheses, Falsifiers & Evaluation Discipline

- **H-B1 (`base` stability)**: `base` is expected to yield a consistent negative crossing (within $\le 1$ segment) across all `ep_double` and `ep_extended` solvers; any divergence $> 1$ segment or sign flip on `base` triggers an immediate interpolation/implementation audit.
- **H-B2 (`w10` planet-only sensitivity on prescribed background)**:
  - **Outcome P1**: In `double` precision, `ordinary` vs `kahan` or `rk8_d` vs `gl6_d` on identical `ep_double` may still diverge beyond `10°–90°` and produce distinct crossing edges, opposite signs, or censoring.
  - **Outcome P2**: If `rk8_ld` (`96k/128k/160k`) and `rk8_q128` (`96k/128k`) converge within `< 1°` across edges `1300..1500` on `ep_double`, they establish a high-precision reference for the `ep_double` ODE, directly quantifying each `double` solver's true planet integration error; conversely, if even `rk8_q128` diverges between `96k` and `128k` on `ep_double`, then `ep_double`'s own `~10^-16` evaluation rounding suffices to split the separatrix (which Tier 4a's `ep_extended` step-size convergence directly tests!).
- **Strict discipline**: Compare edges `1301`, `1303`, and every subsequent edge; record first `|Δ(Δθ)|` over `1°`, `10°`, `90°`; compare only matched-input, common-cutoff pairs; **never use majority voting**, **never equate censoring with permanent stability**, and **never claim ground truth or unique root cause without a converged higher-precision reference**.

---

## 5. Budget & Stopping Rules

- 32 total 4D planet integrations (4 cores in parallel, ~4–8 min total wall time, resume-cached per tier, 500 s hard timeout per batch).
- Archive full edge states (`201×4`), dense within-segment samples (`12,800×4`), fine segment-0 samples (`3,201×4`), exact step counts, and guard telemetry; preserve any guard stop or physical escape verbatim.
