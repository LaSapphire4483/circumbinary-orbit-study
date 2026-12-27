# Round 5 Stage 11 Part 2 Preregistration: Fine Timing-Window Structure & Mechanistic Disentanglement of the 17-Day Cliff

- **Timestamp (Perth)**: 2026-12-27 AWST (+0800) (frozen strictly prior to executing any Part 2 integration)
- **Researcher**: Neon (independent lead researcher)
- **Preceding Seals & Precision Basis**: Part 1 blinded verdict sealed in Commit 2 (`79466aa`) and post-seal comparison archived (`postseal_diff_p1_vs_s10.{zh,en}.md`). Per Part 1's precision audit, all Part 2 runs use dual fixed-step grids **`rk8_96k` and `rk8_128k`** (every pre-registered switch knot aligns to exact integer steps on `96k`, `128k`, and `160k` with zero extra binary contraction), plus **`rk8_160k`** verification on the tightest transition bracket. Strictly `V1` Phase 9 (`p09`); `U1–U3` closed and untouched.

## 1. Experimental Design (3 Blocks: 24 Arms + Up to 3-Level Local Bisection)

All arms restart at edge `1300` (`states[70]`) and integrate freely to `1500` (`200` segments), paired against Part 1's unmodified `base` (`1384`).

### Block P2-A: Uniform Fine Timing Scan, Held-Out Validation, and Local Bisection
1. **Primary Uniform Scan (`13` instantaneous steps `w = 0`, spacing `Δm = 0.0005` seg = `2.830 days`)**:
   `m ∈ {0.4970, 0.4975, 0.4980, 0.4985, 0.4990, 0.4995, 0.5000, 0.5005, 0.5010, 0.5015, 0.5020, 0.5025, 0.5030}`
   - Embeds all three Stage 10 clock controls (`0.4970`, `0.5000`, `0.5030`) and spans `33.96 days` (`~0.78` planet orbits, `~4.3` binary orbits, `~300°` of $\psi_{10}$).
2. **Pre-Registered Held-Out Test Set (`4` interleaved timings, frozen prior to running P2-A and scored against P2-A interval predictions)**:
   `m_holdout ∈ {0.49725, 0.49875, 0.50125, 0.50275}` (`1.415 d` off-grid, exact integer steps).
3. **Pre-Registered Local Bisection (`≤ 3` levels = `3` bisection points)**:
   - On the primary converged locked (`>1500`) ↔ crossing transition bracket `[m_L, m_R]` (width `2.830 d`; prioritizing the cliff inside `[0.500, 0.503]` if multiple transitions exist), bisect 3 levels down to:
     - Level 1: `Δm = 0.00025` seg = `1.415 days`
     - Level 2: `Δm = 0.000125` seg = `0.7075 days` (`17.0 hours`)
     - Level 3: `Δm = 0.0000625` seg = `0.3538 days` (`8.5 hours`, exact integer steps on `96k/128k/160k`!)
   - Cross-check both endpoints of the tightest bracket with `rk8_160k` to test whether the cliff remains converged or reaches the FP64 sensitivity floor.

### Block P2-B: Three-Way Mechanistic Controls (`7` Arms)
1. **Multi-Orbit Smooth Controls (`w = 0.02` seg ≈ `113.2 d` ≈ `2.6 P_p`, $\Delta\mathbf{v} \equiv 0$, fast phases averaged)**:
   - `smooth_w002_m0500` `(0.5000, 0.02)` and `smooth_w002_m0503` `(0.5030, 0.02)` — exact same `+16.98 d` midpoint shift with zero velocity jump.
2. **Binary-Orbit Ultra-Short Smooth Controls (`w = 0.002` seg ≈ `11.32 d` ≈ `1.45 P_b` ≈ `0.26 P_p`, $\Delta\mathbf{v} \equiv 0$, localized planetary phase)**:
   - `smooth_w0002_m0500` `(0.5000, 0.002)` and `smooth_w0002_m0503` `(0.5030, 0.002)` — eliminates the discontinuous $\Delta\mathbf{v}$ jump and smooths binary phase while keeping planetary orbital phase localized at `0.500` vs `0.503`.
3. **`±1` Planet-Orbit Recurrence / Counterexample Controls (`Δm = ±0.0075` seg = `±42.45 d` ≈ `±1 P_p`, `w = 0`)**:
   - `step_m04925` (`0.5000 − 0.0075`), `step_m05075` (`0.5000 + 0.0075`), `step_m05105` (`0.5030 + 0.0075`) — tests phase recurrence vs similar-phase / opposite-outcome counterexamples.

### Block P2-C: Exact Short-to-Long Traceability
- For every step arm, evaluate exact pre-switch state and jumps $(\Delta\mathbf{v}, \Delta a, \Delta e, \Delta\varpi_p, \Delta\theta_{\mathrm{out}}, \Delta\psi_{10}, \Delta\psi_{11})$, and extract edge-`1301` and edge-`1303` elements/angles directly from the same long `rk8_128k` trajectories (zero reintegration mismatch).

## 2. Pre-Registered Hypotheses, Falsifiers, and Convergence Rules

- **Per-Point Convergence**: A timing sample is **converged** iff `rk8_96k` and `rk8_128k` agree within `<= 1` segment on `first_cross_edge` (or both remain censored `> 1500`); otherwise flagged **numerically unresolved / boundary-sensitive**.
- **Topology Classification**:
  - **S1 (Single Continuous Locked Interval)**: All converged locked (`>1500`) points in P2-A form one unbroken contiguous interval and `4/4` held-out points match its interval prediction.
  - **S2 (Multiple Disjoint Windows / Alternating Structure)**: At least two converged locked pockets separated by converged crossings, or repeated `> 20`-segment non-monotone swings among converged crossings.
  - **S3 (Isolated Numerically Unresolved Outliers)**: Majority of locked candidates split between `rk8_96k` and `rk8_128k`.
- **Mechanistic Discriminators**:
  - `|T(0.503, 0.02) − T(0.500, 0.02)| <= 3` segs rules out the 17-day slow-epoch shift as the primary driver.
  - Large same-sign separation (`> 30` segs) between `smooth_w0002_m0500` and `smooth_w0002_m0503` shows localized phase-forcing history suffices without $\Delta\mathbf{v}$ discontinuity; collapse of the gap under `w = 0.002` points to the discontinuous $\Delta\mathbf{v}$ impulse / binary-phase kick.
  - Converged opposite outcomes at similar $\psi_{10}$ in `step_m04925 / 05075 / 05105` directly falsify single-phase determinism.

## 3. Compute Budget & Stopping Rules

- **Budget**: `26` primary + `8` held-out + `6` bisection + `2` `rk8_160k` bracket checks + `14` mechanistic controls = at most **`56`** free 200-segment runs (`< 260 s` per wave on 4 cores, resume-cached).
- **Stopping Rules**: Stop local bisection at Level 3 (`0.3538 d` = `8.5 hr`) or immediately if a bisection bracket endpoint splits between `rk8_96k` and `rk8_128k`, reporting that width as the smallest resolvable timescale; halt immediately on any unexpected `NaN` or guard hit.
