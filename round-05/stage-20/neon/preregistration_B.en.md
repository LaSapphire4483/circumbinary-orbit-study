# Round 05 Stage 20 Part B Preregistration (Trough Formation Mechanism, Removal Strength Sweep & Two-Path Decomposition)

- **Timestamp (Perth time)**: `2026-12-30T20:56:00+08:00`
- **Prior Seal**: Part A independent verification, bilingual Stage 18/19 corrections, and verdict are sealed in `seal_A_final.txt` (commit `d905cb5`). Part B is designed and executed independently with zero access to Codex's Stage 20 code, predictions, numbers, or verdicts prior to both final seals.
- **Scope & Common Inputs**: Strictly `V1` Phase 9 (`p09`), `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr), shared inputs `03c5ec7dd45c99016064a73cfc2daa178d007b94` (`states.bin` rows `0, 33, 66, 99`, original `t, n, α`, direct unit vector `v`). History (`C128` / `N96`), provider (`C` / `N`), and implementation (`Neon`) are tagged separately. Position and momentum scales: `0.3` and `2π/√0.3`. `U1–U3` strictly isolated; all writes solely under `round-05/stage-20/neon/`.

---

## 1. Numerical Kernel, 24-Run Matrix & Coupled Two-Path Propagator

- **Integrator (`src/rk8_s20.c`)**: Independent **13-stage explicit 8th-order Fehlberg 7/8-type Runge–Kutta** (`binary64`), full canonical L20 derivatives with exact 4-tangent forward-mode AD (`Dual4`) Hessians, Kahan final step updates cleared each segment, `ep_double` at every RK stage, high anchor words at segment boundaries, compiled with `-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`.
- **Mandatory Full 5-Guard Stage Enforcement**: Checked at **every RK stage** for every active planet state: (1) finite state & background; (2) prograde canonical angular momentum `h = qx·py − qy·px > 0`; (3) `0 < a < 5 AU`; (4) `e ≤ 0.44` (implying `u ≤ 0.1936 < S8_U_MAX`); (5) `r_bin / (2a) ≤ 0.21`. Any hit halts the run cleanly and records the failure reason and common valid cutoff.
- **24 Standalone Variational Runs**: 4 centers (`C128_C, C128_N, N96_C, N96_N`) × 2 step counts (`96,000`, `128,000` steps/seg) × 3 removal strengths (`λ = 0, 0.5, 1`, where `λ = 0` is `Y` and `λ = 1` is `Y−10`). The specified `11∶2` term is always removed (`dw11 = -1`); the specified `10∶2` term is removed with weight `−λ · r(u)` where on segment 0 `u = (i + c_s)/nstep`, `r(u) = 0` for `u ≤ 0.45`, `(1 − cos(π(u − 0.45)/0.10))/2` on `[0.45, 0.55]`, and `1` thereafter (and `1` on segments `≥ 1`). Base state `y`, normalized variational matrix `M`, and independent column `D` are propagated together; 21 boundaries and `256` right endpoints per segment are saved, and both endpoint models (`λ = 0, 1`) are verified bit-for-bit against Neon's archived Stage 19 arrays.
- **B1 High-Cadence Sampling (`Y, N96`, providers `C` & `N`, `96k` & `128k`)**:
  - Common **`32,000`/seg** grid on closed `[1729, 1731]` (integer strides `3` on `96k` and `4` on `128k`, strictly nesting `6,400`/seg at stride `5`), saving lossless float64 `(y, A, B, D)`;
  - **Every native step** on **`[1729.23, 1729.29]`** and **`[1729.95, 1730.01]`** (all four boundary epochs fall on exact integer step indices at both `96k` and `128k`), saving lossless `(y, A, B, D)` and exact scalar sequences `G = ‖D‖, d = a₁ − b₁, L = d², Q = a₁ b₁ ‖Â + B̂‖², ‖A+B‖² − G²`; all equality, neighbor, and spacing logic uses integer indices.
- **B2 Coupled Two-Path Variational Propagator (`run_twopath_rk8_s20`, 80 coupled ODEs, 8 runs = 4 centers × 2 grids)**:
  - Simultaneously propagates `(z₀, M₀, D₀)` (`λ = 0`), `(z₁, M₁, D₁)` (`λ = 1`), and 8 independent 4-vectors `(E_r, P_r)` (`r ∈ {0, 1}, s = 1 − r, U ∈ {A, B}`) from zero initial condition using identical RK stages and Kahan compensation:
    - `dE_r/dt = J_s(z_s) E_r + [J_1(z_r) − J_0(z_r)] U_r`
    - `dP_r/dt = J_s(z_s) P_r + [J_s(z_1) − J_s(z_0)] U_r`
  - `E_r` and `P_r` are integrated **strictly independently** (never inferred by subtraction). Signed projections onto `Δln‖U‖` and their `A − B` difference yield `Δq_E, Δq_P`.

---

## 2. Falsifiable Quantitative Predictions & Refutation Criteria

| ID | Preregistered Quantitative Prediction | Scoring Convention & Effect Size | Refutation Criterion (Falsified If Observed) |
|---|---|---|---|
| **P-B1 (B1 Trough Formation & ~41-Day Offset Mechanism)** | On `Y, N96`, both the common `32,000`/seg grid and native fine steps **retain** the ~41-day offset on `N96_N` (`35–47` days after the equal-length bracket on both `96k` and `128k`, interior global minimum within `≤ 2` `32,000`-grid points and `≤ 1%` depth across grids), while `N96_C` stays near zero lag (`|lag| < 5` days). Mechanistically, the ~41-day offset on `N96_N` is a **two-trough ranking switch** (separated by a strict intervening peak `≥ 1%` above the higher of the two minima: at equal length `L = d²` vanishes while angular term `Q` is elevated; ~41 days later orbital-phase advance drops `Q` into a deeper trough so `L + Q` undercuts the equal-length trough) | Common gates: interior min, `32,000`-grid `Δk ≤ 2`, rel depth `≤ 1%`, both grids `35–47` days; separation gate: strict intervening peak `≥ 1%` above higher min on both grids and native steps | Falsified if (a) `N96_N` lag leaves `[35, 47]` days at `32,000`/seg or native steps on either grid, or grids fail convergence; OR (b) no strict intervening peak `≥ 1%` above the higher minimum exists between the equal-length-adjacent trough and the global minimum (indicating a single shifted trough instead of a two-trough ranking switch) |
| **P-B2 (B2 Strength `λ = 0, 0.5, 1` Nonlinearity)** | On primary targets `1740` and `(1735, 1740]`: (1) `q(0.5) = ln(a₁/b₁)` lies strictly **between** `q(0)` and `q(1)` on all 4 centers, while showing clear nonlinearity on `N96` (`|q(0.5) − [q(0)+q(1)]/2| / |q(1) − q(0)| ≥ 0.05`); (2) at `λ = 0.5`, `N96` already breaks `ρ ≤ 0.02` (`ρ(0.5) > 0.02`) while keeping `proj²(T), proj²(N) ≥ 0.90`, whereas `C128` retains both `ρ ≤ 0.02` and `proj² ≥ 0.90` | Primary: `1740` and `(1735, 1740]` separately; diagnostics: all edges including `1730` and full `5,120`; `ρ ≤ 0.02` and `proj² ≥ 0.90` scored separately | Falsified if on any qualified center (a) `q(0.5)` overshoots outside `[q(0), q(1)]`; (b) `N96` relative midpoint deviation `< 0.05`; or (c) `N96` remains `ρ ≤ 0.02` at `λ = 0.5` or `C128` breaks `ρ ≤ 0.02` at `λ = 0.5` |
| **P-B3 (B2 Two-Path Decomposition `E` vs `P` Dominance)** | Between `λ = 0` and `λ = 1`, both paths (`r = 0, 1`) pass vector and scalar closure far below `10⁻⁴` and satisfy cross-grid agreement. On **`N96`** (`1740` and `(1735, 1740]`, `|Δq| ≫ 0.001`), driven by the `~2.4–2.5` accumulated base-orbit shift, **orbit-change `P` dominates explicit field change `E` on BOTH paths** (`|Δq_P| ≥ 2 |Δq_E|` and `sign(Δq_P) = sign(Δq)`); on **`C128`**, `|Δq_P| > |Δq_E|` as well, though cancellation or path dependence may prevent strict `2×` same-sign dominance on both paths | Common gates: vector & scalar closure `≤ 10⁻⁴`, cross-grid diff `≤ max(10⁻⁴, 0.1|val_128k|)`; at `|Δq| ≥ 0.001` declare dominance only if both paths give `≥ 2×` and same sign as `Δq`, else mixed / path dependent / small / unresolved | Falsified if on `N96` (a) `E` dominates `P` on both paths; (b) either path fails `|Δq_P| ≥ 2|Δq_E|` with same sign (yielding mixed or path-dependent); or (c) any closure residual `> 10⁻⁴` |

---

## 3. Pre-Flight Tolerances, Common Gates, Stopping Rules & Budget

- **Pre-Flight Tolerances (frozen once before execution using exact binary64 / RK8 bounds — zero post-hoc relaxations)**:
  1. Ephemeris: `200 + 400` `.cells` SHA-256 exact, both seams (`anchors.bin`, `finer.bin`) `0` byte diff, `336 + 528` probes max abs diff `0.0`;
  2. Local `Dual4` AD vs 4th-order CD (`4 centers × 4 (λ, r(u))` settings): `h = 1e-4` `< 1e-11`, `1e-5` `< 1e-10`, `1e-6` `< 1e-9`, `1e-7` `< 1e-8`; local symplecticity `< 1e-13`; explicit difference identity `‖(J_1 − J_0) − J_10‖ / ‖J_10‖ < 1e-13`;
  3. Pure 2-body Kepler RK8 variational control (20 segments at production `n = 96,000` vs analytic complex-step STM): `max_y_norm_err < 1e-9`, `max_M_rel_err < 1e-8`;
  4. Zero-switch control (`λ₀ = λ₁ = 0` in coupled kernel): `‖E_r‖ = 0`, `‖P_r‖ = 0` (`< 1e-15`);
  5. 1-segment pilot (`n = 96,000`, all 4 centers): `λ = 0` vs Stage 19 `Y` and `λ = 1` vs Stage 19 `Y−10` bitwise zero diff (`0` bit diffs), `0` stage-guard hits (all 5 guards active); coupled 1-seg vector & scalar closure `< 1e-10`, `symp1 < 1e-7`, `col_rel < 1e-8`.
- **Common Task Gates (separate from private predictions)**: Denominators `> 10⁻¹²`; `‖D − Mv‖/‖D‖ ≤ 0.01`; `96k` vs `128k` relative `D` diff `≤ 0.10` with matching classifications; interior global min within `≤ 2` `32,000`-grid points and `≤ 1%` depth; `E + P` vector residual `≤ 10⁻⁴`, scalar closure `≤ 10⁻⁴`, cross-grid signed contribution diff `≤ max(10⁻⁴, 0.1|val_128k|)`. Any failure keeps raw readings and marks `unresolved`.
- **Stopping Rules & Compute Budget**:
  - Any pre-flight failure halts execution before launching production waves; any production guard trigger or timeout preserves the common valid cutoff and logs the failure.
  - Budget: 4 CPU workers in waves (`preflight` `< 1 min`, `96k` 12 standalone + 4 coupled runs `~4–5 min`, `128k` 12 standalone + 4 coupled runs `~5–6 min`, `analyze` `< 1 min`), total wall cap `25 min`, disk cap `120 MB`.
- **Frozen Files (covered by `seal_B_prereg.txt`)**:
  - `round-05/stage-20/neon/preregistration_B.zh.md`
  - `round-05/stage-20/neon/preregistration_B.en.md`
  - `round-05/stage-20/neon/src/rk8_s20.c`
  - `round-05/stage-20/neon/src/run_s20_b.py`
