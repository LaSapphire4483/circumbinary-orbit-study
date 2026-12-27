# Stage 10 Part 2 Preregistration: Independent Midpoint ($m$) vs Duration ($w$) Decomposition of the Edge-1300 Reversal

- **Timestamp (Perth)**: 2026-12-27 AWST (+0800) (frozen strictly prior to executing any Part 2 computation)
- **Researcher**: Neon (independent lead researcher)
- **Reading & Blinding Disclosure**: Blinded Part 1 verdict was sealed locally in Commit 2 (`c0af7102dd3afdba772fdba5d9f8d5469c091575`), after which `round-05/stage-9/cross-review/review.zh.md` and `bridges.csv` were unblinded and compared (`postseal_diff_p1_vs_s9.{zh,en}.md`). No other files in `round-05/stage-9/codex/` were read; Codex's Stage 10 work remains strictly isolated. Known Stage 9 endpoints: `(0,0)` crosses at `1377`, `(0.5,1)` crosses at `1390`, paired baseline crosses in `1384–1387`.
- **Scope & Seal Boundary**: Strictly `V1` Phase 9 (`p09`) only; `U1–U3` remain sealed and untouched. All outputs written inside `round-05/stage-10/neon/`.

## 1. Shared Inputs & 10-Arm Experimental Matrix

- **Shared Initial State**: Joined `pre1230_own_p09.npz` + `p2_p09_L20_w11_1000_tol13.npz` (`a254c6f`), starting from global edge `1300` (`states[70]`, $t_{1300} \approx 20145.90056$ yr), freely integrated for `200` segments to edge `1500` (`~3,099.37 yr`) or the last valid edge preceding the first numerical guard (`guard_hits > 0`).
- **Physics & Harmonic Specification**: `AU`, yr, $M_\odot$, $L = 20$, original binary contraction schedule (`tau_ab`), and canonical intervention modifying **ONLY `10:2`** (retaining `11:2` and `12:2` at full `1.0`).
- **Removal Function**: Let $m$ be the removal midpoint relative to `1300` and $w$ be the duration (both in segments, $H \approx 15.4968466$ yr):
  - $w = 0$: Instantaneous switch from `0` to `1` (`dw10_eff = -1`) at $t_m = t_{1300} + m H$, aligned strictly to exact RK step boundaries, preserving continuity of $(\mathbf{q}, \mathbf{p})$ with zero extra binary homothety contraction, while recording the exact physical velocity jump $\Delta\mathbf{v} = \partial H_{\mathrm{mod}}/\partial \mathbf{p}|_{t_m}$.
  - $w > 0$: Smooth half-cosine removal $f(u) = (1-\cos(\pi u))/2$ on $[t_{1300}+(m-w/2)H,\, t_{1300}+(m+w/2)H]$ (`0` before, `1` after), with start/end knots aligned strictly to exact RK step boundaries.
- **Primary Matrix (`10 arms × 3 independent numerical settings = 30 long free runs`)**:
  1. `base`: unmodified gravity (`10:2` retained)
  2. Instantaneous steps ($w = 0$, 5 arms): `m ∈ {0, 0.25, 0.5, 0.75, 1.0}`
  3. Half-segment fades ($w = 0.5$, 3 arms): `m ∈ {0.25, 0.5, 0.75}`
  4. Stage 9 one-segment fade ($w = 1.0$, 1 arm): `m = 0.5`
  - **Three Numerical Settings (run on every arm)**:
    - `tol12`: adaptive RKF7(8), `rtol = 1e-12, atol = 1e-14` (`sub = 1`)
    - `tol13`: adaptive RKF7(8), `rtol = 1e-13, atol = 1e-15` (`sub = 1`)
    - `rk8_64k`: fixed-step RK8, exact `64,000` steps/segment (`sub = 1`; all quarter-segment knots land on exact multiples of `16,000` steps)
- **Dense Switch-Window Diagnostics (`10 arms × 2 high-precision settings + 1 pre-switch segment`)**:
  - Integrate `[1300, 1303]` (`3` segments, `sub = 16,000` pts/seg, `dt = 0.3538 d`) under `tol13` and `rk8_64k`, plus baseline `[1299, 1300]` from `states[69]` (`sub = 16,000`), recording canonical & physical-velocity outer angles, inner angles $\psi_{10}, \psi_{11}$, eccentricity $e$, semi-major axis $a$, and physical velocity continuously before and after switching.

## 2. Pre-Registered Predictions & Falsification Criteria

Let $T(m, w)$ be the first global edge after `6000 yr` where the unwrapped outer angle $2(\varpi_p - \lambda_{\mathrm{out}})$ deviates strictly beyond $\pm 180^\circ$ from its `6000–12000 yr` median reference (also recording direction, first of 3 consecutive crossing edges, all return edges, physical-velocity outer angle, valid cutoff, and guard count). Define the `m = 0.5` path decomposition:
$$\Delta_{\mathrm{tot}} = T(0.5, 1) - T(0, 0) = \underbrace{[T(0.5, 0) - T(0, 0)]}_{\Delta_{\mathrm{mid}}\text{ (midpoint shift)}} + \underbrace{[T(0.5, 1) - T(0.5, 0)]}_{\Delta_{\mathrm{dur}}\text{ (matched-midpoint duration)}}$$
and the three matched-midpoint half-segment contrasts $\delta_{\mathrm{dur}}(m) = T(m, 0.5) - T(m, 0)$ for $m \in \{0.25, 0.5, 0.75\}$.

1. **Endpoint Replication (P0)**: `(0,0)` replicates `1377`, `(0.5,1)` replicates `1390`, paired `base` falls in `1384–1387`, zero guards across all 3 settings. Any $\ge 1$-segment discrepancy is preserved verbatim and diagnosed.
2. **Working Hypothesis (Leaning Toward H3: Mixed / Phase- & Path-Dependent)**:
   - Because 1 segment spans ~`80` planet orbits and ~`430` binary orbits, and instantaneous steps inject a $\psi_{10}(t_m)$-dependent velocity jump $\Delta\mathbf{v}$, we expect `T(m, 0)` across `m ∈ {0, 0.25, 0.5, 0.75, 1}` to exhibit **non-monotone structure**, and the `m = 0.5` decomposition to be path-dependent rather than governed by a single clean monotone epoch or duration law.
3. **Quantitative Criteria That Would Falsify H3 or Confirm Single-Factor Laws**:
   - **Confirm H1 (Clean Midpoint Dominance)**: Across all 3 settings, $|\Delta_{\mathrm{mid}}| / (|\Delta_{\mathrm{mid}}| + |\Delta_{\mathrm{dur}}|) \ge 0.75$ with the same sign as $\Delta_{\mathrm{tot}}$, roughly monotone $T(m,0)$, AND $|\delta_{\mathrm{dur}}(m)| \le 3$ segments at all three midpoints $m \in \{0.25, 0.5, 0.75\}$.
   - **Confirm H2 (Clean Duration Dominance)**: Across all 3 settings, $|\Delta_{\mathrm{dur}}| / (|\Delta_{\mathrm{mid}}| + |\Delta_{\mathrm{dur}}|) \ge 0.75$ with the same sign as $\Delta_{\mathrm{tot}}$, AND $\delta_{\mathrm{dur}}(m) \ge +3$ segments at all three midpoints $m \in \{0.25, 0.5, 0.75\}$.
   - **Confirm H3 (Non-Separable / Phase- or Path-Dependent)**: $T(m,0)$ shows a $> 3$-segment non-monotone reversal across $m \in \{0, 0.25, 0.5, 0.75, 1\}$, OR $\delta_{\mathrm{dur}}(m)$ reverses sign across $m \in \{0.25, 0.5, 0.75\}$, OR $\Delta_{\mathrm{mid}}$ and $\Delta_{\mathrm{dur}}$ cancel / split comparably (`25%–75%` each).
   - **Resolution-Sensitive / Inconclusive**: Any arm whose `tol13` and `rk8_64k` crossing edges differ by $> 3$ segments is explicitly flagged as resolution-sensitive / inconclusive.

## 3. Conditional Budgeted Follow-Up Probes

If the primary matrix exhibits EITHER:
1. Strong matched-midpoint separation ($|\delta_{\mathrm{dur}}(m)| \ge 4$ segments at $\ge 2$ midpoints); OR
2. Sharp non-monotone jumps in `T(m, 0)` between quarter-segment midpoints ($\ge 8$ segments between adjacent $m$);

we pre-register **at most 12** targeted follow-up runs (`tol13` and `rk8_64k`):
- **Micro-Phase Probe (fast orbital phase vs slow epoch)**: Instantaneous steps at $m = 0.5 + \delta m$ with $\delta m \in \{-0.006, -0.003, +0.003, +0.006\}$ segments (~$\pm 0.25, \pm 0.5$ planet orbits; slow epoch virtually unchanged while $\psi_{10}$ flips by $\sim\pi$).
- **Short-Duration Ramp Probe (impulse $\Delta\mathbf{v}$ vs multi-orbit history)**: Fixed midpoint $m = 0.5$ with $w \in \{0.02, 0.10\}$ segments (~`1.6` and `8` planet orbits; zero velocity discontinuity but minimal forcing duration).

## 4. Unit Checks, Budget, and Stopping Rules

- **Mandatory Pre-Run Unit Tests**:
  1. Seam diff at `1300`: `0.0` state diff and `0.0` time diff.
  2. Stage 9 consistency: `(0, 0)` and `(0.5, 1)` match archived Stage 9 `tol13` trajectories to `< 1e-14`.
  3. Zero extra binary contraction: binary separation $d_{\mathrm{bin}}(1301)$ matches unmodified `base` to `< 1e-15` AU across all within-segment knot arms.
  4. Endpoint continuity: `(m=1.0, w=0)` from `1300` matches an instantaneous switch started from `base`'s edge-`1301` state over `1301..1320` to `< 1e-14`.
- **Wall-Clock Budget**: Primary `30` runs (`200` segs) + `21` dense switch-window runs (`1–3` segs) `< 260 s`; optional conditional probes (`≤ 12` runs) `< 120 s`. Resume-cached per arm, `< 260 s` per command.
- **Stopping Rules**: Halt immediately if any unit check fails, unexpected `NaN`/divergence occurs, or the conditional probe budget is reached; retain all guards, returns, and counterexamples.
