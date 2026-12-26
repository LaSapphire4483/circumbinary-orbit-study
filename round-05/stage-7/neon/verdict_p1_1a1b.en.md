# Round 05 Stage 7 (Part 1: 1A + 1B Independent Verdict Report, English Edition, Neon Independent)

- **Version**: `v1.0-r5s7-p1-1a1b-verdict`
- **Local Seal Timestamp (Perth)**: `2026-12-26 21:14 AWST` (UTC+08:00)
- **Pre-Registration Baseline**: Local commit `c383d95` (`seal_p1_prereg.txt` 6/6 SHA-256 verified; zero modifications to sealed files)
- **Synchronized Chinese Edition**: [verdict_p1_1a1b.zh.md](verdict_p1_1a1b.zh.md)
- **Diagnostic Figure**: [fig1_s7_p1_late_unlock_and_whfast_clock.png](figures/fig1_s7_p1_late_unlock_and_whfast_clock.png)

---

## 0. Executive Summary & Separate Gate Verdicts

| Audit Item | Frozen Gate / Criterion | Independent Measurement | Verdict |
| :--- | :--- | :--- | :--- |
| **1A.2 Local Dense Restart** (`coarse_off_12.npz` `states[258]`, seg `1,488 → 1,500`, `19,200` samples) | Same-side unlock at both `tol12` and `tol13`, Hann crossing within `23,129 ± 15.50 yr`, zero guard hits | Both unlock on `+1` side: boundary crossing **`23,121.30 yr`**, Hann crossing **`23,118.19 yr`** (`-10.81 yr` vs `23,129 yr`, inside `±15.50 yr`); `guard_hits = 0`, `e_max = 0.4260 < 0.44`; canonical $\mathbf{p}$ and physical $\dot{\mathbf{q}}$ both circulate monotonically `> +496°` on the same segment | **PASS (local unlock confirmed as genuine)** |
| **1A.1 / 1A.3 Long-Range Arrival** (seg `1,230 → 1,500`, `270` segs, Archives A `coarse` & B `fine`) | Replay unmodified Stage 6 `canonical_11to2_v2.c` + 2-seg smooth ramp + zero-phase-drift fixed-step RK8 driver | Under identical C source & flags, seg `1,231` differs from `coarse_off_12.npz` by only `6.91×10⁻¹¹ AU` (CPU/libm last-bit rounding), which high-$e$ chaos amplifies; **all 14 long-range `off` runs on this VM remain locked through `23,245.27 yr`** (`max |Δθ| = 62°–132°`), while all paired `base` runs unlock at `21,045–21,339 yr` | **PARTIAL / Long-range arrival highly sensitive (local instability is real, but arrival from seg `1,230` before `23,245 yr` is chaos-sensitive)** |
| **1B Gate 1: `WHFast` Direct Step Clock** (`t_counted = sim.steps_done * dt`, `REBOUND 5.2.5`) | 6-pt max abs error `< 10⁻⁶` under both `round_trip` and default CSV parsing | Exactly **`91/250`** `-1` undercounts starting at seg `960` (seg `1,224`: true `steps_done = 151,745,123` vs `n_est = 151,745,122`); 6-pt max err drops from `1.802×10⁻⁴` to **`6.377×10⁻⁸`** (all 250 pts: **`7.872×10⁻⁸`**); bit-identical `.hex()` initial states | **PASS (for direct `sim.steps_done` only; historical Stage 5 `R1` and Stage 6 `R1_v2` `FAIL` verdicts preserved verbatim)** |
| **1B Gate 2: `kepler_ias15_2probe`** | `t_target` 6-pt max abs error `< 10⁻⁶` | 6-pt max **`1.026×10⁻⁸`** (250-pt max **`1.158×10⁻⁸`**) | **PASS** |
| **1B Gate 3: Zero-Interp `s6 vs s30`** | Max rel diff across `780–1,224`, `1,230–1,500`, `0–1,500` `< 10⁻⁴` | Max rel diff across all 5 runs **`9.893×10⁻⁸`** (`p7_ias15` late window `6.82×10⁻¹³`) | **PASS** |

---

## 1. Part 1A Detailed Audit: Very Late Unlock Counterexample

### 1.1 Independent Angle Reconstruction on Raw Stage 6 Archives
[run_s7_p1a_late_unlock.py](src/run_s7_p1a_late_unlock.py) reconstructs $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ directly from raw inertial 4-body Cartesian states `[S1, S2, Outer, Planet]`, unwrapping across segments, centering on the `6,000–12,000 yr` median, and detecting the first `|Δθ| > 180°` after `t = 6,000 yr`:
- Raw `coarse.npz` (`0..1,500`): unlocks at seg `1,360` (`21,075.71 yr`, linear interp `21,061.85 yr`);
- Raw `fine.npz` (`0..1,500`): unlocks at seg `1,359` (`21,060.21 yr`, interp `21,051.20 yr`);
- Cross-review saved `coarse_off_12.npz` (concatenated after `coarse[:1230]`): unlocks at seg `1,492` (**`23,121.30 yr`**, interp `23,117.91 yr`, `e_max = 0.3846`), matching the cross-review report.

### 1.2 Long-Range Paired Replay (`1A.1`) and Switch/Driver Sensitivities (`1A.3`)
Compiled from [p1a_long_range.csv](data/p1a_long_range.csv), [p1a_sensitivity.csv](data/p1a_sensitivity.csv), and [p1a_pair_divergence.csv](data/p1a_pair_divergence.csv):

| Engine / Sensitivity | Archive & Arm | `rtol` | Unlocked? | Unlock Time (`yr`) | `max \|Δθ\|` (`deg`) | `e_max` | Guard Hits | Accept / Reject Steps | `max \|Δλ_b\|` (`rad`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `s6_ref` (unmodified Stage 6 C) | `coarse base` | `1e-12` | ✅ | `21,044.72` | `3,368.7°` | `0.2989` | `0` | — | — |
| `s6_ref` (unmodified Stage 6 C) | `coarse off` | `1e-12` | ❌ | `> 23,245.27` | `120.2°` | `0.3868` | `0` | — | `4.12×10⁻³` |
| `s6_ref` (unmodified Stage 6 C) | `coarse base` | `1e-13` | ✅ | `21,153.20` | `3,514.8°` | `0.3027` | `0` | — | — |
| `s6_ref` (unmodified Stage 6 C) | `coarse off` | `1e-13` | ❌ | `> 23,245.27` | `98.3°` | `0.3940` | `0` | — | `2.12×10⁻³` |
| `s6_nomath` (`-fno-math-errno`) | `coarse off` | `1e-12 / 1e-13` | ❌ / ❌ | `> 23,245.27` | `107.0° / 79.8°` | `0.3649 / 0.3388` | `0 / 0` | — | — |
| `s7_audit` (20D step/guard audit) | `coarse off` | `1e-12` | ❌ | `> 23,245.27` | `131.5°` | `0.3833` | `0` | `8.55M / 174.7k` | `4.08×10⁻³` |
| `s7_audit` (20D step/guard audit) | `coarse off` | `1e-13` | ❌ | `> 23,245.27` | `97.5°` | `0.3330` | `0` | `19.35M / 1.855M` | `2.12×10⁻³` |
| `s6_ref` / `s7_audit` | `fine base` | `1e-12 / 1e-13` | ✅ / ✅ | `21,199.69 / 21,292.67` | `> 3,148°` | `0.2788 / 0.2979` | `0 / 0` | `7.80M / 0` · `10.41M / 1` | — |
| `s6_ref` / `s7_audit` | `fine off` | `1e-12 / 1e-13` | ❌ / ❌ | `> 23,245.27` | `62.4° / 62.4°` | `0.3372 / 0.3354` | `0 / 0` | `8.50M / 171.7k` · `23.05M / 2.533M` | `5.12e-3 / 2.42e-3` |
| `1A.3` 2-seg smooth cosine ramp | `coarse / fine off` | `1e-12 / 1e-13` | All ❌ | `> 23,245.27` | `62°–131°` | `0.310–0.357` | All `0` | `8.18M–19.05M` | `1.9e-3–3.2e-3` |
| `1A.3` Fixed-step RK8 (`h=8e-4 yr`) | `coarse / fine base` | fixed | ✅ / ✅ | `21,075.71 / 21,184.19` | `> 3,100°` | `0.2779 / 0.2788` | `0 / 0` | `5.23M / 0` | **`0.000000`** |
| `1A.3` Fixed-step RK8 (`h=8e-4 yr`) | `coarse / fine off` | fixed | ❌ / ❌ | `> 23,245.27` | `< 110°` | `0.3460 / 0.3504` | `0 / 0` | `5.23M / 0` | **`0.000000`** |

**Two Key Diagnostic Findings**:
1. **Chaotic Long-Range Arrival Sensitivity**: Running unmodified `canonical_11to2_v2.c` with identical flags (`-O3 -march=native -shared -fPIC ... -lm`) yields exact `0.0` initial diff at seg `1,230`, yet by seg `1,231` (`~30,000` adaptive steps) CPU/libm last-bit rounding introduces a `6.91×10⁻¹¹ AU` separation from `coarse_off_12.npz`. Across `270` strongly chaotic high-eccentricity segments, that perturbation determines whether the orbit hits the late `23,121 yr` escape channel before the `23,245 yr` horizon. Crucially, even with zero binary phase drift (`fixed_driver` RK8, `max |Δλ_b| = 0.000000 rad`) or a 2-segment smooth switch ramp, removing `[11:2](2)` still delays unlock by **`> 2,092–2,200 yr`** beyond `base`.
2. **20D Variational Finite-Difference Step Rejections at `rtol=1e-13`**: While `base` and 16D runs incur `0–1` rejected steps, 20D `off` at `rtol=1e-13` incurs `1.85M–2.53M` rejections (`~10%`) because the 20D variational Jacobian uses `h = 1e-7` central differences on `grad H_{11:2}`, creating tiny error-controller chatter and `2–5×10⁻³ rad` binary phase drift. Consequently, Part 2 multi-phase runs use **clean 16D physical integration** (`use_var_20d=0`), eliminating variational FD chatter completely.

### 1.3 Local Dense Restart (`1A.2`: seg `1,488 → 1,500`, `19,200` Samples)
Restarting from `coarse_off_12.npz` `states[258]` (`t = 23,059.31 yr`) at `1,600` pts/seg ([p1a_local_dense.csv](data/p1a_local_dense.csv)):
- **Exact Local Replication**: Both `tol12` and `tol13` unlock on the `+1` side at segment `1,492` (**`23,121.30 yr`**) with continuous Hann-weighted co-rotating eccentricity-vector crossing at **`23,118.19 yr`** (`-10.81 yr` vs `23,129 yr`, well within the frozen `±15.50 yr` gate; `tol12` vs `tol13` agreement `< 0.01 yr`), circulating monotonically past `+489°` (`tol12`) and `+622°` (`tol13`).
- **Zero Guard Hits**: `guard_hits = 0`, `e_p ∈ [0.2509, 0.4260] < 0.44`, `a_p ∈ [0.2916, 0.3527] AU`.
- **Canonical Momentum $\mathbf{p}$ vs Physical Velocity $\dot{\mathbf{q}} = \mathbf{p} + \partial H_{11:2}/\partial\mathbf{p}$**: Near high-eccentricity pericenter (`e_p ≈ 0.406`), steeper high-order Hansen derivatives produce a zero-mean oscillatory offset (`-2.91°` to `+3.77°` at segment boundaries; transient peak `6.00° / 6.35°`, `|Δe|` peak `0.0498`, median `0.0048`), yet both canonical and physical angles circulate past `+496°` (`+496.45°` vs `+497.70°` at seg `1,500`) and unlock on the exact same segment.

**Separated Part 1A Verdict**:
- **Local unlock mechanism**: **CONFIRMED (PASS)** — once reaching the seg `1,488` high-$e$ corridor, the trajectory genuinely unlocks even with `[11:2](2)` removed; any prior wording claiming *permanent* locking on Phase 7 is revised to *strong unlock delay (`> 2,000 yr`)* rather than absolute immunity.
- **Long-range arrival from seg `1,230`**: **CHAOS-SENSITIVE (PARTIAL)** — arrival at that exit channel before `23,245 yr` is sensitive to `10⁻¹¹ AU` micro-perturbations, motivating two-tolerance and censoring-aware bounds in Part 2.

---

## 2. Part 1B Detailed Audit: Direct WHFast Integer Step Count (`sim.steps_done`)

### 2.1 Historical Records Preserved & Path-Fix Note
- **Stage 5 `R1`**: Preserved verbatim as **`FAIL`** (`2.67×10⁻⁴` max error on `t_target`; linear interpolation on `s30` at `1,224`).
- **Stage 6 `R1_v2`**: Preserved verbatim as **`FAIL`** (`1.802×10⁻⁴` max error because `round(sim.t/dt)` undercounted steps). Zero Stage 6 files modified.
- **Non-algorithmic path fix**: Sealed [run_s7_p1b_whfast_steps.py](src/run_s7_p1b_whfast_steps.py) completed all 5 REBOUND runs and wrote both 250-checkpoint CSVs before hitting a typo in the Stage 5 historical JSON filename. To keep `seal_p1_prereg.txt` 100% intact, we kept it untouched and ran [run_s7_p1b_whfast_steps_v2.py](src/run_s7_p1b_whfast_steps_v2.py) (path fix only) to produce the complete summary tables.

### 2.2 All 250 Checkpoints & Six Highlighted Checkpoints
From [p1b_whfast_250checkpoints_rt.csv](data/p1b_whfast_250checkpoints_rt.csv), [p1b_six_checkpoints.csv](data/p1b_six_checkpoints.csv), and [p1b_summary.json](data/p1b_summary.json):
- **CSV Float Parity**: In `pandas 3.1.2`, `float_precision='round_trip'` and default parsing yield bit-identical `.hex()` initial states: `p_rel_x = 0x1.337b769cef66cp-2`, `p_rel_y = 0x1.9ab19c0c324ccp-5`, `p_rel_vx = -0x1.97d2b06ad6cc9p+0`, `p_rel_vy = 0x1.6acb1a6b50350p+3`.
- **Exact Undercount Audit**: Exactly **`91/250`** six-segment checkpoints (every checkpoint from seg `960` to `1,500` inclusive) exhibit `delta_N = round(sim.t/dt) - sim.steps_done = -1` (zero `+1` or other deviations), caused by float64 accumulation drift in `sim.t` crossing `-0.5*dt` after `~1.19×10⁸` steps.

| Segment | `t_target` (`yr`) | `sim.t` (`yr`) | `n_est` | True `steps_done` | `ΔN` | `err(t_target)` | `err(sim.t)` | `err(t_est)` | **`err(t_counted)`** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `390` | `6,043.770169` | `6,043.770251` | `48,350,162` | `48,350,162` | `0` | `9.06×10⁻⁵` | `8.92×10⁻⁷` | `3.94×10⁻⁸` | **`3.94×10⁻⁸`** |
| `774` | `11,994.559258` | `11,994.559343` | `95,956,475` | `95,956,475` | `0` | `9.40×10⁻⁵` | `2.53×10⁻⁵` | `6.38×10⁻⁸` | **`6.38×10⁻⁸`** |
| `780` | `12,087.540337` | `12,087.540342` | `96,700,323` | `96,700,323` | `0` | `2.46×10⁻⁵` | `2.12×10⁻⁵` | `6.16×10⁻⁸` | **`6.16×10⁻⁸`** |
| `1,224` | `18,968.140221` | `18,968.140269` | `151,745,122` | **`151,745,123`** | **`-1`** | `2.21×10⁻⁴` | `1.53×10⁻⁴` | `1.80×10⁻⁴` | **`3.40×10⁻⁸`** |
| `1,230` | `19,061.121301` | `19,061.121393` | `152,488,971` | `152,488,972` | `-1` | `2.67×10⁻⁴` | `1.44×10⁻⁴` | `1.67×10⁻⁴` | **`4.96×10⁻⁸`** |
| `1,500` | `23,245.269879` | `23,245.269973` | `185,962,160` | `185,962,161` | `-1` | `2.06×10⁻⁴` | `1.27×10⁻⁴` | `1.05×10⁻⁴` | **`1.56×10⁻⁸`** |
| **6-pt Max** | — | — | — | — | `3 × (-1)` | `2.67×10⁻⁴` | `1.53×10⁻⁴` | `1.80×10⁻⁴` | **`6.38×10⁻⁸` (PASS)** |
| **250-pt Max** | — | — | — | — | `91 × (-1)` | `3.56×10⁻⁴` | `2.29×10⁻⁴` | `1.91×10⁻⁴` | **`7.87×10⁻⁸` (PASS)** |

### 2.3 Independent Controls & Zero-Interpolation `s6 vs s30` Invariance ([p1b_reset_invariance.csv](data/p1b_reset_invariance.csv))
- `kepler_ias15_rt`: 6-pt max err **`1.026×10⁻⁸`**, 250-pt max err **`1.158×10⁻⁸`** (`< 10⁻⁶`, **PASS**).
- Zero-interpolation pre-reset `s6 vs s30` max rel diff across `780–1,224`, `1,230–1,500`, `0–1,500`: `9.89×10⁻⁸` (`kepler_whfast`), `1.44×10⁻⁸` (`kepler_ias15`), `1.72×10⁻⁸` (`static_ias15`), `6.35×10⁻¹⁰` (`p7_ias15`) — all `< 10⁻⁴` (**PASS**).

---

## 3. Part 1 Local Seal Declaration

All Part 1 verdicts, raw segment-boundary states (`data/p1a_states/*.npz`), CSV/JSON artifacts, and figure files are sealed locally in `seal_p1_final.txt` prior to initiating Part 2 (independent multi-phase study on `V1` phases with `U1–U3` strictly untouched).
