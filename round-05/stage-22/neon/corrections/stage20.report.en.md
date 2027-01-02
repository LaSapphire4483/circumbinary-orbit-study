# Round 05 Stage 20 (Neon Independent) Final Report (Stage 22 Revised Corrected Edition)

> **Correction Notice**: Revised in Stage 22 Part A atop the Stage 21 corrected edition to fix the swapped `N96` provider `a₁` values on line 23 and the rounded `C128` `ρ` upper bound (see [stage21_stage20_errata.en.md](stage21_stage20_errata.en.md) and [stage20_report_line_diffs.csv](stage20_report_line_diffs.csv)). All prior archived editions remain read-only.

> **Timestamp (Perth time)**: `2026-12-30T21:29:00+08:00`
> **Scope & Isolation Statement**: Strictly confined to `V1` Phase 9 (`p09`), shared `1720` centers (`stage-18/shared/states.bin` rows `0, 33, 66, 99`, original `t, n, α`, direct unit vector `v`), and window `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr = `5660.223215591691` d/seg). History (`C128/N96`), provider (`C/N`), and implementation (`Neon`) are tagged separately; evidence layers (`archived_rescore`, `native_replay`, `new_experiment`) are strictly separated. `U1–U3` remain strictly isolated; prior archives are read-only; all writes are under `round-05/stage-20/neon/`. Executed in strict sealed sequence — **Part A prereg (`412e734`) → Part A verdict & corrections (`d905cb5`) → Part B prereg (`fcedc5c`) → Part B runs, analysis, figures & final seal** — with zero access to Codex's Stage 20 work.

---

## 1. Executive Summary & Core Findings

### 1.1 Part A: Archived Evidence Audit & Bilingual Report Corrections (Sealed in [verdict_A.en.md](../../../stage-20/neon/verdict_A.en.md) / `d905cb5`)
- **`archived_rescore`**: Independently recomputed `Y, N96` (`C/N × 96k/128k`) directly from raw Stage 19 Codex and Neon `.npz` arrays on closed `[1729, 1731]` at `64, 256, 1280, 6400`/seg: matches `B_dips.csv` (`32/32`) and `posthoc_minima.csv` (`8/8`) with **`Δt = 0, max |ΔG| = 0.000e+00`**. Independently confirmed `N96 · N`'s minimum at `1729.2653125` lags its equal-length bracket `1729.25796875–1729.258125` by **`40.68–41.57` days** (neighbor-extended `39.80–42.45` days, uncensored), while `N96 · C`'s minimum at `1729.981875` starts its bracket (`-0.88–0.00` days, uncensored) — completely distinct from the **`11.1044`-yr** (`0.7165625`-seg) inter-provider gap.
- **`native_replay`**: Unmodified `stage-19/neon/src/rk8_var_s19.c` replayed all four Neon `Y, N96` runs from `1720` to `1740` with `0` guards and **`total_diff_bits = 0`** across all 9 arrays ([data/a1_neon_native_replay.csv](../../../stage-20/neon/data/a1_neon_native_replay.csv)).
- **Sections 5–6 Corrections ([corrections/](../../../stage-20/neon/corrections/))**: Fixed 20 swapped Codex `stats` rows ([corrections/a_telemetry_fixed.csv](../../../stage-20/neon/corrections/a_telemetry_fixed.csv)); withdrew the Stage 19 Section 3.2 `≤ 0.1%` claim at `1740` vs `‖D‖` (Neon `N96 128k` max `0.1017%`, both grids `0.2745%`; Codex both grids `3.8601%`, [corrections/b1_1740_fd_vs_D_fixed.csv](../../../stage-20/neon/corrections/b1_1740_fd_vs_D_fixed.csv)); tabulated all 8 intervention ratios under both `‖D‖` and `‖A+B‖` (max diff `1.83e-5`, `0.0` vs `gain_definition.csv`, [corrections/b3_intervention_ratios_fixed.csv](../../../stage-20/neon/corrections/b3_intervention_ratios_fixed.csv)); restored all `85/88` untruncated `Y−10 C128` departures/re-entries with both residence duration formulas and censoring ([corrections/b2_timing_rho002_fixed.csv](../../../stage-20/neon/corrections/b2_timing_rho002_fixed.csv)); proved via exact rational Butcher tree audit (`200/200` order 1–8 exact, order 9 fails) that the tableau is a **13-stage Fehlberg 7/8-type 8th-order** method ([corrections/rk8_tableau_order_audit.csv](../../../stage-20/neon/corrections/rk8_tableau_order_audit.csv)); scored all 7 Stage 19 preflight commits against both original (`8` failures, flagged as protocol deviation) and amended limits ([corrections/preflight_threshold_audit.csv](../../../stage-20/neon/corrections/preflight_threshold_audit.csv)); delivered full corrected bilingual Stage 19 reports and updated Stage 18 corrections with **`140/140` relative links verified OK (`0` broken)** ([corrections/link_audit.csv](../../../stage-20/neon/corrections/link_audit.csv)).

### 1.2 Part B Core Scientific Findings (`new_experiment`: `24` Standalone + `8` Coupled 80-ODE Runs All Qualified)
1. **B1 (Why Do Equal-Length and Minimum Response Separate by ~41 Days?) — Orbital-Phase Two-Trough Ranking Switch with a `+219.25%` Intervening Peak (`P-B1` CONFIRMED)**:
   - On both the common `32,000`/seg grid (`dk = 0` between `96k` and `128k`, rel depth diff `≤ 4.82e-8`, exact nesting of `6,400`/seg) and native fine steps (`0.059 / 0.044` d/step), **`N96 · N`'s ~41-day offset is robustly retained**: `41.39–41.57` days at `32,000`/seg and **`41.390–41.435` days** at `128k` native steps (neighbor range `41.346–41.479` days, uncensored; both grids well inside `35–47` days).
   - Decomposition (`L = d²`, `Q = a₁b₁‖Â + B̂‖²`, algebraic identity `|L + Q − ‖A+B‖²| ≤ 9.1e-15`): Near `N96 · N`'s equal-length crossing (`1729.258016`), a shallow local trough forms (`1729.258047`, `G = 0.00038738`, planet `+8.45` days after apoapsis `r = 0.367 AU`, `L ≈ 0` while `Q = 1.500e-7` provides `99.94%` of `G²`). As the planet approaches periapsis (`1729.261422`, `−3.27` days before periapsis, `r = 0.225 AU`), `a₁, b₁` double and `L` surges to `1.513e-6`, producing a towering strict **intervening peak `G_peak = 0.00123671` (`+219.25%` above the higher trough, 219× the `1%` separation gate)**. Then **`41.26` days after the near trough** (`1729.265336`, `−11.59` days before the next apoapsis, `r = 0.350 AU`, `293.6°` orbital sweep), `Q = 3.508e-8` drops **`4.27×` lower** than at the equal-length trough so `L + Q = 9.246e-8` (`62.1% L + 37.9% Q`) undercuts the first trough, forming the global minimum **`G_min = 0.00030411`**. On `N96 · C`, `Q = 6.80e-8` is already low at equal length, so the global minimum coincides directly with the equal-length crossing (`-0.044–0.000` days at `128k` native, no ranking switch).
2. **B2 Strength Sweep (`λ = 0, 0.5, 1`) — Strong Concave Nonlinearity in `q = ln(a₁/b₁)` with `77.7%–94.0%` of the Shift Already Realized at `λ = 0.5` (`P-B2` CONFIRMED)**:
   - Across all 4 centers, both step counts, and both primary windows (`1740` and `(1735, 1740]`), `q(0.5)` lies strictly between `q(0)` and `q(1)` with large positive midpoint deviation: at `1740`, `λ = 0.5` already reaches **`77.7%`** of `Δq` on `C128` (`mid_dev = +0.003447`, `27.7%` of `|Δq|`) and **`82.2%`** on `N96` (`mid_dev = +0.08035`, `32.2%`); on `(1735, 1740]`, it reaches **`94.0%`** (`C128`) and **`83.6%`** (`N96`).
   - Channel-level amplitude trends differ across histories: on `C128` at `1740` both `a₁, b₁` dip at `λ = 0.5` before rising at `λ = 1` (e.g., `C128 · C`: `a₁ = 769.6 → 668.8 → 1261.0`), whereas on `N96` at `1740` **`a₁` increases monotonically** (`N96 · C`: `37.956 → 39.416 → 64.651`; `N96 · N`: `37.956 → 39.414 → 64.650`) and only `b₁` dips (both dip on `N96` in `late`), while `q(λ)` and `ρ(λ)` increase monotonically across all primary windows. At `λ = 0.5`, `N96` already breaks `ρ ≤ 0.02` (`ρ = 0.1110–0.1131`) while retaining `proj² ≥ 0.9975`, whereas `C128` preserves both `ρ ≤ 0.01744 < 0.02` at `λ = 0.5` (`≤ 0.01782` across all three arms; `0.0174` was a 4-decimal approximation) and `proj² ≥ 0.9969`.
3. **B2 Two-Path Decomposition (`E_r` vs `P_r`, `r = 0, 1`) — `P-B3` DECISIVELY FALSIFIED by Within-Path Opposing-Sign Cancellation (`94.45%–99.99%`) and Path-Dependent Reversals (`10/16` Simultaneous Reversals at `128k`; `16/16` Cells `mixed`)**:
   - Independent integration of all 8 coupled 80-ODE runs passes every closure and cross-grid gate by 3–5 orders of magnitude (vector closure `≤ 4.94e-7 ≪ 10⁻⁴`, scalar closure `≤ 3.72e-7 ≪ 10⁻⁴`, cross-grid diff `≤ 1.31e-4`).
   - Yet individual vector norms `‖E_r‖, ‖P_r‖` explode to `2.8×10⁵ – 1.3×10⁷` (`~10⁴×` larger than `‖U₁ − U₀‖`) and cancel with opposite signs within each path (reaching `99.8%–99.99%` on `N96`, but only **`94.45%`** projected cancellation on `C128 · C` at `1740, r = 1` and `96.14%` on `C128 · N`, NOT universally `> 99.9%`), with **exactly `10/16`** `(center, window)` cells simultaneously reversing both `E` and `P` between `r = 0` and `r = 1` at `128k` (`6/16` non-reversing counterexamples, including `C128 · C/N` on `late`: `+38.5/+42.1`). For `N96 · C` at `1740` (`Δq = +0.249395`): `r = 0` gives `Δq_E = +1009.009, Δq_P = −1008.760` while `r = 1` gives `Δq_E = −365.382, Δq_P = +365.631`; on `(1735, 1740]` (`Δq = +0.247059`), `r = 0` gives `−143.890 / +144.137` while `r = 1` gives `+3423.272 / −3423.025`.
   - **Implication**: Explicit `10∶2` Jacobian removal (`E`) and the accompanying orbit shift (`P`) are tightly locked in massive opposing-sign cancellation; neither dominates alone, and conditional path decompositions do not define unique physical causal shares.

---

## 2. Numerical Quality, Full 5-Guard Stage Enforcement & Pre-Flight Amendment Record

- **Pre-Flight Checks & Transparent Single Amendment ([data/b_preflight_checks.json](../../../stage-21/neon/corrections/b_preflight_checks_fixed.json))**:
  - Frozen `src/run_s20_b.py`, `src/rk8_s20.c`, and `seal_B_prereg.txt` remain **100% untouched**. Versioned wrapper `src/run_s20_b_v2.py` (`2026-12-30T21:04:30+08:00`, zero edits to `rk8_s20.c` or any common gate) made only two documented Python adjustments: (1) matched `probes.csv` headers (`segment, i, N`); (2) recorded BOTH the original 1-seg pilot scalar closure limit `< 1e-10` (**`3/4` pass; `C128 · N = 1.049e-10` fails original limit**) and an amended `< 1e-9` limit (`4/4` pass); Stage 21's [b_preflight_checks_fixed.json](../../../stage-21/neon/corrections/b_preflight_checks_fixed.json) removes the ambiguous `all_preregistered_preflight_passed: true` flag and separates `all_original_preflight_passed: false` from `all_amended_preflight_passed: true`.
  - All other pre-flight checks passed original frozen limits on the first attempt: `200+400` ephemeris blocks & 2 seams `0` byte diff, `336+528` probes `0.0` err; AD vs CD4 `2.32e-12` (`1e-4`), `1.29e-11` (`1e-5`), `1.15e-10` (`1e-6`), `1.27e-9` (`1e-7`), local symplecticity `8.22e-17`, `J₁₀` identity `6.46e-15`; 20-seg Kepler (`96k`) `max_y = 3.15e-10, max_M_rel = 2.00e-9`; zero-switch `max |E, P| = 0.00e+00`; 1-seg pilot `4/4` bitwise identical to Stage 19 `Y` & `Y−10`.
- **Production Integrity (`32` Runs: [data/b_variational_quality.csv](../../../stage-20/neon/data/b_variational_quality.csv), [data/b_runlog_96000.csv](../../../stage-20/neon/data/b_runlog_96000.csv), [data/b_runlog_128000.csv](../../../stage-20/neon/data/b_runlog_128000.csv))**:
  - All `24` standalone + `8` coupled 80-ODE runs completed 20 segments with **`0` stage-level guard hits** across all 5 guards (`finite, h > 0, 0 < a < 5 AU, e ≤ 0.44, r_bin/(2a) ≤ 0.21` checked at every RK stage).
  - All `16/16` endpoint runs (`λ = 0, 1`) match archived Stage 19 arrays **bit-for-bit (`s19_diff_bits = 0`)**; all `8/8` coupled runs match standalone endpoints at all 21 edges **bit-for-bit (`coupled_bits = 0`)**.
  - All `24/24` runs pass common gates (`symp_1740 ≤ 1.05e-5`, `cond(M) ∈ [7.10e8, 9.62e9]`, `col_rel ≤ 8.03e-7 ≪ 0.01`, `grid_rel ≤ 2.93e-10 ≪ 0.10`); `32,000`/seg arrays nest `6,400`/seg and native windows with `0.0` diff on `y, D` ([data/b1_32k_nesting_check.csv](../../../stage-20/neon/data/b1_32k_nesting_check.csv)).

---

## 3. B1: Trough Formation at 32,000/seg & Native Fine Steps

Figure 1 contrasts `N96 · N`'s two-trough ranking switch against `N96 · C`'s coincident single minimum and shows lag convergence across four resolutions (full tables: [data/b1_trough_formation.csv](../../../stage-20/neon/data/b1_trough_formation.csv), [data/b1_trough_anatomy_points.csv](../../../stage-20/neon/data/b1_trough_anatomy_points.csv), [data/b1_all_brackets_32k_native.csv](../../../stage-20/neon/data/b1_all_brackets_32k_native.csv), [data/b1_common_gates.csv](../../../stage-20/neon/data/b1_common_gates.csv)).

![Stage 20 Part B1 Trough Formation and Two-Trough Ranking Switch](../../../stage-20/neon/figures/fig1_s20_b1_trough_formation.png)

### 3.1 `32,000`/seg and Native-Step Summary (`Y, N96`)

| Provider | Grid `n` | Resolution | Global Min `t_min` (`G_min`) | Equal-Length Bracket | Nearest Trough `t_near` (`G_near`) | Intervening Peak `t_peak` (`G_peak`, % above higher min) | Sample Lag (d) | Neighbor Range (d) | Gate Verdict |
|---|---:|---|---|---|---|---|---:|---:|---|
| `N96 · C` | `96k` | `32,000`/seg | `1729.9819375` (`0.0002614`) | `1729.9819375–1729.9819688` | Same as global min | None (single trough) | `-0.18 – 0.00` | `-0.35 – +0.18` | `dk=0`, `dG=4.1e-10` |
| `N96 · C` | `128k` | `32,000`/seg | `1729.9819375` (`0.0002614`) | `1729.9819375–1729.9819688` | Same as global min | None (single trough) | `-0.18 – 0.00` | `-0.35 – +0.18` | Interior, uncensored |
| `N96 · C` | `128k` | Native | `1729.9819453` (`0.0002614`) | `1729.9819453–1729.9819531` | Same as global min | None (single trough) | `-0.044 – 0.000` | `-0.088 – +0.044` | No ranking switch |
| **`N96 · N`** | **`96k`** | **`32,000`/seg** | **`1729.2653438` (`0.0003041`)** | `1729.2580000–1729.2580313` | `1729.2580313` (`0.0003874`) | `1729.2614063` (`0.0012366`, **`+219.20%`**) | **`41.39 – 41.57`** | **`41.21 – 41.74`** | **`dk=0`, retained & separated** |
| **`N96 · N`** | **`128k`** | **`32,000`/seg** | **`1729.2653438` (`0.0003041`)** | `1729.2580000–1729.2580313` | `1729.2580313` (`0.0003874`) | `1729.2614063` (`0.0012366`, **`+219.20%`**) | **`41.39 – 41.57`** | **`41.21 – 41.74`** | `dG=4.8e-8` |
| **`N96 · N`** | **`96k`** | **Native** | **`1729.2653333` (`0.0003041`)** | `1729.2580104–1729.2580208` | `1729.2580417` (`0.0003874`) | `1729.2614167` (`0.0012367`, **`+219.24%`**) | **`41.390 – 41.449`** | **`41.331 – 41.508`** | **Retained & separated** |
| **`N96 · N`** | **`128k`** | **Native** | **`1729.2653359` (`0.0003041`)** | `1729.2580156–1729.2580234` | `1729.2580469` (`0.0003874`) | `1729.2614219` (`0.0012367`, **`+219.25%`**) | **`41.390 – 41.435`** | **`41.346 – 41.479`** | **Retained & separated** |

### 3.2 Separating Algebraic Identity from Orbital-Phase Dynamics (`N96 · N`, `128k` Native)
- **Algebraic check**: `max |L + Q − ‖A+B‖²| = 1.11e-16` and `max |‖A+B‖² − G²| = 1.69e-9` (`col_rel = 1.45e-4` at global min). Separate minima occur at distinct times: `min(L)` at `1729.258016` (`1.33e-15`), `min(Q)` in window at `1729.261273` (`1.48e-8`), and `min(G²)` at `1729.265336` (`9.25e-8`).
- **Dynamical modulation**: At the near trough (`1729.258047`, `+8.45` d after apoapsis, `r = 0.367 AU`, `a₁ = 11.38`; distinct from the equal-length crossing bracket `1729.258016–1729.258023`), `Q = 1.500e-7` accounts for `99.94%` of `G²`. At the intervening peak (`1729.261422`, `−3.27` d before periapsis, `r = 0.225 AU`, `a₁ = 23.55`), `L` jumps to `1.513e-6` (`99.0%` of `G²`, `+219.25%` peak height). Returning `41.26` days after the near trough (`1729.265336`, `−11.59` d before the next apoapsis, `r = 0.350 AU`, `a₁ = 12.25`, `293.6°` sweep; `184/246` valleys closer to apoapsis and `245/246` peaks closer to periapsis at `32k`/seg, showing orbital-phase association rather than exact coincidence or sole causation; `N96 · C` `96k` native retains a 1-step ~85 min cross-implementation bracket offset), `Q` drops by `4.27×` to `3.508e-8` (`ΔQ = −1.149e-7`) while `L = 5.738e-8` (`ΔL = +5.729e-8`), yielding a net drop `ΔG² = −5.759e-8` at the slope-balance point (`dL/dt = −1.36e-5 / −1.31e-5`, `dQ/dt = +1.33e-5 / +1.36e-5`). Only samples and brackets are reported (no claim of a continuous root).

---

## 4. B2: Removal Strength Sweep (`λ = 0, 0.5, 1`) & Two-Path Decomposition

### 4.1 Strength Sweep Summary (`128k`; `96k` agrees to `≤ 2.93e-10` with identical classifications)

Figure 2 displays concave nonlinearity in `q(λ)`, `ρ(λ)` threshold crossing, and non-monotonic raw amplitudes (full tables: [data/b2_strength_metrics.csv](../../../stage-20/neon/data/b2_strength_metrics.csv), [data/b2_strength_midpoint.csv](../../../stage-20/neon/data/b2_strength_midpoint.csv), [data/b2_strength_edges.csv](../../../stage-20/neon/data/b2_strength_edges.csv)).

![Stage 20 Part B2 Strength Sweep](../../../stage-20/neon/figures/fig2_s20_b2_strength_sweep.png)

| Window | Center | `q(0)` | `q(0.5)` | `q(1)` | Midpoint Dev `q(0.5)−mid` | Progress at `0.5` | `ρ(0)` | `ρ(0.5)` | `ρ(1)` | `G(0)` | `G(0.5)` | `G(1)` | `λ=0.5` (`ρ≤0.02` / `proj²≥0.90`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `1740` | `C128 · C` | `0.022490` | `0.032161` | `0.034939` | `+0.003447` (`27.7%`) | `77.7%` | `0.01124` | `0.01608` | `0.01747` | `17.114` | `21.174` | `43.301` | **PASS / PASS** |
| `1740` | `C128 · N` | `0.022564` | `0.032240` | `0.035020` | `+0.003448` (`27.7%`) | `77.7%` | `0.01128` | `0.01612` | `0.01751` | `17.168` | `21.229` | `43.439` | **PASS / PASS** |
| `1740` | `N96 · C` | `0.017831` | `0.222876` | `0.267226` | `+0.080347` (`32.2%`) | `82.2%` | `0.00892` | **`0.11102`** | `0.13283` | `0.671` | `7.877` | `15.162` | **FAIL / PASS** |
| `1740` | `N96 · N` | `0.022095` | `0.227188` | `0.271514` | `+0.080383` (`32.2%`) | `82.2%` | `0.01105` | **`0.11315`** | `0.13494` | `0.829` | `8.013` | `15.373` | **FAIL / PASS** |
| `late` | `C128 · C` | `0.022776` | `0.034780` | `0.035545` | `+0.005619` (`44.0%`) | `94.0%` | `0.01139` | `0.01740` | `0.01777` | `22.977` | `32.598` | `48.797` | **PASS / PASS** |
| `late` | `C128 · N` | `0.022850` | `0.034860` | `0.035626` | `+0.005622` (`44.0%`) | `94.0%` | `0.01143` | `0.01744` | `0.01782` | `23.049` | `32.677` | `48.938` | **PASS / PASS** |
| `late` | `N96 · C` | `0.016216` | `0.222664` | `0.263274` | `+0.082919` (`33.6%`) | `83.6%` | `0.00813` | **`0.11096`** | `0.13093` | `0.821` | `6.997` | `11.907` | **FAIL / PASS** |
| `late` | `N96 · N` | `0.020481` | `0.226965` | `0.267565` | `+0.082942` (`33.6%`) | `83.6%` | `0.01026` | **`0.11308`** | `0.13304` | `1.033` | `7.116` | `12.075` | **FAIL / PASS** |

### 4.2 Two-Path Decomposition (`E_r` vs `P_r`, `r = 0, 1`)

Figure 3 shows the `1721–1740` buildup and primary-window comparison (full tables: [data/b2_twopath_decomp.csv](../../../stage-20/neon/data/b2_twopath_decomp.csv), [data/b2_twopath_verdicts.csv](../../../stage-20/neon/data/b2_twopath_verdicts.csv), [data/b2_twopath_edges.csv](../../../stage-20/neon/data/b2_twopath_edges.csv)).

![Stage 20 Part B2 Two-Path Decomposition](../../../stage-20/neon/figures/fig3_s20_b2_twopath_decomp.png)

| Window | Center | Net `Δq` (`128k`) | `r=0`: `Δq_E` | `r=0`: `Δq_P` | `r=1`: `Δq_E` | `r=1`: `Δq_P` | Max Vec Closure | Max Scal Closure | Max Grid Diff | Combined Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `1740` | `C128 · C` | `+0.012449` | `+61.4886` | `−61.4762` | `−0.1060` | `+0.1184` | `2.09e-7` | `2.14e-7` | `1.64e-6` | **`mixed`** |
| `1740` | `C128 · N` | `+0.012456` | `+61.5088` | `−61.4963` | `−0.1550` | `+0.1674` | `9.16e-8` | `6.03e-8` | `5.47e-7` | **`mixed`** |
| `1740` | `N96 · C` | `+0.249395` | `+1009.0090` | `−1008.7596` | `−365.3819` | `+365.6313` | `4.11e-7` | `3.30e-7` | `1.31e-4` | **`mixed`** |
| `1740` | `N96 · N` | `+0.249419` | `+1008.8535` | `−1008.6041` | `−365.4658` | `+365.7152` | `4.94e-7` | `9.95e-8` | `6.08e-5` | **`mixed`** |
| `late` | `C128 · C` | `+0.012769` | `+38.5150` | `−38.5022` | `+42.1113` | `−42.0985` | `1.66e-7` | `2.41e-7` | `1.77e-6` | **`mixed`** |
| `late` | `C128 · N` | `+0.012775` | `+38.5042` | `−38.4914` | `+42.0412` | `−42.0285` | `9.00e-8` | `6.60e-8` | `4.84e-7` | **`mixed`** |
| `late` | `N96 · C` | `+0.247059` | `−143.8903` | `+144.1374` | `+3423.2719` | `−3423.0248` | `4.84e-7` | `3.72e-7` | `9.39e-5` | **`mixed`** |
| `late` | `N96 · N` | `+0.247084` | `−144.3377` | `+144.5847` | `+3423.6904` | `−3423.4433` | `3.31e-7` | `2.87e-7` | `1.24e-4` | **`mixed`** |

- **Physical Interpretation**: Even individually on `A` (`+20227.13` vs `−20227.12` on `N96 · C late r=1`) and `B` (`+16803.86` vs `−16804.09`), `E_r` and `P_r` grow to `10⁵–10⁷` vector norms and cancel by `> 99.99%`, starting already at seg `1721` (`±197.7 → +0.1128`). Thus explicit `10∶2` field change and orbit-change accumulation are inextricably locked along the shear manifold; conditional decompositions do not assign unique causal shares.

---

## 5. Honest Preregistration Grading

| Prediction | Observed Key Evidence | Final Verdict |
|---|---|---|
| **P-B1** (`32k` & native steps retain ~41-d lag via two-trough ranking switch with `≥ 1%` peak) | `N96 · N`: `dk = 0`, `dG = 4.8e-8`, `128k` native lag `41.390–41.435` d (both grids inside `35–47` d), strict intervening peak **`+219.25%`** above equal-length trough; `N96 · C` single coincident trough (`-0.044–0.000` d) | **CONFIRMED** |
| **P-B2** (Concave nonlinearity `≥ 5%` in `q`, `q(0.5)` between endpoints, `N96` breaks `ρ≤0.02` at `λ=0.5` while `C128` keeps it) | `8/8` primary cells `between_endpoints = True`; `N96` rel midpoint dev `32.2%–33.6%` (`C128` `27.7%–44.0%`); at `λ=0.5`, `N96` `ρ = 0.111–0.113` & `proj² ≥ 0.9975`, `C128` `ρ ≤ 0.0174` & `proj² ≥ 0.9969` | **CONFIRMED** |
| **P-B3** (Closure `≤ 10⁻⁴` and orbit-change `P` dominates `E` by `≥ 2×` with same sign on both paths on `N96`) | Closure passes at `≤ 4.94e-7`, but within each path `Δq_E` and `Δq_P` oppose each other (`94.45%–99.99%` projected cancellation; `94.45%` on `C128 · C 1740 r = 1`, `10/16` simultaneous path reversals and `6/16` non-reversing counterexamples at `128k`); all `16/16` cells are **`mixed`** | **DECISIVELY FALSIFIED** (uncovers coupled opposing-sign cancellation) |

---

## 6. Interpretive Limits, Environment & Replay Commands

- **Limits**: Strictly valid only for `V1` Phase 9 over `1720–1740` for the specified `10∶2` / `11∶2` terms. Do not extrapolate to permanent stability, chaos, true-solution error, or a unique single-resonance mechanism.
- **Environment**: `Python 3.12.16` | `NumPy 2.5.5` | `Pandas 3.1.2` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `gcc 13.3.0` (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`).
- **Replay Commands** (from repository root):
  ```bash
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-20/neon/src/run_s20_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-20/neon/src/fix_s18_s19_reports_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-20/neon/src/run_s20_b_v2.py --mode preflight
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-20/neon/src/run_s20_b_v2.py --mode run_96k --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-20/neon/src/run_s20_b_v2.py --mode run_128k --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-20/neon/src/run_s20_b_v2.py --mode analyze
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-20/neon/src/plot_s20.py
  sha256sum -c round-05/stage-20/neon/seal_final.txt
  ```
- **Seal Chain**: `seal_A_prereg.txt` (`412e734`) → `seal_A_final.txt` (`d905cb5`) → `seal_B_prereg.txt` (`fcedc5c`) → `seal_final.txt`.
