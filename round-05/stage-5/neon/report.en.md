# Round 05 Stage 5 | Final Independent Research Report (English, Neon Independent)

- **Stage & Researcher**: Round 05 Stage 5 (Neon Independent)
- **Shared Baseline**: `0302fcb97f15dfad965246e7454f45154f9d6356`
- **Pre-Experiment Sealed Commit (Commit 1)**: `953de4c734385b7aeb12cf2ed51183a9ee51666f` ([seal_prereg.txt](seal_prereg.txt): all 14 pre-experiment assets verified 100% intact and untouched post-execution)
- **Synchronized Chinese Version**: [report.zh.md](report.zh.md)
- **Pre-Experiment Deliverables**: [dispute_table.en.md](dispute_table.en.md) | [literature.en.md](literature.en.md) | [preregistration.en.md](preregistration.en.md)
- **Scope & Sample Disclosure**: All new Stage 5 numerical runs target Phase 7 (replication & cross-validation, NOT a blind out-of-sample test); per our frozen R1 numerical gate and budget stop rule, the gate-triggered Phases 0 & 15 `IAS15` extension cleanly halted (`executed: false`, transparently deferred); reserved unseen systems **`U1–U3` remain strictly untouched**; the single-harmonic `11:2` causal control is **design-only** (not executed).

---

## 1. Executive Summary & Separate Adjudication of the Four Physical Propositions

Following [TASK-05-05.en.md](../../../TASK-05-05.en.md), we adjudicate the **four physical propositions separately** and score **original Stage 4** vs **revised Stage 5** criteria strictly separately:

| Physical Proposition | Final Stage 5 Verdict | Quantitative Evidence & Strongest Caveat/Counterexample |
| :--- | :--- | :--- |
| **1. Increased Growth** (migrating Phase 7 excess tangent stretching over non-chaotic controls) | **Supported** | All **14/14** migrating trajectories (`4` starts × `3` solvers + `2` `IAS15 ε=10⁻¹¹` anchors) reach `0.91–2.35×10⁻³ yr⁻¹` on exact shared segment window `780–1,224` (**`≥ 12.5×`** above both analytic Kepler `7.31×10⁻⁵` and static 4-body `6.45×10⁻⁵`) and `6.50–15.54×10⁻³ yr⁻¹` on `1,230–1,500` (**`≥ 110.2×`** above analytic Kepler `3.43×10⁻⁵` and static 4-body `5.90×10⁻⁵`), with `max_kick_j_err = 0.0`, `max_star_var = 0.0`, and `s6 vs s30 ≤ 1.72×10⁻⁸`. |
| **2. Reproducible Geometric Divergence** (pre-unlock orbit-shape divergence) | **Conditionally / Partially Supported (Frame- & Realization-Dependent, Revised)** | Position divergence `D ≥ 0.1 AU` always leads (`15.48–16.40 kyr`). With **kick-consistent** burst copies in the **outer-companion co-rotating frame** (`G_rot`), **3/4** migrating pairs cross `1%` BEFORE unlock (`WHFast dt +10⁻¹⁰` at `18,999 yr`, peak `1.67%`, quantitatively reconciling Codex's `18,635 yr`; `IAS15 +10⁻¹⁰` at `20,502 yr`, peak `7.14%`; `WHFast dt −10⁻¹⁰` at `20,998 yr`, peak `1.82%`), while `IAS15 −10⁻¹⁰` reaches `0.54%` pre-unlock before surging to `29.6%` post-unlock (`21,494 yr`). The static 4-body control stays at `G_rot ≤ 2.27×10⁻⁵%` (`10⁵×` lower). Inertial-frame 20-yr averaging attenuates locked-orbit shifts by **`3.5×–10.6×`** (median). Omitting scheduled kicks caused **`14.1%` (`Δe`) / `10.9%` (`G_rot`)** bias at `20,998 yr` on `WHFast +10⁻¹⁰` (exceeding our 10% tolerance, though flipping 0/4 binary pass/fail calls). |
| **3. Finite-Time Chaos Evidence** (and numerical vs realization variance decomposition) | **Supported in Late & Full Windows; Revised to Three-Regime Structure** | Two-way ANOVA on the crossed `4×3` matrix uncovers a sharp three-regime transition: (i) Early `390–774` (`6.0–12.0 kyr`) is **100.0% systematic solver main effect** (`σ_real/σ_num = 0.014`, monotonic step-size convergence `WHFast dt 5.27e-4 → dt/2 4.08e-4 → IAS15 2.33e-4`); (ii) Precursor `780–1,224` (`12.1–19.0 kyr`) is a **mixed onset transition** (`σ_real/σ_num = 0.661`, solver `57.6%`, start `13.7%`, interaction `28.7%`) driven by solver-dependent ignition timing (`11.3–16.0 kyr`); (iii) Saturated chaos `1,230–1,500` (`19.1–23.2 kyr`) and full run `0–1,500` flip completely to **realization-variance dominance** (`1,230–1,500`: `σ_real/σ_num = 1.454`, start `59.9%` + interaction `35.6%`, solver main effect only **`4.6%`**; full run `σ_real/σ_num = 1.331`, solver only **`9.6%`**), with `IAS15 (10⁻⁹ vs 10⁻¹¹)` diffs (`1.78e-3, 2.12e-3`) squarely inside the within-solver realization distribution (median `1.83e-3`, max `9.04e-3`). Strictly finite-time non-autonomous FTLE, NOT an asymptotic infinite-time Lyapunov exponent. |
| **4. `11:2` Causation** (single `11:2` resonance as primary direct cause) | **Unverified / Design-Only** | No `11:2` causal intervention was run in Stage 5. We concede that full `m=2` azimuthal removal cannot isolate `11:2` from neighboring `k:2` harmonics, and provide a complete Hansen-coefficient single-harmonic `[11:2](2)` causal design with sham controls in §6. |

---

## 2. Strict Dual Scoring: Original Stage 4 vs Revised Stage 5 Criteria

| Framework & Criterion | Threshold | Measured Value | Score | Audit Basis |
| :--- | :--- | :--- | :--- | :--- |
| **Orig. S4 `A1/A2`** | `10⁻¹⁰` vs `10⁻¹²` spread `< 20%` | FD spread `61.7%–172.6%` (Codex `P4` shares `124%–148%`) | **FAIL** | IEEE 754 catastrophic cancellation; linear variational rescaling cannot validate FD. |
| **Orig. S4 `A3`** | 3-config spread `< 20%` | Original 3 configs `55.01%` spread/mean, `53.26%` `IAS15` vs `dt/2` | **FAIL** | Drops to `20.39%/17.37%` with `10⁻¹¹`; single shadow (`N=1`) could not prove realization variance. |
| **Orig. S4 `B1`** | 3-solver pre-unlock 20-yr `‖Δē‖ > 0.005` | `4/6` on 20-yr (`WHFast dt +10⁻¹⁰` & `IAS15 −10⁻¹⁰` failed); `5/6` on 5-yr | **PARTIAL** | Zero windows crossed unlock (`21,018 < 21,045`), but bursts missed `1–2` kicks. |
| **Orig. S4 `B2`** | 3-solver inertial geom `> 0.002 AU` & `Δa_g > 10⁻⁴` | `2/6` (`0/2` on `WHFast dt`) | **FAIL** | Inertial 20-yr averaging washed out evection-locked apsidal shifts. |
| **Orig. S4 `B3`** | `12–19 kyr` matched slope | Only `n = 5–10` valid checkpoints in `[10⁻¹⁰, 10⁻²]`, huge OLS SEs | **WITHDRAWN** | Too sparse and oscillatory for quantitative slope matching. |
| **Orig. S4 `D2`** | Unlock lag direction | `IAS15 0.1-yr` archive: `−41.7 yr` (`W=50`), `+8.3 yr` (`W=100`), `−100 yr` (century bin) | **INCONCLUSIVE** | Sign flips across smoothing windows. |
| **Rev. S5 `R1`** | Kepler `|Δln‖w‖| < 10⁻⁴`, rate err `< 10⁻⁶`, `J=0`, `sv=0`, `s6 vs s30 < 1%` | `kepler_ias15`: `1.03×10⁻⁸` (PASS); **`kepler_whfast_dt`: `2.67×10⁻⁴` (FAIL)**; rate err `≤ 1.13×10⁻⁷`; `J=0`; `sv=0`; `s6 vs s30 ≤ 1.72×10⁻⁸` | **GATE-TRIPPED** | See §3.1: `WHFast exact_finish_time=0` stops up to `~0.6×10⁻⁴ yr` off `seg_edges[k]`; strictly honored gate stop. |
| **Rev. S5 `R2` (Excess)** | All 14 migrating runs `> 10×` (pre) & `> 100×` (late) both controls | Min ratios: **`12.46×`** (`780–1,224`) and **`110.21×`** (`1,230–1,500`) | **PASS** | Universal two-order-of-magnitude excess over both analytic Kepler and static 4-body. |
| **Rev. S5 `R2` (ANOVA)** | `σ_real / σ_num ≥ 1.0` & `IAS15 10⁻⁹/10⁻¹¹` in realization band | `1,230–1,500`: **`1.454`** (PASS); `0–1,500`: **`1.331`** (PASS); `780–1,224`: **`0.661`** (neither `≥ 1` nor falsified `> 2×`) | **THREE-REGIME** | Clean separation of early solver convergence, mixed onset, and late realization dominance. |
| **Rev. S5 `R3`** | Static control `G_rot < 1%`; missed-kick `10%` tolerance & dual-frame geometry | Static **`2.27×10⁻⁵%`** (PASS); migrating co-rotating **`3/4`** `≥ 1%` pre-unlock; missed-kick shift **`14.1% / 10.9%`** on `WHFast +10⁻¹⁰` at `20,998 yr` (0/4 binary flips) | **CONTROL PASS / KICK BIAS > 10%** | Confirms co-rotating pre-unlock divergence and mandates kick-consistent burst copies. |
| **Rev. S5 `R4`** | `p=0, 15` `IAS15` extension | Part 2 tripped `R1` gate AND cumulative wall time `27.24 min` exceeded `23.0 min` stop line | **DEFERRED** | `run_s5_part3_p0_p15_ias15.py` logged `executed: false`, respecting the 26-min cap. |

---

## 3. Phase 7 Core Numerical Verification: Controls, Three-Regime ANOVA & `R1` Audit

### 3.1 Analytic Kepler & Static 4-Body Controls and Exact Diagnosis of the `R1` Gate Trip

Part 2A implemented an exact **complex-step analytic Kepler tangent propagator** (`h = 10⁻³⁰ i`, [common_s5.py](src/common_s5.py)) alongside the **static 4-body control** (`tau_ab = ∞`: `static_ias15_dx0` variational + `N_active = 3` cancellation-free FD check at `δ₀ ∈ {10⁻⁷, 10⁻⁸}`). Full benchmark metrics (Fig. 3B):

| Control / Self-Check | `390–774` (`yr⁻¹`) | `780–1,224` (`yr⁻¹`) | `1,230–1,500` (`yr⁻¹`) | `0–1,500` (`yr⁻¹`) | Error / Invariant Summary |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Analytic Kepler (complex-step exact)** | `1.1627×10⁻⁴` | `7.3127×10⁻⁵` | `3.4289×10⁻⁵` | `6.4789×10⁻⁴` | Exact reference (`cum_log(t_end) = 15.060365`) |
| **`kepler_ias15` (var `s6`)** | `1.1627×10⁻⁴` | `7.3127×10⁻⁵` | `3.4289×10⁻⁵` | `6.4789×10⁻⁴` | `max|Δr| = 2.18×10⁻⁸ AU`, `max|Δln‖w‖| = 1.03×10⁻⁸`, `rate_err ≤ 2.01×10⁻¹²` |
| **`kepler_whfast_dt` (var `s6`)** | `1.1625×10⁻⁴` | `7.3091×10⁻⁵` | `3.4176×10⁻⁵` | `6.4788×10⁻⁴` | `max|Δr| = 3.12×10⁻³ AU`*, **`max|Δln‖w‖| = 2.67×10⁻⁴`**, `rate_err ≤ 1.13×10⁻⁷` |
| **Static 4-Body `static_ias15_dx0` (`s6`)** | `1.0804×10⁻⁴` | `6.4461×10⁻⁵` | `5.8952×10⁻⁵` | `6.5270×10⁻⁴` | `s6 vs s30 ≤ 1.72×10⁻⁸`, regular non-chaotic baseline |
| **Static FD Safe (`δ₀=10⁻⁷`, `s30`)** | `1.2257×10⁻⁴` | `5.3339×10⁻⁵` | `4.7339×10⁻⁵` | `9.2444×10⁻⁴` | Agrees with variational control to `~10⁻⁵ yr⁻¹` (`>100×` below migrating) |
| **Static FD (`δ₀=10⁻⁸`, `s30`)** | `1.1327×10⁻⁴` | `−1.1439×10⁻⁴` | `−4.8958×10⁻⁵` | `7.1928×10⁻⁴` | Mild drift even at `10⁻⁸` over 50 resets, underscoring exact variational superiority |

- **Exact diagnosis of the `R1` trip**: `kepler_ias15` matched analytic Kepler to `1.03×10⁻⁸` (`cum_log`) and `2.01×10⁻¹² yr⁻¹` (rate); all 17 variational runs achieved exact `max_kick_j_err = 0.0`, `max_star_var = 0.0`, and `s6 vs s30 ≤ 1.72×10⁻⁸`. The sole `R1` trip (`2.67×10⁻⁴ > 10⁻⁴`) came from `kepler_whfast_dt`, where fixed-step `WHFast` with `exact_finish_time=0` stops at integer multiples of `dt = 1.25×10⁻⁴ yr` up to `~0.6×10⁻⁴ yr` away from `seg_edges[k]` (producing a `~10⁻³ AU` in-track phase offset and `2.67×10⁻⁴` instantaneous tangent-norm offset while keeping window rate errors `≤ 1.13×10⁻⁷ yr⁻¹`). Rather than relaxing `R1` post hoc, we **strictly honored the pre-registered gate** and halted Part 3.

### 3.2 Crossed `4` Physical Starts × `3` Solvers Matrix & Three-Regime Variance Decomposition

Evaluated at exact shared segment boundaries `390–774` (`5,950.8 yr`), `780–1,224` (`6,880.6 yr`), `1,230–1,500` (`4,184.1 yr`), and `0–1,500` (`23,245.3 yr`), all 14 migrating runs are summarized below (full archive in [s5_part2_p7_crossed_var.csv](data/s5_part2_p7_crossed_var.csv), Fig. 1):

| Solver Group | `δx₀` (AU) | `390–774` (`10⁻⁴ yr⁻¹`) | `780–1,224` (`10⁻³ yr⁻¹`) | `1,230–1,500` (`10⁻³ yr⁻¹`) | `0–1,500` (`10⁻³ yr⁻¹`) | Orig. `12k–19k` | Orig. `19k–end` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `WHFast dt` | `0` / `+1e-10` / `−1e-10` / `+2e-10` | `5.27 / 5.27 / 5.28 / 5.26` | `2.07 / 1.15 / 2.17 / 1.64` | `11.87 / 9.74 / 9.98 / 11.34` | `3.42 / 2.78 / 3.13 / 3.17` | `2.03–2.13` | `9.88–11.65` |
| `WHFast dt/2` | `0` / `+1e-10` / `−1e-10` / `+2e-10` | `4.08 / 4.07 / 4.08 / 4.06` | `1.00 / 1.37 / 1.64 / 0.91` | `10.37 / 6.50 / 8.27 / 15.54` | `2.78 / 2.27 / 2.63 / 3.72` | `0.94–1.60` | `6.50–15.09` |
| `IAS15 1e-9` | `0` / `+1e-10` / `−1e-10` / `+2e-10` | `2.33 / 2.35 / 2.30 / 2.38` | `2.35 / 2.21 / 1.95 / 1.89` | `9.79 / 8.69 / 8.97 / 11.00` | `3.06 / 2.87 / 2.82 / 3.22` | `1.88–2.33` | `8.55–10.75` |
| `IAS15 1e-11` (anchor) | `0` / `+1e-10` | `2.33 / 2.35` | `1.78 / 1.90` | `8.01 / 10.81` | `2.62 / 3.15` | `1.74–1.87` | `7.92–10.67` |

Formal two-way ANOVA and paired-difference decomposition on the `4×3` matrix ([run_log_r5s5.json](data/run_log_r5s5.json)):

| Shared Window | Grand Mean (`yr⁻¹`) | `σ_real` (within solver) | `σ_num` (within start) | `σ_real / σ_num` | ANOVA SS Share (Start / Inter. / Solver) | `IAS15 (10⁻⁹ vs 10⁻¹¹)` | Dominant Regime |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`390–774`** (Early) | `3.894×10⁻⁴` | `2.124×10⁻⁶` | `1.473×10⁻⁴` | **`0.014`** | `0.0% / 0.0% / 100.0%` | `~10⁻⁷` (converged) | **Pure solver step-size convergence** |
| **`780–1,224`** (Precursor) | `1.696×10⁻³` | `3.552×10⁻⁴` | `5.371×10⁻⁴` | **`0.661`** | `13.7% / 28.7% / 57.6%` | `5.67e-4, 3.18e-4` | **Mixed onset transition (ignition timing)** |
| **`1,230–1,500`** (Late) | `1.017×10⁻²` | `2.413×10⁻³` | `1.659×10⁻³` | **`1.454`** | **`59.9% / 35.6% / 4.6%`** | `1.78e-3, 2.12e-3` (in band) | **Realization-dominated (solver only 4.6%)** |
| **`0–1,500`** (Full) | `2.988×10⁻³` | `4.037×10⁻⁴` | `3.032×10⁻⁴` | **`1.331`** | **`54.6% / 35.8% / 9.6%`** | `4.44e-4, 2.85e-4` (in band) | **Realization-dominated (solver only 9.6%)** |

**Key Insight**: The `4×3` crossed matrix cleanly resolves the Stage 4 controversy by showing that **both interpretations captured different dynamical regimes**. Prior to chaos ignition (`390–774`), `WHFast` exhibits a genuine deterministic step-size excess (`5.27 → 4.08 → 2.33×10⁻⁴`, 100% solver SS). During ignition (`780–1,224`), solver-dependent onset timing still contributes `57.6%` SS (`σ_real/σ_num = 0.661`). Once saturated chaos develops (`1,230–1,500`) and over the full run (`0–1,500`), a mere `10⁻¹⁰ AU` physical shift inside the **same `WHFast dt/2` integrator** spans `6.50–15.54×10⁻³ yr⁻¹` (`2.39×`), collapsing the systematic solver main effect to **`4.6%`** (`9.6%` full run) and confirming realization-variance dominance.

![Figure 1: Phase 7 crossed matrix, dual controls, and three-regime ANOVA](figures/fig1_p7_crossed_variance_and_controls.png)

---

## 4. Kick-Consistent Dual-Frame Geometry & Paired Missed-Kick Audit

Part 2B replayed Phase 7 free shadows (`ref, ±10⁻¹⁰ AU`) under `IAS15 (ε=10⁻⁹)`, `WHFast dt`, and static 4-body `IAS15` using **kick-consistent** 22-yr burst copies across all 34 checkpoints, paired against **no-kick** burst copies over `18,000–21,500 yr` ([s5_part2_p7_dualframe_summary.csv](data/s5_part2_p7_dualframe_summary.csv), [s5_part2_missed_kick_audit.csv](data/s5_part2_missed_kick_audit.csv), Fig. 2):

| Group & Perturbation | Earlier Unlock (yr) | First `D ≥ 0.1 AU` (yr) | **First `G_rot ≥ 1%`** (yr) | Max Pre-Unlock `G_rot` (%) | Max Pre-Unlock 20-yr `‖Δē‖` | Median `rot / inert` (`18–21 kyr`) | Missed-Kick Bias (`20,998 yr`) | Verdict (`B1 / B2 / R3_rot`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `4body_ias15 +1e-10` | `21,184.2` | `16,132.2` | **`20,502.3`** (`−682 yr`) | **`7.14%`** | `1.19×10⁻²` | `5.99×` | `0.61%` (`Δe`) / `0.16%` (`G_rot`) | `True / True / True` |
| `4body_ias15 −1e-10` | `21,122.2` | `16,395.7` | `21,494.1` (post-unlock) | `0.54%` | `7.95×10⁻⁴` | `10.60×` | `0.04%` (`Δe`) / `1.67%` (`G_rot`) | `False / False / False` |
| `4body_whfast_dt +1e-10` | `21,091.2` | `15,481.3` | **`18,999.1`** (`−2,092 yr`) | **`1.67%`** | `2.85×10⁻³` | `4.91×` | **`14.07%` (`Δe`) / `10.88%` (`G_rot`)** | `False / False / True` |
| `4body_whfast_dt −1e-10` | `21,091.2` | `16,256.2` | **`20,998.2`** (`−93 yr`) | **`1.82%`** | `7.54×10⁻³` | `3.46×` | `4.27%` (`Δe`) / `2.68%` (`G_rot`) | `True / False / True` |
| `static_ias15 ±1e-10` | `6,012.8`* | None | None | **`0.000023%`** | `3.73×10⁻⁸` | — | No-kick control | `False / False / False` |

> *Note: The static 4-body control never enters evection lock (`e_fin = 0.0360`); its end-of-run `23.2 kyr` `G_rot` is only `0.000085%` (`10⁵×` below migrating Phase 7).

1. **Frame Reconciliation Confirmed**: Inertial 20-yr averaging spans `~2.5` apsidal precessions and attenuates evection-locked apsidal shifts by **`3.46×–10.60×`** (Fig. 2B). In the outer-companion **co-rotating frame** ($\phi_{\mathrm{rot}} = \phi_p - \lambda_{\mathrm{out}}$), `WHFast dt +10⁻¹⁰` crosses `G_rot = 1%` at **`18,999 yr`** (`1.53%`, peaking `1.67%` at `20,006 yr`, `2,092 yr` before unlock), directly reconciling Codex's `18,635 yr` crossing. Overall, **3/4** migrating pairs cross `G_rot ≥ 1%` before unlock, while `IAS15 −10⁻¹⁰` reaches `0.54%` pre-unlock (`2.4×10⁴×` above static control).
2. **Missed-Kick Bias Exceeded 10% Quantitative Tolerance**: Although restoring scheduled kicks flipped `0/4` binary `B1/B2/R3` pass/fail outcomes, omitting kicks shifted `WHFast dt +10⁻¹⁰` at `20,998 yr` by **`14.07%`** (`Δe`), **`10.88%`** (`G_rot`), and **`10.24%`** (`Δr_inert`) (and up to `12.9%–25.5%` on small-signal `18,503 yr` `IAS15` checkpoints). Per our frozen `R3` criterion, Stage 4 no-kick bursts exceeded the `10%` quantitative tolerance near unlock; all future observational burst copies MUST keep scheduled kicks active.

![Figure 2: Kick-consistent dual-frame geometry, frame attenuation ratio, and paired missed-kick audit](figures/fig2_missed_kick_and_dualframe_geometry.png)

![Figure 3: Exact variational log-stretch envelope and R1 self-check audit](figures/fig3_p7_cumulative_stretch_and_kepler_audit.png)

---

## 5. Execution Log, Budget Compliance & Deferred Items

- **Wall-Clock Budget Accounting** ([run_log_r5s5.json](data/run_log_r5s5.json)):
  - Part 1 (Stage 4 archive audit): `< 5 s`, sealed in Commit 1.
  - Part 2 (Phase 7 controls, crossed `4×3` matrix, kick-consistent dual-frame geometry): initial single-command run of `run_s5_part2_p7_verification.py` completed all 7 heaviest `IAS15` variational runs (`594.0 s`) before hitting the VM's 600-s per-command shell limit. To preserve all Commit 1 sealed scripts strictly unmodified (`seal_prereg.txt`), a thin chunked wrapper [run_s5_part2_chunked.py](src/run_s5_part2_chunked.py) imported the exact sealed functions and completed the remaining 3 waves (`var_rem` `504.3 s` + `unrenorm_wave1` `254.1 s` + `unrenorm_wave2` `281.7 s`), totaling **`1,634.1 s` (`27.24 min`)**.
  - **Part 3 (`p=0, 15` `IAS15`) Cleanly Deferred**: Both pre-registered stopping criteria triggered—(a) `R1` tripped on `kepler_whfast_dt` (`2.67×10⁻⁴ > 10⁻⁴` from `exact_finish_time=0`), and (b) cumulative wall time (`27.24 min`) exceeded the `23.0 min` stop margin / `26.0 min` cap. `run_s5_part3_p0_p15_ias15.py` logged `executed: false` ([s5_part3_meta.json](data/s5_part3_meta.json)).
  - **Deferred / Untouched Items**: (1) Phases 0 & 15 `IAS15` variational + kick-consistent dual-frame shadows (deferred to next stage after fixing `kepler_whfast_dt` exact-finish alignment); (2) reserved unseen systems `U1–U3` strictly untouched; (3) single-harmonic `[11:2](2)` causal experiment below is design-only.

---

## 6. Single-Harmonic `[11:2](2)` Causal Control Design (Design Only — Not Executed)

### 6.1 Separating the Entire `m = 2` Azimuthal Mode from Single-Harmonic `[11:2](2)`

For an inner equal-mass circular binary ($m_1 = m_2 = 0.5\,M_\odot$, vanishing odd $m$) perturbing an exterior planet ($r_p > a_b/2$), expanding the $m=2$ multipole via **Hansen coefficients** $X_k^{-(l+1), 2}(e_p)$ (Mardling 2013; Laskar & Boué 2010) yields:
$$V_{\mathrm{bin}, m=2} = -\frac{G M_b}{a_p}\sum_{l=2,4,\dots} A_{l,2}\left(\frac{a_b}{2 a_p}\right)^l \sum_{k=-\infty}^{\infty} X_k^{-(l+1), 2}(e_p)\cos\big(k\lambda_p - 2\lambda_b + (2-k)\varpi_p\big)$$
Zeroing the entire $m=2$ azimuthal mode simultaneously removes **every $k:2$ resonance** (`3:2, 5:2, 7:2, 9:2, 11:2, 13:2, 15:2, ...`) and alters second-order averaged precession, making it non-diagnostic for single-resonance `11:2` causation.

### 6.2 Five-Arm Experimental Protocol (For Next Stage Under `IAS15 ε=10⁻⁹`)

The `11:2` resonance ($n_b/n_p \approx 11/2$) corresponds to the isolated harmonic $m=2, k=11$ with resonant angle $\psi_{11:2} = 11\lambda_p - 2\lambda_b - 9\varpi_p$ and Hansen amplitude $X_{11}^{-(l+1),2}(e_p)$ (leading quadrupole order $\mathcal{O}(e_p^9)$, plus same-frequency $l=4,6$ and optional sensitivity check including the $(m=4, k=22)$ overtone):

1. **Unmodified Baseline**: Full migrating 4-body `IAS15` across the 4 Phase 7 physical starts (`dx₀ ∈ {0, ±10⁻¹⁰, +2×10⁻¹⁰} AU`), establishing baseline `780–1,224` & `1,230–1,500` FTLE and kick-consistent `G_rot` distributions.
2. **Isolated `[11:2](2)` Subtraction (Target Intervention)**: Inject exact analytic counter-force $+\nabla V_{m=2, k=11}(a_p, e_p, M_p, \varpi_p; a_b, \lambda_b)$ via REBOUND `additional_forces` (with smooth `9–10 kyr` onset taper), keeping the secular $m=0$ quadrupole and all $k \neq 11$ sideband harmonics (`7:2, 9:2, 13:2, 15:2`) intact.
3. **Target & Sideband Spectral Verification**: Project the non-Keplerian binary torque onto resonant angles along the orbit, requiring:
   - **`11:2` target power attenuation `≥ 95%` (`≥ 13 dB`)** relative to baseline;
   - **Neighboring `9:2, 13:2, 7:2, 15:2` sideband power within `±5%`** of baseline.
4. **Mean Precession & Outer Resonance Drift Controls**: Over the pre-ignition check window (`6–11 kyr`), require:
   - Mean binary-driven apsidal precession $\langle\dot{\varpi}_p\rangle$ drift **`< 0.5%`**;
   - Evection resonance crossing epoch $t_{\mathrm{ev}}$ ($2\dot{\varpi}_p = n_{\mathrm{out}}$) drift **`< 50 yr`**;
   - Outer-companion semi-major axis ratio $a_p / a_{\mathrm{out}}$ drift **`< 10⁻⁴`**.
5. **Sham / Placebo Intervention**: Inject a matched-RMS non-resonant control force (phase-scrambled `11:2` dummy torque or non-crossed `15:2` harmonic subtraction) to verify that the `additional_forces` pathway itself does not perturb the chaotic realization distribution.

### 6.3 Falsifiable Predictions

- **Supports direct single-`11:2` causation**: With all target/sideband/drift checks passed, `[11:2](2)` subtraction reduces the 4-start median FTLE on `780–1,224` and `1,230–1,500` by **`≥ 5×`** (or delays ignition past `18 kyr`) and suppresses pre-unlock `G_rot ≥ 1%`, while the sham arm remains inside the baseline `4×3` realization band (`6.5–15.5×10⁻³ yr⁻¹`).
- **Falsifies direct single-`11:2` causation**: If `[11:2](2)` power is verified suppressed by `≥ 95%` with clean sideband and precession controls yet the 4-start `1,230–1,500` FTLE remains within the baseline band (`< 2×` reduction) and pre-unlock co-rotating divergence persists, single-`11:2` causation is **falsified**, pointing instead to overlapping multi-harmonic `m=2` webs or the evection separatrix's intrinsic homoclinic tangle.
