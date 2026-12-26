# Round 05 Stage 7 (Part 2: Multi-Phase Study) | Frozen Pre-Registration (English Edition, Neon Independent)

- **Version**: `v1.0-r5s7-p2-prereg`
- **Frozen Timestamp (Perth)**: `2026-12-26 21:20 AWST` (UTC+08:00)
- **Synchronized Chinese Edition**: [preregistration_phases.zh.md](preregistration_phases.zh.md)
- **Literature & Counterexamples**: [literature_phases.en.md](literature_phases.en.md)
- **Part 1 Seal Baseline**: Commit `47a676b` (`seal_p1_final.txt` 50/50 OK); reserved unseen systems **`U1–U3` remain strictly untouched (NEVER RUN)**.

---

## 1. Core Research Question & Falsifiable Predictions

**Core Question**: *Changing the initial orbital phase, does weakening the inner-binary `11:2` term (`[11:2](2)`) still delay outer evection unlock? On which phases is the change tiny, reversed, or undecidable before run end (`23,245.27 yr`)?*

Before running any Part 2 experiment, we freeze five falsifiable predictions and opposite outcomes:
- **P1 (Phase Generalization of Delay)**: Among eligible `V1` phases (excluding calibration Phase `7`) that are locked in evection at seg `1,230` (`t = 19,061.12 yr`) and unlock in `base` before `23,245.27 yr`, canonical removal of `[11:2](2)` (`w=0`) will delay unlock (`Δt ≥ +300 yr` exact or right-censored lower bound `> +300 yr`) in a **majority (`≥ 60%`)** of eligible phases, exhibiting dose-response ordering (`w=0 ≥ w=0.5 ≥ base`), while equal-amplitude off-resonant `sham` and neighboring `ctrl_10to2_w0` show markedly smaller median shifts.
  - *Falsification*: If `< 50%` of eligible phases show positive delay, or if `sham` / `ctrl_10to2_w0` yield delays comparable to `w=0`, then the `[11:2](2)` delay effect is NOT phase-general (or reflects non-specific chaotic reshuffling).
- **P2 (Tiny/Null, Reversed, and Tolerance-Split Subsets)**: Because resonant kicks depend on encounter phase and high-$e$ trajectories are chaotic (as confirmed in Part 1A), we explicitly expect **at least some phases or tolerance pairs** to exhibit tiny shifts (`|Δt| < 300 yr`), **reversals (`Δt ≤ -300 yr`)**, or tolerance splits. Every counterexample is retained and highlighted verbatim.
- **P3 (Strict Separation of Pre-1230 Ineligible & Right-Censored Phases)**: Phases that never capture or already unlock before seg `1,230` are tabulated separately as **pre-1,230 ineligible** (never pooled into late-intervention delay rates). Phases where `base` remains locked through `23,245.27 yr` are classified as **undecidable (right-censored)**—unless `w=0` unlocks before `23,245.27 yr`, which yields a strict upper bound $\Delta t < t_{\mathrm{off}} - 23,245.27 < 0$ (confirmed **reversal**).
- **P4 (Primary `p0, p15` Cross-Archive & Separate Full-Run Suite)**: On primary Phases `0` and `15`, late intervention (`1,230 → 1,500`) runs across BOTH our own `0 → 1,230` histories AND Stage 5 Codex archives (`p0_32000/64000`, `p15_32000/64000`). Full-run (`0 → 1,500`) interventions on `p0, p15` are tabulated completely separately and never mixed with late-intervention metrics.
- **P5 (Clean 16D Integration from Part 1A Lesson)**: Following our Part 1A finding that 20D variational finite differences triggered `1.85M–2.53M` step rejections at `rtol = 1e-13`, Part 2 uses pure **16D physical RKF7(8)** (`use_var_20d=0`) across `rtol ∈ {1e-12, 1e-13}` (`atol = rtol/100`), logging guard hits, accepted/rejected steps, and massive-body binary phase drift.

---

## 2. Sample Plan, Predetermined Expansion Order, Budget & Stopping Rules

- **System**: `V1` (`v1_calibration.json`, `v1_16phase_initial_states.csv`: outer `4 AU, 0.03 M_sun`, `1,500` segments, `T_end = 23,245.2699 yr`, `H = 15.4968 yr`, `tau_ab_4b_cal`).
- **Stratified Roles**:
  1. **Primary Sample**: `V1` Phases **`0, 15`** (own `0 → 1,230` + Codex `p0_32000, p0_64000, p15_32000, p15_64000` + separate full-run `0 → 1,500`);
  2. **Calibration Only (excluded from generalization tally)**: `V1` Phase **`7`**;
  3. **Predetermined Expansion Order**: Remaining 13 `V1` phases in fixed ascending order **`[1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14]`** (zero outcome-based cherry-picking);
  4. **Strictly Untouched**: Reserved unseen systems **`U1–U3`** (NEVER READ OR RUN).
- **Five Intervention Arms (`seg 1,230 → 1,500`, `270` segments, `19,061.12 → 23,245.27 yr`)**:
  1. `base`: unmodified 4-body (`MODE_BASELINE_4BODY`);
  2. `w0p5`: half-strength `[11:2](2)` (`MODE_SINGLE_HARMONIC, k=11, delta_w=-0.5`);
  3. `w0`: canonical `[11:2](2)` removal (`MODE_SINGLE_HARMONIC, k=11, delta_w=-1.0`);
  4. `sham`: equal-amplitude off-resonant sham (`MODE_SHAM_OFFRES, k=11, delta_w=-1.0, omega_off=2.5 rad/yr`);
  5. `ctrl_10to2_w0`: neighboring non-resonant harmonic removal (`MODE_SINGLE_HARMONIC, k=10, delta_w=-1.0`).
- **Wave Schedule & Hard Budget**:
  - **Wave 0 (`0 → 1,230` screening)**: 16 `V1` phases (`base`, 16D `tol13`) + baseline angle audit of Codex `p0/p15` archives (`~90 s`);
  - **Wave 1 (Primary `p0, p15` + Calibration `p7` + 4 Codex archives)**: 7 histories × 5 arms × 2 tolerances = 70 late runs (`~180–260 s`);
  - **Wave 2 & Wave 3 (Predetermined expansion `[1–6, 8–14]`)**: All phases locked at seg `1,230` get full 5 arms × 2 tolerances; pre-1,230 ineligible phases get `base + w0` sanity runs tabulated separately (`< 320 s` per wave);
  - **Wave 4 (Separate Full-Run `0 → 1,500` on Primary `p0, p15`)**: 2 phases × 5 arms × 2 tolerances = 20 full runs (chunked `< 320 s` per command).
  - **Hard Budget**: Total wall clock `≤ 25 min`, every single command `< 360 s`; if budget is reached, stop cleanly along the predetermined ascending order and report tested vs untested phases transparently.

---

## 3. Primary Metric, Censoring Rules, Early-Stop Policy & Outcome Bins

- **Independent Reconstruction**: Every trajectory's $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ is reconstructed independently from raw 4-body Cartesian states, unwrapped, centered on the `6,000–12,000 yr` median, with first `|Δθ| > 180°` after `6,000 yr` defining $t_{\mathrm{unlock}}$ (cross-checked by 3-segment rolling median and linear crossing interpolation).
- **Common Valid Endpoint (Early Stops NEVER Counted as Locked)**: If any run exhibits non-finite values, `a_p <= 0`, `a_p > 5 AU`, `e_p >= 0.99`, or `guard_hits > 0`, its valid horizon is truncated to the last healthy segment $T_{\mathrm{valid}}$ and the pair is evaluated at $T_{\mathrm{common}} = \min(T_{\mathrm{valid, base}}, T_{\mathrm{valid, arm}})$.
- **Paired Unlock Delay $\Delta t = t_{\mathrm{unlock}}(\text{arm}) - t_{\mathrm{unlock}}(\text{base})$**:
  1. Both unlock `≤ T_common`: exact $\Delta t = t_{\mathrm{arm}} - t_{\mathrm{base}}$;
  2. `base` unlocks, `arm` stays healthy & locked through `T_common`: exact right-censored **lower bound** $\Delta t > T_{\mathrm{common}} - t_{\mathrm{base}}$;
  3. `base` stays healthy & locked, `arm` unlocks `≤ T_common`: exact left-censored **upper bound** $\Delta t < t_{\mathrm{arm}} - T_{\mathrm{common}} < 0$ (confirmed **reversal**);
  4. Both remain healthy & locked through `T_common`: **undecidable**.
- **Five Transparent Outcome Bins (`1,500 yr` strong-delay reference, `300 yr` substantive threshold)**:
  - **Strong Delay**: Both tolerances satisfy `Δt ≥ +1,500 yr` (exact or lower bound);
  - **Moderate Delay**: Both positive, at least one in `[+300, +1,500) yr`;
  - **Tiny / Null**: Both `|Δt| < 300 yr`;
  - **Reversed**: Both `Δt ≤ -300 yr` (exact or upper bound);
  - **Undecidable / Tolerance-Split**: Both locked at `T_end`, or `tol12` and `tol13` disagree on category (both reported verbatim).
- **Secondary Dynamical Diagnostics**: Record seg-`1,230` state diagnostics $(a_p, e_p, \Delta\theta, \psi_{11:2})$ plus post-`1,230` `e_max`, evection libration amplitude, and proximity to the `11:2` resonance condition $11 n_p - 2 n_b - 9\dot{\varpi}_p \approx 0$ to identify physical predictors of strong delay vs tiny/reversed response.
