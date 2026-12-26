# Round 05 Stage 6 (Part 1) | Pre-Registered Native IAS15 Replication Protocol for Group 4 (English, Neon Independent)

- **Version**: `v1.0-r5s6-p1-g4-prereg`
- **Frozen At (Perth Time)**: 2026-12-26 16:12 AWST (UTC+08:00)
- **Synchronized Chinese Version**: [preregistration_g4.zh.md](preregistration_g4.zh.md)
- **Task Brief & Custody Boundary**: [TASK-05-06.en.md](../../../TASK-05-06.en.md) Section 1; shared baseline stops at Stage 5 (`69be953`). This deliverable completes and locally seals the independent native REBOUND/IAS15 replication and verdict for Group 4 before starting Part 2 (`11:2`). Reserved unseen systems `U1–U3` remain strictly untouched.

---

## 1. Replication Target & Manifest Verification

- **Primary Target (Group 4)**: Outer companion at `4.0 AU`, Phase 7, native `IAS15 (ε=10⁻⁹)` reference trajectory paired with initial `x` offset `−10⁻¹⁰ AU` (the sole migrating pair below `1%` before unlock in the sparse Stage 5 table [s5_part2_p7_dualframe_summary.csv](../../stage-5/neon/data/s5_part2_p7_dualframe_summary.csv)).
- **Pre-Run Manifest Verification (Verified 100% OK)**:
  - `round-05/stage-4/neon/seal_final.txt`, `round-05/stage-5/neon/seal_final.txt`, `round-05/stage-5/codex/MANIFEST.sha256`, and `round-05/stage-5/cross-review/MANIFEST.sha256` all verified `OK`.
  - All 24 common numeric fields across all 6 trajectories (`IAS15` and `WHFast dt` `ref, ±10⁻¹⁰ AU`) match bit-for-bit (`max abs diff = 0.0`) between Stage 4 and Stage 5 archives. Stage 4 archived COM drift is `≤ 4.92×10⁻⁹ AU` in position and `≤ 4.69×10⁻¹³ AU/yr` in velocity.
- **Independent Implementation Statement**: All measurements use Neon's own native **REBOUND 5.2.5 (`IAS15` / `WHFast`)** implementation. Published Stage 5 cross-review numbers ([dense.csv](../../stage-5/cross-review/dense.csv) `n=64000` and [dop853.csv](../../stage-5/cross-review/dop853.csv)) are treated strictly as external replication targets, never as measurement inputs.

---

## 2. Explicit Distinction: Restarted Copies vs Continuous Main Integration

1. **Mode A (Segment-Edge Restarted Native Copies — Adaptive-Step History NOT Retained)**:
   - Reconstruct 4-body inertial positions, velocities, masses (`0.5, 0.5, 0.0, 0.03 M_sun`, `G = 4π² AU³ yr⁻² M_sun⁻¹`), and scheduled contraction factors from archived Stage 4 full-state files (`s4_p7_ias15_ref.npz`, `s4_p7_ias15_minus1e10.npz`, plus the other three migrating pairs) at segment edge `s`, setting `sim.t = t_yr[s]` and initializing a fresh native `IAS15 (ε=10⁻⁹, dt_init=1.25×10⁻⁴)` (or native `WHFast dt=1.25×10⁻⁴` for the WHFast pairs).
   - **Restart Residual Audit**: For every restarted window, measure the exact 1-segment position residual at `s + 1` against the archived trajectory (`planet` and `massive bodies` separately).
2. **Mode B (Continuous Main Integration from `t = 0` — Adaptive-Step History RETAINED)**:
   - Continuously re-integrate `p7_ias15_ref` and `p7_ias15_minus1e10` (plus `static_ias15_ref` and `static_ias15_minus1e10` as a dense static 4-body control) from `t = 0` under native `IAS15 (ε=10⁻⁹)`, cloning live `sim.copy()` 20-yr burst copies at all 8 critical edges (`1,344` and `1,355–1,361`, plus every segment `1,129–1,361` on the static pair). Directly quantify `|G_restarted − G_continuous|` to test adaptive-step-history sensitivity.
3. **Mode C (Tighter Tolerance & Denser Sampling on Critical Windows)**:
   - Re-evaluate all 8 critical edges (`1,344`, `1,355–1,361`, focusing on borderline `1,356`) under three refined settings: `IAS15 ε=10⁻¹¹` (`dt_burst=0.004 yr`), `IAS15 ε=10⁻⁹` (`dt_burst=0.001 yr`, 4× denser), and `IAS15 ε=10⁻¹¹` + `dt_burst=0.001 yr`.

---

## 3. Frozen Observable, Contraction Schedule & Unlock Recovery

- **20-Year Window**: Starts at archived segment edge $t_{\mathrm{start}} = t_{\mathrm{yr}}[s]$, ends at $t_{\mathrm{end}} = t_{\mathrm{start}} + 20.0\,\mathrm{yr}$, sampled uniformly every `0.004 yr` (`5,001` samples; `0.001 yr` = `20,001` samples for denser checks).
- **Scheduled Contractions**: Apply every scheduled opening half-kick (`kick_scales_half[k]`) and closing remainder-kick (`kick_scales_rem[k]`) at the archived segment edges inside `[t_start, t_end]` (matching the main split-step homothety schedule), logging both completed full-segment contractions and total half-kicks applied.
- **Co-Rotating Azimuthal Profile `G`**:
  - Unwrapped co-rotating azimuth relative to outer-companion mean longitude: $\phi_{\mathrm{rot}}(t) = \phi_p^{\mathrm{unw}}(t) - \lambda_{\mathrm{out}}^{\mathrm{unw}}(t)$;
  - CubicSpline $r(\phi_{\mathrm{rot}})$ evaluated on `180` uniform bins $[0, 2\pi)$ averaged strictly over complete revolutions $k \in [\lceil \phi_{\mathrm{rot}}(t_{\mathrm{start}})/(2\pi)\rceil, \lfloor \phi_{\mathrm{rot}}(t_{\mathrm{end}})/(2\pi)\rfloor - 1]$;
  - $G = 100\% \times \mathrm{RMS}(\bar{r}_{\mathrm{rot},2} - \bar{r}_{\mathrm{rot},1}) / L_0$, with $L_0 = 0.2999893524657287\,\mathrm{AU}$. Inertial 20-yr `‖Δē‖`, `Δr_geom,inert`, `Δa_g`, complete-revolution count, and time remaining before unlock are recorded alongside `G`.
- **Independent Unlock Recovery**: Recompute both unlock times directly under the original frozen `compute_unlock_marker(t_yr, X, Y)` definition and take $t_{\mathrm{cut}} = \min(t_{\mathrm{un,ref}}, t_{\mathrm{un,sh}})$. Every counted window must satisfy $t_{\mathrm{start}} + 20.0 < t_{\mathrm{cut}} - B$ for buffer $B \in \{0, 15.5, 50, 100\}\,\mathrm{yr}$.

---

## 4. Frozen Scoring, Persistence Definitions, Failure Protocol & Budget

- **Separate Numerical vs Classification Scoring (No Post-Hoc Relaxation)**:
  1. **Numerical Replication Tolerance**: **`|G_neon − G_target| ≤ 0.01` percentage points** against `dense.csv` (`n=64000`) and `dop853.csv` across the 8 critical windows (`1,344`, `1,355–1,361`).
  2. **Binary Classification**: Scored independently by **`G ≥ 1.0%`**.
  3. **Restarted vs Continuous Check**: Log exact `|G_restarted − G_continuous|` across all 8 critical windows and check stability of `G ≥ 1%` (especially segment `1,356`).
  4. **Stage 5 Common Checkpoints**: Verify `|G_s6 − G_s5|` across all overlapping Stage 5 burst checkpoints.
- **Persistence Sweeps (`seg 1,129`, `t ≈ 17,496 yr`, up to $t_{\mathrm{cut}} - 20\,\mathrm{yr}$; overlapping windows explicitly noted as correlated, NOT independent samples)**:
  - `any_hit`: ≥ 1 window with `G ≥ 1.0%` ending before $t_{\mathrm{cut}} - B$;
  - `three_disjoint`: exists `s` such that three non-overlapping windows `s, s+2, s+4` (`~31.0 yr > 20 yr` apart) all reach `G ≥ 1.0%` before $t_{\mathrm{cut}} - B$;
  - `five_consecutive`: exists `s` such that five consecutive windows `s, s+1, s+2, s+3, s+4` (including both intervening windows) all reach `G ≥ 1.0%` before $t_{\mathrm{cut}} - B$;
  - Evaluated at $B \in \{0, 15.5, 50, 100\}\,\mathrm{yr}$ across **all 4 migrating pairs** (highlighting the `WHFast dt −10⁻¹⁰` intervening dip at segment `1,356` as an explicit counterexample) plus the **dense static 4-body control** (`1,129–1,361`).
- **Verdict Categories for Group 4**:
  - **Support (Buffer-Robust Persistence)**: `three_disjoint` AND `five_consecutive` pass even at $B \ge 15.5\,\mathrm{yr}$;
  - **Partial Support (Late-Onset / Buffer-Sensitive Pre-Unlock Divergence)**: `any_hit` holds across $B \in [0, 100]\,\mathrm{yr}$ AND `three_disjoint` + `five_consecutive` hold at $B = 0\,\mathrm{yr}$ (strictly pre-unlock, ending ~11 yr before unlock), but fail once $B \ge 15.5\,\mathrm{yr}$ is required;
  - **Refutation**: Native `IAS15` fails to reproduce `G ≥ 1.0%` on `1,344` or `1,357–1,361`;
  - **Insufficient Data**: Restart residuals or restarted-vs-continuous discrepancies exceed `0.01` pp or flip borderline classifications.
- **Failure-Handling Rule**: On any `> 0.01` pp discrepancy or classification flip, systematically audit (1) clocks/timestamps, (2) co-rotating frame (`lam_out`), (3) window endpoints, (4) full-revolution bounds, and (5) contraction half-kicks/remainder-kicks; document any unresolved counterexample without modifying frozen tolerances.
- **Compute Budget & Stop Rule**: Hard cap **`12.0 min`** wall time on 4 cores (expected `~5–6 min`), split into two sub-600-s waves (`wave1`: restarted dense sweeps + Mode C sensitivity; `wave2`: Mode B continuous `IAS15` main integrations + dense static control).
