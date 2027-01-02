# Round 05 Stage 21 (Neon Independent) Final Report (Stage 22 Corrected Edition)

> **Correction Notice**: Full revised edition generated in Stage 22 Part A from the read-only original `round-05/stage-21/neon/report.en.md` (see [stage21_stage20_errata.en.md](stage21_stage20_errata.en.md) and [stage21_report_line_diffs.csv](stage21_report_line_diffs.csv)). Narrows the `P-B2c` small-offset claim, separates all three `j1_w−` arms and four ineligible `ρ₁` entries, removes physical escape/chaos language, and adds Section 2.3 technical audits. Originals remain untouched.

> **Timestamp (Perth time)**: `2026-12-30T23:52:00+08:00`
> **Pinned References & Scope**: Strictly limited to `V1` Phase 9 (`p09`), window `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr), Stage 20 archive `87aa7ec` (`replay-review.sh --verify` PASSED), and Stage 21 shared inputs `166a929` (`MANIFEST.sha256` PASSED; `alpha` parsed exclusively via `float.fromhex(alpha_hex)`). History (`C128 / N96`), provider (`C / N`), and implementation (`Codex / Neon`) are tagged separately; evidence layers (`archived_rescore`, `native_replay`, `s20_reuse`, `new_experiment`) are strictly separated. `U1–U3` remain sealed; prior archives and `shared/` are read-only; all writes live under `round-05/stage-21/neon/`.
> **Seal Chain**: `seal_A_prereg.txt` (`0d8dc70`) → `seal_A_final.txt` (`2228b43`) → `seal_B_prereg.txt` (`57338da`) → `seal_final.txt`.

---

## 1. Executive Summary & Core Findings

### 1.1 Part A: Stage 20 Independent Audit, Native Replay & Complete Corrections (Sealed in [verdict_A.en.md](../../../stage-21/neon/verdict_A.en.md) / `2228b43`)
- **A1 Two-Path Sign-Reversal & Cancellation Rescore (`archived_rescore`, raw `.npz` of both teams)**:
  - Confirmed both falsifiable cross-review findings: (1) at `128k` across the `16` `(center, window)` combinations (`1730, 1740, late, full`), BOTH Codex and Neon yield **exactly `10/16`** simultaneous cross-path reversals of `E` and `P`, with **`6/16` non-reversing counterexamples** (`C128 · C/N` on `late, full` and `N96 · C/N` on `full`, all `E > 0, P < 0` on both paths); across the `80` nonzero segment boundaries, only **`30/80`** reverse both signs; (2) for `C128 · C` at `1740, r = 1`, scalar projected cancellation is **`94.45%`** (Codex `94.453%`, Neon `94.452%`; `C128 · N` is `96.136%`) — NOT `> 99.9%` — whereas channel vector-norm cancellation is **`99.979%`** and response residual is `ρ₁ = 0.01747` (three strictly distinct quantities). All `16/16` cells remain `mixed` under the `2×` dominance rule (Figure 1).
- **A2 Native Replay (`native_replay`, unmodified `rk8_s20.c`)**: All `4/4` coupled 80-ODE replays (`C128 · C` & `N96 · N` at `96k, 128k`) completed 20 segments with `0` guards and **`0` IEEE-754 `uint64` diff bits (`max_abs_diff = 0.0`)** on `edges_80` and `dense_48` ([data/a2_native_twopath_replay.csv](../../../stage-21/neon/data/a2_native_twopath_replay.csv)).
- **A3–A4 Numeric Errata, Orbital-Phase Offsets & Corrections Package ([corrections/](../../../stage-21/neon/corrections/))**: Fixed `3` `N96 · C` `G_min` prints (`0.0002607 → 0.0002614`), `2` `C128 · C` `ρ` roundings (`0.01609 → 0.01608`, `0.01778 → 0.01777`), and narrowed `N96 1740` `a₁(λ)` monotonic rise; independently confirmed `N96 · N` barycentre-distance extrema offsets (`+8.45` d after apoapsis, `−3.27` d before periapsis, `−11.59` d before next apoapsis, `293.60°` sweep; `184/247` interior valleys closer to apoapsis, `247/248` peaks closer to periapsis at `32k`/seg; 1-step `~85` min `96k` native bracket difference on `N96 · C`); rebuilt Stage 19's 7-version dual SHA-256 table ([corrections/preflight_timeline_7versions_fixed.csv](../../../stage-21/neon/corrections/preflight_timeline_7versions_fixed.csv)) and Stage 20's preflight JSON ([corrections/b_preflight_checks_fixed.json](../../../stage-21/neon/corrections/b_preflight_checks_fixed.json)); corrected bilingual Stage 20 reports pass **`472/472`** rounding audits and **`81/81`** relative link checks (`0` broken).

![Stage 21 Part A1 Two-Path Audit](../../../stage-21/neon/figures/fig1_s21_a1_twopath_audit.png)

### 1.2 Part B Core Scientific Answers (`136` Planned Runs = `20` Verified Reuse + `116` Fresh Integrations)
1. **B1-1 7-Point Strength Curve (`λ ∈ (0, 0.03125, 0.125, 0.25, 0.5, 0.75, 1)`) — `P-B1a` DECISIVELY FALSIFIED: Both Histories Are Non-Monotonic and `C128` Breaks `ρ ≤ 0.02` at `λ = 1/8, 1/4`**:
   - Stage 20's 3-point sweep (`0, 1/2, 1`) hid striking small-`λ` non-monotonicity (Figure 2a–b):
     - **`C128` (`j0_ref, j1_ref`)**: At `λ = 1/32`, `q` **reverses sign to negative** (`−0.0313` at `1740`, `−0.0298` on `late`); at `λ = 1/8` (`r04`), `q` jumps to **`+0.0707`** and **`ρ = 0.03534 > 0.02`** (remaining `0.02124 > 0.02` at `λ = 1/4` with `G_D = 192.6`, 11× above `λ = 0`), before dropping back below `0.02` at `λ = 1/2` (`0.01612`). Thus `C128` exhibits **two `ρ = 0.02` crossing brackets** (`[1/32, 1/8]` upward and `[1/4, 1/2]` downward at `1740, late, full`; `[1/32, 1/8]` & `[1/8, 1/4]` at `1730`).
     - **`N96` (`j2_ref, j3_ref`)**: `ρ = 0.02` is crossed already in **`[0, 1/32]`** (`ρ(1/32) = 0.0213–0.0234` at `1740`, `0.0201–0.0223` on `late`), `q(λ)` peaks at `λ = 1/4` (`0.2394–0.2437`), **dips downward** to `0.2229–0.2272` at `λ = 1/2`, and rises again to `λ = 1` (`0.2672–0.2715`).
   - On the even grid `(0, 0.25, 0.5, 0.75, 1)`, adjacent second differences `Δ²q` change sign (`Δ²q(1/4) < 0` vs `Δ²q(1/2) > 0` across all 4 starts), disproving global concavity.
2. **B1-2 Curvature Source Decomposition (`C(q) = C(ln a₁) − C(ln b₁) = ΔC_len + ΔC_log`) — `P-B1b` Confirmed on `late` (`82.6%–108.4%`), Partially Falsified on `1740` (`56.7%–68.8%`)**:
   - Exact algebraic identities hold to `1.68e-15`. Both channel curvatures `C(ln a₁)` and `C(ln b₁)` are deeply negative (`−0.225` to `−0.462`), so positive `C(q)` is a residual difference between them. Actual-length curvature `ΔC_len` shares the sign of `C(q)` and is the majority (`> 50%`) everywhere — **`82.6%` (`C128`) and `108.4%` (`N96`, where `ΔC_log < 0`) on `late`**, versus **`56.7%–56.8%` (`C128`) and `68.8%` (`N96`) on `1740`** (where log-transform curvature `ΔC_log` still contributes `31.2%–43.3%`).
3. **B1-3 Early/Late Timing Interaction — First-Half Removal Dominates; Second-Half Removal Alone Fails to Break `N96` Cancellation; Strong Positive `I(q) = +0.6465` at `N96 1740`**:
   - First-10-segment check (`1720..1730`): `early == full` and `late == retained` agree to `rel_xi ≤ 6.93e-11`.
   - On `N96 · N`, removing `10∶2` only in the second half (`late`) barely perturbs balance (`E_late(q) = −0.00696` at `1740`, `−0.00590` on `late`, **`ρ = 0.0073–0.0076 ≤ 0.02`**). Conversely, removing `10∶2` only in the first half and switching it back on at `1730.5` (`early`) drives `q` sharply negative to **`−0.3680`** and surges `ρ` to **`0.6817`** at `1740` (`5×` larger than `full`'s `0.1349`), yielding a large resolved **positive** interaction **`I(q) = +0.6465` (`+`)** and negative `I(ρ) = −0.5433` (`−`); on `late`, `q(early) = +0.3200 > q(full) = +0.2676` gives `I(q) = −0.0465` (`−`). On `C128 · N`, `early` likewise overshoots `full` (`G_D = 142.8` vs `43.4`), giving negative `I(q) = −0.00780 / −0.00889`.
4. **B2 Initial Phase Sensitivity (`ΔM` vs `Δϖ`) & Fixed-`v₀` Direction Control — Razor-Sharp `±0.01°` Ridge on `C128`, Guard/Spread Disqualification of `j1_w−`, and Universal `ΔM ≠ Δϖ` Non-Equivalence**:
   - **Tiny `±0.01°` shifts (`mS±`) split the two histories (`P-B2a` confirmed on `N96`, decisively falsified on `C128`)**: `N96 · N` is smoothly continuous (`Δq = +0.2507 / +0.2482` vs `ref +0.2494`, `C(q) = +0.0800 / +0.0808`, `ρ ≤ 0.02` classifications unchanged), whereas **`C128 · N` breaks down at `±0.01°`**: `mS−` breaks `ρ ≤ 0.02` already at `λ = 0` (`ρ = 0.0256`), and `mS+` plunges `q(1/2)` to `−0.1648 / −0.2535`, flips `Δq` negative (`−0.0836 / −0.1123`), and flips `C(q)` to `−0.155 / −0.230` (reproduced almost identically by fixed-`v₀` control `−0.0831 / −0.1546`, proving genuine orbital dynamics).
   - **Large shifts (`±9° / ±45°`) & matched `Δφ₁₀ = ±90°` pairs (`P-B2b` decisively confirmed)**:
     - **`j1_w−` (`C128 · N`, `Δϖ = −45°`) fails common gates across all three arms (marked separately; no escape/chaos inference)**: `r00` (`10∶2` retained) triggers the **`e > 0.44` public safety guard** at seg `1726.70` (`96k`) and `1727.27` (`128k`) in Neon (Codex `96k` triggers at `1726.65`, `128k` reaches `1740`; last common complete boundary `1726`); `r16` and `r32` complete 20 segments but fail the `0.10` two-grid spread gate (`grid_D_rel = 3.81` and `1.85×10⁹`) and are marked **ineligible/unresolved** without inferring physical escape or chaos, whereas matched `j1_mL−` (`ΔM = −9°`, same `Δφ₁₀ = −90°`) completes all 20 segments and passes common gates.
     - Across every resolved `Δφ₁₀ = ±90°` pair (`C128 +90°`, `N96 −90°`, `N96 +90°`), `ΔM` and `Δϖ` differ massively in both primary basis and fixed-`v₀` control (e.g., `N96 −90°`: `C(q) = +0.035` vs `−2.503`), ruling out `φ₁₀` as a sole sufficient coordinate.
   - **Direction control (`P-B2c` narrowed: small-offset agreement holds only for `Δq` and `C(q)`, NOT `ρ`, `G`, or `2%` classification)**: At `±0.01°`, `T` and `F` agree on `Δq` and `C(q)` (and on `C128 ±0.01°`), but on `N96 · N, ΔM = −0.01°` (`j3_mS−`), `T` rises from `0.848%` to `13.197%` in `late` whereas `F` drops from `11.718%` to `0.697%` (both `Δρ` and `ΔG` reverse sign; same at `1740`), causing `4/33` (`1740`) and `5/33` (`late`) eligible nonzero combinations to cross the `2%` threshold. Large shifts (`j1_mL+`, `j3_mL−`, `j3_w−`) also flip `Δq` or `C(q)` sign.

---

## 2. Numerical Quality, Pre-Flight Audit, Mandatory Replays & Guard Events

- **Pre-Flight Checks ([data/b_preflight_checks.json](../../../stage-21/neon/data/b_preflight_checks.json))**: Sealed `src/rk8_s21.c` and `src/run_s21_b.py` remain untouched; versioned wrapper `src/run_s21_b_v2.py` made only three documented engineering updates: (1) `probes.csv` column names `x0..vy2`; (2) reporting both abs (`2.84e-14` = 1 ULP on `O(10²)`) and rel (`7.11e-17` / `1.65e-16`) vs `rk8_s20.c` plus normalized local symplecticity (`2.34e-16`); (3) cleanly saving guard-stopped runs (`j1_w− r00`) into [data/b_guard_events.csv](../../../stage-21/neon/data/b_guard_events.csv) instead of raising. All pre-flight checks passed: `16` starts SHA-256 & orthogonality `< 2.22e-16`, `200+400` ephem seams `0` diff, `336+528` probes `0.0` err, `AD vs CD4 ≤ 2.50e-12` (`1e-4`), schedule identity `early+late == full` err `0.0`, 20-seg Kepler `max_y ≤ 3.15e-10, max_M_rel ≤ 2.02e-9`, 1-seg pilots `0` diff bits (`early==r32`, `late==r00`), `20/20` Stage 20 reuse archives bitwise verified.
- **Full 136-Run Quality ([data/b_variational_quality.csv](../../../stage-21/neon/data/b_variational_quality.csv), [data/b_reuse_manifest.csv](../../../stage-21/neon/data/b_reuse_manifest.csv))**:
  - `130 / 136` runs (100% of B1 and all B2 except `j1_w−`) completed 20 segments with `0` guards and pass ALL common gates (`col_rel ≤ 4.10e-5 ≪ 0.01`, `grid_D_rel ≤ 3.83e-5 ≪ 0.10`; `j1_mL− r16` reaches `G_D = 2.91e7, cond_max = 1.44e18, symp_1740 = 348.8` yet passes `col_rel = 2.25e-11` and `grid_D_rel = 3.83e-5`). Exact `ρ²` identity holds to **`6.66e-16`** (primary) and **`4.44e-16`** (control).
  - The remaining **`6 / 136` runs (all `j1_w−`) fail common gates (marked separately without inferring physical escape or chaos)**: `2` stop on the `e > 0.44` safety guard (`r00`) and `4` fail the `0.10` cross-grid spread gate (`r16`: `grid_D_rel = 3.81`, `r32`: `1.85×10⁹`).

### 2.1 Four Mandatory Stage 20 Half-Strength Replays (`j1_ref, j3_ref` `r16`, [data/b_mandatory_s20_replay_cmp.csv](../../../stage-21/neon/data/b_mandatory_s20_replay_cmp.csv))

| Run ID | `max |Δy|` (21 edges) | `max |ΔM|` (21 edges) | `rel Δξ` (5120 pts) | `q_1740` (Stage 21) | `q_1740` (Stage 20) | `|Δq_1740|` |
|---|---:|---:|---:|---:|---:|---:|
| `j1_ref_96000_r16` | `4.42e-10` | `7.38e-06` | `1.36e-10` | `0.032240` | `0.032240` | `1.58e-10` |
| `j1_ref_128000_r16` | `1.29e-09` | `1.19e-05` | `2.94e-10` | `0.032240` | `0.032240` | `1.39e-11` |
| `j3_ref_96000_r16` | `1.37e-10` | `5.16e-06` | `7.98e-11` | `0.227188` | `0.227188` | `7.97e-09` |
| `j3_ref_128000_r16` | `1.82e-10` | `9.24e-06` | `1.41e-10` | `0.227188` | `0.227188` | `2.84e-09` |

### 2.2 Public Safety Guard Triggers ([data/b_guard_events.csv](../../../stage-21/neon/data/b_guard_events.csv))

| Run ID | Completed Segs | Steps Taken | Stop Epoch | Guard Reason | Max `e` Completed | `a` Range Completed (AU) |
|---|---:|---:|---:|---|---:|---:|
| `j1_w-_96000_r00` | `6` | `643025` | `1726.698177` | `ecc>0.44` | `0.390662` | `0.299367`–`0.345868` |
| `j1_w-_128000_r00` | `7` | `930656` | `1727.270750` | `ecc>0.44` | `0.394458` | `0.298734`–`0.345871` |

### 2.3 Stage 22 Part A Technical Audit Addendum (Seals, Cross-/Same-Version Controls, High Words & Dual Preflight Decisions)

- **`j1_w−` Guard Triggers, Step Accounting, Common Boundary & Spreads ([data/a3_j1wm_guard_and_spread.csv](../data/a3_j1wm_guard_and_spread.csv))**:
  - `r00` (retained): Neon `96k` triggers `e > 0.44` at seg `1726.698172` (`643025` recorded steps including failed step `67025`) and `128k` at seg `1727.270746` (`930656` steps including failed step `34656`); Codex `96k` triggers at seg `1726.654563` (`638838` completed steps in `audit`, failing on step `62839`) while Codex `128k` reaches `1740`. Last common complete segment boundary is **`1726`** for both teams; first `grid_D_rel > 10%` occurs at `1721.433594` (Codex) and `1721.625000` (Neon).
  - `r16 / r32` (half / full): complete 20 segments but fail the `0.10` two-grid spread gate at `1740` (`grid_D_rel`: Neon `3.81` / `1.85e+09`; Codex `402.0` / `1189.8`). All three arms are marked ineligible/unresolved without inferring physical escape or chaos.
- **Interim Seal Cache Gap ([data/a3_seal_cache_audit.csv](../data/a3_seal_cache_audit.csv))**: Stage 21 interim `seal_A_final.txt` declared `33` entries, of which `2` were untracked Python bytecode caches (`src/__pycache__/fix_s20_reports.cpython-312.pyc`, `run_s21_a.cpython-312.pyc`); all `31/31` tracked files and `192/192` entries in `seal_final.txt` are intact in Git.
- **Cross-Version Last-Bit Diffs vs Same-Version 10-Seg Controls ([data/a3_cross_and_same_version_audit.csv](../data/a3_cross_and_same_version_audit.csv))**: Cross-version differences between `rk8_s21.c` and reused `rk8_s20.c` are `≤ 2.94e-10` (4 `r16` runs) and `≤ 6.93e-11` (8 first-10-seg prefixes); all `8/8` same-version `rk8_s21.c` 10-seg prefix controls match with **`0` diff bits**, ruling out early schedule leakage.
- **Endpoint High-Word Audit ([data/a3_endpoint_highword_audit.csv](../data/a3_endpoint_highword_audit.csv), [data/a3_endpoint_projection_diff.csv](../data/a3_endpoint_projection_diff.csv))**: Stage 21 evaluated `ep_double(256/256)` rather than `anchors.bin` high words at the 20 segment boundaries. Single-body max position/velocity diffs are `6.01e-07` and `6.33e-05`, while binary barycentre diffs are `1.39e-17` and `8.88e-16`; recomputing phase projections with anchor high words changes `phaseA/B` by at most `6.66e-16` with `0` classification changes.
- **Original vs Amended 18-Probe Preflight Decisions ([data/a3_preflight_original_vs_amended.csv](../data/a3_preflight_original_vs_amended.csv))**: Under frozen `run_s21_b.py` absolute thresholds (`< 1e-14`, `< 1e-14`, `< 1e-13`), **`1`, `5`, and `4`** of 18 probes fail (max abs `2.84e-14`, `2.84e-14`, `6.43e-13` — original verdict: fail); under `run_s21_b_v2.py` amended relative thresholds, max relative values are `7.11e-17`, `1.65e-16`, `2.34e-16` (`18/18` pass). Both original and amended verdicts are preserved side by side.


---

## 3. B1: 7-Point Strength Curve, Curvature Decomposition & Early/Late Timing Interaction

### 3.1 7-Point Strength Curve (`128k`, `j1_ref` & `j3_ref` primary windows; full 4 centers × 4 windows in [data/b_metrics_all.csv](../../../stage-21/neon/data/b_metrics_all.csv), slopes in [data/b1_strength_slopes.csv](../../../stage-21/neon/data/b1_strength_slopes.csv), `ρ=0.02` brackets in [data/b1_rho002_brackets.csv](../../../stage-21/neon/data/b1_rho002_brackets.csv))

![Stage 21 Part B1 Strength Curve and Curvature Decomposition](../../../stage-21/neon/figures/fig2_s21_b1_strength_curvature.png)

| Start | Window | Arm (`λ`) | `q` | `a₁` | `b₁` | `ρ` | `G_D` | `grid_D_rel` | `ρ ≤ 0.02` |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `C128 · N` | `1740` | `r00` (`0`) | `+0.022564` | `769.451` | `752.283` | `0.01128` | `17.168` | `1.89e-10` | PASS |
| `C128 · N` | `1740` | `r01` (`0.03125`) | `-0.031307` | `305.643` | `315.363` | `0.01565` | `9.720` | `5.21e-11` | PASS |
| `C128 · N` | `1740` | `r04` (`0.125`) | `+0.070716` | `1027.477` | `957.327` | `0.03534` | `70.150` | `4.55e-11` | **FAIL** |
| `C128 · N` | `1740` | `r08` (`0.25`) | `+0.042488` | `4629.949` | `4437.351` | `0.02124` | `192.599` | `2.08e-10` | **FAIL** |
| `C128 · N` | `1740` | `r16` (`0.5`) | `+0.032240` | `668.896` | `647.674` | `0.01612` | `21.229` | `2.06e-10` | PASS |
| `C128 · N` | `1740` | `r24` (`0.75`) | `+0.035883` | `2024.718` | `1953.353` | `0.01794` | `71.371` | `3.31e-11` | PASS |
| `C128 · N` | `1740` | `r32` (`1`) | `+0.035020` | `1262.129` | `1218.694` | `0.01751` | `43.439` | `2.93e-10` | PASS |
| `C128 · N` | `late` | `r00` (`0`) | `+0.022850` | `1020.206` | `997.158` | `0.01143` | `23.049` | `1.90e-10` | PASS |
| `C128 · N` | `late` | `r01` (`0.03125`) | `-0.029755` | `371.362` | `382.577` | `0.01489` | `11.225` | `5.94e-11` | PASS |
| `C128 · N` | `late` | `r04` (`0.125`) | `+0.071806` | `1193.613` | `1110.910` | `0.03589` | `82.707` | `3.27e-11` | **FAIL** |
| `C128 · N` | `late` | `r08` (`0.25`) | `+0.042619` | `2055.173` | `1969.424` | `0.02131` | `85.766` | `1.43e-10` | **FAIL** |
| `C128 · N` | `late` | `r16` (`0.5`) | `+0.034860` | `953.235` | `920.578` | `0.01744` | `32.677` | `3.15e-10` | PASS |
| `C128 · N` | `late` | `r24` (`0.75`) | `+0.036007` | `1632.351` | `1574.620` | `0.01800` | `57.741` | `4.19e-11` | PASS |
| `C128 · N` | `late` | `r32` (`1`) | `+0.035626` | `1397.936` | `1349.010` | `0.01782` | `48.938` | `1.49e-10` | PASS |
| `N96 · N` | `1740` | `r00` (`0`) | `+0.022095` | `37.956` | `37.127` | `0.01105` | `0.829` | `1.75e-10` | PASS |
| `N96 · N` | `1740` | `r01` (`0.03125`) | `+0.046847` | `35.181` | `33.571` | `0.02342` | `1.610` | `1.19e-10` | **FAIL** |
| `N96 · N` | `1740` | `r04` (`0.125`) | `+0.110816` | `47.781` | `42.769` | `0.05535` | `5.012` | `1.41e-10` | **FAIL** |
| `N96 · N` | `1740` | `r08` (`0.25`) | `+0.243659` | `23.940` | `18.763` | `0.12123` | `5.177` | `6.96e-11` | **FAIL** |
| `N96 · N` | `1740` | `r16` (`0.5`) | `+0.227188` | `39.414` | `31.404` | `0.11315` | `8.013` | `2.43e-10` | **FAIL** |
| `N96 · N` | `1740` | `r24` (`0.75`) | `+0.241591` | `31.126` | `24.445` | `0.12023` | `6.681` | `3.21e-10` | **FAIL** |
| `N96 · N` | `1740` | `r32` (`1`) | `+0.271514` | `64.650` | `49.278` | `0.13494` | `15.373` | `1.48e-10` | **FAIL** |
| `N96 · N` | `late` | `r00` (`0`) | `+0.020481` | `50.882` | `49.850` | `0.01026` | `1.033` | `1.91e-10` | PASS |
| `N96 · N` | `late` | `r01` (`0.03125`) | `+0.044506` | `43.840` | `41.931` | `0.02226` | `1.910` | `9.28e-11` | **FAIL** |
| `N96 · N` | `late` | `r04` (`0.125`) | `+0.106589` | `33.501` | `30.114` | `0.05326` | `3.388` | `1.29e-10` | **FAIL** |
| `N96 · N` | `late` | `r08` (`0.25`) | `+0.242569` | `26.791` | `21.021` | `0.12074` | `5.773` | `4.03e-11` | **FAIL** |
| `N96 · N` | `late` | `r16` (`0.5`) | `+0.226965` | `35.022` | `27.911` | `0.11308` | `7.116` | `2.94e-10` | **FAIL** |
| `N96 · N` | `late` | `r24` (`0.75`) | `+0.250712` | `41.930` | `32.632` | `0.12476` | `9.302` | `2.67e-10` | **FAIL** |
| `N96 · N` | `late` | `r32` (`1`) | `+0.267565` | `51.420` | `39.349` | `0.13304` | `12.075` | `2.12e-10` | **FAIL** |

### 3.2 Even-Grid `(0, 0.25, 0.5, 0.75, 1)` Second Differences & Curvature Decomposition (`128k`, [data/b1_curvature_decomp.csv](../../../stage-21/neon/data/b1_curvature_decomp.csv), residuals in [data/b1_endpoint_residuals.csv](../../../stage-21/neon/data/b1_endpoint_residuals.csv))

| Center | Window | `Δ²q(1/4)` | `Δ²q(1/2)` | `Δ²q(3/4)` | `C(q)` | `C(ln a₁)` | `C(ln b₁)` | `ΔC_len` | `ΔC_log` | `ΔC_len / C(q)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C128 · C` | `1740` | `-0.030164` | `+0.013887` | `-0.004503` | `+0.003447` | `-0.3873` | `-0.3907` | `+0.001959` | `+0.001488` | `56.8`% |
| `C128 · C` | `late` | `-0.027522` | `+0.008905` | `-0.001527` | `+0.005619` | `-0.2253` | `-0.2309` | `+0.004644` | `+0.000975` | `82.7`% |
| `C128 · N` | `1740` | `-0.030172` | `+0.013891` | `-0.004506` | `+0.003448` | `-0.3875` | `-0.3909` | `+0.001956` | `+0.001492` | `56.7`% |
| `C128 · N` | `late` | `-0.027528` | `+0.008907` | `-0.001529` | `+0.005622` | `-0.2254` | `-0.2310` | `+0.004644` | `+0.000978` | `82.6`% |
| `N96 · C` | `1740` | `-0.238121` | `+0.030932` | `+0.015563` | `+0.080347` | `-0.2285` | `-0.3089` | `+0.055294` | `+0.025052` | `68.8`% |
| `N96 · C` | `late` | `-0.237799` | `+0.039427` | `-0.006892` | `+0.082919` | `-0.3787` | `-0.4617` | `+0.089881` | `-0.006962` | `108.4`% |
| `N96 · N` | `1740` | `-0.238035` | `+0.030875` | `+0.015520` | `+0.080383` | `-0.2286` | `-0.3090` | `+0.055329` | `+0.025054` | `68.8`% |
| `N96 · N` | `late` | `-0.237692` | `+0.039351` | `-0.006894` | `+0.082942` | `-0.3788` | `-0.4617` | `+0.089907` | `-0.006965` | `108.4`% |

### 3.3 Early/Late Timing Factorial (`128k`, [data/b1_timing_interaction.csv](../../../stage-21/neon/data/b1_timing_interaction.csv), first-10-seg check in [data/b1_timing_first10_check.csv](../../../stage-21/neon/data/b1_timing_first10_check.csv))

![Stage 21 Part B1 Timing Interaction](../../../stage-21/neon/figures/fig3_s21_b1_timing_interaction.png)

| Center | Window | Metric | `retained` | `early` | `late` | `full` | `E_early` | `E_late` | Interaction `I` (sign) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `C128 · N` | `1740` | `q` | `0.022564` | `0.037837` | `0.027545` | `0.035020` | `+0.015272` | `+0.004980` | `-0.007797` (`-`) |
| `C128 · N` | `1740` | `rho` | `0.01128` | `0.01892` | `0.01377` | `0.01751` | `+0.00763` | `+0.00249` | `-0.00390` (`-`) |
| `C128 · N` | `1740` | `G_D` | `17.168` | `142.838` | `9.555` | `43.439` | `+125.670` | `-7.613` | `-91.786` (`-`) |
| `C128 · N` | `late` | `q` | `0.022850` | `0.038108` | `0.029257` | `0.035626` | `+0.015258` | `+0.006407` | `-0.008889` (`-`) |
| `C128 · N` | `late` | `rho` | `0.01143` | `0.01905` | `0.01465` | `0.01782` | `+0.00763` | `+0.00323` | `-0.00446` (`-`) |
| `C128 · N` | `late` | `G_D` | `23.049` | `180.038` | `8.734` | `48.938` | `+156.990` | `-14.315` | `-116.785` (`-`) |
| `N96 · N` | `1740` | `q` | `0.022095` | `-0.368042` | `0.015131` | `0.271514` | `-0.390138` | `-0.006965` | `+0.646521` (`+`) |
| `N96 · N` | `1740` | `rho` | `0.01105` | `0.68174` | `0.00757` | `0.13494` | `+0.67070` | `-0.00348` | `-0.54332` (`-`) |
| `N96 · N` | `1740` | `G_D` | `0.829` | `1.543` | `1.251` | `15.373` | `+0.713` | `+0.422` | `+13.409` (`+`) |
| `N96 · N` | `late` | `q` | `0.020481` | `0.319980` | `0.014577` | `0.267565` | `+0.299499` | `-0.005904` | `-0.046511` (`-`) |
| `N96 · N` | `late` | `rho` | `0.01026` | `0.16370` | `0.00729` | `0.13304` | `+0.15345` | `-0.00297` | `-0.02770` (`-`) |
| `N96 · N` | `late` | `G_D` | `1.033` | `3.699` | `1.225` | `12.075` | `+2.666` | `+0.192` | `+8.185` (`+`) |

---

## 4. B2: Initial Phase Sensitivity (`ΔM` vs `Δϖ`), Matched `Δφ₁₀` Pairs & Fixed-`v₀` Control

Figure 4 displays phase sensitivity, matched `Δφ₁₀ = ±90°` pairs, and direction-control comparisons (full tables: [data/b2_phase_primary_and_control.csv](../../../stage-21/neon/data/b2_phase_primary_and_control.csv), [data/b2_phase_shifts_and_curvature.csv](../../../stage-21/neon/data/b2_phase_shifts_and_curvature.csv), [data/b2_matched_phi10_pairs.csv](../../../stage-21/neon/data/b2_matched_phi10_pairs.csv)).

![Stage 21 Part B2 Phase Sensitivity and Direction Control](../../../stage-21/neon/figures/fig4_s21_b2_phase_sensitivity.png)

### 4.1 All 14 B2 Starts: Primary Transported Basis vs Fixed-`v₀` Control (`128k`, `1740` & `late`)

| Center | Shift (`ΔM, Δϖ`) | Window | `q(0)` | `q(1/2)` | `q(1)` | `Δq` (sign) | `C(q)` | `ρ(0 / 1/2 / 1)` | Control `Δq'` | Control `C(q')` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C128 · N` | `ref` (`ΔM=+0°, Δϖ=+0°`) | `1740` | `+0.02256` | `+0.03224` | `+0.03502` | `+0.01246` (`+`) | `+0.00345` | `0.0113` / `0.0161` / `0.0175` | `+0.01246` | `+0.00345` |
| `C128 · N` | `ref` (`ΔM=+0°, Δϖ=+0°`) | `late` | `+0.02285` | `+0.03486` | `+0.03563` | `+0.01278` (`+`) | `+0.00562` | `0.0114` / `0.0174` / `0.0178` | `+0.01278` | `+0.00562` |
| `C128 · N` | `mS-` (`ΔM=-0.01°, Δϖ=+0°`) | `1740` | `+0.05118` | `+0.05153` | `+0.05209` | `+0.00091` (`+`) | `-0.00010` | `0.0256` / `0.0258` / `0.0260` | `+0.00091` | `-0.00011` |
| `C128 · N` | `mS-` (`ΔM=-0.01°, Δϖ=+0°`) | `late` | `+0.05138` | `+0.05188` | `+0.05209` | `+0.00070` (`+`) | `+0.00014` | `0.0257` / `0.0259` / `0.0260` | `+0.00070` | `+0.00014` |
| `C128 · N` | `mS+` (`ΔM=+0.01°, Δϖ=+0°`) | `1740` | `+0.03194` | `-0.16481` | `-0.05165` | `-0.08359` (`-`) | `-0.15495` | `0.0160` / `0.0841` / `0.0265` | `-0.08314` | `-0.15462` |
| `C128 · N` | `mS+` (`ΔM=+0.01°, Δϖ=+0°`) | `late` | `+0.03265` | `-0.25351` | `-0.07961` | `-0.11226` (`-`) | `-0.23003` | `0.0163` / `0.1338` / `0.0415` | `-0.11197` | `-0.22971` |
| `C128 · N` | `mL-` (`ΔM=-9°, Δϖ=+0°`) | `1740` | `-1.75459` | `-1.75084` | `-0.16075` | `+1.59384` (`+`) | `-0.79317` | `0.7051` / `0.7041` / `0.0862` | `+1.31389` | `-0.61553` |
| `C128 · N` | `mL-` (`ΔM=-9°, Δϖ=+0°`) | `late` | `-1.75304` | `-1.75083` | `-1.88311` | `-0.13007` (`-`) | `+0.06724` | `0.7047` / `0.7041` / `0.7368` | `+0.11196` | `-0.01274` |
| `C128 · N` | `mL+` (`ΔM=+9°, Δϖ=+0°`) | `1740` | `-0.09100` | `+0.24729` | `-0.12481` | `-0.03381` (`-`) | `+0.35519` | `0.0473` / `0.1236` / `0.0644` | `+0.20761` | `+0.90114` |
| `C128 · N` | `mL+` (`ΔM=+9°, Δϖ=+0°`) | `late` | `-0.01392` | `+0.21242` | `+0.01029` | `+0.02420` (`+`) | `+0.21423` | `0.0135` / `0.1385` / `0.0491` | `+0.25131` | `+0.55171` |
| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `1740` | — (`r00:guard`) | — (`r16:grid_fail`) | — (`r32:grid_fail`) | — (`ineligible`) | — | — / — / — (`3 arms ineligible`) | — | — |
| `C128 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `late` | — (`r00:guard`) | — (`r16:grid_fail`) | — (`r32:grid_fail`) | — (`ineligible`) | — | — / — / — (`3 arms ineligible`) | — | — |
| `C128 · N` | `w+` (`ΔM=+0°, Δϖ=+45°`) | `1740` | `-0.48196` | `-0.55134` | `-0.61352` | `-0.13156` (`-`) | `-0.00359` | `0.2364` / `0.2689` / `0.2975` | `-0.11555` | `+0.08977` |
| `C128 · N` | `w+` (`ΔM=+0°, Δϖ=+45°`) | `late` | `-0.48169` | `-0.55177` | `-0.61316` | `-0.13146` (`-`) | `-0.00434` | `0.2363` / `0.2692` / `0.2973` | `-0.11632` | `+0.08842` |
| `N96 · N` | `ref` (`ΔM=+0°, Δϖ=+0°`) | `1740` | `+0.02210` | `+0.22719` | `+0.27151` | `+0.24942` (`+`) | `+0.08038` | `0.0110` / `0.1131` / `0.1349` | `+0.24942` | `+0.08038` |
| `N96 · N` | `ref` (`ΔM=+0°, Δϖ=+0°`) | `late` | `+0.02048` | `+0.22696` | `+0.26757` | `+0.24708` (`+`) | `+0.08294` | `0.0103` / `0.1131` / `0.1330` | `+0.24708` | `+0.08294` |
| `N96 · N` | `mS-` (`ΔM=-0.01°, Δϖ=+0°`) | `1740` | `+0.01854` | `+0.22391` | `+0.26925` | `+0.25071` (`+`) | `+0.08001` | `0.0093` / `0.1115` / `0.1338` | `+0.24931` | `+0.07827` |
| `N96 · N` | `mS-` (`ΔM=-0.01°, Δϖ=+0°`) | `late` | `+0.01692` | `+0.22401` | `+0.26539` | `+0.24847` (`+`) | `+0.08286` | `0.0085` / `0.1116` / `0.1320` | `+0.24701` | `+0.08173` |
| `N96 · N` | `mS+` (`ΔM=+0.01°, Δϖ=+0°`) | `1740` | `+0.02559` | `+0.23047` | `+0.27382` | `+0.24822` (`+`) | `+0.08077` | `0.0128` / `0.1148` / `0.1361` | `+0.24963` | `+0.08260` |
| `N96 · N` | `mS+` (`ΔM=+0.01°, Δϖ=+0°`) | `late` | `+0.02398` | `+0.22989` | `+0.26978` | `+0.24580` (`+`) | `+0.08301` | `0.0120` / `0.1145` / `0.1341` | `+0.24729` | `+0.08420` |
| `N96 · N` | `mL-` (`ΔM=-9°, Δϖ=+0°`) | `1740` | `+2.73580` | `+2.76092` | `+2.71683` | `-0.01897` (`-`) | `+0.03461` | `1.0000` / `1.0000` / `1.0000` | `+0.01422` | `-0.11006` |
| `N96 · N` | `mL-` (`ΔM=-9°, Δϖ=+0°`) | `late` | `+2.73500` | `+2.73156` | `+2.69969` | `-0.03530` (`-`) | `+0.01422` | `1.0000` / `1.0000` / `1.0000` | `+0.06335` | `-0.04326` |
| `N96 · N` | `mL+` (`ΔM=+9°, Δϖ=+0°`) | `1740` | `+2.81870` | `+2.78061` | `+2.92471` | `+0.10601` (`+`) | `-0.09109` | `1.0000` / `1.0000` / `1.0000` | `+0.17370` | `-0.15359` |
| `N96 · N` | `mL+` (`ΔM=+9°, Δϖ=+0°`) | `late` | `+2.81744` | `+2.76249` | `+2.95059` | `+0.13315` (`+`) | `-0.12153` | `1.0000` / `1.0000` / `0.9999` | `+0.21771` | `-0.20420` |
| `N96 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `1740` | `+2.78190` | `+0.17646` | `+2.57658` | `-0.20532` (`-`) | `-2.50278` | `0.8834` / `0.9887` / `0.8594` | `-0.32854` | `+2.15526` |
| `N96 · N` | `w-` (`ΔM=+0°, Δϖ=-45°`) | `late` | `+2.81409` | `-0.76486` | `+2.81983` | `+0.00573` (`+`) | `-3.58182` | `0.8869` / `0.8918` / `0.8997` | `+0.85311` | `+0.70416` |
| `N96 · N` | `w+` (`ΔM=+0°, Δϖ=+45°`) | `1740` | `+1.27400` | `+1.29989` | `+1.48015` | `+0.20616` (`+`) | `-0.07719` | `1.0000` / `1.0000` / `1.0000` | `+0.54918` | `-0.20742` |
| `N96 · N` | `w+` (`ΔM=+0°, Δϖ=+45°`) | `late` | `+1.34294` | `+1.27598` | `+1.50950` | `+0.16656` (`+`) | `-0.15024` | `0.9999` / `0.9994` / `0.9997` | `+0.42631` | `-0.39740` |

### 4.2 Matched `Δφ₁₀ = ±90°` Pairwise Comparison (`mL±` vs `w±`, `128k`)

| Center | `Δφ₁₀` | Window | `Δq(mL)` | `Δq(w)` | `Δq(mL) − Δq(w)` (sign) | `C(q, mL)` | `C(q, w)` | `ρ₁(mL / w)` | Control `Δq'(mL)−Δq'(w)` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `C128 · N` | `-90°` | `1740` | `+1.59384` | — | — (`ineligible`) | `-0.79317` | — | `0.0862` / — (`r32:ineligible`) | — (`ineligible`) |
| `C128 · N` | `-90°` | `late` | `-0.13007` | — | — (`ineligible`) | `+0.06724` | — | `0.7368` / — (`r32:ineligible`) | — (`ineligible`) |
| `C128 · N` | `90°` | `1740` | `-0.03381` | `-0.13156` | `+0.09775` (`+`) | `+0.35519` | `-0.00359` | `0.0644` / `0.2975` | `+0.32316` (`+`) |
| `C128 · N` | `90°` | `late` | `+0.02420` | `-0.13146` | `+0.15567` (`+`) | `+0.21423` | `-0.00434` | `0.0491` / `0.2973` | `+0.36763` (`+`) |
| `N96 · N` | `-90°` | `1740` | `-0.01897` | `-0.20532` | `+0.18635` (`+`) | `+0.03461` | `-2.50278` | `1.0000` / `0.8594` | `+0.34277` (`+`) |
| `N96 · N` | `-90°` | `late` | `-0.03530` | `+0.00573` | `-0.04104` (`-`) | `+0.01422` | `-3.58182` | `1.0000` / `0.8997` | `-0.78976` (`-`) |
| `N96 · N` | `90°` | `1740` | `+0.10601` | `+0.20616` | `-0.10015` (`-`) | `-0.09109` | `-0.07719` | `1.0000` / `1.0000` | `-0.37548` (`-`) |
| `N96 · N` | `90°` | `late` | `+0.13315` | `+0.16656` | `-0.03341` (`-`) | `-0.12153` | `-0.15024` | `0.9999` / `0.9997` | `-0.20861` (`-`) |

---

## 5. Honest Part B Preregistration Grading

| Prediction | Observed Key Evidence | Final Verdict |
|---|---|---|
| **P-B1a** (Monotone concave `N96`, single `ρ=0.02` bracket, `C128` keeps `ρ ≤ 0.02` at all 7 `λ`) | `C128` flips `q` negative at `λ=1/32` (`−0.0313`) and **breaks `ρ ≤ 0.02`** at `λ=1/8, 1/4` (`0.0353, 0.0212`, two crossing brackets); `N96` dips on `[1/4, 1/2]`; `Δ²q` flips sign on both histories (`Δ²q(1/4)<0, Δ²q(1/2)>0`) | **DECISIVELY FALSIFIED** (reveals strong small-`λ` non-monotonicity) |
| **P-B1b** (`ΔC_len` shares sign of `C(q)` and exceeds `70%` share) | `ΔC_len` matches sign and is majority (`> 50%`) everywhere: `82.6%–108.4%` on `late` (`> 70%`), but `56.7%–68.8%` on `1740` (where `ΔC_log` contributes `31.2%–43.3%`) | **PARTIALLY CONFIRMED / PARTIALLY FALSIFIED ON `1740`** |
| **P-B1c** (`|E_early| > |E_late|` and resolved negative `I(q) < 0` on `N96`) | `|E_early| ≫ |E_late|` strongly confirmed (`late` preserves `ρ ≤ 0.0076`); however `early` drives `q` to `−0.3680` (`ρ = 0.6817`) at `1740`, producing strongly **positive** `I(q) = +0.6465` (`late` is negative `−0.0465`; `C128` negative on both) | **PARTIALLY CONFIRMED / FALSIFIED ON `N96 1740` INTERACTION SIGN** |
| **P-B2a** (Smooth continuity & preserved `ρ ≤ 0.02` at `±0.01°` on both `j1, j3`) | `N96 · N` is smoothly continuous; `C128 · N` breaks `ρ ≤ 0.02` already at `λ=0` under `−0.01°` (`0.0256`) and flips `Δq = −0.0836`, `C(q) = −0.155` under `+0.01°` (confirmed by direction control) | **CONFIRMED ON `N96` / DECISIVELY FALSIFIED ON `C128`** |
| **P-B2b** (Large resolved `ΔM` vs `Δϖ` non-equivalence within matched `Δφ₁₀ = ±90°` pairs) | `j1_w−` is marked ineligible/unresolved across all three arms (`r00` guard stop, `r16/r32` cross-grid failure; no escape/chaos inference) while `j1_mL−` qualifies; all three eligible pairs (`C128 +90°`, `N96 ±90°`) show large resolved differences in both primary and control | **DECISIVELY CONFIRMED** (on all 3 eligible pairs; `φ₁₀` insufficient alone) |
| **P-B2c** (Primary transported basis & fixed-`v₀` direction control agree qualitatively) | Small-offset agreement holds only for `Δq` and `C(q)`: on `N96 · N, −0.01°`, `T` and `F` reverse `Δρ`, `ΔG`, and `2%` status (`late`: `0.848%→13.197%` vs `11.718%→0.697%`), causing `4/33` (`1740`) and `5/33` (`late`) eligible nonzero combos to cross `2%`; large shifts also flip `Δq` or `C(q)` | **NARROWED / PARTIALLY FALSIFIED** (`Δq, C(q)` agree at `±0.01°`, but `ρ, G` and `2%` flags are direction-sensitive) |

---

## 6. Interpretive Limits, Environment & Replay Commands

- **Limits**: Valid strictly for `V1` Phase 9 over `1720–1740` for the specified `10∶2` / `11∶2` terms. The `j1_w−` guard stop (`r00`) and cross-grid precision failures (`r16, r32`) are numerical disqualifications and do **not** establish physical escape, chaos, permanent stability, or unique causation.
- **Automated Verification**: Every numeric table cell in both reports is programmatically formatted from raw CSVs and verified to `last_digits ≤ 0.5` ([data/report_numeric_audit.csv](../../../stage-21/neon/data/report_numeric_audit.csv)), with `0` broken relative links ([data/report_link_audit.csv](../../../stage-21/neon/data/report_link_audit.csv)).
- **Environment**: `Python 3.12.16` | `NumPy 2.5.5` | `Pandas 3.1.2` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `gcc 13.3.0` (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`).
- **Replay Commands** (from repository root):
  ```bash
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_a_v2.py --reuse-a2
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/fix_s20_reports_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode preflight
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode run_wave --grid 96000 --start-idx 0 --end-idx 58 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode run_wave --grid 128000 --start-idx 0 --end-idx 58 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode analyze
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/plot_s21.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/build_and_verify_reports.py
  sha256sum -c round-05/stage-21/neon/seal_final.txt
  ```
