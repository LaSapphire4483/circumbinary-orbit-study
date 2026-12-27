# Round 5 Stage 11 Final Report (Neon Independent Study): Replicating the 403-Year Smooth-Ramp Gap, Diagnosing Numerical Discrepancies, and Dissecting 17-Day Phase Sensitivity

[中文版](report.zh.md) · [README](README.md) · [Part 1 Preregistration](preregistration_p1.en.md) · [Part 1 Blinded Verdict (Untouched)](verdict_p1.en.md) · [Part 1 Post-Seal Diff](postseal_diff_p1_vs_s10.en.md) · [Part 2 Literature Review](literature_s11_phase.en.md) · [Part 2 Preregistration](preregistration_p2.en.md)

## 1. Audit Metadata, Isolation Record, and Commit Timeline

| Milestone | Local Commit SHA | Perth Timestamp (AWST +0800) | Manifest & SHA-256 (Root: repo root) | Notes |
|---|---|---|---|---|
| Pinned Inputs & Brief | `a254c6f` / `9ceaa0a` / `54ca93f` | Prior archived commits | All 3 inputs match `inputs.sha256` bit-for-bit | `V1` Phase 9 (`p09`) only; `U1–U3` strictly closed |
| Commit 1: Part 1 Preregistration | `7e28ea0` | `2026-12-27 19:00:19 AWST` | `seal_p1_prereg.txt` (`3e928aa0...`) | Blinded freeze of `canonical_s11.c` and `run_s11_p1.py` |
| Commit 2: Part 1 Blinded Verdict | `79466aa` | `2026-12-27 19:34:22 AWST` | `seal_p1_final.txt` (`bba9bc67...`) | Sealed before opening `smooth_pair.csv`, `disputed_paths.csv`, or Stage 10 review |
| Commit 3: Post-Seal Diff + Part 2 Prereg | `8a58c54` | `2026-12-27 19:41:42 AWST` | `seal_p2_prereg.txt` (`69016535...`) | Archived FP64 roundoff root cause; froze Part 2 design & held-out set |
| Commit 4: Final Local Seal | See delivery summary & `git log` | `2026-12-27 20:39 AWST` | `round-05/stage-11/neon/seal_final.txt` | Bilingual reports, Part 2 data/figs 2–3, full manifest (**local only, not pushed**) |

- **Shared Inputs & Shared Code**: Joined `pre1230_own_p09.npz` (`5b56a0a4...`) + `p2_p09_L20_w11_1000_tol13.npz` (`75311a67...`) with `0.0` seam diff, $H = 15.496846586151104$ yr. `src/canonical_s11.c` reuses the identical physics kernel of Neon's Stage 10 `canonical_s10.c` (13-stage Fehlberg RKF7(8), $L=20$ Chebyshev Hansen tables, exact step-boundary knots, zero extra contraction), adding only per-segment step and homothety telemetry (unit-tested to `0.0` diff vs `canonical_s10.c` and `<= 6.51e-15 AU` binary separation error).
- **Compute Volume & Zero-Guard Audit**: **100** free 200-segment integrations (`46` Part 1 + `54` Part 2), all with `guard_hits = 0` and `escaped = False` (`0` returns across all 54 Part 2 runs; `1` return only on Part 1 adaptive `tol145` for `ramp050_m025`).

---

## 2. Executive Summary

1. **Part 1A (403-Year Smooth-Ramp Gap at `m = 0.50`): Fully Replicated**. On `tol14`, `rk8_64k`, `rk8_96k`, `rk8_128k`, and `rk8_160k` (`5/6` high-precision runs), `(0.50, 0.25) = 1380`, paired `base = 1384`, and `(0.50, 0.50) = 1406`, reproducing the exact **`26`-segment (`402.918 yr`)** gap across all four clocks (`raw`, `med3`, `3-consec`, `phys`), while `tol13` gives `1380 / 1385 / 1407` (`27` segs, within `26 ± 1`). Post-seal comparison matches Codex `smooth_pair.csv` to **7–8 significant digits** on all five edge-`1301` differences.
2. **Part 1B (Two Numerical Discrepancies): One Resolved Across Codebases, One Diagnosed to the FP64 Roundoff Horizon**.
   - `m = 0.25, w = 0.50`: **Resolved**. Neon fixed-step refinement (`64k = 1446` → `96k/128k/160k/192k = 1425`) locks 4/4 grids onto exact edge **`1425`**, matching Codex `96k–160k = 1425`, with robust negative ordering vs `step_m025` (`> 1500` on `6/6` high-res; strict bound `<-75` segs / `<-1,162.3 yr`).
   - `m = 0.50, w = 0.10`: **Unresolved but Root-Caused**. Every Neon run above `10M` steps crosses (`96k–160k = 1423`, `192k = 1429`, `tol14 = 1412`, `tol145 = 1424`), whereas Codex DOP853 `64k–160k` remain locked `> 1500`. Post-seal comparison of `N160` vs `C160` pinpoints **opposite-sign uncompensated IEEE-754 FP64 binary phase roundoff** (`|Δa_b| = 1.00e-12 AU`, `Δλ_b = −2.01e-6 rad` after ~`43,000` binary orbits at edge `1400`), amplified across a separatrix knife-edge at `1395–1405`.
   - **Stage 10 Section 4.1 Erratum**: Direct re-audit confirms `max |Δθ_phys − Δθ_can| = 4.065404°` (`1300` group) and `2.119996°` (`1360` group), with `0/42` event changes; archived CSV was accurate and Stage 10 reports remain untouched.
3. **Part 2 (Why Does a ~17-Day Delay Alter the Long-Term Verdict?): Disjoint Converged Windows, an `8.49`-Hour Cliff, and Impulsive Velocity-Jump Triggering**.
   - **Multiple Disjoint Converged Windows (Topology S2 Confirmed)**: Across `[-17 d, +17 d]` (`m ∈ [0.4970, 0.5030]`), `15/17` points in the 13-point `2.83`-day uniform scan + 4 pre-registered held-out samples converge to **exact 0-edge agreement** between `rk8_96k` and `rk8_128k` (`4/4` held-out predictions matched; only leftmost `0.4970` and `0.4980` split), exposing two disjoint locked windows separated by a smooth U-shaped crossing trough:
     - **Locked Window #1**: `[0.4985, 0.5000]` (`5/5` converged `> 1500`, width `>= 8.5 d`)
     - **Converged Crossing Trough**: `[0.5005, 0.5015]` (`4/4` converged: `1459 → 1381 → 1376 → 1380`)
     - **Locked Window #2**: `[0.5020, 0.5025625]` (`3/3` converged `> 1500`, width `>= 3.2 d`)
     - **`8.49`-Hour (`0.3538 d`) Converged Cliff**: 3-level bisection isolates `0.5025625` (`+14.504 d`, locked `> 1500`) vs `0.5026250` (`+14.858 d`, unlocks at `1386`) — a **`> 114`-segment (`> 1,767 yr`) jump across just `8.49 hours` (`~4.5%` of one binary orbit)**, confirmed **3/3 identically** on `rk8_96k`, `rk8_128k`, and `rk8_160k` (smallest resolved timescale `<= 0.3538 d`)!
   - **Three-Way Mechanistic Disentanglement (`7/7` exact 0-edge convergence)**:
     - For the exact same `+16.98`-day shift (`0.500 → 0.503`): instantaneous steps (`w = 0`, $\Delta\mathbf{v} \neq 0$) plunge `<-125` segments (`>1500 → 1375`); **an ultra-short `11.32`-day binary-orbit smooth taper (`w = 0.002`, $\Delta\mathbf{v} \equiv 0$, preserving localized planetary phase) COMPLETELY ERASES the cliff** (`>1500` at both `0.500` and `0.503`!); and a multi-orbit smooth taper (`w = 0.02`, `113.2 d`) **flips the sign to `+13` segments** (`1389 → 1402`)!
     - Combined with three converged similar-$\psi_{10}$ (`Δψ_10 = 0.21°–2.95°`), opposite-outcome counterexamples, this shows the 17-day / 8.5-hour cliff is triggered by the **discontinuous canonical-to-physical velocity impulse $\Delta\mathbf{v}$ pushing trajectories across a folded escape-basin boundary**, while no single resonant angle $\psi_{10}$ suffices to predict long-term fate.

---

## 3. Part 1 Summary & Post-Seal Comparison (Commit 2 Verdict Preserved Untouched)

![Figure 1: Part 1 403-year smooth-ramp gap, disputed-path refinement ladder, and divergence growth](figures/fig1_s11_p1_verification.png)

Full blinded verdict in [verdict_p1.en.md](verdict_p1.en.md); post-seal line-by-line audit in [postseal_diff_p1_vs_s10.en.md](postseal_diff_p1_vs_s10.en.md) and [p1_postseal_diff_vs_s10.csv](data/p1_postseal_diff_vs_s10.csv):

| Audit Item | Neon Blinded Verdict (Commit 2) | Stage 10 Codex / Cross-Review | Verdict |
|---|---|---|---|
| Part 1A `(0.50, 0.25)` / `base` / `(0.50, 0.50)` | `1380 / 1384 / 1406` (`tol14`, `64k–160k`); `tol13`: `1380 / 1385 / 1407` | `1380 / 1384 / 1406` (`32k/64k`, 4 clocks) | **Replicated** (`26` segs / `402.918 yr`; `1301` diffs match to 7–8 digits) |
| Part 1B `ramp050_m025 (0.25, 0.50)` | `rk8_96k/128k/160k/192k = 1425`; `step_m025 > 1500` (`<-75` segs) | `96k/128k/160k = 1425`; `step_m025 > 1500` | **Resolved across teams** (`64k` 22-edge gap vanishes upon refinement) |
| Part 1B `ramp010_m050 (0.50, 0.10)` | `96k–160k = 1423`, `192k = 1429`, `tol14 = 1412`, `tol145 = 1424` | `64k–160k > 1500` (`abs_max = 81.057°`) | **Unresolved (root-caused)**: opposite-sign FP64 binary-phase roundoff (`2e-6 rad`) splits at `1395–1405` |
| Stage 10 Sec 4.1 Erratum | `4.065404°` (`1300`) / `2.119996°` (`1360`); `0/42` event changes | `4.065404°` / `2.119996°`; `0` changes | **Erratum confirmed** (archived CSV accurate; Stage 10 prose untouched) |

---

## 4. Part 2 Results: Fine Phase Windows, 8.49-Hour Cliff, and Mechanistic Controls

![Figure 2: Disjoint converged phase windows, 8.49-hour bisection cliff, and 3-way mechanistic controls](figures/fig2_s11_p2_phase_windows.png)

Complete event table in [p2_events.csv](data/p2_events.csv), arm-level convergence & switch/edge-`1301`/`1303` diagnostics in [p2_switch_diagnostics.csv](data/p2_switch_diagnostics.csv), bisection log in [p2_bisection_log.csv](data/p2_bisection_log.csv), and pre-run held-out predictions in [p2_holdout_predictions.json](data/p2_holdout_predictions.json). Across all 54 Part 2 runs, `guard_hits = 0`, `escaped = False`, `n_returns = 0`, and `first_med3 == first_3consec == first_cross_phys == first_cross` (`max |Δθ_phys − Δθ_can| = 4.652632°`):

| Block | Arm (Offset vs `0.500`) | $w$ | `rk8_96k` | `rk8_128k` | `rk8_160k` | Status | $\psi_{10}(t_m)$ | $|\Delta\mathbf{v}|$ (AU/yr) | $\Delta e$ ($\times 10^{-3}$) | `dθ_1303` (`128k`) |
|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| P2A Scan | `scan_m4970` (`-16.98 d`) | `0` | `>1500` | `1433` | — | **Unresolved split** | `-85.1°` | `0.01440` | `-1.31` | `+46.41°` |
| P2A Holdout | `hold_m49725` (`-15.57 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (conv.)** | `-90.8°` | `0.02752` | `-3.62` | `+54.38°` |
| P2A Scan | `scan_m4975` (`-14.15 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (conv.)** | `-80.8°` | `0.02188` | `-2.36` | `+56.13°` |
| P2A Scan | `scan_m4980` (`-11.32 d`) | `0` | `1434` | `1406` | — | **Unresolved split** | `-94.9°` | `0.01280` | `-1.12` | `+62.61°` |
| P2A Scan | `scan_m4985` (`-8.49 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (Win #1)** | `-153.3°` | `0.01445` | `-1.27` | `+62.77°` |
| P2A Holdout | `hold_m49875` (`-7.08 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (Win #1)** | `-143.4°` | `0.01524` | `-1.00` | `+62.96°` |
| P2A Scan | `scan_m4990` (`-5.66 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (Win #1)** | `-124.7°` | `0.01377` | `-0.48` | `+63.88°` |
| P2A Scan | `scan_m4995` (`-2.83 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (Win #1)** | `-157.0°` | `0.00607` | `-0.49` | `+66.36°` |
| P2A Scan | `scan_m5000` (`0.00 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (Win #1)** | `-165.1°` | `0.00858` | `-1.00` | `+67.05°` |
| P2A Scan | `scan_m5005` (`+2.83 d`) | `0` | **`1459`** | **`1459`** | — | **Crossed (Trough)** | `-160.0°` | `0.00711` | `-0.97` | `+68.00°` |
| P2A Scan | `scan_m5010` (`+5.66 d`) | `0` | **`1381`** | **`1381`** | — | **Crossed (Trough)** | `+170.2°` | `0.01028` | `-1.62` | `+67.91°` |
| P2A Holdout | `hold_m50125` (`+7.08 d`) | `0` | **`1376`** | **`1376`** | — | **Crossed (Min)** | `+177.7°` | `0.01140` | `-1.89` | `+67.68°` |
| P2A Scan | `scan_m5015` (`+8.49 d`) | `0` | **`1380`** | **`1380`** | — | **Crossed (Trough)** | `-175.6°` | `0.01020` | `-1.74` | `+67.60°` |
| P2A Scan | `scan_m5020` (`+11.32 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (Win #2)** | `+156.3°` | `0.00867` | `-1.42` | `+67.13°` |
| P2A Scan | `scan_m5025` (`+14.15 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (Win #2)** | `+160.0°` | `0.01026` | `-1.63` | `+65.51°` |
| P2A Bisect L3 | `bisect_m5025625` (`+14.504 d`) | `0` | **`>1500`** | **`>1500`** | **`>1500`** | **3/3 Locked (Cliff L)** | `+162.4°` | `0.01001` | `-1.60` | `+65.33°` |
| P2A Bisect L2 | `bisect_m5026250` (`+14.858 d`) | `0` | **`1386`** | **`1386`** | **`1386`** | **3/3 Crossed (+8.49 h)** | `+163.9°` | `0.00962` | `-1.53` | `+65.16°` |
| P2A Holdout/L1 | `hold_m50275` (`+15.57 d`) | `0` | **`1416`** | **`1416`** | — | **Crossed (conv.)** | `+163.7°` | `0.00856` | `-1.33` | `+64.86°` |
| P2A Scan | `scan_m5030` (`+16.98 d`) | `0` | **`1375`** | **`1375`** | — | **Crossed (control)** | `+149.5°` | `0.00664` | `-0.87` | `+64.23°` |
| P2B Smooth | `smooth_w0002_m0500` (`0.00 d`) | `0.002` | **`>1500`** | **`>1500`** | — | **Locked (11.3 d taper)** | Smooth | `0` | `0` | `+67.12°` |
| P2B Smooth | `smooth_w0002_m0503` (`+16.98 d`) | `0.002` | **`>1500`** | **`>1500`** | — | **Locked (cliff erased!)** | Smooth | `0` | `0` | `+63.93°` |
| P2B Smooth | `smooth_w002_m0500` (`0.00 d`) | `0.020` | **`1389`** | **`1389`** | — | **Crossed (113 d taper)** | Smooth | `0` | `0` | `+60.85°` |
| P2B Smooth | `smooth_w002_m0503` (`+16.98 d`) | `0.020` | **`1402`** | **`1402`** | — | **Crossed (+13 opposite!)** | Smooth | `0` | `0` | `+60.94°` |
| P2B Recurrence | `step_m04925` (`-42.45 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (-1 orbit)** | `+109.9°` | `0.00795` | `+0.01` | `+62.56°` |
| P2B Recurrence | `step_m05075` (`+42.45 d`) | `0` | **`>1500`** | **`>1500`** | — | **Locked (+1 orbit)** | `-44.3°` | `0.01267` | `+2.06` | `+43.68°` |
| P2B Recurrence | `step_m05105` (`+59.43 d`) | `0` | **`1391`** | **`1391`** | — | **Crossed (counterex.)** | `-153.1°` | `0.00678` | `-0.56` | `+62.71°` |

![Figure 3: Long-term trajectories, divergence amplification, similar-phase counterexamples, and short-to-long folding](figures/fig3_s11_p2_mechanistic_trace.png)

### 4.2 Observations vs Numerical Sensitivity vs Mechanistic Inference

- **Direct Observations**: Multiple disjoint converged locked windows (`[0.4985, 0.5000]` and `[0.5020, 0.5025625]`) separated by a smooth converged U-shaped crossing trough (`1459 → 1381 → 1376 → 1380`), a 3/3-converged **`8.49`-hour (`0.3538 d`) cliff** (`0.5025625 > 1500` → `0.5026250 = 1386`), complete erasure of the `0.500 → 0.503` cliff under `w = 0.002` (`11.32 d`, $\Delta\mathbf{v} \equiv 0$), sign reversal (`+13` segs) under `w = 0.02` (`113.2 d`), and three converged similar-$\psi_{10}$ (`Δψ_10 = 0.21°–2.95°`) opposite-outcome pairs.
- **Numerical Sensitivity**: Left-edge scan points `scan_m4970` (Stage 10 control: `96k: >1500` vs `128k: 1433`) and `scan_m4980` (`1434` vs `1406`) split between `96k` and `128k` and are archived verbatim as `unresolved_split`.
- **Bounded Mechanistic Inference**: The disentanglement controls directly implicate the discontinuous canonical-to-physical velocity jump $\Delta\mathbf{v}$ (and sub-binary-orbit phase impulse) pushing nearby states across a folded escape-basin boundary. However, because shifting $m$ along one non-autonomous trajectory co-varies $\lambda_b, \lambda_p, \varpi_p, \psi_{10}, \psi_{11}, a, e$ and all runs are truncated at edge `1500` on `V1 p09` alone, finite samples cannot establish permanent stability, single-resonance dominance, or strict fractal dimension.

---

## 5. Guards, Failures, and Unresolved Archive

- **Zero Guards & Zero Escapes**: `0/100` guard hits and `0/100` physical escapes across Stage 11.
- **Preserved Unresolved / Anomalous Cases**: (1) `ramp010_m050` cross-codebase FP64 roundoff split (`1423–1429` vs `>1500`); (2) `ramp050_m025` adaptive `tol145` (`1431` with `1` return) vs converged fixed-step `96k–192k` (`1425`, `0` returns); (3) Part 2 left-edge splits `scan_m4970` (`>1500` vs `1433`) and `scan_m4980` (`1434` vs `1406`); (4) `src/audit_s10_sec41.py` added alongside untouched sealed `src/run_s11_p1.py` to accommodate Stage 10 Part 1 `.npz` key names (`seg_states`/`seg_times`).
