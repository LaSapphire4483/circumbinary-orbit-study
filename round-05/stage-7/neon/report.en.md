# Round 05 Stage 7 Independent Research Report (English Final Edition, Neon Independent)

- **Stage**: `Round 05 Stage 7` (Part 1 `1A + 1B` sealed locally first, followed by independent Part 2 multi-phase generalization study on `V1`)
- **Synchronized Chinese Edition**: [report.zh.md](report.zh.md)
- **Local Seal Chain** (reserved unseen systems **`U1–U3` STRICTLY UNTOUCHED**):
  1. Part 1 Pre-Registration Seal: Commit `c383d95` ([seal_p1_prereg.txt](seal_p1_prereg.txt), `6/6` OK)
  2. Part 1 Verdicts & Evidence Seal: Commit `47a676b` ([seal_p1_final.txt](seal_p1_final.txt), `50/50` OK; full audit in [verdict_p1_1a1b.en.md](verdict_p1_1a1b.en.md))
  3. Part 2 Literature & Pre-Registration Seal: Commit `cc8b254` ([seal_p2_prereg.txt](seal_p2_prereg.txt), `5/5` OK; see [literature_phases.en.md](literature_phases.en.md), [preregistration_phases.en.md](preregistration_phases.en.md))
  4. Final Stage 7 Seal: [seal_final.txt](seal_final.txt) (sealed locally ONLY; NOT pushed until exchange is arranged)

---

## 0. Executive Summary

1. **Part 1A (Very Late Unlock Counterexample: Local PASS + Long-Range Chaos-Sensitive PARTIAL)**:
   - On the `19,200`-sample local dense restart from cross-review `coarse_off_12.npz` seg `1,488` (`t = 23,059.31 yr`), BOTH `rtol = 1e-12` and `1e-13` **unambiguously reproduce same-side (`+1`) unlock**: segment-boundary crossing at **`23,121.30 yr`**, Hann-weighted co-rotating eccentricity-vector crossing at **`23,118.19 yr`** (`-10.81 yr` vs `23,129 yr`, inside the frozen `±15.50 yr` gate), **`guard_hits = 0`**, `e_max = 0.4260 < 0.44`, and full agreement between canonical momentum $\mathbf{p}$ and physical velocity $\dot{\mathbf{q}}$ (`> +496°` monotonic circulation on the exact same segment). Thus any prior wording claiming *permanent locking* is revised to **strong unlock delay, not permanent immunity**.
   - Long-range arrival from seg `1,230` is chaos-sensitive: running unmodified Stage 6 `canonical_11to2_v2.c` with identical flags yields a `6.91×10⁻¹¹ AU` CPU/libm rounding difference by seg `1,231`, and all 14 long-range `off` runs on this VM (including 2-segment smooth ramp and zero-binary-phase-drift `max |Δλ_b| = 0` fixed-step RK8) stay locked through `23,245.27 yr`. We also diagnosed `1.85M–2.53M` rejected steps in 20D variational `tol13` runs due to `1e-7` finite-difference Jacobian chatter; switching Part 2 to clean 16D physical integration cut `max |Δλ_b|` by three orders of magnitude to `≤ 3.1×10⁻⁶ rad`.
2. **Part 1B (Direct `WHFast` Integer Step Count `sim.steps_done`: All 3 New Gates PASS; Historical `FAIL` Preserved)**:
   - Historical Stage 5 `R1 FAIL` (`2.67×10⁻⁴`) and Stage 6 `R1_v2 FAIL` (`1.80×10⁻⁴`) remain untouched; zero Stage 6 files modified.
   - Directly reading `sim.steps_done` in `REBOUND 5.2.5` reproduces exactly **`91/250`** `-1` undercounts starting at seg `960` (seg `1,224`: true `steps_done = 151,745,123` vs `n_est = 151,745,122`), slashing the 6-checkpoint max analytic Kepler error from `1.802×10⁻⁴` to **`6.377×10⁻⁸ < 10⁻⁶`** (all 250 checkpoints: **`7.872×10⁻⁸`**) with bit-identical `.hex()` initial states across `round_trip` and default CSV parsing; `kepler_ias15` achieves **`1.026×10⁻⁸`**, and zero-interpolation pre-reset `s6 vs s30` achieves **`9.893×10⁻⁸ < 10⁻⁴`**.
3. **Part 2 (Independent Multi-Phase Generalization Across All 16 `V1` Phases + 4 Codex `p0/p15` Archives + Separate Full-Run Suite)**:
   - **Full canonical removal (`w = 0`) generalizes across ALL `15 / 15` (`100%`) new `V1` phases (excluding calibration `p7`)**: Two-sided sign test $p = 6.1 \times 10^{-5}$; **`10/15` achieve Strong Delay (`≥ +1,500 yr`)** at both tolerances and `5/15` achieve Moderate/Strong right-censored delay (`> +1,116` to `> +1,906 yr`), with **zero tiny/null, zero reversals, zero guard hits, and zero early stops** (median delay lower bound **`≥ +1,813 yr` (`tol12`) / `≥ +1,860 yr` (`tol13`)**).
   - **Multi-phase counterexamples to permanent locking & undecidable censoring cleanly documented**: Under `w = 0`, two runs (`own_p01 tol12` at `22,950.8 yr`, `Δt = +1,968.1 yr`; `own_p06 tol13` at `22,671.9 yr`, `Δt = +2,138.6 yr`) exhibit genuine late unlocks (`guard_hits = 0`), mirroring Part 1A; and on Codex archive `codex_p15_64k`, `base` stays locked at `tol13`, rendering that tolerance pair **undecidable** before `23,245 yr`.
   - **Half-weakening (`w = 0.5`) uncovers a steep nonlinear overlap threshold (key discovery)**: Halving `[11:2](2)` produces near-zero median shift (`+15.5 yr / +46.5 yr`): only `4/15` show consistent moderate delay (`p03, p08, p09, p12`), while **`6/15` are tiny/null** (`p00, p05, p06, p10, p14, p15`), **`2/15` are reversed** (`p02: -480/-325 yr`, `p04: -387/-310 yr`), and **`3/15` are tolerance-split** (`p01, p11, p13`). Since resonant island width scales as $\sqrt{w} \approx 0.71$, half-strength `[11:2](2)` still bridges the evection separatrix, whereas `w = 0` cleanly closes the overlap channel.
   - **Specificity controls & separate full-run suite confirm causality**: Neighboring non-resonant `ctrl_10to2_w0` scatters symmetrically around zero (median `+155 / +217 yr`: `2` strong, `5` moderate, `4` tiny, `3` reversed, `1` split); detuned `sham` accelerates unlock (`13/15` reversed, `2/15` split/reversed, `0` delayed). The separate full-run (`0 → 1,500`) suite on primary `p0, p15` reproduces the exact same strong delay under `w = 0` (`> +1,860` to `> +2,170 yr` at both tolerances).

---

## 1. Part 1 Recap (Full Details in Sealed [verdict_p1_1a1b.en.md](verdict_p1_1a1b.en.md))

![Part 1 Four-Panel Diagnostic Figure](figures/fig1_s7_p1_late_unlock_and_whfast_clock.png)

- **1A Local Dense Restart (PASS)**: Both `tol12` and `tol13` unlock cleanly from `coarse_off_12.npz` seg `1,488` at `23,121.30 yr` (boundary) / `23,118.19 yr` (Hann vector), `guard_hits = 0`; canonical $\mathbf{p}$ vs physical $\dot{\mathbf{q}}$ differs only by a zero-mean oscillation (peak `6.0°–6.35°`, median `|Δe| = 0.0048`) without affecting unlock.
- **1A Long-Range Arrival (PARTIAL)**: Sensitive to `6.9×10⁻¹¹ AU` rounding at seg `1,231`; all 14 VM long-range `off` runs (including smooth 2-seg ramp and `max |Δλ_b| = 0` fixed-step RK8) stay locked to `23,245 yr`.
- **1B Direct `WHFast` Step Count (PASS)**: `sim.steps_done` removes all `91/250` undercounts (`6.377×10⁻⁸` 6-pt max err, `7.872×10⁻⁸` 250-pt max err); `kepler_ias15` = `1.026×10⁻⁸`; zero-interp `s6 vs s30` = `9.893×10⁻⁸`.

---

## 2. Part 2 Multi-Phase Study: Complete Experimental Results

### 2.1 Wave 0 Screening (`0 → 1,230`, All 16 `V1` Phases)
Clean 16D integration (`rtol = 1e-13`, `46.78M` steps/phase, `rej = 1`, [p2_wave0_screen_16phases.csv](data/p2_wave0_screen_16phases.csv)) verifies that **all 16 `V1` phases and all 4 Codex `p0/p15` archives are locked in evection at seg `1,230` (`t = 19,061.12 yr`)** (zero pre-`1,230` unlocks or uncaptured orbits). Fourteen phases sit near `e_p ∈ [0.196, 0.228]` and `11 n_p / (2 n_b) ∈ [0.973, 1.016]`, whereas `p04` (`e = 0.264, ratio = 0.924`) and `p11` (`e = 0.273, ratio = 0.921`) are already detuned by `~8%`—yet both still exhibit strong/moderate delay under `w = 0` (`> +1,317` to `> +1,767 yr`, while `p04` reverses under `w = 0.5`).

### 2.2 Late-Intervention (`1,230 → 1,500`) Master Paired Table (All 20 Histories × 5 Arms × 2 Tolerances)
From [p2_late_paired_summary.csv](data/p2_late_paired_summary.csv) (`>` = exact right-censored lower bound, `<` = left-censored upper bound; `max |Δλ_b| ≤ 3.1×10⁻⁶ rad` on all non-`sham` arms):

| Source / Phase | Role | `t_base` (`tol12 / tol13`, yr) | `w = 0` (`11:2` off) `Δt` | `w = 0` Category | `w = 0.5` (half) `Δt` | `ctrl_10to2_w0` `Δt` | `sham` (off-res) `Δt` |
| :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: |
| **`own_p00`** | **Primary** | `21,804 / 21,386` | `> +1,441 / > +1,860` | **Mod/Strong Delay** | `-109 / +0` (tiny) | `-186 / +217` (tiny) | `-1,302 / -868` (rev) |
| **`own_p15`** | **Primary** | `21,184 / 21,184` | **`> +2,061 / > +2,061`** | **Strong Delay** | `+0 / -93` (tiny) | `> +2,061 / +728` (mod) | `-480 / -480` (rev) |
| `codex_p0_32k` | Primary Codex | `21,138 / 21,138` | `> +2,108 / > +2,108` | **Strong Delay** | `+232 / +480` (split) | `+852 / +666` (mod) | `-1,007 / -992` (rev) |
| `codex_p0_64k` | Primary Codex | `21,324 / 21,200` | `> +1,922 / > +2,046` | **Strong Delay** | `-356 / -279` (split) | `+341 / +465` (mod) | `-1,116 / -992` (rev) |
| `codex_p15_32k` | Primary Codex | `21,510 / 21,293` | `> +1,736 / > +1,953` | **Strong Delay** | `+201 / +387` (split) | `-77 / > +1,953` (split) | `-1,023 / -790` (rev) |
| `codex_p15_64k` | Primary Codex | `22,253 / locked` | `> +992 / undecidable` | **Tol-Split / Undec.** | `-465 / < -1,457` (rev) | `-511 / undec.` (split) | `-1,627 / < -2,619` (rev) |
| `own_p01` | Expansion | `20,983 / 20,983` | **`+1,968* / > +2,263`** | **Strong (late unlock*)** | `+16 / +341` (split) | `> +2,263 / > +2,263` (str) | `-1,596 / -1,581` (rev) |
| `own_p02` | Expansion | `21,603 / 21,432` | `> +1,643 / > +1,813` | **Strong Delay** | **`-480 / -325` (rev)** | `> +1,643 / > +1,813` (str) | `< -449 / -1,395` (rev) |
| `own_p03` | Expansion | `21,494 / 21,541` | `> +1,751 / > +1,705` | **Strong Delay** | `+434 / +310` (mod) | `-527 / -604` (rev) | `-1,178 / -1,255` (rev) |
| `own_p04` | Expansion | `21,665 / 21,603` | `> +1,581 / > +1,643` | **Strong Delay** | **`-387 / -310` (rev)** | `-171 / -93` (tiny) | `-1,596 / -1,565` (rev) |
| `own_p05` | Expansion | `21,339 / 21,339` | `> +1,906 / > +1,906` | **Strong Delay** | `-279 / -279` (tiny) | `> +1,906 / +635` (mod) | `-1,782 / < -1,209` (rev) |
| `own_p06` | Expansion | `20,642 / 20,533` | **`> +2,604 / +2,139*`** | **Strong (late unlock*)** | `+0 / +109` (tiny) | `+837 / +992` (mod) | `< -341 / -728` (rev) |
| `own_p08` | Expansion | `22,052 / 21,339` | `> +1,193 / > +1,906` | **Mod/Strong Delay** | `> +1,193 / > +1,906` (mod) | `> +1,193 / +713` (mod) | `-2,263 / -1,550` (rev) |
| `own_p09` | Expansion | `21,432 / 21,432` | `> +1,813 / > +1,813` | **Strong Delay** | `+620 / +775` (mod) | `-682 / -697` (rev) | `-1,023 / -1,023` (rev) |
| `own_p10` | Expansion | `21,277 / 21,215` | `> +1,968 / > +2,030` | **Strong Delay** | `+16 / +47` (tiny) | `-31 / +16` (tiny) | `< -418 / -1,085` (rev) |
| `own_p11` | Expansion | `21,928 / 21,479` | `> +1,317 / > +1,767` | **Mod/Strong Delay** | `+279 / +558` (split) | `-1,488 / -1,038` (rev) | `-1,519 / -1,069` (rev) |
| `own_p12` | Expansion | `21,153 / 21,153` | `> +2,092 / > +2,092` | **Strong Delay** | `+527 / +744` (mod) | `+341 / +1,038` (mod) | `-1,364 / < -202` (split) |
| `own_p13` | Expansion | `21,355 / 22,129` | `> +1,891 / > +1,116` | **Mod/Strong Delay** | `-62 / -821` (split) | `-47 / -806` (split) | `-109 / -759` (split) |
| `own_p14` | Expansion | `21,448 / 21,866` | `> +1,798 / > +1,379` | **Mod/Strong Delay** | `+248 / -171` (tiny) | `+155 / +31` (tiny) | `-511 / -930` (rev) |
| *`own_p07`* | *Calibration Only* | *`21,076 / 21,076`* | *`> +2,170 / > +2,170`* | *Strong (excl. from N=15)* | *`-139 / -155` (tiny)* | *`-1,875 / -1,875` (rev)* | *`-1,643 / -1,674` (rev)* |

*\*Note: `own_p01 tol12` (`w = 0` unlocks seg `1,481`, `22,950.83 yr`, `e_max = 0.3303, gh = 0`) and `own_p06 tol13` (`w = 0` unlocks seg `1,463`, `22,671.89 yr`, `e_max = 0.3244, gh = 0`) are genuine 3-segment-median-confirmed late unlocks.*

![Part 2 Primary Phases & Counterexamples](figures/fig2_s7_p2_primary_p0_p15.png)

![Part 2 16-Phase Delay Map & Outcome Distribution](figures/fig3_s7_p2_16phase_delay_map.png)

### 2.3 Separate Full-Run (`0 → 1,500`) Suite on Primary `p0, p15` ([p2_fullrun_paired_summary.csv](data/p2_fullrun_paired_summary.csv))
Tabulated strictly separately from late interventions:

| Phase | Arm | `t_base` (`tol12 / tol13`, yr) | `t_arm` (`tol12 / tol13`, yr) | Paired Delay `Δt` (`tol12 / tol13`, yr) | Categories (`tol12 / tol13`) | Guard / Early Stop |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **`p0`** | **`w = 0`** | `21,386 / 21,076` | `locked / locked` | **`> +1,860 / > +2,170`** | **Strong / Strong** | `0 / False` |
| `p0` | `w = 0.5` | `21,386 / 21,076` | `locked / 21,572` | `> +1,860 / +496` | Strong / Moderate | `0 / False` |
| `p0` | `ctrl_10to2_w0` | `21,386 / 21,076` | `21,634 / 21,959` | `+248 / +883` | Tiny / Moderate | `0 / False` |
| `p0` | `sham` | `21,386 / 21,076` | `20,130 / 20,130` | `-1,255 / -945` | Reversed / Reversed | Post-unlock escape |
| **`p15`** | **`w = 0`** | `21,215 / 21,231` | `locked / locked` | **`> +2,030 / > +2,015`** | **Strong / Strong** | `0 / False` |
| `p15` | `w = 0.5` | `21,215 / 21,231` | `21,572 / 21,479` | `+356 / +248` | Moderate / Tiny | `0 / False` |
| `p15` | `ctrl_10to2_w0` | `21,215 / 21,231` | `21,820 / 21,618` | `+604 / +387` | Moderate / Moderate | `0 / False` |
| `p15` | `sham` | `21,215 / 21,231` | `20,161 / 20,130` | `-1,054 / -1,100` | Reversed / Reversed | Post-unlock escape |

---

## 3. Adjudication Against Pre-Registered Predictions (P1–P5)

- **P1 (Phase Generalization & Specificity) — Strongly Supported for `w = 0`, Revised on Dose Linearity**: `w = 0` delays unlock on `15/15` (`100%`) new `V1` phases (`≥ 60%` threshold cleared; $p = 6.1 \times 10^{-5}$), cleanly separated from zero-centered `ctrl_10to2_w0` and accelerating `sham`. Contrary to linear dose-response expectations, `w = 0.5` has near-zero median shift (`+15.5/+46.5 yr`), revealing a **steep nonlinear overlap threshold** consistent with resonance width scaling $\propto \sqrt{w} \approx 0.71$.
- **P2 (Tiny/Null, Reversed & Split Subsets) — Confirmed & Reported Verbatim**: Identified explicitly under `w = 0.5` (6 tiny, 2 reversed `p02/p04`, 3 tol-split), under `w = 0` (2 late unlocks `p01/p06` + 1 Codex archive undecidable `codex_p15_64k tol13`), and under `ctrl_10to2_w0` (4 tiny, 3 reversed, 1 split).
- **P3–P5 (Strict Stratification, Separate Full-Run, Clean 16D Integration) — Fully Executed**: Calibration `p7` excluded from generalization tallies, full-run isolated from late runs, `U1–U3` untouched, and all post-unlock escapes truncated at `T_common` (never counted as locked).

---

## 4. Limitations & Scope Boundaries

1. **Finite Horizon (`23,245.27 yr`)**: Most `w = 0` runs remain locked at run end, giving exact lower bounds (`> +1,116` to `> +2,604 yr`); as shown by Part 1A and `p01/p06`, eventual late unlock is still expected on longer horizons.
2. **Single Outer-Perturber Architecture (`V1`)**: By rule, reserved unseen systems `U1–U3` were untouched; cross-architecture generalization awaits the blind-test stage.
3. **Non-Autonomous `sham` Energy Injection**: Adding a time-detuned harmonic while leaving `[11:2](2)` intact breaks Jacobi conservation and accelerates unlock/ejection; conservative neighboring removal (`ctrl_10to2_w0`) serves as the cleaner negative specificity control across phases.
