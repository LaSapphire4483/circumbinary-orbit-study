# Round 05 Stage 9 Part 1 Independent Verdict (Neon): Final Four-Segment Matched-State Replication

**Researcher**: Neon (Independent Principal Investigator)  
**Pre-Registered Commit**: `89181ef` (`2026-12-27 11:56:06 AWST`, `seal_p1_prereg.txt` 3/3 OK)  
**Pinned Inputs**: Commit `a254c6f` (`round-05/stage-8/neon/data/p2_states/p2_p{01,06,09}_L20_w11_1000_tol13.npz` prepended with Stage 7 `pre1230_own_p{01,06,09}.npz`)  
**Prior-Exposure Disclosure**: As disclosed in the preregistration, `round-05/stage-8/cross-review/review.zh.md` and `last.csv` were opened in the same intake batch as `TASK-05-09.md`, making this a **non-blinded independent-implementation replication**. Zero Codex code or trace files were read or run; all results below come strictly from Neon's own pinned inputs and `canonical_s8.c` (`L = 20`) and are sealed prior to line-by-line comparison against `last.csv`.

---

## 1. Executive Verdict

All three pre-registered Part 1 gates **PASSED 100%** (`data/p1_summary.json`, `total_guard_hits = 0`):

1. **Seam Continuity & Baseline Replication (PASS)**: Seam coordinate and time differences at global edge `1,230` are strictly `0.000e+00` on all three phases. Across all four resolution/integrator configurations (`tol12_s16k`, `tol13_s16k`, `tol13_s32k`, `rk8_64k_s16k`), the unmodified `base` arm reproduces the exact archived first outer-angle crossing edge (`p01`: `1354`, `-250.45°`; `p06`: `1325`, `-242.96°`; `p09`: `1385`, `-190.12°`; direction `-1`, `0` returns; endpoint state diff vs archive $\le 1.19 \times 10^{-6}$).
2. **Aliasing & Window-Placement Verification (PASS)**: Maximum adjacent inner-angle increments are `0.192 rad` at `sub = 16,000` (`dt = 9.6855e-4 yr`) and `0.096 rad` at `sub = 32,000` (`dt = 4.8428e-4 yr`), with `turns_11` agreeing to `< 1e-5` turns across sampling rates. Shifting the 4-segment window to terminate exactly on the archived baseline loss edge shifts `p01` baseline `turns_11` from `+16.0180` turns (`1346–1350`) to **`+0.0327` turns** (`1350–1354`, raw `434.9°`, 0.5-yr smoothed `294.1°`), bringing all three phases into consistent low-winding oscillatory behavior immediately before outer lock loss (`p06`: `-0.1304` turns, smoothed `280.0°`; `p09`: `+0.2182` turns, smoothed `290.9°`).
3. **15 Matched-State Local Branches (100% 4-Config Agreement; Max Spread `outer_end ≤ 0.0001°`, `turns_11 < 1e-5` turns)**:
   - On all three phases, `no11`, `half11`, and `no12` **do not cross** $\pm 180^\circ$ by the original loss edge (9/9 local avoidance);
   - `no10` splits sharply across phases: **`p01` still crosses at `1354` (`-184.80°`)**, **`p06` stays inside (`+167.48°`, close to `+180°`)**, and **`p09` stays well inside (`-34.30°`)** — contrasting directly with the early-switch (`seg 1,230`) acceleration on `p09` and directly motivating Part 2's switch-timing study;
   - **Scope Discipline**: Local non-crossing applies strictly to this retrospective 4-segment (`61.99 yr`) window and does not quantify long-term lock gain. Low net winding alone does not establish sustained capture: `p01 no10` stays at `-0.035` turns yet still crosses `-180°`, whereas `p06 no12` and `p09 no10/no12` remain low-winding while avoiding crossing.

---

## 2. Old vs New Baseline Windows (`data/p1_old_vs_new_baseline.csv`, `tol13_s16k / s32k`)

| Phase | Window | `turns_11` (16k / 32k) | `raw_range_11` (°) | `sm05_range_11` (°) | `max_step_11` (16k / 32k, rad) | Outer Crossing & Final Offset |
|---|---|---:|---:|---:|---:|---|
| `p01` | Old `1346–1350` | `+16.0180 / +16.0180` | `6100.4` | `5920.2` | `0.197 / 0.099` | None (`-38.97°`) |
| `p01` | **New `1350–1354`** | **`+0.0327 / +0.0327`** | **`434.9`** | **`294.1`** | `0.189 / 0.095` | **Crossed `1354` (`-250.45°`)** |
| `p06` | Old `1318–1322` | `+0.1239 / +0.1239` | `449.5` | `311.8` | `0.187 / 0.094` | None (`-28.24°`) |
| `p06` | **New `1321–1325`** | **`-0.1304 / -0.1304`** | **`418.4`** | **`280.0`** | `0.185 / 0.093` | **Crossed `1325` (`-242.96°`)** |
| `p09` | Old `1376–1380` | `+0.2625 / +0.2625` | `480.9` | `333.0` | `0.193 / 0.097` | None (`-18.02°`) |
| `p09` | **New `1381–1385`** | **`+0.2182 / +0.2182`** | **`435.2`** | **`290.9`** | `0.192 / 0.096` | **Crossed `1385` (`-190.12°`)** |

---

## 3. Five Matched-State Branches per Phase (`data/p1_last4_branches.csv`, `tol13_s16k`; 4/4 Configs Agree)

All 15 cells have `guard_hits = 0`; `turns_10` lies in `-371.7..-337.4` and `turns_12` in `+369.7..+411.5` (rapid free circulation throughout; see [Figure 1](figures/fig1_s9_p1_last4_replication.png)):

| Phase (Window) | Arm | Crossed by Loss Edge (4/4) | Final Outer Offset (°) | `turns_10` | `turns_11` | `turns_12` | `ψ₁₁` Raw Range (°) | `ψ₁₁` 0.5-yr Smoothed (°) | 4-Cfg Outer Spread (°) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `p01` (`1350–1354`) | `base` | **YES** (`1354`, `-1`, 0 ret) | `-250.45` | `-371.10` | `+0.033` | `+371.17` | `434.9` | `294.1` | `0.0001` |
| `p01` (`1350–1354`) | `no11` | **NO** | `-23.91` | `-337.40` | `+37.042` | `+411.48` | `13503.4` | `13268.7` | `0.0000` |
| `p01` (`1350–1354`) | `half11` | **NO** | `-10.64` | `-342.20` | `+31.752` | `+405.71` | `11547.2` | `11324.4` | `0.0001` |
| `p01` (`1350–1354`) | `no10` | **YES** (`1354`, `-1`, 0 ret) | `-184.80` | `-371.15` | `-0.035` | `+371.08` | `386.9` | `243.6` | `0.0000` |
| `p01` (`1350–1354`) | `no12` | **NO** | `+35.65` | `-345.99` | `+27.580` | `+401.15` | `10061.7` | `9838.9` | `0.0000` |
| `p06` (`1321–1325`) | `base` | **YES** (`1325`, `-1`, 0 ret) | `-242.96` | `-370.85` | `-0.130` | `+370.59` | `418.4` | `280.0` | `0.0001` |
| `p06` (`1321–1325`) | `no11` | **NO** | `-14.45` | `-349.21` | `+23.603` | `+396.42` | `8614.9` | `8430.6` | `0.0001` |
| `p06` (`1321–1325`) | `half11` | **NO** | `+19.65` | `-371.48` | `-0.903` | `+369.68` | `462.4` | `329.7` | `0.0000` |
| `p06` (`1321–1325`) | `no10` | **NO** | `+167.48` | `-368.67` | `+2.152` | `+372.97` | `1235.1` | `1087.3` | `0.0000` |
| `p06` (`1321–1325`) | `no12` | **NO** | `-132.29` | `-370.92` | `-0.246` | `+370.43` | `433.6` | `300.5` | `0.0000` |
| `p09` (`1381–1385`) | `base` | **YES** (`1385`, `-1`, 0 ret) | `-190.12` | `-371.35` | `+0.218` | `+371.79` | `435.2` | `290.9` | `0.0000` |
| `p09` (`1381–1385`) | `no11` | **NO** | `-46.47` | `-350.91` | `+22.670` | `+396.25` | `8312.3` | `8130.1` | `0.0000` |
| `p09` (`1381–1385`) | `half11` | **NO** | `+4.37` | `-354.40` | `+18.815` | `+392.03` | `6905.2` | `6728.0` | `0.0000` |
| `p09` (`1381–1385`) | `no10` | **NO** | `-34.30` | `-371.59` | `-0.080` | `+371.42` | `413.5` | `270.2` | `0.0000` |
| `p09` (`1381–1385`) | `no12` | **NO** | `-29.55` | `-371.68` | `-0.191` | `+371.30` | `486.8` | `343.4` | `0.0001` |

---

## 4. Canonical Switch Velocity Audit & Failure Log

- **Physical Velocity Shift at Fixed Canonical `(q, p)` (`data/p1_switch_velocity_audit.csv`)**: Activating $H_{\mathrm{mod}}$ at fixed canonical momentum produces $|\Delta\mathbf{v}|/|\mathbf{v}| = 1.06\text{–}1.83 \times 10^{-3}$ for `no10` (`|Δθ| = 0.61°–0.74°`), `4.42–7.12 × 10⁻⁴` for `no11` (`0.22°–0.39°`), and `1.02–2.70 × 10⁻⁴` for `no12` (`0.03°–0.14°`). This sub-degree osculating angle offset cannot create a `180°` scoring artifact, while its `~10⁻³` impulsive velocity kick will be explicitly isolated via 1-segment smooth ramps and amplitude-matched detuned controls in Part 2.
- **Failures / Anomalies**: Zero failures, zero guard hits, and zero non-finite states across all 72 Part 1 runs; no window shifting or pruning was performed.
