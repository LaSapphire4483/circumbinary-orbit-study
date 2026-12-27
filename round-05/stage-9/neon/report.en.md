# Round 05 Stage 9 Independent Research Final Report (Neon): Final Four-Segment Replication, Phase 9 Switch-Timing Dependence, and Corrected Resonance-Overlap Falsification (V1)

**Researcher**: Neon (Independent Principal Investigator)  
**Task Brief & Inputs**: `TASK-05-09.en.md` (commit `280ad72`), pinned Stage 8 archive `a254c6f`  
**Workspace**: `round-05/stage-9/neon/`  
**Reserved Unseen Systems**: `U1–U3` strictly untouched, unread, and unexecuted  
**Part 1 Prior-Exposure Disclosure**: During initial repository intake, `round-05/stage-8/cross-review/review.zh.md` and `last.csv` were opened in the same parallel batch as `TASK-05-09.md` (making Part 1 a transparent non-blinded independent-implementation replication). No Codex code or traces were viewed or run; all integrations use strictly Neon's own archived states and C engines.  
**Local Sealing Chain**:
1. Commit `89181ef` (`2026-12-27 11:56:06 AWST`) — Part 1 preregistration and replication code (`seal_p1_prereg.txt`, 3/3 OK)
2. Commit `8072998` (`2026-12-27 12:01:34 AWST`) — Part 1 tables, 33 raw states, Figure 1, and independent verdict sealed strictly prior to Part 2 (`seal_p1_final.txt`, 46/46 OK)
3. Commit `c1ca2a9` (`2026-12-27 12:07:54 AWST`) — Part 1 post-seal diff table + Part 2 literature review, preregistration, `canonical_s9.c` ($C^1$ ramp engine), and experiment code (`seal_p2_prereg.txt`, 6/6 OK)
4. Final local commit (Commit 4) — All 64 Part 2 state archives, 10 dense overlap traces, Figures 2–3, bilingual final reports, `README.md`, `requirements.txt`, and `seal_final.txt`

---

## Executive Summary (Separated by Replicated / Refuted / Discrepant or Inconclusive)

### 1. Robustly Replicated & Established Findings
1. **Part 1 Final Four-Segment Replication (15/15 Exact Match Across 4 Configs & Post-Seal Cross-Review)**:
   - Seam differences at edge `1,230` are strictly `0.000e+00`; unmodified `base` reproduces exact archived loss edges (`p01`: `1354`, `-250.45°`; `p06`: `1325`, `-242.96°`; `p09`: `1385`, `-190.12°`) across all 4 resolution/integrator configs (`tol12_s16k`, `tol13_s16k`, `tol13_s32k`, `rk8_64k_s16k`). Moving the window to terminate at the true loss edge reduces `p01` baseline `turns_11` from `+16.018` (`1346–1350`) to **`+0.033` turns** (`1350–1354`, 0.5-yr smoothed `294.1°`), matching `p06` (`-0.130`) and `p09` (`+0.218`).
   - Across all 15 matched-state branches (`4` configs agree `100%`, max `outer_end` spread $\le 0.0001^\circ$, `turns_11` spread $< 10^{-5}$ turns, `0` guard hits): `no11`, `half11`, and `no12` avoid outer crossing on all three phases (`9/9`); `no10` still crosses on `p01` (`-184.80°`) but avoids crossing on `p06` (`+167.48°`) and `p09` (`-34.30°`).
   - Post-seal line-by-line comparison against Stage 8 cross-review `last.csv` (`64k`, `data/p1_postseal_diff_vs_s8_crossreview.csv`): **`15/15` exact crossing match**, max `|Δouter_end| = 0.0144°`, max `|Δturns_11| = 0.000909` turns.
2. **Part 2A: Switch-Timing Sign Reversal of `10:2` Removal on Phase 9 (Established; Not an Impulsive Switching Artifact)**:
   - Tracking all 4 common start edges (`1230, 1300, 1360, 1381`) to edge `1,500` (`32/32` core runs zero guard hits; `tol13` rerun `base` matches archived `p2_p09_L20_w11_1000_tol13.npz` to **`0.000000`**):
     - **Abrupt `no10`**: `1230` **`-728.4 / -759.3 yr`** $\to$ `1300` **`-155.0 / -124.0 yr`** $\to$ `1360` **`+557.9 / +542.4 yr`** $\to$ `1381` **`+62.0 / +62.0 yr`** (`seg 1,389`, `0.0 yr` tol spread; `seg` and `med3` agree identically).
     - **1-Segment Smooth $C^1$ Ramp (`ramp1`, $\Delta\mathbf{v}(t_0) = 0$)**: Enhances the late `1381` delay to **`+712.9 / +712.9 yr`** (`0.0 yr` spread), preserves `+495.9 / +480.4 yr` at `1360`, and retains negative primary `seg` shifts at `1230` (`-356.4 / -294.4 yr`, see discrepancy note below).
     - **Amplitude-Matched Detuned Controls (`sham_amp10`, `sham_amp11h`)**: At `1381`, all 8 sham runs (abrupt and ramp1, both tols) yield **`-15.5 yr` (`seg 1,384`) or `0.0 yr` (`seg 1,385`)** — zero lock delay — decisively ruling out instantaneous switching as the driver of the late positive delay.
3. **Part 2B: Positive `10:2 × half-11:2` Interaction $I = (D - N) - (T - B)$ Persists Across All 4 Starts (`8/8` Strictly Positive)**:
   - Even as `no10` and `half11` individually change signs with start epoch (`half11` accelerates at `1300` by `-620/-589 yr` and `1360` by `-155/-171 yr`, while delaying at `1230` and `1381`), their interaction $I$ stays strictly positive in all 8 `(start, tol)` cells: `1230` (`> +1,720 / +1,379 yr`), `1300` (`> +2,526 / +821 yr`), `1360` (`+511 / +527 yr`, exact uncensored!), and `1381` (`> +1,240 / > +1,240 yr`, `0.0 yr` spread; `> +1,007 yr` under `ramp1`).

### 2. Refuted Hypotheses (Active Falsification Counterexamples)
4. **Transient `10:2–11:2` Chirikov Overlap Is Refuted as the Causal Trigger of Lock Loss (H-O0 Supported, H-O1 Refuted)**:
   - Recomputing half-widths with actual retained $\sqrt{w_k}$ scaling (`data/p2_overlap_audit.csv`, `dt = 11.3 days`, `L=20 vs L=6` truncation residual $\le 5.2 \times 10^{-5}$):
     - **Necessity Counterexample**: Every `no10` arm has strictly zero retained `10:2` width, keeping pre-loss $S_{10,11}^{\mathrm{ret}} \le 0.60\text{–}0.82$ (`0.0 days > 1`, vs inflated bare values `1.14–1.98`). Decisively, **`1230_no10_ramp1` unlocks with BOTH $S_{10,11}^{\mathrm{ret}} \le 0.769$ AND $S_{11,12}^{\mathrm{ret}} \le 0.810$ (`0 days > 1` on either pair!)**.
     - **Sufficiency & Timing Counterexample**: Even in `1230_base`, pre-loss $S_{10,11}^{\mathrm{ret}} > 1$ covers only **`0.03%`** of time (a single `11.3-day` spike), whereas the largest peak (`1.657`) occurs **after** lock loss; meanwhile, the **non-unlocking control `1230_no11` ($w_{11} = 0$) also hits $S_{10,11}^{\mathrm{ret}} = 1.008$ (`11.3 days`)**.
   - **Mechanistic Revision**: We explicitly retract the Stage 8 causal attribution to transient Chirikov overlap; `10:2` modulates lock loss primarily through upstream path-history and non-resonant forcing geometry rather than sustained $S^{\mathrm{ret}} > 1$ two-resonance overlap.

### 3. Discrepancies & Inconclusive Items
5. **Single `seg` vs `med3` Discrepancy (`1230_no10_ramp1 tol13`)**: The sole run among 64 with `|t_seg - t_med3| > 35 yr`: it exhibits a 1-segment crossing-and-return spike at `seg 1,366` (`-294.4 yr`) before sustained crossing at `med3 = seg 1,397` (`+186.0 yr`; dense `sub=1000` Hann unlock at `21,873.8 yr`, `seg 1,411`). Thus the **abrupt** sign reversal (`1230` vs `1360/1381`) is 100% invariant across `seg` and `med3`, whereas the `1230` smooth-ramp negativity holds under primary `seg` in both tols (`-356/-294 yr`) but sits on a sensitive 1-segment return boundary at `tol13`.
6. **Non-Specific Early Acceleration at `1230`**: Both detuned shams (`sham_amp10`, `sham_amp11h`) also accelerate unlock at `1230` (`-589` to `-1,131 yr`), showing that upstream acceleration is partly generic chaotic sensitivity, whereas **late positive delay (`1360, 1381`) and all-epoch positive `10:2 × half-11:2` synergy are genuinely harmonic-specific**.
7. **Unresolved Capture & Scope**: Low net winding in Part 1 (`0.03–0.22` turns) does not alone establish permanent capture; all findings remain confined to `V1` (`p09` in Part 2), with `U1–U3` strictly sealed.

---

## 1. Part 1 Summary & Post-Seal Comparison vs `last.csv`

Full pre-Part-2 sealed tables and verdicts appear in [verdict_p1_last4.en.md](verdict_p1_last4.en.md) (Commit `8072998`, `seal_p1_final.txt` 46/46 OK; see [Figure 1](figures/fig1_s9_p1_last4_replication.png)). Post-seal comparison of Neon `tol13_s16k` against Stage 8 cross-review `last.csv` (`64k`, `data/p1_postseal_diff_vs_s8_crossreview.csv`):

| Phase | Crossing Match | Max `|Δouter_end|` (°) | Max `|Δturns_11|` (turns) | Max `|Δraw_range|` (°) | Max `|Δsm05_range|` (°) |
|---|---:|---:|---:|---:|---:|
| `p01` (`1350–1354`) | `5 / 5` | `0.0047` | `0.000108` | `0.037` | `0.429` |
| `p06` (`1321–1325`) | `5 / 5` | `0.0144` | `0.000909` | `0.264` | `0.366` |
| `p09` (`1381–1385`) | `5 / 5` | `0.0032` | `0.000497` | `0.013` | `0.212` |
| **Total (15 cells)** | **`15 / 15`** | **`0.0144`** | **`0.000909`** | **`0.264`** | **`0.429`** |

---

## 2. Part 2A: Phase 9 Core Timing Matrix, Smooth Ramps & Detuned Sham Controls

### 2.1 Four-Start Core Interaction Matrix (`data/p2_interaction_by_start.csv`, `32/32` Zero Guard Hits)

Rerun `tol13` baselines match archived `p2_p09_L20_w11_1000_tol13.npz` to **`0.000000`** across all 4 starts (`seg 1,385`, `21,463.13 yr`); `tol12` unlocks within `1383–1387` (`±2` segs).

| Start Edge | Tol | `base` Loss | `no10` Crossed 1385 | `no10` Loss | `Δt(no10−B)` (yr) | `Δt(half11−B)` (yr) | `Δt(both−B)` (yr) | `I_actual = (D−N)−(T−B)` (yr) | `I_RTL` (yr) |
|---:|---|---:|---|---:|---:|---:|---:|---:|---:|
| `1230` | `tol12` | `1383` | Yes | `1336` | **`-728.4`** | `+821.3` | `> +1813.1` | **`> +1720.1`** | `+1720.1` |
| `1230` | `tol13` | `1385` | Yes | `1336` | **`-759.3`** | `+650.9` | `+1270.7` | **`+1379.2`** | `+1379.2` |
| `1300` | `tol12` | `1387` | Yes | `1377` | **`-155.0`** | `-619.9` | `> +1751.1` | **`> +2526.0`** | `+2526.0` |
| `1300` | `tol13` | `1385` | Yes | `1377` | **`-124.0`** | `-588.9` | `+108.5` | **`+821.3`** | `+821.3` |
| `1360` | `tol12` | `1384` | No | `1420` | **`+557.9`** | `-155.0` | `+914.3` | **`+511.4`** | `+511.4` |
| `1360` | `tol13` | `1385` | No | `1420` | **`+542.4`** | `-170.5` | `+898.8` | **`+526.9`** | `+526.9` |
| `1381` | `tol12` | `1385` | No | `1389` | **`+62.0`** | `+480.4` | `> +1782.1` | **`> +1239.7`** | `+1239.7` |
| `1381` | `tol13` | `1385` | No | `1389` | **`+62.0`** | `+480.4` | `> +1782.1` | **`> +1239.7`** | `+1239.7` |

### 2.2 Abrupt vs 1-Segment $C^1$ Ramp & Amplitude-Matched Sham (`data/p2_ramp_vs_abrupt.csv`, `data/p2_sham_controls.csv`)

See [Figure 2](figures/fig2_s9_p2_timing_ramp_sham.png) (Panels A, C, D):
- **Velocity-Jump Audit (`data/p2_velocity_jumps_p9.csv`)**: Abrupt `no10` imparts $|\Delta\mathbf{v}|/|\mathbf{v}| = 0.33\text{–}1.09 \times 10^{-3}$ (`|Δθ| = 0.02°–0.74°`), closely matched by `sham_amp10` (`0.45–1.40 × 10⁻³`, `0.14°–1.14°`), whereas `ramp1` enforces $|\Delta\mathbf{v}(t_0)| = 0$ identically.
- **Ramp Impact**: Eliminating the velocity jump strengthens `1381 no10` from `+62.0` to **`+712.9 / +712.9 yr`** (keeping `both` locked `> +1,782.1 yr`, `I_actual > +1,007.2 yr`), crosses zero at `1300` (`+46.5 / +77.5 yr`), retains `+495.9 / +480.4 yr` at `1360`, and retains negative primary `seg` shifts at `1230` (`-356.4 / -294.4 yr`, with the disclosed `med3 = +186.0 yr` single-segment return at `tol13`).
- **Sham Controls**: At `1381`, all 8 sham runs unlock at `1384` (`-15.5 yr`) or `1385` (`0.0 yr`), ruling out switching-transient lock delay.

---

## 3. Part 2B: Corrected Retained-Width Resonance Overlap & Active Falsification (`data/p2_overlap_audit.csv`)

See [Figure 3](figures/fig3_s9_p2_corrected_overlap.png) (`dt_eval = 11.32 days`, `L=20 vs L=6` truncation residual $\le 5.2 \times 10^{-5}$):

| Dense Run (`tol13`) | Loss Edge (Hann) | Bare Pre-Loss Max $S_{10,11}^{\mathrm{bare}}$ | **Retained Pre-Loss $S_{10,11}^{\mathrm{ret}}$ Med / Max** | Pre-Loss $>1$ Frac / Longest | Post-Loss Max $S_{10,11}^{\mathrm{ret}}$ | **Retained Pre-Loss $S_{11,12}^{\mathrm{ret}}$ Max (Longest $>1$)** |
|---|---:|---:|---|---:|---:|---|
| `1230_base` | `1390` (`21548 yr`) | `1.472` | `0.227 / 1.472` | `0.03% / 11.3 d` | **`1.657`** | `1.084` (`11.3 d`) |
| `1230_half11` | `1428` (`22137 yr`) | `1.579` | `0.238 / 1.385` | `0.03% / 11.3 d` | `1.350` | `0.974` (`0.0 d`) |
| **`1230_no10`** | **`1336`** (`20712 yr`) | `1.570` | **`0.059 / 0.659`** | **`0.00% / 0.0 d`** | `0.673` | `1.166` (`11.3 d`) |
| **`1230_no10_ramp1`** | **`1411`** (`21874 yr`) | `1.135` | **`0.072 / 0.769`** | **`0.00% / 0.0 d`** | `0.549` | **`0.810` (`0.0 d`)** |
| `1230_no10_half11` | `1467` (`22726 yr`) | `1.980` | `0.050 / 0.597` | `0.00% / 0.0 d` | `0.678` | `1.259` (`11.3 d`) |
| **`1230_no11` (LOCK)** | **`-1` (lock)** | `1.747` | **`0.197 / 1.008`** | **`<0.01% / 11.3 d`** | `—` | `0.554` (`0.0 d`) |
| `1381_no10` | `1389` (`21517 yr`) | `1.666` | `0.137 / 0.702` | `0.00% / 0.0 d` | `0.703` | `1.247` (`11.3 d`) |
| `1381_no10_ramp1` | `1431` (`22168 yr`) | `1.568` | `0.081 / 0.823` | `0.00% / 0.0 d` | `0.786` | `1.165` (`11.3 d`) |
| `1381_half11` | `1416` (`21951 yr`) | `1.509` | `0.222 / 1.324` | `0.12% / 11.3 d` | `1.421` | `0.924` (`0.0 d`) |
| `1381_no10_half11` (LOCK) | `-1` (lock) | `1.142` | `0.080 / 0.331` | `0.00% / 0.0 d` | `—` | `0.674` (`0.0 d`) |

- **Safeguard Taxonomy**: `32/32` core runs and `16/16` ramp runs completed to edge `1,500` with `guard_hits = 0`; only `5` detuned `sham` runs triggered Chebyshev domain exit (`e ≥ 0.50`, 4 with escape) strictly **after** outer lock loss had already occurred, and primary scoring stopped cleanly at the preceding valid edge.

---

## 4. Scope & Integrity

All experiments used `V1` only (`U1–U3` strictly untouched); prior seals (`seal_p1_prereg.txt`, `seal_p1_final.txt`, `seal_p2_prereg.txt`) remain 100% intact; all outputs reside strictly in `round-05/stage-9/neon/` and are locally sealed awaiting exchange and push approval.
