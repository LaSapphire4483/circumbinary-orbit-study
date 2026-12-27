# Round 05 Stage 9 Part 2 Preregistration (Neon): Phase 9 Switch-Timing Dependence, Smooth Ramps, and Corrected Resonance Overlap

**Researcher**: Neon (Independent Principal Investigator)  
**Task Brief & Inputs**: `TASK-05-09.en.md` (commit `280ad72`), pinned Stage 8 archive `a254c6f`  
**Prior Seal**: Part 1 sealed locally at `8072998` (`seal_p1_final.txt`, 46/46 OK)  
**Scope**: Phase **`p09`** of `V1` only; reserved unseen systems **`U1–U3` strictly untouched**

---

## 1. Hypotheses & Pre-Registered Decision Rules

1. **Switch-Timing Sign Reversal**:
   - **H-T1 (Path-History Timing Reversal)**: Applying the identical `10:2` (`5:1`) removal (`no10`) to `p09` early (`seg 1,230`) vs late (`seg 1,381`) yields **opposite-sign outer lock-loss shifts (`no10 - base`)** when followed to edge `1,500`, supported by **both resolutions (`tol12, tol13`) and identifiable bounds**, and persisting under a smooth 1-segment $C^1$ ramp (`ramp`).
   - **H-T0 (No Reliable Reversal or Switching Artifact)**: Late `1381 no10` fails to show a robust opposite-sign shift over extended follow-up, tolerances/bounds disagree, or smooth ramping / amplitude-matched detuned controls attribute the contrast to impulsive canonical switching.
2. **Interaction Evolution Across Switch Epochs**: Compute both exact/bounded and restricted-duration (`RTL`) interaction $I = (D - N) - (T - B)$ across all 4 start edges (`1230, 1300, 1360, 1381`).
3. **Corrected Retained Resonance Overlap & Active Falsification**:
   - **H-O1 (Retained Overlap Drives Lock Loss)**: Sustained pre-loss $S^{\mathrm{ret}} > 1$ occurs specifically on unlocking runs and exceeds non-unlocking controls.
   - **H-O0 (Overlap Not Causal / Counterexample Holds)**: Under retained $\sqrt{w_k}$-scaled widths, unlocking arms (especially `1230_no10` where `w_10 = 0`) lack sustained pre-loss $S^{\mathrm{ret}} > 1$, OR non-unlocking controls exhibit comparable/larger spikes, OR peaks occur primarily post-loss.

---

## 2. Experimental Matrix, Engine & Budget

- **Engine (`src/canonical_s9.c`)**: Reuses the verified `L = 20` pole-cancelled header `hansen_s8_L20.h`, adding a smooth 1-segment $C^1$ cosine ramp `f(s) = 0.5*(1 - cos(pi*s))` (`t_ramp_start, t_ramp_dur`), giving $\Delta\mathbf{v}(t_{\mathrm{sw}}) = 0$ and zero acceleration discontinuity; unit-checked to match `canonical_s8.c` bit-for-bit (`diff == 0.0`) when `t_ramp_dur = 0`.
- **Starts & Tracking**: Branch from archived `p2_p09_L20_w11_1000_tol13.npz` at global edges **`1230, 1300, 1360, 1381`** (`indices 0, 70, 130, 151`) with full preceding history `0 → start_edge`, following to edge **`1,500`** (`23,245.27 yr`) or first guarded segment (`guard_hits > 0`).
- **Chunked Execution Waves (`< 260 s` each, resume-cached)**:
  1. **Wave 1 (`--wave core`, 32 runs)**: `4` starts × `4` core arms (`base`, `no10`, `half11`, `no10_half11`, `k=12` unchanged) × `2` tols (`tol12, tol13`). Reports deviation of each rerun `base` from archived `p2_p09_L20_w11_1000_tol13.npz`.
  2. **Wave 2 (`--wave ramp_sham`, 32 runs)**:
     - **1-segment smooth $C^1$ ramps (16 runs)**: All 3 non-base arms at earliest (`1230`) and latest (`1381`) starts (12 runs) + `no10` ramp at `1300` & `1360` (4 runs) × `2` tols.
     - **Amplitude-matched detuned switching controls (16 runs)**: `sham_amp10` (`k=10, dw=-1, ω=+2.5`) and `sham_amp11h` (`k=11, dw=-0.5, ω=+2.5`), both **abrupt** and **1-segment ramp**, at `1230` and `1381` × `2` tols.
  3. **Wave 3 (`--wave overlap`, 10 dense runs + `L=6 vs L=20` truncation residual audit)**:
     - Dense tracking (`sub = 1,000` pts/seg, `dt = 5.66 days`) across key unlocking & non-unlocking `tol13` arms (`1230_base`, `1230_no10`, `1230_half11`, `1230_no10_half11`, `1230_no11`, `1381_no10`, `1381_half11`, `1381_no10_half11`, `1230_no10_ramp`, `1381_no10_ramp`) plus ultra-dense (`sub = 16,000` pts/seg, `dt = 0.35 days`) pre-loss 4-segment audits, reporting separately:
       - **Bare widths** $\Delta a_k^{\mathrm{bare}}/a = \sqrt{(16/3)|A_{k,20}|}$ and $S^{\mathrm{bare}}$;
       - **Actual retained widths** $\Delta a_k^{\mathrm{ret}}/a = \sqrt{w_k}\,\Delta a_k^{\mathrm{bare}}/a$ (`0` for removed terms) and $S^{\mathrm{ret}}$;
       - **Spatial truncation residual** $|\Delta a_k^{\mathrm{ret}}(L=20) - \Delta a_k^{\mathrm{ret}}(L=6)|/a$;
       - **Pre-loss vs post-loss peaks**, fraction of time and longest contiguous duration (days) with $S^{\mathrm{ret}} > 1$ (and $> 0.8$), slow angle $\psi_{11}$, and non-unlocking controls.

---

## 3. Safeguards, Outcome Definitions & Discipline

- **Event Taxonomy**: Distinguish outer lock loss (`|Δθ| > 180°` after `6,000–12,000 yr` reference median), Chebyshev domain exit (`guard_hits > 0`, `e ≥ 0.50`), and physical escape (`e ≥ 0.99`, `a ≤ 0`, or `a > 5 AU`). Primary analysis stops strictly at the last valid edge preceding the first guarded segment.
- **Common Cutoff & Censoring**: Compute all paired contrasts over the common valid cutoff $T_{\mathrm{common}}$; provide explicit inequality bounds for single-sided censoring and mark double-censored actual timing differences as `unknown` while reporting restricted locked durations `RTL` and `ΔRTL` separately.
- **Cross-Check & Anti-P-Hacking**: Cross-check segment-edge unwrapping against 3-segment median smoothing (`med3`) and dense Hann scoring; preserve every discrepancy; label any post-hoc check explicitly as exploratory.
