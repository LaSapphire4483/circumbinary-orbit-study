# Round 05 Stage 9 Part 1 Preregistration (Neon Independent Replication: Final Four Segments)

**Researcher**: Neon (Independent Principal Investigator)  
**Task Brief & Baseline**: `TASK-05-09.en.md` (commit `280ad72`), pinned Stage 8 input commit `a254c6f`  
**Workspace**: `round-05/stage-9/neon/` (strictly isolated; prior archives untouched; `U1–U3` strictly sealed)  
**Prior-Exposure Disclosure**: During initial repository intake, `round-05/stage-8/cross-review/review.zh.md` and `last.csv` were opened in the same parallel batch as `TASK-05-09.md`. Accordingly, Part 1 is transparently classified as a **non-blinded independent-implementation replication**. No Codex source code or Codex trace files were read or executed; all Part 1 integrations use strictly Neon's own archived Stage 7/8 inputs (`a254c6f`) and Neon's own `canonical_s8.c` (`L = 20`) engine, with no tuning of windows, parameters, or thresholds against cross-review values.

---

## 1. Scope & Pinned Inputs

- **System**: Purposive `V1` phases `p01`, `p06`, `p09` only. These 4-segment (~`61.99 yr`) windows are selected retrospectively from known baseline lock-loss edges and **test local response only**; they are distinct from the Stage 8 spatial-order shift and cannot be extrapolated to long-term lock gain or population-wide phase behavior.
- **Pinned Archives (`a254c6f`)**:
  - Pre-1230 history: `round-05/stage-7/neon/data/p2_states/pre1230_own_p{01,06,09}.npz`
  - Unmodified 1230–1500 states: `round-05/stage-8/neon/data/p2_states/p2_p{01,06,09}_L20_w11_1000_tol13.npz` (global edge `j` maps to `states[j - 1230]`)
  - Seam continuity assertion: max state diff `< 1e-15` and time diff `< 1e-15` at edge `1230`.

| Phase | Previous inner-angle window | Replication window (last 4 segs) | Archived `states` start index | Archived baseline loss edge |
|---|---|---|---:|---:|
| `p01` | `1346–1350` | `1350–1354` | `120` | `1354` |
| `p06` | `1318–1322` | `1321–1325` | `91` | `1325` |
| `p09` | `1376–1380` | `1381–1385` | `151` | `1385` |

---

## 2. Experimental Matrix, Resolutions & Budget

1. **Old vs New Baseline Inner Angles (Aliasing Check)**: Recompute unmodified baseline inner angles (`k = 10, 11, 12`) on both previous and new windows (`3 × 2 = 6` windows) at `tol13` with `sub = 16,000` (`dt = 9.6855e-4 yr`) and `sub = 32,000` (`dt = 4.8428e-4 yr`) pts/seg.
2. **Five Matched-State Branches on Each New Window (`L = 20`)**: Starting from identical `(q, p)` canonical state and full preceding history at edges `1350`, `1321`, `1381`:
   - `base` (`w10=1, w11=1, w12=1`)
   - `no11` (`w11=0`)
   - `half11` (`w11=0.5`)
   - `no10` (`w10=0`)
   - `no12` (`w12=0`)
3. **Four Resolution / Integrator Configurations** (`3 × 5 × 4 = 60` runs):
   - `tol12_s16k`: adaptive RKF7(8), `rtol=1e-12, atol=1e-14`, `sub = 16,000`
   - `tol13_s16k`: adaptive RKF7(8), `rtol=1e-13, atol=1e-15`, `sub = 16,000`
   - `tol13_s32k`: adaptive RKF7(8), `rtol=1e-13, atol=1e-15`, `sub = 32,000`
   - `rk8_64k_s16k`: fixed-step RK8 common driver, `64,000` steps/seg, `sub = 16,000`
4. **Budget & Stop Criteria**: `< 40 s` total on 4 cores; any `guard_hits > 0` or non-finite state is recorded verbatim without window shifting or pruning.

---

## 3. Observables, Frozen Gates & Counterexamples

- **Outer Angle**: $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ unwrapped on segment edges over the complete `0 → end_edge` history, referenced to its `6,000–12,000 yr` median; record first crossing `> 180°` edge, direction (`+1 / -1`), returns, and final offset `outer_end_deg` at the archived loss edge.
- **Inner Angles**: $\psi_k = k\lambda_p - 2\lambda_b - (k-2)\varpi_p$ for $k \in \{10, 11, 12\}$; record net turns `turns_k`, raw peak-to-peak range `raw_range_deg_k`, 0.5-yr centered moving-average range `sm05_range_deg_k`, sampling interval `dt_samp_yr`, and max adjacent step `max_step_rad_k`.
- **Canonical Switch Velocity Audit**: Record $|\Delta\mathbf{v}| = |\partial H_{\mathrm{mod}}/\partial\mathbf{p}|$ (AU/yr) and resulting osculating element shifts at the branch start under fixed canonical `(q, p)`.
- **Frozen Decision Gates**:
  - Baseline gate: `base` reproduces exact archived loss edge (`1354`, `1325`, `1385`) across all 4 configs with zero guard hits; preserve and diagnose any discrepancy without moving windows.
  - Aliasing gate: `max_step_rad_11 < 0.25 rad` at `sub = 16,000`, `< 0.13 rad` at `sub = 32,000`, and `|turns_11(16k) - turns_11(32k)| < 1e-2` turns.
  - Branch crossing gate: call a cell replicated only when all 4 resolution/integrator configs agree on `outer_crossed`; report any disagreement as inconclusive.
  - **Scope restraint**: Non-crossing is strictly limited to the observed 4-segment window; low net winding alone cannot establish capture.

---

## 4. Sealing Sequence

1. Commit 1 (this commit): Seal `preregistration_p1_last4.{zh,en}.md`, `src/run_s9_p1_last4.py`, and `seal_p1_prereg.txt`.
2. Execute Part 1, save all tables, raw states, Figure 1, and independent bilingual verdicts `verdict_p1_last4.{zh,en}.md`, and seal Commit 2 (`seal_p1_final.txt`).
3. Only after Commit 2 is sealed, write a separate post-seal comparison against [last.csv](../../stage-8/cross-review/last.csv) without altering the sealed verdict, then proceed to Part 2.
