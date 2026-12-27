# Round 05 Stage 10 Part 1 Preregistration (Neon Strictly Blinded Replication: Edge 1360 Half-Cosine Fade Counterexample)

**Researcher**: Neon (Independent Principal Investigator)  
**Task Brief & Inputs**: `TASK-05-10.en.md` (commit `e7e0b75`), pinned Stage 8 inputs `a254c6f` and Neon Stage 9 commit `0ef00ae`  
**Workspace**: `round-05/stage-10/neon/` (strictly isolated; prior archives untouched; `U1–U3` strictly sealed)  
**Blinding & Prior-Exposure Disclosure**: Prior to completing and locally sealing Part 1, **only `TASK-05-10.md` / `TASK-05-10.en.md` and Neon's own Stage 8/9 archives were consulted**. Zero files under `round-05/stage-9/cross-review/` or `round-05/stage-9/codex/` (including `review.en.md` and `bridges.csv`) were opened, read, or executed. Part 1 is therefore a **strictly blinded independent replication**.

---

## 1. Scope, Inputs, Predictions & Falsifiers

- **System & Start**: `V1` phase 9 (`p09`) only, branching freely from archived unmodified edge **`1360`** (`states[130]` of `p2_p09_L20_w11_1000_tol13.npz`, prepended with Stage 7 `pre1230_own_p09.npz`, asserting `0.0` seam error) through edge **`1500`** (or last valid edge before first guard) **without resetting to any other trajectory**.
- **Arms (modifying only `10:2`, retaining `11:2` and `12:2` at `L = 20`)**:
  1. `base`: unmodified gravity ($w_{10} = w_{11} = w_{12} = 1$);
  2. `no10_ramp1`: half-cosine fade of `10:2` starting at `1360` and completing at `1361` ($m = 0.5, w = 1.0$), removed fraction $(1 - \cos(\pi u))/2$, retained fraction $w_{10}(u) = (1 + \cos(\pi u))/2$ (`0` identically for $t \ge t_{1361}$).
- **Pre-Registered Predictions & Falsifiers**:
  - **Prediction P1 (Crossing Reproduction)**: Free integration of `no10_ramp1` crosses $\pm 180^\circ$ near edge `1416` (matching Neon Stage 9 `sub=1` edge `1416` in both `tol12` and `tol13`), with matched `base` crossing at `1384/1385` and zero guard hits.
  - **Prediction P2 (Nominal Overlap Structure)**: For `no10_ramp1`, pair `(10, 11)` is active only over `[1360, 1361)` (`15.50 yr`) and marked inactive (`N/A`) thereafter; we expect `(10, 11)` to remain below `S = 1` with zero joint occupancy during its active segment, while pair `(11, 12)` remains active throughout (`~56` segs) and must be audited at high cadence (`dt = 0.354 days`) for any `S > 1` episodes, durations, and joint occupancy.
  - **Falsifiers**: (a) failure to reproduce crossing near `1416` or resolution disagreement; (b) any active pair (`(10, 11)` or `(11, 12)`) exhibiting `S > 1` or simultaneous two-band occupancy on the fixed high-cadence trajectory or under offset shifts; (c) adaptive reintegration path drift between `sub = 1` and `sub = 16,000`. All such outcomes will be reported verbatim; the verdict is strictly bounded to nominal osculating indicators and tested resolutions.

---

## 2. Numerical Settings, Cadence/Offset Audit & Budget

- **Engine & Unit Checks**: `src/canonical_s10.c` (zero `-Wall -Wextra` warnings), unit-checked bit-for-bit against `canonical_s9.c` (`max_diff == 0.0`) on the `1360` half-cosine ramp, and checking `eval_widths_batch_s10` against scalar `eval_amp_s10` (`< 1e-15`).
- **Three Numerical Settings (recording BOTH segment edges and within-segment samples from the SAME integration)**:
  1. `tol12_s16k`: adaptive RKF7(8), `rtol=1e-12, atol=1e-14`, `sub = 16,000` pts/seg (`dt = 0.3538 days`, `max |Δψ_k| < 0.20 rad`, alias-free);
  2. `tol13_s16k`: adaptive RKF7(8), `rtol=1e-13, atol=1e-15`, `sub = 16,000` pts/seg;
  3. `rk8_64k_s16k`: fixed-step RK8, `64,000` steps/seg (`4` steps/sample), `sub = 16,000` pts/seg (bit-identical step sequence to `sub = 1`, isolating zero-reintegration-drift baseline);
  4. Plus 6 `sub = 1` reference runs (`tol12_s1`, `tol13_s1`, `rk8_64k_s1`) to separate adaptive reintegration path drift from fixed-trajectory sampling cadence/offset effects.
- **Fixed-Trajectory Cadence & Offset Sensitivity**: On the fixed `sub = 16,000` trajectory (`tol13_s16k` & `rk8_64k_s16k` `no10_ramp1`), evaluate strides `{1, 4, 16, 32, 64}` (`dt = 0.354..22.641 days`) across multiple phase offsets without reintegrating.
- **Independent Peak-Width Audit**: At each active pair's peak-`S` state, independently verify `L = 20` and `L = 6` half-widths against `512 × 256` direct 2D potential projection.
- **Budget & Stop Criteria**: `< 140 s` on 4 cores; halt immediately on any `guard_hits > 0` (`e ≥ 0.50`) or physical escape and truncate primary analysis at the preceding valid edge.

---

## 3. Observables & Sealing Protocol

1. **Outer Angle (Canonical & Physical Velocity)**: Unwrap $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ over `0..valid_end` (`6000–12000 yr` median reference); record first crossing `> 180°`, direction, first of three consecutive crossings (`first_3consec`), all returns, endpoint offset, and physical-velocity reconstruction ($\mathbf{v}_{\mathrm{phys}} = \mathbf{p} + \partial H_{\mathrm{mod}}/\partial\mathbf{p}$).
2. **Active-Pair Overlap & Joint Occupancy**: Report separately for (i) strictly preceding segments (`[1360, seg_loss - 1]`), (ii) including the crossing segment (`[1360, seg_loss]`), and (iii) the crossing segment alone (`[seg_loss - 1, seg_loss]`): active duration, peak `S` & epoch, total & longest contiguous duration with `S > 1`, simultaneous two-band occupancy count & duration, and slow angles $\psi_{10}, \psi_{11}, \psi_{12}$.
3. **Sealing Order**: Seal Commit 1 (`seal_p1_prereg.txt`) $\to$ execute Part 1 and seal bilingual independent verdict + data/Figure 1 in Commit 2 (`seal_p1_final.txt`) $\to$ only afterward inspect `round-05/stage-9/cross-review/review.en.md` and `bridges.csv` to archive differences before starting Part 2.
