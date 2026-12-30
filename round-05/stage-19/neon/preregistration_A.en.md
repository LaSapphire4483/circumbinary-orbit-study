# Round 05 Stage 19 Part A Preregistration (Neon Independent Verification & Errata)

- **Timestamp (Perth time)**: `2026-12-30T17:35:00+08:00`
- **Pinned References**:
  - Brief: `TASK-05-19.md` / `TASK-05-19.en.md` (commit `2340379`)
  - Stage 18 release: `c3e0205af59709dd0021917cb48b2da8f6f186a7`
  - Neon original seal: `ded786e42247c664877e8ead4b00a436070a200d`
  - Shared inputs: `03c5ec7dd45c99016064a73cfc2daa178d007b94` (`states.bin` SHA-256 `eb697814d922a8c93183a436b563d54e29210c1c59b687c7c0fbe3aafd21eef1`)
  - Scope: strictly `V1` Phase 9 (`p09`), arm `Y` (retains `10∶2`, removes specified `11∶2` term, `dw10 = 0, dw11 = -1`), window `1720–1740`. `U1–U3` strictly isolated. All writes strictly confined to `round-05/stage-19/neon/`; archived files strictly read-only.

---

## 1. Strict Separation of Evidence Layers

Every CSV output and verdict table explicitly labels `evidence_layer`:
1. **`native_replay`**: Compile unmodified `round-05/stage-18/neon/src/rk8_s18.c` (with `-fno-fast-math -ffp-contract=off`) and natively replay Neon's **4 `N96` baselines** (`C/N × 96k/128k`) and **16 `N96 direct` signed trajectories** (`C/N × 10⁻⁸/10⁻⁷ × -/+ × 96k/128k`) over `1720–1740`, comparing every `float64` bit of `planet_edges (21,4)`, `planet_dense (20,256,4)`, step counts, and guards against the archived `.npz` states, retaining any non-zero bitwise difference.
2. **`archived_rescore`**: Independently recompute from BOTH Codex's and Neon's raw archived `.npz` state arrays BEFORE comparing to `matched.csv` and `unresolved.csv`:
   - Initial 32-byte alignment against `states.bin`, step counts, 256 right endpoints, 21 edges, Kahan clearing, and guard counts;
   - `N96 direct` across every edge `1728–1734`, `1740`, and all-5,120 right-endpoint RMS: realized `h`, signed normalized `R`, `G`, `signal`, both midpoint arithmetic orders (`sum_first` and `sub_first`), each solver's own actual handoff gap `Δ`, and relative residual `E`;
   - Joint 4-cell gates (`size_factor ≤ 1.10`, `step_factor ≤ 1.10`, `all_factor ≤ 1.10`, `mid_max ≤ 0.10`, `signal_min > 1e-12`) scored **separately** from closure `E ≤ 20%`;
   - `[1729, 1731]` closed-interval legacy trough audit at `64` and `256` points/seg (minimum `G`, earliest time, adjacent neighbors, endpoint censoring, and actual handoff gap minimum);
   - All `16` midpoints for `C` source, `128k`, `10⁻⁸` (both arithmetic orders) against `report_fixes.csv`, plus full audit of cross-review Sections 5–6 (all-cell ranges, counts, four-axis `E_M17 * G` non-constancy, max anti-parallel angle deviation, all-offset inter-trajectory angle gaps, and `256`/seg dense baseline angle peaks).
3. **`new_integration`**: None in Part A; finer cadence (`1280/6400`/seg) and variational/control integrations are reserved strictly for Part B after `seal_A_final.txt` and `seal_B_prereg.txt`.

---

## 2. Quantitative Criteria, Tolerances & Falsifiers

| ID | Target | Tolerance / Criterion | Falsifier |
|---|---|---|---|
| **T-A0** | Archive & manifest integrity | `replay-review.sh --verify` passes; `stage-18/15/12/shared` manifests, `stage-18/neon/seal_final.txt`, `stage-18/codex/{raw,MANIFEST}.sha256` all `OK`; 32-byte exact match to `states.bin` | Any hash or initial-byte mismatch |
| **T-A1** | Neon 20-path `N96` native replay | `0` differing bits across all `21×4` edges and `20×256×4` dense points, `0` guards | Any non-zero bit difference (retained and reported verbatim) |
| **T-A2** | Independent reproduction of seg `1730` discrepancy | Raw-state rescore of `N96, C, 128k, 10⁻⁷, 1730` tests whether Codex vs Neon `G` differs by `> 2×` (`~0.000936` vs `~0.001990`) with both `mid > 0.10` (`~0.937` vs `~0.555`); agreement with `matched.csv`/`unresolved.csv` within `≤ 1e-12` | Failure to reproduce `> 2×` discrepancy or mismatch `> 1e-12` against cross-review tables |
| **T-A3** | Midpoint arithmetic-order sensitivity | Compare `sum_first` vs `sub_first` everywhere; check whether any `mid ≤ 0.10` gate flips | Any gate flip between arithmetic orders is logged as a counterexample |
| **T-A4** | 16-midpoint audit & Stage 18 report correction | All 16 `C, 128k, 10⁻⁸` raw-state midpoints match sealed CSV within `≤ 1e-15`, confirming the 8 replacements in `report_fixes.csv`; deterministic script generates complete `corrections/stage18.report.{zh,en}.md` with working relative links while leaving Stage 18 originals untouched | Any value mismatch, broken relative link, or modification of Stage 18 archive |

---

## 3. Resource Budget & Frozen Code

- **Budget**: 4-core CPU; 20-path native replay (`44.8M` RK8 steps) expected `< 90 s` wall (cap `300 s`), raw-state rescoring & report generation `< 20 s`, disk `< 5 MB`.
- **Frozen Source Files**:
  - `round-05/stage-19/neon/src/run_s19_a.py`
  - `round-05/stage-19/neon/src/fix_s18_reports.py`
  - Replay kernel: read-only `round-05/stage-18/neon/src/rk8_s18.c`.
- **Interpretive Prohibitions**: Never interpret solver differences at seg `1730` as true-solution error; never interpret small `G` as loss of resonance; never treat discrete minima as continuous zeros.
