# Round 05 Stage 20 Part A Preregistration (Independent Verification of Archived Evidence & Bilingual Report Corrections)

- **Timestamp (Perth time)**: `2026-12-30T20:48:00+08:00`
- **Pinned References**:
  - Stage 20 brief & merge baseline: `dc89ad1` (`TASK-05-20.md`, `TASK-05-20.en.md`)
  - Stage 19 release baseline: `d235ec8ec47542856ae71ce753ef48c3b36cb9e9` (`bash round-05/stage-19/replay-review.sh --verify` passed)
  - Neon Stage 19 final seal: `fde00b61340e814775a8211fbb3f2fc35dc308c9`
  - Shared inputs: `03c5ec7dd45c99016064a73cfc2daa178d007b94` (`stage-18/shared/states.bin` rows `0, 33, 66, 99`, `centers.csv`, `pairs.csv`)
- **Scope & Isolation**: Strictly confined to `V1` Phase 9 (`p09`), `1720–1740` (`H = 15.496846586151104` yr, `365.25` days/yr = `5660.223215591691` days/seg). `U1–U3` strictly isolated. All archived files remain read-only; all new files are written solely under `round-05/stage-20/neon/`. Part A verdict and corrections will be sealed before Part B is preregistered or executed; no predictions, code, numbers, or verdicts are shared with Codex prior to both final seals.

---

## 1. Evidence Layers & Execution Order

Every Part A output explicitly tags its `evidence_layer` and keeps the three layers strictly separated:
1. **`archived_rescore`**: Work directly from each team's raw Stage 19 `.npz` arrays (and raw Stage 18 `.npz` finite-difference arrays) without using summary tables as inputs; compare against cross-review tables (`posthoc_minima.csv`, `B_dips.csv`, `A_telemetry.csv`, `gain_definition.csv`, `truncated_events.csv`, `threshold_history.csv`, `kepler_check.csv`, `extra_guard.csv`) only after independent recomputation.
2. **`native_replay`**: Compile unmodified `round-05/stage-19/neon/src/rk8_var_s19.c` (no fast-math, `-ffp-contract=off`) and natively replay Neon's four `Y, N96` trajectories (`C, N × 96k, 128k`) from `1720` to `1740` (including `[1729, 1731]` at `6400`/seg), checking IEEE-754 `uint64` bitwise identity across all 9 output arrays.
3. **`new_experiment`**: Deferred entirely to Part B after `seal_A_final.txt` is committed.

---

## 2. Verification Items, Tolerances & Refutation Criteria

| Item | Independent Audit Scope | Pass Tolerance / Gate | Refutation / Failure Condition |
|---|---|---|---|
| **A1a Raw-Array Rescore** | From Codex & Neon raw Stage 19 `.npz` (`Y, N96`, providers `C, N`, `96k, 128k`), recompute `G = ‖D‖`, `A = √(1−α²) M t`, `B = α M n`, `d = ‖A‖ − ‖B‖` on closed `[1729, 1731]` at `64, 256, 1280, 6400`/seg. Verify array ordering, `[0.3, 0.3, 2π/√0.3, 2π/√0.3]` scaling, initial bytes, and `6400 → 256` nesting. List earliest global minimum + neighbors, ALL strict local minima, ALL exact zeros or adjacent sign brackets of `d`, and runners-up under both definitions (all local minima vs `≥ 0.02`-seg separation via exact integer index test) | `0` initial-byte diffs; `0.0` nesting diff; exact index match (`Δk = 0`) and `|ΔG_min| ≤ 1e-12` vs `B_dips.csv` | Any ordering, scaling, initial-byte, or nesting mismatch; or any index mismatch (`Δk ≠ 0`) or depth discrepancy `> 1e-10` vs `B_dips.csv` |
| **A1b Native Replay** | Replay Neon's 4 `Y, N96` runs (`C, N × 96k, 128k`) from `1720` to `1740` with unmodified `rk8_var_s19.c` and compare all 9 arrays (`y/M/xi` edges, dense, fine) | `4/4` runs `0` guards and `diff_bits == 0` on all 9 arrays | Any guard trigger (`> 0`) or any bitwise mismatch (`diff_bits > 0`) |
| **A2 ~41-Day Lag Audit** | Compare `6400`/seg recomputation against `posthoc_minima.csv`. Compute exact bracket-to-minimum sample lag AND neighbor-extended lag range (`H = 15.496846586151104` yr × `365.25` d/yr) for `N` (`1729.2653125` vs bracket `1729.25796875–1729.258125`, expected `40.68–41.57` days) and `C` (`1729.981875` vs bracket `1729.981875–1729.98203125`), mark censoring, and explicitly separate the ~11.10-yr inter-provider gap (`C` vs `N`) | Exact index agreement (`Δt = 0`, rel `G` diff `≤ 1e-12`) with `posthoc_minima.csv`; `N` sample lag within `40.68–41.57` days | Independent recomputation shows `N` lag outside `40.68–41.57` days, `C` bracket not starting at minimum, or unrecorded boundary censoring |
| **A3 Sections 5 & 6 Errata** | (1) Fix swapped Codex `stats` reader (`steps, guard_flag, peak_e`) and recompute all 20 telemetry rows vs `A_telemetry.csv`; (2) recompute `1740` FD vs independent column `D` separated by step count, amplitude, implementation, and center, auditing Stage 19 Section 3.2's `≤ 0.1%` claim; (3) report all 8 intervention ratios under both `‖D‖` and `‖A+B‖` vs `gain_definition.csv`; (4) restore ALL untruncated `Y` & `Y−10` departures/re-entries (`85/88` on `Y−10 C128` vs 20-item cap), reporting both `last − first` and `count × spacing` residence durations with explicit censoring | `20/20` telemetry rows exact match vs `A_telemetry.csv`; `8/8` ratios within `1e-12` vs `gain_definition.csv`; exact `85/88` exit/re-entry counts vs `truncated_events.csv` | Any fixed table disagrees with raw-array recomputation or cross-review benchmarks (`> 1e-10`), or any event list remains truncated |
| **A4 Tableau, Guards, 7 Preflight Versions & Report Corrections** | (1) Verify `rk8_var_s19.c`'s 13-stage rational tableau in exact `fractions.Fraction` arithmetic across all 200 order-1..8 Butcher rooted trees and order-9 trees (confirming Fehlberg 7/8-type 8th-order method, NOT Cooper–Verner); (2) audit stage-level vs sample-level guard coverage vs `extra_guard.csv`; (3) score all derivative, Kepler, and 1-seg pilot checks across all 7 versions (`threshold_history.csv`) against BOTH original (`d7375ac`) and amended (`ff429d5`) tolerances with timestamps and failures; (4) programmatically generate full corrected Stage 19 reports (`zh/en`), updated Stage 18 corrections (`zh/en`, keeping frequency conservation, surface tilt, and inverse scaling strictly as hypotheses), errata, line mappings, and fixed tables under `corrections/`, verifying `100%` of relative links | `200/200` order-1..8 tree residuals `== 0` and order-9 nonzero; `100%` relative links resolve to existing files; `0` historical files modified | Tableau fails order 8, any relative link is broken, or any prior sealed file is touched |

---

## 3. Stopping Rules, Compute Budget & Frozen Scripts

- **Stopping Rule**: Abort immediately and log any anomaly if any historical seal check fails, any initial byte mismatches, or any native replay produces a nonzero bit diff; do not proceed to Part B until resolved.
- **Budget**: 4-worker parallel native replay (`8.96M` steps total) plus raw-array audits and report generation: expected wall time `< 2 min` (cap `10 min`), disk `< 5 MB` (cap `50 MB`).
- **Frozen Files (covered by `seal_A_prereg.txt`)**:
  - `round-05/stage-20/neon/src/run_s20_a.py`
  - `round-05/stage-20/neon/src/fix_s18_s19_reports.py`
  - `round-05/stage-20/neon/preregistration_A.zh.md`
  - `round-05/stage-20/neon/preregistration_A.en.md`
