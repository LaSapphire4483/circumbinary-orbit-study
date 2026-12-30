# Round 05 Stage 21 Part A Preregistration (Independent Audit & Stage 20 Corrections)

> **Preregistration Timestamp (Perth time)**: `2026-12-30T22:42:00+08:00`
> **Pinned References**: Stage 20 archive `87aa7ec6bd3263d00ab0c201957f0470b803cbb6` (`bash round-05/stage-20/replay-review.sh --verify` PASSED); Stage 21 shared inputs `166a929ee8dca6b03b096f5ff4abdca1b03bc187` (`round-05/stage-21/shared/MANIFEST.sha256` PASSED); current `main` commit `6f96a94785f17dcfed8635977ffeff9689593854`.
> **Scope & Isolation**: Strictly limited to `V1` Phase 9 (`p09`), `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr). `U1–U3` remain strictly sealed; all prior stages and `shared/` are strictly read-only; all new files live solely under `round-05/stage-21/neon/`. Part B will not begin until Part A verification, corrections, and verdict are sealed (`seal_A_final.txt`).

---

## 1. Part A Audit & Correction Plan (Per `TASK-05-21.en.md` §4)

### 1.1 A1: Independent Two-Path Sign-Reversal & Cancellation Rescore (`archived_rescore`)
- **Inputs**: Raw `.npz` archives ONLY (never summary CSVs): Codex `stage-20/codex/raw/pair_{0..3}_{96000,128000}.npz` (+ `stage-19/codex/raw/{Y,Yminus10}_{0..3}_{96000,128000}.npz`) and Neon `stage-20/neon/data/twopath/twopath_{C128_C,C128_N,N96_C,N96_N}_{96000,128000}.npz`.
- **Coverage**: `4` centers × `2` step counts (`96k, 128k`) × `2` implementations (`Codex, Neon`) × `2` paths (`r = 0, 1`), across `4` primary/diagnostic windows (`1730`, `1740`, `late (1735, 1740]`, `full (1720, 1740]`) AND all `21` segment boundaries `1720..1740`.
- **Four Distinct Sign Phenomena**:
  1. Opposite signs within a single path (`Δq_E · Δq_P < 0`);
  2. `Δq_E` sign reversal across paths (`r = 0` vs `r = 1`);
  3. `Δq_P` sign reversal across paths (`r = 0` vs `r = 1`);
  4. Simultaneous reversal of BOTH `Δq_E` and `Δq_P` across paths.
- **Zero / Uncertain Sign Gate**: Check every sign against both `96k/128k` grid difference and scalar closure error (`|v_128k| > max(1e-12, 5|Δ_grid|, 5·scal_clos)` with matching `96k/128k` sign), explicitly marking `1720` as exact zero.
- **Two Falsifiable Cross-Review Tests**:
  - **Test A1-1 (`10/16` simultaneous-reversal check)**: Verify whether at `128k` across the `16` `(center, window)` combinations (`1730, 1740, late, full`), **exactly `10/16`** reverse BOTH `E` and `P` between `r = 0` and `r = 1`, list all `6` non-reversing counterexamples (plus all boundary counterexamples), and run the `2×` dominance test.
  - **Test A1-2 (`94.45%` projected-cancellation counterexample)**: Strictly separate (a) scalar projected cancellation `C_proj = 1 − |Δq_E + Δq_P|/(|Δq_E| + |Δq_P|)`, (b) channel vector-norm cancellation `C_vec_A = 1 − ‖A₁ − A₀‖/(‖E_A‖ + ‖P_A‖)` & `C_vec_B`, and (c) response residual `ρ = ‖A + B‖/(‖A‖ + ‖B‖)`. Verify whether `C128 · C` at `1740, r = 1` has `C_proj ≈ 94.45%` (NOT `> 99.9%`) and list ALL cells with `C_proj < 99.9%`.

### 1.2 A2: Stage 20 Native Two-Path Replay (`native_replay`)
- Replay `96k` and `128k` for **`C128 · C` (center 0) and `N96 · N` (center 3)** (`4` full `1720→1740` coupled 80-ODE runs) using Neon's unmodified Stage 20 solver `round-05/stage-20/neon/src/rk8_s20.c` (`run_twopath_rk8_s20`), checking `0` guards across all 5 guards and IEEE-754 `uint64` bitwise equality (`0` diff bits) against archived `twopath_*.npz`.

### 1.3 A3: Stage 20 Errata, Orbital-Phase Offsets & `alpha` Bit Check
1. **Five Numeric Print Errors & Amplitude Monotonicity**: Re-verify from raw Stage 20 data: `3` `N96 · C` `G_min` entries (`0.0002607 → 0.0002614`), `2` `C128 · C` `ρ` roundings (`1740 λ=0.5`: `0.01609 → 0.01608`; `late λ=1`: `0.01778 → 0.01777`), and `N96` at `1740` `a₁(λ)` monotonic rise (`37.956 → 39.414/39.416 → 64.650/64.651`).
2. **Binary-Barycentre Distance Extrema & Orbital Phase**: Recompute `r(t)` and its local extrema directly from `stage-20/codex/raw/pair_{2,3}_{96000,128000}.npz` + `stage-15` ephemeris binary barycentre (`archived_rescore`), verifying the `N96 · N` offsets (`+8.45` d after apoapsis, `-3.27` d before periapsis, `-11.59` d before next apoapsis, `293.6°` sweep), the `246`-pair extrema counts (`184/246` troughs closer to apoapsis, `245/246` peaks closer to periapsis), and the `1`-step (`~85` min) `96k` native bracket difference on `N96 · C`.
3. **Stage 19 7-Version Dual SHA-256 Table**: Recompute BOTH `run_s19_b.py` file SHA-256 AND `seal_B_prereg.txt` manifest SHA-256 directly via `git show` for all 7 commits into `corrections/preflight_timeline_7versions_fixed.csv`.
4. **Stage 20 Preflight JSON Flag Repair**: Produce `corrections/b_preflight_checks_fixed.json` unambiguously separating `all_original_preflight_passed: false` (`3/4`) and `all_amended_preflight_passed: true` (`4/4` under `< 1e-9`).
5. **`alpha` Bitwise Parsing Check**: Reproduce `alpha.csv` by comparing exact round-trip `float(str)` vs default pandas C parsing on `stage-18/shared/centers.csv` and confirming bitwise identity between `stage-21/shared/starts.csv` `alpha_hex` and exact round-trip values.

### 1.4 A4: Stage 20 Complete Corrections Package (`corrections/`)
Generated programmatically by frozen `src/fix_s20_reports.py`:
- `corrections/stage20.report.zh.md` & `corrections/stage20.report.en.md`
- `corrections/stage20_errata.zh.md` & `corrections/stage20_errata.en.md`
- `corrections/stage20_report_line_diffs.csv`
- `corrections/report_audit_s20_corrected.csv` (verifying `100%` of the 472 audited cells satisfy `last_digits ≤ 0.5`)
- `corrections/link_audit.csv` (`0` broken relative links).

---

## 2. Frozen Files
- [src/run_s21_a.py](src/run_s21_a.py)
- [src/fix_s20_reports.py](src/fix_s20_reports.py)
- Sealed together with this preregistration in `seal_A_prereg.txt`.
