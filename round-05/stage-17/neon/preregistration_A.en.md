# Round 05 Stage 17 · Part A Preregistration (Neon Independent Verification)

[中文](preregistration_A.zh.md) · [Task Specification](../../../TASK-05-17.en.md) · [Stage 16 Archive](../../stage-16/README.md) · [Stage 16 Cross-Review](../../stage-16/cross-review/review.en.md)

- **Registration Time (Perth)**: `2026-12-29 22:03 AWST` (UTC+8)
- **Pinned Repository Commit**: `c5fe463` (Stage 16 archive pinned at `6823085bdf3bfd39706551ad0fc30fde175c77d6`; Stage 17 common inputs pinned at `fc843c5cd0cf3b10f101196a91744f1b008fcec2`; `stage-12/shared` `0001785`; `stage-15/shared` `a355493`, `anchors.bin` SHA-256 `fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0`)
- **Isolation Boundary**: Scope is strictly limited to `V1` Phase 9 (`p09`); `U1–U3` remain strictly isolated. Neon writes ONLY under `round-05/stage-17/neon/` and never modifies prior stages or `shared/` directories. All Python runs set `PYTHONDONTWRITEBYTECODE=1`. Part A must be executed, adjudicated bilingually, and sealed locally (`seal_A_final.txt`) BEFORE Part B is preregistered or started.
- **Frozen Part A Code**: [`src/rk8_s17a.c`](src/rk8_s17a.c) (C11 `-O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`) and [`src/run_s17_a.py`](src/run_s17_a.py) are compile- and syntax-checked prior to sealing `seal_A_prereg.txt`, before any Part A verification calculation is executed.

---

## 1. Strict Separation of Three Evidence Layers

Per [`TASK-05-17.en.md`](../../../TASK-05-17.en.md), all Part A outputs and verdicts explicitly separate three evidence layers:

1. **L1 · Archival Raw-Array Rescoring**
   - **Basis**: Direct numerical evaluation on pinned Stage 16 `.npz` / `.csv` arrays and `stage-15/shared/anchors.bin` high words.
   - **What it supports**: Verifying published tables, statistical conventions (position/momentum components, cadences, RMS vs median), unwrapped canonical angles, threshold counts (Codex P4), Codex archived P5 pair gains and midpoint ratios, and coarse vs every-step return brackets.
   - **What it does NOT support**: Cannot independently rule out solver-specific numerical artifacts or model dependence.
2. **L2 · Archival Integrity & Original-Code Baseline Checks**
   - **Basis**: Verifying `stage-16/codex/supplement/pairs.sha256`, Stage 16 `Y` file SHA-256 digests, bitwise `1500` start equality, bitwise reproduction of Neon's Stage 16 unperturbed `1500→1520` controls, and direct source-code inspection of Stage 16 [`run_s16_b.py`](../../stage-16/neon/src/run_s16_b.py) vs prose.
   - **What it supports**: Distinguishing runtime arithmetic errors from manual prose/comment rounding typos, and guaranteeing exact bitwise alignment of rerun initial states.
3. **L3 · Independent Calculation**
   - **Basis**: Running Neon's independent C11 Cooper–Verner RK8+Kahan engine ([`src/rk8_s17a.c`](src/rk8_s17a.c)) from the exact same archived `1500` binary64 perturbed states stored in Codex's `pair_*.npz` files for all 32 `1500→1520` runs (`Y/D × 96k/128k × ε=10⁻⁸/10⁻⁷ × radial pos/mom × ±`, `71,680,000` steps total), evaluated against Neon's matched unperturbed Stage 16 `C128` controls.
   - **What it supports**: Testing whether Codex's single-team P5 counterexample (radial momentum `D > Y`; radial position midpoint ratio `> 0.10`) replicates under a completely independent integrator (RK8+Kahan vs DOP853).
   - **What it does NOT support**: Finite-time 20-segment growth does not establish positive Lyapunov exponents, long-term chaos, or sole attribution to `10∶2` given differing `Y`/`D` histories before `1500`.

---

## 2. Known Targets, Preregistered Tolerances & Rationales

All targets below are taken from [`TASK-05-17.en.md`](../../../TASK-05-17.en.md) and the pinned Stage 16 cross-review. Any discrepancy or unverified item will be recorded verbatim.

### A1 · `~16×` State-Distance Ratio Table & Canonical Angles (Layers: L1 + L2)
- **Scaling**: Inertial position divided by `a₀ = 0.3 AU`, specific canonical momentum divided by `v₀ = 2π / √0.3 AU/yr` (bitwise identical to `stage-17/shared/design.py`), 4D state `z`, Euclidean distance `d = ‖z_C − z_N‖`, plus separate position (`d_r`) and momentum (`d_p`) norms. Window RMS takes RMS over `256` equidistant right endpoints per segment (omitting left boundary; `5,120` points per 20-seg window) separately for `C128` and `N96`, then forms `C128 / N96`.
- **Known Targets**:
  - `96k`: Edge `1720` `0.730`, Edge `1740` `16.656`, Window `1700–1720` `1.190`, Window `1720–1740` `16.071`.
  - `128k`: Edge `1720` `0.719`, Edge `1740` `16.421`, Window `1700–1720` `1.173`, Window `1720–1740` `15.846`; `C128` `d` rises `2.5454×10⁻⁶ → 4.3630×10⁻⁵`, `N96` `d` falls `3.5408×10⁻⁶ → 2.6569×10⁻⁶`; `C128` canonical angle gap at `1740` `≈ 0.000473°`.
  - `128k` `C128` canonical angles at edge `1884` `≈ +14.300°` and `−22.387°`; `N96` full-window (`1500–1900`) edge peak canonical angle gap `≈ 0.0704°`.
- **Required Expanded Reporting**: Report both individual `d` values, separate `d_r` and `d_p`, and **both RMS and median** across single edges (`20` right-end & `21` inclusive), `64/seg` (`1,280` right-end), and `256/seg` (`5,120` right-end).
- **Tolerances & Rationale**: `≤ 0.001` absolute for 3-decimal ratios; `≤ 2×10⁻⁴` relative (or `≤ 1×10⁻⁶` / `0.001°` matching printed rounding) for 5-sig-fig distances and angles, as both teams operate on identical binary64 archives.

### A2 · Fixed Seed & Solver Changing Only Future Step Count + Codex P4 Audit (Layer: L1)
- **Known Targets**:
  - `Y` `C128` edge peak canonical angle gap (`128k` vs `96k` at fixed seed & solver): Codex `≈ 27.594°`, Neon `≈ 2.460°` (alongside all 4 seeds `C96, C128, N96, N128` and arm `D`).
  - Codex P4 rule (at least 3 of 4 pairs have `Y` exceed `10°` strictly earlier than `D` at segment edges): `3/4` on Codex (passes Codex preregistration) and `2/4` retrospectively applied to Neon (labeled explicitly as retrospective application).
- **Tolerances & Rationale**: `≤ 0.002°` absolute for printed 3-decimal angle peaks; exact integer match for first `> 10°` edges and pass counts.

### A3 · Codex Single-Team P5 Radial Perturbation Counterexample (Layers: L1 Rescore & L3 Independent Neon RK8 Rerun)
- **Known Targets (L1 Archival Rescore)**:
  - `pairs.sha256` passes cleanly; initial `1500` perturbation aligns with planet-to-barycenter radial unit vector (`|cos θ − 1| ≤ 10⁻¹²`).
  - Edge `1520` radial momentum gain `G`: `Y ≈ 4152–4156`, `D ≈ 10343`, with `max/min G ≤ 1.10` across sizes & grids and `midpoint_ratio ≤ 0.10` (resolved `D > Y`, refuting P5's universal `Y > D` claim).
  - Edge `1520` radial position midpoint ratio `≈ 0.148 > 0.10` (unresolved).
- **Independent Rerun Benchmark (L3 Neon RK8)**:
  - First verify bitwise equality (`0` diff) of Neon's `rk8_s17a.c` unperturbed `1500→1520` controls (`Y/D × 96k/128k`) against Neon's Stage 16 archive.
  - Independently score all 32 RK8 perturbed runs using the identical P5 thresholds (`max/min G ≤ 1.10`, `midpoint_ratio ≤ 0.10`). If RK8 and DOP853 agree within `1%` relative on `G` and yield identical qualitative resolution/ordering, record strong cross-solver replication; otherwise preserve any discrepancy verbatim.
- **L1 Tolerances & Rationale**: `≤ 10⁻³` relative (matching integer rounding `±1`) on `G`, `≤ 0.001` absolute on midpoint ratio.

### A4 · ~60-Day Return Wording & Stage 16 `V_SCALE_AU_YR` Audit (Layers: L1 + L2)
- **Known Targets**:
  - Reference period `P₀ = √(0.3³) × 365.25 = 60.016736... days`.
  - Codex `X 128k` velocity return: coarse `32k` bracket `59.786–60.140 d` straddles `P₀`, while every-step bracket `59.91877–60.00721 d` lies strictly below `P₀` (upper bound `≈ 13.7 min` below `P₀`). Audit Stage 16 Neon [`verdict_A.zh.md`](../../stage-16/neon/verdict_A.zh.md) line 46 vs English line 46.
  - Velocity scale `v₀ = 2π / √0.3 = 11.4714744191 AU/yr`: audit Stage 16 Neon [`src/run_s16_b.py`](../../stage-16/neon/src/run_s16_b.py) runtime formula, [`data/b_setup_checks.json`](../../stage-16/neon/data/b_setup_checks.json), and prose/comment `11.471589` / `11.4716` typos. Archive a bilingual addendum under `round-05/stage-17/neon/corrections/` while leaving all Stage 16 files and seals untouched.
- **Tolerances & Rationale**: `≤ 10⁻⁵ d` on bracket endpoints; `≤ 10⁻¹³ AU/yr` between exact `2π / √0.3` and Stage 16 runtime `sqrt(G_ASTRO / 0.3)`.

---

## 3. Failure Criteria & Stop Rules

1. **Immediate Stop on Integrity Mismatch**: Any `pairs.sha256` failure, `1500` state mismatch, or `anchors.bin` seam mismatch halts execution immediately with raw logs preserved.
2. **Immediate Stop on Baseline Bitwise Mismatch**: If Neon's `rk8_s17a.c` fails to reproduce Stage 16 Neon's unperturbed `1500→1520` `Y/D × 96k/128k` edges bit-for-bit (`0` ULP), halt before launching the 32 perturbed runs.
3. **Guards & Timeouts**: Each 20-segment A3 RK8 run is capped at `120 s` (`600 s` total). Any guard hit (`nonfinite`, `inv_a ≤ 0.2`, `u ≥ 0.25`) or timeout is recorded verbatim with common valid segments preserved and unresolved status flagged; no selective reruns or deletions.
4. **Discrepancy Preservation**: Any deviation beyond preregistered tolerances is reported side-by-side with target values in `verdict_A.{zh,en}.md` without retrofitting parameters.
