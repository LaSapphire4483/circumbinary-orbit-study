# Round 05 Stage 22 (Neon Independent) Final Report: Why Can Perturbation Direction Reverse the Effect of the 10∶2 Term?

> **Timestamp (Perth Time)**: `2027-01-02T15:42:17+08:00`
> **Baseline & Scope**: Strictly limited to `V1` Phase 9 (`p09`), `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr), Stage 21 archive `398a561` (`replay-review.sh --verify` passed, 397 files), and Stage 22 shared inputs `2864e14` (`MANIFEST.sha256` & `prepare.py` verified). Evidence layers are strictly separated: `archived_rescore`, `native_replay`, and Part B's `72` fresh 4-column integrations (`new_independent_columns`). `U1–U3` remain sealed; all prior directories and `shared/` are read-only; all writes live under `round-05/stage-22/neon/`.
> **Seal Chain**: `seal_A_prereg.txt` (`dfbf479`) → `seal_A_final.txt` (`e089c67`) → `seal_B_prereg.txt` (`934be30`, containing pre-integration frozen B2 forecast `34ad97af...`) → `seal_final.txt`.

---

## 1. Executive Summary & Core Mechanism

**Mechanistic Answer**: Perturbation direction reverses the apparent effect of removing the `10∶2` harmonic on both residual cancellation (`Δρ`) and actual gain (`ΔG`) — even while `Δq` stays strictly positive — because **changing the normal weight ratio $s = x/x(lpha)$ shifts both nearly anti-aligned channels relative to the equal-length balance $q = 0$**. Across the two histories, this mechanism operates in two geometrically opposite regimes:
1. **`N96 · N` (`j3`) — "Stationary Roots, Sweeping Weight"**: Across `ΔM ∈ [−0.01°, +0.01°]`, the analytic boundaries (`equal_rho` at `s ≈ 1.152–1.162`, `equal_G` at `s ≈ 1.144–1.150` in `late` and `1.184–1.192` at `1740`, and both `2%` bands) barely drift (`~0.006`), whereas `α ≈ 5.03×10⁻⁴` is so small that `±0.01°` sweeps the fixed-vector weight ratio $s_eta$ dramatically across **`[0.710, 1.290]`** (`±29.0%`), crossing both `equal_rho` and `equal_G` at `j3_m3` (`1.218`) and `j3_m4` (`1.290`). Consequently, **the frozen zero-shift weight-substitution B2 forecast achieves a perfect `24/24` (`6/6` hits, `0` reversals on every primary window × metric; `MAE ≤ 2.71e-4` for `Δρ`, `≤ 2.76e-3` for `normG`), decisively outperforming the unchanged reference-direction baseline (`20/24`)**.
2. **`C128 · N` (`j1`) — "Narrow Weight, Sweeping Roots"**: Here $s_eta$ spans only `[0.9887, 1.0113]` (`±1.13%`), yet orbital dynamics sweep `equal_rho` sharply from `1.053` (`j1_m4`) down to `0.974` (`j1_p4`) and `equal_G` from absent (`j1_m4`) down to `1.008` (`j1_p4`). This produces two striking findings: (a) tiny weight shifts still cross roots and decouple all three observables — `+0.84%` at `j1_p3` flips `Δρ` from negative (`T, J`) to positive (`W, F`) while `normG` stays negative; `+1.13%` at `j1_p4` (`late`) flips `normG` from `−0.178` (`T, J`) to `+0.093` (`W, F`) while `Δρ` stays positive; `−0.56%` at `j1_m2` pushes `r00` outside `2%`; (b) the zero-shift frozen B2 forecast breaks down on positive held-out shifts (`j1_p1..j1_p3`: `normG` `3/6` hits / `3/6` reversals; `Δρ` `4/6` at `1740`, `5/6` in `late`, tying the reference baseline).

---

## 2. Part A Independent Verification, Native Replay & Corrections Summary (Sealed in `e089c67`)

Full Part A verdicts and derivations are in [verdict_A.en.md](verdict_A.en.md); revised reports and audit ledgers live under [corrections/](corrections/) (Figure 1):

![Stage 22 Part A Verification and 2% Crossings](figures/fig1_s22_a_j3ms_and_crossings.png)

- **A1 Raw-Archive Rescoring (`archived_rescore`)**: Directly rescored all `16` starts × `3` arms × `2` grids × `25` windows from both Codex and Neon raw `.npz` files ([data/a1_rescore_all.csv](data/a1_rescore_all.csv), [data/a1_direction_contrasts.csv](data/a1_direction_contrasts.csv), [data/a1_2pct_crossings.csv](data/a1_2pct_crossings.csv)). Excluding the `3` ineligible `j1_w−` arms, both archives confirm **exactly `4/33` (`1740`) and `5/33` (`late`)** eligible nonzero combinations cross the `2%` threshold between `T` and `F`.
- **A2 `N96 · N, ΔM = −0.01°` (`j3_mS−`) Reversal & Native Replay**:
  - Confirmed in `late`: `T` rises `0.848% → 13.197%` while `F` drops `11.718% → 0.697%` (same `+` `Δq`, both `Δρ` and `ΔG` reversed). Normal weight rises **`29.03%`**, shifting `q` by the exact arm-independent constant **`-0.254898`** (max residual `3.33e-16`), so weight-only `W` reproduces the reversal (`11.843% → 0.636%`) while tangent-only `J` preserves `T` (`0.975% → 13.251%`) ([data/a2_j3ms_minus_4dir.csv](data/a2_j3ms_minus_4dir.csv), [data/a2_j3ms_minus_contrasts.csv](data/a2_j3ms_minus_contrasts.csv)).
  - **`native_replay`**: All `6/6` unmodified Stage 21 `rk8_s21.c` replays (`r00, r16, r32 × 96k, 128k`) completed 20 segments with `0` guards and **`total_diff_bits = 0`** across every sample ([data/a2_native_replay_j3ms_minus.csv](data/a2_native_replay_j3ms_minus.csv)).
- **A3 Revised Reports & Technical Audits**: Delivered [corrections/stage21.report.zh.md](corrections/stage21.report.zh.md), [corrections/stage21.report.en.md](corrections/stage21.report.en.md), [corrections/stage20.report.zh.md](corrections/stage20.report.zh.md), [corrections/stage20.report.en.md](corrections/stage20.report.en.md), and errata with originals untouched (`16/16` prose, `1168/1168` numeric, `152/152` links verified), plus full audits of `j1_w−` guards/spreads, interim `seal_A_final.txt` `.pyc` cache gap, 8 same-version 10-seg prefix controls (`0` diff bits), endpoint high-word projections (`max |Δproj²| = 6.66e-16`, `0` flips), and dual original-vs-amended 18-probe preflight decisions.

---

## 3. Part B Numerical Quality, Pre-Flight & 72 Fresh 4-Column Integrations

- **Pre-Flight Passed (`100%`, [data/b_preflight_checks.json](data/b_preflight_checks.json))**: `18` starts ortho/recomp/element errors `≤ 3.33e-16`; `200+400` ephem seams `0` diff, `336+528` probes `0.0` err; AD vs CD4 `2.55e-12` (`1e-4`), normalized local symplecticity `1.23e-16` (raw abs `1.29e-12`); 20-seg Kepler `max_y ≤ 3.15e-10, max_M_rel ≤ 2.02e-9`; 1-seg 4-column pilots `col_rel ≤ 4.00e-10` and **`0` diff bits** on `y, M, D_T` vs Stage 21.
- **All `72 / 72` Fresh 36-ODE Runs Qualified ([data/b_runlog.csv](data/b_runlog.csv), [data/b_quality.csv](data/b_quality.csv), [data/b_guard_events.csv](data/b_guard_events.csv))**:
  - `72/72` runs completed 20 segments with **`0` safety-guard stops** (`0` censored). Across all four independently propagated columns (`D_T, D_W, D_J, D_F`), max `‖D − Mv‖/‖D‖` is **`4.91e-06`** (`≪ 0.01`), max two-grid `D` spread is **`3.78e-09`** (`≪ 0.10`), terminal symplecticity `≤ 2.24e-04`, max condition number `4.63e+10`, and **`0` direct-vs-matrix sign oppositions**.
  - **24 Old-Start Bitwise Audit ([data/b_old_start_bitwise_refs.csv](data/b_old_start_bitwise_refs.csv))**: All `16/16` Stage 21 matched runs (`j1_m4, j1_p4, j3_m4, j3_p4`) match Stage 21 `y, M, D_T` with **`0` diff bits**; the `8` zero-shift runs (`j1_z0, j3_z0`) match Stage 20 `rk8_s20.c` to `rel_dDT ≤ 2.37e-10`. All 72 fresh `.npz` arrays are stored verbatim under `data/runs/`.
  - **Wrapper Note**: Sealed `src/analyze_s22_b.py` remains untouched; `src/analyze_s22_b_v2.py` adds only the missing `import time` line with zero changes to any physics, math, or gate logic.

---

## 4. Part B Four-Direction Contrasts & 2×2 Factorial Decomposition

Figure 2 displays all four directly propagated columns (`T, W, J, F`) across `ΔM = i/400°` in `late` (full data including `1730, full`, and all boundaries in [data/b_contrasts_4dir.csv](data/b_contrasts_4dir.csv), [data/b_factorial_decomp.csv](data/b_factorial_decomp.csv), [data/b_asymmetries.csv](data/b_asymmetries.csv)):

![Stage 22 Part B Four-Direction Factorial Sweep](figures/fig2_s22_b_4dir_factorial.png)

### 4.1 Late Window `(1735, 1740]` (`128k`) Four-Direction Table

| Start (`ΔM`) | Split | `s_β` | `Δρ(T)` | `Δρ(W)` | `Δρ(J)` | `Δρ(F)` | `normG(T)` | `normG(W)` | `normG(F)` | `2%` Band (`T` / `F`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `j1_m4` (`-0.0100°`) | control | `0.9887` | `+0.00035` | `+0.00035` | `+0.00035` | `+0.00035` | `+0.4427` | `+0.4417` | `+0.4417` | `out->out` / `out->out` |
| `j1_m3` (`-0.0075°`) | held-out | `0.9916` | `+0.00180` | `+0.00180` | `+0.00179` | `+0.00179` | `+0.2789` | `+0.2737` | `+0.2736` | `out->out` / `out->out` |
| `j1_m2` (`-0.0050°`) | held-out | `0.9944` | `+0.00501` | `+0.00501` | `+0.00501` | `+0.00501` | `+0.5362` | `+0.5260` | `+0.5259` | `in->out` / `out->out` |
| `j1_m1` (`-0.0025°`) | held-out | `0.9972` | `+0.00772` | `+0.00772` | `+0.00772` | `+0.00772` | `+0.6255` | `+0.6150` | `+0.6149` | `in->out` / `in->out` |
| `j1_z0` (`+0.0000°`) | control | `1.0000` | `+0.00639` | `+0.00639` | `+0.00639` | `+0.00639` | `+0.3596` | `+0.3596` | `+0.3596` | `in->in` / `in->in` |
| `j1_p1` (`+0.0025°`) | held-out | `1.0028` | `+0.00009` | `+0.00009` | `+0.00009` | `+0.00009` | `-0.1154` | `-0.1149` | `-0.1146` | `in->in` / `in->in` |
| `j1_p2` (`+0.0050°`) | held-out | `1.0056` | `-0.01122` | `-0.00981` | `-0.01119` | `-0.00977` | `-0.8263` | `-0.9160` | `-0.9151` | `in->in` / `in->in` |
| `j1_p3` (`+0.0075°`) | held-out | `1.0084` | `-0.00017` | `+0.00815` | `-0.00015` | `+0.00818` | `-0.5899` | `-0.3727` | `-0.3715` | `in->in` / `in->in` |
| `j1_p4` (`+0.0100°`) | control | `1.0113` | `+0.02515` | `+0.03613` | `+0.02513` | `+0.03611` | `-0.1780` | `+0.0909` | `+0.0928` | `in->out` / `in->out` |
| `j3_m4` (`-0.0100°`) | control | `1.2903` | `+0.12349` | `-0.11207` | `+0.12276` | `-0.11020` | `+0.8678` | `-0.9084` | `-0.8990` | `in->out` / `out->in` |
| `j3_m3` (`-0.0075°`) | held-out | `1.2177` | `+0.12330` | `-0.05472` | `+0.12276` | `-0.05335` | `+0.8612` | `-0.4849` | `-0.4763` | `in->out` / `out->out` |
| `j3_m2` (`-0.0050°`) | held-out | `1.1452` | `+0.12313` | `+0.00711` | `+0.12276` | `+0.00802` | `+0.8548` | `+0.0027` | `+0.0101` | `in->out` / `out->out` |
| `j3_m1` (`-0.0025°`) | held-out | `1.0726` | `+0.12295` | `+0.07298` | `+0.12277` | `+0.07343` | `+0.8485` | `+0.5552` | `+0.5600` | `in->out` / `out->out` |
| `j3_z0` (`+0.0000°`) | control | `1.0000` | `+0.12278` | `+0.12278` | `+0.12278` | `+0.12278` | `+0.8423` | `+0.8423` | `+0.8423` | `in->out` / `in->out` |
| `j3_p1` (`+0.0025°`) | held-out | `0.9274` | `+0.12261` | `+0.12178` | `+0.12279` | `+0.12196` | `+0.8363` | `+0.5220` | `+0.5242` | `in->out` / `out->out` |
| `j3_p2` (`+0.0050°`) | held-out | `0.8548` | `+0.12244` | `+0.12033` | `+0.12281` | `+0.12070` | `+0.8305` | `+0.3617` | `+0.3644` | `in->out` / `out->out` |
| `j3_p3` (`+0.0075°`) | held-out | `0.7822` | `+0.12228` | `+0.11834` | `+0.12284` | `+0.11890` | `+0.8248` | `+0.2657` | `+0.2685` | `in->out` / `out->out` |
| `j3_p4` (`+0.0100°`) | control | `0.7097` | `+0.12212` | `+0.11571` | `+0.12286` | `+0.11646` | `+0.8193` | `+0.2020` | `+0.2049` | `in->out` / `out->out` |

### 4.2 Single Point `1740` (`128k`) Four-Direction Table

| Start (`ΔM`) | Split | `s_β` | `Δρ(T)` | `Δρ(W)` | `Δρ(J)` | `Δρ(F)` | `normG(T)` | `normG(W)` | `normG(F)` | `2%` Band (`T` / `F`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `j1_m4` (`-0.0100°`) | control | `0.9887` | `+0.00046` | `+0.00046` | `+0.00046` | `+0.00046` | `+0.6319` | `+0.6309` | `+0.6309` | `out->out` / `out->out` |
| `j1_m3` (`-0.0075°`) | held-out | `0.9916` | `+0.00173` | `+0.00173` | `+0.00173` | `+0.00173` | `+0.3176` | `+0.3126` | `+0.3125` | `out->out` / `out->out` |
| `j1_m2` (`-0.0050°`) | held-out | `0.9944` | `+0.00501` | `+0.00501` | `+0.00501` | `+0.00501` | `+0.5921` | `+0.5828` | `+0.5827` | `in->out` / `out->out` |
| `j1_m1` (`-0.0025°`) | held-out | `0.9972` | `+0.00789` | `+0.00789` | `+0.00789` | `+0.00789` | `+0.7341` | `+0.7258` | `+0.7258` | `in->out` / `in->out` |
| `j1_z0` (`+0.0000°`) | control | `1.0000` | `+0.00623` | `+0.00623` | `+0.00623` | `+0.00623` | `+0.4335` | `+0.4335` | `+0.4335` | `in->in` / `in->in` |
| `j1_p1` (`+0.0025°`) | held-out | `1.0028` | `-0.00042` | `-0.00042` | `-0.00041` | `-0.00041` | `-0.1317` | `-0.1342` | `-0.1337` | `in->in` / `in->in` |
| `j1_p2` (`+0.0050°`) | held-out | `1.0056` | `-0.01102` | `-0.00958` | `-0.01097` | `-0.00957` | `-0.8163` | `-0.9126` | `-0.9140` | `in->in` / `in->in` |
| `j1_p3` (`+0.0075°`) | held-out | `1.0084` | `-0.00401` | `+0.00433` | `-0.00404` | `+0.00430` | `-0.7188` | `-0.5219` | `-0.5223` | `in->in` / `in->in` |
| `j1_p4` (`+0.0100°`) | control | `1.0113` | `+0.01055` | `+0.02161` | `+0.01044` | `+0.02151` | `-0.3524` | `-0.0584` | `-0.0583` | `in->out` / `in->out` |
| `j3_m4` (`-0.0100°`) | control | `1.2903` | `+0.12456` | `-0.11024` | `+0.12385` | `-0.10831` | `+0.9128` | `-0.8282` | `-0.8131` | `in->out` / `out->in` |
| `j3_m3` (`-0.0075°`) | held-out | `1.2177` | `+0.12439` | `-0.05212` | `+0.12386` | `-0.05068` | `+0.9088` | `-0.2372` | `-0.2262` | `in->out` / `out->out` |
| `j3_m2` (`-0.0050°`) | held-out | `1.1452` | `+0.12422` | `+0.00978` | `+0.12386` | `+0.01074` | `+0.9050` | `+0.2751` | `+0.2823` | `in->out` / `out->out` |
| `j3_m1` (`-0.0025°`) | held-out | `1.0726` | `+0.12405` | `+0.07569` | `+0.12388` | `+0.07617` | `+0.9012` | `+0.7218` | `+0.7253` | `in->out` / `out->out` |
| `j3_z0` (`+0.0000°`) | control | `1.0000` | `+0.12389` | `+0.12389` | `+0.12389` | `+0.12389` | `+0.8976` | `+0.8976` | `+0.8976` | `in->out` / `in->out` |
| `j3_p1` (`+0.0025°`) | held-out | `0.9274` | `+0.12373` | `+0.12288` | `+0.12391` | `+0.12306` | `+0.8941` | `+0.6848` | `+0.6864` | `in->out` / `out->out` |
| `j3_p2` (`+0.0050°`) | held-out | `0.8548` | `+0.12358` | `+0.12141` | `+0.12393` | `+0.12177` | `+0.8908` | `+0.5662` | `+0.5683` | `in->out` / `out->out` |
| `j3_p3` (`+0.0075°`) | held-out | `0.7822` | `+0.12342` | `+0.11941` | `+0.12396` | `+0.11995` | `+0.8876` | `+0.4911` | `+0.4935` | `in->out` / `out->out` |
| `j3_p4` (`+0.0100°`) | control | `0.7097` | `+0.12327` | `+0.11676` | `+0.12399` | `+0.11747` | `+0.8845` | `+0.4399` | `+0.4422` | `in->out` / `out->out` |

- **Weight vs Tangent vs Interaction (`2×2` Factorial)**:
  - On `N96 · N`, weight effect (`W − T`) accounts for **`99.2%–101.6%`** of total `F − T` on `Δρ` across negative shifts and **`99.0%–100.9%`** on `normG` across all shifts; tangent (`J − T`) and interaction (`F − J − W + T`) remain `< 2%`.
  - On `C128 · N`, even though `s_β` shifts by at most `±1.13%`, weight effect still drives `> 99%` of the sign reversals at `j1_p3` (`Δρ`: `−0.00017 → +0.00818` in `late`, `−0.00401 → +0.00430` at `1740`) and `j1_p4` (`late` `normG`: `−0.1780 → +0.0928`), as well as the `j1_m2` `r00` exit from the `2%` band.
- **Sign Asymmetries & Strongest Counterexamples**: `N96 · N` is one-sided (only negative shifts `s_β > 1` cross roots); `C128 · N` is sharply asymmetric across `±ΔM`, with `j1_p3` (`Δρ` reverses while `normG < 0`) and `j1_p4` (`late` `normG` reverses while `Δρ > 0`) providing the sharpest decoupling counterexamples.

---

## 5. B1 Analytic Weight Roots & Strict Separation of the Three Criteria (`0.5 ≤ s ≤ 1.5`)

Across all `288` primary `(start × window × tangent ∈ {t, u} × equation)` problems, closed-form analytic solutions verified by independent 2,001-point scans + `brentq` refinement and direct substitution yield **`284` `simple_interior`** roots and **`4` `absent`** cases (all four are `equal_G` on `j1_m4`, where `G₁ > G₀` throughout `[0.5, 1.5]`), with `0` `unresolved` and `0` `degenerate`. Max dimensionless substitution residual is **`2.30e-10`** (`≪ 10⁻⁸`), max analytic-vs-`brentq` diff is **`1.56e-11`**, and max `t`-vs-`u` root shift is `0.00259` (full table in [data/b1_weight_roots.csv](data/b1_weight_roots.csv), Figure 3):

![Stage 22 Part B1 Analytic Weight Roots Landscape](figures/fig3_s22_b1_weight_roots.png)

### 5.1 Late Window Weight-Root Table (`tangent = t`, `128k`)

| Start | `s_β` | `equal_rho` root `s` | `equal_G` root(s) `s` | `ρ₀ = 2%` band | `ρ₁ = 2%` band | `s_β` side (`ρ` / `G`) |
|---|---:|---:|---|---|---|---|
| `j1_m4` | `0.98874` | `1.05320` | none (`absent`) | `[1.01144, 1.09569]` | `[1.01216, 1.09646]` | `left_of_root` / `no_root_in_0p5_1p5` |
| `j1_m3` | `0.99156` | `1.04905` | `1.04956`, `1.05663` | `[1.00604, 1.08984]` | `[1.00967, 1.09376]` | `left_of_root` / `left_of_r1` |
| `j1_m2` | `0.99437` | `1.04321` | `1.04557`, `1.05496` | `[0.99728, 1.08035]` | `[1.00733, 1.09123]` | `left_of_root` / `left_of_r1` |
| `j1_m1` | `0.99719` | `1.03578` | `1.03958`, `1.05288` | `[0.98750, 1.06975]` | `[1.00287, 1.08640]` | `left_of_root` / `left_of_r1` |
| `j1_z0` | `1.00000` | `1.02969` | `1.03071`, `1.07351` | `[0.98299, 1.06487]` | `[0.99564, 1.07856]` | `left_of_root` / `left_of_r1` |
| `j1_p1` | `1.00281` | `1.02581` | `1.02281`, `1.02480` | `[0.98392, 1.06588]` | `[0.98409, 1.06605]` | `left_of_root` / `left_of_r1` |
| `j1_p2` | `1.00563` | `1.01567` | `1.01871`, `1.05982` | `[0.98691, 1.06911]` | `[0.96493, 1.04529]` | `left_of_root` / `left_of_r1` |
| `j1_p3` | `1.00844` | `1.00018` | `1.01794`, `1.05247` | `[0.99017, 1.07265]` | `[0.93372, 1.01046]` | `right_of_root` / `left_of_r1` |
| `j1_p4` | `1.01126` | `0.97440` | `1.00783`, `1.07878` | `[0.99267, 1.07536]` | `[0.89402, 0.95390]` | `right_of_root` / `between_r1_r2` |
| `j3_m4` | `1.29033` | `1.15172` | `1.14423` | `[0.97720, 1.05856]` | `[1.25362, 1.35628]` | `right_of_root` / `right_of_root` |
| `j3_m3` | `1.21775` | `1.15255` | `1.14488` | `[0.97808, 1.05951]` | `[1.25429, 1.35702]` | `right_of_root` / `right_of_root` |
| `j3_m2` | `1.14517` | `1.15337` | `1.14556` | `[0.97895, 1.06045]` | `[1.25496, 1.35776]` | `left_of_root` / `left_of_root` |
| `j3_m1` | `1.07258` | `1.15420` | `1.14626` | `[0.97982, 1.06140]` | `[1.25564, 1.35851]` | `left_of_root` / `left_of_root` |
| `j3_z0` | `1.00000` | `1.15502` | `1.14699` | `[0.98068, 1.06233]` | `[1.25632, 1.35926]` | `left_of_root` / `left_of_root` |
| `j3_p1` | `0.92741` | `1.15585` | `1.14776` | `[0.98155, 1.06327]` | `[1.25700, 1.36002]` | `left_of_root` / `left_of_root` |
| `j3_p2` | `0.85483` | `1.15667` | `1.14857` | `[0.98241, 1.06420]` | `[1.25769, 1.36079]` | `left_of_root` / `left_of_root` |
| `j3_p3` | `0.78224` | `1.15750` | `1.14942` | `[0.98327, 1.06513]` | `[1.25838, 1.36156]` | `left_of_root` / `left_of_root` |
| `j3_p4` | `0.70965` | `1.15832` | `1.15031` | `[0.98412, 1.06606]` | `[1.25907, 1.36233]` | `left_of_root` / `left_of_root` |

### 5.2 Point `1740` Weight-Root Table (`tangent = t`, `128k`)

| Start | `s_β` | `equal_rho` root `s` | `equal_G` root(s) `s` | `ρ₀ = 2%` band | `ρ₁ = 2%` band | `s_β` side (`ρ` / `G`) |
|---|---:|---:|---|---|---|---|
| `j1_m4` | `0.98874` | `1.05303` | none (`absent`) | `[1.01123, 1.09547]` | `[1.01216, 1.09647]` | `left_of_root` / `no_root_in_0p5_1p5` |
| `j1_m3` | `0.99156` | `1.04874` | `1.04929`, `1.05504` | `[1.00583, 1.08962]` | `[1.00933, 1.09340]` | `left_of_root` / `left_of_r1` |
| `j1_m2` | `0.99437` | `1.04293` | `1.04561`, `1.05323` | `[0.99701, 1.08006]` | `[1.00707, 1.09095]` | `left_of_root` / `left_of_r1` |
| `j1_m1` | `0.99719` | `1.03546` | `1.04046`, `1.04893` | `[0.98703, 1.06925]` | `[1.00273, 1.08625]` | `left_of_root` / `left_of_r1` |
| `j1_z0` | `1.00000` | `1.02922` | `1.03076`, `1.05630` | `[0.98271, 1.06457]` | `[0.99503, 1.07791]` | `left_of_root` / `left_of_r1` |
| `j1_p1` | `1.00281` | `1.02322` | `1.02330`, `1.02723` | `[0.98363, 1.06557]` | `[0.98281, 1.06467]` | `left_of_root` / `left_of_r1` |
| `j1_p2` | `1.00563` | `1.01536` | `1.01795`, `1.06529` | `[0.98638, 1.06854]` | `[0.96484, 1.04521]` | `left_of_root` / `left_of_r1` |
| `j1_p3` | `1.00844` | `1.00406` | `1.02066`, `1.04572` | `[0.98992, 1.07238]` | `[0.94064, 1.01853]` | `right_of_root` / `left_of_r1` |
| `j1_p4` | `1.01126` | `0.98933` | `1.01306`, `1.06830` | `[0.99196, 1.07459]` | `[0.91411, 0.98659]` | `right_of_root` / `left_of_r1` |
| `j3_m4` | `1.29033` | `1.15479` | `1.18433` | `[0.97876, 1.06029]` | `[1.25785, 1.36219]` | `right_of_root` / `right_of_root` |
| `j3_m3` | `1.21775` | `1.15563` | `1.18507` | `[0.97964, 1.06124]` | `[1.25856, 1.36296]` | `right_of_root` / `right_of_root` |
| `j3_m2` | `1.14517` | `1.15647` | `1.18585` | `[0.98051, 1.06219]` | `[1.25926, 1.36373]` | `left_of_root` / `left_of_root` |
| `j3_m1` | `1.07258` | `1.15732` | `1.18668` | `[0.98138, 1.06313]` | `[1.25998, 1.36451]` | `left_of_root` / `left_of_root` |
| `j3_z0` | `1.00000` | `1.15816` | `1.18755` | `[0.98225, 1.06407]` | `[1.26069, 1.36529]` | `left_of_root` / `left_of_root` |
| `j3_p1` | `0.92741` | `1.15900` | `1.18849` | `[0.98311, 1.06501]` | `[1.26141, 1.36608]` | `left_of_root` / `left_of_root` |
| `j3_p2` | `0.85483` | `1.15984` | `1.18948` | `[0.98398, 1.06594]` | `[1.26213, 1.36687]` | `left_of_root` / `left_of_root` |
| `j3_p3` | `0.78224` | `1.16068` | `1.19053` | `[0.98483, 1.06687]` | `[1.26285, 1.36766]` | `left_of_root` / `left_of_root` |
| `j3_p4` | `0.70965` | `1.16152` | `1.19165` | `[0.98569, 1.06780]` | `[1.26358, 1.36845]` | `left_of_root` / `left_of_root` |

- **Proof of Three Distinct Criteria**:
  1. **Cancellation ranking (`equal_rho`) and gain ranking (`equal_G`) swap order across windows**: on `N96 · N`, `s(equal_G) ≈ 1.145 < s(equal_rho) ≈ 1.153` in `late`, whereas `s(equal_rho) ≈ 1.156 < s(equal_G) ≈ 1.186` at `1740`. On `C128 · N`, `equal_G` has two interior roots on `j1_m3..j1_p4` (`G₁ < G₀` only between them) and zero roots on `j1_m4`.
  2. **Reversal of both `Δρ` and `ΔG` requires neither arm to lie inside `2%`**: on `N96 · N`, `r00`'s `2%` band (`[0.978, 1.066]`) and `r32`'s `2%` band (`[1.254, 1.368]`) leave a wide `out → out` gap (`[1.066, 1.254]`) containing BOTH `equal_rho` and `equal_G`. Thus `j3_m3` (`s_β = 1.2178`) reverses both `Δρ` and `ΔG` while remaining `out → out`; only `j3_m4` (`s_β = 1.2903`) enters `r32`'s `2%` band (`out → in`).
  3. **Direct-column verification**: all four independently propagated `D` columns verify the reconstructed curves at $s = 1$ and $s = s_eta$ with `max col_rel = 4.91e-06` and `0` sign disagreements.

---

## 6. B2 Frozen Pre-Integration Forecast Evaluation (6 Held-Out Phases Strictly Separated from 3 Controls)

Scored strictly from frozen [data/b2_frozen_forecast.csv](data/b2_frozen_forecast.csv) (sealed in `934be30`, SHA-256 verified) against the independently propagated `F` column ([data/b2_forecast_eval.csv](data/b2_forecast_eval.csv), [data/b2_forecast_scores.csv](data/b2_forecast_scores.csv), Figure 4; **correlated points, no population probabilities claimed**):

![Stage 22 Part B2 Frozen Forecast Evaluation](figures/fig4_s22_b2_forecast_eval.png)

### 6.1 Primary Scorecard (Held-Out 6 vs Known Controls 3)

| Cohort | History | Window | Metric | Forecast Hits | Reversals | Unres./Cens. | Baseline Hits | MAE | Max Abs Err |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| Held-out (6) | `C128 · N` | `1740` | `drho` | **`4/6`** | `2/6` | `0/0` | `4/6` | `5.29e-03` | `1.58e-02` |
| Held-out (6) | `C128 · N` | `1740` | `normG` | **`3/6`** | `3/6` | `0/0` | `3/6` | `5.96e-01` | `1.39e+00` |
| Held-out (6) | `C128 · N` | `late` | `drho` | **`5/6`** | `1/6` | `0/0` | `5/6` | `5.26e-03` | `1.62e-02` |
| Held-out (6) | `C128 · N` | `late` | `normG` | **`3/6`** | `3/6` | `0/0` | `3/6` | `5.23e-01` | `1.32e+00` |
| Held-out (6) | `N96 · N` | `1740` | `drho` | **`6/6`** | `0/6` | `0/0` | `5/6` | `2.62e-04` | `7.28e-04` |
| Held-out (6) | `N96 · N` | `1740` | `normG` | **`6/6`** | `0/6` | `0/0` | `5/6` | `2.76e-03` | `7.11e-03` |
| Held-out (6) | `N96 · N` | `late` | `drho` | **`6/6`** | `0/6` | `0/0` | `5/6` | `2.71e-04` | `7.57e-04` |
| Held-out (6) | `N96 · N` | `late` | `normG` | **`6/6`** | `0/6` | `0/0` | `5/6` | `1.83e-03` | `3.99e-03` |
| Controls (3) | `C128 · N` | `1740` | `drho` | **`3/3`** | `0/3` | `0/0` | `3/3` | `7.02e-03` | `1.53e-02` |
| Controls (3) | `C128 · N` | `1740` | `normG` | **`2/3`** | `1/3` | `0/0` | `2/3` | `2.85e-01` | `6.05e-01` |
| Controls (3) | `C128 · N` | `late` | `drho` | **`3/3`** | `0/3` | `0/0` | `3/3` | `1.19e-02` | `2.97e-02` |
| Controls (3) | `C128 · N` | `late` | `normG` | **`3/3`** | `0/3` | `0/0` | `3/3` | `1.76e-01` | `3.88e-01` |
| Controls (3) | `N96 · N` | `1740` | `drho` | **`3/3`** | `0/3` | `0/0` | `2/3` | `3.31e-04` | `9.21e-04` |
| Controls (3) | `N96 · N` | `1740` | `normG` | **`3/3`** | `0/3` | `0/0` | `2/3` | `4.96e-03` | `1.03e-02` |
| Controls (3) | `N96 · N` | `late` | `drho` | **`3/3`** | `0/3` | `0/0` | `2/3` | `2.80e-04` | `7.75e-04` |
| Controls (3) | `N96 · N` | `late` | `normG` | **`3/3`** | `0/3` | `0/0` | `2/3` | `1.16e-03` | `3.48e-03` |

### 6.2 Held-Out New-Phase Details (`1740` & `late`)

| Held-out (`ΔM`) | Window | `s_β` | Pred `Δρ` (sgn) | Obs `Δρ(F)` (sgn) | `Δρ` Score | Pred `normG` (sgn) | Obs `normG(F)` (sgn) | `normG` Score |
|---|---|---:|---:|---:|---|---:|---:|---|
| `j1_m3` (`-0.0075°`) | `1740` | `0.9916` | `+0.00623` (`+`) | `+0.00173` (`+`) | hit | `+0.3911` (`+`) | `+0.3125` (`+`) | hit |
| `j1_m3` (`-0.0075°`) | `late` | `0.9916` | `+0.00639` (`+`) | `+0.00179` (`+`) | hit | `+0.3144` (`+`) | `+0.2736` (`+`) | hit |
| `j1_m2` (`-0.0050°`) | `1740` | `0.9944` | `+0.00623` (`+`) | `+0.00501` (`+`) | hit | `+0.4030` (`+`) | `+0.5827` (`+`) | hit |
| `j1_m2` (`-0.0050°`) | `late` | `0.9944` | `+0.00639` (`+`) | `+0.00501` (`+`) | hit | `+0.3271` (`+`) | `+0.5259` (`+`) | hit |
| `j1_m1` (`-0.0025°`) | `1740` | `0.9972` | `+0.00623` (`+`) | `+0.00789` (`+`) | hit | `+0.4170` (`+`) | `+0.7258` (`+`) | hit |
| `j1_m1` (`-0.0025°`) | `late` | `0.9972` | `+0.00639` (`+`) | `+0.00772` (`+`) | hit | `+0.3420` (`+`) | `+0.6149` (`+`) | hit |
| `j1_p1` (`+0.0025°`) | `1740` | `1.0028` | `+0.00623` (`+`) | `-0.00041` (`-`) | **reversal** | `+0.4533` (`+`) | `-0.1337` (`-`) | **reversal** |
| `j1_p1` (`+0.0025°`) | `late` | `1.0028` | `+0.00639` (`+`) | `+0.00009` (`+`) | hit | `+0.3808` (`+`) | `-0.1146` (`-`) | **reversal** |
| `j1_p2` (`+0.0050°`) | `1740` | `1.0056` | `+0.00623` (`+`) | `-0.00957` (`-`) | **reversal** | `+0.4776` (`+`) | `-0.9140` (`-`) | **reversal** |
| `j1_p2` (`+0.0050°`) | `late` | `1.0056` | `+0.00639` (`+`) | `-0.00977` (`-`) | **reversal** | `+0.4068` (`+`) | `-0.9151` (`-`) | **reversal** |
| `j1_p3` (`+0.0075°`) | `1740` | `1.0084` | `+0.00623` (`+`) | `+0.00430` (`+`) | hit | `+0.5080` (`+`) | `-0.5223` (`-`) | **reversal** |
| `j1_p3` (`+0.0075°`) | `late` | `1.0084` | `+0.00639` (`+`) | `+0.00818` (`+`) | hit | `+0.4393` (`+`) | `-0.3715` (`-`) | **reversal** |
| `j3_m3` (`-0.0075°`) | `1740` | `1.2177` | `-0.04995` (`-`) | `-0.05068` (`-`) | hit | `-0.2191` (`-`) | `-0.2262` (`-`) | hit |
| `j3_m3` (`-0.0075°`) | `late` | `1.2177` | `-0.05259` (`-`) | `-0.05335` (`-`) | hit | `-0.4723` (`-`) | `-0.4763` (`-`) | hit |
| `j3_m2` (`-0.0050°`) | `1740` | `1.1452` | `+0.01123` (`+`) | `+0.01074` (`+`) | hit | `+0.2864` (`+`) | `+0.2823` (`+`) | hit |
| `j3_m2` (`-0.0050°`) | `late` | `1.1452` | `+0.00853` (`+`) | `+0.00802` (`+`) | hit | `+0.0129` (`+`) | `+0.0101` (`+`) | hit |
| `j3_m1` (`-0.0025°`) | `1740` | `1.0726` | `+0.07641` (`+`) | `+0.07617` (`+`) | hit | `+0.7269` (`+`) | `+0.7253` (`+`) | hit |
| `j3_m1` (`-0.0025°`) | `late` | `1.0726` | `+0.07369` (`+`) | `+0.07343` (`+`) | hit | `+0.5617` (`+`) | `+0.5600` (`+`) | hit |
| `j3_p1` (`+0.0025°`) | `1740` | `0.9274` | `+0.12304` (`+`) | `+0.12306` (`+`) | hit | `+0.6864` (`+`) | `+0.6864` (`+`) | hit |
| `j3_p1` (`+0.0025°`) | `late` | `0.9274` | `+0.12195` (`+`) | `+0.12196` (`+`) | hit | `+0.5250` (`+`) | `+0.5242` (`+`) | hit |
| `j3_p2` (`+0.0050°`) | `1740` | `0.8548` | `+0.12174` (`+`) | `+0.12177` (`+`) | hit | `+0.5673` (`+`) | `+0.5683` (`+`) | hit |
| `j3_p2` (`+0.0050°`) | `late` | `0.8548` | `+0.12067` (`+`) | `+0.12070` (`+`) | hit | `+0.3653` (`+`) | `+0.3644` (`+`) | hit |
| `j3_p3` (`+0.0075°`) | `1740` | `0.7822` | `+0.11990` (`+`) | `+0.11995` (`+`) | hit | `+0.4909` (`+`) | `+0.4935` (`+`) | hit |
| `j3_p3` (`+0.0075°`) | `late` | `0.7822` | `+0.11886` (`+`) | `+0.11890` (`+`) | hit | `+0.2691` (`+`) | `+0.2685` (`+`) | hit |

- **Interpretation**:
  - **`N96 · N` (`24/24` held-out hits vs `20/24` baseline)**: captures both the `j3_m3` reversal and razor-thin `j3_m2` (`late` `normG` pred `+0.0129` vs obs `+0.0101`, just `0.00039` left of `equal_G`) with `10⁻⁴–10⁻³` MAE.
  - **`C128 · N` (ties baseline: `3/6` `normG` hits, `4/6`–`5/6` `Δρ` hits)**: all reversals occur on positive held-out shifts (`j1_p1..j1_p3`) with large quantitative errors (`normG` MAE `0.52–0.60`). Notably, at `j1_p3`, the zero-shift model misses the orbital drop that makes `Δρ(T) < 0`, yet the `+0.84%` weight shift pushes `Δρ(F)` back above zero — an accidental sign hit from canceling errors that highlights why quantitative errors must accompany sign scorecards.

---

## 7. Honest Grading of Private Preregistered Hypotheses

| Private Hypothesis (Separate from Common B2 Table) | Observed Key Evidence | Verdict |
|---|---|---|
| **P-B1a** (`N96` weight share `>90%`; `C128` weight effect small) | Confirmed on `N96` (`>99%` on negative shifts & all `normG`); on **`C128`, even tiny `±0.56%–1.13%` weight shifts cross sweeping roots and flip `2%` (`j1_m2`), `Δρ` (`j1_p3`), and `normG` (`j1_p4 late`)** | **Confirmed on `N96` / Partially Falsified on `C128`** |
| **P-B1b** (Strict separation of three criteria on `N96`; `j3_m3, j3_m4` cross both roots) | All `284` interior roots cleanly separated; `equal_G` vs `equal_rho` order swaps between `late` and `1740`; `j3_m3, j3_m4` lie right of both roots | **DECISIVELY CONFIRMED** |
| **P-B2a** (`N96` held-out hits `≥ 5/6` & beats baseline via `j3_m3`) | Perfect **`6/6` (`24/24`)** hits, `0` reversals, beating baseline (`20/24`) including high-risk `j3_m2` | **DECISIVELY CONFIRMED** |
| **P-B2b** (`C128` orbital dynamics break frozen weight forecast on positive held-out ticks) | `j1_p1..j1_p3` produce `3/6` reversals on `normG` (both windows) and `2/6` (`1740`) / `1/6` (`late`) reversals on `Δρ` | **DECISIVELY CONFIRMED** |

---

## 8. Interpretive Limits, Environment & Replay Entry

- **Limits**: All findings apply strictly to the given regularized L20 model, `V1` Phase 9, the 18 specified `1720` starts, scaling `(0.3, 0.3, 2π/√0.3, 2π/√0.3)`, and finite interval `1720–1740` (`~309.94` yr). They do **not** imply permanent stability, population probabilities, or unique physical causation.
- **Automated Audits**: Every table cell and prose check in both reports is programmatically formatted and verified to `last_digits ≤ 0.5` ([data/report_numeric_audit.csv](data/report_numeric_audit.csv)), with **`0` broken relative links** across all Stage 22 markdown files ([data/report_link_audit.csv](data/report_link_audit.csv)).
- **Environment**: `Python 3.12.16` | `NumPy 2.5.5` | `Pandas 3.1.2` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `mpmath 1.4.1` | `gcc 13.3.0` (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`).
- **Replay Entry** (from repository root): `bash round-05/stage-22/neon/replay.sh --verify` (checks all 4 seals & frozen forecast digests) or `--full` (full Part A & B reproduction).
