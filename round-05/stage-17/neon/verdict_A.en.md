# Round 05 Stage 17 · Part A Independent Verification Verdict (Neon)

[中文](verdict_A.zh.md) · [Part A Preregistration](preregistration_A.en.md) · [Stage 16 Addendum](corrections/stage16_addendum.en.md) · [Part A Summary JSON](data/a_verification_summary.json)

- **Sealing Timestamp (Perth)**: `2026-12-29 22:11 AWST` (UTC+8)
- **Preregistration Seal Baseline**: `7c70204` (`seal_A_prereg.txt`, including the blind pre-run 1-line cwd fix for `supplement/pairs.sha256`)
- **Transparent Execution Note (1 Column-Name Patch)**: During execution of `run_s17_a.py`, A1, A2, and all 32 independent Neon RK8+Kahan reruns in A3 completed cleanly on the first run; only `run_a4()` raised a `KeyError` on Stage 16 CSV column names (`steps_per_seg/clock/dur_lo_days` vs actual `n_steps_seg/obs/lower_days`). Those column names were fixed and `--reuse-a3` was added to reuse the exact 8 `a3_neon_rk8_pair_*.npz` files just produced in the same run (with bitwise initial-state assertions). **No preregistered target, tolerance, verdict threshold, or C integrator code was modified.** [`preregistration_A.zh.md`](preregistration_A.zh.md), [`preregistration_A.en.md`](preregistration_A.en.md), and [`src/rk8_s17a.c`](src/rk8_s17a.c) remain bitwise identical to `seal_A_prereg.txt`.

---

## 0. Executive Summary & Strict Evidence-Layer Separation

| Item | Evidence Layer | Verdict | Observed Values vs Known Targets | Archived Data |
|---|---|---|---|---|
| **A1** `~16×` state-distance ratio table, components, cadences & canonical angles | **L1 + L2** (archival rescoring + hash/start checks) | **Fully verified (all targets matched within tolerance)** | `96k`: `0.730 / 16.656 / 1.190 / 16.071`; `128k`: `0.719 / 16.421 / 1.173 / 15.846`; `1720–1740` median ratios `13.71–15.09×`; edge `1884` angles `+14.300° / −22.387°`; `N96` peak `0.0704°` | [`a1_window_table.csv`](data/a1_window_table.csv), [`a1_canonical_angles.csv`](data/a1_canonical_angles.csv) |
| **A2** Fixed seed & solver changing future step count + Codex P4 audit | **L1** (archival rescoring) | **Fully verified** | `Y C128` peak gap: Codex `27.594°`, Neon `2.460°`; Codex P4 rule: Codex `3/4` (preregistered pass), Neon `2/4` (**retrospective application**) | [`a2_step_count_gaps.csv`](data/a2_step_count_gaps.csv), [`a2_p4_audit.csv`](data/a2_p4_audit.csv) |
| **A3** Codex single-team P5 radial perturbation counterexample | **L1** (archival pair rescoring) & **L3** (independent Neon RK8 32-run rerun) **kept separate** | **L1 exact match; L3 strong cross-solver replication (< 5×10⁻⁶ rel. diff)** | Edge `1520` radial momentum `G`: L1 `Y 4151.82–4156.49` vs `D 10342.92–10342.94`; L3 Neon RK8 `Y 4151.84–4156.49` vs `D 10342.91–10342.92` (`D > Y` resolved, refutes P5); radial position `Y` midpoint ratio `0.1478 > 0.10` (unresolved) | [`a3_p5_summary_1520.csv`](data/a3_p5_summary_1520.csv), [`a3_p5_all_edges.csv`](data/a3_p5_all_edges.csv) |
| **A4** ~60-day return wording & Stage 16 `v₀` approximation | **L1 + L2** (archival CSV + source/JSON audit) | **Two prose/comment issues confirmed with zero numerical impact; bilingual addendum archived** | `32k` bracket `59.786–60.140 d` straddles `P₀=60.0167 d`; every-step `59.91877–60.00721 d` lies `13.66 min` below `P₀`; runtime `v₀ = 11.4714744191 AU/yr` differs from `2π/√0.3` by `0.0` (prose typo `11.471589/11.4716` only) | [`a4_audit.csv`](data/a4_audit.csv), [`stage16_addendum.en.md`](corrections/stage16_addendum.en.md) |

![Stage 17 Part A Independent Verification Audit](figures/fig1_s17_partA_audit.png)

---

## 1. A1 Detailed Verification: `~16×` Ratio Table, Components, Cadences & Angles (L1 + L2)

All 8 Stage 16 `Y` `.npz` archives were SHA-256 hashed and verified bitwise at edge `1500` (`ec[0] == en[0]`) and at every segment right endpoint (`edge[1:] == dense[:, 255, :]`). Using `a₀ = 0.3 AU` and `v₀ = 2π / √0.3 = 11.471474419090953 AU/yr`:

### 1.1 Reconstructed Task Ratio Table (`256`/seg Right-Endpoint RMS Ratio, Left Boundary Omitted)

| Future Steps/Seg | Edge `1720` (Target) | Edge `1740` (Target) | Window `1700–1720` (Target) | Window `1720–1740` (Target) |
|---|---:|---:|---:|---:|
| `96,000` | **`0.729593`** (`0.730`) | **`16.656217`** (`16.656`) | **`1.190279`** (`1.190`) | **`16.071147`** (`16.071`) |
| `128,000` | **`0.718878`** (`0.719`) | **`16.421390`** (`16.421`) | **`1.173108`** (`1.173`) | **`15.845543`** (`15.846`) |

Every ratio agrees with its known target to `< 0.0005` (well within the `0.001` tolerance).

### 1.2 Individual `d`, Position/Momentum Components, Cadences & Medians (`128,000` grid; full `96k` + `128k` in [`a1_window_table.csv`](data/a1_window_table.csv))

| Region | Cadence | Stat | Points | `d(C128)` | `d_r(C128)` | `d_p(C128)` | `d(N96)` | `d_r(N96)` | `d_p(N96)` | `ratio d` | `ratio d_r` | `ratio d_p` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Edge `1720` | single edge | point | 1 | `2.545381e-6` | `1.521860e-6` | `2.040320e-6` | `3.540767e-6` | `2.611068e-6` | `2.391517e-6` | `0.7189` | `0.5829` | `0.8531` |
| Edge `1740` | single edge | point | 1 | `4.362987e-5` | `3.353722e-5` | `2.790735e-5` | `2.656893e-6` | `2.043865e-6` | `1.697556e-6` | `16.4214` | `16.4087` | `16.4397` |
| `1700–1720` | edges (right 20) | RMS | 20 | `1.465966e-6` | `1.027254e-6` | `1.045852e-6` | `1.639900e-6` | `1.105625e-6` | `1.211142e-6` | `0.8939` | `0.9291` | `0.8635` |
| `1700–1720` | edges (right 20) | **median** | 20 | `3.654572e-7` | `2.727817e-7` | `2.659137e-7` | `7.814498e-7` | `4.718154e-7` | `5.840219e-7` | **`0.4677`** | `0.5782` | `0.4553` |
| `1700–1720` | `64/seg` (right) | RMS / med | 1280 | `1.880e-6` / `3.744e-7` | `1.241e-6` / `2.674e-7` | `1.412e-6` / `2.626e-7` | `1.603e-6` / `6.088e-7` | `1.058e-6` / `4.006e-7` | `1.204e-6` / `4.548e-7` | `1.1727` / `0.6149` | `1.1731` / `0.6674` | `1.1724` / `0.5775` |
| `1700–1720` | `256/seg` (right) | RMS / med | 5120 | `1.882e-6` / `3.714e-7` | `1.241e-6` / `2.653e-7` | `1.414e-6` / `2.628e-7` | `1.604e-6` / `6.061e-7` | `1.058e-6` / `3.987e-7` | `1.205e-6` / `4.531e-7` | `1.1731` / `0.6127` | `1.1726` / `0.6655` | `1.1735` / `0.5801` |
| `1720–1740` | edges (right 20) | RMS / med | 20 | `3.755e-5` / `2.539e-5` | `2.483e-5` / `1.742e-5` | `2.817e-5` / `1.809e-5` | `2.218e-6` / `1.706e-6` | `1.530e-6` / `1.248e-6` | `1.606e-6` / `1.156e-6` | `16.9283` / `14.8818` | `16.2318` / `13.9637` | `17.5363` / `15.6519` |
| `1720–1740` | edges (incl 21) | RMS / med | 21 | `3.665e-5` / `2.367e-5` | `2.424e-5` / `1.685e-5` | `2.750e-5` / `1.663e-5` | `2.299e-6` / `1.855e-6` | `1.598e-6` / `1.444e-6` | `1.652e-6` / `1.164e-6` | `15.9452` / `12.7641` | `15.1666` / `11.6723` | `16.6408` / `14.2808` |
| `1720–1740` | `64/seg` (right) | RMS / med | 1280 | `3.576e-5` / `2.297e-5` | `2.371e-5` / `1.594e-5` | `2.678e-5` / `1.603e-5` | `2.254e-6` / `1.661e-6` | `1.495e-6` / `1.206e-6` | `1.687e-6` / `1.140e-6` | `15.8635` / `13.8287` | `15.8572` / `13.2177` | `15.8684` / `14.0602` |
| `1720–1740` | `256/seg` (right) | RMS / med | 5120 | `3.574e-5` / `2.285e-5` | `2.370e-5` / `1.587e-5` | `2.676e-5` / `1.595e-5` | `2.256e-6` / `1.667e-6` | `1.496e-6` / `1.202e-6` | `1.688e-6` / `1.137e-6` | **`15.8455`** / **`13.7103`** | `15.8443` / `13.2105` | `15.8465` / `14.0247` |

- **Key Diagnostic Insights**:
  1. On `128k`, `C128` grows `17.14×` (`2.545381e-6 → 4.362987e-5`) while `N96` shrinks `0.750×` (`3.540767e-6 → 2.656893e-6`); both numerator growth and denominator contraction contribute to the `~16.4×` ratio at edge `1740`.
  2. Within `1720–1740`, position (`d_r`) and momentum (`d_p`) ratios track the 4D norm identically (`15.8443` vs `15.8465`), and robust **medians** (`12.76–15.09×` across cadences) confirm this contrast is not a spike artifact. Conversely, in `1700–1720`, the median ratio is `< 1` (`0.468–0.615`) even though late-window growth pulls the RMS slightly above `1` (`1.173`).
- **Canonical Angles ([`a1_canonical_angles.csv`](data/a1_canonical_angles.csv))**:
  - `128k` `C128` at `1740`: `θ_C = -25.735527°`, `θ_N = -25.736000°`, gap **`0.000473°`** (exact match).
  - `128k` `C128` at `1884`: `θ_C = +14.299933°` (`+14.300°`), `θ_N = -22.386552°` (`-22.387°`), peak gap **`36.686485°`** (exact match).
  - `128k` `N96` full-window edge peak gap: **`0.070352°`** (`0.0704°`, at edge `1895`; `96k` is `0.125613°` at `1895`, exact match).

---

## 2. A2 Detailed Verification: Fixed Seed & Solver Changing Future Step Count + Codex P4 (L1)

Full data in [`a2_step_count_gaps.csv`](data/a2_step_count_gaps.csv) and [`a2_p4_audit.csv`](data/a2_p4_audit.csv):

| Arm | Seed | Codex `|128k−96k|` Edge Peak (Edge / First `>10°`) | Neon `|128k−96k|` Edge Peak (Edge / First `>10°`) | Codex P4 (Preregistered) | Neon P4 (**Retrospective**) |
|---|---|---:|---:|---|---|
| `Y` | `C96` | `31.854160°` (`@1881` / `1846`) | `26.236370°` (`@1880` / `1864`) | `True` | `True` |
| `Y` | **`C128`** | **`27.594235°`** (`@1895` / `1846`) | **`2.459938°`** (`@1852` / none) | `True` | `False` |
| `Y` | `N96` | `0.051164°` (`@1895` / none) | `0.004096°` (`@1895` / none) | `False` | `False` |
| `Y` | `N128` | `27.877485°` (`@1899` / `1871`) | `31.518124°` (`@1877` / `1866`) | `True` | `True` |
| `D` | max of 4 | `≤ 8.585e-5°` (none `>10°`) | `≤ 3.578e-6°` (none `>10°`) | — | — |
| **P4 Total** | **4 seeds** | — | — | **`3/4` (Pass)** | **`2/4` (Retrospective only)** |

All targets (`27.594°`, `2.460°`, `3/4`, `2/4`) match verbatim.

---

## 3. A3 Detailed Verification: Codex Single-Team P5 Counterexample (L1 Rescoring & L3 Independent RK8 Rerun Kept Separate)

All 8 files in `stage-16/codex/supplement/pairs.sha256` passed SHA-256 verification, and initial `1500` perturbations align with the planet-to-barycenter radial unit vector to `|cos θ − 1| < 10⁻¹⁵`. Prior to the L3 rerun, Neon's [`src/rk8_s17a.c`](src/rk8_s17a.c) reproduced all 4 Stage 16 Neon unperturbed `1500→1520` `Y/D × 96k/128k` controls **bit-for-bit (`0` ULP)**, and all 32 perturbed RK8 runs completed with `0` guards and `0` timeouts.

### Edge `1520` Summary Comparison ([`a3_p5_summary_1520.csv`](data/a3_p5_summary_1520.csv))

| Evidence Layer (Solver) | Axis | Arm | Edge `1520` Gain `G` Range (`96k/128k × 10⁻⁸/10⁻⁷`) | `max/min G` (`≤1.10`) | Midpoint Ratio Range (`≤0.10`) | P5 Resolution |
|---|---|---|---:|---:|---:|---|
| **L1 · Codex Archived Rescore** (`DOP853`) | Radial Mom | `Y` | `4151.819 – 4156.488` | `1.001124` (PASS) | `0.002375 – 0.023730` (PASS) | **Resolved** |
| **L1 · Codex Archived Rescore** (`DOP853`) | Radial Mom | `D` | `10342.916 – 10342.937` | `1.000002` (PASS) | `0.000106 – 0.001135` (PASS) | **Resolved (`D > Y`, `2.49×`, refutes P5)** |
| **L1 · Codex Archived Rescore** (`DOP853`) | Radial Pos | `Y` | `27544.24 – 28874.74` | `1.048304` (PASS) | `0.015641 – 0.147784` (**FAIL**) | **Unresolved (`10⁻⁷` mid `0.148 > 0.10`)** |
| **L1 · Codex Archived Rescore** (`DOP853`) | Radial Pos | `D` | `110435.84 – 110436.05` | `1.000002` (PASS) | `0.001209 – 0.012092` (PASS) | Single-arm resolved (ranking unresolved) |
| **L3 · Neon Independent Rerun** (`RK8+Kahan`) | Radial Mom | `Y` | `4151.837 – 4156.487` | `1.001120` (PASS) | `0.002377 – 0.023730` (PASS) | **Resolved** |
| **L3 · Neon Independent Rerun** (`RK8+Kahan`) | Radial Mom | `D` | `10342.914 – 10342.920` | `1.000001` (PASS) | `0.000114 – 0.001136` (PASS) | **Resolved (`D > Y`, `2.49×`, refutes P5)** |
| **L3 · Neon Independent Rerun** (`RK8+Kahan`) | Radial Pos | `Y` | `27544.26 – 28874.74` | `1.048303` (PASS) | `0.015641 – 0.147784` (**FAIL**) | **Unresolved (`10⁻⁷` mid `0.148 > 0.10`)** |
| **L3 · Neon Independent Rerun** (`RK8+Kahan`) | Radial Pos | `D` | `110435.84 – 110436.02` | `1.000002` (PASS) | `0.001210 – 0.012093` (PASS) | Single-arm resolved (ranking unresolved) |

- **Evidence-Layer Conclusion**: L1 reproduces every archived P5 figure (`Y 4152–4156`, `D 10343`, radial position midpoint ratio `0.148`). L3 (Neon's independent RK8+Kahan rerun) agrees with Codex DOP853 to **6–7 significant figures** (`< 5×10⁻⁶` relative), independently confirming that both the radial-momentum counterexample (`D > Y` by `2.49×`) and the `ε = 10⁻⁷` radial-position midpoint nonlinearity (`0.1478`) are genuine dynamical responses of the `1500→1520` flow rather than DOP853 artifacts. This remains a finite-time local test and does not establish positive Lyapunov exponents or isolate `10∶2`.

---

## 4. A4 Detailed Verification: ~60-Day Return Wording & `v₀` Audit (L1 + L2)

Full audit in [`data/a4_audit.csv`](data/a4_audit.csv) and bilingual addendum [`corrections/stage16_addendum.en.md`](corrections/stage16_addendum.en.md):

1. **~60-Day Return**: `P₀ = √(0.3³) × 365.25 = 60.016699 d`. Codex `X 128k` velocity's longest inside bracket was `59.786108–60.139872 d` under coarse `32k` sampling (straddling `P₀`), narrowing under every-step replay to **`59.918769–60.007210 d`** — strictly **below `P₀` by `13.664 minutes`**. The loose parenthetical in Stage 16 [`verdict_A.zh.md`](../../stage-16/neon/verdict_A.zh.md#L46) line 46 is corrected in Erratum `A4-C1`.
2. **Velocity Scale `v₀ = 2π / √0.3`**: Exact formula value is **`11.471474419090953 AU/yr`**. Stage 16 [`src/run_s16_b.py`](../../stage-16/neon/src/run_s16_b.py#L76) L76 computed `math.sqrt(G_ASTRO / R_SCALE_AU)` dynamically, which is bitwise identical (`0.0` difference) to `2π / √0.3` and recorded verbatim in [`data/b_setup_checks.json`](../../stage-16/neon/data/b_setup_checks.json#L15). The `11.471589` / `11.4716` figures in prose and comments were manual rounding typos with **zero numerical impact**, corrected in Erratum `A4-C2` while preserving all Stage 16 seals unchanged.

---

## 5. Pre-Part B Sealing Status

All A1–A4 items are verified and archived with zero unresolved blockers. This verdict and all Part A data, figures, errata, and scripts will be sealed locally as `seal_A_final.txt` and committed before Part B is preregistered or started.
