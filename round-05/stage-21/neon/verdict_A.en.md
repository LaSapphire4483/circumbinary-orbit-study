# Round 05 Stage 21 Part A Independent Audit Verdict & Stage 20 Corrections Report

> **Verdict Timestamp (Perth time)**: `2026-12-30T22:50:00+08:00`
> **Preceding Preregistration Seal**: [seal_A_prereg.txt](seal_A_prereg.txt) (commit `0d8dc70b497038d33bda6537a51547868f1374f1`, 100% untouched).
> **Transparent Versioning Record**: Sealed `src/run_s21_a.py` and `src/fix_s20_reports.py` remain untouched; A1 raw-array rescore and all 4 coupled 80-ODE A2 native replays completed directly under `run_s21_a.py`. Versioned wrappers `src/run_s21_a_v2.py` and `src/fix_s20_reports_v2.py` resolved three purely mechanical lookup details (Stage 20 CSV column names `t_min, G_min, k_br_L_global, k_br_R_global`, Codex native window bounds `[(230,290),(950,1010)]`, and `../../../stage-20/neon/` relative link depth from `corrections/`) with zero changes to any physics or decision criterion.

---

## 1. Executive Verdict Table (`archived_rescore` vs `native_replay` Strictly Separated)

| Audit Item | Evidence Layer | Independent Verification Finding | Formal Verdict |
|---|---|---|---|
| **A1-1: Simultaneous Sign Reversal Across Paths (`10/16` test)** | `archived_rescore` (Codex & Neon raw `.npz`) | At `128k` across the `16` `(center, window)` combinations (`1730, 1740, late, full`), BOTH Codex and Neon give **exactly `10/16`** simultaneous `E, P` sign reversals across `r = 0 ↔ 1`, leaving **`6/16` non-reversing counterexamples** (same signs `E > 0, P < 0` on both paths): `C128 · C/N` on `late, full` and `N96 · C/N` on `full`. Across the `80` nonzero segment boundaries (`1721..1740 × 4`), only **`30/80`** reverse both signs (`50/80` keep same sign); `edge_1720` (`4/84`) is exact zero. All `16/16` cells have `within_path_opposite = True` and `2×` dominance verdict **`mixed`**. | **CROSS-REVIEW CONFIRMED; universal-reversal claim withdrawn & narrowed** |
| **A1-2: `C128 · C` `1740, r = 1` Projected Cancellation (`94.45%` test)** | `archived_rescore` (Codex & Neon raw `.npz`) | Scalar projected cancellation `1 − |Δq_E + Δq_P|/(|Δq_E| + |Δq_P|)` at `C128 · C 1740 r = 1` is **`94.453%`** (Codex) / **`94.452%`** (Neon) — NOT `> 99.9%` (`C128 · N` at `1740 r = 1` is **`96.136%`**). Meanwhile channel vector-norm cancellation `C_vec_A, C_vec_B` is **`99.979%`** and response residual `ρ₁ = 0.01747` — three distinct metrics. At `128k`, `2/32` `primary4` entries and `12/160` nonzero boundary entries fall below `99.9%`. | **CROSS-REVIEW CONFIRMED; `> 99.9%` claim narrowed & metrics separated** |
| **A2: Stage 20 Native Two-Path Replay (`C128 · C`, `N96 · N` × `96k, 128k`)** | `native_replay` (unmodified `rk8_s20.c`) | All `4/4` coupled 80-ODE runs completed 20 segments with `0` guards and **`0` IEEE-754 `uint64` diff bits (`max_abs_diff = 0.0`)** on both `edges_80` and `dense_48` vs archived `stage-20/neon/data/twopath/twopath_*.npz`. | **PASSED BIT-FOR-BIT** |
| **A3-1: Five Stage 20 Numeric Errors & Amplitude Monotonicity** | `archived_rescore` | All confirmed: (1) `3` `N96 · C` `G_min` entries are `0.000261409... → 0.0002614` (not `0.0002607`); (2) `2` `C128 · C` `ρ` entries are `0.0160846 → 0.01608` (`1740 λ=0.5`) and `0.0177749 → 0.01777` (`late λ=1`); (3) on `N96` at `1740`, `a₁(λ)` increases monotonically (`37.956 → 39.414/39.416 → 64.650/64.651`) while only `b₁` dips at `λ = 0.5`. | **ALL CONFIRMED & CORRECTED (`472/472` audited values OK)** |
| **A3-2: Binary-Barycentre Distance Extrema Offsets & Orbital Phase** | `archived_rescore` (Codex `32k`/native + `stage-15` ephem) | Matches `posthoc_phase.csv` to `5.55e-17 AU` (`r`) and `≤ 3.55e-15` days. Confirms `N96 · N` (`128k` native) offsets: near trough **`+8.45` d** after apoapsis, intervening peak **`−3.27` d** before periapsis, global minimum **`−11.59` d** before next apoapsis (`293.60°` sweep). Across `[1729, 1731]` at `32,000`/seg, strict interior extrema give **`184/247`** valleys closer to apoapsis and **`247/248`** peaks closer to periapsis (consistent with cross-review's `184/246` & `245/246`, showing phase association without exact coincidence or sole causation). Retains `N96 · C` `96k` native 1-step (`~85` min) cross-implementation bracket offset (Codex `[94266, 94267]` vs Neon `[94267, 94268]`). | **CONFIRMED & PHASE WORDING NARROWED** |
| **A3-3: Stage 19 7-Version Dual SHA-256, Stage 20 Preflight JSON & `alpha` Bits** | `git show` + shared inputs | (1) All 7 commits' `run_s19_b.py` and `seal_B_prereg.txt` SHA-256s match `A_history.csv` `100%` and are split into two columns in [corrections/preflight_timeline_7versions_fixed.csv](corrections/preflight_timeline_7versions_fixed.csv); (2) [corrections/b_preflight_checks_fixed.json](corrections/b_preflight_checks_fixed.json) removes the ambiguous flag and separates `all_original_preflight_passed: false` (`3/4`) vs `all_amended_preflight_passed: true` (`4/4`); (3) On our VM (`Pandas 3.1.2`), default and round-trip parsing give `0` ULP diff (unlike legacy Pandas 2.x's ULP drift on centers `1, 2, 3`), and `stage-21/shared/starts.csv` `alpha_hex` matches exact round-trip bit-for-bit (used exclusively via `float.fromhex` in Stage 21). | **ALL CONFIRMED & REPAIRED** |

---

## 2. A1 Detailed Evidence: Sign Reversals & `< 99.9%` Counterexamples (`128k`, `archived_rescore`)

Full tables: [data/a1_twopath_rescore_all.csv](data/a1_twopath_rescore_all.csv), [data/a1_twopath_sign_reversal_summary.csv](data/a1_twopath_sign_reversal_summary.csv), [data/a1_cancellation_counterexamples_lt99p9.csv](data/a1_cancellation_counterexamples_lt99p9.csv). Codex and Neon raw-array rescores agree `100%` on every sign, reversal count, and `mixed` verdict (max diff vs archived tables: Codex `≤ 1.93e-10`, Neon `≤ 4.65e-11`):

| Center | Window | Net `Δq` | `r=0`: `Δq_E` / `Δq_P` | `r=1`: `Δq_E` / `Δq_P` | Both Flip Across Paths | `r=0` / `r=1` Proj Cancel | `r=1` Vec Cancel `A/B` | `ρ₁` | `2×` Verdict |
|---|---|---:|---:|---:|---|---:|---:|---:|---|
| `C128 · C` | `1730` | `+0.011040` | `+15.0105` / `−14.9995` | `−11.0454` / `+11.0564` | **Yes** | `99.963%` / `99.950%` | `99.974%` / `99.974%` | `0.01675` | `mixed` |
| `C128 · C` | `1740` | `+0.012449` | `+61.4886` / `−61.4762` | `−0.1060` / `+0.1184` | **Yes** | `99.990%` / **`94.452%`** | `99.979%` / `99.979%` | `0.01747` | `mixed` |
| `C128 · C` | `late` | `+0.012769` | `+38.5150` / `−38.5022` | `+42.1113` / `−42.0985` | **No (CE #1)** | `99.983%` / `99.985%` | `99.983%` / `99.983%` | `0.01777` | `mixed` |
| `C128 · C` | `full` | `+0.012530` | `+30.6604` / `−30.6479` | `+16.5127` / `−16.5001` | **No (CE #2)** | `99.980%` / `99.962%` | `99.976%` / `99.976%` | `0.01749` | `mixed` |
| `C128 · N` | `1730` | `+0.011046` | `+15.0097` / `−14.9986` | `−11.0525` / `+11.0636` | **Yes** | `99.963%` / `99.950%` | `99.974%` / `99.974%` | `0.01679` | `mixed` |
| `C128 · N` | `1740` | `+0.012456` | `+61.5088` / `−61.4963` | `−0.1550` / `+0.1674` | **Yes** | `99.990%` / **`96.136%`** | `99.979%` / `99.979%` | `0.01751` | `mixed` |
| `C128 · N` | `late` | `+0.012775` | `+38.5042` / `−38.4914` | `+42.0412` / `−42.0285` | **No (CE #3)** | `99.983%` / `99.985%` | `99.983%` / `99.983%` | `0.01782` | `mixed` |
| `C128 · N` | `full` | `+0.012535` | `+30.6538` / `−30.6413` | `+16.4744` / `−16.4618` | **No (CE #4)** | `99.980%` / `99.962%` | `99.976%` / `99.976%` | `0.01753` | `mixed` |
| `N96 · C` | `1730` | `+0.250944` | `+1176.0425` / `−1175.7916` | `−1059.6549` / `+1059.9058` | **Yes** | `99.989%` / `99.988%` | `99.992%` / `99.991%` | `0.12581` | `mixed` |
| `N96 · C` | `1740` | `+0.249395` | `+1009.0090` / `−1008.7596` | `−365.3819` / `+365.6313` | **Yes** | `99.988%` / `99.966%` | `99.998%` / `99.998%` | `0.13283` | `mixed` |
| `N96 · C` | `late` | `+0.247059` | `−143.8903` / `+144.1374` | `+3423.2719` / `−3423.0248` | **Yes** | `99.914%` / `99.996%` | `99.998%` / `99.997%` | `0.13093` | `mixed` |
| `N96 · C` | `full` | `+0.245398` | `+177.0395` / `−176.7941` | `+2846.7238` / `−2846.4784` | **No (CE #5)** | `99.931%` / `99.996%` | `99.997%` / `99.997%` | `0.12904` | `mixed` |
| `N96 · N` | `1730` | `+0.250964` | `+1175.9889` / `−1175.7379` | `−1059.7517` / `+1060.0026` | **Yes** | `99.989%` / `99.988%` | `99.992%` / `99.991%` | `0.12791` | `mixed` |
| `N96 · N` | `1740` | `+0.249419` | `+1008.8535` / `−1008.6041` | `−365.4658` / `+365.7152` | **Yes** | `99.988%` / `99.966%` | `99.998%` / `99.998%` | `0.13494` | `mixed` |
| `N96 · N` | `late` | `+0.247084` | `−144.3377` / `+144.5847` | `+3423.6904` / `−3423.4433` | **Yes** | `99.914%` / `99.996%` | `99.998%` / `99.997%` | `0.13304` | `mixed` |
| `N96 · N` | `full` | `+0.245424` | `+176.6897` / `−176.4443` | `+2846.9878` / `−2846.7424` | **No (CE #6)** | `99.931%` / `99.996%` | `99.997%` / `99.997%` | `0.13114` | `mixed` |

- **All `12/160` nonzero boundary counterexamples with `C_proj < 99.9%` at `128k` (identical set in Codex & Neon)**: `1740 r=1` (`C128 · C: 94.45%`, `C128 · N: 96.14%`), `1738 r=0` (`N96 · N: 99.55%`, `N96 · C: 99.56%`), `1733 r=0` (`C128 · N/C: 99.64%`), `1734 r=1` (`N96 · N/C: 99.75%`), `1729 r=1` (`C128 · N/C: 99.88%`), and `1729 r=0` (`N96 · N/C: 99.90%`).

---

## 3. A2 Native Replay & A4 Corrections Deliverables
- **A2 Native Replay** ([data/a2_native_twopath_replay.csv](data/a2_native_twopath_replay.csv)): `4/4` runs (`C128 · C` & `N96 · N` at `96k, 128k`) passed with `0` guards, `0` diff bits on `edges_80` and `dense_48`, `max_abs_diff = 0.0`.
- **A4 Stage 20 Corrections Package** ([corrections/](corrections/)):
  - Full corrected reports: [corrections/stage20.report.zh.md](corrections/stage20.report.zh.md), [corrections/stage20.report.en.md](corrections/stage20.report.en.md)
  - Errata & line diffs: [corrections/stage20_errata.zh.md](corrections/stage20_errata.zh.md), [corrections/stage20_errata.en.md](corrections/stage20_errata.en.md), [corrections/stage20_report_line_diffs.csv](corrections/stage20_report_line_diffs.csv)
  - Re-audit & link checks: [corrections/report_audit_s20_corrected.csv](corrections/report_audit_s20_corrected.csv) (**`472/472` OK**), [corrections/link_audit.csv](corrections/link_audit.csv) (**`81/81` OK, `0` broken**)
  - Rebuilt metadata: [corrections/preflight_timeline_7versions_fixed.csv](corrections/preflight_timeline_7versions_fixed.csv), [corrections/b_preflight_checks_fixed.json](corrections/b_preflight_checks_fixed.json)

Part A is now formally sealed in `seal_A_final.txt` prior to starting Part B preregistration.
