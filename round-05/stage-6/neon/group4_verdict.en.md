# Round 05 Stage 6 (Part 1) | Native IAS15 Independent Replication & Persistence Verdict for Group 4 (English, Neon)

- **Deliverable Role**: Mandatory first sealed deliverable per [TASK-05-06.en.md](../../../TASK-05-06.en.md) Section 1 (completed and locally sealed BEFORE starting Part 2 `11:2` causal research).
- **Pre-Experiment Seal (Commit 1)**: `3976c7c17b9f5705d67c476834105bd4dda679ea` ([seal_g4_prereg.txt](seal_g4_prereg.txt) verified 100% `OK`, strictly untouched post-run).
- **Synchronized Chinese Version**: [group4_verdict.zh.md](group4_verdict.zh.md)
- **Formal Verdict**: For Group 4 (outer companion `4.0 AU`, Phase 7, `IAS15 −10⁻¹⁰ AU`), independent native REBOUND/IAS15 replication yields **Partial Support — Late-Onset & Buffer-Sensitive Pre-Unlock Divergence (`PARTIAL_SUPPORT_LATE_ONSET_BUFFER_SENSITIVE`)**. Pre-unlock co-rotating divergence (`G ≥ 1%`) is **100% numerically real and independently confirmed by native `IAS15` to `10⁻⁷–10⁻⁴` percentage points**; however, claiming *persistent* pre-unlock divergence is strictly buffer-sensitive: `three_disjoint` and `five_consecutive` pass ONLY at `B = 0 yr` (ending `10.99 yr` before unlock) and immediately drop to `0` once any buffer `B ≥ 15.5 yr` is applied, alongside explicit dip counterexamples on both Group 4 (`1,345–1,356`) and `WHFast dt −10⁻¹⁰` (`1,356` dipping to `0.068%`).

---

## 1. Manifest Audit, State Reconstruction & Restarted vs Continuous Comparison

1. **Prior Manifests & Bitwise Cross-Stage Agreement**:
   - `stage-4/neon/seal_final.txt`, `stage-5/neon/seal_final.txt`, `stage-5/codex/MANIFEST.sha256`, and `stage-5/cross-review/MANIFEST.sha256` all verified `OK`.
   - All 24 common numeric fields across all 6 archived trajectories (`IAS15` and `WHFast dt` `ref, ±10⁻¹⁰ AU`) match bit-for-bit (`max abs diff = 0.0`) between Stage 4 and Stage 5. Stage 4 COM drift bounds are `4.92×10⁻⁹ AU` (position) and `4.69×10⁻¹³ AU/yr` (velocity).
2. **Independent Unlock Recovery (Frozen `compute_unlock_marker`)**:
   - Group 4 (`ias15_minus1e10`): ref `21,354.65 yr`, shadow `21,122.20 yr` → **`t_cut = 21,122.2019 yr`**;
   - Other pairs: `ias15_plus1e10` `21,184.1893 yr`, `whfast_dt_minus1e10` `21,091.2082 yr`, `whfast_dt_plus1e10` `21,091.2082 yr`.
3. **Restarted Copies (Mode A, No Step History) vs Continuous Main Integration (Mode B, Full Adaptive-Step History)**:
   - Continuous native `IAS15 (ε=10⁻⁹)` replays from `t = 0` (`cont_p7_ias15_ref`, `cont_p7_ias15_minus1e10`) matched Stage 4 archived positions to `0.0 AU` across all 1,501 segment edges.
   - Across all 8 critical windows (`1,344`, `1,355–1,361`), Mode A 1-segment restart residuals were only **`6.94×10⁻¹⁰`–`3.93×10⁻⁹ AU`**, and `|G_restarted − G_continuous|` had a maximum of **`8.52×10⁻¹¹` percentage points**! Discarding `IAS15` adaptive-step history on restart introduces negligible (`10⁻¹¹` pp) difference.
   - Across all 32 overlapping Stage 5 burst checkpoints, `max |G_s6 − G_s5| = 1.22×10⁻¹¹` pp with **32/32** identical `G ≥ 1%` classifications ([s6_p1_common_stage5_checkpoints.csv](data/s6_p1_common_stage5_checkpoints.csv)).

---

## 2. Critical 8-Window Native `IAS15` Adjudication (Numerical & Classification Scored Separately)

All 8 critical windows were measured natively in REBOUND 5.2.5 (`1` completed full-segment contraction, `3` half-kicks applied, `119` complete co-rotating revolutions per 20-yr window; full archive in [s6_p1_group4_critical_windows_adjudication.csv](data/s6_p1_group4_critical_windows_adjudication.csv), Fig. 1B):

| Seg | Window (yr) | Margin to Unlock (yr) | Native `IAS15` Restarted `G` (%) | Continuous `IAS15` `G` (%) | Tight `ε=10⁻¹¹, dt=0.001` `G` (%) | External `dense64k` / `DOP853` (%) | `|ΔG|` vs `dense64k` / `DOP853` (pp) | Num (`≤0.01 pp`) | Class (`G ≥ 1%`) | Inertial `‖Δē‖` / `Δr_inert` (AU) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`1,344`** | `20,827.76–20,847.76` | `274.44` | **`1.179659`** | `1.179659` | `1.179662` | `1.179650` / `1.179659` | `8.4e-6` / `2.8e-8` | **PASS** | **True** | `2.07e-3` / `5.55e-4` |
| **`1,355`** | `20,998.23–21,018.23` | `103.97` | **`0.540467`** | `0.540467` | `0.540469` | `0.540470` / `0.540467` | `3.2e-6` / `1.8e-8` | **PASS** | **False** | `7.95e-4` / `2.32e-4` |
| **`1,356`** | `21,013.72–21,033.72` | `88.48` | **`0.981611`** | `0.981611` | **`0.981616`** | `0.981618` / `0.981611` | `7.1e-6` / `1.7e-7` | **PASS** | **False (stable `<1%`)** | `1.97e-3` / `3.82e-4` |
| **`1,357`** | `21,029.22–21,049.22` | `72.98` | **`1.866656`** | `1.866656` | `1.866662` | `1.866680` / `1.866656` | `2.5e-5` / `1.8e-7` | **PASS** | **True** | `3.42e-3` / `5.66e-4` |
| **`1,358`** | `21,044.72–21,064.72` | `57.48` | **`3.656683`** | `3.656683` | `3.656693` | `3.656689` / `3.656683` | `5.8e-6` / `5.1e-8` | **PASS** | **True** | `6.70e-3` / `9.79e-4` |
| **`1,359`** | `21,060.21–21,080.21` | `41.99` | **`6.971275`** | `6.971275` | `6.971287` | `6.971319` / `6.971275` | `4.5e-5` / `2.8e-8` | **PASS** | **True** | `1.30e-2` / `1.75e-3` |
| **`1,360`** | `21,075.71–21,095.71` | `26.49` | **`12.943322`** | `12.943322` | `12.943341` | `12.943375` / `12.943322` | `5.3e-5` / `3.0e-8` | **PASS** | **True** | `2.45e-2` / `3.50e-3` |
| **`1,361`** | `21,091.21–21,111.21` | `10.99` | **`21.618060`** | `21.618060` | `21.618089` | `21.618210` / `21.618060` | `1.5e-4` / `1.1e-7` | **PASS** | **True** | `4.16e-2` / `6.74e-3` |

- **8/8 Numerical & Classification Pass**: Native `IAS15` matches independent `DOP853` to **`≤ 1.81×10⁻⁷` pp** and 6th-order split `dense64k` to **`≤ 1.50×10⁻⁴` pp** (`67×` tighter than the frozen `0.01` pp threshold). Borderline segment `1,356` shifts by only `5×10⁻⁶` pp (`0.981611% → 0.981616%`) at `ε=10⁻¹¹` and `dt=0.001 yr`, confirming a rock-solid `< 1%` classification.

---

## 3. Persistence Across Buffers, All Four Pairs, Counterexamples & Dense Static Control

Sweeping every segment from `seg 1,129` (`17,495.94 yr`, nearest to `17,500 yr`) to $t_{\mathrm{cut}} - 20\,\mathrm{yr}$ across all 4 migrating pairs (`932` native windows) plus `233` continuous dense static 4-body windows ([s6_p1_persistence_4pairs_and_static.csv](data/s6_p1_persistence_4pairs_and_static.csv), Fig. 1A, C; overlapping windows are correlated and NOT independent samples):

| Pair | Buffer `B` (yr) | Eligible Windows | `any_hit` | `three_disjoint` (`s, s+2, s+4`) | `five_consecutive` (`s..s+4`) | Longest Run | Max `G` (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`ias15_minus1e10` (Group 4)** | `0.0` | `233` | `6` | **`1`** (`1357, 1359, 1361`) | **`1`** (`1357–1361`) | `5` | `21.6181%` |
| **`ias15_minus1e10` (Group 4)** | `15.5` | `232` | `5` | **`0` (FAIL)** | **`0` (FAIL)** | `4` | `12.9433%` |
| **`ias15_minus1e10` (Group 4)** | `50.0` | `230` | `3` | **`0` (FAIL)** | **`0` (FAIL)** | `2` | `3.6567%` |
| **`ias15_minus1e10` (Group 4)** | `100.0` | `227` | `1` (`1344`) | **`0` (FAIL)** | **`0` (FAIL)** | `1` | `1.1797%` |
| **`whfast_dt_minus1e10` (Counterex.)** | `0.0` | `231` | `12` | **`1`** (`1355, 1357, 1359`) | **`0` (`1356` dip)** | `4` | `6.6015%` |
| **`whfast_dt_minus1e10` (Counterex.)** | `15.5 / 50 / 100` | `230 / 228 / 225` | `11 / 9 / 7` | **`0 / 0 / 0`** | **`0 / 0 / 0`** | `4 / 4 / 4` | `3.60 / 1.90 / 1.90%` |
| `ias15_plus1e10` | `0 / 15.5 / 50 / 100` | `237–231` | `48 / 47 / 45 / 42` | `22 / 21 / 19 / 16` | `22 / 21 / 19 / 16` | `25–19` | `16.61–10.21%` |
| `whfast_dt_plus1e10` | `0 / 15.5 / 50 / 100` | `231–225` | `127 / 127 / 127 / 126` | `40 / 40 / 40 / 40` | `35 / 35 / 35 / 35` | `7` | `4.95%` |
| **`static_ias15_minus1e10` (Static)** | `0 / 15.5 / 50 / 100` | `233–227` | **`0 / 0 / 0 / 0`** | **`0 / 0 / 0 / 0`** | **`0 / 0 / 0 / 0`** | `0` | **`0.000089%`** |

### Preserved Counterexamples & Execution Accounting
1. **Group 4 Buffer Sensitivity & Post-1344 Dip**: After touching `1.18%` at `1,344` (`20,828 yr`), Group 4 recedes below `1%` for **12 consecutive segments** (`1,345–1,356`, hitting `0.54%` at `1,355` and `0.98%` at `1,356`) before surging monotonically over the final 5 segments (`1,357–1,361`, ending just `10.99 yr` before unlock). Imposing even a single-segment (`15.5 yr`) buffer drops both `three_disjoint` and `five_consecutive` to `0`.
2. **`WHFast dt −10⁻¹⁰` Intervening Dip Counterexample**: Native `WHFast dt` confirms the dramatic dip at segment `1,356` (`0.0676%`, down `27×` from `1,355`'s `1.82%`, before rebounding to `1.64%` at `1,357`), yielding `five_consecutive = 0` even at `B = 0 yr`.
3. **Transparent Execution Note**: Monolithic `wave1` hit the VM's 600-s per-command timeout at 594 s; keeping Commit 1 files untouched (`seal_g4_prereg.txt`), [run_s6_p1_group4_chunked.py](src/run_s6_p1_group4_chunked.py) completed all four waves cleanly (`ias15_pairs` `435.6 s` + `whfast_pairs` `275.0 s` + `cont_g4_sens` `184.3 s` + `cont_static` `537.5 s` = `1,432.4 s` / `23.87 min` total, exceeding the initial `12 min` estimate solely because all 4 migrating pairs and all 233 continuous dense static windows were completed in full).

![Figure 1: Native IAS15 Group 4 adjudication, 8-window accuracy audit, and 4-pair buffer persistence matrix](figures/fig1_group4_native_ias15_adjudication.png)
