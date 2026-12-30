# Round 05 Stage 19 Part A Verdict (Neon Independent Verification & Stage 18 Errata)

- **Seal Timestamp (Perth time)**: `2026-12-30T17:46:00+08:00`
- **Pinned References**: `TASK-05-19.en.md` (`2340379`), Stage 18 release `c3e0205af59709dd0021917cb48b2da8f6f186a7`, Neon original seal `ded786e42247c664877e8ead4b00a436070a200d`, shared inputs `03c5ec7dd45c99016064a73cfc2daa178d007b94`.
- **Preregistration Seal Integrity**: `seal_A_prereg.txt` (commit `d21924c`) remains 100% intact with zero modification to frozen `run_s19_a.py` or `fix_s18_reports.py`. One transparent post-preregistration wrapper (`src/fix_s18_reports_v2.py`) was added solely to check relative links *after* writing `stage18_report_line_diffs.csv` / `stage18_errata.{zh,en}.md` and to align the `256`/seg dense baseline angle peaks to Stage 17's historical reference zero point (correcting the unaligned `180°` wrap recorded in `run_s19_a.py`).

---

## 1. Part A Summary Verdict (Evidence Layers Separated)

| Prereg Item | Evidence Layer | Observed Result | Verdict |
|---|---|---|---|
| **T-A0** (Manifests & initial bytes) | `archived_rescore` | `replay-review.sh --verify` OK; `stage-18/15/12/shared` manifests, `stage-18/neon/seal_final.txt`, `stage-18/codex/{raw,MANIFEST}.sha256` all `OK`; all `20/20` `N96` trajectories match `states.bin` byte-for-byte with `0` guards | **PASSED** |
| **T-A1** (Neon 20-path `N96` native replay) | `native_replay` | Replayed all 4 baselines + 16 `direct` paths via unmodified `stage-18/neon/src/rk8_s18.c` (`44.8M` steps, `71.6 s` total wall): **`20/20` bitwise exact** (`edge_diff = 0`, `dense_diff = 0`, `guards = 0`) | **PASSED** |
| **T-A2** (Seg `1730` discrepancy reproduction) | `archived_rescore` | Independently recomputed from raw `.npz` states: `N96, C, 128k, 10⁻⁷, 1730` yields Codex `G = 0.000936`, `mid = 0.936545` vs Neon `G = 0.001990`, `mid = 0.554682` (**`2.126×` discrepancy fully reproduced**); across 64 `matched.csv` rows max `G/E` diff is `3.33e-16` (`mid` diff `≤ 2.14e-6` from `sum_first` vs `sub_first`), and `unresolved.csv` has **`0` flag mismatches** | **REPRODUCED & CONFIRMED** |
| **T-A3** (Midpoint arithmetic order) | `archived_rescore` | Max `|mid_sum_first − mid_sub_first|` across all audited epochs is **`2.14e-6`** (`N96_C 128k 10⁻⁸ 1730`); **`0`** gate flips | **PASSED (order-insensitive)** |
| **T-A4** (16 midpoints & Stage 18 errata) | `archived_rescore` | All 16 `C, 128k, 10⁻⁸` raw-state midpoints match sealed CSV within `2.17e-19`, **100% confirming the 8 replacements in `report_fixes.csv`**; generated complete corrected `corrections/stage18.report.{zh,en}.md` (23 line edits each, all 58 relative links verified OK); Stage 18 archive untouched | **PASSED & CORRECTED** |

---

## 2. Core Discrepancy at Seg `1730` & Legacy `[1729, 1731]` Trough Structure

### 2.1 Seg `1730` Independent Raw-State Comparison (`archived_rescore`)

Full `1728–1734, 1740, rms5120` results are in [data/a_n96_edges_and_rms.csv](data/a_n96_edges_and_rms.csv); joint 4-cell gates separated from `E ≤ 20%` are in [data/a_n96_4cell_gates.csv](data/a_n96_4cell_gates.csv).

| Solver | Center (Src) | Grid `n` | `eps` | `G(1730)` | `G_actual(1730)` | `E(1730)` | `mid_sum_first` | `mid_sub_first` | `|Δmid|` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Codex | `c2 (C)` | `96,000` | `1e-8` | `0.012228` | `0.04729` | `125.86%` | `0.076999` | `0.076999` | `2.64e-7` |
| Codex | `c2 (C)` | `96,000` | `1e-7` | `0.002745` | `0.04729` | `94.20%` | `0.337231` | `0.337231` | `0.00e+0` |
| Codex | `c2 (C)` | `128,000` | `1e-8` | `0.003960` | `0.04736` | `91.64%` | `0.600948` | `0.600949` | `1.00e-6` |
| **Codex** | **`c2 (C)`** | **`128,000`** | **`1e-7`** | **`0.000936`** | **`0.04736`** | **`98.04%`** | **`0.936545`** | **`0.936544`** | **`5.06e-7`** |
| Neon | `c2 (C)` | `96,000` | `1e-8` | `0.002320` | `0.04736` | `95.11%` | `0.134748` | `0.134749` | `3.60e-7` |
| Neon | `c2 (C)` | `96,000` | `1e-7` | `0.001717` | `0.04736` | `96.38%` | `0.745104` | `0.745104` | `2.09e-7` |
| Neon | `c2 (C)` | `128,000` | `1e-8` | `0.002160` | `0.04736` | `95.45%` | `0.173221` | `0.173223` | `2.14e-6` |
| **Neon** | **`c2 (C)`** | **`128,000`** | **`1e-7`** | **`0.001990`** | **`0.04736`** | **`95.81%`** | **`0.554682`** | **`0.554682`** | **`1.99e-7`** |
| Codex | `c3 (N)` | `128,000` | `1e-7` | `0.092207` | `0.04736` | `94.71%` | `0.010843` | `0.010843` | `4.29e-9` |
| Neon | `c3 (N)` | `128,000` | `1e-7` | `0.092983` | `0.04736` | `96.33%` | `0.014188` | `0.014188` | `7.99e-9` |

- **Separated Gates**: Under the joint 4-cell gates (`all_factor ≤ 1.10`, `mid_max ≤ 0.10`, `signal_min > 1e-12`), Codex has `9` unresolved `(center, edge)` cells (`c2: 1729–1732`, `c3: 1728–1732`) and Neon has `1` (`c2: 1730`, `all_factor = 1.351`, `mid_max = 0.7451`); both pass cleanly at `1740` and `rms5120`. Under closure `E ≤ 20%`, both fail across `1729–1732` because `G_actual(1730) ≈ 0.04736` sits midway between `c2`'s `~0.001–0.002` and `c3`'s `~0.093`.

### 2.2 Legacy `[1729, 1731]` Trough Audit (`64` & `256` pts/seg)

Full 32 rows in [data/a_n96_trough_1729_1731.csv](data/a_n96_trough_1729_1731.csv); all `32/32` are `interior_uncensored`:
- On `c2 (N96_C)`, both solvers hit an extraordinarily deep interior trough just `0.016–0.031` segments **before** seg `1730.0` at `128k` (`Codex 1e-8`: `0.000156 @ 1729.96875`, `Codex 1e-7`: `0.000227 @ 1729.984375`, `Neon 1e-8`: `0.000265 @ 1729.980469`, `Neon 1e-7`: `0.000329 @ 1729.980469`, with `mid ∈ [0.82, 11.92]`), while `Codex 96k 1e-8` shifts slightly past `1730.0` (`0.000165 @ 1730.105469`). Thus seg `1730.0` sits on the steep wall immediately adjacent to a sharp near-cancellation trough where tiny grid/offset shifts produce `> 2×` changes in `G` and strong midpoint curvature.
- On `c3 (N96_N)`, the trough occurs ~`0.72` segments earlier (`1729.21–1729.27`, `G_min ≈ 0.00020–0.00035`), while the actual handoff gap `Δ` hits its trough right in between (`0.00029 @ 1729.60547`).
- **Strict Interpretive Boundaries**: Solver differences at seg `1730` do **not** measure true-solution error; small `G` does **not** indicate resonance unlocking; discrete `64/256` minima are **not** continuous zeros. High-cadence (`1280/6400`/seg) variational verification is reserved for Part B.

---

## 3. Stage 18 Corrected Reports & Errata Deliverables

Archived cleanly under `round-05/stage-19/neon/corrections/` with Stage 18 originals 100% read-only:
- Complete corrected reports: [corrections/stage18.report.zh.md](corrections/stage18.report.zh.md) | [corrections/stage18.report.en.md](corrections/stage18.report.en.md) (58 relative links verified OK)
- Line-level diffs & bilingual errata: [corrections/stage18_report_line_diffs.csv](corrections/stage18_report_line_diffs.csv) | [corrections/stage18_errata.zh.md](corrections/stage18_errata.zh.md) | [corrections/stage18_errata.en.md](corrections/stage18_errata.en.md)
- Supporting audits: [data/a_16midpoints_audit.csv](data/a_16midpoints_audit.csv) (`8/8` exact match to `report_fixes.csv`), [data/a_base_dense_angles_aligned.csv](data/a_base_dense_angles_aligned.csv) (`59.379025°` canonical, `60.299674°` velocity, `0` crossings).

Part A is now sealed in `seal_A_final.txt` and ready for independent Part B preregistration.
