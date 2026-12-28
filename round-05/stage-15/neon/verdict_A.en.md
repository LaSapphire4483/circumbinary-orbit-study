# Round 05 Stage 15 Part A — First Independent Verdict (Neon)

- **Stage & Pinned Archive**: Round 05 Stage 15 — Part A (independent verification of Stage 14 archive `f3e5d251cedc7440e646f3bd9bd6ea2f3d45e299`; task baseline `1b39e68`).
- **Part A Preregistration Seal**: `162e4e9aaa7f73ce29a33558c77ab2ac884ca58a` (`seal_A_prereg.txt` SHA-256: `69fabc480c6a6633d47f0fba1980b2123bed4a5b1a570c7c0466682e558b8d8b`).
- **Isolation & Read-Only Statement**: As of sealing this verdict (`seal_A_final.txt`), Neon has NOT opened or verified `round-05/stage-15/shared/` and has NOT written or run any Part B code. All original Stage 14 files and seals remain strictly read-only, and `U1–U3` remain isolated.

---

## 1. Archive Integrity & Evidence Tier

All manifest and block checks passed via [`run_s15_a.py`](src/run_s15_a.py) ([`a_archive_checks.json`](data/a_archive_checks.json)):
- `round-05/stage-14/codex/MANIFEST.sha256`, `round-05/stage-14/neon/seal_final.txt`, `round-05/stage-14/cross-review/MANIFEST.sha256`, `round-05/stage-12/shared/MANIFEST.sha256`, and all `200` `.cells`: **OK**.
- **Evidence tier**: All Part A results are explicitly classified as **independent raw archive rescoring (`archive_rescore`)**, strictly separated from Part B's high-cadence replays (`B1`) and extended continuations (`B2`).

---

## 2. A1 Verdict: Brief Returns at `1`, `32` (Even/Odd), and `64` Samples per Segment

Reading all `16` raw Stage 14 trajectories (official `anchors.bin` high words at boundaries, `ep_double` at interior points) and independently unwrapping canonical and physical-velocity (including exact applied momentum derivatives) outer angles at each cadence without mixing unwrapped series ([`a1_dense_cadence_audit.csv`](data/a1_dense_cadence_audit.csv), [`a_summary.json`](data/a_summary.json)):

1. **Exact agreement with cross-review tables**: Post-scoring cross-checks match `sampling.csv` **`64/64`** (max peak diff `7.03e-10°`) and `cadence-offset.csv` **`48/48`**. Maximum winding discrepancy between `64`-sample and `1`-sample unwrapping across all shared integer boundaries (`1300–1500`) is `1.32e-11°` (exact `0` turns).
2. **Return counts & event timings (identical across canonical/velocity channels, both teams, and both grids; all negative `-1`)**:
   - **`1`/segment (boundaries, cutoff `1500`)**: **0 returns** across all 16 paths (`F = 1384`, `X = 1423`, `Y/D` uncrossed).
   - **`32`/segment even (cutoff `1499.96875`)**: `F` first `1383.21875`, **`2` returns** (`1383.375`, `1383.4375`, max inside `0.0625` seg, last exit `1383.5`); `X` first `1422.625`, **`2` returns** (`1422.71875`, `1422.78125`, max inside `0.125` seg, last exit `1422.90625`).
   - **`32`/segment odd (cutoff `1499.984375`)**: Half-step phase shift alters counts — `F` drops to **`1` return** (first `1383.328125`, return `1383.359375`, last exit `1383.390625`); `X` drops to **`1` return** on `Codex 128k` (`1423.046875` only) and **`2` returns** on the other three (`1422.765625` and `1423.046875`, last exit `1423.078125`).
   - **`64`/segment (cutoff `1500.0`)**: `F` first `1383.21875`, **`6` returns** (`1383.234375, 1383.265625, 1383.296875, 1383.359375, 1383.4375, 1383.46875`, last exit `1383.484375`, each inside duration `<= 0.03125` seg); `X` first `1422.625`, **`8` returns**, with all four returning at **`1423.046875`** (`-179.51°` to `-178.87°`) and recrossing at **`1423.0625`** (`-202.96°` to `-202.90°`).
3. **One-sample offset near `1422.765625`** ([`a1_drop10_spot_check.csv`](data/a1_drop10_spot_check.csv)): At `1422.765625`, `Codex 128k X` reads **`-180.3685°`** (still outside), whereas `Codex 96k` (`-179.9693°`), `Neon 96k` (`-179.8423°`), and `Neon 128k` (`-179.7564°`) have stepped back inside `[-180°, 180°]`, shifting the 4th return on `Codex 128k` by one sample to `1422.78125` (and reducing its odd-32 count from `2` to `1`).
4. **Uncrossed `Y` and `D` boundary vs dense peaks**:
   - `Y (drop11)`: boundary peak **`77.0005°`** (`1343.0`), 64-pt canonical peak **`86.7647°`** (`1364.28125`; velocity `87.2354°`), zero crossings.
   - `D (both)`: boundary peak **`47.6690°`** (`1431.0`), 64-pt canonical peak **`53.2806°`** (`1412.375`; velocity `54.8512°`), zero crossings.

---

## 3. A2 & A3 Verdict: Six Numeric Errata, Three Clarifications & Read-Only Preservation

Recomputing `max |θ_phys − θ_can|` across all boundaries `1300–1500` directly from raw Stage 14 states ([`a2_errata_audit.csv`](data/a2_errata_audit.csv)) matches both Neon's archived `b_events.csv` and `report-check.csv` `from_raw` to **`2.56e-13°`** across all 8 Neon paths, confirming all **6 numeric errata** in Section 3.1 of Neon's Stage 14 reports (caused by manual transcription errors from `b_events.csv` into markdown; none alter the four-arm verdicts):
- `X (drop10)`: `96k` `3.643° → 3.673°` (edge `1423`); `128k` `3.671° → 4.217°` (edge `1445`)
- `Y (drop11)`: `96k` `1.199° → 3.167°` (edge `1474`); `128k` `1.199° → 3.193°` (edge `1474`)
- `D (both)`: `96k` `2.863° → 2.867°` (edge `1468`); `128k` `2.862° → 2.867°` (edge `1468`)

Three phrasing clarifications verified and applied:
1. `X` cross-grid (`128k` vs `96k`) gap at edge `1423` is **`0.0310°`** (`0.031044°`), whereas the maximum **`0.1283°`** through `1423` occurs at edge **`1409`**;
2. `Y` boundary margin is `102.99947°` (written **`~103°`**, separating boundary peak `77.00°` from 64-pt peak `86.76°`);
3. Explicitly restrict the threefold lower bound (`117 = 3 × 39`) to integer boundaries, preserve one-sided bounds, and label censored `D − Y` and `I` **unknown**.

Complete revised copies, errata tables, and verifiable unified diffs (with all relative links repaired and verified) are archived under [`corrections/`](corrections/):
- [`corrections/stage14.report.zh.md`](corrections/stage14.report.zh.md) · [`corrections/stage14.report.en.md`](corrections/stage14.report.en.md)
- [`corrections/errata_table.md`](corrections/errata_table.md) · [`corrections/errata_table.csv`](corrections/errata_table.csv)
- [`corrections/stage14.report.zh.diff`](corrections/stage14.report.zh.diff) · [`corrections/stage14.report.en.diff`](corrections/stage14.report.en.diff)

![Stage 15 Part A Returns and Errata](figures/fig1_s15_partA_returns_errata.png)
