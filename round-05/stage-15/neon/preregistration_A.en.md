# Round 05 Stage 15 Part A Preregistration (Neon Independent Verification & Errata)

- **Stage & Archive Pin**: Round 05 Stage 15 — Part A (independent verification of Stage 14 archive `f3e5d251cedc7440e646f3bd9bd6ea2f3d45e299`; current baseline `1b39e68`).
- **Scope & Isolation**: Strictly V1 Phase 9 (`p09`); **`U1–U3` remain isolated**. Do NOT open or run `round-05/stage-15/shared/` or start Part B until Part A is locally sealed with `seal_A_final.txt`. All original Stage 14 files and seals remain strictly read-only.

---

## 1. Registered Prior Knowledge (Before Independent Rescoring)

From [TASK-05-15.en.md](../../../TASK-05-15.en.md) and [Stage 14 Cross-Review](../../stage-14/cross-review/review.en.md):
1. **Brief returns**: All 16 Stage 14 paths have `0` returns at `1` sample/segment (boundaries), whereas at `32` samples/segment (even samples from the 64-point series) `F` and `X` show `2` returns each, and at `64` samples/segment `6` and `8` returns respectively; first exits occur at `1383.21875` (`F`) and `1422.625` (`X`), with `X` returning at `1423.046875` and recrossing at `1423.0625`; near `1422.765625`, Codex `128k` canonical reads `-180.369°` vs `-179.969°` to `-179.756°` for the other three; shifting `32` samples to odd indices changes return counts (`1` for `F`, `1–2` for `X`); `Y` and `D` remain uncrossed with 64-point peaks near `86.76°` and `53.28°`.
2. **Six numeric errata in Neon's Stage 14 Section 3.1** (`max |θ_phys − θ_can|` across all boundaries `1300–1500`):
   - `X (drop10)`: `96k` `3.643° → ~3.673°`, `128k` `3.671° → ~4.217°`
   - `Y (drop11)`: `96k` `1.199° → ~3.167°`, `128k` `1.199° → ~3.193°`
   - `D (both)`: `96k` `2.863° → ~2.867°`, `128k` `2.862° → ~2.867°`
3. **Three phrasing clarifications**: `X` cross-grid gap at `1423` is `~0.0310°` vs maximum `~0.1283°` at `1409` through `1423`; `Y` boundary margin is `~103°` (`102.99947°`, not `> 103°`); distinguish boundary vs dense peaks, restrict the threefold lower bound strictly to integer boundaries, keep one-sided bounds, and label unidentified interactions unknown.

---

## 2. Preregistered Hypotheses, Justified Tolerances & Pass Criteria

| Audit Item | Preregistered Hypothesis & Pass Criterion | Tolerance & Justification |
|---|---|---|
| **Archive & Ephemeris Integrity** | Stage 14 Codex/Neon/Cross-review, Stage 12 shared manifests, and all `200` `.cells` pass `sha256sum -c` | Exact `SHA-256` match (`0` tolerance). |
| **1/32(even)/32(odd)/64-Sample Independent Rescore (A1)** | Neon's independent reader loads all 16 raw `.npz` files (official `anchors.bin` high words at boundaries, `ep_double` at interior points) and computes both canonical and actual-velocity unwrapped outer angles without mixing cadences; verifies all entries, returns, recrossings, directions, durations, common cutoffs, zero winding discrepancy at shared integer boundaries, the `1422.765625` 1-sample offset, odd-32 counts, and Y/D peaks | Exact (`0`) tolerance on return counts, signs, and sample timestamps; `<= 1e-8°` vs `sampling.csv` angles (floating-point rounding); exact `0` winding difference at shared boundaries. |
| **Six Errata & Three Clarifications (A2–A3)** | Recompute `max |θ_phys − θ_can|` and its exact boundary index over `1300–1500` directly from raw Stage 14 states for all 8 Neon paths, cross-check `report-check.csv`, and emit complete revised `stage14.report.{zh,en}.md`, errata tables, and verifiable unified diffs with repaired relative links under `round-05/stage-15/neon/corrections/` | `<= 1e-9°` vs `report-check.csv` `from_raw`; exact integer boundary index match. |

---

## 3. Evidence Tiers, Budget & Stopping Rules

- **Evidence Tier**: All Part A checks are explicitly tagged `archive_rescore`, kept strictly separate from Part B's high-cadence replays (`B1`) and extended continuations (`B2`).
- **Budget & Stopping**: Expected runtime `< 40 s`; stop Part A once all checks, revised Stage 14 copies, diffs, and the Part A figure are complete, then seal `seal_A_final.txt` locally.
