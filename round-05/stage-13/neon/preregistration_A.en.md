# Round 05 Stage 13 · Part A Preregistration (Neon Independent)

**Baseline commit**: `ef3dc140885af6958d3c5e7ab34a2f6c678e9ea8` (Stage 12 archive `7c85388`; shared ephemeris `0001785`)  
**Isolation**: V1 phase 9 (`p09`) only; `U1–U3` strictly closed; **zero files inside `round-05/stage-13/shared/` are read before sealing Part A**; no earlier archive is modified.  
**Freeze rule**: This preregistration and `src/run_s13_a.py` are committed and sealed locally (`seal_A_prereg.txt`) before executing any Part A verification computation.

---

## 1. Prior Knowledge & Reading List

Before freezing this registration, Neon inspected only:
1. Stage 13 briefs: `TASK-05-13.md`, `TASK-05-13.en.md`.
2. Public Stage 12 archive and review files:
   - `round-05/stage-12/cross-review/review.zh.md`
   - `round-05/stage-12/codex/MANIFEST.sha256`, `events.csv`, `run.py` (plus array keys/shapes of `P_128000.npz` strictly to build the isolated replay harness)
   - `round-05/stage-12/neon/data/b_perturbation_ftle.csv`
3. **Unread / Excluded**: Zero files inside `round-05/stage-13/shared/`; zero new Stage 13 Codex artifacts.

---

## 2. Hypotheses, Falsifiers & Evidence Separation

We strictly separate (1) independent archive rescoring, (2) isolated replay of the original Codex program, and (3) independent algorithm comparison & threshold/perturbation audit.

### 2.1 A1 — Edge 1424 Verification
- **Protocol**:
  1. Verify `stage-12/codex/MANIFEST.sha256`, `stage-12/neon/seal_final.txt`, `stage-12/shared/MANIFEST.sha256`, and all 200 cached `.cells` blocks.
  2. Rescore all 8 Stage 12 Codex raw records (`P, K, W, control` × `96k, 128k`) alongside Neon's archived explicit RK8 runs (`96k, 128k`) using Neon's independent reader. Report edges `1422–1425`, first crossing edge, sign, all three alternative clocks (`med3`, `persist3`, physical-velocity reconstruction), every return/re-exit, and cutoff, explicitly distinguishing **exact hit (`1423`)** from **one-edge gap (`1424`)**.
  3. In an isolated scratch copy outside the repository (moving old `data/` aside and creating an empty `data/`), compile and replay Codex's original `run.py` for the `128k` double batch (`control, P, K`) from edge `1300` via `compile_all()` and `run((128000, 0, 200, time.monotonic() + 550.0, True))`. Compare all 201 edges and all 12,800 interior samples bit-for-bit against the archive; report the first mismatch (if any), hardware, compiler, and flags.
- **Predictions & falsifiers**:
  - Expected: independent rescoring confirms Codex `128k P` at `1423: −122.31° → 1424: −182.97°` (`T = 1424, −1`, all 4 clocks, 0 returns), Neon `128k` ordinary RK8 at `1423: −185.08°` (`T = 1423, −1`), and exact agreement with `events.csv` to `< 1e-6°`; any mismatch falsifies archive scoring consistency.
  - Expected: isolated replay matches archived `control_128000.npz`, `P_128000.npz`, `K_128000.npz` bitwise on this identical Ubuntu/gcc/Xeon host; any non-zero diff is logged at its first edge/sub-step and retained verbatim.

### 2.2 A2 — Precision Threshold & Neon Perturbation Audit
- **Protocol**:
  1. Compute full 4-component `(x, y, px, py)` edge-1301 differences for Codex `128k P vs K` (verifying `~1.126e-11 AU` position and `~5.210e-10 AU/yr` momentum) and 12 additional within-team and cross-team pairs alongside their exact event edges.
  2. Explicitly separate and judge three distinct propositions:
     - **M1** (*"1301 position gap $< 2\times10^{-11}\ \mathrm{AU}$ guarantees the exact same crossing edge `1423`"*): expected **falsified** by Codex `128k P vs K`.
     - **M2** (*"Absolute error against a certified true solution is known"*): **unsupported / missing certified reference** (no 200-segment binary128 reference; pair gaps are not absolute errors).
     - **M3** (*"Same-sign agreement within at most one edge (`1423–1424`) on V1 `p09`"*): supported within the tested `p09` runs, without extrapolation.
  3. Audit all 8 rows of `round-05/stage-12/neon/data/b_perturbation_ftle.csv` for sign, step count, background, **realized IEEE-754 starting displacement** `(x0 + dx0) - x0` (in AU and ULPs), exact departures from Stage 12 Part B preregistration (reclassifying all 8 as **exploratory**), and strict separation of the local `1345–1405` position-separation log-slope fit from any long-term chaos or single-resonance causal claim.

---

## 3. Tolerances, Guards, Budget & Stopping Rules

- **Tolerances**: Strict `0.0` (`np.array_equal`) for archive checksums and bitwise replay checks; `< 1e-6°` agreement for independent angle rescoring.
- **Guards & escapes**: Separate crossing, return, guard stop, and physical escape ($a_p \le 0$, $a_p > 5\ \mathrm{AU}$, or $e_p \ge 1$).
- **Budget & stopping**: One Codex `128k` double replay batch (`550 s` budget) plus offline rescoring and audit (`< 20 s`); no large new perturbation sweep. All adverse or non-exact results are preserved verbatim and sealed in `seal_A_final.txt` prior to opening Part B.
