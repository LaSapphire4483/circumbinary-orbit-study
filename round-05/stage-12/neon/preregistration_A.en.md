# Round 5 Stage 12 · Part A Preregistration (Neon Independent)

**Baseline commit**: `ec7517bff7d96f6b2628f25f1acf2c00d76f6333` (Stage 11 fixed archive `09e1ff4`)  
**Scope**: V1 phase 9 (`p09`) only; `U1–U3` strictly closed; **the Part B shared ephemeris (`round-05/stage-12/shared/`) is strictly excluded from Part A**.  
**Freeze policy**: This preregistration and the Part A codebase (`src/canonical_s12_a.c`, `src/run_s12_a.py`) are committed and sealed locally (`seal_A_prereg.txt`) prior to running any Part A experiment.

---

## 1. Pre-Computation Reading List (Full Disclosure)

Prior to freezing this registration, Neon read only the following public materials:
1. Stage 12 briefs: `TASK-05-12.md`, `TASK-05-12.en.md`.
2. Explicitly referenced Stage 11 public files:
   - `round-05/stage-11/codex/inputs.sha256`
   - `round-05/stage-11/cross-review/sums.csv`
   - `round-05/stage-11/cross-review/identities.csv`
   - `round-05/stage-11/cross-review/postcheck.py`
   - `round-05/stage-11/cross-review/extra/events.csv`
   - `round-05/stage-11/cross-review/src/{flow.c,common.py,integrate.py,core.py}` (solely to reproduce Codex's exact build flags and Kahan specification during isolated scratch replay)
   - `round-05/stage-11/codex/records/shapes.md`
   - `round-05/stage-11/codex/part2/directions.csv`
3. Neon's own previously published Stage 11 archive:
   - `round-05/stage-11/neon/src/canonical_s11.c`, `src/run_s11_p1.py`, `data/p1_events.csv` (to separately document `m=0.25, w=0.50, tol145` crossing at `1431` and returning at `1477`).
4. **Unread / Excluded**: Zero files inside `round-05/stage-12/shared/` were read or used; `U1–U3` remain untouched.

---

## 2. Common Physical Conditions & Computing Environment

- **Initial state & physics**: Edge 1300 unmodified state of V1 `p09` (`states[70]` of the later archive), masses $(0.5, 0.5, 0.03, 0)$, segment length $H = T_{\mathrm{end}}/1500 = 15.496846586151104\ \mathrm{yr}$, binary contraction timescale $\tau_{ab} = \text{tau\_ab\_4b\_cal}$, removing only the $L=20$ canonical $10{:}2$ term (`dw10 = -1.0`) while retaining all other forces and split-step binary homothety contractions. Free propagation through edge 1500 (or last valid edge before any guard), with zero boundary resets.
- **Independent engine**: `src/canonical_s12_a.c` (13-stage 8th-order Cooper–Verner fixed-step RK8, independent of Codex's 12-stage DOP853), with exact integer local-step alignment of switch knots.
- **Arithmetic, compiler, libraries & CPU**:
  - Floating-point format: IEEE-754 `binary64` (`double`);
  - Compiler: `gcc (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0`;
  - Flags: `-O3 -march=native -fno-math-errno -ffp-contract=off -Wall -Wextra -shared -fPIC -lm` (explicit `-ffp-contract=off` prevents FMA contraction from eliding Kahan residual capture);
  - Libraries & CPU: Python `3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`, `Intel(R) Xeon(R) Platinum 8581C CPU @ 2.10GHz` (4 x86_64 cores).
- **Output grid**: All 201 global segment edges (`1300..1500`); for A1, also within-segment dense samples (`64/seg`, `12,800` total) and fine segment-1300 samples (`3,200` sub-steps, `3,201` points) for bitwise massive-body verification.
- **Event scoring**: Unwrap $2(\varpi_p - \lambda_{\mathrm{out}})$ across the full edge history and subtract its median over years 6000–12000. Record `raw` first crossing ($|{\Delta\theta}| > 180^\circ$ after year 6000), sign, centered 3-point median (`med3`, reserving 1 trailing edge), first of 3 consecutive crossings (`persist3`, reserving 2 trailing edges), physical-velocity reconstruction ($\mathbf{v}_{\mathrm{phys}} = \mathbf{p} + \partial H_{\mathrm{mod}}/\partial \mathbf{p}$), all returns, peak departure, cutoff, and separate guard stops from physical escapes ($a_p \le 0$, $a_p > 5\ \mathrm{AU}$, or $e_p \ge 1$).

---

## 3. A1 Preregistration: Verifying the Edge-1477 Positive Crossing & Final-Addition Sensitivity

Three layers of evidence are strictly separated and reported independently:

### 3.1 Layer 1 — Rescoring Archived States (`--mode a1_archive`)
- Copy all 8 archived `.npz` files (`reference/w10_{96000,128000}.npz` and `extra/{mass,tracer,both}_{96000,128000}.npz`) to scratch space and rescore using Neon's independent event reader (all 4 clocks, `1476–1478` offsets, returns, peak, cutoff), verifying bitwise equality of massive-body edges, dense samples, and fine samples for `(mass vs both)` and `(w10 vs tracer)`.
- Separately tabulate Neon Stage 11 `m=0.25, w=0.50, tol145` (crossing at `1431`, return at `1477`).
- **Prediction & falsifier**: Neon's independent reader is expected to confirm `128k mass` advancing from `+174.87°` (`1476`) to `+207.52°` (`1477`, first positive crossing, 0 returns), `both` and both `96k` runs censored, and bitwise massive-body identity. Any discrepancy $> 10^{-6}\ ^\circ$ against `sums.csv` or any non-zero massive-body difference falsifies archive consistency.

### 3.2 Layer 2 — Actual Scratch Replay of Codex Code (`--mode a1_replay`)
- Copy `round-05/stage-11/cross-review/{src,inputs,postcheck.py}` into an isolated scratch directory outside the repo, build `flow`, `mass`, and `both` cleanly with Codex's exact flags, and rerun `mass` and `both` at `96k` and `128k` (4 runs).
- Check both (i) bitwise equality of fresh replay vs Stage 11 archive and (ii) bitwise equality of every saved massive-body edge, dense sample, and fine sample between replayed `mass` and `both`. Record earliest planet & outer-angle divergence, `1476–1478` offsets, returns, and cutoff.
- **Prediction & falsifier**: If the host CPU/libm matches the original execution platform, exact replay reproduces `128k mass` crossing positively at `1477` and `both` / `96k` remaining censored with bitwise-identical massive-body trajectories; any platform-induced difference is preserved verbatim without tuning for `1477`.

### 3.3 Layer 3 — Independent Neon RK8 Paired Test (`--mode a1_neon`)
- In Neon's independent RK8 engine (`canonical_s12_a.c`), run all 4 per-segment Kahan final-update modes (`ordinary`, `mass`, `planet`, `both`) at `m=0.50, w=0.10` on both `96k` and `128k` (8 runs), verifying 100% bitwise massive-body identity across all edges, dense samples, and fine samples for `(ordinary vs planet)` and `(mass vs both)`.
- **Prediction & falsifier**: Because Stage 11 established that `m=0.50, w=0.10` sits on a separatrix knife-edge around edges `1395–1405`, changing only the planet's final addition on a bitwise-identical background is expected to inject $\sim 10^{-13}$–$10^{-11}\ \mathrm{AU}$ perturbations at edge 1301 that can amplify downstream. We impose **no target sign or edge (no tuning for 1477)** and preserve opposite signs, shifted edges, or censored outcomes alike. If all four matched-background pairs stay within $< 1^\circ$ through edge 1500 with identical event decisions, independent final-addition sensitivity is falsified on this solver.

---

## 4. A2 Preregistration: Verifying the ~248-Year Smooth-Curve Shape Effect

- **Matrix (`--mode a2_neon`)**: In Neon's independent RK8 engine at `m = 0.50`, run unmodified `base` plus `w ∈ {0.25, 0.50}` × `ε ∈ {-0.30, 0, +0.30}` (`qminus, qcos, qplus, hminus, hcos, hplus`) on both `rk8_96k` and `rk8_128k` (14 runs total, ordinary addition, integer step alignment).
- **Shape identity checks (`--mode check`)**: Before integration, verify for every `(w, ε)` that $F_\varepsilon(0)=0$, $F_\varepsilon(1)=1$, $F_\varepsilon(0.5)=0.5$ ($< 10^{-15}$), analytic endpoint slopes $= 0$, $\min F_\varepsilon' \ge 0$, unique max slope $\pi/2$ at $u=0.5$ (error $< 10^{-14}$; rate $\pi/(2wH)\ \mathrm{yr}^{-1}$), integral area $= 0.5$ ($< 10^{-10}$), and segment-1300 step-midpoint exposure $= 0.5\,H$ ($< 10^{-12}$ on both `96k` and `128k`).
- **Predictions & separated falsifiers**:
  1. **Absolute edges**: Compare against Codex readings `base=1384`, short `1380/1380/1383`, long `1390/1406/1390`.
  2. **Primary direction**: Both `hminus` and `hplus` strictly precede `hcos` (same sign and strictly $> 1$ edge on both `96k` and `128k`).
  3. **Primary magnitude (`16 ± 1 H`, ~`247.95 yr`)**: Both `T(hminus) - T(hcos)` and `T(hplus) - T(hcos)` fall in `[-17, -15]` segments on both grids. Deviation outside `16 ± 1 H` or sign flip falsifies quantitative/directional replication.
  4. **All six within-duration comparisons**: Report all 6 pairs from `directions.csv` (`hminus vs hcos: -1`, `hplus vs hcos: -1`, `hplus vs hminus: 0`, `qminus vs qcos: 0`, `qplus vs qcos: +1`, `qplus vs qminus: +1`) using the strict same-sign & $> 1$-edge criterion.

---

## 5. Numerical Tolerances, Budget & Stopping Rules

- **Tolerances & rationale**: Fixed steps `96k` ($\Delta t \approx 1.61\times10^{-4}\ \mathrm{yr}$, ~131 steps per binary orbit) and `128k` ($\Delta t \approx 1.21\times10^{-4}\ \mathrm{yr}$, ~175 steps per binary orbit) keep 8th-order RK8 local truncation below $10^{-15}$, isolating floating-point rounding and physical sensitivity. Bitwise massive-body identity requires strict `np.array_equal` (`0.0` max diff).
- **Budget & stopping rules**: 26 new integrations (4 Codex replays + 8 Neon A1 + 14 Neon A2; < 2 min wall time across 4 cores; hard 600 s timeout per batch). Any guard hit or physical escape is logged verbatim and truncates valid cutoff without skipping. Immediately upon finishing A1 and A2, seal the bilingual first verdict (`seal_A_final.txt`) locally before starting Part B.
