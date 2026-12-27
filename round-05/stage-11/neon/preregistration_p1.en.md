# Round 5 Stage 11 Part 1 Preregistration: Replicating the 403-Year Smooth-Ramp Gap and Resolving Two Numerical Discrepancies

- **Timestamp (Perth)**: 2026-12-27 AWST (+0800) (frozen strictly prior to executing any Stage 11 Part 1 integration)
- **Researcher**: Neon (independent lead researcher)
- **Reading & Isolation Disclosure**:
  - Consulted: `TASK-05-11.md`, `TASK-05-11.en.md`, `round-05/stage-10/codex/inputs.sha256` (all three shared input SHA-256 digests verified bit-for-bit identical), and Neon's own Stage 10 archive (`round-05/stage-10/neon/`).
  - **Strictly Unread (Blinded until after Commit 2 first-verdict seal)**: `round-05/stage-10/codex/part2/smooth_pair.csv`, `round-05/stage-10/cross-review/disputed_paths.csv`, `round-05/stage-10/cross-review/review.{zh,en}.md`, and all other Stage 10 Codex and cross-review files.
  - Known targets disclosed in the task brief: Part 1A target is `(0.50, 0.25) = 1380`, `base = 1384`, `(0.50, 0.50) = 1406`, gap `26` segments (`~402.918 yr`); Part 1B targets are `(0.25, 0.50)` (Neon `1403/1414/1446` vs Codex `1424/1425`) and `(0.50, 0.10)` (Neon `rk8_64k = 1434`, `tol13 > 1500` vs Codex `64k–160k > 1500`).
- **Scope & Boundaries**: `V1` Phase 9 (`p09`) only; `U1–U3` strictly closed and untouched. All Stage 11 outputs stored under `round-05/stage-11/neon/`.

## 1. Shared Engine, Inputs, and Experimental Matrix

- **Engine & Shared-Code Disclosure**: `src/canonical_s11.c` reuses the exact physics kernel of Neon's Stage 10 `canonical_s10.c` (AU, yr, $M_\odot$, $L=20$ Chebyshev Hansen tables, binary homothety schedule, 13-stage Fehlberg RKF7(8) tableau, and exact step-boundary knot alignment), adding only `run_segments_s11` to log per-segment accepted steps, rejected steps, guard hits, and total binary homothety kicks (unit-tested to `0.0` bit-for-bit agreement against `canonical_s10.c`).
- **Shared Initial State**: Joined `pre1230_own_p09.npz` (`5b56a0a4...`) + `p2_p09_L20_w11_1000_tol13.npz` (`75311a67...`), restarting all arms at global edge `1300` (`states[70]`) and freely integrating `200` segments ($H = 15.496846586151104$ yr) through edge `1500` or the last valid edge preceding any guard. Only `10:2` is modified; `11:2`, `12:2`, and all other physics remain untouched.
- **Primary Matrix (`6 arms × 7 numerical settings = 42 free 200-segment runs`, `sub = 1`)**:
  - **Part 1A (3 arms)**: `base` (paired control), `ramp025_m050` `(m=0.50, w=0.25)` (`[1300.375, 1300.625]`), `ramp050_m050` `(m=0.50, w=0.50)` (`[1300.250, 1300.750]`).
  - **Part 1B (3 arms)**: `ramp050_m025` `(m=0.25, w=0.50)` (`[1300.000, 1300.500]`), `step_m025` `(m=0.25, w=0.00)` (matched step to judge ordering at `m=0.25` separately), `ramp010_m050` `(m=0.50, w=0.10)` (`[1300.450, 1300.550]`).
  - **7 Numerical Settings (same RK8/RKF7(8) kernel)**:
    - Fixed-step RK8 refinement ladder: `rk8_64k` (Stage 10 baseline), `rk8_96k`, `rk8_128k` (exact `2×` step doubling), `rk8_160k` (`2.5×`). Every switch knot (`0.25, 0.375, 0.45, 0.50, 0.55, 0.625, 0.75`) lands on exact integer step boundaries on all four grids.
    - Adaptive RKF7(8) tolerance ladder: `tol12` (`1e-12/1e-14`), `tol13` (`1e-13/1e-15`), `tol14` (`1e-14/1e-16`).
- **Observables**: Canonical & physical-velocity outer-angle first crossing $T$, direction, centered 3-point median first crossing (requiring 1 subsequent valid edge), first of 3 consecutive crossings (requiring 2 subsequent valid edges), all returns, peak absolute departure, final status, guards, physical escape, accepted/rejected step counts, homothety kick count, and edge-`1301` orbital elements & `10:2`/`11:2` inner angles; plus pairwise angular and state divergence against `rk8_160k` and `tol14` at `1301`, `1303`, and every edge, flagging first crossings of `1°`, `10°`, and `90°`.
- **Stage 10 Section 4.1 Audit**: Independently verify all 30 Stage 10 Part 2 (`1300`) and 12 Part 1 (`1360`) archived `.npz` trajectories for exact `max |Δθ_phys − Δθ_can|` (`4.065404°` and `2.119996°`) and check whether any event metric changes; append an erratum table while leaving Stage 10 reports untouched.

## 2. Pre-Registered Predictions, Tolerances, and Falsifiers

1. **Part 1A (Two Smooth Ramps at `m = 0.50`, 403-Year Gap)**:
   - **Prediction**: Across all high-precision settings (`tol13`, `tol14`, `rk8_64k`, `rk8_96k`, `rk8_128k`, `rk8_160k`), `ramp025_m050` precedes its paired `base`, `ramp050_m050` follows `base`, and `T(0.50, 0.50) − T(0.50, 0.25)` lies within `26 ± 1` segments (`~387–418 yr`), with absolute edges near `1380`, `1384–1385`, and `1406–1407`.
   - **Tolerance Justification**: Edge-level timing discretization is `1` segment (`15.50 yr`) and high-precision paired controls already span `±1` segment (`1384–1385`), making `26 ± 1` segments the tightest justified tolerance.
   - **Falsifiers**: Any high-precision ordering reversal falsifies directional replication; consistent ordering with gap outside `26 ± 1` segments separates confirmed ordering from magnitude spread; every `>= 1`-segment absolute-edge departure is reported verbatim.
2. **Part 1B (Two Numerical Discrepancies)**:
   - **Working Expectations (Open to Falsification)**:
     - `ramp050_m025 (0.25, 0.50)`: Given the 22-edge Stage 10 gap at `64k`, refinement (`rk8_64k → 128k → 160k` and `tol14`) will test whether trajectories converge toward a common crossing edge (e.g., `~1425`) or remain chaotically scattered. Ordering relative to `step_m025 (> 1500)` is expected to stay negative across high-precision settings.
     - `ramp010_m050 (0.50, 0.10)`: Refinement will test whether Neon's `rk8_64k` crossing (`1434`) disappears under step doubling (`128k/160k` matching `tol13`/`tol14` `> 1500`) or recurs. Majority vote is never used to declare ground truth.
   - **Convergence Criterion**: Internal convergence requires `rk8_128k`, `rk8_160k`, and `tol14` to agree within `<= 1` segment (or all remain censored with consistent peak departures). If `rk8_128k` and `rk8_160k` still disagree by `> 1` segment (or split crossing vs censored), invoke at most `4` budgeted deeper runs (`rk8_192k` and `tol145 = 3e-15/3e-17`); if still unresolved, declare open / resolution-sensitive.

## 3. Compute Budget and Stopping Rules

- **Primary Budget**: `42` free 200-segment runs across 4 cores in 4 resume-cached waves (`< 260 s` per wave; ~`12–14 min` total).
- **Conditional Refinement Budget**: At most `4` additional runs (`rk8_192k`, `tol145`) if Part 1B remains unconverged between `128k` and `160k`.
- **Stopping Rules**: Stop immediately if any unit test fails (non-zero diff vs `canonical_s10.c`, seam mismatch, or contraction mismatch), unexpected `NaN`/guard occurs before diagnosis, or the registered budget is exhausted.
