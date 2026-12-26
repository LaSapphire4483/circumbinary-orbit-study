# Round 05 Stage 7 (Part 1: 1A + 1B) | Pre-Registration for Late-Unlock Counterexample Replication and Direct WHFast Step-Count Fix (English Edition, Neon Independent)

- **Version**: `v1.0-r5s7-p1-1a1b-prereg`
- **Frozen Timestamp (Perth)**: `2026-12-26 20:48 AWST` (UTC+08:00)
- **Synchronized Chinese Edition**: [preregistration_p1_1a1b.zh.md](preregistration_p1_1a1b.zh.md)
- **Verified Baseline**: Shared baseline `f557c64` / `61dc540`; all Stage 6 manifests (`round-05/stage-6/neon/seal_final.txt` 51/51 OK, `round-05/stage-6/codex/MANIFEST.sha256` OK, `round-05/stage-6/cross-review/MANIFEST.sha256` OK) passed SHA-256 verification.
- **Scope Boundary**: Covers known-target replications **1A** and **1B** only. No other initial-phase experiments will run until 1A and 1B verdicts and evidence are locally sealed. Reserved unseen systems **`U1–U3` remain strictly untouched (NEVER RUN)**.

---

## 1. Frozen Environment, Code Versions, and Failure Handling

- **Environment**: Python `3.12.16`, `rebound 5.2.5`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `gcc 13.3.0` (Ubuntu 24.04).
- **Code & Compiler Flags**:
  - Primary 1A replication compiles the sealed unmodified Stage 6 [canonical_11to2_v2.c](../../stage-6/neon/src/canonical_11to2_v2.c) with frozen `gcc -O3 -march=native -shared -fPIC ... -lm` (with `-fno-math-errno -fno-trapping-math` logged separately as a compiler-flag sensitivity check);
  - Extended diagnostics (RKF7(8) accepted/rejected step counters, out-of-domain guard hit counters, 2-segment smooth ramp switch, and fixed-step identical massive-body driver) run via [canonical_s7.c](src/canonical_s7.c) sharing the exact `hansen_coeffs_v2.h` tables.
- **Resource & Failure Policy**: Part 1 wall-clock limit `10 min`, single commands `< 300 s`. Any failure to reproduce reference outcomes under identical inputs and code is preserved verbatim without parameter tuning.

---

## 2. Part 1A: Can the Very Late Unlock Be Reproduced?

### 2.1 Inputs and Independent Angle Reconstruction
- Load `states[1230, :4]` (order: S1, S2, Outer, Planet; AU, yr, M_sun) from Archive A ([coarse.npz](../../stage-6/codex/inputs/coarse.npz)) and control Archive B ([fine.npz](../../stage-6/codex/inputs/fine.npz)), retaining the exact prior history `states[:1230, :4]` of each trajectory.
- Independently compute $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ in [run_s7_p1a_late_unlock.py](src/run_s7_p1a_late_unlock.py) (unwrapped at segment boundaries, centered on the `6,000–12,000 yr` median; first `|Δθ| > 180°` after `t = 6,000 yr` = unlock). Published classifications are never treated as measurements.

### 2.2 Three-Tier Verification & Frozen Criteria
1. **Long-Range Paired Replay (`1A.1`: seg `1,230` at `t = 19,061.12 yr` → `1,500` at `23,245.27 yr`, `270` segments)**:
   - Run Neon v2 20D `run_migrating_4body_var` (immediate switch, `reset_segs=6`, `rtol ∈ {1e-12, 1e-13}`, `atol = rtol/100`), pairing unmodified `base` against canonical `[11:2](2)` removal (`off`).
   - Record unlock epoch, `max |Δθ|`, `e_end`, `e_max`, `a_max`, guard-branch hits, RKF7(8) step counts, first divergence times (`1e-6 / 1e-3 / 1e-2 AU`), and max massive-body binary phase separation `max |Δλ_b|`.
   - Report long-range arrival sensitivity separately from local instability (partial support explicitly permitted).
2. **Local Dense Restart (`1A.2`: saved exception [coarse_off_12.npz](../../stage-6/cross-review/replays/coarse_off_12.npz) `states[258]` = global seg `1,488`, `t = 23,059.31 yr`, `12` segments → `1,500`)**:
   - Both tolerances `rtol ∈ {1e-12, 1e-13}`, `1,600` samples per segment (`19,200` total samples).
   - Compare: (a) segment-boundary angles, (b) per-segment Hann-weighted co-rotating eccentricity vector $W_k = \langle e_p e^{i\Delta\theta/2}\rangle_{\mathrm{Hann}}$ smoothed angles, (c) canonical momentum $\mathbf{p}$ vs physical velocity $\dot{\mathbf{q}} = \mathbf{p} + \partial H_{11:2}/\partial\mathbf{p}$ angle differences, and (d) guard-domain compliance (`e < 0.44`, `0 < a < 5 AU`, zero guard hits).
   - **Frozen Local Replication Threshold**: Both tolerances agree on **same-side classification (unlock)** AND **first smoothed crossing within `±1 segment (15.50 yr)` of `23,129 yr`**.
3. **Switch & Driver Sensitivity (`1A.3`, NOT counted as independent physical samples)**:
   - Compare (i) 2-segment smooth ramp (`ramp_segs=2`) vs immediate switch (`ramp_segs=0`), and (ii) fixed-step identical massive-body driver (`fixed_driver=1`, zero binary phase drift between `base` and `off`) vs adaptive coupled driver on Archives A & B across both tolerances.

---

## 3. Part 1B: Direct Reading of WHFast's True Integer Step Count (`sim.steps_done`)

- **Historical Preservation**: Original Stage 5 `R1 FAIL` (`2.67×10⁻⁴`) and Stage 6 `R1_v2 FAIL` (`1.80×10⁻⁴`) are preserved unchanged; Stage 6 files are never modified.
- **Protocol ([run_s7_p1b_whfast_steps.py](src/run_s7_p1b_whfast_steps.py))**:
  - Run `REBOUND 5.2.5` 2-probe (`s6, s30`) Kepler control (`whfast`, `safe_mode=0`, `corrector=11`, `dt = 0.000125 yr`, `exact_finish_time=0`), reading **`sim.steps_done`** directly (never substituting `round(sim.t/dt)` into the true count column).
  - Run BOTH `float_precision='round_trip'` and default CSV float parsing; log exact IEEE-754 `.hex()` initial states.
  - Audit all `250` six-segment checkpoints (highlighting `390, 774, 780, 1,224, 1,230, 1,500`), storing `t_target`, `sim.t`, `n_est = round(sim.t/dt)`, `t_est = n_est*dt`, `steps_done`, `delta_N = n_est - steps_done`, `t_counted = steps_done*dt`, pre-reset exact `L6 / L30` (zero interpolation at `1,224`), and independent complex-step Kepler tangent errors at all four clocks.
  - Report exact count and segment list of 1-step undercounts (reference: 91 checkpoints; seg `1,224` true count `151,745,123`), plus independent `kepler_ias15_2probe` and `s6 vs s30` checks judged separately.
- **Frozen 1B Gates (judged independently)**:
  1. `WHFast` true-count clock `t_counted = sim.steps_done * dt` 6-point max abs error **`< 10⁻⁶`**;
  2. `kepler_ias15_2probe` `t_target` max abs error **`< 10⁻⁶`**;
  3. Zero-interpolation pre-reset `s6 vs s30` max rel diff across `780–1,224`, `1,230–1,500`, `0–1,500` **`< 10⁻⁴`**.
