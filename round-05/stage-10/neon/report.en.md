# Round 05 Stage 10 Final Report (Neon Independent Study): Edge-1360 Counterexample Replication and Edge-1300 Timing-vs-Duration Decomposition

[中文版](report.zh.md) · [README](README.md) · [Part 1 Preregistration](preregistration_p1_1360.en.md) · [Part 1 Blinded Verdict (Untouched)](verdict_p1_1360.en.md) · [Part 1 Post-Seal Diff](postseal_diff_p1_vs_s9.en.md) · [Part 2 Literature Review](literature_1300_timing.en.md) · [Part 2 Preregistration](preregistration_p2_1300.en.md)

## 1. Audit Metadata, Timeline, and Blinding Record

| Milestone | Local Commit SHA | Perth Timestamp (AWST +0800) | Manifest & SHA-256 | Notes |
|---|---|---|---|---|
| Pinned Inputs & Task | `a254c6f` / `0ef00ae` / `e7e0b75` | Prior archived commits | See Stage 9 & Task manifests | `V1` Phase 9 (`p09`) only; `U1–U3` strictly untouched |
| Commit 1: Part 1 Preregistration | `fdfda64` | `2026-12-27 13:03:35 AWST` | `seal_p1_prereg.txt` (`7eee55d0...`) | Blinded freeze of `canonical_s10.c` and `run_s10_p1_1360.py` |
| Commit 2: Part 1 Blinded Verdict | `c0af710` | `2026-12-27 13:13:05 AWST` | `seal_p1_final.txt` (`9200d618...`) | Sealed prior to reading any Stage 9 cross-review or Codex files |
| Commit 3: Unblinded Diff + Part 2 Prereg | `33e080f` | `2026-12-27 13:18:31 AWST` | `seal_p2_prereg.txt` (`83414cd1...`) | Archived post-seal diff vs `review.zh.md` & `bridges.csv`; froze Part 2 |
| Commit 4: Final Local Seal | See delivery summary & `git log` | `2026-12-27 13:45 AWST` | `seal_final.txt` | Bilingual reports, Part 2 raw data/figs 2–3, full manifest (**local only, not pushed**) |

- **Joined Trajectory Seam Check**: Stage 7 `pre1230_own_p09.npz` joined with Stage 8 `p2_p09_L20_w11_1000_tol13.npz` yields `seam_state_diff = 0.0`, `seam_time_diff = 0.0`. Segment duration $H = 15.496846586151104$ yr.
- **Physics & Knot Alignment**: AU, yr, $M_\odot$, $L = 20$, original binary contraction schedule, canonical intervention modifying **only `10:2`** (retaining `11:2` and `12:2`). Every within-segment switch knot aligns strictly to RK step boundaries with zero extra binary homothety contraction (unit-tested to `|d_bin(1301) - d_bin_base(1301)| <= 6.6e-15 AU`, and bit-for-bit `0.0` vs Stage 9 archived trajectories under identical 1-segment loop timing).
- **Code Transparency Note**: Sealed `run_s10_p2_1300.py` remains bit-for-bit untouched after Commit 3 (preserving `seal_p2_prereg.txt` verification). Minor wrapper scripts (`run_s10_p2_unit_check.py`, `analyze_s10_p2_1300.py`, `fix_p2_tables.py`) correct the Stage 9 archive filename lookup, the `extract_full_elements` key (`a_p`/`e_p`), and censored-bound formatting without altering the C physics engine or any of the 30 cached primary trajectories generated directly by `run_s10_p2_1300.py`.

---

## 2. Executive Summary

1. **Part 1 (Strictly Blinded Edge-1360 Fade Counterexample)**: Single-pass free integration at `16,000` samples/segment (`dt = 0.3538 days`) **fully confirms** the edge-`1360` half-cosine fade (`1360 → 1361`) counterexample. Both `tol13_s16k` and fixed-step `rk8_64k_s16k` cross `-180°` at exact edge `1416` (`first_3consec = 1416`, `0` returns, `0` guards, identical physical-velocity edge), while active pair `10–11` (active strictly over `[1360, 1361)`) peaks at $S_{10,11}^{\mathrm{ret}} = 0.4971$ and active pair `11–12` peaks at $S_{11,12}^{\mathrm{ret}} = 0.7530$ (`tol13`) / `0.7534` (`rk8_64k`) (`strict_pre 0.7523 / 0.7514`), with `0.0 days` above `1` and `0` simultaneous two-band occupancy samples. Post-seal comparison matches Stage 9 cross-review `bridges.csv` (`0.4974–0.4976` and `0.7532`) to `~2×10⁻⁴`; only loose adaptive dense `tol12_s16k` shifts `-2` segments to `1414` (`S_{11,12} = 0.8622`, still `< 1`, `0` joint occupancy) due to adaptive step-reset drift.
2. **Part 2 (Edge-1300 Midpoint $m$ vs Duration $w$ Decomposition)**: **The `+13`-segment (`+201.46 yr`) reversal at edge `1300` is NEITHER a pure monotone midpoint-shift effect NOR a universal smooth-fade delay law.** Instead, it emerges from an **acute fast-phase lottery in instantaneous velocity jumps coupled to chaotic amplification**:
   - **Stage 9 Endpoints Replicated 3/3**: `(0, 0) = 1377`, `(0.5, 1) = 1390`, paired `base = 1384–1387` (`0` guards, `0` returns, `30/30` exact canonical/physical-velocity edge match).
   - **Massive (`> 8×`) Opposite-Sign Cancellation Along the `m = 0.5` Path**: Instantaneous removal at `m = 0.5` (`step_m050`) remains **locked past cutoff `1500` across all 3 settings** (`outer_end = +11.8°` to `+25.5°`), yielding censored bounds:
     $$\Delta_{\mathrm{tot}} = +13\text{ segs (+201.46 yr)} = \underbrace{\Delta_{\mathrm{mid}} > +123\text{ segs (> +1,906.11 yr)}}_{\text{midpoint shift } 0 \to 0.5} + \underbrace{\Delta_{\mathrm{dur}} < -110\text{ segs (< -1,704.65 yr)}}_{\text{matched-midpoint duration } 0 \to 1\text{ (opposite sign!)}}$$
   - **Matched-Midpoint Duration Effect $\delta_{\mathrm{dur}}(m) = T(m, 0.5) - T(m, 0)$ Reverses Sign Across $m$**: Strongly **negative** at `m = 0.25` (`< -86` / `< -54` segs on high-res; `-17` on `tol12`) and `m = 0.50` (`< -93` / `< -94` segs on high-res; `< -65` on `tol12`, with `w = 0 → 0.5 → 1.0` monotonically shortening `>1500 → 1406–1407 → 1390`), yet flips to **strongly positive** at `m = 0.75` (**`> +109` segs / `> +1,689.16 yr` across all 3 settings**, since `step_m075 = 1391` while `ramp05_m075 > 1500`)!
   - **Pre-Registered Conditional Probes Isolate Fast-Phase Kick Sensitivity**: Shifting an instantaneous step around fixed `m = 0.500` by just **$\pm 17$ days** ($\delta m = \pm 0.003$ segs, ~`0.25` planet orbits; binary $a_b$ shifts by $< 10^{-6}$ AU) flips the outcome from **`> 1500`** (`m = 0.497, 0.500`) to **`1375`** (`m = 0.503`, 2 segments earlier than `step_m000`, exact `2/2` match on `tol13` & `rk8_64k`), then `1391` (`m = 0.506`) and `1401–1402` (`m = 0.494`). Conversely, smoothing out $\Delta\mathbf{v}$ at fixed `m = 0.50` over just `w = 0.02` segs (`113 days`, ~`1.6` planet orbits) immediately drops unlocking from `> 1500` to **`1389`** (`2/2` exact, 1 segment from `ramp10`'s `1390`), while `w = 0.10` (`566 days`) lands on a resolution-sensitive ridge (`tol13: > 1500` vs `rk8_64k: 1434`).
   - **Short-Range Switch-Window Structure (`[1299, 1303]`)**: Smooth ramps (`w = 0.5, 1.0`) eliminate $\Delta\mathbf{v}$ and collapse by edge `1303` onto a tight, smooth monotonic manifold in `m` (`e1303 = 0.1835–0.1844`, `dθ1303 = +58.2°..+66.4°`, with `ramp05_m050` and `ramp10_m050` matching to `0.01°` and `10⁻⁴` in `e`), yet even that `10⁻⁴` difference amplifies over ~`90` segments into `16–17` segments (and crossing vs locked across `m = 0.50 → 0.75`). Instantaneous steps (`w = 0`) scatter immediately by edge `1303` (`e1303 = 0.1819–0.1903`, `dθ1303 = +36.9°..+72.9°`) due to `O(10⁻³)` phase-dependent $\Delta\mathbf{v}(\psi_{10}(t_m))$ kicks.

---

## 3. Part 1 Recap & Post-Seal Comparison (Edge-1360 Counterexample)

![Figure 1: Edge-1360 counterexample single-pass verification, cadence/offset sweep, and final 4-segment slow angles](figures/fig1_s10_p1_1360_counterexample.png)

The untouched blinded verdict is archived in Commit 2 ([verdict_p1_1360.en.md](verdict_p1_1360.en.md)); key metrics vs Stage 9 cross-review are archived in [p1_postseal_diff_vs_s9_crossreview.csv](data/p1_postseal_diff_vs_s9_crossreview.csv):

| Metric (`1360 no10_ramp1`) | `tol13_s16k` (free) | `rk8_64k_s16k` (free) | `tol12_s16k` (free) | Stage 9 `bridges.csv` (per-seg reset) |
|---|---:|---:|---:|---:|
| First crossing edge (can / phys) | `1416 / 1416` | `1416 / 1416` | `1414 / 1414` (`-2` seg drift) | `1416` (`tol12/tol13` reset to `s1`) |
| First 3-consec / returns / guards | `1416 / 0 / 0` | `1416 / 0 / 0` | `1414 / 0 / 0` | continuous / `0` / `0` |
| Active `10–11` peak $S$ (`[1360,1361)` only) | `0.497108` | `0.497108` | `0.497108` | `0.497390` (`32k`) / `0.497633` (`64k`) |
| Active `11–12` peak $S$ (`strict_pre / incl_cross`) | `0.752334 / 0.752953` | `0.751353 / 0.753432` | `0.855582 / 0.862244` | `0.753184` (`tol13`) / `0.759178` (`tol12`) |
| Days $S > 1$ / joint occupancy samples | `0.0 d / 0` | `0.0 d / 0` | `0.0 d / 0` | `0.0 d / 0` |
| `512×256` 2D direct width error ($L=20$) | $\le 1.84 \times 10^{-13}$ | $\le 1.84 \times 10^{-13}$ | $\le 1.84 \times 10^{-13}$ | Newly added independent audit |

- **Fixed-Trajectory Cadence & Offset Sweep** (`stride ∈ {1, 4, 16, 32, 64}`, `dt = 0.354–22.641 d`, zero reintegration): `S_{11,12} ∈ [0.702, 0.753] < 1` and `0` joint occupancy across every stride and offset.
- **Paired `1360 base`**: crosses at `1385` (`tol13_s16k`) / `1386` (`rk8_64k_s16k`); even with `S_{10,11}` reaching `1.447` (`3.89–4.25 d` longest excursion above `1`), simultaneous two-band occupancy stays strictly `0`.

---

## 4. Part 2 Results: 10-Arm Matrix, Path Decomposition, and Follow-Up Probes

### 4.1 Primary 10-Arm Matrix (`1300 → 1500`, 3 Settings, Zero Guards & Zero Returns)

Full records in [p2_1300_events.csv](data/p2_1300_events.csv). All 30 runs have `guard_hits = 0`, `escaped = False`, `n_returns = 0`, `first_3consec_edge == first_cross_edge`, and `first_cross_edge_phys == first_cross_edge` (`max |Δθ_phys - Δθ_can| <= 2.13°`):

| Arm | $m$ | $w$ | `tol12` (`outer_end`) | `tol13` (`outer_end`) | `rk8_64k` (`outer_end`) | $\Delta$ vs own `base` (segs, high-res) | Resolution Assessment |
|---|---:|---:|---:|---:|---:|---:|---|
| `base` | — | — | `1387` (`-2958°`) | `1385` (`-2328°`) | `1384` (`-2949°`) | `0` | Consistent (`±1` seg high-res) |
| `step_m000` | `0.00` | `0.0` | **`1377`** (`-2093°`) | **`1377`** (`-1840°`) | **`1377`** (`-2241°`) | `-8` / `-7` | **3/3 exact match** (Stage 9 replicated) |
| `step_m025` | `0.25` | `0.0` | `1420` (`-1509°`) | **`>1500`** (`-38.9°`) | **`>1500`** (`-25.9°`) | `>+115` / `>+116` | **High-res agree locked**; `tol12` drifts |
| `step_m050` | `0.50` | `0.0` | **`>1500`** (`+11.8°`) | **`>1500`** (`+25.5°`) | **`>1500`** (`+22.4°`) | `>+115` / `>+116` | **3/3 agree locked `>1500`** |
| `step_m075` | `0.75` | `0.0` | **`1391`** (`-1877°`) | **`1391`** (`-1749°`) | **`1391`** (`-1527°`) | `+6` / `+7` | **3/3 exact match** |
| `step_m100` | `1.00` | `0.0` | **`1417`** (`-1026°`) | **`1417`** (`-1359°`) | **`1417`** (`-740°`) | `+32` / `+33` | **3/3 exact match** |
| `ramp05_m025` | `0.25` | `0.5` | `1403` (`-1194°`) | `1414` (`-799°`) | `1446` (`-942°`) | `+29` / `+62` | **Resolution-sensitive** (`43`-seg span) |
| `ramp05_m050` | `0.50` | `0.5` | `1435` (`-953°`) | **`1407`** (`-1777°`) | **`1406`** (`-1688°`) | `+22` / `+22` | **High-res agree (1 seg)**; `tol12` late |
| `ramp05_m075` | `0.75` | `0.5` | **`>1500`** (`+37.8°`) | **`>1500`** (`+22.1°`) | **`>1500`** (`+18.8°`) | `>+115` / `>+116` | **3/3 agree locked `>1500`** |
| `ramp10_m050` | `0.50` | `1.0` | **`1390`** (`-1062°`) | **`1390`** (`-1854°`) | **`1390`** (`-1719°`) | `+5` / `+6` | **3/3 exact match** (Stage 9 replicated) |

### 4.2 Censored Path Decomposition & Matched-Midpoint Sign Reversal

![Figure 2: Edge-1300 10-arm crossing matrix, opposite-sign decomposition, and conditional probes at m=0.50](figures/fig2_s10_p2_1300_decomposition.png)

Because `step_m025` (high-res), `step_m050` (all 3), and `ramp05_m075` (all 3) do not cross before cutoff `1500`, differences involving them are reported strictly as censored bounds ([p2_1300_decomposition.csv](data/p2_1300_decomposition.csv)):

| Component / Matched-Midpoint Contrast | `tol12` (segs / yr) | `tol13` (segs / yr) | `rk8_64k` (segs / yr) | Sign & Interpretation |
|---|---:|---:|---:|---|
| Total $\Delta_{\mathrm{tot}} = T(0.5,1)-T(0,0)$ | `+13` / `+201.46` | `+13` / `+201.46` | `+13` / `+201.46` | **Positive** (3/3 exact) |
| Midpoint $\Delta_{\mathrm{mid}} = T(0.5,0)-T(0,0)$ | **`>+123` / `>+1906.11`** | **`>+123` / `>+1906.11`** | **`>+123` / `>+1906.11`** | **Strongly positive lower bound** (3/3) |
| Duration $\Delta_{\mathrm{dur}} = T(0.5,1)-T(0.5,0)$ | **`<-110` / `<-1704.65`** | **`<-110` / `<-1704.65`** | **`<-110` / `<-1704.65`** | **Strongly negative upper bound** (`>8×` cancellation!) |
| Matched $m=0.25$: $\delta_{\mathrm{dur}}(0.25)$ | `-17` / `-263.45` | `<-86` / `<-1332.73` | `<-54` / `<-836.83` | **Negative** (ramp earlier; magnitude res-sensitive) |
| Matched $m=0.50$: $\delta_{\mathrm{dur}}(0.50)$ | `<-65` / `<-1007.30` | `<-93` / `<-1441.21` | `<-94` / `<-1456.70` | **Strongly negative** (3/3 same sign, 1-seg high-res match) |
| Fixed $m=0.50$: $T(0.5,1.0)-T(0.5,0.5)$ | `-45` / `-697.36` | `-17` / `-263.45` | `-16` / `-247.95` | **Negative** (longer ramp unlocks earlier at `m=0.50`) |
| Matched $m=0.75$: $\delta_{\mathrm{dur}}(0.75)$ | **`>+109` / `>+1689.16`** | **`>+109` / `>+1689.16`** | **`>+109` / `>+1689.16`** | **Strongly positive — SIGN FLIP!** (3/3) |

Under the pre-registered falsification criteria, both **H1 (pure midpoint dominance)** and **H2 (pure duration dominance)** are decisively falsified, confirming **H3 (non-separable phase- and path-dependent chaotic sensitivity)**.

### 4.3 Dense Switch-Window Diagnostics (`[1299, 1303]`) & Conditional Probes (12 Runs)

![Figure 3: Long-term outer angle, orbit-smoothed switch-window diagnostics, and instantaneous phase-kick structure](figures/fig3_s10_p2_switch_diagnostics.png)

1. **Instantaneous Step Jumps & Short-Range Manifold** ([p2_switch_jumps.csv](data/p2_switch_jumps.csv), [p2_switch_window_summary.csv](data/p2_switch_window_summary.csv)):
   - Across the 5 primary step switches, $|\Delta\mathbf{v}| \in [0.00858, 0.01200]$ AU/yr ($\Delta v/v \approx 8.4\text{--}9.2 \times 10^{-4}$), producing osculating kicks $\Delta a \in [-1.76, +7.73] \times 10^{-4}$ AU, $\Delta e \in [-1.00, +2.04] \times 10^{-3}$, $\Delta\theta_{\mathrm{out}} \in [-0.13^\circ, +0.49^\circ]$ (`rk8_64k` and `tol13` agree to 5–8 significant digits).
   - **Short-Range Separation at Edge `1303`**: Smooth ramps (`ramp05_m025/050/075` and `ramp10_m050`) collapse onto a tight, monotone curve in `m` (`e1303 = 0.18353 → 0.18404 → 0.18437`, `dθ1303 = +66.39° → +62.43° → +58.16°`, `ψ_11` turns `+15.35 → +15.31 → +15.29`), with `ramp05_m050` and `ramp10_m050` matching to `0.01°` and `1.0×10⁻⁴` in `e`. Instantaneous steps scatter widely by `1303` (`e1303 = 0.18193..0.19030`, `dθ1303 = +36.92°..+72.93°`).
   - **Counterexample Against Single-Phase Determinism**: `step_m025` (`ψ_10 = -9.7°`, `Δe = +2.04×10⁻³`, `Δa = +7.73×10⁻⁴`) and `step_m100` (`ψ_10 = -8.8°`, `Δe = +2.02×10⁻³`, `Δa = +7.71×10⁻⁴`) share nearly identical pre-switch resonant phase and kick vectors, yet `step_m025` stays locked `> 1500` whereas `step_m100` crosses at `1417`, confirming that epoch and full orbital state co-vary along the trajectory.
2. **Conditional 12-Run Probes at Fixed `m = 0.50`** ([p2_probe_events.csv](data/p2_probe_events.csv), [p2_probe_jumps.csv](data/p2_probe_jumps.csv), zero guards/returns):

| Probe Arm | Offset / Duration at `m = 0.50` | $\psi_{10}(t_m)$ | $|\Delta\mathbf{v}|$ (AU/yr) | $\Delta e$ ($\times 10^{-3}$) | `tol13` | `rk8_64k` | Diagnostic Finding |
|---|---|---:|---:|---:|---:|---:|---|
| `probe_step_m0494` | `-33.96 d` (`w=0`) | `+91.6°` | `0.01748` | `-0.16` | **`1402`** | **`1401`** | Fast phase alone unlocks trajectory (`1`-seg match) |
| `probe_step_m0497` | `-16.98 d` (`w=0`) | `-85.1°` | `0.01440` | `-1.31` | **`>1500`** | **`>1500`** | Inside local locked phase pocket |
| `step_m050` (primary) | `  0.00 d` (`w=0`) | `-165.1°` | `0.00858` | `-1.00` | **`>1500`** | **`>1500`** | Inside local locked phase pocket |
| `probe_step_m0503` | `+16.98 d` (`w=0`) | `+149.5°` | `0.00664` | `-0.87` | **`1375`** | **`1375`** | **+17 days shifts `>1500` to `1375` (2 segs earlier than `step_m000`!)** |
| `probe_step_m0506` | `+33.96 d` (`w=0`) | `+50.8°` | `0.01021` | `-0.37` | **`1391`** | **`1391`** | +17 more days jumps back to `1391` |
| `probe_ramp002_m050` | `m=0.50`, `w=0.02` (`113 d`) | Smooth | `0` | `0` | **`1389`** | **`1389`** | **Eliminating $\Delta\mathbf{v}$ over 1.6 orbits immediately drops `>1500` to `1389`** |
| `probe_ramp010_m050` | `m=0.50`, `w=0.10` (`566 d`) | Smooth | `0` | `0` | **`>1500`** | **`1434`** | **Resolution-sensitive chaotic ridge** |

---

## 5. Evidence Stratification: Replicated, Falsified, and Inconclusive

### 5.1 Replicated / Confirmed
1. **Edge-1360 Counterexample (Part 1)**: Free single-pass integration (`tol13_s16k`, `rk8_64k_s16k`) unlocks at `1416` with strictly $S < 1$ on all active pairs (`0.4971` and `0.7530–0.7534`), `0.0 d` above `1`, `0` joint occupancy, `<= 1.84e-13` 2D width verification error, and `< 1` across all fixed-trajectory strides/offsets.
2. **Edge-1300 Stage 9 Endpoints (Part 2)**: `(0,0) = 1377`, `(0.5,1) = 1390`, paired `base = 1384–1387` replicated `3/3` with zero guards, zero returns, and identical canonical/physical-velocity crossing edges.
3. **Opposite-Sign Cancellation & Matched-Midpoint Sign Flip**: `step_m050 > 1500` (`3/3`), `step_m075 = 1391` (`3/3`), `step_m100 = 1417` (`3/3`), `ramp05_m075 > 1500` (`3/3`) establish $\Delta_{\mathrm{mid}} > +123$ segs vs $\Delta_{\mathrm{dur}} < -110$ segs and the sign flip of $\delta_{\mathrm{dur}}(m)$ from strongly negative at `m = 0.25, 0.50` to strongly positive (`> +109` segs) at `m = 0.75`.
4. **Fast-Phase Sensitivity of Instantaneous Steps**: Micro-phase shifts of `±17–34 days` at fixed `m = 0.50` agree to `0–1` segments between `tol13` and `rk8_64k`, spanning `1375` to `> 1500`.

### 5.2 Unreplicated / Falsified
1. **Necessary nominal overlap $S > 1$ or joint occupancy prior to unlocking**: Falsified again at edge `1360` under single-pass dense free integration.
2. **H1 (Pure Midpoint Dominance)**: Falsified by `step_m050 > 1500`, strong non-monotonicity of `T(m, 0)`, and `|δ_dur(m)| > 50` segments at every tested midpoint.
3. **H2 (Universal Smooth-Fade Delay)**: Falsified by `m = 0.25` and `m = 0.50`, where smooth fades unlock substantially earlier than matched-midpoint steps (and `w = 0 → 0.5 → 1.0` monotonically shortens survival at `m = 0.50`).

### 5.3 Inconclusive / Resolution-Sensitive
1. **Resolution-Sensitive Arms**: `ramp05_m025` (`1403 / 1414 / 1446`, `32`-segment high-res spread; negative sign vs `step_m025 > 1500` is robust, exact edge is not) and `probe_ramp010_m050` (`tol13: >1500` vs `rk8_64k: 1434`). Looser `tol12` also diverges from converged high-res pairs on `step_m025` (`1420` vs `>1500`), `ramp05_m050` (`1435` vs `1406–1407`), and Part 1 `tol12_s16k` (`1414` vs `1416`).
2. **Scope Limitation**: All findings remain bounded to `V1` Phase 9 (`p09`) at edges `1300` and `1360`; because time and orbital state co-vary along a single chaotic orbit, a unique universal mechanism explaining why specific smooth or impulsive perturbations stay locked past `1500` cannot be claimed from a few start epochs alone.

---

## 6. Guards, Failures, and Audit Notes

- **Zero Numerical Guards & Zero Escapes**: Across all **76** orbital integrations in Stage 10 (`12` Part 1 + `30` Part 2 primary + `22` switch-window + `12` conditional probes), `guard_hits = 0`, `escaped = False`, zero `NaN`s.
- **Pre-Run Unit Test & Wrapper Transparency**:
  1. Initial pre-run unit testing caught two non-physics filename/timestamp details: Stage 9 archived files are named `p9_s1300_no10_{abrupt,ramp1}_tol13.npz`, and multi-segment continuous timestamps `t0 + (s+1)*seg_dt` differ from Stage 9's 1-segment loop `(t0 + s*seg_dt) + seg_dt` by 1 IEEE-754 ULP (`3.638e-12 yr`) on even segments (`0.0` bit-for-bit match confirmed under identical 1-segment looping, and identical 200-segment crossings `1377` & `1390`).
  2. A dict-key typo (`"e"` vs `"e_p"`) in `summarize_matrix` of `run_s10_p2_1300.py` was handled via `analyze_s10_p2_1300.py` and `fix_p2_tables.py` so that sealed `run_s10_p2_1300.py` and `seal_p2_prereg.txt` remain 100% unmodified and verifiable.
