# Round 05 Stage 10 Part 1 Strictly Blinded Independent Verdict (Neon): Edge 1360 Half-Cosine Fade Counterexample

**Researcher**: Neon (Independent Principal Investigator)  
**Pre-Registered Blinded Commit**: `fdfda64` (`2026-12-27 13:03:35 AWST`, `seal_p1_prereg.txt` 4/4 OK)  
**Blinding Statement**: Prior to sealing this verdict locally, **zero files** under `round-05/stage-9/cross-review/` or `round-05/stage-9/codex/` were opened, read, or run; all numbers come solely from Neon's pinned Stage 7/8 inputs (`a254c6f`) and `canonical_s10.c`.

---

## 1. Blinded Executive Verdict (Bounded to Nominal Osculating Indicators & Tested Resolutions)

1. **Crossing at Edge `1416` Robustly Reproduced (Zero Returns, Zero Guards, Physical-Velocity Invariant)**:
   - Free integration of `no10_ramp1` from edge `1360` through `1500` crosses `-180°` at exact edge **`1416`** (`first_3consec = 1416`, `n_returns = 0`, `guard_hits = 0`) in `5/6` runs (`tol13_s1`, `tol13_s16k`, `rk8_64k_s1`, `rk8_64k_s16k`, `tol12_s1`).
   - **Reintegration path drift disclosed**: At looser adaptive tolerance (`tol12_s16k`), resetting adaptive step size 16,000 times/seg shifts first crossing 2 segments earlier to **`1414`** (`first_3consec = 1414`, `0` returns, `0` guards), whereas both `tol13_s16k` and fixed-step `rk8_64k_s16k` remain invariant on exact edge **`1416`**.
   - **Physical-velocity outer angle reconstruction**: `first_cross_edge_phys == first_cross_edge` and `first_3consec_edge_phys == first_3consec_edge` in **`12/12` runs** (`max |Δθ_phys − Δθ_can| = 1.49°–2.12°`).
   - Matched `base` crosses at `1385` (`tol13_s1`, `tol13_s16k`, `tol12_s16k`), `1384` (`tol12_s1`), and `1386` (`rk8_64k_s1`, `rk8_64k_s16k`), all with `0` returns and `0` guard hits.
2. **The `1360` Half-Cosine Fade Counterexample Holds Completely Even at `dt = 0.3538 days` (`sub = 16,000` pts/seg, ~900,000 samples)**:
   - Across all three same-integration dense runs of `no10_ramp1`, both **strictly preceding `[1360, seg_loss-1]`** and **including the crossing segment `[1360, seg_loss]`**:
     - **Pair `(10, 11)`** (active strictly over `[1360, 1361)`, `15.50 yr`, inactive `N/A` thereafter): peak $S_{10,11}^{\mathrm{ret}} = \mathbf{0.4971}$ (`seg 1360.006`), **`0.0 days > 1`**, **`0` joint occupancy samples** across all 3 settings.
     - **Pair `(11, 12)`** (active throughout, `867.82 yr` / `836.83 yr`): `tol13_s16k` peaks at **`0.7523`** (`strict_pre`) / **`0.7530`** (`incl_cross`, `seg 1415.253`); `rk8_64k_s16k` peaks at **`0.7514`** / **`0.7534`** (`seg 1415.038`); `tol12_s16k` peaks at **`0.8556`** / **`0.8622`** — **`0.0 days > 1`** and **`0` joint occupancy samples** in all three settings!
   - **Fixed-Trajectory Cadence & Offset Audit (Zero Reintegration)**: Subsampling strides `×1` (`0.354 d`) through `×64` (`22.64 d`) across multiple offsets shifts peak `S_11_12` smoothly between `0.702` and `0.753` with **`0.0 days > 1` and `0` joint occupancy at every stride and offset**.
   - **Independent `512 × 256` 2D Direct Projection Verification**: `L = 20` peak half-widths agree with 2D direct projection to **`≤ 1.84 × 10⁻¹³`** (`L = 6` error `2.9–3.5 × 10⁻⁵`).
   - **Final 4-Segment Slow Angles (`[1412, 1416]`, alias-free `max_step ≤ 0.195 rad`)**: `no10_ramp1` shows low-winding $\psi_{11}$ oscillation (`turns_11 = -0.014` at `tol13`, `+0.081` at `rk8_64k`; 0.5-yr smoothed `232.9°`) while $\psi_{10} \approx -372$ and $\psi_{12} \approx +372$ circulate rapidly — proving clean permanent outer lock loss via `11:2` engagement with **zero active $S > 1$ overlap and zero joint two-band occupancy**.
3. **Matched Baseline Contrast**: On `base`, `S_10_11` briefly exceeds `1` (`tol13`: `1.342` strict pre, longest `3.89 d`; `1.447` incl. crossing, `4.25 d`; `S_11_12` stays `0.978 < 1` strictly prior and reaches `1.064` only inside `[1384, 1385]`), yet **simultaneous two-band occupancy remains strictly `0` samples** across all `base` runs as well.

---

## 2. Summary Table (`data/p1_1360_events.csv`, `data/p1_1360_overlap_windows.csv`; see [Figure 1](figures/fig1_s10_p1_1360_counterexample.png))

| Arm & Config | First Crossing (Can / Phys) | First 3-Consec | Returns | Pair | Window | Active Dur (yr) | $S_{\max}$ (seg) | Dur / Longest $S>1$ (d) | Joint Occ |
|---|---|---:|---:|---|---|---:|---|---:|---:|
| `base tol13_s16k` | `1385 / 1385` | `1385` | `0` | `(10,11)` | `strict_pre / incl_cross` | `371.9 / 387.4` | `1.342 (1383.8) / 1.447 (1384.7)` | `116.0/3.89` ; `236.0/4.25` | `0 / 0` |
| `base tol13_s16k` | `1385 / 1385` | `1385` | `0` | `(11,12)` | `strict_pre / incl_cross` | `371.9 / 387.4` | `0.978 (1383.8) / 1.064 (1384.7)` | `0.0/0.0` ; `10.6/1.77` | `0 / 0` |
| `base rk8_64k_s16k` | `1386 / 1386` | `1386` | `0` | `(10,11)` | `strict_pre / incl_cross` | `387.4 / 402.9` | `1.435 (1384.8) / 1.435 (1384.8)` | `220.4/4.25` ; `318.4/4.25` | `0 / 0` |
| **`no10_ramp1 tol13_s16k`** | **`1416 / 1416`** | **`1416`** | **`0`** | `(10,11)` | `[1360,1361]` (N/A after) | `15.50` | **`0.497 (1360.01)`** | **`0.0 / 0.0`** | **`0`** |
| **`no10_ramp1 tol13_s16k`** | **`1416 / 1416`** | **`1416`** | **`0`** | `(11,12)` | `strict_pre / incl_cross` | `852.3 / 867.8` | **`0.752 (1414.9) / 0.753 (1415.3)`** | **`0.0 / 0.0`** | **`0 / 0`** |
| **`no10_ramp1 rk8_64k_s16k`** | **`1416 / 1416`** | **`1416`** | **`0`** | `(11,12)` | `strict_pre / incl_cross` | `852.3 / 867.8` | **`0.751 (1414.8) / 0.753 (1415.0)`** | **`0.0 / 0.0`** | **`0 / 0`** |
| `no10_ramp1 tol12_s16k` | `1414 / 1414` | `1414` | `0` | `(11,12)` | `strict_pre / incl_cross` | `821.3 / 836.8` | **`0.856 (1412.8) / 0.862 (1413.0)`** | **`0.0 / 0.0`** | **`0 / 0`** |

**Blinded Verdict**: Within these nominal osculating indicators and tested resolutions, **the `1360` half-cosine fade counterexample is fully reproduced and confirmed** — clean persistent outer lock loss occurs at edge `1416` with zero active $S > 1$ overlap (`S ≤ 0.753` at `tol13` & `rk8_64k`, `≤ 0.862` at `tol12`) and zero simultaneous two-band occupancy.
