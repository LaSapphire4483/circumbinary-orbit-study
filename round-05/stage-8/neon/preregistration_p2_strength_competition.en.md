# Round 05 Stage 8 (Part 2: Strength Response & Neighbouring-Harmonic Competition) | Frozen Pre-Registration (English Edition, Neon Independent)

- **Version**: `v1.0-r5s8-p2-prereg`
- **Frozen Timestamp (Perth)**: `2026-12-26 23:14 AWST` (UTC+08:00)
- **Synchronized Chinese Edition**: [preregistration_p2_strength_competition.zh.md](preregistration_p2_strength_competition.zh.md)
- **Literature & Counterexamples**: [literature_strength_competition.en.md](literature_strength_competition.en.md)
- **Part 1 Validated Baseline**: Validated `L = 20` canonical engine [canonical_s8.c](src/canonical_s8.c) (locally sealed at commit `bc8dda9`). `V1` only; reserved **`U1–U3` strictly untouched**.

---

## 1. Core Hypotheses & Falsifiable Competing Predictions (Frozen Prior to Execution)

### 1.1 Strength Response (Varying Only $w_{11} \in [0, 1]$)
- **Hypothesis S1 (Monotone Threshold)**: Under validated `L = 20` across two tolerances (`1e-12, 1e-13`), as $w_{11}$ decreases from `1` to `0` in steps of `1/8`, unlock delay $\Delta t(w_{11})$ decreases monotonically with $w_{11}$ in at least 2/3 purposive phases (`p01, p06, p09`; Spearman $\rho(w_{11}, \Delta t) \le -0.6$ at both tolerances, consistent main transition bracket without `≥ 300 yr` inversions), localizing within $w_{11} \in [0, 0.5]$.
- **Competing Hypothesis S0 (Non-Monotone / Chaotic Scatter without Physical Critical Point)**: If $\Delta t(w_{11})$ displays reproducible plateaus, reversals ($\Delta t \le -300\text{ yr}$), or severe tolerance splits (`≥ 500 yr` divergence at the same weight), then no single physical critical threshold is claimed; the response is classified as chaotic/fractal boundary sensitivity.
- **Frozen Adaptive Refinement Rule**: Run all 9 weights $w_{11} \in \{0, 1/8, 2/8, 3/8, 4/8, 5/8, 6/8, 7/8, 1\}$ first; insert `1/16` midpoints ONLY in up to **2 intervals per phase** where both tolerances show a single-step jump `≥ 800 yr` or both cross the `+1,500 yr` strong-delay reference line.

### 1.2 Neighbouring-Harmonic Competition ($k = 10$ and $k = 12$ vs $k = 11$)
- **Hypothesis C1 (`11:2` Dominance + Weak/Additive Neighbours)**: Using exact $k$-specific coefficients, angles $\psi_k = k\lambda_p - 2\lambda_b - (k-2)\varpi_p$, and eccentricity powers $e^{k-2}$ (verified `< 10⁻¹²` against 2D direct projection for `k = 10, 11, 12`), removing `11:2` dominates over removing `k = 10` or `k = 12` alone, and factorial interactions in restricted time locked ($I_{\mathrm{RTL}}$) or half-strength cells remain compatible with additivity, window censoring, or numerical spread.
- **Competing Hypothesis C0 (Neighbour Substitution or Nonlinear Interaction)**: If removing `k = 10` or `k = 12` alone reproducibly matches `11:2` (`≥ +1,500 yr` at both tolerances) or alters the `11:2` effect by `≥ 500 yr` with matching sign across both tolerances, then genuine multi-harmonic competition/coupling is established and single-term exclusivity is narrowed.

### 1.3 Direct Evidence Requirement for Capture or Overlap
- Claims of resonant capture or overlap require direct dense-sampling evidence (`400` samples/seg, `108,000` pts): (a) sustained libration of $\psi_k$ (`< 180°` peak-to-peak over `≥ 5` libration cycles), (b) zero-crossing and sustained residence of $\dot{\psi}_k$ within `±2` analytic half-widths $\Delta a_k / a = \sqrt{(16/3)|A_{k,20}|}$, and (c) explicit Chirikov overlap ratios $S_{10,11}$ and $S_{11,12}$. Otherwise describe strictly as transient crossing/kicks.

---

## 2. Sample Order, Wave Matrix, Censoring & Early-Stop Rules

- **Purposive Starts (Fixed Order `p01 → p06 → p09`)**: `states[1230]` (`t = 19,061.12 yr`) from `pre1230_own_p01.npz`, `pre1230_own_p06.npz`, `pre1230_own_p09.npz`, keeping full `0 → 1,230` angular history, immediate switch to edge `1,500` (`23,245.27 yr`, `270` segments), using validated **`L = 20`** 16D RKF7(8) (`rtol ∈ {1e-12, 1e-13}`, `atol = rtol/100`), plus separate `p06 L = 6` order-check runs.
- **Chunked Waves & Budget (`≤ 18 min` total, `< 300 s` per command)**:
  - **Wave 1a**: Spectral fidelity check (`k = 10, 11, 12`) + 9-weight strength sweep (`3 phases × 9 weights × 2 tols = 54 runs`);
  - **Wave 1b**: Frozen `1/16` midpoint refinement (up to `12 runs`);
  - **Wave 2a**: `k = 10` `2×2` factorial + half-strength cells `(0.5,0), (0,0.5)` + matched-amplitude detuned `sham_11` (`30 runs`);
  - **Wave 2b**: `k = 12` `2×2` factorial + half-strength cells `(0.5,0), (0,0.5)` (`24 runs`) + separate `p06 L = 6` check (`10 runs`);
  - **Wave 3**: Dense `400` pts/seg (`108,000` pts) direct resonance angle, width, residence & Hann smoothing on `p01, p06, p09` (`base` & `w11=0`, `tol13`, `6 runs`).
- **Endpoints, Censoring & Early Stops**:
  - Primary metric: paired unlock delay $\Delta t$ vs direct `base` (`1,500 yr` strong-delay reference), reporting raw & smoothed angles, multiple crossings/returns, paired `e_peak` & `e_end`, guard hits, and escapes **strictly separated from angle unlock**.
  - One-sided bounds for censored runs (`> +Δt` / `< -Δt`), unknown for double censoring, truncated at common valid endpoint $T_{\mathrm{common}}$ for any early stop (`a <= 0`, `a > 5 AU`, `e >= 0.99`, or non-finite).
  - Window-limited interaction in Restricted Time Locked: $\mathrm{RTL} = \min(t_{\mathrm{unlock}}, T_{\mathrm{common}}) - t_{1230}$, $I_{\mathrm{RTL}} = (\mathrm{RTL}_{0,0} - \mathrm{RTL}_{1,0}) - (\mathrm{RTL}_{0,1} - \mathrm{RTL}_{1,1})$, with explicit window-ceiling annotation.
