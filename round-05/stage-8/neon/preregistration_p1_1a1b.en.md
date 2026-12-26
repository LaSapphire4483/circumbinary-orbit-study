# Round 05 Stage 8 (Part 1: 1A Amplitude + 1B Matched-Order Timing) | Frozen Pre-Registration (English Edition, Neon Independent)

- **Version**: `v1.0-r5s8-p1-1a1b-prereg`
- **Frozen Timestamp (Perth)**: `2026-12-26 22:55 AWST` (UTC+08:00)
- **Synchronized Chinese Edition**: [preregistration_p1_1a1b.zh.md](preregistration_p1_1a1b.zh.md)
- **Verified Baseline & Input SHA-256 Hashes (`d003bd1` / `46dc5be`)**:
  - All three Stage 7 manifests verified 100%: `round-05/stage-7/neon/seal_final.txt` (307/307 OK), `round-05/stage-7/codex/MANIFEST.sha256` (OK), `round-05/stage-7/cross-review/MANIFEST.sha256` (OK).
  - Core input SHA-256 hashes:
    - `round-05/stage-7/neon/data/p2_states/late_own_p06_w0_tol13.npz`: `e8b11fc49dd3463b323a61b8d432002b00d910c8ae89baa642e262b70e6921f9`
    - `round-05/stage-7/neon/data/p2_states/pre1230_own_p06.npz`: `78ef9cca2e697de3467ce764e60ab892b1ec347b18b081f8485dce35359c981d`
    - `round-05/stage-7/codex/inputs/v1_calibration.json`: `632b291cf4c3fbfbf849702143e0b5c75b5f4308cfbbd2b212775caad4f39d5c`
- **Scope Boundary**: Covers Part 1 (`1A` and `1B`) known-target replications only. No Part 2 experiments run until Part 1 verdicts, code, states, plots, and manifest are locally sealed. Use `V1` only; reserved unseen systems **`U1–U3` remain strictly sealed (NEVER TOUCHED)**.

---

## 1. Environment, Independent High-Order Implementation & Pre-Checks

- **Environment**: Ubuntu 24.04 (x86_64), Python `3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`, `gcc 13.3.0`.
- **Independent Implementation**:
  - [gen_hansen_s8.py](src/gen_hansen_s8.py) independently generates machine-precision non-singular Chebyshev tables [hansen_s8_L20.h](src/hansen_s8_L20.h) via complex-circle Cauchy FFT (`|e| = 0.52`) for all even spatial orders $\ell \in \{2, 4, 6, 8, 10, 12, 14, 16, 18, 20\}$ and harmonics $k \in \{10, 11, 12\}$ over $u = e^2 \in [0, 0.25]$ ($e \in [0, 0.50]$, degree 28, required relative error `< 10⁻¹⁴`).
  - [canonical_s8.c](src/canonical_s8.c) computes exact analytic reverse-mode AD gradients $\partial H_{\mathrm{mod}}/\partial \mathbf{q}$ and $\partial H_{\mathrm{mod}}/\partial \mathbf{p}$, supporting both adaptive RKF7(8) and fixed-step RK8 common-driver integration; compiled with frozen `gcc -O3 -march=native -Wall -Wextra -shared -fPIC ... -lm`.
- **Mandatory Unit Validations**:
  1. Sign, normalization, small-$e$ scaling ($A_{11} \propto e^9$), and finite-difference derivative parity (`< 10⁻¹¹` rel err);
  2. Static 3-body Jacobi constant conservation with full canonical position + momentum corrections (`< 10⁻¹²`).
- **Budget & Failure Policy**: Part 1 wall-clock limit `≤ 10 min`, single command `< 300 s`. Any discrepancy against reference targets is preserved verbatim without tuning or swapping starts.

---

## 2. Part 1A: How Far Apart Are the Spatial Expansion Coefficients?

- **Fixed States**: `late_own_p06_w0_tol13.npz` `states[221:238]` (17 edges from global `1,451` through `1,467`; order `S1, S2, Outer, Planet`, units AU, yr, $M_\odot$). All orders evaluated on these identical states.
- **Definition**: Relative to stellar barycenter using canonical momentum $\mathbf{p}$ for instantaneous $(a, e)$, instantaneous stellar separation $d = |\mathbf{r}_2 - \mathbf{r}_1|$, $\alpha = d/(2a)$. Real cosine amplitude for $m = 2, k = 11$ with angle $\psi_{11} = 11\lambda_p - 2\lambda_b - 9\varpi_p$: $A_L(e,\alpha) = \sum_{\ell=2,4,\dots}^{L} C_{\ell,2}\,\alpha^\ell\,X_{11}^{-(\ell+1), 2}(e)$, where $C_{\ell,2} = 2 p_{(\ell-2)/2} p_{(\ell+2)/2}$, $p_j = \binom{2j}{j}/4^j$.
- **Independent 2D Direct Potential Projection**: Numerically project
  $$A_{\mathrm{dir}}(e,\alpha) = \frac{2}{(2\pi)^2} \int_0^{2\pi}\!\!\int_0^{2\pi} \left[\frac{1}{2|\hat{\mathbf{r}}-\alpha\hat{\mathbf{u}}|} + \frac{1}{2|\hat{\mathbf{r}}+\alpha\hat{\mathbf{u}}|}\right] \cos(11 M - 2\beta)\,(1 - e\cos E)\,dE\,d\beta$$
  on three progressively refined grids `(128×64)`, `(256×128)`, `(512×256)` requiring grid convergence error `< 10⁻¹² << 10⁻⁴`.
- **Frozen Separate Gates**:
  - Report $A_6, A_8, A_{10}, A_{20}$, $A_{\mathrm{dir}}$, relative residuals $|A_L/A_{\mathrm{dir}} - 1|$, and $|A_{20}/A_6 - 1|$ at all 17 points (ref median `9.996×10⁻⁵`, range `~8.64×10⁻⁵` to `1.08×10⁻⁴`).
  - **1A Gate 1 (Amplitude Difference)**: Median `|A_20/A_6 - 1|` within **`≤ 1%`** of reference and every point within **`≤ 5%`** (with projection error `< 10⁻¹²`);
  - **1A Gate 2 (Higher-Order Convergence)**: Median `|A_20/A_dir - 1| < 10⁻¹²` with strictly monotone exponential decay across $L = 6 \to 8 \to 10 \to 20$.

---

## 3. Part 1B: Does Spatial Order Alone Shift the Phase 6 Unlock by 4 Segments?

- **Start & History Join**: Restart from `late_own_p06_w0_tol13.npz` `states[221]` (global edge `1,451`, `t = 22,485.92 yr`), joining `pre1230_own_p06.npz[:1230]` + `late_own_p06_w0_tol13.npz[:221]` (each join counted once), immediate full removal (`w_11 = 0`, no ramp), continuing `16` segments to edge `1,467` (`22,733.87 yr`) with original `v1_calibration.json` contraction half-steps and full canonical position & momentum corrections, using instantaneous binary azimuth $\lambda_b$ and separation $d$.
- **Fixed Integrator & Driver, Varying Only `L ∈ {6, 8, 10, 20}`**:
  1. **Adaptive 16D RKF7(8)**: two tight tolerances `rtol ∈ {1e-12, 1e-13}` (`atol = rtol/100`) per order;
  2. **Fixed-Step RK8 Common Massive-Body Driver**: `32,000`, `64,000`, `128,000` steps/segment across all orders (plus `256,000` on `L = 6, 8, 20`), auditing massive-body (`S1, S2, Outer`) trajectory parity (`max |Δr_massive|`), eccentricity, domain, guard hits, steps, and convergence;
  3. **Dense Hann-Smoothed Eccentricity Vector**: `1,600` samples/segment (`25,600` samples) dated at segment centers for $W_k = \langle e_p e^{i\Delta\theta/2}\rangle_{\mathrm{Hann}}$, checking sign, persistence, and returns;
  4. **Separate Sensitivity Restart (not replacing primary)**: restart `L = 6` and `L = 20` from `states[223]` (global edge `1,453`).
- **Frozen 1B Acceptance Gate**:
  - Reference: `L = 6` unlocks at edge `1,463` (`22,671.89 yr`), `L = 20` at edge `1,459` (`22,609.90 yr`), 4 segments (`61.99 yr`) earlier.
  - **Primary Acceptance**: Resolution convergence within each scheme, matching sign, each event time and their difference within **`±1 segment (15.50 yr)`** of reference, zero guard hits, and common-driver verification; exact edge match (`1,463` vs `1,459`) reported separately.
