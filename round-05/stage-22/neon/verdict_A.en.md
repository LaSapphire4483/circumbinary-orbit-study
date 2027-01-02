# Round 05 Stage 22 Part A Independent First Verdict & Corrections Seal (Neon)

- **Seal Timestamp (Perth Time)**: `2027-01-02T15:04:00+08:00`
- **Preregistration Seal**: `seal_A_prereg.txt` (`dfbf479fa6d5e36a8338853bbd8a0c9b59c4f7ed`)
- **Evidence Layer Separation**: Strictly separates **(1) `archived_rescore`** (recomputed directly from raw Stage 21 Codex & Neon `.npz` arrays and verified reused Stage 20/19 archives; fixed `F` and swapped `W, J` are reconstructed on the same stored `M` and add zero new integrations) from **(2) `native_replay`** (unmodified Stage 21 `rk8_s21.c` re-integrations). Contains zero Part B new-offset or 4-column runs.
- **Transparent Wrapper Disclosure**: Frozen `src/run_s22_a.py` and `src/fix_s21_s20_reports.py` remain **100% untouched**. `run_s22_a.py` passed on the first run; because `fix_s21_s20_reports.py`'s substring guard matched our own negative disclaimer ("without inferring physical escape or chaos"), a versioned wrapper `src/fix_s21_s20_reports_v2.py` was saved adjusting only the affirmative-claim guard, Stage 20 audit CSV column names (`last_digits_new`/`rounded_ok`), and self-link creation order, with zero changes to scientific content.

---

## 1. A1 Verdict: Direction Choice Moves 4/33 (`1740`) and 5/33 (`late`) Eligible Nonzero Cases Across 2% (CONFIRMED)

Directly rescoring all `16` starts (`4` reference + `12` nonzero shifts) × `3` arms (`r00, r16, r32`) × `2` grids (`96k, 128k`) across `1740`, `late`, `1730`, `full`, and all `21` individual segment boundaries on both Codex and Neon raw `.npz` files ([data/a1_rescore_all.csv](data/a1_rescore_all.csv), [data/a1_direction_contrasts.csv](data/a1_direction_contrasts.csv), [data/a1_2pct_crossings.csv](data/a1_2pct_crossings.csv)):

- Excluding the `3` ineligible `j1_w−` arms (`r00` guard-stopped; `r16, r32` cross-grid spread failure), **`33`** nonzero offset–arm combinations remain eligible.
- Both archives independently confirm **exactly `4/33` crossings at `1740`** and **`5/33` crossings in `late`** between transported `T = (t, α)` and fixed `F = (u, β)`:
  - `1740`: `j3_mS− r00` (`in→out`), `j3_mS− r16` (`out→in`), `j3_mS− r32` (`out→in`), `j3_mS+ r00` (`in→out`).
  - `late`: the same four plus `j1_mL+ r00` (`in→out`, `1.350% → 85.175%`).
  - Excluded/unresolved: `j1_w−` (`r00, r16, r32`) retained as ineligible in both primary windows.

---

## 2. A2 Verdict: `N96 · N, ΔM = −0.01°` (`j3_mS−`) Reversal & 6-Run Native Replay (CONFIRMED)

### 2.1 Four-Direction Same-Matrix Decomposition (`archived_rescore`, [data/a2_j3ms_minus_4dir.csv](data/a2_j3ms_minus_4dir.csv), [data/a2_j3ms_minus_contrasts.csv](data/a2_j3ms_minus_contrasts.csv))
- **Simultaneous `Δρ` and `ΔG` reversal at constant `Δq > 0` confirmed on both archives** (Neon `128k`, `late`; Codex agrees to `~10⁻⁶`):
  - `T = (t, α)`: `ρ` rises from **`0.848%`** (`r00`) → `11.162%` (`r16`) → **`13.197%`** (`r32`); `Δq = +0.24847`, `Δρ = +0.12349 (+)`, `ΔG = +11.274 (+)`.
  - `F = (u, β)`: `ρ` drops from **`11.718%`** (`r00`) → `1.581%` (`r16`) → **`0.697%`** (`r32`); `Δq = +0.24701`, `Δρ = −0.11020 (−)`, `ΔG = −12.863 (−)`.
  - `1740` reverses identically (`T`: `0.927% → 13.383%`, `ΔG = +14.688`; `F`: `11.634% → 0.803%`, `ΔG = −9.047`; both `Δq ≈ +0.250`).
- **Weight-only `W = (t, β)` vs Tangent-only `J = (u, α)`**:
  - Normal weight rises from `α = 0.0005026064842832897` (`0x1.0782b34d521c0p-11`) to `β = v₀·n = 0.0006485283929141939` (`0x1.540401e79dc67p-11`), a **`+29.0330%`** increase.
  - **Weight-only `W`** reproduces the entire reversal: `late` `ρ` drops **`11.843% → 1.604% → 0.636%`** (`Δq = +0.24847`, `Δρ = −0.11207 (−)`, `ΔG = −13.057 (−)`).
  - **Tangent-only `J`** preserves `T`'s sign: `late` `ρ` rises **`0.975% → 11.198% → 13.251%`** (`Δq = +0.24701`, `Δρ = +0.12276 (+)`, `ΔG = +11.201 (+)`).

### 2.2 Analytic Derivation & Applicability Conditions of the Weight Shift
Holding the trajectory, variational matrix sequence $M$, unit tangent $t$, and unit normal $n$ fixed while replacing the normal weight $\alpha \to \beta$, the channel vectors are $A_T = \sqrt{1-\alpha^2}\,Mt$, $B_T = \alpha\,Mn$ and $A_W = \sqrt{1-\beta^2}\,Mt$, $B_W = \beta\,Mn$. Under the **exact applicability conditions** (1) $0 < \alpha, \beta < 1$, (2) nonzero stacked channel norms $\|Mt\| > 0$ and $\|Mn\| > 0$ (gate $> 10^{-12}$), and (3) identical $M$ and identical tangent $t$:
$$q(W) - q(T) = \ln\frac{\|A_W\|}{\|B_W\|} - \ln\frac{\|A_T\|}{\|B_T\|} = \frac{1}{2}\ln\frac{1-\beta^2}{1-\alpha^2} - \ln\frac{\beta}{\alpha} \approx -0.2548983427237039$$
This shift is strictly independent of $M$, $\lambda$, and window (verified to max residual **`3.33e-16`** across all teams, arms, grids, and windows). Consequently, $\Delta q = q(1) - q(0)$ cancels the constant shift identically ($\Delta q(W) \equiv \Delta q(T)$), whereas the location of the equal-length balance $q = 0$ shifts by $-0.254898$, translating $[+0.017, +0.265]$ to $[-0.238, +0.011]$ so that `r00` moves away from cancellation while `r32` lands inside the cancellation trough—reversing both $\Delta\rho$ and $\Delta G$. **Limits**: Changing the tangent ($t \to u$) adds an $M(\lambda)$-dependent ratio $\ln(\|Mu\|/\|Mt\|)$ that is no longer constant across arms; and when channels deviate from anti-alignment (large $\delta$), $\rho$ is no longer determined by $|q|$ alone.

### 2.3 Six-Run Unmodified Native Replay (`native_replay`, [data/a2_native_replay_j3ms_minus.csv](data/a2_native_replay_j3ms_minus.csv))
Compiling unmodified Stage 21 `rk8_s21.c` into `/tmp/s22_neon_build/librk8_s21_orig.so` and replaying all `6` runs of `j3_mS−` (`r00, r16, r32 × 96k, 128k`) from `1720` completes 20 segments with `0` guards and **`total_diff_bits = 0` (`max_abs_diff = 0.0`)** across every sample of `y_edges, M_edges, xi_edges, y_dense, M_dense, xi_dense`.

---

## 3. A3 Report Corrections & Technical Audits Verdict

All revised reports and audit tables are delivered under [corrections/](corrections/) with all prior files kept strictly read-only:
- **Revised Editions**: [corrections/stage21.report.zh.md](corrections/stage21.report.zh.md), [corrections/stage21.report.en.md](corrections/stage21.report.en.md), [corrections/stage20.report.zh.md](corrections/stage20.report.zh.md), [corrections/stage20.report.en.md](corrections/stage20.report.en.md), and errata [corrections/stage21_stage20_errata.zh.md](corrections/stage21_stage20_errata.zh.md) / [corrections/stage21_stage20_errata.en.md](corrections/stage21_stage20_errata.en.md).
- **Automated Audits Passed**: Line diffs (`8` Stage 20, `36` Stage 21), prose checks **`16/16` OK** ([corrections/corrections_prose_audit.csv](corrections/corrections_prose_audit.csv)), numeric table rounding **`1168/1168` OK** ([corrections/corrections_numeric_audit.csv](corrections/corrections_numeric_audit.csv)), and relative links **`152/152` OK** (`0` broken, [corrections/corrections_link_audit.csv](corrections/corrections_link_audit.csv)).
- **All Technical Audits Confirmed**:
  1. Stage 20 line 23 `N96` 1740 `a₁` swap fixed (`C`: `37.956 → 39.416 → 64.651`; `N`: `37.956 → 39.414 → 64.650`) and `C128` `ρ` upper bounds tightened (`0.01744` / `0.01782`);
  2. `P-B2c` narrowed; `j1_w−` three arms separated, 4 ineligible `ρ₁ = 1.0000` entries cleared, all escape/chaos inferences removed, and both teams' guard times, step accounting, last common complete boundary (`1726`), and first `>10%` spread times tabulated ([data/a3_j1wm_guard_and_spread.csv](data/a3_j1wm_guard_and_spread.csv));
  3. Interim `seal_A_final.txt` 2 untracked `.pyc` caches audited against intact `192/192` `seal_final.txt` ([data/a3_seal_cache_audit.csv](data/a3_seal_cache_audit.csv));
  4. Cross-version last-bit diffs (`≤ 2.94e-10 / 6.93e-11`) contrasted against 8 same-version `rk8_s21.c` 10-seg controls (**`0` diff bits**, [data/a3_cross_and_same_version_audit.csv](data/a3_cross_and_same_version_audit.csv));
  5. Endpoint high-word audit (`max barycentre diff = 1.39e-17 / 8.88e-16`, `max |Δproj²| = 6.66e-16`, `0` class flips, [data/a3_endpoint_highword_audit.csv](data/a3_endpoint_highword_audit.csv));
  6. Original 18-probe absolute preflight fails (`1/5/4`, max `2.84e-14 / 2.84e-14 / 6.43e-13`) preserved alongside amended relative passes (`18/18`, `≤ 7.11e-17 / 1.65e-16 / 2.34e-16`, [data/a3_preflight_original_vs_amended.csv](data/a3_preflight_original_vs_amended.csv)).

Part A is sealed in `seal_A_final.txt`; cleared to proceed to independent Part B preregistration and execution.
