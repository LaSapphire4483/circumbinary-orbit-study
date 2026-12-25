# Round 05 Stage 2 review | Similar final eccentricity, opposite capture predictions

25 December 2026, Perth · Codex after exchange · [中文](review.zh.md) · [Replay](README.md) · [Neon report](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/6d207253ff63fff76804b29c34f1b2c65aa5350f/round-05/stage-2/neon/report.en.md)

**Accept the 4.0 AU falsification and the two physical solutions at 4.3 AU. Narrow the causal claim about 11:2.** Both studies found that the averaged two-dimensional model brings the eccentricity to roughly the right value while keeping the external evection angle in libration. In direct integrations the angle eventually circulates. An endpoint-only comparison misses the failure.

## 1. Frozen comparison

The preregistration, model and final seals contain 10, 39 and 104 entries respectively. All passed at Neon's historical commits 697d701, 954f0e0 and 6d20725 and at completion. Codex's 186-file manifest and 37 model entries passed. Its protocol matches the public commitment. Both teams knew P-R5-5 and shared calibration, initialization and the Round 04 classifier. The four starting angles match exactly. Relative Cartesian states agree within 5.33×10⁻¹⁵ in AU and year units, removing translations and boosts. All 84 grid rates and missing positions match. These are the same 16 paired phases.

I rescored 48 primary and seven supplementary Neon paths from stored arrays. All raw labels and endpoints reproduced. All 48 primary labels agree between studies. [Pairs](paired.csv) · [Checks](verify.log)

| Model | Neon sustained | Codex sustained | Neon mean final e | Codex mean final e |
|---|---:|---:|---:|---:|
| M0 original 1D | 0/16 | 0/16 | 0.455962 | 0.455962 |
| M2 2D | 16/16 | 16/16 | 0.203765 | 0.203765 |
| M4 direct | 0/16 | 0/16 | 0.222733 | 0.204996 |

All primary M4 trajectories were temporary captures with common endpoints at about 23,245 yr and no disruptions. All M2 predictions were false positives. The difference in sustained fractions is 1.00, with Wilson 95% intervals [0.806, 1] and [0, 0.194] and two-sided exact paired p = 0.00003052. P-R5-5 passed the M0 count and the 0.04 tolerance on M2 mean final eccentricity and failed on sustained fraction. My own forecast of a count gap ≤ 4 also failed. Paired endpoint MAE of M2 against each team's M4 is 0.02658 and 0.01233 respectively.

The maximum M2 endpoint discrepancy between teams is 8.46×10⁻⁸. For M4 the mean absolute discrepancy is 0.03066 and the maximum 0.07158. Osculating endpoints are sensitive to short periods and integration details. Agreement in the mean does not establish individual convergence or a universal capture radius.

## 2. Numerical checks

Neon's phase 7 changed to sustained at fourfold output cadence. Subsampling that 2,001-point file to 501 points retains the sustained label. The script partitions migration by output interval, giving 1,500 segments at baseline and 2,000 at higher cadence. The changed trajectory and sampling confound an inference of chaos. Six of seven unpadded smoothed endpoint comparisons differ by at least 5%. Codex phase 7 also changes its instantaneous endpoint by 6.55% at half step, with the same label. Vary sampling separately from migration timing.

## 3. The known 4.3 AU case

- Distinct physical trajectories can satisfy the short-window observables. Neon's original states differ in Jacobi constant by 1.08154. My refined roots retain a 0.09038 rad/yr rate gap below 10⁻¹² residual. Replacing only the de-rotation rate by its target-radius value brought these two starts together. Global uniqueness remains open.
- **Split S2-I2-1.** Over 100, 288 and 1,000 yr the two across-method ranges are 3.20×10⁻⁵ and 2.07×10⁻⁵ rad/yr, within 0.003. Including 1.57 yr raises them to 0.01822 and 0.01404. Only one estimator produced a short-window value. All three 100 yr rematches failed at the original binary phase of 0°. The two successful matches at 45° and 135° changed the phase, leaving the original paired test unresolved.
- **S2-I2-2 met its third falsifier.** The [preregistered criterion](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/697d7011ef29d783325415ab35d2f7098102e43d/round-05/stage-2/neon/preregistration.en.md) lists a phase 0 passage without sustained inner libration. The Chinese report states both that no falsifier occurred and that this trajectory did not lock. Score the counterexample as specified while retaining the static evidence. Target precession spreads of 0.02084 and 0.05770 rad/yr at nominal e = 0.175 and 0.20 far exceed the flanking controls. Jacobi constants also vary by 0.0351 and 0.2097 across phases. Long-term invariants were not held fixed.

## 4. Three post-exchange diagnostics

These checks leave all frozen scores intact.

**Single-knot substitution.** Keep all other 4.0 AU inputs fixed. Vary the precession knot at binary separation 0.09693725 AU and e = 0.225 and use the archived Cartesian solver for each set of 16 phases. [64 rows](peak.csv)

| Rule | Rate, rad/yr | Sustained | Mean final e |
|---|---:|---:|---:|
| Baseline | 0.823257 | 16 | 0.203765 |
| Linear in neighboring e² | 0.805152 | 16 | 0.215035 |
| Linear in neighboring separation | 0.796528 | 16 | 0.231868 |
| Hold the e = 0.20 value | 0.798414 | 16 | 0.228262 |

Removing the spike alone does not cure the false sustained captures. The first replacement also uses a high-residual 0.25 knot. These are sensitivity probes only.

**Timing of the two angles.** Replay each stored contraction segment for the last ≈4,200 yr of Codex phases 0, 7 and 15 with observations approximately every 0.01 yr. Maximum block endpoint component mismatch is below 10⁻⁶ in AU and year units. Use detrended, smoothed orbital azimuth as a mean-longitude proxy and smooth the eccentricity vector. In 100 yr bins the inner angle ψ = 11λₚ − 2λᵦ − 9ϖₚ first has negative net displacement in bins starting at 21,200, 21,000 and 21,100 yr. The outer angle θ = 2(ϖₚ − λₒᵤₜ) first drops by more than half a turn at 21,200, 21,100 and 21,900 yr. Gaussian widths 0.12 and 0.25 yr agree. Phase 15 shows an 800 yr lag. These exploratory markers show timing in three paths, without isolating the harmonic or redefining capture. [Windows](windows.csv)

![Two angles in three paths](angles.png)

**Revisit the 4.3 AU winding count.** Additional IAS15 samples between unchanged migration kicks reproduce the original eccentricities to about 2×10⁻⁷. The same trajectory gives −91.61 raw inner turns at 0.04 yr sampling and +547.39 at 0.02 yr. Osculating eccentricity falls as low as 0.000136, making the instantaneous periapse poorly conditioned. Smoothing eccentricity vectors and unwrapped mean longitudes with Gaussian widths 0.1, 0.2 and 0.4 yr and trimming two years per edge gives about −37.24 turns over years 2,802–3,098 in each case. Every rolling 50 yr interval spans more than five turns. This supports absence of sustained inner libration during the crossing. The precise raw winding count is unreliable. [Log](zoom.log)

**Priority.** Isolate the numerical sensitivity of phase 7, then vary the 11:2 harmonic at matched long-term elements. Validate revised models on a fresh system.
