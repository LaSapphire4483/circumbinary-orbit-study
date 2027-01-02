# Stage 22 · Perturbation direction and reversal of cancellation

Independent Codex Part B · 2 January 2027, Perth · [中文](report.zh.md) · [Registration](registration.md) · [Reproduction](README.md)

**The effect of removal on cancellation depends on both the initial weights and the trajectory.** In N96 · N the reference response with only the new normal weight predicts the signs of residual and gain changes for all six held-out shifts. For C128 · N the sign scores match the unchanged reference baseline. Initial weights explain some reversals, while the dynamics of the shifted trajectory still matter.

![Residual changes above and equality boundaries with realized weights below](directions.en.png)

## 1. Design and evidence

We use V1 history 9, j1=C128 · N and j3=N96 · N. At segment 1720 shift only the mean anomaly by i/400 degrees for i=−4,…,4. Zero and ±0.01° are known controls. Score the other six points separately for each history. The selected 11∶2 harmonic stays removed. Retain the selected 10∶2 term or remove it with the half-cosine ramp from 1720.45 to 1720.55. Δ denotes removal minus retention. The primary observations are the 1740 boundary and the 1,280 points in (1735,1740]. We also record 1730, the full 5,120-point interval and all boundaries. Stack before taking norms and report RMS lengths. The 20 segments cover about 309.94 years.

Propagate a normalized variational matrix M and four separate columns along each base orbit. Let n be normal to the constant-semimajor-axis surface, t its transported tangent, u the unit projection of the original Cartesian vector v₀ on the new tangent space and β=v₀·n. A pair (d,h) represents √(1−h²)d+hn. The four directions are T=(t,α), W=(t,β), J=(u,α) and F=(u,β). Stored input bytes take precedence. Set A=√(1−h²)Md, B=hMn, q=ln(‖A‖/‖B‖), residual ρ=‖A+B‖/(‖A‖+‖B‖) and gain G=‖D‖. Near cancellation requires ρ≤0.02. The D columns check the numerator and M checks the gain. These columns share the base orbit and local Jacobian. They test numerical consistency. No other team's Stage 22 material entered this study.

The [72 new integrations](runs.csv) completed 161,280,000 steps to 1740. All 24 old-start trials reproduced the state, M and old direction samples bitwise. These components are referenced by hash. The additional three columns are saved in full. Both 96k and 128k use full L20 canonical derivatives, fixed-step DOP853, final-update Kahan compensation reset each segment and high-word anchors at observation boundaries. Checks covered the ephemeris, 336+528 probes, Kepler, local derivatives and original first-segment controls. The first input test failed on dictionary access. Hexadecimal key lookup passed before production. See [registration](registration.md) and [frozen predictions](forecast.csv). Analysis code was prepared during integration and frozen after control checks, before the first scoring of held-out data.

## 2. Direct tests and counterexamples

Final-five Δρ in percentage points is negative for stronger cancellation under removal. The values below use 128k with both grids required. ΔG is the direct gain difference.

|History and shift|T|W|J|F|ΔG(T)|ΔG(F)|
|---|---:|---:|---:|---:|---:|---:|
|N96 −0.0100°, known|+12.349|−11.207|+12.276|−11.020|+11.274|−12.863|
|N96 −0.0075°|+12.330|−5.472|+12.276|−5.335|+11.209|−6.396|
|N96 −0.0050°|+12.313|+0.711|+12.276|+0.802|+11.148|+0.128|
|C128 +0.0075°|−0.017|+0.815|−0.015|+0.818|−24.698|−13.005|

- **R and W.** The four directly integrated columns reproduce the known N96 reversal in both primary observations. At all six new shifts T agrees in sign with J and W with F. For both Δρ and ΔG, only the new −0.0075° point has opposite T and F signs in each primary observation. The neighboring −0.005° point gives agreement. The pair brackets a change in the discrete observations.
- **A distinction between criteria.** At N96 −0.0075°, F falls from 8.841% to 3.506% in the final five segments, still above 2%. At C128 +0.0075°, F rises from 1.082% to 1.900% while remaining in the band, and G falls from 24.007 to 11.002. Weaker relative cancellation can accompany lower absolute gain and a residual that still qualifies. Changing direction changes the 2% classification in 10/36 phase–arm cases in each primary observation. See [threshold changes](threshold_swaps.csv).
- [Factorial differences](factorial.csv) include W−T, F−J, J−T, F−W and interaction F−J−W+T. Among final-five N96 observations including controls, the largest absolute weight effect on Δρ is about 0.23556, the largest tangent effect 0.00187 and the largest interaction 0.00260. For C128 the corresponding figures are 0.01098, 0.000033 and 0.000007. Peaks are taken separately. See [signed asymmetries](asymmetry.csv). T at C128 +0.0025° yields Δρ≈−0.000417 at 1740 but +0.000088 in the final five. A single endpoint can misrepresent the interval.
- **D.** Relative to the reference T, the sign of Δρ or at least one near-cancellation flag changes in 6/6 C128 held-out shifts at 1740 and 5/6 in the final five. This concerns the finite-time response to the specified perturbation.

## 3. Analytical and numerical boundaries

Write x=h/√(1−h²), x₀=x(α), s=x/x₀, U=‖Md‖, V=‖Mn‖ and η=‖Md/U+Mn/V‖/2. Use the same normalization in each window. Let r=U/(x₀V) and c=2η²−1.

- q=ln(r/s). Reweighting adds −ln s to both q values. Their difference stays constant, while the distance to equal length changes. The sign of Δρ can reverse.
- ρ²=1−4(1−η²)rs/(r+s)². For equal residuals write kᵢ=√[(1−ηᵢ²)rᵢ]. Then (k₁−k₀)s+k₁r₀−k₀r₁=0. Except in degenerate cases at most one positive root exists.
- G²=[U²+2cUVx+V²x²]/(1+x²). Subtracting the two numerator polynomials gives a quadratic for equal gain, with zero, one or two roots in the interval. Each 2% boundary solves (1−τ²)s²+(4η²−2−2τ²)rs+(1−τ²)r²=0 for τ=0.02. The three boundaries are evaluated separately.

**One part of S failed.** For the six new N96 points on the transported tangent there is one equal-residual root each on s∈[0.5,1.5]. At 1740 these roots are about 1.15563–1.16068 and the equal-gain roots higher by 0.02936–0.02986. In the final five the equal-residual roots are 1.15255–1.15750 and the equal-gain roots lower by 0.00767–0.00810. None of the six reaches the predicted 0.01 separation in this window. At N96 −0.005° the actual ratio 1.14517 falls just below the transported-tangent gain boundary at 1.14556, giving a normalized gain change for W of only +0.00274. At −0.0075° the ratio of 1.21775 crosses both boundaries.

**Closely spaced roots.** Old-start controls revealed that two roots could fall inside one interval of the 401-point mesh. The original [control outcomes](records/controls/base_roots.csv) are retained. Before scoring new phases we added bracketing across the quadratic vertex and kept every tolerance. The mesh misses 29 entries, all C128 gain cases. Two are primary entries, both in the final five at +0.0025°. For T the equal-gain roots are 1.022807 and 1.024799. Their spacing of about 0.001992 is less than the grid spacing 0.0025. The midpoint normalized gain change is about +0.35349. See [paired roots](two_roots.csv). Of the 18 C128 tangent and phase cases in each primary observation, 16 have two gain roots and two have none. N96 has one in each.

**Post-scoring audit.** A direct [matrix-vector check](root_substitution.csv) at both resolutions re-evaluated the candidate roots from the original four-vectors and bracketed them numerically. Across 920 substitutions the maximum dimensionless residual was below 2.48×10⁻¹⁰ and root shift below 3.81×10⁻¹². This and the [threshold-change audit](threshold_swaps.csv) used the same stored trajectories. They add no independent votes.

## 4. Held-out forecasts

Predict F using the reference matrices and original t and n, changing β alone. The table gives correct signs out of six with the unchanged reference sign baseline in parentheses. All targets resolve. Normalized gain contrast is (G₁−G₀)/(G₁+G₀).

|History and observation|Residual|Gain|Mean absolute residual error|Mean absolute normalized gain error|
|---|---:|---:|---:|---:|
|C128 1740|4 (4)|3 (3)|0.005289|0.59598|
|C128 final five|5 (5)|3 (3)|0.005258|0.52343|
|N96 1740|6 (5)|6 (5)|0.000262|0.00276|
|N96 final five|6 (5)|6 (5)|0.000271|0.00183|

**P.** N96 meets the prediction of at least 5/6 and improves on the baseline by one in each case. C128 final-five residuals score 5/6, falsifying the expected upper limit of four. All three new positive shifts in C128 yield incorrect gain sign forecasts. In the secondary 1730 and full windows N96 scores 6/6 throughout. C128 residuals score 5/6 in each, with gains at 4/6 and 3/6 respectively. See [errors](heldout.csv), [decisions](votes.csv) and [individual points](point_tests.csv). Of 26 related primary predictions, 24 pass and two fail. They are statistically dependent.

## 5. Numerical limits

Denominators exceed 10⁻¹². D versus Mv requires relative error ≤0.01 and D spread versus 128k ≤0.10. Signs must agree and |128k|>max(10⁻⁶,5×grid spread), with direct and reconstructed signs checked. Interior roots require grid agreement, drift ≤0.001, substitution error <10⁻⁸ and resolved adjacent midpoint signs. Primary column disagreement is below 5.65×10⁻⁶ and relative grid spread below 3.98×10⁻⁹. Primary root drift is below 1.60×10⁻⁷. Over all right endpoints the maximum column disagreement is about 0.00398. Peak estimated condition number is about 1.78×10¹¹ and peak absolute symplectic defect about 2.08×10⁻⁴. At 1720 both arms coincide identically, making the equal-residual and equal-gain equations degenerate. See [quality](quality.csv), [observations](observations.csv), [contrasts](contrast.csv) and [all boundaries](boundaries.csv).

These are first-order responses to two specified harmonic strengths and normalized initial perturbations. A direction change alters the physical perturbation. The results do not determine arbitrary original phases, finite amplitudes, entire resonance families, long-term stability or chaos. Inter-team comparison follows both independent final seals.
