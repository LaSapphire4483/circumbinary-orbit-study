# How the 10∶2 term changes the balance between two perturbation responses

**At the reference phase the relative lengths of the two responses explain most of the residual.** Partial removal of the selected 10∶2 term can have a larger effect than full removal. Changing the starting phase can turn two nearly opposed responses into two nearly parallel ones. The initial inner 10∶2 angle alone fails to predict the outcome.

Round 05, Stage 21. Independent Part B report by Codex. See the [frozen predictions](registration.md) and [common brief](records/TASK-05-21.en.md). Neon is responsible for Part A. This report uses no current-stage results from Neon. Quoted values use 128k steps per segment with corroboration required at 96k. Decisions precede rounding.

## 1　Three different measurements

The two numerical histories C128 and N96 trace back to V1 case 9. Each has two historical state providers, C and N, at boundary 1720. All new integrations use the same Codex implementation. The external ephemeris stays fixed with the selected 11∶2 term removed throughout. A half-cosine ramp from 1720.45 to 1720.55 removes a fraction λ of the selected 10∶2 term, from retention at λ=0 to full removal at λ=1. The twenty segments span about 309.94 years.

- **Which channel is stronger?** Apply the scaled state transition matrix M to the perturbation tangent to the instantaneous constant-semimajor-axis surface, A=√(1−α²) Mt, and the normal component, B=α Mn. Write their lengths as a₁ and b₁. Negative q=ln(a₁/b₁) means B is longer.
- **How well do they cancel?** Define ρ=‖A+B‖/(a₁+b₁), with near cancellation at or below 2%. For an angular departure δ from opposition, ρ²=tanh²(q/2)+[1−tanh²(q/2)]sin²(δ/2). These two terms separate unequal lengths from imperfect opposition. Another flag requires both squared projections on the local Kepler phase direction to reach 0.90. Squaring erases the sign.
- **How much is the perturbation amplified?** Advance the initial direction v separately as D and report G=‖D‖. Large responses can leave a large gain even with small ρ. The boundary at 1740 is one sample. The late window stacks 1,280 right endpoints in (1735,1740], with RMS lengths and energy-weighted projections. We also record 1730 and the full 5,120-point window. Window ratios are computed after stacking.

## 2　Seven strengths reveal reversals between the endpoints

![Seven reference strengths. Lines connect adjacent samples only.](figures/strength.en.png)

Late residuals below are percentages. Column headings give the removal fraction. Both state providers yield the same sequence of threshold decisions within each history.

|History and provider|0|1/32|1/8|1/4|1/2|3/4|1|
|---|---:|---:|---:|---:|---:|---:|---:|
|C128 · N|1.143|1.489|3.589|2.131|1.744|1.800|1.782|
|N96 · N|1.026|2.226|5.326|12.074|11.308|12.476|13.304|

Across four reference starts, seven target fractions and both primary measurements, δ≤0.496°, both squared projections exceed 0.995 and the length term accounts for at least 99.43% of ρ². The responses stay nearly opposed. For N96 · N in the late window, going from retention to full removal changes a₁ from 50.882 to 51.420, b₁ from 49.850 to 39.349 and G from 1.033 to 12.075. At 1740 both lengths rise, from 37.956 and 37.127 to 64.650 and 49.278. Both measurements show a relative imbalance despite the different individual trends.

- For both N96 starts and primary measurements only 0 to 1/32 brackets a 2% crossing. The closest of these samples is 2.0133% at 1/32 for provider C in the late window. Successive changes in q go up, up, up, down, up, up.
- Both C128 starts cross outward between 1/32 and 1/8 and return between 1/4 and 1/2. Changes in q go down, up, down, down, up, down. At 1/32 B becomes longer even though A is longer at both endpoints. No primary sample equals 2% exactly. The brackets leave the number of interior roots open.

**Prediction S partly failed.** N96 was outside by 1/8 as expected. The predictions of remaining inside at 1/32 for N96, always staying inside for C128 and strictly increasing q all failed. See [brackets and slopes](brackets.csv) and [endpoint-line errors](chords.csv).

## 3　Unequal length changes bend the response

Define Δq=q(1)−q(0) and C(f)=f(1/2)−[f(0)+f(1)]/2. For each channel let X be the log of the midpoint length divided by the arithmetic mean of endpoint lengths, and Y the log of the arithmetic mean divided by the geometric mean. Then C(q)=(Xₐ−Xᵦ)+(Yₐ−Yᵦ). The second difference here is the contribution from taking logarithms. The first vanishes if both lengths follow their endpoint lines.

|History and provider|Window|Δq|C(q)|Length|Log|Peak λ|
|---|---|---:|---:|---:|---:|---:|
|C128 · C|1740|0.012449|0.003447|0.001959|0.001488|1/32|
|C128 · N|1740|0.012456|0.003448|0.001956|0.001492|1/32|
|C128 · C|Late|0.012769|0.005619|0.004644|0.000975|1/32|
|C128 · N|Late|0.012775|0.005622|0.004644|0.000978|1/32|
|N96 · C|1740|0.249395|0.080347|0.055294|0.025052|1/4|
|N96 · N|1740|0.249419|0.080383|0.055329|0.025054|1/4|
|N96 · C|Late|0.247059|0.082919|0.089881|−0.006962|1/4|
|N96 · N|Late|0.247084|0.082942|0.089907|−0.006965|1/4|

**Prediction K passed.** N96 exceeds the endpoint line at the midpoint and the length contribution is more than twice the magnitude of the log contribution. For N96 · N in the late window C(ln a₁)=−0.37877 and C(ln b₁)=−0.46172. B bends down more. Much of the shared change disappears in the ratio. At 1/4, q exceeds the line by 0.16032, a larger departure than at 1/2. The largest departure for C128 · N in the late window is −0.05300. Quarter-grid second differences of q have mixed signs for both histories. For N96 · N these are −0.23804, +0.03088, +0.01552 at 1740 and −0.23769, +0.03935, −0.00689 in the late window. Midpoint deviations for C128 and N96 are about 0.00533 and 0.0576 at 1730, and 0.00611 and 0.0764 in the full window. See the [decomposition](curvature.csv) and the second differences and resolution tests in contrasts.csv.

## 4　Timing changes the effect

![Effects relative to retention, with the interaction](figures/timing.en.png)

For each N-provided reference start, one experiment removes the term early and restores it, another removes it only later. The two profiles sum pointwise to the full profile, with integrated exposures of 10 and 9.5 segments. Eight first-ten-segment comparisons across the two grids are bitwise exact. All entries below are changes in q relative to retention. I equals full minus early minus late.

|History|Window|Early|Late|Full|I|Relative magnitude|
|---|---|---:|---:|---:|---:|---:|
|C128|1740|+0.01527|+0.00498|+0.01246|−0.00780|62.6%|
|C128|Late|+0.01526|+0.00641|+0.01278|−0.00889|69.6%|
|N96|1740|−0.39014|−0.00696|+0.24942|+0.64652|259.2%|
|N96|Late|+0.29950|−0.00590|+0.24708|−0.04651|18.8%|

**Prediction T partly passed.** Early effects are larger in absolute terms even after division by exposure. Both q and ρ interactions vanish at 1730 and are resolved at each boundary from 1731 through 1740. C128 violates the predicted upper limit of 10%. N96 exceeds 10% as expected, with the sign varying by measurement. Its q interaction changes from −0.27812 at 1739 to +0.64652 at 1740. The full window gives only +0.00823. The percentages measure the mismatch of the sum of effects.

For N96 with early removal alone at 1740, δ reaches 83.85°, squared projections fall to 0.311 and 0.586, ρ reaches 68.17% and the direction term accounts for 92.9% of ρ². Stacking the late window gives δ=4.69°, ρ=16.37% and a direction share of just 6.1%. A single boundary can sample a different response regime. Early changes alter the orbit and matrix that propagate the later perturbation. Adding the switch profiles need not add the responses. This time split cannot uniquely separate memory, direct changes to the field, unequal exposure and nonlinearity of the observable. See [all five timing contrasts](timing.csv).

## 5　Matching the inner angle can still yield opposite signs

![Three removal fractions for each phase. Gray means no qualified pair. Values of 100.000 are rounded.](figures/phase.en.png)

With the instantaneous semimajor axis, eccentricity and external ephemeris fixed, change the mean anomaly M or the longitude of periapsis ϖ of the two N-provided states. The inner angle shifts by 10ΔM+2Δϖ, the outer angle by 2Δϖ. Transport the primary direction with the orbit while holding α fixed. The table subtracts the Δq for Δϖ=±45° from that for ΔM=±9° with the same sign. The inner angle changes identically within each pair.

|History|Inner shift|1740|Late|
|---|---:|---:|---:|
|C128|+90°|+0.09775|+0.15567|
|C128|−90°|Unavailable|Unavailable|
|N96|+90°|−0.10015|−0.03341|
|N96|−90°|+0.18635|−0.04104|

**Prediction F is supported.** The three available pairs all show resolved absolute differences greater than 0.01. For positive shifts on C128 in the late window, Δq is +0.02420 versus −0.13146. The preparations also change the radial state or the outer angle. This rules out sufficiency of the inner angle in this experiment while leaving the importance of the outer angle open.

- N96 with ΔM=±0.01° preserves positive Δq, positive midpoint excess and near cancellation at retention only among the three strengths tested. C128 responds strongly to small changes. Its reference late Δq of +0.01278 becomes +0.00070 and −0.11226 for negative and positive shifts.
- All seven eligible large shifts change at least one threshold flag. The largest absolute change from the reference in Δq at 1740 is +1.58138 for C128 with M−9°. The half-strength matrix there is ill-conditioned. The largest late change is −0.28239 for N96 with M−9°. At retention for the latter, both late squared projections exceed 0.997 yet δ=179.95°. The two responses are nearly parallel and ρ is close to 1.
- N96 with ϖ−45° shows the largest change of midpoint excess. Late C(q) drops from +0.08294 to −3.58182. At 1740 at half strength, B has a squared phase projection of 0.880, below threshold. For N96 with M−9° at 1740, both Δρ and C(ρ) fall below the resolution rule.

**Prediction V passed.** Holding the old Cartesian direction v₀ and resplitting it at the new normal flips 4 of 33 eligible nonzero-phase strength decisions at 1740 and 5 in the late window. For example, N96 with M−0.01° at full removal changes from 13.197% to 0.697% in the late window. This alternative uses the same matrix with no separate direct column. See [phase pairs](comparisons.csv), [direction controls](directions.csv) and [original scores](votes.csv). The additional table tests/versus_zero.csv records differences and signs against zero offset. See phase_pairs.csv for asymmetries and matched-angle pairs.

## 6　Exploratory test of restoring cancellation by changing direction

Hold the trajectory and matrix fixed, changing only the normal weight α. For u=Mt and w=Mn the equal-length weight is α*=‖u‖/√(‖u‖²+‖w‖²). The minimum residual is half the norm of the sum of the two unit responses. If this floor exceeds 2%, varying positive weights cannot restore near cancellation. Direct vector recombination at the edges and optimum has maximum error below 3.34×10⁻¹⁶.

Of 65 eligible pairs at 1740, 18 originally qualify, 34 can qualify by changing the weight and 13 are direction-limited. Late counts are 19, 30 and 16. At full removal for N96 · N, multiplying the weight by 1.30678 equalizes the late lengths. Optimization is separate for each condition and changes the initial perturbation. This additional test was designed during integration. Its [derivation](supplement/plan.md) and [weight table](supplement/weights.csv) are outside the original scores. The raw supplement includes single-grid diagnostics. The interactive table displays eligible pairs only.

<!--PANEL-->

## 7　Precision, censoring and reproducibility

- The 136 conditions include 20 permitted hash-verified references and 116 new integrations with 258,558,838 completed steps. Four half-strength replays match bitwise. Checks covered 16 common starts, 200+400 ephemeris blocks and 336+528 probes. Fixed-step DOP853 used full canonical L20 derivatives and Jacobian, final Kahan addition on each step and compensation reset at segment boundaries. The best relative errors in 112 local derivative checks are below 7.51×10⁻¹². Matrix relative errors in 32 single-segment Kepler tests are below 9.38×10⁻¹².
- Each pair requires relative disagreement between D and Mv ≤0.01, relative grid difference in D ≤0.10, denominators above 10⁻¹² and matching classifications. Signed differences require the same sign and a 128k magnitude greater than both 10⁻⁶ and five times the absolute grid difference. See [paired decisions](tests/paired.csv). Each primary measurement has 65/68 eligible pairs. At 1740 the largest eligible relative D difference is about 0.000384. High gain produces an absolute difference up to 1.12×10⁴. The largest relative difference in the primary seven-strength reference tests is below 3.16×10⁻⁹.
- **C128 · N with ϖ−45° has three undecidable pairs.** At retention the 96k solver reaches e=0.440007 at RK stage 6 at 1726.654566, above 0.44. A subsequent [diagnostic replay](tests/guard.csv) matches the audit. The last shared complete boundary is 1726. The 128k run reaches the end. Both grids reach the end at half and full removal but late relative D differences are about 959 and 1,621. The first sampled differences over 10% occur at 1721.4336, 1722.2773 and 1724.6680 respectively. No single grid can decide these cases. The guard does not establish physical escape.
- [Conditioning and symplecticity](quality.csv) flag another concern. Among the remaining cases C128 · N with M−9° at half strength reaches an estimated condition number of 3.93×10¹⁸ and an absolute symplectic defect of 2.89×10³. Agreement in the tested direction leaves weak matrix directions uncertain. A separate extended-precision rescore of 1,072 entries finds no 2% flag differences. On the 1,040 eligible entries absolute errors in q and ρ are below 9.36×10⁻¹⁴ and 7.60×10⁻¹⁴, with relative G error below 2.21×10⁻¹⁰. The largest absolute G error in the entire sample comes from an ineligible condition. This rescore uses the same trajectories.
- The [run index](runs.csv), raw arrays and [aggregate scores](aggregate.csv) preserve the original conditions. Each primary window has 29 successes and 15 failures across 44 individual tests. Aggregate existential tests are separate. A qualified example suffices for those tests and leaves missing cases open. The starts are correlated, so these counts do not represent population probabilities.

These results concern a finite-time first-order response for the selected removal profiles and restarts at 1720 in V1 case 9. Other original phases were not rerun. Seven strengths cannot identify a unique continuous threshold. Local gain cannot decide long-term chaos or permanent stability.
