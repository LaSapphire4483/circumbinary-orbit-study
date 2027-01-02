# Round 5, Stage 22 cross-review

Perth, 2 January 2027 · Post-seal comparison · [中文](review.zh.md) · [Reproduction notes](README.md) · [Seals](seals.csv)

**Neon reproduced the reversal. Both independent calculations agree on all primary classifications. The gain ordering between the two C128 thresholds needs correction.** The crossings locate the sign changes. Which way the ordering goes depends on how removal affects the response normal to the constant-semimajor-axis surface. The interval test and eight extra integrations below were performed after both seals.

![Opposite gain ordering at two offsets](gain.en.png)

## 1  Scope and observables

For V1 history 9, segments 1720–1740 span about 309.94 years. The two N-supplied states j1 and j3 have C128 and N96 histories. Both were advanced at 96,000 and 128,000 steps per segment. Mean anomaly alone was offset by i/400 degrees for integer i from −4 to 4. The center and endpoints are controls. Six offsets per history were held out.

The specified 11∶2 harmonic stayed off. The selected 10∶2 term was retained or removed over 1720.45–1720.55 with a half-cosine ramp evaluated at every integrator stage. Differences are removal minus retention. Each integration propagated a reference orbit, a variational matrix M and four independent direction columns D. The columns share the reference orbit and local Jacobian.

Let n be the unit normal, t the transported tangent and u the normalized tangential projection of the original direction. T=(t,α) transports the original weight. W=(t,β) changes the weight alone. J=(u,α) changes only the tangent. F=(u,β) preserves the original Cartesian vector. For (d,h), A=√(1−h²)Md, B=hMn, q=ln(‖A‖/‖B‖), cancellation residual ρ=‖A+B‖/(‖A‖+‖B‖), gain G=‖D‖. A smaller ρ means stronger cancellation. The normalized gain contrast is (G₁−G₀)/(G₁+G₀).

The primary observations were the 1740 boundary and the final five segments (1735,1740]. Stack the 1,280 vectors before taking norms, and report RMS lengths. Segment 1730, the full 5,120 right endpoints and each segment boundary are reported separately. Neighboring offsets and overlapping windows preclude treating the scores as independent probabilities.

## 2  Verification of the earlier result

**Archival rescore.** Five tables regenerated from 272 Stage 21 records including previous references matched the archived bytes. For the three strengths, 8,704 rows matched A1 keys. The largest absolute ρ discrepancy on eligible rows was below 9.11×10⁻¹⁴. Another 34 single-resolution observations for retained j1_w− were beyond the matched cutoff. The 21 boundaries and two stacks give 23 unique observations. Both teams found the same changes across 2% when switching T to F.

- At 1740, 4 of 33 eligible nonzero offset–strength combinations changed class. These were all strengths at N96 −0.01° and retention at +0.01°.
- Over the last five segments 5 of 33 changed, adding retention at j1_mL+. [Classification](A_crossings.csv) · [Excluded tail](A_missing_windows.csv) · [Discrepancies](A_agreement.csv)

**Three evidence layers.** The table reconstructs N96 −0.01° over the final five segments from the original matrix. Neon replayed six runs. My separate replay with its unmodified Stage 21 kernel matched every boundary and dense sample of the orbit, M and original direct column at all three strengths and both step counts. Stage 22 then propagated all four columns directly for the two endpoint strengths. W, J and F at half removal remain matrix reconstructions.

|Direction|Retained|Half removed|Removed|
|---|---:|---:|---:|
|T transported|0.848%|11.162%|13.197%|
|W weight only|11.843%|1.604%|0.636%|
|J tangent only|0.975%|11.198%|13.251%|
|F fixed|11.718%|1.581%|0.697%|

β/α=1.2903303. For a fixed M, fixed unit tangent and positive weights, let x(h)=h/√(1−h²) and s=x(h)/x(α). Changing only the weight adds −ln s, approximately −0.25489834, to both q values. Δq stays fixed while the responses move relative to equal length. Δρ and ΔG can reverse. The weight change alone suffices here. [Four directions](A_four.csv) · [Native replays](matched_replays.csv)

**Corrections.** Line diffs for all four bilingual revisions match the originals and corrections. Stage 20 N96 lengths of A are 37.956 → 39.416 → 64.651 for source C and 37.956 → 39.414 → 64.650 for source N. Corrected C128 bounds are 0.01744 at half strength and 0.01782 overall. The Stage 21 P-B2c claim was narrowed and four invalid comparisons withdrawn. Two bytecode files were missing from an interim list, with 192/192 final items intact. Cross-version differences were at most 2.94×10⁻¹⁰ for half strength and 6.93×10⁻¹¹ for ten-segment prefixes. Eight same-version prefixes matched bitwise. Anchor high words changed the projections by at most 6.67×10⁻¹⁶ with no classification changes. The original absolute criteria failed on 1, 5 and 4 probes respectively. Each amended relative criterion passed 18/18.

**Guard time labels.** Section 2.2 gives Neon step ends. Section 2.3 uses midpoints for Neon and the step start for Codex. Earlier stage-by-stage localization gives 1726.698168 and 1727.270749 for Neon 96k and 128k, and 1726.654566 for Codex 96k. The failed steps within their segments were 67025, 34656 and 62839. Codex 128k completed. The retained arm has a common complete boundary at 1726. Half and full removal finished with excessive step-count discrepancies. These cases remain undecided, with no inference of escape or chaos. [Checks](A_corrections.csv) · [Guard brackets](guard_times.csv) · [Links](A_links.csv)

## 3  Independent integrations

Each team ran 72 trajectories for 161,280,000 steps to 1740 with no guard events. We compared 368,712 paired times including starts. All 24 Codex controls and 16 Neon Stage 21 controls matched their earlier states, M and T bitwise. Eight Neon zero-offset controls referenced the Stage 20 kernel. Their full-trace relative T discrepancy was at most 2.37×10⁻¹⁰. New values were retained. I reran both strengths and resolutions of j3_m3, j1_p1 and j1_p3 using the unmodified Neon kernel. All seven array hashes matched per run. The replay sample covered 12 of the 144 fresh trajectories.

The [common observer](B_four.csv) scored both raw archives and checked their published tables. Neon tabulates Δρ using D in the numerator and Codex uses A+B. Both conventions were checked. All 144 primary comparisons agreed on Δq, Δρ and gain signs, and all 288 band decisions agreed. None were unresolved. Maximum discrepancies were 5.47×10⁻⁸ for ρ, 5.04×10⁻⁸ for Δρ and below 6.06×10⁻⁹ for normalized gain contrast. Switching T to F changed 10 of 36 phase–strength classifications in each primary observation. The sign codes and factorial interaction decisions also matched across all 1,656 rows, including the zero differences at 1720.

|Final five segments, Δρ in percentage points|T|W|J|F|
|---|---:|---:|---:|---:|
|N96 −0.0075°|+12.330|−5.472|+12.276|−5.335|
|N96 −0.0050°|+12.313|+0.711|+12.276|+0.802|
|C128 +0.0075°|−0.017|+0.815|−0.015|+0.818|

- At N96 −0.0075°, F improves from 8.841% to 3.506% and stays outside the 2% band. The adjacent −0.005° case agrees in sign across directions. The pair gives a sampled bracket only.
- At C128 +0.0075°, F worsens from 1.082% to 1.900% while gain falls from 24.007 to 11.002. Both arms remain inside the band. At +0.0025° the T residual contrast is negative at 1740 and positive over the last five segments. At +0.01° the F gain contrast turns positive in the stack and remains negative at 1740.

**Numerical scope.** Verification covered the inputs, 200+400 ephemeris blocks, seams, 336+528 probes, L20 canonical derivatives, stage ramp, final Kahan update and segment resets, Kepler and zero-switch checks. Maximum primary column errors were below 5.65×10⁻⁶ and 7.48×10⁻⁷ for Codex and Neon. Primary resolution errors were below 4×10⁻⁹. Dense column peaks were about 0.003983 and 0.000309, below 0.01. Peak condition numbers approached 1.78×10¹¹. Dense normalized-coordinate symplectic defects peaked near 2.08×10⁻⁴ and 4.47×10⁻⁵. Neon's 4.91×10⁻⁶ covers boundaries and stacks, and 4.63×10¹⁰ covers endpoint conditioning. None of these quantities bounds true trajectory error. [Matched traces](B_raw_pairs.csv) · [Quality](B_quality.csv) · [Dense peaks](B_dense.csv) · [Agreement](B_agreement.csv)

## 4  Correction to the gain ordering

Section 5 of both Neon reports assigns G₁<G₀ to the interval between two distinct C128 roots. **The reverse holds in 16 of the 32 cases.** Across both primary observations and both tangents, gain falls inside the interval for −0.0075°, −0.005°, −0.0025° and 0°. It rises inside for all four positive offsets. At −0.01° there are four root-free cases with increased gain throughout the scan.

**Post-seal analytical check.** Let x₀=x(α), Uᵢ=Mᵢd and Vᵢ=Mᵢn, with i=0 for retention and 1 for removal. Use the same normalization and window in both arms. The squared gain difference has the sign of

    Q(s) = ‖U₁+s x₀ V₁‖² − ‖U₀+s x₀ V₀‖²

The denominator 1+(s x₀)² is positive. The leading coefficient is x₀²(‖V₁‖²−‖V₀‖²). Between two distinct real roots the sign is opposite to that coefficient. Stronger normal response means lower gain inside, and weaker normal response means higher gain inside. All 32 cases in each archive pass. The smallest absolute normalized change in the normal response exceeds 0.1137. This identity determines the sign given two roots. The dynamical origin of the normal response change remains open. [Per-case test](posthoc_order.csv)

**Eight additional integrations after sealing.** Two offsets × two strengths × two resolutions gave 17,920,000 steps. Three test weights on t and one interior weight on u were directly evolved per trajectory. Reference states and M matched the sealed archive bitwise, with column error below 3.69×10⁻⁶ and resolution discrepancy below 1.90×10⁻⁸. These s values were selected for the check and differ from the weights naturally produced by the phase offsets. They are excluded from the forecast scores.

|C128 final five, t|Equal-gain thresholds|Left, interior, right test s|Normalized contrast at 128k|
|---|---|---|---|
|−0.0025°|1.039575, 1.052883|1.0375, 1.04625, 1.055|+0.2853, −0.4512, +0.0638|
|+0.0025°|1.022807, 1.024799|1.0225, 1.02375, 1.025|−0.0281, +0.3110, −0.0524|

The interior signs agree for both tangents. [Extra runs](posthoc_signs.csv) · [Vectors and hashes](posthoc_direct.csv)

## 5  Boundaries, forecasting and limits

Of 288 primary equations per implementation, 108 have one root, 176 have two and 4 have none. This gives 284 equations with roots, 460 root entries and 920 direct substitutions per implementation across the two resolutions. The largest cross-program shift was below 8.01×10⁻⁸ at 128k and 1.17×10⁻⁷ at 96k, the resolution drift below 1.60×10⁻⁷ and the new substitution residual below 2.48×10⁻¹⁰. A uniform 401-point mesh initially missed close pairs in a single cell. Codex added vertex splitting before fresh scoring. Applying the coarse check to both archives reveals 29 misses each, two primary. Neon's 2,001-point check found both primary pairs. N96 residual and gain equalities lie between the two 2% bands and reverse order across windows. [Roots](B_roots.csv) · [Substitution](B_direct_substitution.csv) · [N96 gap](B_gap.csv)

**Frozen predictions.** Each team's archived zero-shift M, t and n with the new β reproduced every frozen value. The hit patterns, baseline scores and misses agree. Entries count correct signs out of six fresh offsets with the unchanged zero-shift sign baseline in parentheses. Gain uses normalized contrast.

|History|1740 residual|1740 gain|Final five residual|Final five gain|
|---|---:|---:|---:|---:|
|N96|6 (5)|6 (5)|6 (5)|6 (5)|
|C128|4 (4)|3 (3)|5 (5)|3 (3)|

For N96 the residual MAEs were 0.000262 and 0.000271, and gain MAEs were 0.00276 and 0.00183. For C128, gain MAEs were 0.596 and 0.523. All three positive held-out offsets gave wrong gain signs in both windows. At 1730 and over the full window, N96 scored 6/6 for each metric. C128 scored 5/6 for both residual tests and 4/6 and 3/6 for gain. Controls were excluded and no primary outcome was censored or unresolved.

Codex passed 24 of 26 correlated primary tests. In the final five segments the C128 residual score exceeded the forecast ceiling of 4/6, and all six new N96 transported-tangent root separations were 0.00767–0.00810, short of the registered 0.01 criterion. Neon's N96 separation and forecast predictions were supported. Its expectation of small weight effects in C128 needs qualification. [Scores](B_forecast_scores.csv) · [Cases](B_forecasts.csv)

**Other corrections.**

- Section 6, N96 −0.005° in the final five segments, sβ=1.14516745. W is 0.00038811 from the t gain boundary with contrast +0.002743. F is 0.00143062 from the u root with contrast +0.010140. The F sign forecast still hits. For C128 +0.01°, 1.007835 also belongs to t and W. The u root relevant to F is about 1.007776.
- Section 4, both primary observations at negative N96 offsets, the stated signed ratio (W−T)/(F−T) yields 100.78%–101.00% for Δρ and 100.53%–102.01% for normalized gain contrast. Opposing terms allow signed shares above 100%. A post-seal alternative using the sum of three absolute effects gives a minimum 81.65% for positive-offset Δρ. A 90% claim needs an explicit denominator. [Factorial effects](B_factorial.csv)
- Section 5, the first-root maximum t-to-u shift is about 0.002586, rising to 0.002802 when second roots are included. The primary analytic versus bracketed discrepancy is 2.96×10⁻¹². The broader 1.56×10⁻¹¹ comes from 1730. [Scope](B_release_scope.csv)
- Each new report contains four control characters in α or β notation. All 274 relative links resolve. Neon's full replay command can reuse existing arrays. A fresh run requires a separate empty output location. Sealed documents were left unchanged.

These results concern normalized linear perturbations on the specified trajectories. The most informative next test is why removal reverses the response normal to the constant-semimajor-axis surface between zero offset and +0.0025°. Discrete offsets cannot identify the continuous critical phase, establish permanent stability or chaos, or uniquely attribute the response to a whole resonance family.
