# When the 10∶2 term changes perturbation cancellation

Round 5, Stage 21 · Comparison after both final seals · [中文](review.zh.md) · [Verification notes](README.md)

**Finding.** In the seven reference-phase tests the selected 10∶2 term chiefly changes how closely two nearly opposite responses match in length. A small change in the term can have a larger effect than full removal. With a different starting phase, the directions matter too. Even at a mean anomaly shift of −0.01°, the choice of initial perturbation can reverse the effect of removal on cancellation.

Both implementations agree on the near-cancellation and phase-projection classifications for **65 of 68** two-resolution comparisons in each primary observation. Three comparisons remain open, all at C128 · N with a −45° change in longitude of periapsis. One has conflicting guard outcomes and two fail the resolution test. The data cover about 309.94 years from segment 1720 of V1 history 9. The 2% threshold measures residual response. It does not test orbital stability.

![Seven strengths and direction controls. Line segments connect discrete samples only.](comparison.en.png)

## 1. Provenance and scope

The remote final manifest was confirmed before opening the material. The Codex ZIP matches the private Git snapshot file by file. See the [397-file inventory](inventory.csv), [manifest history](seals.csv) and [pinned revisions](README.md). All original evidence was kept unchanged.

|Checkpoint|Result|
|---|---|
|Neon A registration → A verdict → B registration → final|0d8dc70 → 2228b43 → 57338da → abde83b. Verified 4/4, 31/33, 4/4 and 192/192 respectively.|
|Codex final 75c24eb|203/203 verified from the independent root, including MANIFEST.sha256.|
|Interim limitation|Two Python bytecode caches listed in the A verdict seal never entered Git. The source scripts, scientific arrays and final manifest are complete. No replacement data are needed.|

We rescored the two teams' saved arrays, replayed selected native integrations, then compared the independent implementations. A replay tests reproducibility and adds no independent experimental vote. Further controls performed after the seals are identified separately.

## 2. A reproduces both counterexamples

**Within-path opposition and cross-path reversals answer distinct questions.** We projected the separately integrated explicit and orbital contributions E and P from Stage 20 directly. Both were obtained independently of their sum. The [736-row budget](A_budget.csv) spans both programs, four starts, two step counts, 23 observations and two paths. [Signs](A_sign.csv) account for grid spread and closure error. Across [800 comparisons](A_numeric.csv) each projection differs from Neon's rescore by less than 1.98×10⁻¹⁰. Maximum vector and scalar closure errors were about 5.31×10⁻⁶ and 6.14×10⁻⁶.

- At 1730, 1740, the final five segments and the full window, each program has 16 start–window combinations. Within either path all 16 have opposite E and P signs. Neither term dominates by a factor of two. Switching paths reverses both signs in only **10/16**. In the other six, E stays positive and P negative. They are both C128 providers in the final five and full windows and both N96 providers in the full window. At individual boundaries the four initial pairs vanish and 30/80 subsequent pairs reverse together.
- At C128 · C, 1740, path r=1, E≈−0.10598, P≈+0.11843 and their sum is about +0.01245. Projected cancellation 1−|E+P|/(|E|+|P|) is **94.453060% for Codex and 94.452454% for Neon**. C128 · N gives about 96.136%. Each program has 2/32 path observations below 99.9% in the four windows and 12/160 at noninitial boundaries. Single-channel vector cancellation near 99.979% and the two-channel orbital residual ρ₁ near 1.747% measure different quantities.
- Neon replayed C128 · C and N96 · N at both step counts with its original solver. All four two-path runs matched bit for bit. Recompiling the original kernel during review reproduced the stored boundary and dense arrays as well. We used hexadecimal α throughout to avoid parser-dependent last-bit changes.

**Bilingual Stage 20 corrections.** All [472 table values](A_tables.csv) round correctly. Each language now gives 0.0002614 in the three N96 · C trough entries, and 0.01608 and 0.01777 in the two C128 · C residual entries. We checked 40 changed lines, 81 relative links in the corrected reports and 14 script and registration digests over seven versions. The earlier C128 · N preflight value 1.048580944×10⁻¹⁰ failed the original 10⁻¹⁰ limit. The original 3/4 and revised 4/4 at 10⁻⁹ are both retained. See [code](corrections.py) and [checks](corrections.log).

**Still to correct.** Line 23 in both revised reports correctly states the increasing N96 A-length trend at 1740, but interchanges the providers' middle and final values. The [correct sequences](A_prose.csv) at retention, half and full removal are 37.956 → 39.416 → 64.651 for C and 37.956 → 39.414 → 64.650 for N. The English half-strength bound of 0.0174 and the Chinese three-strength bound of 0.0178 are rounded approximations. Values reach 0.01743891 and 0.01781546. Table tests do not cover these statements.

**Apsides.** The [40 event comparisons](A_apsides.csv) support the N96 · N 128k shallow trough 8.45 days after apoapsis, the peak 3.27 days before periapsis and the deepest trough 11.59 days before the next apoapsis, with a sweep of about 293.60°. Equal length to the deepest trough is a separate interval of about 41.39 days. At N96 · C 96k the native brackets still differ by one step, about 85 minutes, [94266,94267] versus [94267,94268]. At 32k, 184/247 interior troughs are closer to apoapsis and 247/248 peaks to periapsis. Restricting events to the interval between first and last radial extrema omits trough 66 and peaks 51 and 63831. This recovers 184/246 and 245/246 and explains the count discrepancy. Association with phase does not establish a unique cause.

## 3. Matching the B runs

C128 and N96 label numerical histories. C and N after the dot denote the provider of the initial state. Both programs independently advanced each start. We checked the bytes, α, orbital elements and zero-offset controls of all 16 starts and the 136-row plan. Each team reused 20 authorized arrays by hash and integrated 116 new rows. We read all 272 state, variational matrix M and independent column D records. [Recomputed observables](B_raw.csv) and [pairs](B_pairs.csv) cover available boundaries. Each segment contributes 256 right endpoints. The primary tests are the 1740 boundary and 1,280 points in (1735,1740]. Secondary tests use 1730 and all 5,120 points in (1720,1740]. Stack vectors before taking ratios, with RMS lengths for windows.

- Each segment lasts 15.496846586151104 years with 96,000 or 128,000 steps. Checks included 200+400 ephemeris blocks, two seams, 336+528 probes, stagewise half-cosine schedules, full L20 canonical derivatives, final-update Kahan compensation and reset at each segment start. The selected 11∶2 term stays removed. The selected 10∶2 removal fraction λ ramps in over 1720.45–1720.55. The solvers are fixed-step DOP853 and Neon RK8. Guards require finite prograde motion, 0<a<5 AU, e≤0.44 and binary separation/(2a)≤0.21.
- A=√(1−α²)Mt propagates the tangent to the initial constant-semimajor-axis surface. B=αMn propagates its normal. With lengths a₁ and b₁, q=ln(a₁/b₁), ρ=‖A+B‖/(a₁+b₁) and G=‖D‖. Near cancellation requires ρ≤2%. Separately, check whether both squared Kepler phase projections reach 0.90. Squaring loses the direction sign.
- Require denominators above 10⁻¹², relative D versus Mv error ≤0.01, relative D spread versus 128k ≤0.10, and identical classifications across resolutions. Signed contrasts of q and ρ must have matching signs and magnitude at 128k greater than both 10⁻⁶ and five times the grid spread. Examples use Codex 128k with both grids required for primary decisions. Differences between programs are stated separately.
- In each of the four observations there are 65 eligible pairs, one censored and two numerically invalid. In eligible primary comparisons, absolute differences in q and ρ are below 4.55×10⁻⁷ and 1.90×10⁻⁷. Relative G differences are below 7.78×10⁻⁵. Maximum D disagreement relative to Codex is about 7.77×10⁻⁵ at 128k and 5.00×10⁻⁴ at 96k. The [3,028 derived-value checks](B_derived_audit.csv) include 20 ineligible diagnostics. The largest difference scaled by one plus absolute value is below 6.64×10⁻¹³. We also checked rounding of 680 indexed values and 200 indexed links. This does not validate all prose claims.

## 4. B1 Strength, curvature and timing

Final-five residuals for the N starts are percentages. Both programs give the same rounded values below. The C starts give the same primary threshold sequence. Comparisons hold history, start, observation, removal and step count fixed.

|History|Retained|1/32|1/8|1/4|1/2|3/4|Removed|
|---|---:|---:|---:|---:|---:|---:|---:|
|C128|1.143|1.489|3.589|2.131|1.744|1.800|1.782|
|N96|1.026|2.226|5.326|12.074|11.308|12.476|13.304|

**Thresholds.** In both primary observations, C128 leaves the 2% band between 1/32 and 1/8 and returns between 1/4 and 1/2. At 1/32 q is negative although both endpoints are positive. N96 leaves between 0 and 1/32, with a dip in residual from 1/4 to 1/2. At 1730 C128 returns earlier, between 1/8 and 1/4, and N96 leaves between 1/32 and 1/8. In the full window the N96 C start leaves between 1/32 and 1/8 and the N start between 0 and 1/32. No primary sample is exactly on the threshold. [Sample brackets](B_brackets.csv) leave the exact locations and number of continuous crossings open.

**Why the curves turn.** For departure δ from opposition, ρ²=tanh²(q/2)+[1−tanh²(q/2)]sin²(δ/2). Across the four reference starts, seven strengths and two primary observations, δ≤0.496°, both phase projections squared exceed 0.995 and the length imbalance term accounts for at least 99.43% of ρ². For N96 · N in the final five segments, retention to removal takes A from 50.882 to 51.420, B from 49.850 to 39.349 and G from 1.033 to 12.075. At the 1740 boundary both lengths increase. Their relative change explains the cancellation in both observations.

Let C(f)=f(1/2)−[f(0)+f(1)]/2. For each length define X=ln(midpoint length/arithmetic mean of endpoint lengths) and Y=ln(arithmetic mean/geometric mean). Then C(q)=(Xₐ−Xᵦ)+(Yₐ−Yᵦ). The first difference measures bending of actual lengths, the second the effect of taking logs. Δq is full removal minus retention.

|History · N start|Observation|Δq|C(q)|Length difference|Log difference|
|---|---|---:|---:|---:|---:|
|C128|1740|+0.012456|+0.003448|+0.001956|+0.001492|
|C128|Final five|+0.012775|+0.005622|+0.004644|+0.000978|
|N96|1740|+0.249419|+0.080383|+0.055329|+0.025054|
|N96|Final five|+0.247084|+0.082942|+0.089907|−0.006965|

Length shares are about 56.7%–56.8% for C128 and 68.8% for N96 at 1740. In the final five they reach 82.6%–82.7% and 108.4%. A share above 100% means the log term offsets some physical length curvature. For N96 · N the decomposition at 1730 is 0.023063 plus 0.034614, and in the full window 0.081662 minus 0.005224. The largest primary deviations from the endpoint line in q occur at 1/32 for C128 and 1/4 for N96. See [responses](B_response.csv) and [slopes, second differences and departures](B_derivatives.csv).

**Timing.** The early and late removal schedules sum to the full schedule with exposures of 10 and 9.5 segments. Set I=f(full removal)−f(early)−f(late)+f(retention). Neither program resolves interaction at 1730. Both resolve interaction in q and ρ at each boundary from 1731 to 1740. [Timing contrasts](B_time.csv) also cover each log length and gain.

- For C128 · N, I(q) is −0.007797 at 1740 and −0.008889 in the final five. For N96 · N it jumps from −0.278117 at 1739 to +0.646521 at 1740. Early, late and full changes from retention at 1740 are −0.39014, −0.00696 and +0.24942. Final-five I(q) is −0.046511 and full-window I(q) only +0.008227.
- For N96 · N under early removal at 1740, ρ is 68.17%, δ≈83.85° and direction accounts for about 92.9% of ρ². In the final five these become 16.37%, 4.69° and 6.1%. Length dominance in the seven-strength test need not extend to time-dependent removal. Interactions depend on the time partition and cannot uniquely assign physical causal shares.

## 5. B2 Phase and direction

At 1720, shift mean anomaly M or longitude of periapsis ϖ at fixed instantaneous semimajor axis, eccentricity and external ephemeris. Equal Δφ₁₀=10ΔM+2Δϖ allows different positions or outer angles. The table gives Δq from the 9° mean anomaly shift minus Δq from a same-sign 45° periapsis shift.

|History · N start|Inner angle change|1740|Final five|
|---|---:|---:|---:|
|C128|+90°|+0.09775|+0.15567|
|C128|−90°|Unresolved|Unresolved|
|N96|+90°|−0.10015|−0.03341|
|N96|−90°|+0.18635|−0.04104|

All three eligible comparisons resolve, excluding sufficiency of the starting inner angle. At C128 · N, adding 0.01° to M takes Δq at 1740 from +0.01246 to −0.08359. At N96 · N, transported ±0.01° starts retain positive Δq, positive midpoint excess and the inside/outside/outside threshold sequence. All seven eligible large shifts change at least one flag. For N96 · N with M−9° and retention, both final-five squared phase projections exceed 0.997 but δ≈179.95°, so the two responses point almost the same way. See [phases](B_phase.csv) and [signed shifts, equal-angle and direction contrasts](B_sensitivity.csv).

**The small-offset interpretation in Neon P-B2c needs qualification.** The primary test transports the direction with fixed α. The control reprojects the old Cartesian vector v₀ on the new normal using the same matrix for each trajectory. Mv₀ is reconstructed without a separate column. Both programs give 4 changes of the 2% flag at 1740 and 5 in the final five among 33 eligible nonzero-shift and strength combinations. The following N96 · N example uses M−0.01° in the final five segments.

|Perturbation|Retained|Half removed|Removed|Δq|
|---|---:|---:|---:|---:|
|Transported|0.848%|11.162%|13.197%|+0.24847|
|Original Cartesian direction|11.718%|1.581%|0.697%|+0.24701|

The two Δq values have the same sign, yet both Δρ and ΔG switch signs. This reversal also occurs at 1740. Agreement at small offsets depends on the observable. See [direction tests](B_direction.csv).

**After-seal follow-up.** On both sets of stored matrices, we swapped the tangential direction and normal weight separately in this example. The weight moves from α≈0.000502606 to β=v₀·n≈0.000648528, up 29.03%. Changing the weight alone adds ½ ln[(1−β²)/(1−α²)]−ln(β/α)≈−0.254898 to q at every strength. This constant cancels from Δq but shifts the distance to equal length. Changing only the weight takes final-five ρ from 11.843% down to 0.636%. Changing only the tangent still gives a rise from 0.975% to 13.251%. The [reconstructions](posthoc_weights.csv) and [components](posthoc_weight_changes.csv) reuse the same matrices. This follow-up and Codex's separate pre-seal exploratory optimum-weight calculation do not count as predictions independently made by both teams.

## 6. Numerical differences and limits

1. **Three open comparisons.** At C128 · N, ϖ−45° with retention, Codex 96k trips e>0.44 at 1726.654566 while 128k reaches 1740. Neon trips at 1726.698168 and 1727.270749. Post-seal substage localization gives e≈0.440030 and 0.440103. Attempt counts include the failed step. The last common complete boundary is 1726. D spread first exceeds 10% at samples 1721.433594 and 1721.625 for Codex and Neon respectively. Half and full removal finish, but relative grid spreads at 1740 are 402 and 1,190 for Codex, 3.81 and 1.85×10⁹ for Neon. All exceed 0.10. The four negative full-removal ρ contrast signs for this case in Neon's matched-angle table are unscorable. See [threshold times](B_peaks.csv) and [common stops](B_distances.csv). No single-grid substitution is made. These outcomes cannot establish physical escape or exponential chaos.
2. **Conditioning.** For C128 · N, M−9°, half removed, G at 1740 is about 2.91×10⁷. Peak matrix condition estimates reach 3.93×10¹⁸ for Codex and 3.80×10²⁰ for Neon, beyond reliable estimation in double precision. Peak absolute symplectic defects are about 2.89×10³ and 617 respectively. The measured direction passes, but accuracy of weak directions is open. See [quality](B_quality.csv). If the signed q and ρ test is extended to G, the N96 · N full-removal reference reconstruction control at 1734–1736 shows a small numerical discrepancy near 10⁻⁶. Codex is slightly negative and Neon unresolved. We draw no physical inference.
3. **Old and new programs.** All four Codex half-removal repeats and eight first-ten-segment prefixes [match the old arrays](B_repeat.csv) bitwise. Neon gives 0/4 and 0/8 bit matches across versions with relative D differences ≤2.94×10⁻¹⁰ and ≤6.93×10⁻¹¹. The largest half-removal absolute q change at 1740 is about 7.97×10⁻⁹. At N96 · N 1730, I(q) is zero for Codex and about −6.90×10⁻⁹ for Neon. After the seals, [18 selected Neon native replays](posthoc_native.csv) match all complete segments bitwise. They cover four old two-path runs, four new half-strength runs, eight prefixes and two guarded trajectories. Another [eight prefix controls](posthoc_guard_control.csv) using the same Stage 21 kernel match bitwise. The mismatch is specific to cross-version comparisons. There is no evidence of early switch leakage. We did not reintegrate all 272 rows.
4. **Preflight changes.** Applying Neon's initial absolute limits to [18 registered probes](B_probe.csv) gives one right-hand-side and five Jacobian errors above 10⁻¹⁴ and four symplectic errors above 10⁻¹³. The maxima are 2.84×10⁻¹⁴, 2.84×10⁻¹⁴ and 6.43×10⁻¹³. Version 2 fixed a column name and changed to normalized relative measures, which are ≤7.12×10⁻¹⁷, 1.65×10⁻¹⁶ and 2.34×10⁻¹⁶. Retain both decisions. The 48 independent fourth-order difference checks give a maximum relative error below 3.76×10⁻¹².
5. **Ephemeris endpoints.** Neon evaluated ep_double(256/256) at 20 measurement boundaries where the task specifies anchor high words. Individual position and momentum components differ by up to about 6.01×10⁻⁷ and 6.33×10⁻⁵. The binary center of mass differs by only 1.39×10⁻¹⁷ and 8.88×10⁻¹⁶. [Recomputing with anchors](B_projection.csv) changes the 1,072 projection diagnostics, including ineligible cases, by less than 1.01×10⁻¹⁵ with zero classification changes. This bounds only the checked measurements.

**Predictions.** Both teams' monotonicity and always-inside C128 expectations fail. Codex also missed N96 at 1/32 and underestimated the C128 timing interaction by predicting less than 10%. The N96 length term exceeds twice the absolute log term as Codex predicted. Neon's stricter 70% criterion fails at 1740. Early changes are larger in absolute value, but the predicted negative Neon interaction fails at N96 1740. Equal inner angle is insufficient, and direction can change a threshold decision. The 16 starts are highly related and counts give no population probabilities. Other original V1 histories, continuous strengths, long-term stability and unique resonance attribution remain outside these tests.
