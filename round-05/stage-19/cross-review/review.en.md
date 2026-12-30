# How two orbital responses cancel

**Round 5, Stage 19 · Post-seal cross-review**　Both programs find two responses pointing almost opposite ways. Changing their relative lengths leaves very different residuals. With the selected 10∶2 term removed, late cancellation falls from about 99% to about 87% for N96. C128 still clears 98%. These results cover one phase, two histories and about 310 years.

**30 December 2026, Perth**　V1, phase 9, segment boundaries 1720–1740. Each segment lasts about 15.49685 years. C128 and N96 denote two numerical histories up to 1500. C and N identify the providers of the states carried from 1500 to 1720, respectively Codex and Neon. Both programs used all four starts and both 96,000 and 128,000 steps per segment. These shared histories and grids do not constitute independent statistical samples.

## 1　What both integrations show

Resolve the handoff difference into t, tangent to the level set of the instantaneous osculating semimajor axis, and n, along its gradient. To first order only the latter alters that semimajor axis. Let A and B be the two weighted responses. A phase advance can nearly cancel a phase delay when the two have similar lengths.

The remaining fraction is ρ = ‖A+B‖ / (‖A‖+‖B‖). We call ρ ≤ 0.02 at least 98% cancellation. The table shows percentages **remaining**. Y retains the selected 10∶2 term and removes the selected 11∶2 term. Y−10 starts from the same canonical state and additionally tapers out the selected 10∶2 term. G is the norm of the independently propagated column along the original direction.

| History and provider | Y at 1740 | Y−10 at 1740 | Late Y | Late Y−10 | Gain factor at 1740 |
|---|---:|---:|---:|---:|---:|
| C128 · C | 1.124% | 1.747% | 1.139% | 1.777% | 2.53 |
| C128 · N | 1.128% | 1.751% | 1.143% | 1.782% | 2.53 |
| N96 · C | 0.892% | 13.283% | 0.813% | 13.093% | 22.60 |
| N96 · N | 1.105% | 13.494% | 1.026% | 13.304% | 18.53 |

These are representative 128k Codex values. Both codes and step counts agree on classifications. The late window stacks 1,280 signed right-endpoint vectors over (1735,1740]. The full window uses 5,120. The gain factor G(Y−10)/G(Y) differs from the ratio of ρ values.

- **Phase alignment comes first.** At 256 samples per segment the first joint 90% projection-energy threshold occurs at 1720.0078125 for every Y start. C128 first reaches 98% cancellation at 1720.9375 and stays within the threshold from 1723.625 through the last sample after several exits. N96 first qualifies at 1725.53125 and 1725.25 for C and N respectively. Each briefly exits once.
- **Length matching sets the residual.** At the endpoint and in the late stack for Y both phase fractions reach at least 99.77%. Deviations from antiparallel are at most 0.070°. Squared length mismatch accounts for at least 99.43% of squared net response. In late N96 · C the two lengths change from 50.88 and 50.06 to 51.42 and 39.52. Both phase shares remain above 99%. Late gains rise by factors of 14.51 for C and 11.69 for N.
- **The window matters.** For full-window Y, N96 length shares fall to 34.6% and 49.9%. The isolated Kepler control reaches at least 98.48% tangent projection energy at 1740 and late, while ρ exceeds 99.95%. A shared axis alone is insufficient.
- **The intervention changes the path.** At 1740 the two models differ by 2.35–2.55 in normalized state distance and 1.61–2.04 in relative tangent-map norm. The selected term matters here. Its direct influence remains entangled with the effect of taking a different trajectory. This does not establish a unique driver, an exact isofrequency surface, long-term chaos or permanent stability.

[Geometry](B_geometry.csv) · [Paired intervention](B_intervention.csv) · [Matched programs](B_matches.csv) · [Timing and occupancy](B_timing.csv) · [Complete episodes](B_episodes.csv)

## 2　The factor of 2.13 at 1730

**The old discrepancy reproduces. The disputed case fails its finite-difference tests.** For N96, C start, 128k, signed offsets 10⁻⁷, subtracting the two trajectories and dividing by their actual initial separation h gives G = 0.000935687 for Codex and 0.001990039 for Neon. Their ratio is 2.12682. Midpoint ratios are 0.9365 and 0.5547, both above 0.10. Across two grids and two offsets the max/min factors are 13.068 and 1.351, both above 1.10. Changing the midpoint arithmetic order changes the ratio by at most 2.14×10⁻⁶ and flips no gate.

| Same sample at 1730 | Codex | Neon |
|---|---:|---:|
| Independent column, theoretical direction | 0.00189244 | 0.00189244 |
| M applied to realized direction, 10⁻⁷ | 0.00191919 | 0.00191929 |
| Old finite difference, 10⁻⁷ | 0.00093569 | 0.00199004 |
| M applied to realized direction, 10⁻⁸ | ≈0.002115 | ≈0.002115 |
| Old finite difference, 10⁻⁸ | 0.003960 | 0.002160 |
| Actual handoff gap gain | 0.047356 | 0.047362 |

Two lengths near 21.3932 and 21.3913 almost cancel. This small remainder is sensitive to input rounding and arithmetic. The new columns differ by less than 4.4×10⁻⁷ in relative vector norm across programs. Initial direction rounding shifts gain by about 1.4% and 11.8% at the two offsets. The large midpoint ratios alone cannot partition finite-amplitude nonlinearity, subtraction loss and accumulated integration error. The local column still misses the actual finite handoff vector by about 96% in relative norm in each program. Resonance loss would require separate angular evidence.

For N96 · N at 1730 only Neon passes the old four-cell stability test. Both miss 20% closure. At 1740 and over the full RMS window both providers and programs pass both tests. The archived-state rescore covers 144 rows, 36 gates and 32 sampled troughs with neighbors. Neon reported a bitwise 20/20 native replay. A fresh replay of its old code matched all four baselines and sixteen signed trajectories.

**Single-team addition.** Codex ran twenty extended-precision finite paths through 1731 after freezing the primary analysis. All 24 comparisons moved closer to the realized-direction derivative. At the disputed sample the gain is about 0.00191885 and the vector gap about 3.45×10⁻⁷. C still fails with a spread of 1.10188 and maximum midpoint ratio of 0.669. N passes. Coefficients and ephemerides remained in double precision. This sensitivity check cannot establish independent replication or absolute solution error.

[Old states](A_rescore.csv) · [Gates and closure](A_gates.csv) · [Old minima](A_troughs.csv) · [Finite and linear responses](B_decomp.csv) · [Extended precision](posthoc_wide.csv)

## 3　What locates the minimum

Both programs and grids select the same primary samples at each of 64, 256, 1280 and 6400 samples per segment. The finest spacing is about 0.884 days. N96 · C bottoms at 1729.981875 with G ≈ 0.00026167, flanked by 1729.98171875 and 1729.98203125. N96 · N bottoms at 1729.2653125 with G ≈ 0.00030415, flanked by 1729.26515625 and 1729.26546875. These minima are 11.10 years apart. N refutes the Codex prediction that both would be within 0.25 segment of 1730. Neither is censored. The samples establish no continuous zero.

![Independent columns and decomposition near each minimum. The figure uses Codex 128k arrays. Both grids and programs were checked.](figures/valleys.en.png)

**Secondary troughs depend on the rule.** Using every strict local minimum gives 1729.9896875 and 1729.25796875 for the runners-up. Neon requires at least 0.02 segment of separation from the deepest one and obtains 1729.9615625 and 1729.23703125. Both data sets agree under each common rule.

**Post-seal diagnostic.** On the 6400 grid the difference in lengths changes sign between the lowest sample and its successor for C. For N the equality bracket spans 1729.25796875–1729.258125, about 40.68–41.57 days before the lowest sample. At equal length, angular mismatch can still leave a residual. Both quantities matter.

[Four cadences](B_dips.csv) · [Grid tests](B_cadences.csv) · [Equal-length brackets](posthoc_minima.csv)

## 4　Can the first five segments predict the last five?

Let T=Mt and N=Mn for normalized variational matrix M. Hold the tangent coefficient at one. The original normal weight is c₀=α/√(1−α²). Fit c★=−Σ(T·N)/Σ‖N‖² on the 1280 right endpoints in (1720,1725] only. Freeze it and evaluate R(c) = RMS(T+cN)/RMS(T) in the late window, using a 0.05 threshold. This is a time split on a previously observed period.

| History | Train Y → Y | Train Y−10 → Y−10 | Train Y → Y−10 | Late optimum before → after |
|---|---:|---:|---:|---:|
| C128 | 0.01774 | 0.00440 | 0.00489–0.00490 | 0.024956 → ≈0.025276 |
| N96 | 0.10378–0.10379 | 0.13012–0.13013 | ≈0.30003 | 0.000513 → 0.000657 |

Fitting directly to the late window supplies a retrospective lower bound only. It lowers R to about 0.0071 in N96 after the intervention. Both teams overpredicted transfer from the early window. Only C128 meets the Codex 5% weight agreement test. All Y starts meet Neon's wider 0.8–1.25 band. N96 refutes Neon's expectation that both histories would retain near cancellation and transfer after the switch. The Kepler tangent phase share also refutes Neon's below-90% prediction. The Codex prediction that at least one history loses cancellation holds. At the Y endpoint, flipping the sign or rotating the tangent increases gain by about 89–112 or 52–65 times respectively.

![Late weights giving at least 98% cancellation. Only the intervened N96 case excludes its original weight.](figures/weights.en.png)

**Post-seal derivation.** Solve ‖T+cN‖² ≤ 0.02²(‖T‖+c‖N‖)² for c≥0 on late stacked vectors. For the C start of N96 the allowed interval moves from about [0.000493, 0.000534] to [0.000631, 0.000683]. The original 0.000505 stays fixed. C128 retains 0.024394 in both intervals. This algebraic check on existing arrays contributes no new registered votes.

[Transfer and equal norms](B_splits.csv) · [Rule-by-rule results](votes.csv) · [Weight intervals](posthoc_interval.csv)

## 5　Corrections and protocol deviations

1. **Stage 18.** Both corrected reports match all 16 corresponding midpoint ratios at displayed precision. The eight changed values cover seven C128 directions and N96 flat. Both reports withdraw the 11∶2 attribution, correct N96 swap to 1.02, include full-grid upper limits of 25.53 and 64.84, specify 64 cells per amplitude and dense baseline peaks of 59.38° and 60.30°, and retain refuted parts of P-B1, P-B2 and P-B3. The reports have 24 relative links each, the errata five each. The originals are unchanged.
2. **Wording.** The corrected Chinese text still infers an isofrequency tilt from the 20.28 ratio on line 29 and claims exact inverse scaling on line 159. English lines 26 and 29 assume frequency conservation or infer a tilt. These claims need the qualifications stated later in the text. Only gains and cancellation are measured.
3. **Twenty rows with exchanged columns.** Neon's run_s19_a.py lines 235–236 interpret the first old Codex stats field as guard hits. The old driver.py line 51 stores steps, flags and peak eccentricity. Each path ran 1,920,000 or 2,560,000 steps with zero flags. A separate table supplies the correction.
4. **Stage 19 values and events.** Neon's section 3.2 says all estimates at 1740 agree within 0.1%. For its own N96 finite gains relative to its independent column, the largest difference is 0.1017% at 128k and 0.2745% across grids. The largest old Codex difference is 3.86%. The Neon intervention table uses ‖A+B‖ for direct gain. The eight factors differ from the independent-column convention by at most 0.0000183 and reproduce under their own definition. The C128 starts under Y−10 have 85 and 88 exits. Neon listed only the first 20 exit and re-entry times per row. All events were recovered. First-to-last span and sample count times spacing differ by one interval.
5. **Preregistration deviation.** All seven B manifests from d7375ac through ff429d5 verify against their respective files. The written registration and C kernel remained unchanged. The Python tests changed before production. The original local difference checks required <10⁻¹⁰ at three spacings. The finest two peaked at 1.08×10⁻¹⁰ and 1.27×10⁻⁹. The 20-segment Kepler matrix test required <10⁻¹¹ and achieved about 2.00×10⁻⁹ at 96k. The final runner used spacing-dependent bounds, changed 4096 to 96k, relaxed the Kepler bound to 10⁻⁸ and revised auxiliary pilot tolerances. Commit ff429d5 was recorded at 18:01:19 Perth, with production logged at 18:01:37. **The numerical findings satisfy the joint task criteria. Neon's B study requires a deviation disclosure under its original registration.** This history supplies no evidence of tuning the physical conclusion.

[Midpoints](A_midpoints.csv) · [Corrected telemetry](A_telemetry.csv) · [Threshold history](threshold_history.csv) · [Truncated event lists](truncated_events.csv) · [Gain conventions](gain_definition.csv)

## 6　Verification and scope

Fixed task 2340379, prior archive c3e0205, inputs 03c5ec7, Neon final fde00b6 and private Codex final 321d0b2. Neon's four manifests and all 97 Codex files and ZIP verified. The two grids use 200+400 ephemeris blocks, two high/low word seams and 336+528 probes. Each implementation reads the shared ephemeris at RK stages, uses high-word anchors at formal boundaries, takes full L20 canonical derivatives, applies terminal Kahan summation with segment resets and ramps over first-segment phase 0.45–0.55. The cosine arguments have slightly different floating-point operation order.

Codex used fixed DOP853. Neon's actual 13-stage tableau is of Fehlberg 7/8 form despite the Cooper–Verner registration label. Exact rational checks satisfy all 200 rooted-tree order conditions through order eight and fail order nine. At 84 matched states and weights, the largest relative Jacobian difference was below 6.84×10⁻¹⁵. This supports independent differentiation of the full right-hand side on the shared background.

Each program propagated 16 baseline trajectories and variational arrays through 35,840,000 steps in total, with a common cutoff at 1740. Eight Y trajectories each matched their prior baselines bit for bit. Extra samples nested exactly. Neon's regular kernel checks finiteness, semimajor axis and expansion domain at stages and full safety at stored samples. An augmented replay checked every RK stage with zero hits on all 16. Native replays of both teams' 16 new runs matched their own stored states, matrices and independent columns bit for bit.

The largest relative two-grid column difference in the two primary windows was below 2.36×10⁻⁹. The independent-column versus Mv gap was below 2.41×10⁻⁶. Maximum absolute symplectic defect across the output sequence was about 6.25×10⁻⁵ and condition number about 5×10¹⁰. Between programs the largest relative direct-column difference at 1740 and late was below 3.0×10⁻⁹ relative to Codex. All 384 matched epochs or windows agree on both phase and cancellation classifications. Shared inputs, shared background and finite grids limit independence. Cross-code separation cannot bound error to the true solution.

[Field tests](field.csv) · [Kepler replays](kepler_check.csv) · [Safety](B_guards.csv) · [Neon native replays](replay.csv) · [Codex native replays](self_replay.csv) · [Extra stage guards](extra_guard.csv) · [Table checks](audit_tables.csv)
