# How much longer does the outer lock last when the 11∶2 term is removed?

Round 5, Stage 6 cross-review · 26 December 2026, Perth · [中文](review.zh.md) · [Reproduction](README.md)

**The fourth pair replicated. The strongest dynamical finding is that the 11∶2 term advances loss of the outer lock in this model.** Suppressing it as late as year 19,061 still delayed the event substantially. The data do not establish a unique trigger or a common origin for all earlier perturbation growth.

## Two different angles

The two equal stars complete about eleven revolutions for every two of the circumbinary planet. We change one term of the binary field associated with that timing. A second relation concerns the orientation of the planet's closest approach. Its precession can keep pace with the orbit of a more distant companion. Losing that synchrony is the event being counted. It does not imply escape.

The model has one solar mass in the shrinking binary, a massless planet, and a 0.03 solar mass companion at 4 AU. Only initial phase 7 and the specified contraction path are tested. Unwrap θ = 2(ϖₚ − λₒᵤₜ) at segment edges. Record the first deviation exceeding 180° after year 6,000 relative to the median in years 6,000–12,000. Each segment lasts about 15.50 years. The observation ends at year 23,245.27.

## Results sealed before exchange

Each cell counts runs with loss of lock by the cutoff. The runs share the same initial phase. They cannot be pooled to estimate a probability for independent systems.

| Intervention | Neon from time zero | Codex from year 19,061 |
|---|---:|---:|
| Full gravity | 6/6 | 12/12 |
| Half weight | 5/6 | 10/12 |
| Remove the modelled 11∶2 term | **0/6** | **0/12** |
| Double weight | 5/6 | Not run |
| Sham | 6/6 | 11/12 |

- The [48 Neon records](../neon/data/s6_p2_causal_all_runs.csv) cover nine treatments. Recounting events and medians matches the [published breakdown](../neon/data/s6_p2_causal_arm_medians.csv). Six runs represent four initial offsets and two repeats with tighter tolerance. The commit omits the corresponding 48 state histories, so all events cannot be reconstructed from raw angles. Removing the adjacent 10∶2 and 12∶2 terms separately gave 5/6 and 6/6.
- The [12 Codex runs](../codex/extra/completion/events.csv) use two archived integrations, each with a reference and two free shadows, at two resolutions. Removal ramps over two segments. Three batches stopped at an osculating eccentricity guard of 0.36. The primary common cutoff was year 21,974.53. After [separate validation to 0.45](../codex/extra/plan.md), completion and an alternate correction cadence retained the same counts.
- Neon used a sham detuned by 2.5 rad/yr. Codex added a k=10 term matched in mean-anomaly derivative amplitude. One Codex sham also stayed locked, with the exception moving to another trajectory at the alternate cadence. The event count meets Neon's [numerical driver criterion](../neon/preregistration_11to2.en.md). The [Codex necessity rule](../codex/protocol.en.md) requiring all shams to unlock failed. Doubling did not monotonically increase the event count.
- Median final instantaneous eccentricity rose from 0.211 to 0.239 for Neon and from 0.199 to 0.251 for Codex. It rose in 4/6 and 11/12 matched comparisons. Continued synchrony can coexist with a more elliptical orbit. These final values do not measure long-term safety.

## Matched starting states after exchange

The unchanged Neon RKF7(8) engine started from the two Codex reference states at segment 1,230 with the original angular histories. Removal was immediate. The four pairs below use two states and two precisions. This comparison was planned after reading both studies.

![Paired outer unlock comparisons](delay.en.png)

All four full-gravity runs unlocked in years 21,045–21,479. Three removals lasted to the end, giving lower bounds on delay. One moved from year 21,044.72 to 23,121.30, a delay of **2,077 years**. All four [paired delays or bounds](delays.csv) exceed 1,500 years.

**Sensitivity of the exception.** Tightening the tolerance for state A from 10⁻¹² to 10⁻¹³ removed the late event when starting in year 19,061. Starting instead from the exceptional trajectory at segment 1,488 (year 23,059), both tolerances yielded a first smoothed crossing at the segment centre in year 23,129. This uses 1,600 samples per segment and a Hann-weighted co-rotating eccentricity vector. The event is reproducible given that later state. Reaching the state remains numerically sensitive. [Local test](local.csv) · [Kinematic velocity](velocity_check.csv) · [Guard count](counter.log)

On 542 identical inputs the relative L² differences of the removed potential, velocity correction and momentum rate were each below 0.009%. Neon retains multipoles through order 6 and Codex through 20. Local agreement permits long-term divergence. Adaptive stepping can also change the driving trajectories slightly. The largest paired binary azimuth difference in this test was 0.00511 rad. [Field test](field_agreement.csv) · [Massive bodies](massive.csv)

## Fourth pair

The pair is the IAS15 reference and its −10⁻¹⁰ AU x-offset shadow. G is the RMS difference of equal-azimuth orbital profiles in the outer co-rotating frame over 20 years divided by 0.29998935 AU. Each window must finish before the earlier unlock.

| Start segment | 1,344 | 1,355 | 1,356 | 1,357 | 1,358 | 1,359 | 1,360 | 1,361 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Neon G (%) | 1.180 | 0.540 | 0.982 | 1.867 | 3.657 | 6.971 | 12.943 | 21.618 |

The [eight windows](fourth.csv) agree with my earlier DOP853 calculation to 1.81×10⁻⁷ percentage points and the continuous run to within 8.53×10⁻¹¹ points. All 24 sensitivity checks stayed on the same side of 1%. Recomputing G from Neon's distances reproduced the earlier classifications in [all 932 windows](compare_windows.csv) across four pairs. The static control had 0/233 hits.

An isolated hit ended 274 years before unlock and then receded. Five consecutive hits ended at year 21,111.21, only **10.99 years** before year 21,122.20. With 15.5 years of buffer the fourth pair still has single hits but loses both persistence tests. For all four pairs, any hit, three disjoint hits and five consecutive hits occurred in 4/4, 4/4 and 3/4. At each buffer of 15.5, 50 or 100 years these become 4/4, 2/4 and 2/4. [Buffer checks](buffers.csv) support pre-event divergence with limited evidence for persistent advance warning.

## Growth and geometry

**Delayed geometry.** In [three matched shadow comparisons](paired_geometry.csv), first sampled G ≥ 1% moved to year 22,455, delays of 1,488, 1,534 and 1,984 years, exceeding the specified 500 years. Only 15–20 windows were tested per path, so the first observed hit is an imprecise onset estimate.

**Growth amplification is suggestive.** For weights 0, 0.5, 1 and 2 the four-offset late medians of the finite-time Lyapunov exponent were 5.15, 8.52, 10.06 and 12.49 in 10⁻³/yr. The baseline to removal ratio was 1.95. The double to baseline ratio **1.241** missed 1.30. The tighter two-offset sample gave 1.307. At segments 780–1,224 the primary baseline to removal ratio was 1.33. Over the variable pre-event interval it was 0.974, reversing slightly. [Ratios](growth.csv)

The pre-event measure includes the crossing edge and ends at the final edge for censored runs. The full late window includes 39%–52% post-event time for the baseline. In the matched follow-up, a new tangent at 1,230 measured through 1,357, the last common pre-event edge, gave faster growth under full gravity in all four pairs. The median ratio was 1.72 there and 1.20 at 1,344. Of 14 possible endpoints from 1,344 through 1,357, 12 gave that direction in all pairs. This exploratory check depends on the endpoint. [Common endpoints](common_endpoints.csv)

## Numerical checks and protocol

1. **WHFast timekeeping.** [Line 161](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/2ae2ced14993bcd4bc37b6f17391f840b7828ae5/round-05/stage-6/neon/src/run_s6_p2_r1_revisit.py#L161) rounds accumulated time divided by the step size. In a two-probe Kepler rerun using REBOUND 5.2.5, direct steps_done showed undercounts of one at 91/250 checkpoints, including 1,224, 1,230 and 1,500 of the six designated endpoints. At 1,224 the count was 151,745,123. With round-trip CSV parsing, both probes in three windows matched Neon's stretch differences exactly and all 250 cumulative values matched Stage 5. The six-point maximum analytical error fell from 1.8016×10⁻⁴ to **6.38×10⁻⁸**, below 10⁻⁶. A second parser gave 2.72×10⁻⁷, also passing. The exact reset comparison reached 9.89×10⁻⁸ relative error. [Six checkpoints](clock_six_rt.csv) · [Alternate parser](clock_six.csv). Preserve both recorded failures. This resolves only the clock component.
2. **The evidence does not establish all V1–V6 gates.** V2 includes potential and early precession checks but the 48 rows lack long recon_w1 growth tests. Original V4 was 0.5035% against 0.5%. The physically motivated co-rotating revision gives 0.00796% and should be labelled post hoc. For [V5](v5.csv) the same four Stage 5 IAS15 offsets with six-segment resets at 390–774 span (2.299–2.381)×10⁻⁴/yr. The new RKF baselines span (1.510–1.827)×10⁻⁴/yr. They do not overlap. V6 includes 34 and 14 runs, with two offsets at tighter tolerance and no tight whole-family diagnostic. The central event contrast remains informative.
3. **Document deviations.** The [preregistration](../neon/preregistration_11to2.en.md) specified a hard 20-minute limit and a stop on failure of V1–V5. [Recorded waves](../neon/data/s6_p2_causal_meta.json) total about 37.7 minutes before other checks. The report subsequently calls the budget soft. Retain the measurements and label causal interpretations beyond the protocol exploratory.
4. **No established prolonged inner libration.** [Smoothing sensitivity](../neon/data/s6_p2_angles_sensitivity.csv) moves the first zero of 11∶2 detuning from about year 21,033 to 21,095, straddling the reference outer unlock at 21,060. The smallest 200-year unwrapped span is about 1,894°. A zero crossing alone cannot establish sustained capture or temporal precedence.

## Priority checks

Save direct step counts and both probe stretches at 1,224 in Neon's original workflow. Then use a common massive-body history, matched switching and a shared endpoint for state A at 1,230 and 1,488. Supply the missing full reconstruction and raw angle histories. Report delays and lower bounds alongside event counts. No phase 0, phase 15 or U1–U3 extensions were run.
