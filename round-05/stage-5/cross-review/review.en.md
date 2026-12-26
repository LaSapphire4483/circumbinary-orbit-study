# When do nearby circumbinary orbits diverge?

Round 5, Stage 5 · 26 December 2026, Perth · [中文](review.zh.md) · [Reproduction](README.md) · [Neon](../neon/report.en.md) · [Codex](../codex/report.en.md)

**Both independent analyses find substantially faster growth of small perturbations late in phase 7.** Denser sampling also reveals a pre-unlock threshold crossing in the one shadow pair that appeared to miss it. The strength of the evidence for persistence depends on the required duration and on the time reserved before unlock. The exact growth rate, the attribution of its scatter and the causal role of the 11∶2 resonance remain uncertain.

Phase 7 is one initial phase of a planet orbiting a contracting binary with an outer companion. Moving the planet's initial x coordinate by about 15 metres in either direction produces two free shadow trajectories. Comparing positions at the same instant tests separation in space. Comparing radii at the same azimuth relative to the companion probes changes in the orbital profile, including its orientation.

## 1　Independent results before exchange

The [assignment](../../../TASK-05-05.en.md) called for an audit of earlier claims and a phase 7 test. The local Codex seal records 13:19:38 (34b74b0). Neon's preregistration and final commits record 13:31:39 (953de4c) and 14:09:40 (d71eefd), all Perth time. Both analyses used the public Stage 4 baseline. The two Neon lists verified 14 and 70 entries respectively, and the Codex list verified 80. These checks establish file integrity. The clock analysis, leave-one-out tests and dense replays below took place after exchange.

Positions and velocities were scaled by the reference radius of about 0.30 AU and the corresponding circular speed. An initial x tangent vector gives the change in log stretch divided by elapsed time. The table uses inverse millennia. Regular phase shear can yield a positive finite-time rate.

|System or subset|Years 12,088–18,968|Years 19,061–23,245|Full run|
|---|---:|---:|---:|
|Analytic Kepler|0.0731|0.0343|0.648|
|Static four-body, Neon / Codex|0.0645 / 0.0638|0.0590 / 0.0599|0.653 / 0.653|
|Neon, four methods at the nominal start|1.001–2.350|8.013–11.867|2.617–3.423|
|Codex, two step sizes at the same start|2.002–2.014|9.557–13.091|2.979–3.560|
|Neon, all 14 including perturbed starts|0.911–2.350|6.497–15.538|2.265–3.721|

![Growth at the same nominal start](growth.en.png)

Using archived log stretches, the minimum ratios to the larger of the two controls in each window are **12.46 and 110.21** for Neon and **27.38 and 159.56** for Codex. Both exceed the Neon thresholds of 10 and 100. The 14 runs comprise four nearby starts by three solver settings plus two tighter-tolerance checks, all for one system. The late window includes post-unlock evolution. Even at the nominal start, the range divided by the mean across six configurations reaches **48.6%** in that window. [Rates, durations and log increments](growth.csv)

**Direct subtraction is a serious source of error.** Original A2 and Codex P4 both failed. Subtracting two separately propagated nearby orbits inflated the full Kepler rate by factors of 13–104. Codex propagated the finite displacement directly with a nonlinear, cancellation-resistant force difference. The largest discrepancy from a 60-digit Kepler recomputation was 1.50×10⁻¹¹ per year. On phase 7, the x-only amplitude and cadence differences fell below 0.23% and 0.22%. All four P4 retests passed. Neon's first-order variational approach probes the infinitesimal limit. Original scores stand. [Comparison](offset_comparison.csv) · [High precision](../codex/results/analytic_reset.csv)

## 2　How much scatter comes from the initial state?

Section 2 of [Neon's report](../neon/report.en.md) gives 20% thresholds for the old A2 and A3. The [Stage 4 preregistration](../../stage-4/neon/preregistration.en.md) used a control comparison for A1, 25% each for A2, and either a three-way spread below 35% or an IAS15 to half-step WHFast difference below 25% for A3. Recomputing the original variational A3 gives **55.01% and 53.26%**, both failing. Only the later tighter IAS15 run gives **20.39% and 17.37%**. With the original medians over other factors, finite-difference amplitude and cadence spreads for the three moving configurations were 90.4%–132.1% and 60.7%–101.0%. Neon's conditional summaries held cadence fixed and also included controls.

In the new 4×3 matrix the ratio of within-method scatter across starts to within-start scatter across methods was **0.014** early, **0.661** in the first target window, **1.454** late and **1.331** overall. Starting conditions matter late. The descriptive shares of late sums of squares were 59.9% for starts, 4.6% for methods and 35.6% for their interaction. One run per cell leaves interaction and residual discrepancies inseparable. The 4.6% measures differences between method averages only.

- Dropping one start at a time gives late ratios of 1.083–1.601. Dropping the +2×10⁻¹⁰ AU row lowers the overall ratio to **0.829**. Both IAS15 tolerance differences fit the pooled within-method range across all three methods. Restricting the reference to default IAS15 alone, the nominal full-run tolerance difference of 0.000444 per year exceeds the largest initial-state difference of 0.000401.
- At the nominal start, both WHFast late x rates at six-segment cadence agree closely across stages. The corresponding IAS15 rates changed from 19.58 to 9.79 and 11.50 to 8.01 per millennium at the same nominal tolerances. The probe sets changed between stages. Stage 5 also used an extra probe at zero offset. The cause remains uncertain. Hold the probe set and forcing schedule fixed in the next test.

[Decomposition](variance.csv) · [Sensitivity](sensitivity.csv) · [Cross-stage comparison](across_stages.csv)

## 3　Why R1 remains failed

1. **Clock diagnostic.** Comparing the WHFast Kepler control to the prescribed event times gives a six-checkpoint maximum log error of 2.6685×10⁻⁴, above 10⁻⁴. Two successive binary64 half-step clock additions reproduce every one of the 250 stored times. Using the stored times still leaves a maximum of 1.53×10⁻⁴ at the six checkpoints. Comparing to the recovered integer step count times the step size gives **6.38×10⁻⁸** at those six and **7.87×10⁻⁸** over all 250. Both target overshoot and accumulated clock rounding matter. This test applies only to the unforced two-body control. [Clock](clock.csv)
2. **Incomplete reset test.** [R1](../neon/preregistration.en.md) specified segments 780–1,224. The [chunk wrapper](../neon/src/run_s5_part2_chunked.py) reconstructs missing IAS15 endpoints by interpolation around lines 68–81. The final gate around lines 390–404 uses 780–1,230 and skips the WHFast Kepler row. The three interpolated comparisons differ by 1.93%, 1.99% and 4.05%, exceeding 1%. Interpolation itself can cause that difference. On the alternate grid the maximum over all seven dual-cadence runs is only 1.03×10⁻⁷. Record the exact partial stretch at 1,224 before scoring the planned test. [Reset audit](resets.csv)

Deferring the phase 0 and 15 IAS15 runs was appropriate. The [log](../neon/data/run_log_r5s5.json) also records 27.24 minutes against a 26-minute budget. Codex met its own extension rules. For both phases, two resolutions and two signs, all eight cases showed position separation before profile divergence, with lags of 2,247–5,269 years. The harmonic fits and three consecutive five-segment groups use a different criterion. IAS15 verification is outstanding. [Extension](extensions.csv)

## 4　Orbital profiles before unlock

The original inertial 20-year eccentricity-vector test B1 passed 4/6 cases and its 5-year counterpart passed 5/6. The B2 geometry test passed 2/6. Withholding scheduled contraction from short copies altered the measurements. At year 20,998 for the positive WHFast shadow, the relative changes in eccentricity-vector difference were 14.071% and 14.066% for Neon and Codex. The respective inertial radial changes were 10.241% and 10.239%. The audited binary B1 and B2 verdicts were unchanged. [Matched copies](matched_copies.csv) · [Kick effect](kick_effect_percent.csv)

The revised diagnostic averages radii over complete revolutions at fixed azimuths in the companion frame within each 20-year window, then divides the RMS profile difference by the reference radius. Recomputing Neon's stored profiles confirms **3/4 pairs with at least one pre-unlock hit** at 1%. The code checks the maximum. Across all stored static checkpoints the maximum is 0.0000985%. The reported 0.0000227% uses an early automatic cutoff. The control remains far below 1%.

**Exploratory replays after exchange.** Shared numeric fields of the six free histories match at all 1,501 segment boundaries across stages. Using the complete Stage 4 velocities, the [follow-up](follow-up.md) restarted 20-year copies about every 15.5 years from year 17,496. Each window ended before the earlier unlock of the pair. Both step sizes agreed on all 932 threshold classifications. At the 32 common Neon checkpoints every classification agreed, with a maximum difference of 0.000043 percentage points. Times below are window starts. The first detection in this search need not be the physical onset.

|Archive and sign|Sparse hits before unlock|First dense hit|First of three hits two segments apart|First of five consecutive hits|Unlock|
|---|---:|---:|---:|---:|---:|
|WHFast +|4|17,790|18,410|18,410|21,091|
|WHFast −|1|20,580|20,998|None|21,091|
|IAS15 +|2|20,099|20,673|20,673|21,184|
|IAS15 −|0|20,828|21,029|21,029|21,122|

![Negative shadow](last-windows.en.png)

The negative IAS15 shadow reached 1.18% near year 20,828, then fell to 0.54% at 20,998. From 21,029 onward, five windows reached **1.87%, 3.66%, 6.97%, 12.94% and 21.62%**. The last ended only 11 years before unlock. A second implementation in relative coordinates, using adaptive DOP853 on 14 selected negative-shadow windows, agreed on every classification. The greatest difference was 0.00015 percentage points.

Three non-overlapping 20-year windows with starts about 31 years apart passed in all four pairs. Requiring both intervening windows gives 3/4, as the negative WHFast pair briefly dropped to 0.068%. Reserving an extra 15.5 years before unlock reduces either repeated criterion to 2/4. Even a 100-year margin leaves 4/4 with at least one hit. These short restarts reuse the archived trajectories and overlapping windows. They do not yield independent trials or revised preregistered verdicts.

[Original events](events.csv) · [Dense](dense_events.csv) · [Margins](margins.csv) · [DOP853](dop853.csv)

## 5　Causality and priorities

Year 12,000 remains a window boundary. Three smoothing choices give outer-minus-inner timing differences of −41.7, +8.3 and −100 years. The evidence supports neither fixed ordering nor equal growth exponents. Strong finite-time sensitivity is consistent with chaos. Long-term escape and a causal role for 11∶2 remain open.

First complete R1 with the same probe set. Freeze the persistence and buffer definitions before a native IAS15 check of the negative shadow at segments 1,344 and 1,355–1,361. Then extend to 0 and 15. The frequency condition in section 6.2 of Neon's report needs a correction. With θ = 2(ϖ_p − λ_out), the mean apsidal precession at lock is approximately the outer mean motion. The report retains an extra factor of two on the left. Verify the velocity dependence of an osculating-element intervention along with sidebands, secular drift and a sham intervention. Neither team ran the causal intervention or the reserved blind cases.
