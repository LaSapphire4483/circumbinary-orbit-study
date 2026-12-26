# Measuring small perturbations reliably · Round 05 Stage 5, Codex

26 December 2026 Perth · Independent calculation · [中文](report.zh.md) · [Protocol](protocol.en.md) · [Reproduction](README.md)

**Two distinct issues affected Stage 4.** Roundoff can seriously inflate measured growth. Even on an integrable Kepler orbit, subtracting two absolute trajectories produced a rate over one hundred times the tangent result. Directly evolving finite offsets sharply reduced this anomaly. In the phase 7 four-body model late growth still far exceeds controls. Its value remains sensitive to integration settings.

## 1. Score the historical tests first

See the [dispute table](notes/evidence.md). The 60 archived Stage 4 probes with the original perturbation scales after fixing coincident starts were scored by the original program's aggregation over direction and the other factor. A2 amplitude spreads were 90.4%–132.1% and interval spreads were 60.7%–101.0%, above 25%. The prior review's 56%–148% estimates held each interval fixed. The original direct A1 failed because the regular control was contaminated. Variational A1 passed. The three-setting A3 range/mean was 55.0% and declined to 20.4% only after substituting the later, tighter IAS15. Preserve the original failures.

## 2. Vary how the perturbation is represented on a shared trajectory

The [code](src/deviation.c) propagates the reference, ordinary neighbors, finite offsets and tangent vectors under identical forcing and kicks using the Stage 4 sixth-order splitting. Reference, free shadows and massive bodies matched the original archives exactly at all 1,501 boundaries for every primary run. Initial offsets point along x. Positions and velocities are normalized by the target radius and circular speed. Tangents and reset probes measure growth. Free shadows at ±15 m stay separate.

Let r point from an attracting mass to the planet, with d the current finite offset. Define q=(2r·d+|d|²)/|r|² and u=√(1+q). Each mass contributes

$$
\Delta \mathbf a = \frac{Gm}{|\mathbf r|^3}
\left[\frac{q(1+u+u^2)}{(1+u)u^3}(\mathbf r+\mathbf d)-\mathbf d\right].
$$

The fraction equals 1−u⁻³. Evaluating the displayed form preserves the nonlinear terms and avoids subtracting nearly equal accelerations. Binary rescaling leaves massless planet offsets unchanged. Resets scale offsets while keeping their direction.

![Two representations compared with tangents](results/offsets.en.png)

|Test|Result|
|---|---|
|Q1 numerical checks|Maximum relative error across 800 random force differences against 65-digit arithmetic was 1.24×10⁻¹⁵. The full Kepler tangent rate differed from analytic propagation by about 2.7×10⁻¹²/yr. The full tangent rate changed by less than 4×10⁻¹¹/yr between one- and 32-segment resets in all four primary runs.|
|Q2 regular control|All four combinations reduced the absolute error below one tenth of ordinary subtraction error. Kepler tangent rate 0.000647889/yr, ordinary subtraction 0.00857–0.06753/yr, direct offset propagation 0.000631–0.000648/yr.|
|Q3 retests|For x alone on phase 7, both step sizes gave A2 amplitude differences below 0.23% and interval differences below 0.22%. With the original P4 amplitudes, intervals and windows, both resolutions pass both later windows using direct offsets. Maximum range/median 4.45%. Across all settings the largest full-rate relative difference between propagated finite offsets and tangents was under 2.64%. Original P4 still stands.|
|Q4 across methods|Both phase 7 resolutions and four Neon Stage 4 variation configurations exceeded five times the larger control and 0.0001/yr in both common windows. The later window was higher throughout. The six-setting full-run range/mean remains 58.0%.|

Windows use segment boundaries 780–1,224 and 1,230–1,500. Phase 7 rates span 0.00100–0.00217/yr and 0.00956–0.01958/yr. This supports finite-time instability. Growth on one reference varies with resolution and the scatter cannot be assigned entirely to physical differences. We retested x only. See the [correction](notes/correction.md) for the initial Q2 boolean count error and retained records. Q1 and Q4 governed extension.

## 3. Additional checks

- [60-digit Kepler propagation](results/analytic_reset.csv) solves Kepler's equation anew at each reset. All eight full rates agree with binary64 offset propagation to within about 1.5×10⁻¹¹/yr. The 32-segment 10⁻¹⁰ finite offset still gives a rate about 2.63% below its tangent equivalent. Persistence at high precision is consistent with finite-amplitude and nonlinear reset effects. Regular shear alone can produce positive finite-time growth.
- [20-year observational copies](results/burst.csv) start from late archived phase 7 boundaries and toggle scheduled kicks. Both step sizes give 4/6 B1 and 2/6 B2 before unlock with or without kicks, even when requiring the full window to precede unlock. The vector eccentricity discrepancy changes by up to about 0.00040. This tests only selected checkpoints with a common reconstruction solver.

## 4. Extension to phases 0 and 15

With Q1 and Q4 satisfied we ran four integrations with both unreset signs and the same contraction schedule. Neon entries in the figure come solely from the published Stage 4 original-step WHFast data.

![Comparison across phases](results/phases.en.png)

|Phase|Codex precursor rate per kyr|Late rate per kyr|Position-to-geometry lag|
|---|---:|---:|---:|
|0|1.143–1.331|9.511–10.338|2,247–3,409 yr|
|15|1.573–1.895|6.449–9.461|2,712–5,269 yr|

Across both resolutions and signs, all eight comparisons cross the sustained 0.1 AU position threshold before the 1% fitted matched-radius threshold. Central half windows preserve every event group. Requiring three consecutive groups of five segments gives a timing resolution near 77.5 yr. Dates remain sensitive. For example the negative phase 15 shadow reaches its geometry event at year 21,192 at coarse resolution and 17,240 at fine resolution. A universal date is unsupported. See [events](results/ext_events.csv) and [rates](results/ext_rates.csv).

Only three known phases of one model were tested. Different numerical settings and shadows sharing references are dependent. The phase 0 and 15 extensions here used the Codex split method only, with no new IAS15 runs. A separate accurate integrator and the full phase distribution remain to be checked. No precise onset at year 12,000 was established. U1–U3 remain untouched.

## 5. A falsifiable design for later work

Match initial states and forcing epochs and compare variational and direct-offset windowed growth before interpreting a single terminal separation. For 11:2, pair the full model, a reconstruction retaining all terms, a reweighted single resonance and a sham intervention on a comparably strong off-target term. Check the targeted frequency by projection on both orbital and binary phase. Monitor sidebands, mean precession and outer resonance location. If reconstruction fails to match the baseline or other interventions change growth similarly, attribution to 11:2 alone is unsupported. No such intervention was performed here.
