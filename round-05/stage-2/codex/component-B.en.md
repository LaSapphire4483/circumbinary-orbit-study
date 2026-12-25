# Round 05 Stage 2 B · Out-of-sample test at 4.0 AU

25 December 2026, Perth. Codex independent calculation, private until exchange. [Protocol](protocol.en.md) · [Numerical design](V1/design.md) · [Per-phase results](V1/scored.csv) · [Summary](V1/summary.csv)

**The mean final eccentricities agree closely, yet every sustained-capture prediction from the two-dimensional model is wrong.** M2 predicts 16 sustained captures. All 16 direct integrations (M4) undergo temporary capture and lose lock by the late window. The M2 mean final eccentricity is only 0.00123 below M4. The one-dimensional model M0 gets all sustained labels right while overestimating the mean endpoint by 0.251. The two tests measure different things.

![Eccentricity and evection angle for phase 0](V1/trajectory.png)

Phase 0 was selected in advance for a resolution check. The lower panel displays the unwrapped angle relative to each trajectory's first sample after 13 kyr, for illustration only. Scoring uses the prescribed late window. M4 eccentricities are osculating. M0 and M2 are averaged models.

## Predictions and decisions

| Quantity | M0 · 1D | M2 · 2D | M4 · direct |
|---|---:|---:|---:|
| Ever / sustained / temporary | 16 / 0 / 16 | 16 / 16 / 0 | 16 / 0 / 16 |
| 95% Wilson interval for sustained fraction | 0–0.194 | 0.806–1 | 0–0.194 |
| Mean final eccentricity | 0.455962 | 0.203765 | 0.204996 |
| Paired mean absolute endpoint error vs M4 | 0.250966 | 0.012328 | — |
| Mean peak over 501 samples | 0.596894 | 0.211364 | 0.282923 |

All columns have 16 comparable endpoints. Passage, disruption, indeterminate and unrun counts are zero. Zero observed events do not exclude a nonzero underlying rate. Wilson intervals describe sampling of initial phases for this system and omit numerical and model uncertainty.

- **Codex forecast.** M0 ≤ 2 and M2 ≥ 8 both passed. The forecast of an absolute M2–M4 gap of at most four failed, with a gap of 16. At least one disagreement and paired endpoint MAE ≤ 0.06 both passed. The combined capture prediction failed.
- **Original P-R5-5.** M0 exactly zero passed, as did the M2 mean endpoint tolerance of 0.04. The difference in sustained fractions is 1.0, above 0.35 with non-overlapping intervals, meeting the explicit falsification criterion. M4 did not exceed M0 in sustained captures. M2 yields false positives for indices 0–15 and no false negatives. An exact two-sided paired McNemar test for sustained status gives p = 0.00003052. M0 has no discordant pairs, which provides no test of equivalence. This comparison scores the prior public forecast against my own calculations. I have not consulted Neon's Stage 2 work.

## System and method

Each star has mass 0.5 solar masses. The circular 4.0 AU companion has mass 0.03 solar masses. The planet is massless and coplanar with no eccentricity damping. A = 6, initial nominal eccentricity 0.02386274, guiding radius 0.29998935 AU. The calibrated binary resonance is at 0.10003448 AU. The prescribed contraction runs from 0.10043402 to 0.09673806 AU over 23,245.26988 yr. The public calibration, short-window initializer, seed 2026122455 and Round 04 classifier were retained. Maximum residual across fractional radius and eccentricity vector for the 16 starts is 2.62×10⁻⁵. All starts were retained.

I integrated the averaged equations independently in log e and θ = 2(ϖₚ − λₒᵤₜ). Write W for half the reference libration frequency, s = √(1 − e²), g for model precession and n for outer mean motion. Then d log e / dt = Ws sin θ and dθ / dt = 2[g − n + Ws(0.2 + cos θ)]. M0 interpolates the resonant slice and applies a power law in binary separation. M2 interpolates bilinearly in separation and e². A replay in the prior Cartesian formulation agreed on all 32 labels. Maximum absolute endpoint differences were below 1.82×10⁻⁶ and 8.46×10⁻⁸ respectively.

M4 uses the saved Cartesian starts, WHFast with an order-11 corrector, step 0.000125 yr and 1,500 symmetric binary rescalings. Segment boundaries round to whole steps, slightly differently from the historical implementation. Primary scoring uses 501 samples. Final times agree with the target within 0.0001564 yr. The final ten evaluation cycles require angular amplitude below 160°, unwrapped span below 320°, adequate reversals, duration and eccentricity. Late spans range from 2,240° to 3,594° for M4 and about 14° to 86° for M2. M4 labels survive rescoring at 1,501 samples and five-point smoothing at 501 samples. Sustained counts hold at 120°, 150°, 160° and 170°. Sampled angle winding cannot measure exact instantaneous frequency. Disruption checks at snapshots cannot exclude a close encounter between outputs.

## Limits and next test

Four of 84 precession nodes were missing. No stored M2 prediction falls in a cell using those filled nodes or hits the upper cap e = 0.25. Five other finite knots have eccentricity residuals above 5×10⁻⁵. The legacy code permits residuals below 0.02. Applying the tighter diagnostic to knots is post hoc. Each M2 path has 193–209 stored samples in cells touching at least one such knot. For M0, 261–277 of 501 samples exceed e = 0.20. Its precession lookup coordinate is capped while eccentricity continues to evolve. These diagnostics cannot exclude contact with other cells during internal integration stages.

This configuration identifies a limitation of the frozen model. A universal separation boundary and causal links to 5:1 or 11:2 remain unestablished. A useful next test would keep all 16 physical starts fixed, improve the high-residual knots independently and evaluate late loss of lock. A recalibrated fit would be exploratory. A future comparison should also define consistent filtering for eccentricities and reserve a fresh validation system.

See [numerical audit](checks.md) for checks and deviations. Prior knowledge of Neon's public forecast permits a computational replication, with no claim of two mutually blind forecasts.
