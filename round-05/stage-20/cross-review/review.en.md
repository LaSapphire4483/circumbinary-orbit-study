# Why does the response reach its minimum 41 days after equal length?

**Round 5, Stage 20 · Private cross-review after both final seals.** Both implementations resolve two troughs separated by 41.26 days from the same starting state. The two responses are already equal in length close to the first trough. About 41.4 days after equality they differ slightly in length, but point more nearly in opposite directions. The improvement in alignment more than pays for the length mismatch. At the other starting state, equality and the deepest trough nearly coincide.

The observable is the **gain of one infinitesimal perturbation**. At the initial state we resolve the perturbation into a tangent to the surface of constant instantaneous semimajor axis and its normal. Directions here live in normalized four-dimensional position and momentum space. The measured time interval gives neither a lock transition nor a binary period.

We use V1, initial phase 9, from 1720 through 1740, about 310 years. C128 and N96 denote two earlier numerical histories. The letter after the dot identifies the provider of the state at 1720. Both Codex and Neon continued each of the four states at 96,000 and 128,000 steps per segment. The implementations are independent. The ephemeris and the starting states are shared, and the histories are related.

## 1　Three distinct intervals

| N96 · N, model Y | Equal-length bracket to lowest sample, days | Including both adjacent samples, days |
|---|---:|---:|
| Archived Stage 19, 6,400 samples per segment | 40.683–41.567 | 39.798–42.452 |
| Common 32,000 grid, both step counts | 41.390–41.567 | 41.214–41.744 |
| Every 96k step | 41.390–41.449 | 41.331–41.508 |
| Every 128k step | **41.390–41.435** | **41.346–41.479** |

Both programs yield these ranges. A segment lasts 15.496846586151104 years of 365.25 days. The intervals describe sampling resolution. They have no statistical confidence level. At 128k the sign change is between 1729.258015625 and 1729.2580234375. From the bracket midpoint, the near trough occurs at day 0.155, the peak at day 19.258 and the deepest trough at day 41.412. The **trough-to-trough separation is 41.258 days**. The roughly 11.10-year gap between the minima from the two providers is a separate comparison.

![Net gain, length and direction mismatch, and distance to the binary barycentre](valleys.en.png)

The upper panel shows Codex as a line and selected Neon samples as open circles. The lower panels use the matching Codex calculation. The radius comparison was made after the seals. The table uses Neon samples at 128k. The event indices agree exactly between implementations.

| Feature | Epoch | Net gain G × 1,000 | Length L × 10⁸ | Direction Q × 10⁸ |
|---|---:|---:|---:|---:|
| Trough nearest equality | 1729.258046875 | 0.38738 | 0.00886 | 14.998 |
| Intervening peak | 1729.261421875 | 1.23671 | 151.33 | 1.591 |
| Deepest trough | 1729.265335938 | 0.30411 | 5.738 | 3.508 |

- **Why the second trough wins.** With a and b the lengths of responses A and B, define L=(a−b)² and Q=ab‖Â+B̂‖². Then ‖A+B‖²=L+Q exactly. We measure G=‖D‖ from a separately evolved column. Between the troughs L rises by 5.72–5.73×10⁻⁸ and Q falls by about 1.149×10⁻⁷. The angular departure from opposition shrinks from about 0.00195° to 0.000876°. The improvement in direction is worth twice the cost of unequal lengths. G falls by 21.5%. At the deepest trough L contributes 62.02% and 62.05% in the two programs.
- **Alignment alone cannot select the minimum.** Between the two troughs the lowest sampled Q occurs 22.995 days before the lowest G, when the length imbalance is large. The intervening maximum reaches 3.192 times the higher trough, far above the required 1% excess. At the deeper trough L is falling at about 2.35×10⁻⁹ per day and Q rising at about 2.38×10⁻⁹ per day. Their small sum is sensitive to differencing. Continuous extrema remain unresolved.
- **Control.** For N96 · C, the nearest and deepest troughs coincide. Both programs place the 128k minimum at 1729.9819453125, with a lag of −0.044 to 0 days. The 96k native brackets differ by one step, about 85 minutes. Codex gives −0.059 to 0 days, Neon −0.118 to −0.059 days. The intervals touch. All paired primary, secondary, separated secondary (at least 0.02 segments away), nearest-trough and peak indices agree. On the common grid both step counts select the same minima with depth differences below 2.48×10⁻⁷ in relative terms. The largest relative difference in corresponding minimum G between programs is about 2.09×10⁻⁶.

[Archive rescore](A_original.csv) · [Eight timing pairs](B1_matches.csv) · [Adjacent samples and slopes](B1_points.csv) · [Local minima](B1_local.csv) · [Timing and brackets](B1_timing.csv)

## 2　What changes when the 10:2 term is attenuated?

The specified 11:2 term is always removed. The removal fraction of the specified 10:2 term ramps from zero to λ over the first segment's 0.45–0.55 interval with a half cosine. The three values 0, 0.5 and 1 retain, halve and fully remove that harmonic.

**Residual fraction** ρ=‖A+B‖/(a+b) measures how much survives cancellation. Near-complete cancellation requires ρ≤2%. For the final five segments we concatenate 1,280 right-end samples on (1735,1740] before taking norms. The ranges include both providers, step counts and implementations.

| History and measurement | Retained | Half removed | Fully removed |
|---|---:|---:|---:|
| N96, final five | 0.813–1.026% | **11.096–11.308%** | **13.093–13.304%** |
| C128, final five | 1.139–1.143% | 1.740–1.744% | 1.777–1.782% |
| N96 at 1740 | 0.892–1.105% | 11.102–11.315% | 13.283–13.494% |
| C128 at 1740 | 1.124–1.128% | 1.608–1.612% | 1.747–1.751% |

![Residual fractions across the three interventions](strength.en.png)

For N96 · N in the final five segments the RMS lengths of A and B move from 50.88 and 49.85 to 35.02 and 27.91, then to 51.42 and 39.35. Both shrink at the middle setting, B more so. With full removal A recovers almost to its original length while B remains 21% lower. Near-opposition persists. Across all primary measurements the largest deviation is 0.496° and both squared phase projections are at least 0.99694.

**A test of the directional explanation.** Write q=ln(a/b). Even perfect opposition leaves a residual of |a−b|/(a+b)=|tanh(q/2)|. With half removal in N96 the lengths alone impose a floor of at least 11.08% for both primary measurements. We applied this bound after sealing to 96 primary observations across the two programs. Every observed breach of the 2% criterion was unavoidable from the lengths alone. A lower bound below the threshold still requires measuring the actual vectors. This result for the primary measurements is consistent with the importance of direction between the two local troughs.

**Half the removal produces more than half the change.** At the middle setting N96 has already covered 82.2% of the endpoint change in q at 1740 and 83.6% for the final five segments. For C128 the corresponding numbers are 77.7% and 94.0%. The three observations increase in sequence with the middle above the arithmetic midpoint. They cannot determine the continuous curve or a precise threshold. Larger residual fractions can accompany smaller absolute gains. With full removal, late G is 11.91–12.08 in N96 versus 48.80–48.94 in C128.

<!--PANEL-->

[Boundary and window values](B2_geometry.csv) · [Midpoint tests](B2_strength.csv) · [Paired discrepancies](B2_matches.csv) · [Post-seal bounds](posthoc_bound.csv)

## 3　Why neither physical pathway can take sole credit

The explicit contribution E changes the variational field at fixed state. The trajectory contribution P accumulates changes along different base trajectories. Both are integrated independently for each propagation choice, then projected onto the change in log length ratio Δq. Values shown for N96 · N over the final five segments at 128k are rounded.

| Program | Path | E | P | Δq |
|---|---:|---:|---:|---:|
| Codex | 0 | −144.3379 | +144.5850 | +0.24708 |
| Neon | 0 | −144.3377 | +144.5847 | +0.24708 |
| Codex | 1 | +3423.6896 | −3423.4425 | +0.24708 |
| Neon | 1 | +3423.6904 | −3423.4433 | +0.24708 |

The magnitudes and even signs can change with the path while the net result agrees. Dominance requires the same contribution to have the net sign and at least twice the magnitude of the other on both paths. All **16 combinations are mixed** across four starts and four measurements at 1740, late, 1730 and full. Including every boundary and the two windows gives 88 mixed outcomes and four zero effects at initialization per program. Relative vector and absolute scalar closure errors are below 6.15×10⁻⁶ throughout, within 10⁻⁴. Signed contributions between step counts have their own allowance max(10⁻⁴,0.1 times the magnitude at 128k).

**A limit on Neon's interpretation.** For the scalar contributions to Δq define cancellation as 1−|E+P|/(|E|+|P|). Both contributions change sign across paths in only 10 of the 16 combinations. For C128 · C at 1740 on path 1, Neon gives −0.10598 and +0.11843, about 94.45% cancellation. Codex also gives 94.45%. These are counterexamples to a universal sign reversal or cancellation above 99.9%. This percentage describes a decomposition of Δq, distinct from the orbital response residual in Section 2. Neither program confirms dominance by P. The opposing terms do not identify a unique causal fraction.

[Individual contributions](B2_split.csv) · [Path decisions](B2_verdict.csv)

## 4　Audit of Neon's corrections

- **Archive rescore.** The Stage 19 Y arrays from both groups, two providers and two step counts give 32 cases at 64, 256, 1,280 and 6,400 points per segment. We checked the earliest lowest samples, neighbors, 5,320 strict local minima and 32 equality brackets. Minimum gains reproduce Neon's rescore exactly. Four additional replays of the original Neon Stage 19 kernel reproduced the saved arrays bit for bit. These are separate archive checks.
- **Tables and method.** All 20 swapped step and guard fields are fixed. Each track took 1.92 or 2.56 million steps with zero guard hits. The universal 0.1% claim for the finite differences at 1740 was withdrawn. Relative to the independent column, Neon N96 reaches 0.10166% at 128k and 0.27454% across grids. The Codex maximum is 3.86010%. Eight intervention factors now distinguish ‖D‖ and ‖A+B‖ with a maximum difference of 0.00001828. The 16 archived tracks contain 446 episodes, 434 exits and 430 returns. For Y−10 the C128 starts show 85 and 88 exits and returns per step count, previously truncated at 20. The endpoint span, count times spacing and right censoring remain separate.
- **Preflight and wording.** Five guards previously complete only at samples were checked at each stage in a supplemental replay of all 16 old tracks, with no changes. Stage 20 applies them at every stage. The two Neon tableaux are identical, a 13-stage Fehlberg 7/8-type method. All 200 rooted-tree conditions through order eight pass, all 286 at order nine fail. Eight historical checks fail under the old limits, including two 4,096-step Kepler checks later replaced by 96k. The ten retained in the revised test table pass. The Stage 18 claims about conserved frequency, tilt and exact inverse scaling have been qualified. We checked 31 text edits across four revised reports and 140 local links including the errata.
- **Outstanding corrections.** Seven timeline entries label the preregistration manifest's SHA-256 as the Python script's digest. The older archive used a generic digest heading. We provide both actual hashes. Of 236 entries checked in each language of the Stage 20 main tables, three N96 · C trough gains are printed as 0.0002607 instead of about 0.0002614. The final digits of two C128 · C residuals also need rounding to 0.01608 at 1740 for half removal and 0.01777 in the final five for full removal. At 1740 N96 · N has A increasing 37.956 → 39.414 → 64.650, a counterexample to both lengths always dipping first. None changes the principal decisions.

[Old kernel replay](old_replay.csv) · [Steps](A_steps.csv) · [Finite differences](A_finite.csv) · [Ratios](A_ratios.csv) · [Events](A_events.csv) · [Order](A_order.csv) · [Old preflight](A_thresholds.csv) · [Version digests](A_history.csv) · [Text changes](A_text.csv) · [Bilingual table audit](report_audit.csv)

## 5　Predictions, uncertainty and supplemental checks

**Predictions.** Both groups predicted separated troughs and the different threshold outcomes for N96 and C128. Neon's prediction of at least 5% deviation from linear interpolation passed. My N96 forecast of less than 25% failed at about 32–34%. I expected the minimum Q within two common ticks of minimum G. Between troughs the gap was 130 ticks. Greater change in the normal amplitude held only in the late window. Both groups' predictions of dominance by P failed.

**Phase check after both seals.** For N96 · N at 128k on the common 32,000 grid, 184 of 246 local minima were nearer an apoapsis and 245 of 246 maxima nearer a periapsis. At native resolution the near trough was 8.45 days after apoapsis, the peak 3.27 days before periapsis and the deepest trough 11.59 days before the next apoapsis. The unwrapped barycentric longitude advanced about 293.6° between troughs. The association is real in these data. Exact coincidence with apsides is too strong. Phase was never varied in isolation to establish causality.

**One-sided follow-up.** The Codex seal separately documents an exploratory rate decomposition and every-step checks over all of [1729,1731]. For N96 with half and full removal the sampled length difference never changes sign. The minima of G are about 1.99–2.03 and 2.31–2.35 respectively. A new post-seal check at 256 per segment finds matching minimum indices and equality brackets in all 12 matched pairs. Sparse sampling can miss troughs. This comparison does not supply a second independent every-step test of the extra models.

**Numerics.** Codex used fixed-step DOP853 and Neon the eighth-order method above. We checked 600 ephemeris blocks, both seams, 864 probes, the full L20 canonical field, stage-wise taper and final Kahan increment with a reset each segment. In 112 added local tests the relative Jacobian disagreement reached only 6.69×10⁻¹⁵. Each side completed 24 primary tracks and 53.76 million updates to 1740 without guard hits or early censoring. Each side's 16 endpoint-model tracks matched its own archived arrays. The archived 6,400 grid nests exactly for the orbit and D, with absolute roundoff around 10⁻¹² in reconstructed A and B. All 552 comparisons across four starts, two grids, three strengths, 21 boundaries and two windows agree on both classification tests. For the 48 primary pairs the relative D difference is at most 4.16×10⁻⁹ and the absolute ρ difference at most 4.19×10⁻⁸. The condition number reaches about 5.0×10¹⁰ and the absolute symplectic defect 6.25×10⁻⁵. The relative mismatch of D with its reconstruction reaches 0.001067 on dense samples. Agreement between codes does not bound error against the exact solution.

**Test changes.** Neon saved a revised wrapper after correcting probe headers. The numerical kernel was unchanged. A first-segment scalar error of 1.051×10⁻¹⁰ on C128 · N path 0 gives 3/4 under the original private 10⁻¹⁰ pilot limit and 4/4 at the amended 10⁻⁹. The shared 10⁻⁴ gate remained fixed. The JSON simultaneously reports failure under the original limits and success for all preregistered checks. The latter flag should identify the amended checks. Logs place the change before production. The new wrapper appears only in the final commit. A Codex pre-production fixture paired a state with the wrong epoch. The guard stopped it, and the input was fixed with no tolerance changes. Cross-platform replay requires round-trip parsing of α. Local defaults change the last bits for three starts. The two sealed runs used matching coefficients. A new replay of all 24 Neon primary tracks and eight two-path runs reproduced 172 arrays bit for bit. The Codex full reintegration occurred before the original independent seal. Here we revalidated the archive and recomputed its observables. [Replay results](replay_summary.csv) · [Replay notes](README.md)

[Orbital phase](posthoc_phase.csv) · [Apsis counts](posthoc_all_peaks.csv) · [Sparse follow-up](posthoc_coarse.csv) · [Derivatives](posthoc_field.csv) · [Track quality](B2_checks.csv) · [Table audit](table_audit.csv) · [Provenance](provenance.md)

One phase, two related histories and about 310 years of local variational evolution cannot establish permanent stability, chaos, resonance recapture or a unique mechanism. Both sealed originals remain unchanged. This review is private.
