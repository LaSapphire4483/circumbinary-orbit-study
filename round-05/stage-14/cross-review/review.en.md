# Both terms affect crossing time. Neither arm without 11:2 crossed in the observed window

Round 5, Stage 14 · Private cross-review · Perth, 28 December 2026　|　[中文](review.zh.md)

**For V1 phase 9, two solvers and two step counts per solver agree on the first boundary in all four arms.** With 11:2 present, removing 10:2 delayed the crossing by about 604 yr. With 11:2 removed, neither treatment of 10:2 produced a crossing through boundary 1500. Both single removals delayed the observed event, contradicting our prediction of opposite effects. The angular response is conditional on the other harmonic. The sign of the interaction in first-passage time remains unknown.

![First events, angular interaction and brief returns](figures/comparison.en.png)

## 1 · Which Stage 13 findings did Neon verify?

We rescored the 32 archived continuations. CP and NP are the full ordinary-sum planet states supplied by Codex and Neon at boundary 1301. The following cells use ordinary summation thereafter. All first crossings were negative.

| Steps per segment | CP to Codex | CP to Neon | NP to Codex | NP to Neon | Timing interaction | Angular interaction at 1423 |
|---|---:|---:|---:|---:|---:|---:|
| 128,000 | 1424 | 1423 | 1423 | 1423 | +1 | +104.08° |
| 96,000 | 1423 | 1426 | 1423 | 1423 | −3 | −135.56° |

Take Neon minus Codex and then the NP row minus CP. For either delay a single change of input, receiver or subsequent addition returned the event to 1423. Under the same Neon ordinary continuation at 96k, the starts differed in position by 3.6029 × 10⁻¹² AU, about 54 cm, and crossed three boundaries or 46.49 yr apart. Canonical momentum also differed by 1.6441 × 10⁻¹⁰ AU/yr. This falsifies a one-boundary guarantee based on positional separation. It cannot isolate a position-only effect or bound absolute error relative to the true solution.

The original six compensated-to-compensated paths, all eight such paths and all sixteen compensated continuations spanned 0.1373°, 0.4006° and 4.8832° at 1423. All 16 crossed negatively there with minimum overshoot 24.4155°. From NK at 128k the compensated solvers reached an unwrapped separation of 828.4909° at 1500, corresponding to circular distance 108.4909°. All four clocks agreed within each of the 32 paths, with no boundary returns or guard stops.

**Evidence levels.** Neon's rescoring agreed with the old table. A separate angle reconstruction here differed by less than 2.7 × 10⁻¹⁰ degrees at 1422–1426 and 1500. Neon also replayed eight Codex paths receiving NP and NK in isolation. The replay bundle permits direct bit comparisons of 1,600 boundaries and 1,592 segment records. It stores digests for the 101,888 within-segment samples. All eight hashes match the original arrays. The replay sample arrays themselves are absent. Original-code replay tests reproducibility. The independent-algorithm evidence comes from the earlier crossover and the present B runs. This review did not repeat the full Stage 13 integrations.

## 2 · Identifiable timing effects

Four copies of a massless planet start from unmodified gravity at 1300. Each star has 0.5 solar masses and the companion has 0.03. Unwrap 2(ϖₚ−λₒᵤₜ) over the full history and subtract its median over years 6000–12000. T is the first boundary after year 6000 with absolute offset strictly above 180°. H = 15.496846586151104 yr.

| Arm | Primary result on both grids and solvers | Sign or peak absolute boundary offset |
|---|---|---|
| F full gravity | 1384 | Negative |
| X remove 10:2 | 1423 | Negative |
| Y remove 11:2 | Unseen through 1500 | About 77.00° |
| D remove both | Unseen through 1500 | About 47.67° |

All 16 paths completed 200 segments, totaling 358,400,000 steps. The primary, centered three-point median, first of three consecutive exceedances and actual-velocity clocks agreed on status, sign and first boundary within each path. Respective common cutoffs are 1500, 1499, 1498 and 1500. No guards, timeouts, observed escapes or boundary returns were recorded. No pair offered longer common support within a clock.

| Contrast | Primary and actual velocity | Median | Persistent |
|---|---|---|---|
| X−F | +39 segments, 604.38 yr | +39 | +39 |
| D−Y | Unknown | Unknown | Unknown |
| Y−F | >116 segments, bound about 1797.63 yr | >115 | >114 |
| D−X | >77 segments, bound about 1193.26 yr | >76 | >75 |
| I = D−X−Y+F | Unknown sign | Unknown | Unknown |

The bounds express lack of an observed crossing by the cutoff. If a first crossing occurs later, the earliest integer boundary Y could take is 1501, hence Y−F is at least 117 segments or three times the 39-segment effect. This ratio applies to boundary indices only. Subtracting two lower bounds cannot determine order. Filling both D and Y with 1500 would manufacture a −39 interaction. Observable effects exceed the one-bin sensitivity threshold. The two-bin interaction test is unavailable.

## 3 · Is there competition?

**The angular effect reverses conditionally.** At 1321, removing 10:2 with 11:2 present raised the offset by 49.79°. With 11:2 absent, it lowered the offset by 31.55°. Applying D−X−Y+F to simultaneous unwrapped angles gives about −81.34°. Across the four configurations absolute angular interaction first exceeded 1°, 10° and 90° at 1302, 1305 and 1320. Values near 1340, 1375 and 1383 were −93.71°, +105.70° and −198.38°. The largest four-configuration spread at any boundary over the common pre-crossing window 1300–1383 was 0.01176°. This changing angular response cannot substitute for the missing event times.

From just after 1301 through 1383, at 64 samples per segment, the full-gravity mean specific amplitudes for 10 and 11 were about 0.002590 and 0.000920 AU²/yr². With β the bearing of the binary separation, the phase concentration for ψₖ = kMₚ + 2(ϖₚ−β) was about 0.120 and 0.225, or 0.131 and 0.229 at 32 samples. Neon's 1300–1384 boundary medians were 0.001692 and 0.000542 in F, and 0.001308 and 0.000406 in X. The 10 term in X is formal only. Match windows, cadence and statistic before comparing. Coefficients and phases agree for the same states. Fast angles can alias, and periapse is ill-defined for nearly circular orbits. The weaker full-gravity 11:2 term has the larger effect here on the first observed time. These measurements cannot establish capture, overlap or direct energy exchange.

**Late separation despite agreement on events.** The maximum unwrapped cross-solver gaps at 96k and 128k respectively were 751.51° and 521.86° for F, 886.04° and 1287.91° for X, 27.74° and 25.85° for Y, and 0.571° and 0.311° for D. Within-solver grid differences can understate cross-solver separation. The boundary eccentricity peaks in Y and D range from 0.35153 to 0.35187 and 0.28018 to 0.28076 respectively. At 64 samples per segment the peaks reach 0.36064 and 0.29277. Codex's stage-level peaks include internal RK nodes and are separate. Staying within the angular threshold does not guarantee a near circle or long-term stability.

## 4 · Returns and corrections

Neon's zero returns refer to boundaries. Codex logged an exploratory cadence check during production and subsequently added actual-velocity checks. Here we applied the same post-seal diagnostics to Neon's samples. The following results hold for both solvers, both grids, and canonical and actual-velocity reconstructions after 1300.

| Samples per segment | First F | First X | F returns | X returns |
|---|---:|---:|---:|---:|
| 1 | 1384 | 1423 | 0 | 0 |
| 32, even samples | 1383.21875 | 1422.625 | 2 | 2 |
| 64 | 1383.21875 | 1422.625 | 6 | 8 |

The dense first observations differ by 610.67 yr. X returned at 1423.046875 and crossed out again at 1423.0625. Earlier, at 1422.765625, Codex 128k gave −180.369° in canonical variables versus −179.969° to −179.756° on the other three paths. One return differs by one sample. Equal totals can hide a timing difference. An extra half-spacing shift to the odd 32 samples gave one return in F and one or two in X. Even at 64 canonical samples per segment Y and D reached only about 86.76° and 53.28°. No winding differences arose at matched boundaries. Brief threshold recrossings cannot establish repeated physical captures. Continuous crossing counts remain unknown.

**Six entries in section 3.1 of both Neon reports require correction.** These are maximum absolute boundary differences between actual-velocity and canonical reconstructions. Both independent velocity formulas support Neon's original CSV.

| Arm | 96k printed → recomputed | 128k printed → recomputed |
|---|---|---|
| X | 3.643° → 3.673° | 3.671° → 4.217° |
| Y | 1.199° → 3.167° | 1.199° → 3.193° |
| D | 2.863° → 2.867° | 2.862° → 2.867° |

Three additional qualifications apply. The X gap between Neon's two grids is 0.0310° at 1423. The maximum through 1423 is 0.1283° at 1409. The Y peak is 77.00053°, leaving approximately 102.99947°, best reported as about 103°. Neon's interaction CSV leaves one-sided contrasts blank. False flags cannot be interpreted as zero effects or exclusion of interaction. The bounds above follow from the states. None of these corrections changes the primary classification.

## 5 · Evidence and reproducibility

Codex P1 and Neon H1 pass their baseline checks. Codex X and Neon F and X match their own Stage 12 compensated paths bitwise. P2 is falsified. The positive lower bound in P3 holds for D−X, while I > 2 is undecided. P4 is compatible with observed classifications, with true timing gaps for Y and D untested. Neon H2 yields a positive lower bound. Under H3 the single effects do not oppose each other. A conditional reversal in timing for 10 remains unknown, both timing contrasts for 11 are positive and additivity is unresolved. H4's angular and harmonic diagnostics reproduce.

Neon b2c4e25e and Codex f5d842f6 covered 53 and 68 files. All four Neon manifests passed at their historical commits. The start and history matched, as did 200 ephemeris blocks and 336 probes with 4,032 binary64 values per build. Contraction is included in the prescribed background. Observations use official boundaries. Both implementations apply the half-cosine removal between 0.45H and 0.55H, evaluating both L20 gradients on one state. Codex DOP853 and Neon RK8 apply Kahan compensation only on final step updates and clear it at segment starts. Guards differ. Codex requires prograde motion, eccentricity at most 0.44 and binary separation divided by twice the semimajor axis at most 0.21. Neon's uniform guard requires eccentricity below 0.5. All shared samples meet the tighter conditions. Extra constraints at every unsaved Neon stage were not verified.

Recompilation in scratch space gave a maximum relative gradient difference below 8.4 × 10⁻¹⁵ for both terms over ten common states. The review replayed only the first two segments of each B run. All replayed boundary and interior words were identical. The rest of the review rescored raw data. The maximum alternate angular reconstruction residual was below 1.7 × 10⁻⁹ degrees. Differences in solver details and late trajectories preclude any absolute accuracy claim. Identifying the timing interaction requires sufficient common coverage with independent numerical checks. No extension or upload was performed.

[Archive check](audit-a.csv) · [Replay evidence](a-replays.csv) · [Two-leg replays](replay.csv) · [Events](events.csv) · [Four clocks](clocks.csv) · [Bounds](effects.csv) · [Differences](gaps.csv) · [Returns](sampling.csv) · [Corrections](report-check.csv) · [Versions](versions.txt)
