# With 11:2 removed, neither trajectory crossed within the observing window

Round 5, Stage 14 · Independent Codex study B · 28 December 2026, Perth　|　[中文](report.zh.md)

**For V1 phase 9 with 11:2 present, removing 10:2 delayed the first outer-angle crossing by 39 segments, about 604 years. With 11:2 removed, neither treatment of 10:2 crossed by boundary 1500.** Both terms affect the measured response in this configuration. The sign of the interaction in first-passage time remains unidentified. Both step counts give the same event classification. No new Stage 14 output from Neon was read.

## 1 · Four paths from one initial state

The inner binary contains two 0.5 solar mass stars. The outer companion has 0.03 solar masses and the test planet is massless. One high-precision ephemeris supplies the contracting binary and the companion. Each path starts from the unmodified state at boundary 1300. A half cosine removes the selected binary harmonics between 45% and 55% of the following segment. The L20 model evaluates the canonical position and momentum derivatives on the same state at each integration stage. The 10:2 harmonic corresponds to the 5:1 period ratio.

The primary angle is twice the difference between the planet's longitude of periapse and the outer companion's mean longitude. Unwrap it over the full history and subtract the median over years 6000–12000. The first boundary strictly outside ±180° after year 6000 gives T. Each segment spans H = 15.496846586151104 years. A minus sign denotes a negative crossing. All four arms were recomputed with 96,000 and 128,000 steps per segment.

| Arm | First at 96k | First at 128k | Boundary observations |
|---|---:|---:|---|
| F full gravity | −1384 | −1384 | −158.78° to −228.05° at 128k |
| X drop 10 | −1423 | −1423 | −139.64° to −209.26° at 128k |
| Y drop 11 | Unseen | Unseen | Peak absolute offset about 77.00° on both grids |
| D drop both | Unseen | Unseen | Peak absolute offset about 47.67° on both grids |

All eight paths reached 1500 without guards, timeouts or returns at the boundaries. The centered three-point median, first of three consecutive exceedances and reconstruction using actual velocity reproduce the same statuses, signs and boundaries. Their last usable boundaries are 1499, 1498 and 1500 respectively. Peaks cover post-intervention boundaries. Absence of a crossing is conditional on the observation window and cadence. This diagnostic cannot establish long-term stability, near-circularity, capture or escape.

![First boundaries and identifiable contrasts](figures/compare.en.png)

## 2 · Which competition hypotheses are identifiable?

| Removed term | Other present | Other absent |
|---|---|---|
| 10:2 | X−F = +39 segments, about 604.38 yr | D−Y unordered |
| 11:2 | Y−F > 116 segments, bound about 1797.63 yr | D−X > 77 segments, bound about 1193.26 yr |

Both single removals delay the first sampled event, contrary to the prediction of opposite effects. For Y and D a first crossing lies beyond the window or never occurs. Even assuming both eventually cross, **I = D−X−Y+F = (D−Y)−39** depends on the unknown D−Y. Assigning 1500 to both would manufacture −39. Subtracting two lower bounds cannot determine the interaction either. The corresponding median lower bounds for Y−F and D−X are 115 and 76 segments, and the persistence bounds are 114 and 75. Identifiable differences comfortably exceed the single-bin check. The two-bin interaction check remains unavailable.

**The angular response is already nonadditive before the first crossing and changes sign over time.** Apply the same difference of differences to the four unwrapped offsets. On both grids its magnitude first exceeds 1°, 10° and 90° at 1302, 1305 and 1320. At 1321 the 128k offsets are 0.73°, 50.52°, 50.16° and 18.61°. With 11 present, removing 10 raises the offset by 49.79°. With 11 absent, removing 10 lowers it by 31.55°. The angular interaction is −81.34°, then +4.59° at 1361 and −198.38° at 1383. The two grids differ by less than 0.004° in this contrast over 1300–1383. Reconstructing from actual velocity gives −81.43°, +4.08° and −197.24°. These signed cumulative contrasts may exceed 180°. Their reversal cannot fill the missing first-passage times or identify direct energy exchange between harmonics.

## 3 · What amplitudes and phases suggest

With β the bearing of the line between the stars, we evaluated ψₖ = kMₚ + 2(ϖₚ−β) and the specific L20 Hamiltonian amplitudes. The common window runs from just after boundary 1301 through 1383 with 64 samples per segment. In F, the mean amplitudes of 10 and 11 were about 0.002590 and 0.000920 AU²/yr². After removal of 10, the remaining 11 averaged 0.000615. After removal of 11, the remaining 10 increased to 0.006576. The intervention changes the eccentricity and phase history too. Initial amplitude alone does not rank the effects.

The full-gravity phase concentrations |mean exp(iψₖ)| were about 0.120 and 0.225. Using 32 samples per segment gave 0.131 and 0.229. Every arm had e above 0.15 throughout this window, well above the 10⁻⁷ phase exclusion. Rapid phases may still alias. Formal phases and coefficients of removed terms are diagnostic only. Sustained libration, band overlap and general competition remain unestablished.

![Offsets before the crossing and brief returns](figures/trace.en.png)

## 4 · What happens between boundaries?

This extra check was recorded during production before scoring. A subsequent check used actual velocity. Both reuse the archived states without changing the primary measure. At 32 or 64 samples per segment, F and X first crossed at 1383.21875 and 1422.625, a difference of about 610.67 years. No winding discrepancy appeared at the matched boundaries on either grid. The 64-sample canonical peaks for Y and D were about 86.76° and 53.28°.

**Boundary sampling misses brief returns.** The 32-sample series shows two returns each for F and X. The 64-sample series shows 6 and 8. X comes back inside at 1423.046875 and crosses out again at 1423.0625. Canonical and actual-velocity readings support the respective counts at both cadences. Continuous crossing counts are unknown. The boundary estimate of 604 years and the denser estimate of 611 years use different sampling. One segment is not a guaranteed bound on continuous-time error.

## 5 · Predictions and evidence limits

- **P1 passed.** Both X runs crossed in the negative direction at 1423. At each step count the 201 boundaries, 12,800 interior records including right endpoints, telemetry and ephemeris identifiers match Stage 12 K bit for bit.
- **P2 failed.** X−F is positive. Y−F has a positive lower bound, contrary to the expected negative effect.
- **P3 is partly identifiable.** The positive lower bound for D−X holds. I > 2 remains undecided, so the full prediction is unconfirmed.
- **P4 is compatible with observed classifications.** F and X agree across grids on first boundary, sign and return count. Y and D remain censored on both grids, leaving true timing differences untested. Maximum cross-grid unwrapped gaps for F and X reach 437.17° and 572.58°. First-boundary agreement does not establish trajectory convergence.

The experiment used 179,200,000 fixed DOP853 steps. All arms used binary64 and Kahan only on the final updates, clearing compensation at segment boundaries. Each stage called ep_double. All 200 block digests and 336 probes per build passed. Independent Fourier projection on archived states gave a maximum scalar residual below 3.3 × 10⁻¹³ of the amplitude. For both harmonics at eight old states the best central difference across several spacings gave relative vector residuals below 6.4 × 10⁻¹⁰. The largest local superposition residual was about 5.31 × 10⁻¹⁴. A first pilot interchanged sample and arm indices in the comparator. All checks were repeated after fixing that index. The production kernel was unchanged. Two angle reconstructions differ by less than 2.1 × 10⁻⁹ degrees at boundaries. Their shared inputs preclude an absolute error claim.

An independent review should prioritize censoring in Y and D and the brief returns in F and X. Identifying the sign of I requires sufficient additional validated ephemeris coverage. A separately registered fixed-time statistic would address a different question. Keep the unknown event times censored.

[Registration](plan.md) · [Versions](records/versions.md) · [Events](events.csv) · [Contrasts and bounds](effects.csv) · [Angular thresholds](onset.csv) · [Legacy check](control-check.csv) · [Harmonics](harmonics.csv) · [Sampling](sampling.csv) · [Velocity check](pulse-check.csv) · [Pilot log](records/pilot-first.log)
