# A return lasting about two days. Neither extended track has crossed yet

Round 5, Stage 15 · Private joint review · Perth, 29 December 2026　|　[中文](review.zh.md)

**Both independent programs recover the brief visit near 1423.046875.** The evidence is consistent with fast oscillations on a continuing drift. It gives insufficient support for recapture. Neon correctly fixed the six Stage 14 angular discrepancies. Two important disagreements concern the sampling sensitivity of the final exit and the phase consistency after removing 10∶2.

## 1　Returning inside the threshold and regaining resonance

Only V1 phase 9 is considered. F retains full gravity. X removes 10∶2, Y removes 11∶2 and D removes both, using the harmonic labels. Unwrap twice the difference between the planetary longitude of periapse and outer mean longitude through the full history. Subtract the median over years 6,000–12,000. After year 6,000 absolute offsets strictly greater than 180° count as outside. Subsequent values ≤180° count as returns. The primary observer uses canonical momentum. The velocity observer adds the momentum derivative of the applied Hamiltonian correction. One segment H spans 15.496846586151104 yr and P₀ spans 60.0167 days. A crossing alone cannot establish loss of resonance or escape.

![A reproducible canonical return and a grazing event in only one velocity record](figures/brief.en.png)

**A reclassifies existing states.** Unwrap each observer and cadence separately on all 16 archived paths. At boundaries there are no returns. At 32 even samples per segment F and X have two each. At 64 they have six and eight, with first negative detections at 1383.21875 and 1422.625. On the odd grid F has one. X has one in the Codex 128k canonical record and two otherwise, including all velocity records. Only the Codex 128k canonical reading lies outside at 1422.765625. Neon ends the even and odd grids at 1499.96875 and 1499.984375. Adding 1500 to the even grid leaves all events unchanged. Neither Y nor D crosses.

| Neon Stage 14 §3.1 | 96k original → revised (peak edge) | 128k original → revised (peak edge) |
|---|---|---|
| X | 3.643° → 3.673° (1423) | 3.671° → 4.217° (1445) |
| Y | 1.199° → 3.167° (1474) | 1.199° → 3.193° (1474) |
| D | 2.863° → 2.867° (1468) | 2.862° → 2.867° (1468) |

These are the largest absolute velocity versus canonical angular differences at boundaries 1300–1500. Both translations agree with all six recalculations. Each patch body matches the complete document difference and each set of 17 local links resolves. Neon's X grid gap is 0.03104° at 1423 and peaks through that point at 0.12832° at 1409. Y peaks at 77.00053° on boundaries with about 103° of headroom, and near 86.76° at 64 samples per segment. The originals remain unchanged.

## 2　B1 native replays and common scoring

Resume native F at 1382–1386 and X at 1421–1425. Every old boundary and planet sample at 64 per segment is bitwise reproduced. The order in each cell is 96,000 / 128,000 integration steps per segment. Sample rate controls observation and step count controls integration.

| Returns | Neon | Codex |
|---|---:|---:|
| F canonical at 32,000 samples per segment | 91 / 91 | 91 / 91 |
| X canonical at 32,000 samples per segment | 101 / 102 | 100 / 98 |
| X velocity at 32,000 samples per segment | 113 / 115 | 111 / 114 |
| F canonical, 1 P₀ mean | 5 / 5 | 7 / 7 |
| F canonical, 5 P₀ mean | 2 / 2 | 2 / 2 |
| X both observers, 1 or 5 P₀ mean | 0 / 0 | 0 / 0 |

All four canonical records first detect F at 1383.06781250 and X at 1422.48534375. Subtract 1/32000 segment for the left brackets. Last detections are 1383.55503125–1383.55506250 in F and 1423.04718750 in X. The 88.44 days from the archived X return at 1423.046875 to the next sample at 1423.0625 greatly exceed the dense visit brackets of about 1.59–2.12 days across runs. The visit reaches about 1.66°–1.94° inside. Duration bounds use the span of consecutive inside readings and the span of the two flanking outside readings, assuming no missed intermediate excursions. Neon reports the difference between detection times as a point estimate.

**Equal totals can hide different events.** Pairing by shared inside samples gives 89 one-to-one visits per grid in F, one split and one shallow Codex-only visit. X has 99 / 92 one-to-one canonical visits at 96k / 128k. All exits, returns, re-exits, brackets and nonunique matches are retained.

All raw canonical longest-visit upper bounds are below P₀. In velocity three X records reach about 120 days. The 32k bracket straddles P₀ for Codex 128k. None approaches H. A one-period mean can merge shorter F visits into 118–119 days. At 5 P₀ only two F visits remain, less than 0.31° deep and under 36 days. X has none. Centered means use 339 and 1,697 observations with incomplete edges dropped. All canonical samples in the last full segment lie outside.

Four-segment raw canonical endpoint rates are approximately −3.37°/yr in F and −3.32 to −3.33°/yr in X. Last-segment fitted slopes of the five-period mean are about −2.31 and −2.50°/yr. Neon's filter table repeats the raw endpoint rate. These are different statistics. At 128k both programs give first-to-last segment mean eccentricities near 0.234 to 0.226 in F and 0.244 to 0.240 in X. Mean semimajor axes remain near 0.308 AU. Repeating Neon's Hann spectrum on the residual after subtracting the five-period mean gives a shared main peak around 6.000 cycles/yr (60.87 days), with peaks near 36 and 42 cycles/yr. Bin separation is about 0.01635 cycles/yr. The spectrum and the Codex phase holdout support fast modulation. Peak spacing cannot uniquely identify the driver. Codex sampling-offset and taper checks were exploratory.

## 3　Additional counterexamples to P-B1b

Neon predicted a count range ≤1 across 8k, 16k and 32k samples, first and last timing spreads ≤1/8000 segment (about 0.708 days), and peak between-grid gaps <0.5°. Several components fail.

- At 128k integration steps Neon's X canonical counts are 100, 101, 102 and velocity counts 111, 114, 115. Velocity last exits are 1423.058000, 1423.101000 and 1423.10096875. The spread is **243.39 days**, with 243.21 days between 8k and 32k. Canonical first and last spreads near 0.18 and 0.35 days pass the registered time test but exceed the 0.1 day statement in the Chinese report. Neon X grid gaps are 0.656° canonical and 0.591° velocity.
- Under the same post hoc comparison Codex X gives 3.103° and 2.786°. Codex 128k F has 89, 90 and 91 returns. Neither implementation resolves every detail consistently.
- **Post-seal resampling.** Preserve the native solver, initial states and step sizes. Save each step for F segment 1383 and X segments 1422–1423. All eight replays match the sealed common points bitwise. Neon 128k X velocity returns at 1423.1009140625 and exits at 1423.100953125. Five consecutive step ends lie inside for a bracket of **4.25–6.37 hours**, at most 0.02558° inside. The 8k grid misses this visit and the 32k grid sees one sample. None of the other three velocity records enters there. This explains how a few hours can shift the last detection by roughly eight months. The original canonical visit narrows to about 1.68–1.95 days across records. Codex 128k velocity has a longest bracket of 59.919–60.007 days at this step size on the replayed segments.

## 4　B2 agreement on classification despite phase separation

Starting from each native boundary 1500, the integrations cover another 400 segments to 1900, about year 29,444.01. The additional 6,198.74 years extrapolate the same contraction law. There were no guard stops or timeouts. Neither Y nor D crossed under any of the four boundary rules or either observer at 64 and 256 samples. There is no direction, return or re-exit to report.

![Canonical boundary gaps between integration grids](figures/long.en.png)

| Arm and program | Extension canonical peaks at 256 samples, 96k / 128k | Peak grid gap (edge) | First over 10° |
|---|---:|---:|---:|
| Y Neon | 59.91° / 59.79° | 58.85° (1899) | 1549 |
| Y Codex | 60.17° / 60.24° | 34.68° (1824) | 1541 |
| D Neon | 45.87° / 45.86° | 1.93° (1873) | Unseen |
| D Codex | 45.74° / 46.02° | 34.22° (1877) | 1656 |

Sampled canonical eccentricities peak near 0.369 for Y and 0.308 for D. Y velocity angles reach 61.33°, ruling out a universal 60° cap. At matched step counts the largest cross-program boundary gaps are 74.40° / 45.72° for Y and 32.90° / 32.15° for D. Interior differences can be larger. At 1899.51953125 the Y 96k canonical readings are Codex −53.36° and Neon +38.50°, **91.86° apart**, both well inside ±180°.

Both programs show earlier separation in Y. Neon's small grid gap for D does not replicate in Codex. Histories already differ at 1500. The Y and D initial grid gaps are 0.161° and 0.021° for Neon, 0.783° and 0.281° for Codex. **The results do not establish a positive Lyapunov exponent caused by 10∶2 or the elimination of chaos on removing that term.** Step size, ordinary phase drift, implementation differences and inherited state separation remain plausible influences. Attribution would require controlled common starts, perturbation vectors and convergence checks.

## 5　First-crossing bounds

F and X first cross negatively at 1384 and 1423 on all four boundary rules, without boundary returns in the old window. Both teams and grids agree. The extended comparisons fix those observed first times. Four-arm coverage ends at 1500. Later F and X returns remain unconstrained.

| Window and rule | Cutoff | X−F | Y−F | D−X | D−Y and interaction I |
|---|---:|---:|---:|---:|---|
| Old, primary or velocity | 1500 | 39 | >116 | >77 | Unknown |
| Old, median | 1499 | 39 | >115 | >76 | Unknown |
| Old, first of three | 1498 | 39 | >114 | >75 | Unknown |
| Extended, primary or velocity | 1900 | 39 | >516 | >477 | Unknown |
| Extended, median | 1899 | 39 | >515 | >476 | Unknown |
| Extended, first of three | 1898 | 39 | >514 | >475 | Unknown |

Units are segments. X−F is approximately 604.38 years. Y−F exceeds 7,996.37 years and D−X exceeds 7,391.99 years. With both Y and D right-censored, subtracting the two bounds cannot identify the sign of D−Y or I = (D−Y)−39. The ratio near 13.2 is a lower-bound comparison of boundary delays at this phase. The absence of a detected crossing is insufficient to infer permanent stability, circularity or recapture.

**Registration outcomes.** Codex P1, P2 and P4 are supported within the stated windows. The within-window Y prediction in P3 fails. Ordering is unknown. Neon's five-period mean lacks enduring returns, supporting the main H-B1a criterion. P-B1b partly fails. P-B2a's ordering condition remains inactive and its guard criterion passes. Y falsifies P-B2b. A one-segment timing test cannot be made without an event.

## 6　Evidence

[Methods and provenance](methods.txt) · [Corrections](A-corrections.csv) · [Replays](replay.csv) · [Support and guards](B-support.csv) · [Short-window tests](B1-preregistered.csv) · [Post-seal step sampling](post-cadence.csv) · [Gaps](B-separation.csv) · [Contrasts](B-contrasts.csv) · [Checks](residuals.csv). The complete transition and duration brackets remain locally in the A-transitions, A-durations, B-events, B-visits, post-events and post-visits CSV files.
