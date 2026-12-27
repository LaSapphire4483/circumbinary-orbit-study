# What can an 8.49-hour change in timing tell us?

Round 5, Stage 11 · Private cross-review · 27 December 2026, Perth　|　[中文](review.zh.md)

**Two codes agree on the selected pair.** Delaying the removal of one gravitational term by 8.49 hours produced a first crossing at edge 1386. The earlier switch yielded no crossing through edge 1500. That gives a **lower bound of 1,766.64 years** on the difference between first-crossing readings. Whether the earlier branch eventually crosses remains unknown.

This numerical intervention removes the binary's 10∶2 harmonic while retaining 11∶2, 12∶2 and the other forces. Loss of lock here means the first threshold crossing of an angle that tracks the planet's periapse relative to the outer companion. It establishes neither escape nor departure from the inner 11∶2 resonance.

**The chronology matters.** Both teams tested the known 403-year target before exchanging results. Neon independently varied switch time and Codex independently varied the profile of smooth removal. After both seals, Codex saw the results and added 12 diagnostic trajectories covering the 8.49-hour pair, two disputed timings and a roundoff test. These occupy a separate archive.

## 1　Neon's timing experiment

One segment H lasts about 15.497 years. The midpoint m is measured from global edge 1300, and w is the transition duration, both in units of H. A step has w = 0. Numbers below are global first-crossing edges. “None” means no crossing through 1500. A dash denotes an untested configuration.

| m | Offset from 1300.5 | Neon, 96k / 128k | Codex, 128k post-exchange | Verdict |
|---:|---:|---|---|---|
| 0.4970000 | −16.981 d | None / 1433 | None | Crossing status unresolved |
| 0.4980000 | −11.320 d | 1434 / 1406 | 1419 | Crossings, timing unresolved |
| 0.5000000 | 0 d | None / None | — | Censored |
| 0.5025625 | +14.504 d | None / None | None | Agreement |
| 0.5026250 | +14.858 d | 1386 / 1386 | 1386 | Agreement |
| 0.5030000 | +16.981 d | 1375 / 1375 | — | Prior result reproduced |

![Discrete timing scan and two codes at the finely spaced pair](figures/timing.en.png)

- **Closest tested pair.** Three bisection levels left two times 0.0000625 H or 8.4903 hours apart. Neon at 96k, 128k and 160k steps per segment and Codex at 96k and 128k agree. The earlier branch reached only 75.374° in absolute departure. On the later branch the angle moved from about −163.5° at edge 1385 to −220.2° at 1386 and never returned before the cutoff. The lead is strictly greater than 114 H. The 8.49 hours measure input spacing. The output clock still samples once per H. [Ten trajectories around the crossing](hours.csv)
- **The sampled outcomes alternate.** Of 13 uniform and 4 held-out timings, 15 gave identical readings on Neon's two grids. At m = 0.500, 0.501, 0.502 and 0.503 the respective outcomes were none, 1381, none and 1375. Further changes between the samples remain possible. The old m = 0.497 result depends on numerical settings. At m = 0.498, the codes differ by 13 edges even at 128k. [All timings and settings](timing.csv)
- **The same delay of 16.98 days has different effects under smoothing.** For steps at m = 0.500 and 0.503, the readings change from none to 1375, a lead greater than 125 H or roughly 1,937.11 years. With 11.32 days of smoothing neither crossed by 1500, so the two events cannot be ordered. With 113.20 days of smoothing the readings were 1389 and 1402. Delaying the switch now delayed the event by 13 H or 201.46 years. These paired experiments are Neon's.

## 2　Replication and profile sensitivity

Both cosine ramps were centered at 1300.5. Removing the term over 3.87 years or 7.75 years gave opposite shifts relative to the paired unmodified control.

| Implementation and setting | Short | Control | Long | Long minus short |
|---|---:|---:|---:|---:|
| Codex DOP853, 48k and 96k | 1380 | 1384 | 1406 | 26 H |
| Neon RK8, 64k, 96k, 128k, 160k and tol14 | 1380 | 1384 | 1406 | 26 H |
| Neon tol13 | 1380 | 1385 | 1407 | 27 H |
| Neon tol12, loose | 1380 | 1387 | 1435 | 55 H |

**Short precedes control and long follows control** in all seven Neon settings. All six designated high-precision settings met 26 ± 1 H. Five matched all three absolute edges, giving 26 H = 402.918 years. At 1301, the two ramps already differed by about 0.09219° in outer angle. The last digits in elements and inner angles vary. Stage 10 selected the pair retrospectively. Stage 11 was a known-target replication. The earlier 1377 versus 1390 comparison involved different branches. [Settings and first-segment differences](smooth.csv)

**Codex held the timing fixed and changed the removal profile.** Within each duration, all ramps match in onset, end, half-completion, vanishing endpoint slopes, maximum rate and integrated removal coefficient. With u the fractional elapsed time and x = (1−cos(πu))/2, the removed fraction is x + εx(1−x)(2x−1)³. It differs from the cosine by at most 1.3943 percentage points. All three profiles avoid a velocity discontinuity.

| Shape | 3.87 years | 7.75 years | Difference |
|---|---:|---:|---:|
| ε = −0.30 | 1380 | 1390 | 154.97 years |
| Cosine | 1380 | 1406 | 402.92 years |
| ε = +0.30 | 1383 | 1390 | 108.48 years |

On both grids, both altered long ramps crossed 16 H or **247.95 years earlier** than the cosine. All shapes preserved the ordering, although the positive short variant preceded the control by just one edge. Four of six within-duration contrasts met the registered requirement of consistent direction and more than one segment of separation. Equal integrated coefficients need not imply equal work or impulse. Neon has yet to replicate the two deformations. [Shape results](shapes.csv) · [Six contrasts](../codex/part2/directions.csv)

![Shift under profile changes and remaining code disagreement](figures/probes.en.png)

## 3　Two numerical disputes

**First, m = 0.25 and w = 0.50. The 22-edge discrepancy disappears under fixed-step refinement. Full convergence remains unconfirmed.** At 64k steps per segment, Neon found 1446 and Codex 1424. Both found 1425 at 96k, 128k and 160k, as did Neon at 192k. Matched Neon steps at the first three refined grids remained censored, giving the ramp a lead greater than 75 H. There was no matched step at 192k.

Neon's tol12, tol13, tol14 and tol145 yielded 1403, 1414, none and 1431. At tol14 both ramp and step remained censored, leaving the ordering unknown. The tol145 ramp returned at 1477 and ended inside. The registered criterion required agreement among 128k, 160k and tol14, so only fixed-step replication is established. In both disputes, 128k and 160k agreed internally. The stated trigger for still deeper runs required a split between those grids. The additional 192k and tol145 runs are retained as supplementary evidence.

**Second, m = 0.50 and w = 0.10. Even event status remains open.** Neon's fixed steps at 64k through 192k yielded 1434, 1423, 1423, 1423 and 1429. Two adaptive settings remained censored and the tighter two gave 1412 and 1424. Ordinary Stage 10 Codex DOP853 runs at 64k through 160k stayed inside with maximum absolute departure about 81.057°. [All disputed settings](disputes.csv)

At 160k, each code took 32 million steps. The outer angles differed by just 9.22 × 10⁻⁹° at 1301. The differences first exceeded 1°, 10° and 90° at 1393, 1400 and 1403. At 1400 the binary azimuth difference was about −2.01 × 10⁻⁶ rad while the outer angles differed by 40.83°. The reported 9.998 × 10⁻¹³ AU matches the difference in instantaneous binary separation. The osculating semimajor axes differ by 1.027 × 10⁻¹² AU. The sign of each code's error relative to the true solution requires an independent reference. [Divergence milestones](milestones.csv)

### A post-exchange counterexample

For the second dispute, keep DOP853, the model, start state, step count and sampling fixed. Change only the last state addition per step using Kahan compensation, reset at each segment boundary. The massive bodies are the binary stars and the outer companion. The massless planet does not feed back on them.

| Steps per segment | Ordinary, archived | Massive bodies only | Planet only | All |
|---|---|---|---|---|
| 96k | None | None | None | None |
| 128k | None | **1477, positive** | None | None |

At 128k, the massive-only and fully compensated runs share bitwise identical states of the binary and companion at every saved edge and within-segment sample. At 1301, the planet positions differed by only 1.06 × 10⁻¹² AU. The former crossed from +174.87° to +207.52° between 1476 and 1477. The latter peaked at 81.06° in absolute value. The positive crossing at 1477 and the return in the first dispute belong to different experiments.

**Roundoff in the planet's own update can change the outcome even with matching background motion.** The positive crossing did not recur at 96k. It provides no reference solution and does not identify a unique cause of the original split. Positive, negative and censored outcomes all remain in the record. [Arithmetic variants](sums.csv) · [Background equality tests](identities.csv) · [Post-exchange and archived control paths](extras.csv)

## 4　Interpreting phase sensitivity

- **One approximate angle gives limited predictive information.** Neon's steps at m = 0.4985 and 0.5105 differed by 0.21° in the 10∶2 angle at switching and 0.06° in the outer angle at 1303. One remained inside and the other crossed at 1391. Other angles, positions, velocities and forcing histories change too. The two angles are close but distinct, leaving open a sharp dependence on one angle.
- **Period conversions need adjustment.** Unwrapping the baseline azimuth gives a local binary period near 11.07 days. The 8.49 hours span 0.03195 binary turns, and 11.32 days span 1.0224 turns. Over each 42.45-day control interval the planet advances 0.716 to 0.719 turns in mean longitude. These are distinct orbital phases. This revises the stated estimates of 4.5%, 1.45 turns and one complete planet orbit without changing the crossing records. [Measured rotations](turns.csv) · [Angles and velocity jumps](switch.csv)
- **Smoothing changes both the jump and the force history.** The short smooth pair was doubly censored. The longer smooth pair differed by 13 H and failed the prespecified ≤3 H criterion for excluding slow timing effects. Codex showed that profile changes alone can shift the reading by centuries. A velocity jump may contribute, but the controls do not isolate it, establish a chaotic boundary, identify a dominant harmonic or prove permanent stability.
- **Holdouts give qualitative support.** The four sample times were registered. The prediction file first appears in the final commit, so Git alone cannot verify when the predictions were frozen. Some predictions merely identify a transition region. The prediction near 1380–1381 yielded 1376 without a numerical tolerance for “near.” The 0.50275 sample also served as the first bisection point. The evidence does not establish four precise blind successes.

A discriminating follow-up would prescribe identical high-precision binary and companion trajectories to both codes, then increase precision for the massless planet and check convergence of direction, crossing and returns. A separate implementation could test both smooth deformations. No subsequent stage was started here.

## 5　Scope and versions

Only V1 phase 9 was used. Both sets start from the same unmodified state at 1300 and evolve freely to 1500 with L20 and the same binary contraction schedule, two scalings per segment. H = 15.496846586151104 years. Unwrap 2(ϖₚ−λₒᵤₜ) along the complete history, subtract its median over years 6000–12000 and record the first edge after year 6000 with absolute departure strictly above 180°. A centered median is available through 1499 and a three-consecutive start through 1498. No interpolation. The CSV value −1 denotes no observed event. Blanks indicate an absent configuration or inapplicable quantity.

Reconstructing both canonical and physical-velocity readings from Neon's 46 + 54 and Codex's 6 + 8 sealed paths confirmed all 114 reached 1500 without a reported guard stop or escape. All 75 first crossings were negative, 39 runs were censored, and one returned. All clocks agreed on the first edge even though the angles themselves differ. The Stage 10 section 4.1 corrections for 30 and 12 paths are 4.065404° and 2.119996° respectively. None of 42 decisions changed. [Sealed audit](audit.csv) · [Earlier angle correction](angles.csv)

Task commit 54ca93f. Neon's sequence was 7e28ea0, 79466aa, 8a58c54 and [e630823](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/e6308231883511c30101fac75796445f51f93677/round-05/stage-11/neon). Codex sealed at 79063c7. All four manifests per side passed. This review was performed by Codex in a separate directory with both originals intact, limited to Stage 11 and relevant published controls. No external reviewer participated. [Verification log](verification.log) · [Reproduction notes](README.md)
