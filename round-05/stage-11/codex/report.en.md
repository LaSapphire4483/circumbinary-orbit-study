# Can small changes in the removal of a gravitational term shift the loss of locking?

Round 5, Stage 11 · Codex independent study · 27 December 2026, Perth · [中文](report.zh.md) · [Reproduction](README.md)

**Yes, for phase 9 of V1.** Consider reducing the 10∶2 gravitational term to zero over 7.75 years. Three trials start together, pass the halfway mark together, finish together and reach the same maximum rate of removal. Altering the removed fraction along the way by at most 1.3943 percentage points relative to a half cosine advances the first loss of locking by 16 segments, about 248 years, for both modified profiles.

This is a controlled numerical intervention. The binary continues to contract. We retain the 11∶2 and 12∶2 terms and the other gravitational effects. Loss of locking here refers to a threshold for the planet's apsidal orientation relative to the outer companion. Escape, departure from an inner resonance and long-term dynamical instability each require separate evidence.

## What the experiment holds fixed

All paths start from the same four-body state at edge 1300. We first checked a comparison found after the Stage 10 analysis, using 48,000 and 96,000 steps per segment. We sealed the [initial verdict](part1/verdict.en.md) before [registering the shape test](part2/plan.md). We reused the unmodified path and two cosine ramps at each resolution. Six controls and eight new paths all ran freely to edge 1500.

Let u be the elapsed fraction of the ramp duration, x = (1−cos(πu))/2 and y = 2x−1. The removed fraction is **F = x + εx(1−x)y³**, with zero before and one after the ramp. Each profile reaches half removal at 1300.5 and has zero slope at both ends. The cosine has ε = 0. The two variants use −0.30 and +0.30.

![Difference from the cosine and rate of removal with respect to fractional ramp time](figures/shapes.en.png)

Each segment lasts H ≈ 15.497 years. The integral of F over the first segment is H/2 for all six ramps. Within a duration wH the maximum rate is π/(2wH) for all three profiles. The quarter and half segments have different maxima of about 0.40545 and 0.20272 per year, respectively. Equal coefficient integrals do not guarantee equal impulses. See the [derivation](records/shapes.md) and [numerical checks](part2/profiles.csv).

## First crossings

We retain the Stage 10 criterion. Unwrap the outer angle 2(ϖₚ−λₒᵤₜ) over the entire history of segment edges, subtract its median over years 6000–12000, and record the first edge after year 6000 where the absolute departure strictly exceeds 180°. The paired unmodified integration first crosses at **1384**. Years below are differences in sampled edge indices multiplied by H, without interpolation.

| Profile | Quarter segment | Half segment | Half minus quarter |
|---|---:|---:|---:|
| ε = −0.30 | 1380 | 1390 | 10 segments, about 155 yr |
| Half cosine | 1380 | 1406 | 26 segments, about 403 yr |
| ε = +0.30 | 1383 | 1390 | 7 segments, about 108 yr |

![Six ramp profiles compared with the unmodified crossing](figures/events.en.png)

**The change from earlier to later than the control survives all three shapes, yet its magnitude varies.** The positive variant at a quarter segment leads the control by only one edge, a weak separation. Both new grids reproduce the 26-segment cosine difference. Continuing along the archived input trajectory gives 1385. All comparisons here use the paired unmodified restart at 1300. The one-edge discrepancy between the original archive and the fresh control remains unexplained.

The registered rule required a shift strictly exceeding one segment, in the same direction for both grids and for the primary, three-consecutive and physical-velocity readings. Four of the six within-duration comparisons meet that rule. In the shorter ramp the positive variant crosses three segments later than either alternative, about 46.49 years. For the longer ramp both variants cross 16 segments earlier than the cosine. The two remaining pairs tie at the available sampling cadence. Paths with a common first edge can still have different states.

All 14 paths cross in the negative direction and remain beyond the threshold at subsequent edges through the cutoff. A centered three-point median gives the same first edge. These four readings depend on the same trajectories. [Events](part2/events.csv) · [Six decisions](part2/directions.csv) · [All comparisons](part2/contrasts.csv)

## How informative is the first segment?

Small differences are visible by the end of the first segment. The table shows half-segment ramps at the finer resolution. W measures only the explicit contribution from changing the coefficient in the model Hamiltonian, in units of 10⁻⁶ AU²/yr².

| ε | Eccentricity | Outer offset | 11∶2 angle | W | First edge |
|---|---:|---:|---:|---:|---:|
| −0.30 | 0.204076 | 28.069° | −56.521° | −209.714 | 1390 |
| 0 | 0.204080 | 28.058° | −56.462° | −209.719 | 1406 |
| +0.30 | 0.204085 | 28.048° | −56.404° | −209.722 | 1390 |

We evaluate the integral of (μ/a) A₁₀ cos(ψ₁₀) dF along each path, with the sign used for the canonical correction. [First-segment data](part2/first_leg.csv) include the same diagnostic on the unmodified reference trajectory, semimajor axes and 10∶2 angles. W excludes all other contributions to the energy budget. Each of the four diagnostics in the table varies monotonically with ε, whereas the crossing time peaks at the middle value. Each diagnostic by itself therefore fails as a monotone predictor in this example. The causal role of 11∶2 remains open.

## Numerical checks and scope

- We used fixed-step DOP853, an order-20 canonical correction and the original split contraction schedule. The momentum derivative of the Hamiltonian gives physical velocity. Paths match up to ramp onset. Replaying the first segment reproduced the saved states bit for bit. No guard or timeout interrupted the runs.
- Between contraction steps the massive subsystem had maximum relative changes below 4.70 × 10⁻¹³ in energy and 1.47 × 10⁻¹³ in angular momentum. Inner-angle increments were below 0.079 radians per step. Changing quadrature density shifted W by at most 1.24 × 10⁻¹³ AU²/yr². Spot checks of the coefficient against separate quadrature agreed within 4.60 × 10⁻¹⁸. [Checks](part2/check.log)
- After sealing the raw data we wrote a separate reconstruction of the outer angle from the eccentricity vector and eccentric anomaly. A near-circular outer orbit triggered an assertion in the first audit. We added a near-circular limit. The maximum discrepancy was below 1.90 × 10⁻⁹ degrees. Both edges bracketing each crossing lay over 15° from the threshold. [Audit](records/audit.log) · [Bracketing angles](records/angle_audit.csv)
- One phase, two durations and three shapes limit inference. The results constrain predictions based on these profile summaries. Short-period phase, later divergence and edge sampling remain to be disentangled. U1–U3 remain closed. We have seen no new Neon analysis. The [reading record](records/reading.md) describes background and search limitations.

A separate implementation should first check the six within-duration contrasts and the paired baseline. Varying onset relative to the planetary orbit would then test whether the local counterexamples extend to other phases.
