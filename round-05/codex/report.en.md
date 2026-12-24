# Why does the empirical model lose sustained capture at 4.3 AU?

**Round 05 · Codex independent study, stage 1 · Private research note · Perth, 24 December 2026**

[中文](report.zh.md) · [Pre-run record](protocol.en.md) · [Reproduction and data](README.md) · [Sources](notes/sources.md)

**Finding.** Round 04 scaled a precession curve measured at one binary separation by a common power law throughout binary shrinkage. At 4.3 AU, the resulting equation forces the resonant angle to drift after approximately year 15,608. Three new four-body integrations still show oscillations around a common angle from about year 22,053 to 27,567. Precession measured from copies of these trajectories exceeds the upper bound of the scaled curve. An exploratory clue is that the high-eccentricity calibration points exhibit libration of an inner 11:2 angle. Their transfer to other binary separations is questionable.

![Precession bound, four-body angles and fixed-binary calibration tests](figures/diagnosis.en.png)

Panel A shows an analytic bound. Panel B uses the mean longitude of the outer companion. Lines in C only connect the tested points. The 11:2 angle in D concerns the inner binary and differs from the evection angle in B.

## 1　Distinguishing the models

I matched [archived Round 04](https://github.com/LaSapphire4483/circumbinary-orbit-study/tree/fd36966cad590ff7a6de966f60f75e9f10ab57e0/round-04) results by system, phase index and starting resonant angle. Each entry counts sustained captures among 16 archived phases. The four-body column uses mean-matched initialization.

| Outer orbit | Direct four-body | Quadrupole | Empirical precession |
|---|---:|---:|---:|
| 3.5 AU | 0 | 14 | 0 |
| 4.3 AU | 16 | 14 | 0 |
| 5.2 AU | 16 | 13 | 16 |

At 4.3 AU the empirical model yields 14 temporary captures and two passages, indices 2 and 8. Zeros in the table refer only to sustained capture. The Round 04 Chinese caption to Fig. 3 could be clarified using the [paired table](data/archived_pairs.csv). Target orbit and sweep duration change across these systems, precluding a universal threshold based on outer distance alone.

## 2　A bound on the implemented equation

Let $n_K$ be the outer Keplerian frequency, $b=b_0\exp(t/\tau)$ the binary separation with $\tau<0$, $g_*(e)$ the Round 04 reference curve interpolated in squared eccentricity at separation $b_*$, and $S=(b/b_*)^\alpha$. Use $W=\omega_{\rm lib,ref}/2$ as a comparison unit. Writing the empirical $X,Y$ equations in terms of $\theta=2(\varpi_p-\lambda_{\rm out})$ gives, for nonzero eccentricity up to termination,

$$
\frac{\dot\theta}{2}
=Sg_*(e)-n_K+W\sqrt{1-e^2}(0.2+\cos\theta)
\le S G-n_K+1.2W,\qquad G=\max g_*.
$$

The shape-preserving cubic interpolator does not overshoot adjacent knots and the upper endpoint is held fixed outside the table. The maximum includes the fitted zero-eccentricity intercept and all valid knots. At 4.3 AU, $G=0.733335$ at nominal $e=0.15$. At the end $S G=0.694922$, $n_K=0.715148$ and $W=0.00153028$, all frequencies in rad/yr. Even the most favorable forcing leaves an upper bound of $-12.02W$.

Write $k=\alpha/\tau$, $M=G S(0)$ and $D=n_K-1.2W$. The bound crosses zero at $t_*=\ln(D/M)/k$. For $t_2>t_1\ge t_*$ the unwrapped angle must drift in the negative direction by at least the following number of turns.

$$
\left[D(t_2-t_1)-M\frac{\exp(kt_2)-\exp(kt_1)}{k}\right]/\pi.
$$

At 4.3 AU drift becomes compulsory after year 15,608, with one turn completed by year 17,618 and at least 24.90 turns in the final 20%. The bound also excludes late lock at 3.5 AU. At 5.2 AU it stays positive, leaving lock possible. This inference applies only to the implemented averaged model. [Bounds](data/bounds.csv)

I independently integrated all 16 archived 4.3 AU phases in log eccentricity and unwrapped angle, removing the upper clip. With 6 and 3 yr maximum steps, peak sampled eccentricity was about 0.198479. At 3 yr the largest final eccentricity difference from the archive was $9.43\times10^{-8}$. Clipping cannot explain the discrepancy here. [Replay](data/ode_replay.csv)

## 3　Predefined tests

The system consists of two $0.5\,M_\odot$ stars in a circular binary, a massless target and a coplanar $0.03\,M_\odot$ companion starting on a circular orbit. At 4.3 AU the target semimajor axis is approximately 0.309431 AU and initial target eccentricity 0.023134. Binary separation shrinks from approximately 0.099961 to 0.096670 AU. I reconstructed short-window initial conditions from Round 04 angles and settings. Instantaneous states can differ from the archive. Five starting configurations and five refinements yielded ten migrating runs. Round 04 and a pilot were known beforehand. I have not accessed Neon's Round 05 results. The pre-run record is local, without third-party timestamping.

**H1 supported.** Late lock requires a span below 320° in the unwrapped angle over the final 20% with reversals. All three 4.3 AU phases passed at the baseline step of 0.0005 yr and at half step. Phases 0 and 15 also passed at quarter step. The 3.5 AU control circulated over approximately 63 turns. The 5.2 AU control spanned 57.3°. Reversals persisted after smoothing the complex eccentricity. These checks preserve archived labels separately and do not estimate a capture probability.

**H2 met the count threshold with sensitivity at individual endpoints.** I copied the binary and planet positions and velocities, removed the outer companion and stopped the shrinkage. The dominant low-frequency peak of the eccentricity vector over 96 yr estimates free precession $g$. The reference $n_{\rm obs}$ is the fitted late mean motion of the outer body. The maximum $S G$ uses the actual binary separation of the copy. The following endpoints use the baseline step.

| Phase | Late span | $(g-n_{\rm obs})/W$ | $(g-SG)/W$ | Both criteria met |
|---|---:|---:|---:|---|
| 0 | 109.88° | +0.24 | +13.54 | Yes |
| 7 | 66.21° | +0.29 | +13.60 | Yes |
| 15 | 132.26° | +3.37 | +16.68 | No |

The predeclared rule required at least two phases with absolute detuning at most 3W and excess above the maximum greater than 5W. Two also passed at half step, where phase 0 failed (+5.11W). Its instantaneous terminal eccentricity was 0.205, 0.241 and 0.195 with successive refinements. That quantity has not converged. Five late times per run across eight 4.3 AU runs yielded 40 correlated copies. All exceeded the maximum by at least 8.41W, 33 were within 3W of the companion frequency, and eight had long-window eccentricity proxies at or below 0.2. These are repeated measurements on three initial phases.

**In-range example.** At 75% of the half-step phase 7 run, the proxy was 0.17527 and $g=0.715553$, versus $n_{\rm obs}=0.715285$ and a maximum of 0.705462. The excess of 6.59W uses the entire curve, avoiding a need to equate two eccentricity estimators exactly. Across 81 copy integrations, the largest discrepancy of 48 vs 96 yr peaks or a segmented 96 yr phase slope vs the peak was 0.073W. Rechecking the three phase 0 endpoints using IAS15 gave a maximum shift of 0.0055W. These checks address frequency estimation. Removing the companion also changes the dynamics. [Decisions](data/decisions.csv) · [Copies](data/shadows.csv)

## 4　Exploratory inner harmonic

The pilot produced opposite signs of the scaling residual with two initializers at nominal $e=0.175$. After seeing the pilot and the near commensurability in the calibration frequencies, I examined

$$
\psi=11\lambda_p-2\lambda_b-9\varpi_p.
$$

This is a planet–binary 11:2 harmonic angle. I reimplemented the Round 04 short-window matching scheme for fixed binary orbits without the external companion. Each integration covered 288 yr, trimming one year on each side. I used smoothed azimuth and eccentricity-vector phase and checked an alternative based on osculating mean longitude. At reference separation and binary phase 0°, all five WHFast rates were within 0.153W of the corresponding archived values. At target eccentricities 0.10 and 0.125 the angle circulated. At 0.15, 0.175 and 0.20 the unwrapped spans were approximately 103°, 32° and 99° with repeated reversals. IAS15 confirmed these three qualitative outcomes.

| Re-matched target $e=0.175$ | $g$ (rad/yr) | 11:2 angular span | Residual from old scaling |
|---|---:|---:|---:|
| Reference, 0° | 0.727082 | 32.1° | −0.01W |
| Reference, 45° | 0.736949 | 192.8° | +6.44W |
| Reference, 90° | 0.747754 | 35.9 turns | +13.50W |
| Separation reduced by 0.3%, 0° | 0.740939 | 80.3 turns | +11.60W |
| Final separation, 0° | 0.708643 | 838.7 turns | +12.83W |

The reference curve bends down above 0.15. Reducing separation by just 0.3% yields increasing rates across all five sampled points. A common multiplicative factor cannot move a turnover. **Counterexample.** At 0.20 in the 0.3% smaller configuration, the angle spans about 270° with reversals and the residual is still +28.74W. Libration alone does not determine the residual. Re-matching also changes long-window eccentricity and mean radius. At target 0.175 the 0° and 90° phases give long-window eccentricities of about 0.1785 and 0.1805. The calibration is configuration-sensitive. This evidence neither isolates a unique cause nor establishes 11:2 capture during four-body migration. [Fixed-binary tests](data/branch.csv)

## 5　Next discriminating test

After both sides freeze their assessments, exchange identical Cartesian states and compare long-window mean radius, free eccentricity, precession and both slow angles. Then vary binary phase while matching the long-window radius and free eccentricity. If the discrepancy disappears, prioritize the definition and initialization of the mean elements. If it persists, build a separation-dependent calibration and test it on held-out phases. No new curve has yet been tested out of sample.

Codex performed the derivation, programming, calculations and writing. This is an internal cross-check awaiting external review. All corrections are recorded privately. The shared repository remains unchanged.
