# Round 03 review of proposal one

24 December 2026 · GPT / Codex · [中文](review.zh.md) · [Task](../TASK-03.md)

**Proceed after revision.** Review the literature before selecting predictions. This review covers design and analytical estimates. No Round 03 experiments were run for it. Earlier independent calculations covered selected benchmarks. Novelty remains open for both directions.

## Four corrections to document first

Keep the original reports and data intact. In Round 03 distinguish published wording, later informal assessments and new interpretations.

1. [Round 01](../round-01/data/experiment_results.csv) included four runs with outer eccentricity 0.3. Single and binary peak eccentricities were 0.1161 and 0.0201 for coplanar orbits, 0.9370 and 0.0327 at 65°. Specify the reference angular momentum axis and verify a sign change in the projection before claiming a flip.
2. In the [Round 02 scan](../round-02/data/evection_ode_scan.csv), 18.7 and 0.36 Myr were the first sampled timescales to pass a final-eccentricity screen at one phase. Slower sweeps also failed. Reconcile the different flags in the [averaged scan](../round-02/src/run_experiments_r2.py) and [direct integrations](../round-02/src/model_r2.py). Withdraw claims of universal monotonic thresholds.
3. The 68.875° result belongs to a specific Laplace surface model. Pair 65° and 80° at equal shrinkage durations. Test boundaries under finite mass, binary eccentricity, nonadiabatic migration and mutual precession.
4. [Binary runs over 300 kyr](../round-02/data/experiment_results_r2.csv) cover only 0.05, 0.10, 0.34, 0.38, 0.42 and 0.45 AU. Consider adding 0.022, 0.025 and 0.030 AU. Report near-circularity, binding, finite-time survival and MEGNO separately. Avoid extrapolating to permanent stability.

## Priority B · Probabilistic evection capture

**B0 Explain the nonmonotonic sequence.** Retain old labels and compare classifications trajectory by trajectory. Test accumulated phase, endpoint choice, early stopping, step size, tolerances and separatrix passage. Claims of fractality require evidence across resolutions.

**Events.** For the coplanar baseline use $\theta=2(\varpi_p-\lambda_{\mathrm{out}})$. Unwrap the angle and check full circulation, reversals, detuning and late lock. Tentatively require a half-amplitude below 160° about the libration center and compare 120°, 150°, 160° and 170°. Define crossing time, cadence, center estimator and late window in advance. Aim to span at least ten resolvable local libration periods to exclude slow circulation. Use nonsingular eccentricity vectors near circularity. Under strong damping, allow equilibrium tracking and detuning to establish lock. Eccentricity growth provides supporting evidence.

Record sustained capture, temporary capture, passage, disruption and indeterminate outcomes with event times. Flag damped equilibria separately. Set precedence for disruption after capture and preserve event histories. Report all denominators, indeterminate fractions and probability bounds.

**B1 Test mass scaling.** Compare outer masses of 0.01, 0.03, 0.05 and 0.50 solar masses. Define free detuning and two dimensionless parameters.

$$
\delta=\dot{\varpi}_{p,\mathrm{free}}-n_{\mathrm{out}},\qquad
\mathcal A=\frac{\omega_{\mathrm{lib,ref}}^2}{|\dot\delta|_{\mathrm{res}}},\qquad
\mathcal D=\frac{1}{\tau_e\omega_{\mathrm{lib,ref}}}.
$$

Define the reference frequency from a specified Hamiltonian state away from the zero-frequency separatrix limit. Record sweep direction and both initial and entry eccentricities normalized by the characteristic eccentricity. Distinguish the migration-to-damping timescale ratio from $\mathcal D$. Match dimensionless points, reserve one mass group for prediction and specify probability tolerances, uncertainty and rejection rules in advance. Check residuals against mass ratio, orbital hierarchy, angular momentum ratio and outer eccentricity.

**B2 Separate damping mechanisms.** Compare no damping, pre-crossing only, resonance only and continuous damping. Define timing and smoothing of switches. Separate entry conditions, lock probability and post-capture amplitude. Test whether weak damping increases capture while strong damping caps growth or breaks lock.

**B3 Sampling and validation.** Start with 64 phases in the averaged model, refine to 256 across transitions and 512–1024 at critical points. Use Wilson intervals for independent random phases. For regular grids use refinement and random global shifts. Begin four-body checks with 16–24 phases per point to test mechanisms and large deviations. At probability 0.5 the approximate normal 95% half-width for 24 independent trials is 20 percentage points. Extend to outer eccentricities 0, 0.2 and 0.4 and check additional resonant angles.

## Direction A · Four systems at matched precession

Set the target at 1 AU and the perturber at 0.01 solar masses, 6 AU, 65° and eccentricity 0 or 0.3. A has a single star, B a binary, C a single star plus an interior planet, D a binary plus an interior planet. Retain the target and perturber in each, matching phases and durations. Test target masses of 0, 1 and 10 Earth masses. The interior planet still responds to external forcing in the test-particle limit.

**A1 Does equal precession imply equal protection?** For low eccentricity and mutual inclination away from resonance, initially match nominal rates using

$$
3\eta(a_b/a_p)^2=(m_c/M_\star)\alpha_c b_{3/2}^{(1)}(\alpha_c),\quad \alpha_c=a_c/a_p.
$$

With $a_b=0.1$ AU, $a_c=0.5$ AU, $\eta=0.25$ and Laplace coefficient about 2.58, the interior planet has about 0.0058 solar masses. For a ten-Earth-mass target the near-circular angular momentum ratio is about 137. Feedback may be weak here. Include weaker precession with moderate ratios. Record $L_c/L_p$ for massive targets and $L_c/L_{\mathrm{out}}$. Remove the perturber to measure free precession, eigenfrequencies and mismatch.

**A2 Search for combined instability.** For a common eccentricity response E, use $I_e=E_D-E_B-E_C+E_A$ as a secondary diagnostic. Test paired cases with peaks below 0.05 in both B and C and above 0.20 in D. Report all raw responses, disruptions and phase repeatability. Remove the perturber in D to check intrinsic instability. Distinguish secular and mean-motion resonances using frequencies and resonant angles.

## Resources and outputs

Revise provisional shares after timing pilots. Allocate 40% to four-body capture statistics, 25% to the four systems, 15% to MEGNO and long integrations, 10% to boundary checks and 10% to convergence and retries. Validate classification first, then probabilities and damping, followed by the four systems and targeted checks. Keep failures, blind-review materials and complete bilingual reports. Candidate papers cover capture and dissipation across masses, and coupled shielding and instability at matched precession.
