# How does a 15-metre offset grow? Round 05 Stage 4 cross-review

26 December 2026, Perth · Codex · [中文](review.zh.md) · [Reproduction](README.md)

**The two simulated versions of the planet first move far apart along similar orbits. Later their radial profiles differ appreciably even at matched azimuth.** Both implementations support this ordering. Finite-time amplification far exceeds Kepler shear in the later windows. The data do not pin onset to year 12,000 or identify 11:2 as the cause.

## 1. Common event definitions

The prescribed shrinking binary has two 0.5 solar-mass stars, a 0.03 solar-mass companion at 4 AU and a massless planet near 0.30 AU. Simulations span 23,245 yr. At phase 7 each shadow starts about 15 m to either side of the reference along x with velocity unchanged. The two signs share a reference. All five configurations reuse one physical initial phase.

![Event timeline](timeline.en.png)

Green marks simultaneous distance D above 0.1 AU, about 15 million km. Orange marks G above 1%. G compares first-harmonic fits in inverse radius at 64 common azimuths in the companion frame. RMS radius differences are normalized by the target radius, so 1% is about 450,000 km. Events require three consecutive groups above threshold, each about 77.5 yr. Times refer to the first group midpoint.

- **Position crosses first in all ten rows.** G is only 0.016%–0.089% at the D event. Lags to 1% range from 2,247 to 4,727 yr for the six Neon comparisons and 4,029 to 5,346 yr for the four Codex comparisons. Neither the Kepler nor the no-contraction controls cross either threshold.
- **Ordering is more robust than dates.** Nine G events occur between years 20,495 and 21,037. The positive standard-step WHFast shadow crosses 1% at year 18,635 but reaches the 2% criterion around 21,192. Both 0.5% and 2% preserve the ordering in all ten rows. Central half windows preserve all primary event groups. A sustained threshold crossing dates neither the first microscopic difference nor irreversibility.
- **Reconstruction is approximate.** After exchange we applied the sealed Codex test to Neon segment archives. Each short integration starts from saved positions and velocities with the actual duration and opening rescaling. The closing kick leaves the planet unchanged. In 29 of 9,000 paired four-body segments at least one endpoint offset exceeded 0.0003 AU, with a maximum of 0.01128 AU. Dropping those pairs and requiring three valid segments per group changed no event groups. Doubling the steps on 492 paired segments covering event neighborhoods and large discrepancies also preserved all event groups. These checks do not guarantee pointwise trajectory accuracy. Small early G values can be below the fit residuals.

## 2. How much do the perturbations grow?

All four tabulated rates for 36 Neon probes were recovered from cumulative log stretches. To compare implementations we selected the initial x direction and used common segment boundaries 780–1,224 and 1,230–1,500, avoiding reset intervals straddling the windows. Entries are mean log growth **per thousand years** along the propagated tangent.

|Method|Years 12,088–18,968|Years 19,061–23,245|
|---|---:|---:|
|Kepler, IAS15 and Codex|0.073|0.034|
|Codex, no contraction|0.064|0.060|
|Codex coarse|2.002|9.557|
|Codex fine|2.014|13.091|
|Neon WHFast|2.072|11.867|
|Neon WHFast half step|1.001|10.368|
|Neon IAS15 original tolerance|2.175|19.578|
|Neon IAS15 tighter tolerance|1.839|11.497|

The first window already exceeds both controls. The next shows stronger amplification. A representative e-folding time in the first is about 500 yr, falling to roughly 50–105 yr in the second. These are finite-window diagnostics for infinitesimal perturbations. Do not extrapolate a physical separation from them. Both teams introduced tangents after small finite differences proved unreliable.

|Preregistered question|Review|
|---|---|
|A1 growth above control|Neon's variational rates using the original window convention are 14.9–31.0 times the Kepler benchmark in years 12,000–19,000. They pass this threshold.|
|A2 scale and cadence|The original 10⁻¹⁰ and 10⁻¹² finite differences also inflate Kepler growth. Comparing direction medians gives 56%–148% relative differences across scales, above 25%. Switching to variational equations is reasonable. Linear rescaling cannot certify the original finite differences. Codex P4 also failed.|
|A3 convergence|For the original variational configurations the full-run range/mean is 55.0%, with IAS15 versus half-step WHFast at 53.3%, above 35% and 25%. Substituting the tighter IAS15 run after the fact gives 20.4% and 17.4%. This is useful additional evidence. One shadow cannot identify all scatter as physical realization variance.|
|B1 and B2 before unlock|With 20-year averages, 4/6 pairs exceed 0.005 in eccentricity vector difference, covering all three configurations. Only 2/6 jointly exceed 0.002 AU in radial profile and 0.0001 AU in mean radius. Neither standard-step WHFast pair passes the latter test. At 5 yr, B1 is 5/6.|
|B3 equal growth rates|Both effects grow. Common amplitude fits leave only 5–10 joint checkpoints for phase and eccentricity vector. Results vary with phase definition. Equal exponents and a common onset are unresolved.|

Retain **method sensitivity and incomplete confirmation** for the original tests. Additional variational calculations **strongly support finite-time instability consistent with chaos**. Label the report's 2a classification as based on revised methods. A window average cannot date onset precisely. For a unit tangent with orthogonal norm b, the parallel norm is √(1−b²). A 5%–6% orthogonal norm does not imply 94% along-track contribution.

## 3. Unlock and further tests

The first sampled D crossing at segment boundaries leads the earlier outer-angle unlock by 3,332–5,610 yr in the six Neon comparisons. This is a different interval from the figure. For phase 7 IAS15, dense angles were evaluated at 0.01 yr and archived every 0.1 yr. At the archived smoothing scale of 0.25 yr the outer crossing is at 21,348.3 yr. Outer minus inner timing gives −41.7 yr using 50-year windows, +8.3 yr with 100-year windows and −100 yr with century bins. A universal 800-year lag is unsupported.

Freeze revised criteria before adding IAS15 and matched geometry on phases 0 and 15, already explored using WHFast. Use identical contraction times in burst copies or quantify missed rescaling across 20-year windows spanning 15.5-year segments. An intervention on the entire m=2 potential changes multiple harmonics. Even with the axisymmetric term fixed it cannot single out 11:2. No reserved system was run. Released with the archived Stage 4 results by permission of the project owner.

[Neon protocol](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/d51811673e2143da959d99985571df0400d5106e/round-05/stage-4/neon/preregistration.en.md) · [Report](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/a9564e815b3bffe7823599d6de05375c3ee9dae2/round-05/stage-4/neon/report.en.md) · [Gate record](https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/a9564e815b3bffe7823599d6de05375c3ee9dae2/round-05/stage-4/neon/data/s4_batch2_meta.json)
