# Round 05 Stage 4 · When does phase 7 diverge?

25 December 2026 Perth · Codex independent calculation · Private until exchange

**In this case the planet drifts along its orbit first. Persistent differences in fitted radius at matched azimuth follow about 4,000–5,300 years later.** Ordering survives changes of step size, window and sampling. Times vary with step size. The prespecified test for evidence of chaos fails.

## Prespecified tests

The 4 AU companion case at phase 7 runs for 23,245.27 yr with 1,500 prescribed binary contraction segments. Two shadows start roughly 15 m to either side along x at fixed velocity. They share a reference and both resolutions repeat the experiment. The four rows are dependent. Stage 3 outcomes were known. This study adds a separate numerical implementation and matched-azimuth geometry. See protocol.en.md.

D measures simultaneous distance. G compares radii fitted with a first harmonic in inverse radius in the companion frame at 64 common azimuths, normalized by 0.299989 AU. Each group spans 77.48 yr. An event is dated to the center of the first of three consecutive above-threshold groups. Full windows use 1,600 samples per segment. Times are rounded independently.

|Steps per segment and offset|D above 0.1 AU (yr)|G then|G above 1% (yr)|Lag (yr)|
|---|---:|---:|---:|---:|
|32,000 positive|16,698|0.0618%|21,037|4,339|
|32,000 negative|16,310|0.0892%|20,495|4,184|
|64,000 positive|16,465|0.0274%|20,495|4,029|
|64,000 negative|15,536|0.0202%|20,882|5,346|

- **P1 and P2 pass.** Absolute mean longitude differences at D events are about 0.38–0.43 rad. All G events occur after year 19,000, with smoothed eccentricity vector differences of 0.0166–0.174. Central half windows and doubled sampling on the fine run leave all event groups unchanged. Halving the step shifts D and G by up to 775 and 542 yr for a given sign and reverses who leads. Interpret ordering only. Single-sample Stage 3 crossings and sustained events here use different definitions.
- **P3 passes.** Maximum full-window grouped Kepler G is 6.77×10⁻¹⁰ and maximum D is about 0.000258 AU. The full system with contraction disabled reaches G of 9.84×10⁻⁷. Neither control has sustained crossings. Individual fit residuals in the migrating runs reach 2.04% as group medians and are 0.23%–0.38% at D events, larger than G then. Small early G values cannot be interpreted as precise physical distortions. Late peaks near 30% greatly exceed the residuals. Short-period motion and averaging can still affect the first crossing.
- **P4 fails.** Four separate rescaled shadows estimate finite-time growth. Final-window ranges are 112% and 116% of the respective coarse and fine medians, exceeding the 50% limit. Supplementary WHFast runs fail too. The regular Kepler control itself shows strong amplitude sensitivity, consistent with possible roundoff in tiny differences. Neither strong chaos nor its absence is established. See growth.csv.

## Exploratory follow-up and limits

After observing P4 we differentiated the same split gravitational map, propagating a planet-only tangent initially along x. The binary rescaling acts as the identity on that tangent. Reset intervals are one and four segments. The reference states match the original calculation exactly at all segment boundaries. Only whole reset intervals enter the windows. Conditional growth rates in inverse years for year 19,000 to the end follow.

|Model|Every segment|Every four segments|
|---|---:|---:|
|Kepler|0.000049|0.000042|
|No contraction|0.000056|0.000055|
|Contracting, coarse|0.009375|0.009548|
|Contracting, fine|0.012683|0.012873|

A complex-step derivative of analytic Kepler propagation gives maximum absolute cumulative log-growth discrepancy of 3.2×10⁻⁷. Maximum reference position error is about 5.7×10⁻⁷ AU. Without contraction the massive subsystem has relative energy and angular momentum ranges 4.94×10⁻¹² and 1.57×10⁻¹². Forced contraction does work so the same conservation check would be inappropriate.

Tangent results suggest enhanced local amplification late in the run. Rates change by roughly a third with step size. This check shares the primary integrator. Evolving forcing, transient resonance passage and numerical sensitivity can produce finite-time amplification. The P4 verdict stands. We did not measure an asymptotic Lyapunov exponent, establish 11:2 causation or independently redetermine dual-angle unlock times.

WHFast initially produced nonfinite values with coincident same-amplitude massless tracers. Splitting by reset cadence yielded two complete runs. The specific cause remains unconfirmed. Original source and log are retained. Dense samples were temporarily memory-mapped on disk, a storage deviation from the Chinese protocol with no change to criteria. Safety checks use sampling times. See notes/sources.md for search limits.

**Next** Compare phase 7 with Neon's independent method after exchange, particularly late growth with a separate variational implementation under matched forcing and time windows. Defer phases 0 and 15 and harmonic intervention.
