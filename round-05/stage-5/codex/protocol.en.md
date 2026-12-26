# Round 05 Stage 5 · independent Codex protocol v1

26 December 2026 Perth. Baseline f5518f7 and both Stage 4 archives known. No access to the other side's new Stage 5 work. See notes/evidence.md for prior disputes and reading scope. Resolve phase 7 and control issues first. Local only.

## Experiment

Use the original 4 AU Cartesian states and 1,500 symmetric homothety segments. Reuse the Stage 4 Cartesian sixth-order splitting. Phase 7 at 32,000 and 64,000 steps per segment, Kepler and no-contraction controls at 32,000. Initial planet x offsets with unchanged velocity. Scale by nominal planet radius and circular speed. On a common reference integrate three diagnostics.

1. Subtract absolute trajectories at dimensionless amplitudes 1e-10 and 1e-12 with resets every 6 or 32 segments. Use actual initial norms.
2. Propagate finite offsets directly using the exact nonlinear force difference without subtracting large nearby quantities. Match the four settings above and add 1e-10 and 1e-9 at 1 and 4 segments for the earlier P4.
3. Differentiate the kicks of the discrete map and renormalize x tangents every segment or every 32. Binary rescaling acts as the identity on planet-only differences. Close partial final intervals. Keep free ±1e-10 AU shadows unreset.

## Tests

- Q1 Kepler full tangent rate agrees with complex-step analytic propagation within 1e-7/yr. Full tangent rates across the two cadences agree within 1e-6/yr on every primary run. Random force-difference checks against high-precision decimal arithmetic give relative error below 1e-12. Any failure stops physical extension.
- Q2 At least three of the four Kepler 6/32 combinations show full-rate errors for direct offsets less than one tenth of the corresponding ordinary subtraction errors. Otherwise avoid assigning the main error to representation. Assess residual nonlinear reset effects. Report deviations exceeding 25% of the tangent rate and maximum pre-reset norm.
- Q3 No prior pass expectation. Apply the A2 pair of grouped relative differences below 25% for x only. Retest P4 in its two later windows using whole reset intervals. Preserve the original verdicts. Distinguish finite offsets from replacing them with variational equations.
- Q4 Conditional on numerical checks, x tangent rates in both intervals bounded by segments 780–1,224 and 1,230–1,500 must exceed five times the larger control and 0.0001/yr for both phase 7 steps and archived Neon WHFast at both steps and IAS15 at both tolerances. Late exceeds early. The A1 benchmark is augmented by the no-contraction control. This replicates known cases. Report full-run scatter separately. No retroactive A3 pass, precise onset, 11:2 attribution or asymptotic inference.

Only if Q1 and Q4 pass within budget, run phases 0 and 15 at both resolutions for tangent and free shadows using the Stage 4 Codex D/G rule. These are cross-method checks given existing WHFast results. Otherwise investigate failures. Leave reserved systems untouched.

Four cores at most, 12 minutes of production integration, no starts in the final 90 seconds. Pilot timing first. Stop affected runs for nonfinite states, planet-star distances below 0.03 AU or central distances over 2 AU at 1,600 samples per segment. Save boundaries, diagnostics, versions and failures. Fixed Stage 4 inputs and reference code. Seal this protocol first and code before production.
