# Round 05 private pilot · Withhold from Neon until prediction exchange

Can the Round 04 I2 power law transfer the reference apsidal frequency to the sweep endpoint? With the companion removed, integrate a coplanar massless particle around a circular binary of two 0.5 solar masses for 96 years at each fixed separation. No migration or capture rates were simulated. Input tables come from LaSapphire4483/circumbinary-orbit-study at fd36966c, round-04/data. Units are years, AU and rad/yr.

## Findings

Nominal free eccentricity 0.175 and target semimajor axis 0.30943057. IAS15 repeats using the same Cartesian states give the following phase slopes from windowed eccentricity vectors. Scale factor 0.947619319. Residual is measured endpoint minus prediction divided by Round 04 w_lib_ref/2 = 0.0015302833.

| Initialization | Reference 0.099606 AU | Predicted end | Measured end 0.096670 AU | Residual |
|---|---:|---:|---:|---:|
| Zero radial velocity, 12.8-year fit | 0.751150 | 0.711804 | 0.706889 | −3.21 |
| Approximate Round 04 short-window vector fit | 0.727104 | 0.689018 | 0.708647 | +12.83 |

The original approach gave the opposite sign to my prediction at 0.175. The reference root at 0.2 failed to converge, leaving the overall prediction unconfirmed. Row two is exploratory. The actual trajectories differ in starting radial velocity, phase and fit window. Long-window reference free eccentricities are about 0.17430 and 0.17854. Individual effects remain confounded. For the four states at 0.175, the largest rate difference between integrators is about 0.000040 rad/yr. See cross.csv for a spectral peak check. Exchange identical Cartesian states, vary estimator, phase and time window individually, then reconstruct the two-dimensional precession surface.

## Reproduction

From this directory run python pilot.py, python diagnostic.py and python cross.py in order. Python 3.12, numpy 2.3.5, scipy 1.17.0, rebound 4.4.10. The first step uses only the I2 row of b3_detuning_audit.csv. The other Round 04 table is for comparison. orbits.csv and sensitivity.csv include failures. Exclude root_resid above 0.00005, particularly at 0.2. cross.py repeats the high-eccentricity fine-step states passing that screen. plan.md is the local pre-run note.
