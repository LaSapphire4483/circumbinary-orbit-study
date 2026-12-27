# Round 5 Stage 12 · Part B Numerical-Error Literature Review (Neon Independent)

Before freezing the Part B experimental plan, Neon independently reviewed primary sources on floating-point rounding accumulation, compensated summation, Brouwer's law, and microscopic trajectory convergence in chaotic celestial mechanics.

---

## 1. Floating-Point Rounding Accumulation & Brouwer's Law

1. **Brouwer, D. (1937)**, *"On the accumulation of errors in numerical integration"*, *Astron. J.*, **46**, 149–153.
   - **Takeaway**: When per-step rounding errors are zero-mean and unbiased, conserved quantities grow stochastically as $O(t^{1/2})$ and orbital longitude errors as $O(t^{3/2})$ (**Brouwer's law**); any systematic rounding bias degrades these to $O(t)$ and $O(t^2)$ secular drifts.
2. **Kahan, W. (1965)**, *"Pracniques: Further remarks on reducing truncation errors"*, *Commun. ACM*, **8**(1), 40 (`10.1145/363707.363723`); **Higham, N. J. (1993)**, *"The accuracy of floating point summation"*, *SIAM J. Sci. Comput.*, **14**(4), 783–799 (`10.1137/0914050`); **Higham, N. J. (2002)**, *Accuracy and Stability of Numerical Algorithms* (2nd ed., SIAM).
   - **Takeaway**: In sequential updates $y_{n+1} = y_n + \delta_n$ with $|\delta_n| \ll |y_n|$, naive addition discards low-order bits and can accumulate $O(N u)$ error; Kahan compensated summation carries the lost low-order residual forward, reducing accumulation error to $O(u + N u^2)$ provided compiler reassociation or implicit FMA contraction does not elide `(s - y) - d` (`-fno-fast-math -ffp-contract=off`).

---

## 2. Roundoff-Dominated Regimes in High-Order Orbit Integrators

3. **Hairer, E., Lubich, C., & Wanner, G. (2006)**, *Geometric Numerical Integration* (2nd ed., Springer, Sec. VIII.5); **Hairer, E., McLachlan, R. I., & Razakarivony, A. (2008)**, *"Achieving Brouwer's law with implicit Runge–Kutta methods"*, *BIT Numerical Mathematics*, **48**, 231–243 (`10.1007/s10543-008-0170-3`).
   - **Takeaway**: Once step size $h$ is small enough that truncation error drops below machine epsilon $u$, floating-point roundoff dominates global error. Even symplectic symmetric Gauss–Legendre implicit Runge–Kutta (IRK) schemes suffer linear drift unless (i) final updates use compensated summation or higher precision, (ii) nonlinear fixed-point iterations iterate until convergence ($\Delta^{(k)} \ge \Delta^{(k-1)}$ or machine epsilon), and (iii) coefficients are accurate.
4. **Rein, H., & Spiegel, D. S. (2015)**, *"IAS15: a fast, adaptive, high-order integrator for gravitational dynamics"*, *MNRAS*, **446**(2), 1424–1437.
   - **Takeaway**: Embedding compensated summation inside a high-order celestial-mechanics integrator symmetrizes rounding errors and maintains Brouwer's law down to IEEE-754 double precision.

---

## 3. Microscopic Trajectory Convergence, Shadowing & Word-Length Refinement

5. **Grebogi, C., Hammel, S. M., Yorke, J. A., & Sauer, T. (1990)**, *"Shadowing of physical trajectories in chaotic dynamics"*, *Phys. Rev. Lett.*, **65**, 1527; **Quinlan, G. D., & Tremaine, S. (1992)**, *"On the reliability of gravitational N-body integrations"*, *MNRAS*, **259**, 505–518; **Hernandez, D. M., Hadden, S., & Makino, J. (2020)**, *"Are long-term N-body simulations reliable?"*, *MNRAS*, **493**, 1913–1925.
   - **Takeaway**: In chaotic gravitational systems with positive Lyapunov exponents or separatrices, statistical/ensemble reliability does NOT imply deterministic convergence of a single trajectory; $10^{-16}$-scale roundoff can flip macroscopic outcomes (crossing timing, direction, or censoring) after a few Lyapunov times.
6. **Boekholt, T., & Portegies Zwart, S. (2015)**, *"On the reliability of N-body simulations"*, *Comput. Astrophys. Cosmol.*, **2**, 2 (`10.1186/s40668-014-0005-3`).
   - **Takeaway**: Step-size refinement alone cannot prove microscopic convergence once roundoff dominates (smaller steps increase step count $N$). True convergence requires varying **step size (truncation error) and mantissa word-length $L$ (roundoff error) independently**—upgrading from 53-bit `binary64` to 64-bit extended and 113-bit `binary128`—while directly measuring exponential divergence rates rather than relying on majority voting.

---

## 4. Direct Implications for Neon's Part B Design

Guided directly by this literature, Part B implements four independent diagnostic tiers on the prescribed Stage 12 shared ephemeris:
1. Paired ordinary vs Kahan comparisons on exact `ep_double` in both explicit 8th-order `rk8_d` (`96k/128k/160k/192k`) and an independent **3-stage 6th-order Symplectic Implicit Gauss–Legendre IRK (`gl6_d`, iterated to convergence per Hairer et al. 2008)**;
2. Word-length & step-size dual refinement on the **exact same `ep_double` background** using **80-bit `long double` (`rk8_ld`, 64-bit mantissa)** and **128-bit `__float128` (`rk8_q128`, 113-bit mantissa)**;
3. Strictly segregated background-evaluation control (`ep_extended` vs `ep_double`) to test whether the `~4.3e-16 AU` double-rounding of the background polynomial itself shifts the long-term decision;
4. Direct $\pm 10^{-15}\ \mathrm{AU}$ and $\pm 10^{-13}\ \mathrm{AU}$ initial-condition perturbation probes on `ep_extended` (`rk8_ld`) to quantify the finite-time Lyapunov timescale $T_L$ of the planet motion on the fixed massive-body background.
