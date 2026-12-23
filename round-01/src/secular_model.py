"""
Doubly-averaged quadrupole vectorial secular model (Milankovitch equations)
for a massless test particle orbiting an inner circular binary (or single star)
and perturbed by an outer circular giant planet.

Physical approximations & explicitly omitted effects:
  1. Doubly-averaged over inner-binary, test-planet, and outer-planet mean anomalies:
     omits all short-period synodic oscillations, mean-motion resonances (MMRs),
     Holman-Wiegert chaotic resonance overlap, and evection/ivection secular-orbital resonances.
  2. Truncated at quadrupole order (l = 2) for both inner binary (a_b/a_p)^2
     and outer perturber (a_p/a_out)^3:
     omits octupole (l = 3) eccentric terms (which vanish identically for e_b = 0, e_out = 0)
     and hexadecapole (l = 4) terms of order (a_b/a_p)^4 and (a_p/a_out)^4.
  3. Assumes fixed inner binary plane (n_b = z_hat) and fixed outer perturber plane
     (n_out = [0, -sin(i_out), cos(i_out)]):
     valid on timescales t << T_prec,out-bin (~6.7e5 yr for baseline).
     Optionally supports mutual nodal precession of (n_b, n_out) around L_tot!
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np
from scipy.integrate import solve_ivp


def integrate_secular_quadrupole(
    a_p: float,
    e_p0: float,
    i_p0_deg: float,
    Omega_p0_deg: float,
    varpi_p0_deg: float,
    t_end: float,
    n_out: int = 2000,
    m_total: float = 1.0,
    is_binary: bool = True,
    m1: float = 0.5,
    m2: float = 0.5,
    a_b: float = 0.1,
    has_outer: bool = True,
    m_out: float = 0.01,
    a_out: float = 6.0,
    i_out_deg: float = 65.0,
    include_bin_out_precession: bool = False,
    rtol: float = 1e-11,
    atol: float = 1e-13,
) -> Dict[str, np.ndarray]:
    """
    Integrate Milankovitch vectorial equations for (j, e) of the inner test particle.
    """
    n_p = 2.0 * math.pi * math.sqrt(m_total / (a_p**3))
    eta = (m1 * m2) / (m_total**2) if is_binary else 0.0
    omega_bin = n_p * eta * (a_b / a_p) ** 2 if (is_binary and a_b > 0) else 0.0
    omega_out = n_p * (m_out / m_total) * (a_p / a_out) ** 3 if has_outer else 0.0

    # Initial unit vectors of inner binary and outer planet
    nb0 = np.array([0.0, 0.0, 1.0])
    i_out = math.radians(i_out_deg)
    nout0 = np.array([0.0, -math.sin(i_out), math.cos(i_out)])

    # Optional rigid precession of nb and nout around total angular momentum L_tot
    if include_bin_out_precession and is_binary and has_outer and a_b > 0:
        L_b_mag = (m1 * m2 / m_total) * math.sqrt(m_total * a_b)
        L_out_mag = (m_out * m_total / (m_total + m_out)) * math.sqrt((m_total + m_out) * a_out)
        L_tot_vec = L_b_mag * nb0 + L_out_mag * nout0
        L_tot_mag = float(np.linalg.norm(L_tot_vec))
        l_tot_hat = L_tot_vec / L_tot_mag
        n_out_mm = 2.0 * math.pi * math.sqrt((m_total + m_out) / (a_out**3))
        # Quadrupole mutual nodal precession frequency around L_tot:
        # Omega_prec = -(3/4) * n_out * eta * (a_b/a_out)^2 * cos(i_out) * (L_tot / L_b)
        omega_prec = -0.75 * n_out_mm * eta * (a_b / a_out) ** 2 * math.cos(i_out) * (L_tot_mag / L_b_mag)
    else:
        l_tot_hat = np.array([0.0, 0.0, 1.0])
        omega_prec = 0.0

    def rodrigues_rotate(v: np.ndarray, k: np.ndarray, theta: float) -> np.ndarray:
        if theta == 0.0:
            return v
        ct, st = math.cos(theta), math.sin(theta)
        return v * ct + np.cross(k, v) * st + k * np.dot(k, v) * (1.0 - ct)

    # Initial (j, e) vectors of test particle
    inc_p = math.radians(i_p0_deg)
    Omega_p = math.radians(Omega_p0_deg) if i_p0_deg > 0 else 0.0
    omega_p = math.radians(varpi_p0_deg) - Omega_p
    j_mag0 = math.sqrt(1.0 - e_p0**2)

    j0 = j_mag0 * np.array([
        math.sin(inc_p) * math.sin(Omega_p),
        -math.sin(inc_p) * math.cos(Omega_p),
        math.cos(inc_p),
    ])
    e0 = e_p0 * np.array([
        math.cos(Omega_p) * math.cos(omega_p) - math.sin(Omega_p) * math.sin(omega_p) * math.cos(inc_p),
        math.sin(Omega_p) * math.cos(omega_p) + math.cos(Omega_p) * math.sin(omega_p) * math.cos(inc_p),
        math.sin(omega_p) * math.sin(inc_p),
    ])

    y0 = np.concatenate([j0, e0])

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        j = y[0:3]
        e = y[3:6]
        j2 = float(np.dot(j, j))
        jmag = math.sqrt(j2)
        j5 = j2 * j2 * jmag

        nb = rodrigues_rotate(nb0, l_tot_hat, omega_prec * t)
        nout = rodrigues_rotate(nout0, l_tot_hat, omega_prec * t)

        dj = np.zeros(3)
        de = np.zeros(3)

        if omega_bin > 0.0:
            j_dot_nb = float(np.dot(j, nb))
            cos_ib = j_dot_nb / jmag
            dj += -0.75 * omega_bin * (j_dot_nb / j5) * np.cross(nb, j)
            de += (
                0.375
                * omega_bin
                / j5
                * ((5.0 * cos_ib * cos_ib - 1.0) * np.cross(j, e) - 2.0 * j_dot_nb * np.cross(nb, e))
            )

        if omega_out > 0.0:
            j_dot_no = float(np.dot(j, nout))
            e_dot_no = float(np.dot(e, nout))
            dj += 0.75 * omega_out * (j_dot_no * np.cross(j, nout) - 5.0 * e_dot_no * np.cross(e, nout))
            de += 0.75 * omega_out * (
                j_dot_no * np.cross(e, nout)
                + 2.0 * np.cross(j, e)
                - 5.0 * e_dot_no * np.cross(j, nout)
            )

        return np.concatenate([dj, de])

    t_eval = np.linspace(0.0, t_end, n_out + 1)
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="DOP853", t_eval=t_eval, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"Secular ODE failed: {sol.message}")

    j_arr = sol.y[0:3, :].T
    e_arr = sol.y[3:6, :].T
    e_mag = np.linalg.norm(e_arr, axis=1)
    j_mag = np.linalg.norm(j_arr, axis=1)
    constraint_err = np.max(np.abs(j_mag**2 + e_mag**2 - 1.0))
    ortho_err = np.max(np.abs(np.sum(j_arr * e_arr, axis=1)))

    # Inclinations
    i_ref = np.degrees(np.arccos(np.clip(j_arr[:, 2] / j_mag, -1.0, 1.0)))
    i_mut = np.empty_like(i_ref)
    for k, tk in enumerate(sol.t):
        nout_k = rodrigues_rotate(nout0, l_tot_hat, omega_prec * tk)
        i_mut[k] = math.degrees(math.acos(float(np.clip(np.dot(j_arr[k], nout_k) / j_mag[k], -1.0, 1.0))))

    return {
        "t_yr": sol.t,
        "e_sec": e_mag,
        "i_ref_deg": i_ref,
        "i_mut_deg": i_mut,
        "constraint_err": float(constraint_err),
        "ortho_err": float(ortho_err),
    }
