"""
Averaged semi-analytical models for Round 02:
  1. Coplanar Evection Resonance Hamiltonian ODE (Xu & Lai 2016, MNRAS 459, 2925)
     under arbitrary smooth migration of (a_p, a_b, a_out):
     Integrates the exact secular-orbital quadrupole+evection disturbing function
     for (h, k) = (e*cos(theta), e*sin(theta)) where theta = varpi_p - lambda_out,
     resolving both resonance passage and adiabatic resonance capture up to 10^9 yr.
  2. Dynamic Laplace-Transition Secular ODE (time-varying a_b(t) or a_out(t)):
     Extends Milankovitch vectorial quadrupole equations to smoothly varying R(t).
"""

from __future__ import annotations

import math
from typing import Dict

import numpy as np
from scipy.integrate import solve_ivp

G_ASTRO = 4.0 * math.pi**2


def integrate_evection_ode(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float = 0.02,
    theta0_deg: float = 0.0,
    t_end: float = 1e5,
    tau_ab: float = 0.0,   # 0 means constant; negative = shrinking binary
    tau_ap: float = 0.0,   # negative = inward planet migration; positive = outward
    tau_aout: float = 0.0, # negative = inward outer-companion migration
    m_total: float = 1.0,
    m1: float = 0.5,
    m2: float = 0.5,
    n_out: int = 2000,
    rtol: float = 1e-11,
    atol: float = 1e-13,
    method: str = "DOP853",
    stop_if_uncaptured_ab: float = 0.0,
) -> Dict[str, np.ndarray]:
    """
    Integrate the coplanar evection-resonance secular-orbital equations in
    nonsingular Cartesian Poincaré-like variables (X, Y) = (e*cos(theta), e*sin(theta)),
    where theta = varpi_p - lambda_out.
    """
    eta = (m1 * m2) / (m_total**2)

    def params_at(t: float):
        ab = a_b0 * math.exp(t / tau_ab) if tau_ab != 0.0 else a_b0
        ap = a_p0 * math.exp(t / tau_ap) if tau_ap != 0.0 else a_p0
        aout = a_out0 * math.exp(t / tau_aout) if tau_aout != 0.0 else a_out0
        n_p = math.sqrt(G_ASTRO * m_total / (ap**3))
        n_out = math.sqrt(G_ASTRO * (m_total + m_out) / (aout**3))
        w_bin = 0.75 * n_p * eta * (ab / ap) ** 2
        w_zlk = n_p * (m_out / m_total) * (ap / aout) ** 3
        return ab, ap, aout, w_bin, w_zlk, n_out

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        X, Y = float(y[0]), float(y[1])
        e2 = X * X + Y * Y
        if e2 >= 0.995:
            return np.array([0.0, 0.0])
        _, _, _, w_bin, w_zlk, n_out = params_at(t)
        one_m_e2 = 1.0 - e2
        sq = math.sqrt(one_m_e2)
        omega_circ = w_bin / (one_m_e2 * one_m_e2) + 0.75 * w_zlk * sq - n_out
        A_ev = (15.0 / 8.0) * w_zlk * sq
        dX = -(omega_circ - A_ev) * Y
        dY = +(omega_circ + A_ev) * X
        return np.array([dX, dY])

    def event_disrupt(t: float, y: np.ndarray) -> float:
        return 0.95 - math.hypot(y[0], y[1])

    event_disrupt.terminal = True
    event_disrupt.direction = -1

    events = [event_disrupt]
    if stop_if_uncaptured_ab > 0.0 and tau_ab < 0.0:
        # Once a_b drops below stop_if_uncaptured_ab while e < 0.055, resonance was missed; stop early!
        t_check = tau_ab * math.log(stop_if_uncaptured_ab / a_b0)
        def event_missed(t: float, y: np.ndarray) -> float:
            if t < t_check:
                return 1.0
            return math.hypot(y[0], y[1]) - 0.055
        event_missed.terminal = True
        event_missed.direction = 0
        events.append(event_missed)

    th0 = math.radians(theta0_deg)
    y0 = np.array([e_p0 * math.cos(th0), e_p0 * math.sin(th0)])
    t_eval = np.linspace(0.0, t_end, n_out + 1)
    sol = solve_ivp(rhs, (0.0, t_end), y0, method=method, t_eval=t_eval,
                    events=events, rtol=rtol, atol=atol)

    X = sol.y[0]
    Y = sol.y[1]
    e_arr = np.hypot(X, Y)
    theta_deg = np.degrees(np.arctan2(Y, X)) % 360.0
    ab_arr = np.array([params_at(tk)[0] for tk in sol.t])
    ap_arr = np.array([params_at(tk)[1] for tk in sol.t])
    aout_arr = np.array([params_at(tk)[2] for tk in sol.t])

    return {
        "t_yr": sol.t,
        "e_ev": e_arr,
        "theta_deg": theta_deg,
        "a_b": ab_arr,
        "a_p": ap_arr,
        "a_out": aout_arr,
        "e_max": float(np.max(e_arr)),
        "e_final": float(e_arr[-1]),
        "disrupted": bool(len(sol.t_events[0]) > 0),
    }


def integrate_dynamic_laplace_secular(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    i_out_deg: float,
    e_p0: float = 0.02,
    t_end: float = 1e5,
    tau_ab: float = 0.0,
    tau_aout: float = 0.0,
    m_total: float = 1.0,
    m1: float = 0.5,
    m2: float = 0.5,
    n_out: int = 2000,
    rtol: float = 1e-11,
    atol: float = 1e-13,
) -> Dict[str, np.ndarray]:
    """
    Doubly-averaged quadrupole vectorial Milankovitch ODE with smoothly varying
    a_b(t) or a_out(t) for dynamic Laplace-radius crossing (Suite R2-C).
    """
    eta = (m1 * m2) / (m_total**2)
    n_p = 2.0 * math.pi * math.sqrt(m_total / (a_p0**3))
    nb = np.array([0.0, 0.0, 1.0])
    i_out = math.radians(i_out_deg)
    nout = np.array([0.0, -math.sin(i_out), math.cos(i_out)])

    j0 = np.array([0.0, 0.0, math.sqrt(1.0 - e_p0**2)])
    e0 = np.array([e_p0, 0.0, 0.0])
    y0 = np.concatenate([j0, e0])

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        j = y[0:3]
        e = y[3:6]
        j2 = float(np.dot(j, j))
        jmag = math.sqrt(max(j2, 1e-16))
        j5 = j2 * j2 * jmag

        ab = a_b0 * math.exp(t / tau_ab) if tau_ab != 0.0 else a_b0
        aout = a_out0 * math.exp(t / tau_aout) if tau_aout != 0.0 else a_out0

        omega_bin = n_p * eta * (ab / a_p0) ** 2 if ab > 0.0 else 0.0
        omega_out = n_p * (m_out / m_total) * (a_p0 / aout) ** 3

        dj = np.zeros(3)
        de = np.zeros(3)
        if omega_bin > 0.0:
            j_dot_nb = float(np.dot(j, nb))
            cos_ib = j_dot_nb / jmag
            dj += -0.75 * omega_bin * (j_dot_nb / j5) * np.cross(nb, j)
            de += 0.375 * omega_bin / j5 * (
                (5.0 * cos_ib * cos_ib - 1.0) * np.cross(j, e)
                - 2.0 * j_dot_nb * np.cross(nb, e)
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
    j_arr = sol.y[0:3, :].T
    e_arr = sol.y[3:6, :].T
    e_mag = np.linalg.norm(e_arr, axis=1)
    j_mag = np.linalg.norm(j_arr, axis=1)
    ab_arr = a_b0 * np.exp(sol.t / tau_ab) if tau_ab != 0.0 else np.full_like(sol.t, a_b0)
    aout_arr = a_out0 * np.exp(sol.t / tau_aout) if tau_aout != 0.0 else np.full_like(sol.t, a_out0)
    R_arr = (eta * m_total / m_out) * (ab_arr**2 * aout_arr**3) / (a_p0**5)
    return {
        "t_yr": sol.t,
        "e_sec": e_mag,
        "i_bin_deg": np.degrees(np.arccos(np.clip(j_arr[:, 2] / j_mag, -1.0, 1.0))),
        "a_b": ab_arr,
        "a_out": aout_arr,
        "R_ratio": R_arr,
        "e_max": float(np.max(e_mag)),
    }
