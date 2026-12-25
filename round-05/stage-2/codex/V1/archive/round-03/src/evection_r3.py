"""
Round 03 Averaged Evection Resonance Model, Switched Disk Damping,
Unified Five-Outcome Event Classifier, and Statistical Helpers.

Fixes Round 02 Erratum E2-Code: exact Lagrange coefficient A_ev = (15/4)*w_zlk*sqrt(1-e^2)
(with legacy_factor=True option to reproduce Round 02's 15/8 for B0 trajectory audits).
"""

from __future__ import annotations

import ctypes
import math
import os
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp

G_ASTRO = 4.0 * math.pi**2
SEED_R3 = 20261224

_C_LIB = None
_SRC_DIR = os.path.dirname(os.path.abspath(__file__))
_SO_PATH = os.path.join(_SRC_DIR, "libevection_r3.so")
_C_PATH = os.path.join(_SRC_DIR, "evection_kernel.c")
if (not os.path.exists(_SO_PATH)) and os.path.exists(_C_PATH):
    try:
        import subprocess
        subprocess.run(
            ["gcc", "-O3", "-shared", "-fPIC", _C_PATH, "-lm", "-o", _SO_PATH],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
    except Exception:
        pass
if os.path.exists(_SO_PATH):
    try:
        _C_LIB = ctypes.CDLL(_SO_PATH)
        _dbl_p = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        _int_p = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
        _C_LIB.integrate_evection_c.argtypes = [
            ctypes.c_int, ctypes.c_int, _dbl_p, _dbl_p, _dbl_p,
            ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double,
            _dbl_p, _dbl_p, _int_p, _dbl_p,
        ]
        _C_LIB.integrate_evection_c.restype = None
    except Exception:
        _C_LIB = None


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> Tuple[float, float, float]:
    """Return (p_hat, lower, upper) for binomial proportion using 95% Wilson interval."""
    if n <= 0:
        return (float("nan"), float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (p, max(0.0, center - half), min(1.0, center + half))


def evection_reference_scales(
    m_out: float,
    a_out: float,
    a_b_res: float = 0.10,
    m1: float = 0.5,
    m2: float = 0.5,
) -> Dict[str, float]:
    """
    Exact analytical evection resonance location and dimensionless reference scales
    at eta_ref = 0 (away from the zero-frequency separatrix limit eta = +/- 1).
    """
    m_b = m1 + m2
    eta_b = (m1 * m2) / (m_b * m_b)
    n_out = math.sqrt(G_ASTRO * (m_b + m_out) / (a_out**3))

    # Solve w_bin + 0.75 * w_zlk = n_out for a_p_res
    ap = (0.75 * math.sqrt(G_ASTRO * m_b) * eta_b * (a_b_res**2) / n_out) ** (2.0 / 7.0)
    for _ in range(60):
        n_p = math.sqrt(G_ASTRO * m_b / (ap**3))
        w_bin = 0.75 * n_p * eta_b * ((a_b_res / ap) ** 2)
        w_zlk = n_p * (m_out / m_b) * ((ap / a_out) ** 3)
        f = w_bin + 0.75 * w_zlk - n_out
        df = -3.5 * w_bin / ap + 1.5 * 0.75 * w_zlk / ap
        ap -= f / df

    n_p = math.sqrt(G_ASTRO * m_b / (ap**3))
    w_bin = 0.75 * n_p * eta_b * ((a_b_res / ap) ** 2)
    w_zlk = n_p * (m_out / m_b) * ((ap / a_out) ** 3)
    eps_res = 0.75 * w_zlk / w_bin
    e_scale = math.sqrt(5.0 * eps_res)
    w_lib_ref = 7.5 * w_zlk  # = 2 * A_ev_res = 2 * (15/4) * w_zlk
    T_lib_ref = 2.0 * math.pi / w_lib_ref
    return {
        "m_out": m_out,
        "a_out": a_out,
        "a_b_res": a_b_res,
        "a_p_res": ap,
        "n_p": n_p,
        "n_out": n_out,
        "w_bin_res": w_bin,
        "w_zlk_res": w_zlk,
        "eps_res": eps_res,
        "e_scale": e_scale,
        "w_lib_ref": w_lib_ref,
        "T_lib_ref": T_lib_ref,
    }


def tau_ab_from_adiabatic_A(A_param: float, scales: Dict[str, float]) -> float:
    """Return shrinking binary timescale tau_ab (< 0) matching adiabatic parameter A."""
    w_bin = scales["w_bin_res"]
    w_lib = scales["w_lib_ref"]
    # |ddelta/dt|_res = 2 * w_bin / |tau_ab|  =>  |tau_ab| = 2 * A * w_bin / w_lib^2
    return -2.0 * A_param * w_bin / (w_lib * w_lib)


def tau_e_from_damping_D(D_param: float, scales: Dict[str, float]) -> float:
    """Return eccentricity damping timescale tau_e (> 0; 0 means no damping) for D = 1/(tau_e * w_lib_ref)."""
    if D_param <= 0.0:
        return 0.0
    return 1.0 / (D_param * scales["w_lib_ref"])


def setup_sweep_window(
    scales: Dict[str, float],
    A_param: float,
    eta_start: float = 4.0,
    eta_end_target: float = -12.0,
    min_post_lib_cycles: float = 15.0,
) -> Dict[str, float]:
    """
    Compute exact binary shrinkage start a_b0, crossing times (t_in at eta=+1, t_res at eta=0),
    switch time t_sw (at eta=+1.5), and end time t_end guaranteeing both eta_end <= eta_end_target
    and >= min_post_lib_cycles reference libration periods after t_res.
    """
    tau_ab = tau_ab_from_adiabatic_A(A_param, scales)
    w_bin_res = scales["w_bin_res"]
    w_lib = scales["w_lib_ref"]
    T_lib = scales["T_lib_ref"]
    a_b_res = scales["a_b_res"]

    # eta(t) = 2 * delta(t) / w_lib_ref = 2 * (w_bin(t) - w_bin_res) / w_lib_ref
    # => w_bin(t) / w_bin_res = 1 + eta * w_lib / (2 * w_bin_res)
    def ab_for_eta(eta_val: float) -> float:
        ratio = 1.0 + eta_val * w_lib / (2.0 * w_bin_res)
        ratio = max(ratio, 0.25)  # floor for very large eps
        return a_b_res * math.sqrt(ratio)

    a_b0 = ab_for_eta(eta_start)
    a_b_sw = ab_for_eta(1.5)
    a_b_in = ab_for_eta(1.0)
    a_b_end_eta = ab_for_eta(eta_end_target)

    t_sw = tau_ab * math.log(a_b_sw / a_b0)
    t_in = tau_ab * math.log(a_b_in / a_b0)
    t_res = tau_ab * math.log(a_b_res / a_b0)
    t_end_eta = tau_ab * math.log(a_b_end_eta / a_b0)
    t_end = max(t_end_eta, t_res + min_post_lib_cycles * T_lib)
    a_b_end = a_b0 * math.exp(t_end / tau_ab)
    eta_end_actual = 2.0 * w_bin_res * ((a_b_end / a_b_res) ** 2 - 1.0) / w_lib

    return {
        "tau_ab": tau_ab,
        "a_b0": a_b0,
        "a_b_end": a_b_end,
        "t_sw": t_sw,
        "w_sw": 0.25 * T_lib,
        "t_in": t_in,
        "t_res": t_res,
        "t_end": t_end,
        "eta_start": eta_start,
        "eta_end_actual": eta_end_actual,
    }


def damping_rate_at(t: float, tau_e: float, mode: str, t_sw: float, w_sw: float) -> float:
    """Smooth switched damping rate gamma(t) = S(t) / tau_e."""
    if tau_e <= 0.0 or mode == "none":
        return 0.0
    g0 = 1.0 / tau_e
    if mode == "continuous":
        return g0
    arg = max(-40.0, min(40.0, (t - t_sw) / max(w_sw, 1e-12)))
    s_pre = 0.5 * (1.0 - math.tanh(arg))
    if mode == "pre_only":
        return g0 * s_pre
    if mode == "in_res_only":
        return g0 * (1.0 - s_pre)
    raise ValueError(f"Unknown damping mode: {mode}")


def solve_damped_equilibrium(
    ab: float,
    ap: float,
    aout: float,
    m_out: float,
    gamma: float,
    m1: float = 0.5,
    m2: float = 0.5,
) -> Optional[Tuple[float, float]]:
    """
    Analytically solve for the stable damped evection fixed point (e_eq, theta_eq_rad in [0, 2pi)).
    Exact condition: omega_circ(e)^2 + gamma^2 = A_ev(e)^2 with omega_circ > 0.
    Returns None if gamma >= A_ev (no resonant equilibrium exists).
    """
    m_b = m1 + m2
    eta_b = (m1 * m2) / (m_b * m_b)
    n_p = math.sqrt(G_ASTRO * m_b / (ap**3))
    n_out = math.sqrt(G_ASTRO * (m_b + m_out) / (aout**3))
    w_bin = 0.75 * n_p * eta_b * ((ab / ap) ** 2)
    w_zlk = n_p * (m_out / m_b) * ((ap / aout) ** 3)

    A0 = 3.75 * w_zlk
    if gamma >= A0:
        return None

    # Solve f(e2) = w_bin/(1-e2)^2 + 0.75*w_zlk*sqrt(1-e2) - n_out - sqrt(A_ev(e)^2 - gamma^2) = 0
    # Valid domain: 1 - e2 > (gamma/A0)^2 => e2 < 1 - (gamma/A0)^2
    e2_max = min(0.95, 1.0 - (gamma / A0) ** 2 - 1e-10)
    if e2_max <= 0.0:
        return None

    def f(e2: float) -> float:
        sq = math.sqrt(1.0 - e2)
        A = A0 * sq
        if A <= gamma:
            return 1e9
        w_circ = w_bin / ((1.0 - e2) ** 2) + 0.75 * w_zlk * sq - n_out
        return w_circ - math.sqrt(A * A - gamma * gamma)

    f0 = f(0.0)
    fm = f(e2_max)
    if f0 > 0.0 or fm < 0.0:
        return None

    lo, hi = 0.0, e2_max
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    e2 = 0.5 * (lo + hi)
    e_eq = math.sqrt(e2)
    sq = math.sqrt(1.0 - e2)
    A = A0 * sq
    # Exact resonant angle theta = 2*theta1 satisfies:
    # e*dot(e) = A*e^2*sin(theta) - gamma*e^2 = 0 => sin(theta) = gamma / A
    # stable branch has cos(theta) = -sqrt(1 - (gamma/A)^2) < 0 (around pi)
    sin_th = min(1.0, max(-1.0, gamma / A))
    cos_th = -math.sqrt(max(0.0, 1.0 - sin_th * sin_th))
    theta_eq = math.atan2(sin_th, cos_th) % (2.0 * math.pi)
    return (e_eq, theta_eq)


def integrate_evection_single(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float,
    theta0_deg: float,
    t_end: float,
    tau_ab: float,
    tau_e: float = 0.0,
    damp_mode: str = "none",
    t_sw: float = 0.0,
    w_sw: float = 1.0,
    m1: float = 0.5,
    m2: float = 0.5,
    n_out: int = 1200,
    rtol: float = 1e-11,
    atol: float = 1e-13,
    method: str = "DOP853",
    legacy_factor: bool = False,
    stop_if_uncaptured_ab: float = 0.0,
) -> Dict[str, np.ndarray]:
    """High-precision single-trajectory DOP853/RK45 evection integrator for B0 and validation."""
    m_b = m1 + m2
    eta_b = (m1 * m2) / (m_b * m_b)
    n_p = math.sqrt(G_ASTRO * m_b / (a_p0**3))
    n_out_freq = math.sqrt(G_ASTRO * (m_b + m_out) / (a_out0**3))
    w_zlk = n_p * (m_out / m_b) * ((a_p0 / a_out0) ** 3)
    aev_coeff = (15.0 / 8.0) if legacy_factor else (15.0 / 4.0)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        X, Y = float(y[0]), float(y[1])
        e2 = X * X + Y * Y
        if e2 >= 0.99:
            return np.array([0.0, 0.0])
        ab = a_b0 * math.exp(t / tau_ab) if tau_ab != 0.0 else a_b0
        w_bin = 0.75 * n_p * eta_b * ((ab / a_p0) ** 2)
        one_m_e2 = 1.0 - e2
        sq = math.sqrt(one_m_e2)
        w_circ = w_bin / (one_m_e2 * one_m_e2) + 0.75 * w_zlk * sq - n_out_freq
        A_ev = aev_coeff * w_zlk * sq
        gamma = damping_rate_at(t, tau_e, damp_mode, t_sw, w_sw)
        dX = -(w_circ - A_ev) * Y - gamma * X
        dY = +(w_circ + A_ev) * X - gamma * Y
        return np.array([dX, dY])

    def event_disrupt(t: float, y: np.ndarray) -> float:
        return 0.90 - math.hypot(y[0], y[1])

    event_disrupt.terminal = True
    event_disrupt.direction = -1
    events = [event_disrupt]

    if stop_if_uncaptured_ab > 0.0 and tau_ab < 0.0:
        t_check = tau_ab * math.log(stop_if_uncaptured_ab / a_b0)
        def event_missed(t: float, y: np.ndarray) -> float:
            if t < t_check:
                return 1.0
            return math.hypot(y[0], y[1]) - 0.055
        event_missed.terminal = True
        event_missed.direction = 0
        events.append(event_missed)

    # Note: theta = 2*theta1 = 2*(varpi_p - lambda_out), so theta1 = theta/2
    th1_0 = 0.5 * math.radians(theta0_deg)
    y0 = np.array([e_p0 * math.cos(th1_0), e_p0 * math.sin(th1_0)])
    t_eval = np.linspace(0.0, t_end, n_out + 1)
    sol = solve_ivp(rhs, (0.0, t_end), y0, method=method, t_eval=t_eval,
                    events=events, rtol=rtol, atol=atol)
    X = sol.y[0]
    Y = sol.y[1]
    e_arr = np.hypot(X, Y)
    ab_arr = a_b0 * np.exp(sol.t / tau_ab) if tau_ab != 0.0 else np.full_like(sol.t, a_b0)
    return {
        "t_yr": sol.t,
        "X": X,
        "Y": Y,
        "e": e_arr,
        "a_b": ab_arr,
        "disrupted_event": bool(len(sol.t_events[0]) > 0),
        "early_stopped": bool(len(events) > 1 and len(sol.t_events[1]) > 0),
    }


def integrate_evection_ensemble(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float,
    theta0_deg_array: np.ndarray,
    t_end: float,
    tau_ab: float,
    tau_e: float = 0.0,
    damp_mode: str = "none",
    t_sw: float = 0.0,
    w_sw: float = 1.0,
    m1: float = 0.5,
    m2: float = 0.5,
    n_out: int = 800,
    steps_per_lib: float = 120.0,
    T_lib_ref: Optional[float] = None,
    legacy_factor: bool = False,
) -> Dict[str, np.ndarray]:
    """
    Vectorized RK4 integrator advancing N initial resonant phases simultaneously.
    Sub-steps adaptively based on instantaneous max angular frequency across active trajectories.
    Verified against DOP853 (rtol=1e-12, atol=1e-14) in V-R3-1.
    """
    m_b = m1 + m2
    eta_b = (m1 * m2) / (m_b * m_b)
    n_p = math.sqrt(G_ASTRO * m_b / (a_p0**3))
    n_out_freq = math.sqrt(G_ASTRO * (m_b + m_out) / (a_out0**3))
    w_zlk = n_p * (m_out / m_b) * ((a_p0 / a_out0) ** 3)
    aev_coeff = (15.0 / 8.0) if legacy_factor else (15.0 / 4.0)
    if T_lib_ref is None:
        T_lib_ref = 2.0 * math.pi / (7.5 * w_zlk)

    N = len(theta0_deg_array)
    th1_0 = 0.5 * np.radians(theta0_deg_array)
    X = e_p0 * np.cos(th1_0)
    Y = e_p0 * np.sin(th1_0)
    disrupted = np.zeros(N, dtype=bool)
    t_disrupt = np.full(N, np.nan)

    t_grid = np.ascontiguousarray(np.linspace(0.0, t_end, n_out + 1), dtype=np.float64)
    X_hist = np.empty((n_out + 1, N), dtype=np.float64)
    Y_hist = np.empty((n_out + 1, N), dtype=np.float64)
    dt_max_base = T_lib_ref / steps_per_lib

    if _C_LIB is not None:
        mode_map = {"none": 0, "pre_only": 1, "in_res_only": 2, "continuous": 3}
        X0_c = np.ascontiguousarray(X, dtype=np.float64)
        Y0_c = np.ascontiguousarray(Y, dtype=np.float64)
        dis_c = np.zeros(N, dtype=np.int32)
        tdis_c = np.full(N, np.nan, dtype=np.float64)
        _C_LIB.integrate_evection_c(
            int(N), int(n_out), t_grid, X0_c, Y0_c,
            float(a_b0), float(a_p0), float(tau_ab),
            float(0.75 * n_p * eta_b), float(w_zlk), float(n_out_freq), float(aev_coeff),
            float(tau_e), int(mode_map[damp_mode]), float(t_sw), float(w_sw),
            float(dt_max_base), float(0.015),
            X_hist, Y_hist, dis_c, tdis_c,
        )
        ab_grid = a_b0 * np.exp(t_grid / tau_ab) if tau_ab != 0.0 else np.full_like(t_grid, a_b0)
        return {
            "t_yr": t_grid,
            "X": X_hist,
            "Y": Y_hist,
            "a_b": ab_grid,
            "disrupted": dis_c.astype(bool),
            "t_disrupt": tdis_c,
        }

    X_hist[0] = X
    Y_hist[0] = Y

    def deriv(t: float, x: np.ndarray, y: np.ndarray, active: np.ndarray):
        ab = a_b0 * math.exp(t / tau_ab) if tau_ab != 0.0 else a_b0
        w_bin = 0.75 * n_p * eta_b * ((ab / a_p0) ** 2)
        gamma = damping_rate_at(t, tau_e, damp_mode, t_sw, w_sw)
        e2 = np.minimum(x * x + y * y, 0.98)
        one_m_e2 = 1.0 - e2
        sq = np.sqrt(one_m_e2)
        w_circ = w_bin / (one_m_e2 * one_m_e2) + 0.75 * w_zlk * sq - n_out_freq
        A_ev = aev_coeff * w_zlk * sq
        dx = -(w_circ - A_ev) * y - gamma * x
        dy = +(w_circ + A_ev) * x - gamma * y
        dx = np.where(active, dx, 0.0)
        dy = np.where(active, dy, 0.0)
        return dx, dy

    dt_max_base = T_lib_ref / steps_per_lib

    for k in range(n_out):
        t0 = float(t_grid[k])
        t1 = float(t_grid[k + 1])
        t = t0
        while t < t1 - 1e-12 * max(1.0, t1):
            active = ~disrupted
            if not np.any(active):
                break
            ab_now = a_b0 * math.exp(t / tau_ab) if tau_ab != 0.0 else a_b0
            w_bin_now = 0.75 * n_p * eta_b * ((ab_now / a_p0) ** 2)
            e2_max_act = float(np.max(X[active] ** 2 + Y[active] ** 2))
            one_m = max(1.0 - min(e2_max_act, 0.95), 0.05)
            w_max = abs(w_bin_now / (one_m * one_m) - n_out_freq) + 4.0 * w_zlk + (1.0 / tau_e if tau_e > 0 else 0.0)
            dt_freq = 0.015 / max(w_max, 1e-12)
            dt = min(t1 - t, dt_max_base, dt_freq)

            k1x, k1y = deriv(t, X, Y, active)
            k2x, k2y = deriv(t + 0.5 * dt, X + 0.5 * dt * k1x, Y + 0.5 * dt * k1y, active)
            k3x, k3y = deriv(t + 0.5 * dt, X + 0.5 * dt * k2x, Y + 0.5 * dt * k2y, active)
            k4x, k4y = deriv(t + dt, X + dt * k3x, Y + dt * k3y, active)

            X = X + (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            Y = Y + (dt / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
            t += dt

            newly = active & ((X * X + Y * Y) >= 0.90 * 0.90)
            if np.any(newly):
                disrupted |= newly
                t_disrupt[newly] = t

        X_hist[k + 1] = X
        Y_hist[k + 1] = Y

    ab_grid = a_b0 * np.exp(t_grid / tau_ab) if tau_ab != 0.0 else np.full_like(t_grid, a_b0)
    return {
        "t_yr": t_grid,
        "X": X_hist,
        "Y": Y_hist,
        "a_b": ab_grid,
        "disrupted": disrupted,
        "t_disrupt": t_disrupt,
    }


def classify_evection_trajectory(
    t: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
    a_b: np.ndarray,
    scales: Dict[str, float],
    t_in: float,
    t_res: float,
    tau_e_late: float = 0.0,
    disrupted_flag: bool = False,
    thresholds_deg: Tuple[float, ...] = (120.0, 150.0, 160.0, 170.0),
    primary_thresh_deg: float = 160.0,
) -> Dict[str, object]:
    """
    Preregistered unified five-outcome classifier (v1.0-prereg Sec. 1.2):
      1. disruption (with captured_before_disruption history)
      2. sustained_capture (late window >= 10 local libration periods, unwrapped lock + optional damped eq.)
      3. temporary_capture (locked >= 3 local libration periods post-entry then unlocked)
      4. passage
      5. indeterminate
    Also returns sensitivity classifications for all thresholds_deg and entry/final eccentricities.
    """
    e = np.hypot(X, Y)
    if len(t) < 20 or np.any(~np.isfinite(e)):
        return {
            "outcome": "indeterminate",
            "captured_primary": False,
            "captured_before_disruption": False,
            "damped_equilibrium": False,
            "e_in": float("nan"),
            "e_max": float("nan"),
            "e_final": float("nan"),
            "A_theta_late_deg": float("nan"),
            "dtheta_unw_late_deg": float("nan"),
            "n_lib_late": 0.0,
            "t_event": float("nan"),
            "thresh_locked": {th: False for th in thresholds_deg},
        }

    w_lib_ref = scales["w_lib_ref"]
    T_lib_ref = scales["T_lib_ref"]
    w_bin_res = scales["w_bin_res"]
    a_b_res = scales["a_b_res"]
    a_p = scales["a_p_res"]
    a_out = scales["a_out"]
    m_out = scales["m_out"]

    # Primary resonant angle theta = 2*(varpi_p - lambda_out) = 2*atan2(Y, X)
    theta1 = np.arctan2(Y, X)
    theta = np.arctan2(np.sin(2.0 * theta1), np.cos(2.0 * theta1))
    theta_unw = np.unwrap(theta)

    # Entry eccentricity at t_in
    idx_in = int(np.searchsorted(t, t_in))
    idx_in = min(max(idx_in, 0), len(t) - 1)
    e_in = float(e[idx_in])
    e_max = float(np.max(e))
    e_final = float(e[-1])

    # Local libration period in the late regime: T_lib_local = T_lib_ref / sqrt(max(1 - eta, 1))
    eta_arr = 2.0 * w_bin_res * ((a_b / a_b_res) ** 2 - 1.0) / w_lib_ref
    eta_late = float(np.median(eta_arr[max(0, int(0.8 * len(t))):]))
    T_lib_local = T_lib_ref / math.sqrt(max(1.0, 1.0 - eta_late))
    # Use conservative evaluation period bounded below by 0.5*T_lib_ref
    T_lib_eval = max(T_lib_local, 0.50 * T_lib_ref)

    def check_window_lock(i0: int, i1: int, thresh_deg: float, require_reversals: bool = True) -> Tuple[bool, float, float, float]:
        """Check whether [i0:i1] is phase-locked without full circulation or monotonic slow drift."""
        if i1 - i0 < 10:
            return (False, 180.0, 999.0, float("nan"))
        th_seg = theta[i0:i1]
        unw_seg = theta_unw[i0:i1]
        if float(np.max(e[i0:i1])) < 1e-6:
            return (False, 180.0, 0.0, float("nan"))
        c_mean = math.atan2(float(np.mean(np.sin(th_seg))), float(np.mean(np.cos(th_seg))))
        diff = np.arctan2(np.sin(th_seg - c_mean), np.cos(th_seg - c_mean))
        amp_deg = float(np.degrees(np.max(np.abs(diff))))
        drift_deg = float(np.degrees(np.max(unw_seg) - np.min(unw_seg)))
        net_drift_deg = abs(float(np.degrees(unw_seg[-1] - unw_seg[0])))
        locked = (amp_deg < thresh_deg) and (drift_deg < 2.0 * thresh_deg)
        if locked and require_reversals:
            # Exclude monotonic slow circulation: require either >=2 reversals of dtheta/dt
            # OR negligible net drift (<20 deg, e.g. overdamped fixed point)
            du = np.diff(unw_seg)
            nz = du[np.abs(du) > 1e-9]
            reversals = int(np.sum(np.sign(nz[:-1]) * np.sign(nz[1:]) < 0)) if len(nz) >= 3 else 0
            if reversals < 2 and net_drift_deg > 20.0:
                locked = False
        return (locked, amp_deg, drift_deg, math.degrees(c_mean) % 360.0)

    def has_temporary_lock(t_limit: float, min_cycles: float = 3.0) -> Tuple[bool, float]:
        """Check whether trajectory locked for >= min_cycles*T_lib_eval after t_in before t_limit."""
        mask = (t >= t_in) & (t <= t_limit)
        idxs = np.where(mask)[0]
        if len(idxs) < 20:
            return (False, float("nan"))
        dt_med = float(np.median(np.diff(t[idxs])))
        win_pts = max(12, int(round((min_cycles * T_lib_eval) / max(dt_med, 1e-12))))
        if win_pts >= len(idxs):
            return (False, float("nan"))
        step_pts = max(1, win_pts // 4)
        for start in range(idxs[0], idxs[-1] - win_pts + 1, step_pts):
            end = start + win_pts
            lk, amp, drift, _ = check_window_lock(start, end, primary_thresh_deg, require_reversals=True)
            if lk:
                return (True, float(t[start]))
        return (False, float("nan"))

    # 1. Check Disruption (highest precedence)
    is_disrupted = bool(disrupted_flag or (e_max >= 0.90))
    if is_disrupted:
        idx_dis = int(np.argmax(e >= 0.90)) if np.any(e >= 0.90) else len(t) - 1
        t_dis = float(t[idx_dis])
        cap_before, _ = has_temporary_lock(t_dis, min_cycles=3.0)
        return {
            "outcome": "disruption",
            "captured_primary": False,
            "captured_before_disruption": cap_before,
            "damped_equilibrium": False,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": float("nan"),
            "dtheta_unw_late_deg": float("nan"),
            "n_lib_late": 0.0,
            "t_event": t_dis,
            "thresh_locked": {th: False for th in thresholds_deg},
        }

    # Check post-crossing span: require >= 10 local libration periods AND >= 8 reference periods
    post_span = float(t[-1] - t_res)
    n_lib_post = post_span / T_lib_eval
    if n_lib_post < 10.0 or (post_span / T_lib_ref) < 8.0:
        return {
            "outcome": "indeterminate",
            "captured_primary": False,
            "captured_before_disruption": False,
            "damped_equilibrium": False,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": float("nan"),
            "dtheta_unw_late_deg": float("nan"),
            "n_lib_late": n_lib_post,
            "t_event": float("nan"),
            "thresh_locked": {th: False for th in thresholds_deg},
        }

    # Late lock window W_late = [t_end - 10*T_lib_eval, t_end]
    t_late_start = max(t_res, float(t[-1]) - 10.0 * T_lib_eval)
    i_late = int(np.searchsorted(t, t_late_start))
    i_late = min(i_late, len(t) - 15)

    thresh_locked: Dict[float, bool] = {}
    amp_late = 180.0
    drift_late = 999.0
    center_late = float("nan")
    for th in thresholds_deg:
        lk, amp, drift, ctr = check_window_lock(i_late, len(t), th)
        thresh_locked[th] = lk
        if abs(th - primary_thresh_deg) < 1e-6:
            amp_late = amp
            drift_late = drift
            center_late = ctr

    # Check damped equilibrium tracking under strong damping
    damped_eq_flag = False
    if tau_e_late > 0.0:
        gamma_late = 1.0 / tau_e_late
        eq_end = solve_damped_equilibrium(float(a_b[-1]), a_p, a_out, m_out, gamma_late)
        if eq_end is not None:
            e_eq, th_eq = eq_end
            # Check distance in (e cos(theta), e sin(theta)) over late window
            e_late_mean = float(np.mean(e[i_late:]))
            th_diff = abs(math.atan2(math.sin(math.radians(center_late) - th_eq),
                                     math.cos(math.radians(center_late) - th_eq))) if math.isfinite(center_late) else math.pi
            dth_dt = abs(float(theta_unw[-1] - theta_unw[i_late])) / max(float(t[-1] - t[i_late]), 1e-12)
            if (e_eq > 0.015 and abs(e_late_mean - e_eq) < 0.25 * e_eq
                    and th_diff < math.radians(35.0) and dth_dt < 0.2 * w_lib_ref):
                damped_eq_flag = True

    # 2. Sustained capture
    locked_primary = bool(thresh_locked[primary_thresh_deg] or damped_eq_flag)
    # Guard against near-zero damped circular decay at origin mimicking static angle
    if locked_primary and float(np.mean(e[i_late:])) < max(0.01, 0.25 * scales["e_scale"]) and not damped_eq_flag:
        # Check whether angle is actually locked near pi (within 75 deg) and not drifting
        pi_dist = abs(math.atan2(math.sin(math.radians(center_late) - math.pi),
                                 math.cos(math.radians(center_late) - math.pi))) if math.isfinite(center_late) else math.pi
        if pi_dist > math.radians(75.0) or float(np.max(e[i_late:])) < 1e-4:
            locked_primary = False
            for th in thresholds_deg:
                thresh_locked[th] = False

    if locked_primary:
        return {
            "outcome": "sustained_capture",
            "captured_primary": True,
            "captured_before_disruption": False,
            "damped_equilibrium": damped_eq_flag,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": amp_late,
            "dtheta_unw_late_deg": drift_late,
            "n_lib_late": n_lib_post,
            "t_event": t_res,
            "thresh_locked": thresh_locked,
        }

    # 3. Temporary capture (locked >= 3 local periods then unlocked)
    temp_lk, t_temp = has_temporary_lock(float(t[i_late]), min_cycles=3.0)
    if temp_lk:
        return {
            "outcome": "temporary_capture",
            "captured_primary": False,
            "captured_before_disruption": False,
            "damped_equilibrium": False,
            "e_in": e_in,
            "e_max": e_max,
            "e_final": e_final,
            "A_theta_late_deg": amp_late,
            "dtheta_unw_late_deg": drift_late,
            "n_lib_late": n_lib_post,
            "t_event": t_temp,
            "thresh_locked": thresh_locked,
        }

    # 4. Passage
    return {
        "outcome": "passage",
        "captured_primary": False,
        "captured_before_disruption": False,
        "damped_equilibrium": False,
        "e_in": e_in,
        "e_max": e_max,
        "e_final": e_final,
        "A_theta_late_deg": amp_late,
        "dtheta_unw_late_deg": drift_late,
        "n_lib_late": n_lib_post,
        "t_event": t_res,
        "thresh_locked": thresh_locked,
    }
