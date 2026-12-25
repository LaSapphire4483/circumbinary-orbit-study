"""
Round 05 Stage 2 (Neon Independent) — Isolated Common Module.
Strictly writes ONLY under round-05/stage-2/neon/.
Imports read-only analytical & integration primitives from round-04/src/common_r4.py.
"""

from __future__ import annotations

import math
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import rebound
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator
from scipy.optimize import least_squares

# Isolated Stage 2 Neon directory tree
SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S2_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S2_DATA = os.path.join(S2_DIR, "data")
S2_TS = os.path.join(S2_DATA, "timeseries")
S2_FIG = os.path.join(S2_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S2_DIR, "..", "..", ".."))

os.makedirs(S2_TS, exist_ok=True)
os.makedirs(S2_FIG, exist_ok=True)

R4_SRC = os.path.join(REPO_ROOT, "round-04", "src")
R3_SRC = os.path.join(REPO_ROOT, "round-03", "src")
for _p in (R4_SRC, R3_SRC):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from common_r4 import (  # noqa: E402
    G_ASTRO,
    _apply_binary_homothety,
    _bary_state,
    _measure_short_period_mean_state,
    _osculating_elements_rel,
    _rebind_whfast,
    classify_evection_r4,
    evection_reference_scales,
    exact_mcnemar_pvalue,
    extract_cartesian_dict,
    integrate_evection_highorder_ode,
    setup_sweep_window,
    solve_mean_matched_planet_state,
    wilson_ci,
)

PREREG_S2_VERSION = "v1.0-r5s2-neon-prereg"
SEED_V1 = 2026122455


def compute_unwrapped_theta_deg(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Compute unwrapped outer evection resonant angle theta = 2*(varpi_p - lambda_out) in degrees."""
    theta1 = np.arctan2(Y, X)
    theta = np.arctan2(np.sin(2.0 * theta1), np.cos(2.0 * theta1))
    return np.degrees(np.unwrap(theta))


def compute_unpadded_sm_efinal(X: np.ndarray, Y: np.ndarray, window_pts: int) -> float:
    """Compute trailing unpadded boxcar-mean terminal eccentricity (avoids convolve mode='same' zero-padding)."""
    if len(X) == 0 or np.any(~np.isfinite(X)) or np.any(~np.isfinite(Y)):
        return float("nan")
    w = min(max(1, int(window_pts)), len(X))
    return float(math.hypot(float(np.mean(X[-w:])), float(np.mean(Y[-w:]))))


def jacobi_constant_cr3bp(
    a_b: float,
    x: float,
    y: float,
    vx: float,
    vy: float,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    m1: float = 0.5,
    m2: float = 0.5,
) -> Dict[str, float]:
    """
    Exact planar CR3BP rotating-frame Jacobi constant C_J = -2*E + 2*n_b*L_z
    in barycentric inertial coordinates for a circular binary of separation a_b.
    """
    m_b = m1 + m2
    n_b = math.sqrt(G_ASTRO * m_b / (a_b**3))
    r1 = math.hypot(x - x1, y - y1)
    r2 = math.hypot(x - x2, y - y2)
    v2 = vx * vx + vy * vy
    E_inert = 0.5 * v2 - G_ASTRO * m1 / r1 - G_ASTRO * m2 / r2
    L_z = x * vy - y * vx
    C_J = -2.0 * E_inert + 2.0 * n_b * L_z
    T_b = C_J / (G_ASTRO * m_b / a_b)
    return {
        "E_inert": float(E_inert),
        "L_z": float(L_z),
        "C_J": float(C_J),
        "T_b": float(T_b),
        "n_b": float(n_b),
    }


def measure_surface_point_v1(args: Tuple) -> Dict[str, object]:
    """
    Measure perturber-off 3-body free apsidal precession w_4b(a_b, e) around circular binary
    using the exact frozen Stage 1 algorithm, with full timing and diagnostic logging.
    """
    t0 = time.perf_counter()
    slabel, a_out, a_p_target, a_b, e_val, w_bin_approx, has_outer = args
    dt_cal = 1.25e-4 if a_p_target < 0.32 else 2.5e-4
    r0, v0, st = solve_mean_matched_planet_state(
        a_b0=a_b,
        target_a_g=a_p_target,
        target_e_free=e_val,
        target_varpi_rad=0.0,
        lambda_b0_deg=0.0,
        M_p0_deg=0.0,
        whfast_dt=dt_cal,
    )
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b, e=0.0, f=0.0)
    sim.move_to_com()
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    if has_outer:
        sim.add(m=0.03, primary=sim.com(), a=a_out, e=0.0, M=0.0)
    sim.move_to_com()
    _rebind_whfast(sim, dt_cal)

    T_prec = 2.0 * math.pi / max(w_bin_approx, 0.05)
    t_span = max(200.0, 26.0 * T_prec)
    n_pts = 1800
    tg = np.linspace(0.0, t_span, n_pts + 1)
    ex = np.empty(n_pts + 1)
    ey = np.empty(n_pts + 1)
    disrupted = False
    for k, tk in enumerate(tg):
        if k > 0:
            sim.integrate(float(tk), exact_finish_time=0)
        p0, p1, pp = sim.particles[0], sim.particles[1], sim.particles[2]
        m_c, r_c, v_c = _bary_state([p0, p1])
        orb = _osculating_elements_rel(
            np.array([pp.x, pp.y, 0.0]) - r_c,
            np.array([pp.vx, pp.vy, 0.0]) - v_c,
            G_ASTRO * m_c,
        )
        ep, ap = float(orb["e"]), float(orb["a"])
        if (not math.isfinite(ep)) or ep >= 0.90 or ap <= 0.0:
            disrupted = True
            break
        ex[k] = ep * math.cos(float(orb["varpi"]))
        ey[k] = ep * math.sin(float(orb["varpi"]))

    w_4b = float("nan")
    if (not disrupted) and st["residual_e_vec"] < 0.02:
        z = ex + 1j * ey
        dt_s = float(tg[1] - tg[0])
        n_fft = 65536
        freqs = np.fft.fftfreq(n_fft, d=dt_s) * 2.0 * math.pi
        spec = np.abs(np.fft.fft((z - np.mean(z)) * np.hanning(len(z)), n=n_fft))
        mask = (freqs > 0.25 * w_bin_approx) & (freqs < 2.2 * w_bin_approx)
        ip = int(np.where(mask)[0][int(np.argmax(spec[mask]))])
        if 0 < ip < n_fft - 1:
            y0, y1, y2 = spec[ip - 1], spec[ip], spec[ip + 1]
            denom = y0 - 2.0 * y1 + y2
            w_4b = float(freqs[ip] + (0.5 * (y0 - y2) / denom if abs(denom) > 0 else 0.0) * (freqs[1] - freqs[0]))
        else:
            w_4b = float(freqs[ip])

    return {
        "system_label": slabel,
        "a_out": a_out,
        "a_p_res": a_p_target,
        "a_b": a_b,
        "ap_over_ab": a_p_target / a_b,
        "e_free": e_val,
        "q_over_ab": (a_p_target * (1.0 - e_val)) / a_b,
        "has_outer": bool(has_outer),
        "w_4b": w_4b,
        "res_ag_rel": float(st["residual_ag_rel"]),
        "res_e": float(st["residual_e_vec"]),
        "disrupted": bool(disrupted),
        "wall_sec": time.perf_counter() - t0,
    }


def make_2d_interpolator_audited(
    df_surf: pd.DataFrame, slabel: str
) -> Tuple[RegularGridInterpolator, np.ndarray, np.ndarray, np.ndarray, Dict[str, object]]:
    """
    Frozen Stage 1 2D bilinear interpolator on (a_b, e^2) with explicit audit of:
      - missing / NaN / disrupted raw knots
      - internal-NaN linearly interpolated knots
      - trailing high-e extrapolated knots (and highest measured e per a_b slice)
    """
    sub = df_surf[(df_surf["system_label"] == slabel) & (~df_surf["has_outer"])].copy()
    ab_vals = np.sort(sub["a_b"].unique())
    e_vals = np.sort(sub["e_free"].unique())
    grid = np.full((len(ab_vals), len(e_vals)), np.nan, dtype=float)
    measured_max_e2_per_ab = np.zeros(len(ab_vals), dtype=float)

    missing_knots: List[Dict[str, object]] = []
    internal_interp_knots: List[Dict[str, object]] = []
    extrap_knots: List[Dict[str, object]] = []

    for i, ab in enumerate(ab_vals):
        g = sub[sub["a_b"] == ab].sort_values("e_free")
        w_row = g["w_4b"].to_numpy(dtype=float, copy=True)
        dis_row = g["disrupted"].to_numpy(dtype=bool, copy=True)
        res_row = g["res_e"].to_numpy(dtype=float, copy=True)

        for j, ev in enumerate(e_vals):
            if not np.isfinite(w_row[j]):
                missing_knots.append({
                    "a_b": float(ab),
                    "e_free": float(ev),
                    "disrupted": bool(dis_row[j]),
                    "res_e": float(res_row[j]),
                })

        valid_idx = np.where(np.isfinite(w_row))[0]
        if len(valid_idx) >= 2:
            first, last = int(valid_idx[0]), int(valid_idx[-1])
            measured_max_e2_per_ab[i] = float(e_vals[last] ** 2)
            # Linearly interpolate internal NaNs in e^2
            if np.any(~np.isfinite(w_row[first:last + 1])):
                for j in range(first, last + 1):
                    if not np.isfinite(w_row[j]):
                        internal_interp_knots.append({"a_b": float(ab), "e_free": float(e_vals[j])})
                w_row[first:last + 1] = np.interp(
                    e_vals[first:last + 1] ** 2,
                    e_vals[valid_idx] ** 2,
                    w_row[valid_idx],
                )
            slope = (w_row[last] - w_row[last - 1]) / (e_vals[last] ** 2 - e_vals[last - 1] ** 2)
            for j in range(last + 1, len(e_vals)):
                w_row[j] = max(0.05 * w_row[0], w_row[last] + slope * (e_vals[j] ** 2 - e_vals[last] ** 2))
                extrap_knots.append({
                    "a_b": float(ab),
                    "e_free": float(e_vals[j]),
                    "w_extrap": float(w_row[j]),
                    "last_valid_e": float(e_vals[last]),
                })
        grid[i, :] = w_row

    e2_0 = np.concatenate([[0.0], e_vals**2])
    w0_col = grid[:, 0] - (grid[:, 1] - grid[:, 0]) * (e_vals[0] ** 2) / (e_vals[1] ** 2 - e_vals[0] ** 2)
    grid_full = np.column_stack([w0_col, grid])
    interp2d = RegularGridInterpolator((ab_vals, e2_0), grid_full, method="linear", bounds_error=False, fill_value=None)

    audit = {
        "n_ab": int(len(ab_vals)),
        "n_e": int(len(e_vals)),
        "n_total_knots": int(len(ab_vals) * len(e_vals)),
        "ab_min": float(ab_vals[0]),
        "ab_max": float(ab_vals[-1]),
        "e_min": float(e_vals[0]),
        "e_max": float(e_vals[-1]),
        "n_missing_raw": len(missing_knots),
        "n_internal_interp": len(internal_interp_knots),
        "n_trailing_extrap": len(extrap_knots),
        "missing_knots": missing_knots,
        "internal_interp_knots": internal_interp_knots,
        "extrap_knots": extrap_knots,
        "measured_max_e_per_ab": {f"{float(ab):.6f}": float(math.sqrt(e2m)) for ab, e2m in zip(ab_vals, measured_max_e2_per_ab)},
    }
    return interp2d, ab_vals, e2_0, measured_max_e2_per_ab, audit


def integrate_model_ode_audited(
    model_name: str,
    a_out: float,
    cal: Dict[str, float],
    theta0_deg: float,
    interp_1d_r4: PchipInterpolator,
    e2_max_r4: float,
    interp_1d_ext: PchipInterpolator,
    e2_max_ext: float,
    interp_2d: RegularGridInterpolator,
    ab_grid: np.ndarray,
    e2_max_2d: float,
    measured_max_e2_per_ab: np.ndarray,
    n_out: int = 500,
) -> Dict[str, object]:
    """
    Integrate frozen M0 / M2 (or secondary controls M1 / M_quad_ode) with real wall timing,
    solver status logging, and exact domain-clamping / extrapolation diagnostics.
    """
    t0_wall = time.perf_counter()
    sc = evection_reference_scales(0.03, a_out, a_b_res=0.10)
    win = setup_sweep_window(sc, 6.0, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)

    ab_res = float(cal["ab_res_4b_mean"])
    alpha_w = float(cal["dlnw_dlnab_4b"])
    a_b0_cal = float(cal["a_b0_4b_cal"])
    tau_ab_cal = float(cal["tau_ab_4b_cal"])
    n_out_freq = sc["n_out"]
    w_zlk = sc["w_zlk_res"]
    t_end = win["t_end"]
    ab_bounds = (float(ab_grid[0]), float(ab_grid[-1]))

    if model_name == "M_quad_ode":
        sol_q = integrate_evection_highorder_ode(
            a_b0=win["a_b0"],
            a_p0=float(cal["a_p_res"]),
            a_out0=a_out,
            m_out=0.03,
            e_p0=float(cal["e0"]),
            theta0_deg=theta0_deg,
            t_end=t_end,
            tau_ab=win["tau_ab"],
            order="quad",
            n_out=n_out,
        )
        t_arr = sol_q["t_yr"]
        X_arr, Y_arr = sol_q["X"], sol_q["Y"]
        e_arr = sol_q["e"]
        ab_arr = sol_q["a_b"]
        return {
            "t_yr": t_arr,
            "X": X_arr,
            "Y": Y_arr,
            "e": e_arr,
            "a_b": ab_arr,
            "a_b_eff": ab_arr,
            "disrupted": bool(sol_q["disrupted"]),
            "sol_success": True,
            "sol_status": 1 if sol_q["disrupted"] else 0,
            "sol_message": "quad_ode_ok",
            "t_final": float(t_arr[-1]),
            "common_endpoint_reached": bool((not sol_q["disrupted"]) and abs(float(t_arr[-1]) - t_end) <= 0.01 * t_end),
            "ab_clamp_frac": 0.0,
            "e2_clamp_frac": 0.0,
            "e2_extrap_knot_frac": 0.0,
            "wall_sec": time.perf_counter() - t0_wall,
        }

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        X, Y = float(y[0]), float(y[1])
        e2 = X * X + Y * Y
        if e2 >= 0.90:
            return np.array([0.0, 0.0])
        ab = a_b0_cal * math.exp(t / tau_ab_cal)
        sq = math.sqrt(max(1.0 - e2, 1e-6))

        if model_name == "M0_emp1D_r4":
            w_bin = float(interp_1d_r4(min(e2, e2_max_r4))) * ((ab / ab_res) ** alpha_w)
        elif model_name == "M1_emp1D_unclamped":
            w_bin = float(interp_1d_ext(min(e2, e2_max_ext))) * ((ab / ab_res) ** alpha_w)
        elif model_name == "M2_emp2D_nonsep":
            ab_cl = min(max(ab, ab_bounds[0]), ab_bounds[1])
            e2_cl = min(e2, e2_max_2d)
            w_bin = float(interp_2d([[ab_cl, e2_cl]])[0])
        else:
            raise ValueError(model_name)

        w_circ = w_bin + 0.75 * w_zlk * sq - n_out_freq
        A_ev = 3.75 * w_zlk * sq
        return np.array([-(w_circ - A_ev) * Y, +(w_circ + A_ev) * X])

    def ev_dis(t: float, y: np.ndarray) -> float:
        return 0.90 - math.hypot(y[0], y[1])

    ev_dis.terminal = True
    ev_dis.direction = -1

    th1_0 = 0.5 * math.radians(theta0_deg)
    e0 = float(cal["e0"])
    y0 = np.array([e0 * math.cos(th1_0), e0 * math.sin(th1_0)])
    t_eval = np.linspace(0.0, t_end, n_out + 1)
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="DOP853", t_eval=t_eval, events=[ev_dis], rtol=1e-11, atol=1e-13)

    t_arr = sol.t
    X_arr, Y_arr = sol.y[0], sol.y[1]
    e_arr = np.hypot(X_arr, Y_arr)
    e2_arr = e_arr * e_arr
    ab_arr = a_b0_cal * np.exp(t_arr / tau_ab_cal)
    ab_eff = 0.10 * ((ab_arr / ab_res) ** (alpha_w / 2.0))
    disrupted = bool(len(sol.t_events[0]) > 0)

    # Audit clamping & extrapolation along the output trajectory
    if model_name == "M0_emp1D_r4":
        ab_clamp_frac = 0.0
        e2_clamp_frac = float(np.mean(e2_arr > e2_max_r4))
        e2_extrap_frac = e2_clamp_frac
    elif model_name == "M1_emp1D_unclamped":
        ab_clamp_frac = 0.0
        e2_clamp_frac = float(np.mean(e2_arr > e2_max_ext))
        e2_extrap_frac = e2_clamp_frac
    else:
        ab_clamp_frac = float(np.mean((ab_arr < ab_bounds[0]) | (ab_arr > ab_bounds[1])))
        e2_clamp_frac = float(np.mean(e2_arr > e2_max_2d))
        # Check fraction of trajectory points exceeding the local highest measured (non-extrapolated) e^2 knot
        local_max_e2 = np.interp(np.clip(ab_arr, ab_bounds[0], ab_bounds[1]), ab_grid, measured_max_e2_per_ab)
        e2_extrap_frac = float(np.mean(e2_arr > local_max_e2 + 1e-12))

    common_ok = bool(sol.success and (not disrupted) and abs(float(t_arr[-1]) - t_end) <= 0.01 * t_end)

    return {
        "t_yr": t_arr,
        "X": X_arr,
        "Y": Y_arr,
        "e": e_arr,
        "a_b": ab_arr,
        "a_b_eff": ab_eff,
        "disrupted": disrupted,
        "sol_success": bool(sol.success),
        "sol_status": int(sol.status),
        "sol_message": str(sol.message),
        "t_final": float(t_arr[-1]),
        "common_endpoint_reached": common_ok,
        "ab_clamp_frac": ab_clamp_frac,
        "e2_clamp_frac": e2_clamp_frac,
        "e2_extrap_knot_frac": e2_extrap_frac,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def fit_complex_phasor(t: np.ndarray, z: np.ndarray, w_init: float) -> Tuple[float, float, float]:
    """
    Nonlinear least-squares fit of z(t) ~ A*exp(i*(w*t + phi0)) + c_re + i*c_im.
    Returns (w_fit, amp_fit, rms_residual).
    """
    t0 = t - t[0]
    amp0 = float(np.std(z))
    phi0 = float(np.angle(z[0] - np.mean(z)))
    c0 = np.mean(z)

    def resid(p: np.ndarray) -> np.ndarray:
        w, ar, ai, cr, ci = p
        model = (ar + 1j * ai) * np.exp(1j * w * t0) + (cr + 1j * ci)
        diff = z - model
        return np.concatenate([diff.real, diff.imag])

    p0 = np.array([w_init, amp0 * math.cos(phi0), amp0 * math.sin(phi0), float(c0.real), float(c0.imag)], dtype=float)
    res = least_squares(resid, p0, method="lm", max_nfev=400)
    w_fit, ar, ai, cr, ci = res.x
    amp_fit = math.hypot(ar, ai)
    model = (ar + 1j * ai) * np.exp(1j * w_fit * t0) + (cr + 1j * ci)
    rms = float(np.sqrt(np.mean(np.abs(z - model) ** 2)))
    return float(w_fit), float(amp_fit), rms
