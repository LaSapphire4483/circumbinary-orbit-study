"""
Round 05 Stage 2 (Neon Independent) — Mechanism Test I2 (4.3 AU):
  Part 1: Exact Cartesian state replay of Neon & Codex (e=0.225, fit=as_is) from
          round-05/cross-review/followup/data/states.csv at a_b = 0.099606 AU (perturber OFF),
          varying integrators/steps (WHFast 1.25e-4, 6.25e-5; IAS15 1e-9, 1e-11),
          analysis windows (1.57, 100, 288, 1000 yr), and precession estimators
          (Hann FFT, Rect FFT, unwrapped OLS, complex phasor fit), reporting exact CR3BP
          Jacobi constant C_J, mean radii, free eccentricity proxies, residuals, and psi(t).
  Part 2: Separately vary initialization via long-window (100 yr) observable matching from
          both Neon & Codex seeds (and 4 binary phases), retaining all failed matches, plus
          a 1D vx branch diagnostic map showing short-window non-injectivity.
  Part 3: Pre-specified minimal 11:2 ninth-order harmonic causality falsification control:
          (3A) 3-radius bracketing sweep (ref_inner=0.1008, target=0.099606, ref_outer=0.0984 AU)
               x 6 eccentricities (0.10..0.225) over 288 yr (IAS15, dt_samp<=0.04 yr);
          (3B) 4-phase psi_0 sweep (lambda_b0 = 0, 45, 90, 135 deg) at e=0.175, 0.20 across all 3 radii;
          (3C) Migrating 4-body I2 (4.3 AU) p=0 (IAS15) audit of theta(t) vs psi(t) across 0.099606 AU.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rebound

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_r5s2 import (  # noqa: E402
    G_ASTRO,
    PREREG_S2_VERSION,
    REPO_ROOT,
    S2_DATA,
    S2_TS,
    _apply_binary_homothety,
    _bary_state,
    _measure_short_period_mean_state,
    _osculating_elements_rel,
    _rebind_whfast,
    evection_reference_scales,
    fit_complex_phasor,
    jacobi_constant_cr3bp,
    solve_mean_matched_planet_state,
)

A_B_I2 = 0.099606
A_P_I2 = 0.30943056675948644
W_BIN_I2_QUAD = 0.7148417274924248
E_TARGET_I2 = 0.225


def integrate_cr3bp_fixed_ab(
    a_b: float,
    x0: float,
    y0: float,
    vx0: float,
    vy0: float,
    lambda_b0_deg: float,
    t_span: float,
    dt_samp: float = 0.04,
    integrator: str = "ias15",
    whfast_dt: float = 1.25e-4,
    ias15_eps: float = 1e-9,
) -> Dict[str, object]:
    """Integrate massless planet around fixed equal-mass circular binary (perturber OFF)."""
    t0_wall = time.perf_counter()
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lambda_b0_deg))
    sim.move_to_com()
    sim.add(m=0.0, x=float(x0), y=float(y0), z=0.0, vx=float(vx0), vy=float(vy0), vz=0.0)
    sim.move_to_com()

    if integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    elif integrator == "ias15":
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)
    else:
        raise ValueError(integrator)

    n_steps = max(400, int(round(t_span / dt_samp)))
    t_grid = np.linspace(0.0, t_span, n_steps + 1)
    t_arr = np.empty(n_steps + 1)
    r_arr = np.empty(n_steps + 1)
    a_arr = np.empty(n_steps + 1)
    e_arr = np.empty(n_steps + 1)
    varpi_arr = np.empty(n_steps + 1)
    lam_p_arr = np.empty(n_steps + 1)
    lam_b_arr = np.empty(n_steps + 1)
    phi_arr = np.empty(n_steps + 1)
    cj_arr = np.empty(n_steps + 1)
    e_inert_arr = np.empty(n_steps + 1)
    lz_arr = np.empty(n_steps + 1)

    disrupted = False
    actual_n = 0
    for k, tk in enumerate(t_grid):
        if k > 0:
            try:
                sim.integrate(float(tk), exact_finish_time=0 if integrator == "whfast" else 1)
            except Exception:
                disrupted = True
                break
        p0, p1, pp = sim.particles[0], sim.particles[1], sim.particles[2]
        m_c, r_c, v_c = _bary_state([p0, p1])
        orb_b = _osculating_elements_rel(
            np.array([p1.x - p0.x, p1.y - p0.y, 0.0]),
            np.array([p1.vx - p0.vx, p1.vy - p0.vy, 0.0]),
            G_ASTRO * 1.0,
        )
        rr = np.array([pp.x, pp.y, 0.0]) - r_c
        vv = np.array([pp.vx, pp.vy, 0.0]) - v_c
        orb_p = _osculating_elements_rel(rr, vv, G_ASTRO * m_c)
        ep = float(orb_p["e"])
        ap = float(orb_p["a"])
        if (not math.isfinite(ep)) or ep >= 0.90 or ap <= 0.0:
            disrupted = True
            break
        jc = jacobi_constant_cr3bp(
            a_b,
            float(rr[0]),
            float(rr[1]),
            float(vv[0]),
            float(vv[1]),
            float(p0.x - r_c[0]),
            float(p0.y - r_c[1]),
            float(p1.x - r_c[0]),
            float(p1.y - r_c[1]),
        )
        t_arr[k] = sim.t
        r_arr[k] = float(orb_p["r"])
        a_arr[k] = ap
        e_arr[k] = ep
        varpi_arr[k] = float(orb_p["varpi"])
        lam_p_arr[k] = float(orb_p["lam"])
        lam_b_arr[k] = float(orb_b["lam"])
        phi_arr[k] = math.atan2(float(rr[1]), float(rr[0]))
        cj_arr[k] = jc["C_J"]
        e_inert_arr[k] = jc["E_inert"]
        lz_arr[k] = jc["L_z"]
        actual_n = k + 1

    return {
        "t": t_arr[:actual_n],
        "r": r_arr[:actual_n],
        "a": a_arr[:actual_n],
        "e": e_arr[:actual_n],
        "varpi": varpi_arr[:actual_n],
        "lam_p": lam_p_arr[:actual_n],
        "lam_b": lam_b_arr[:actual_n],
        "phi": phi_arr[:actual_n],
        "C_J": cj_arr[:actual_n],
        "E_inert": e_inert_arr[:actual_n],
        "L_z": lz_arr[:actual_n],
        "disrupted": disrupted,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def analyze_window_observables(
    tr: Dict[str, np.ndarray],
    a_b: float,
    t_win: float,
    w_approx: float = W_BIN_I2_QUAD,
) -> Dict[str, float]:
    """Extract invariants, mean radii, free-e proxies, 4 precession estimators, and 11:2 psi(t) over [0, t_win]."""
    t = tr["t"]
    mask = t <= t_win + 1e-9
    idx = np.where(mask)[0]
    if len(idx) < 25:
        return {"valid": False}

    tw = t[idx]
    rw = tr["r"][idx]
    aw = tr["a"][idx]
    ew = tr["e"][idx]
    vw = tr["varpi"][idx]
    lp = tr["lam_p"][idx]
    lb = tr["lam_b"][idx]
    phiw = tr["phi"][idx]
    cjw = tr["C_J"][idx]
    einw = tr["E_inert"][idx]
    lzw = tr["L_z"][idx]

    w_hann = np.hanning(len(tw))
    w_hann /= np.sum(w_hann)

    # Mean motion & Kepler radius R_n
    phi_unw = np.unwrap(phiw)
    tc = tw - np.mean(tw)
    n_mean = float(np.dot(tc, phi_unw - np.mean(phi_unw)) / np.dot(tc, tc))
    R_n = (G_ASTRO / (n_mean * n_mean)) ** (1.0 / 3.0)
    R_g = float(np.sum(w_hann * rw))
    a_osc_mean = float(np.sum(w_hann * aw))

    # Complex Runge-Lenz vector z = e * exp(i * varpi)
    z = ew * np.exp(1j * vw)
    dt_s = float(np.median(np.diff(tw)))

    # 1. Hann-windowed parabolic FFT peak
    n_fft = max(65536, 1 << int(math.ceil(math.log2(len(z) * 4))))
    freqs = np.fft.fftfreq(n_fft, d=dt_s) * 2.0 * math.pi
    fmask = (freqs > 0.25 * w_approx) & (freqs < 2.2 * w_approx)

    def _fft_peak(win_vec: np.ndarray) -> Tuple[float, float]:
        spec = np.abs(np.fft.fft((z - np.mean(z)) * win_vec, n=n_fft))
        f_sub = np.where(fmask)[0]
        ip = int(f_sub[int(np.argmax(spec[fmask]))])
        if 0 < ip < n_fft - 1:
            y0, y1, y2 = spec[ip - 1], spec[ip], spec[ip + 1]
            denom = y0 - 2.0 * y1 + y2
            w_pk = float(freqs[ip] + (0.5 * (y0 - y2) / denom if abs(denom) > 0 else 0.0) * (freqs[1] - freqs[0]))
        else:
            w_pk = float(freqs[ip])
        amp = float(spec[ip] / np.sum(win_vec))
        return w_pk, amp

    if t_win >= 20.0:
        w_fft_hann, e_fft_amp = _fft_peak(np.hanning(len(z)))
        w_fft_rect, _ = _fft_peak(np.ones(len(z)))
        # Unwrapped varpi OLS
        vw_unw = np.unwrap(vw)
        w_unw_ols = float(np.dot(tc, vw_unw - np.mean(vw_unw)) / np.dot(tc, tc))
        # Nonlinear complex phasor fit on decimated grid (<= 4000 pts for speed)
        stride = max(1, len(tw) // 3000)
        w_phasor, amp_phasor, rms_phasor = fit_complex_phasor(tw[::stride], z[::stride], w_fft_hann)
    else:
        w_fft_hann, e_fft_amp, w_fft_rect = float("nan"), float("nan"), float("nan")
        vw_unw = np.unwrap(vw)
        w_unw_ols = float(np.dot(tc, vw_unw - np.mean(vw_unw)) / np.dot(tc, tc))
        w_phasor, amp_phasor, rms_phasor = float("nan"), float("nan"), float("nan")

    # De-rotated free eccentricity vector (using measured w_fft_hann if long window, else analytical est)
    w_derot = w_fft_hann if math.isfinite(w_fft_hann) else (
        0.75 * math.sqrt(G_ASTRO / (R_g**3)) * 0.25 * (a_b / R_g) ** 2 * (1.0 + 0.46875 * (a_b / R_g) ** 2)
    )
    z_derot = z * np.exp(-1j * w_derot * tw)
    ex_free = float(np.sum(w_hann * z_derot.real))
    ey_free = float(np.sum(w_hann * z_derot.imag))
    e_free_derot = math.hypot(ex_free, ey_free)
    varpi_free_deg = math.degrees(math.atan2(ey_free, ex_free)) % 360.0
    a_g = R_g / (1.0 + 0.5 * e_free_derot * e_free_derot)

    # Ninth-order 11:2 inner harmonic angle psi = 11*lam_p - 2*lam_b - 9*varpi_p
    psi_wrapped = np.arctan2(np.sin(11.0 * lp - 2.0 * lb - 9.0 * vw), np.cos(11.0 * lp - 2.0 * lb - 9.0 * vw))
    psi_unw = np.unwrap(psi_wrapped)
    psi_span_deg = float(np.degrees(np.max(psi_unw) - np.min(psi_unw)))
    psi_net_cycles = float((psi_unw[-1] - psi_unw[0]) / (2.0 * math.pi))
    psi_rate_rad_yr = float(np.dot(tc, psi_unw - np.mean(psi_unw)) / np.dot(tc, tc))
    # Count turning points on smoothed psi (window ~0.2 yr to ignore single-orbit synodic jitter)
    sm_k = max(3, int(round(0.25 / max(dt_s, 1e-4))))
    if len(psi_unw) > 2 * sm_k:
        psi_sm = np.convolve(psi_unw, np.ones(sm_k) / sm_k, mode="valid")
        dpsi = np.diff(psi_sm)
        nz = dpsi[np.abs(dpsi) > 1e-7]
        psi_reversals = int(np.sum(np.sign(nz[:-1]) * np.sign(nz[1:]) < 0)) if len(nz) >= 3 else 0
    else:
        psi_reversals = 0

    cj0 = float(cjw[0])
    cj_drift_rel = float(np.max(np.abs(cjw - cj0)) / abs(cj0))
    return {
        "valid": True,
        "t_win_yr": float(t_win),
        "n_pts": int(len(tw)),
        "C_J_0": cj0,
        "C_J_mean": float(np.mean(cjw)),
        "C_J_max_rel_drift": cj_drift_rel,
        "T_b_0": cj0 / (G_ASTRO / a_b),
        "E_inert_mean": float(np.mean(einw)),
        "L_z_mean": float(np.mean(lzw)),
        "R_g": R_g,
        "a_g": a_g,
        "R_n": R_n,
        "a_osc_mean": a_osc_mean,
        "e_free_derot": e_free_derot,
        "e_free_fft_amp": e_fft_amp,
        "e_free_phasor_amp": amp_phasor,
        "e_osc_med": float(np.median(ew)),
        "e_osc_mean": float(np.mean(ew)),
        "varpi_free_deg": varpi_free_deg,
        "rel_ag_err": (a_g - A_P_I2) / A_P_I2,
        "err_e_vec": math.hypot(ex_free - E_TARGET_I2, ey_free),
        "w_fft_hann": w_fft_hann,
        "w_fft_rect": w_fft_rect,
        "w_unw_ols": w_unw_ols,
        "w_phasor_fit": w_phasor,
        "phasor_rms_resid": rms_phasor,
        "psi_span_deg": psi_span_deg,
        "psi_net_cycles": psi_net_cycles,
        "psi_rate_rad_yr": psi_rate_rad_yr,
        "psi_reversals": psi_reversals,
    }


def _part1_worker(job: Tuple) -> Tuple[str, str, List[Dict[str, object]], Dict[str, np.ndarray]]:
    seed_name, x0, vx0, vy0, int_label, integrator, wdt, eps = job
    tr = integrate_cr3bp_fixed_ab(
        a_b=A_B_I2,
        x0=x0,
        y0=0.0,
        vx0=vx0,
        vy0=vy0,
        lambda_b0_deg=0.0,
        t_span=1000.0,
        dt_samp=0.025,
        integrator=integrator,
        whfast_dt=wdt,
        ias15_eps=eps,
    )
    out_rows = []
    for twin in (1.57, 100.0, 288.0, 1000.0):
        obs = analyze_window_observables(tr, A_B_I2, twin, W_BIN_I2_QUAD)
        obs.update({
            "seed": seed_name,
            "integrator_cfg": int_label,
            "integrator": integrator,
            "whfast_dt": wdt if integrator == "whfast" else float("nan"),
            "ias15_eps": eps if integrator == "ias15" else float("nan"),
            "disrupted": bool(tr["disrupted"]),
            "wall_sec_1000yr": float(tr["wall_sec"]),
        })
        out_rows.append(obs)
    return seed_name, int_label, out_rows, tr


def solve_long_window_state(
    a_b: float,
    target_a_g: float,
    target_e_free: float,
    x_init: float,
    vx_init: float,
    vy_init: float,
    lambda_b0_deg: float = 0.0,
    t_match: float = 100.0,
    max_iter: int = 8,
) -> Dict[str, object]:
    """
    Solve for Cartesian initial state at y0=0 (or rotated by phi0=0) matching LONG-WINDOW (t_match yr)
    observables (a_g, ex_free, ey_free) using WHFast (dt=1.25e-4) inside damped Newton-Raphson,
    then verify independently over 288 yr with IAS15 (eps=1e-9). Retains ALL failed matches.
    """
    t0 = time.perf_counter()
    u = np.array([x_init, vx_init, vy_init], dtype=float)
    v_scale = math.hypot(vx_init, vy_init)
    eps_u = np.array([1e-4 * target_a_g, 1e-4 * v_scale, 1e-4 * v_scale])

    def eval_long(u_vec: np.ndarray) -> Tuple[np.ndarray, Dict[str, float], bool]:
        tr = integrate_cr3bp_fixed_ab(
            a_b=a_b,
            x0=float(u_vec[0]),
            y0=0.0,
            vx0=float(u_vec[1]),
            vy0=float(u_vec[2]),
            lambda_b0_deg=lambda_b0_deg,
            t_span=t_match,
            dt_samp=0.05,
            integrator="whfast",
            whfast_dt=1.25e-4,
        )
        if tr["disrupted"] or len(tr["t"]) < 100:
            return np.array([1.0, 1.0, 1.0]), {"valid": False}, True
        obs = analyze_window_observables(tr, a_b, t_match, W_BIN_I2_QUAD)
        ex_f = obs["e_free_derot"] * math.cos(math.radians(obs["varpi_free_deg"]))
        ey_f = obs["e_free_derot"] * math.sin(math.radians(obs["varpi_free_deg"]))
        res = np.array([obs["a_g"] - target_a_g, ex_f - target_e_free, ey_f])
        return res, obs, False

    res, obs, bad = eval_long(u)
    converged = False
    n_iter = 0
    for it in range(max_iter):
        n_iter = it + 1
        err = max(abs(res[0]) / target_a_g, math.hypot(res[1], res[2]))
        if (not bad) and err < 1e-4:
            converged = True
            break
        J = np.zeros((3, 3), dtype=float)
        jac_ok = True
        for j in range(3):
            du = np.zeros(3)
            du[j] = eps_u[j]
            rp, _, b_p = eval_long(u + du)
            if b_p:
                jac_ok = False
                break
            J[:, j] = (rp - res) / eps_u[j]
        if not jac_ok:
            break
        try:
            step = -np.linalg.solve(J, res)
        except np.linalg.LinAlgError:
            break
        alpha = 1.0
        cur_norm = math.sqrt((res[0] / target_a_g) ** 2 + res[1] ** 2 + res[2] ** 2)
        improved = False
        for _ in range(6):
            cand = u + alpha * step
            if cand[0] <= 1.3 * a_b or cand[2] <= 0.0:
                alpha *= 0.5
                continue
            cr, co, cb = eval_long(cand)
            if not cb:
                cnorm = math.sqrt((cr[0] / target_a_g) ** 2 + cr[1] ** 2 + cr[2] ** 2)
                if cnorm < cur_norm:
                    u, res, obs, bad = cand, cr, co, cb
                    improved = True
                    break
            alpha *= 0.5
        if not improved:
            break

    err_final = max(abs(res[0]) / target_a_g, math.hypot(res[1], res[2])) if not bad else float("nan")
    if (not bad) and err_final < 1e-4:
        converged = True

    # Independently verify converged (or best unconverged) state over 288 yr with IAS15
    tr_ver = integrate_cr3bp_fixed_ab(
        a_b=a_b,
        x0=float(u[0]),
        y0=0.0,
        vx0=float(u[1]),
        vy0=float(u[2]),
        lambda_b0_deg=lambda_b0_deg,
        t_span=288.0,
        dt_samp=0.04,
        integrator="ias15",
        ias15_eps=1e-9,
    )
    obs288 = analyze_window_observables(tr_ver, a_b, 288.0, W_BIN_I2_QUAD) if not tr_ver["disrupted"] else {"valid": False}
    # Also evaluate short-window (50 binary orbits) residual of this long-window state
    st_short = _measure_short_period_mean_state(
        a_b=a_b,
        r0=np.array([u[0], 0.0, 0.0]),
        v0=np.array([u[1], u[2], 0.0]),
        lambda_b0_deg=lambda_b0_deg,
        n_bin_orbits=50,
        whfast_dt=1.25e-4,
    )
    return {
        "a_b": a_b,
        "lambda_b0_deg": lambda_b0_deg,
        "x_init": x_init,
        "vx_init": vx_init,
        "vy_init": vy_init,
        "x_sol": float(u[0]),
        "vx_sol": float(u[1]),
        "vy_sol": float(u[2]),
        "converged_long": bool(converged),
        "n_iter": n_iter,
        "long_err_ag_rel": float(abs(res[0]) / target_a_g) if not bad else float("nan"),
        "long_err_e_vec": float(math.hypot(res[1], res[2])) if not bad else float("nan"),
        "short50_a_g": float(st_short["a_g"]),
        "short50_e_free": float(st_short["e_free"]),
        "short50_rel_ag_err": float((st_short["a_g"] - target_a_g) / target_a_g),
        "short50_err_e_vec": float(math.hypot(st_short["ex_free"] - target_e_free, st_short["ey_free"])),
        "disrupted_288yr": bool(tr_ver["disrupted"]),
        "C_J_0": float(obs288.get("C_J_0", float("nan"))),
        "a_g_288yr": float(obs288.get("a_g", float("nan"))),
        "R_g_288yr": float(obs288.get("R_g", float("nan"))),
        "e_free_288yr": float(obs288.get("e_free_derot", float("nan"))),
        "w_fft_288yr": float(obs288.get("w_fft_hann", float("nan"))),
        "w_unw_288yr": float(obs288.get("w_unw_ols", float("nan"))),
        "psi_span_288yr_deg": float(obs288.get("psi_span_deg", float("nan"))),
        "psi_net_cycles_288yr": float(obs288.get("psi_net_cycles", float("nan"))),
        "wall_sec": time.perf_counter() - t0,
    }


def _part3a_worker(job: Tuple) -> Dict[str, object]:
    rad_label, a_b, e_val, lam_b0 = job
    r0, v0, st = solve_mean_matched_planet_state(
        a_b0=a_b,
        target_a_g=A_P_I2,
        target_e_free=e_val,
        target_varpi_rad=0.0,
        lambda_b0_deg=lam_b0,
        M_p0_deg=0.0,
        whfast_dt=1.25e-4,
    )
    tr = integrate_cr3bp_fixed_ab(
        a_b=a_b,
        x0=float(r0[0]),
        y0=float(r0[1]),
        vx0=float(v0[0]),
        vy0=float(v0[1]),
        lambda_b0_deg=lam_b0,
        t_span=288.0,
        dt_samp=0.04,
        integrator="ias15",
        ias15_eps=1e-9,
    )
    obs = analyze_window_observables(tr, a_b, 288.0, W_BIN_I2_QUAD) if not tr["disrupted"] else {"valid": False}
    return {
        "radius_label": rad_label,
        "a_b": a_b,
        "ap_over_ab": A_P_I2 / a_b,
        "e_target": e_val,
        "lambda_b0_deg": lam_b0,
        "psi0_nominal_deg": (-2.0 * lam_b0) % 360.0,
        "x0": float(r0[0]),
        "vx0": float(v0[0]),
        "vy0": float(v0[1]),
        "short50_res_ag_rel": float(st["residual_ag_rel"]),
        "short50_res_e": float(st["residual_e_vec"]),
        "disrupted": bool(tr["disrupted"]),
        "C_J_0": float(obs.get("C_J_0", float("nan"))),
        "C_J_max_rel_drift": float(obs.get("C_J_max_rel_drift", float("nan"))),
        "R_g_288yr": float(obs.get("R_g", float("nan"))),
        "a_g_288yr": float(obs.get("a_g", float("nan"))),
        "R_n_288yr": float(obs.get("R_n", float("nan"))),
        "e_free_288yr": float(obs.get("e_free_derot", float("nan"))),
        "e_osc_med_288yr": float(obs.get("e_osc_med", float("nan"))),
        "w_fft_hann": float(obs.get("w_fft_hann", float("nan"))),
        "w_unw_ols": float(obs.get("w_unw_ols", float("nan"))),
        "w_phasor_fit": float(obs.get("w_phasor_fit", float("nan"))),
        "phasor_rms_resid": float(obs.get("phasor_rms_resid", float("nan"))),
        "psi_span_deg": float(obs.get("psi_span_deg", float("nan"))),
        "psi_net_cycles": float(obs.get("psi_net_cycles", float("nan"))),
        "psi_rate_rad_yr": float(obs.get("psi_rate_rad_yr", float("nan"))),
        "psi_reversals": int(obs.get("psi_reversals", 0)),
        "wall_sec": float(tr["wall_sec"]),
    }


def _vx_scan_worker(job: Tuple) -> Dict[str, object]:
    """Scan vx along linear interpolation/extrapolation between Neon and Codex states at e=0.225."""
    alpha, x_n, vx_n, vy_n, x_c, vx_c, vy_c = job
    x0 = (1.0 - alpha) * x_n + alpha * x_c
    vx0 = (1.0 - alpha) * vx_n + alpha * vx_c
    vy0 = (1.0 - alpha) * vy_n + alpha * vy_c
    st = _measure_short_period_mean_state(
        a_b=A_B_I2,
        r0=np.array([x0, 0.0, 0.0]),
        v0=np.array([vx0, vy0, 0.0]),
        lambda_b0_deg=0.0,
        n_bin_orbits=50,
        whfast_dt=1.25e-4,
    )
    tr = integrate_cr3bp_fixed_ab(
        a_b=A_B_I2,
        x0=x0,
        y0=0.0,
        vx0=vx0,
        vy0=vy0,
        lambda_b0_deg=0.0,
        t_span=288.0,
        dt_samp=0.04,
        integrator="whfast",
        whfast_dt=1.25e-4,
    )
    obs = analyze_window_observables(tr, A_B_I2, 288.0, W_BIN_I2_QUAD) if not tr["disrupted"] else {"valid": False}
    return {
        "alpha_neon_to_codex": alpha,
        "x0": x0,
        "vx0": vx0,
        "vy0": vy0,
        "short50_rel_ag": (st["a_g"] - A_P_I2) / A_P_I2,
        "short50_err_e": math.hypot(st["ex_free"] - E_TARGET_I2, st["ey_free"]),
        "disrupted": bool(tr["disrupted"]),
        "C_J_0": float(obs.get("C_J_0", float("nan"))),
        "a_g_288yr": float(obs.get("a_g", float("nan"))),
        "e_free_288yr": float(obs.get("e_free_derot", float("nan"))),
        "w_fft_288yr": float(obs.get("w_fft_hann", float("nan"))),
        "psi_span_deg": float(obs.get("psi_span_deg", float("nan"))),
        "psi_net_cycles": float(obs.get("psi_net_cycles", float("nan"))),
    }


def run_migrating_i2_p0_psi_audit() -> Dict[str, object]:
    """
    Re-run known I2 (4.3 AU) phase_idx=0 with IAS15 (eps=1e-9) across t in [0, 8000] yr,
    with dense sampling (dt=0.04 yr) inside t in [2800, 3100] yr around a_b = 0.099606 AU,
    to test directly whether psi = 11*lam_p - 2*lam_b - 9*varpi_p ever librates during
    realistic 4-body migration while outer evection theta = 2*(varpi_p - lam_out) locks.
    """
    t0 = time.perf_counter()
    df_man = pd.read_csv(os.path.join(REPO_ROOT, "round-05", "neon", "data", "r4_16phase_manifest.csv"))
    r = df_man[(df_man["system_label"] == "I2_aout4p3_A6_e050") & (df_man["phase_idx"] == 0)].iloc[0]

    a_b0 = float(r["a_b0_4b_cal"])
    a_p0 = float(r["a_p_res"])
    e_p0 = float(r["e0"])
    tau_ab = float(r["tau_ab_4b_cal"])
    th0 = float(r["theta0_deg"])
    lo0 = float(r["lambda_out0_deg"])
    lb0 = float(r["lambda_b0_deg"])
    mp0 = float(r["M_p0_deg"])
    t_end_full = float(r["t_end"])
    kick_dt_yr = max(10.0, t_end_full / 1200.0)

    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lb0))
    sim.move_to_com()
    varpi_p0 = math.radians(lo0 + 0.5 * th0)
    r0, v0, _ = solve_mean_matched_planet_state(
        a_b0=a_b0,
        target_a_g=a_p0,
        target_e_free=e_p0,
        target_varpi_rad=varpi_p0,
        lambda_b0_deg=lb0,
        M_p0_deg=mp0,
        whfast_dt=1.25e-4,
    )
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    sim.add(m=0.03, primary=sim.com(), a=4.3, e=0.0, inc=0.0, Omega=0.0, omega=0.0, M=math.radians(lo0))
    sim.move_to_com()
    sim.integrator = "ias15"
    sim.integrator.epsilon = 1e-9
    sim.dt = 1.25e-4

    # Build output schedule: coarse (dt=20 yr) on [0, 2800] & [3100, 8000], fine (dt=0.04 yr) on [2800, 3100]
    t_coarse1 = np.arange(0.0, 2800.0, 20.0)
    t_zoom = np.arange(2800.0, 3100.0 + 1e-9, 0.04)
    t_coarse2 = np.arange(3120.0, 8000.0 + 1e-9, 20.0)
    t_targets = np.concatenate([t_coarse1, t_zoom, t_coarse2])

    t_rec = np.empty(len(t_targets))
    ab_rec = np.empty(len(t_targets))
    ep_rec = np.empty(len(t_targets))
    th_rec = np.empty(len(t_targets))
    psi_rec = np.empty(len(t_targets))

    def snap(k: int) -> None:
        p0, p1, pp, pout = sim.particles[0], sim.particles[1], sim.particles[2], sim.particles[3]
        m_c, r_c, v_c = _bary_state([p0, p1])
        orb_b = _osculating_elements_rel(
            np.array([p1.x - p0.x, p1.y - p0.y, 0.0]),
            np.array([p1.vx - p0.vx, p1.vy - p0.vy, 0.0]),
            G_ASTRO * 1.0,
        )
        orb_p = _osculating_elements_rel(
            np.array([pp.x, pp.y, 0.0]) - r_c,
            np.array([pp.vx, pp.vy, 0.0]) - v_c,
            G_ASTRO * m_c,
        )
        m_in, r_in, v_in = _bary_state([p0, p1, pp])
        orb_o = _osculating_elements_rel(
            np.array([pout.x, pout.y, 0.0]) - r_in,
            np.array([pout.vx, pout.vy, 0.0]) - v_in,
            G_ASTRO * (m_in + pout.m),
        )
        lp, lb, wp, lo = float(orb_p["lam"]), float(orb_b["lam"]), float(orb_p["varpi"]), float(orb_o["lam"])
        t_rec[k] = sim.t
        ab_rec[k] = float(orb_b["a"])
        ep_rec[k] = float(orb_p["e"])
        th_rec[k] = math.atan2(math.sin(2.0 * (wp - lo)), math.cos(2.0 * (wp - lo)))
        psi_rec[k] = math.atan2(math.sin(11.0 * lp - 2.0 * lb - 9.0 * wp), math.cos(11.0 * lp - 2.0 * lb - 9.0 * wp))

    snap(0)
    t_now = 0.0
    t_next_kick = kick_dt_yr
    for k in range(1, len(t_targets)):
        t_goal = float(t_targets[k])
        while t_now < t_goal - 1e-11:
            t_step = min(t_goal, t_next_kick)
            dt_s = t_step - t_now
            _apply_binary_homothety(sim, math.exp(0.5 * dt_s / tau_ab))
            sim.integrate(t_step, exact_finish_time=1)
            t_now = sim.t
            _apply_binary_homothety(sim, math.exp(0.5 * dt_s / tau_ab))
            if t_now >= t_next_kick - 1e-9:
                t_next_kick += kick_dt_yr
        snap(k)

    # Analyze dense zoom window [2800, 3100] yr (a_b crosses 0.099606 at ~2931 yr)
    zmask = (t_rec >= 2800.0) & (t_rec <= 3100.0)
    tz = t_rec[zmask]
    abz = ab_rec[zmask]
    ez = ep_rec[zmask]
    thz_unw = np.degrees(np.unwrap(th_rec[zmask]))
    psiz_unw = np.degrees(np.unwrap(psi_rec[zmask]))

    np.savez_compressed(
        os.path.join(S2_TS, "i2_migrating_p0_psi_zoom.npz"),
        t_full=t_rec,
        a_b_full=ab_rec,
        e_full=ep_rec,
        theta_full_rad=th_rec,
        psi_full_rad=psi_rec,
        t_zoom=tz,
        a_b_zoom=abz,
        e_zoom=ez,
        theta_zoom_unw_deg=thz_unw,
        psi_zoom_unw_deg=psiz_unw,
    )

    # Check sliding 50-yr windows inside zoom for any psi libration (span < 320 deg)
    min_50yr_psi_span = float("inf")
    min_50yr_t_center = float("nan")
    w_pts = int(round(50.0 / 0.04))
    for i0 in range(0, len(tz) - w_pts, 125):
        seg = psiz_unw[i0 : i0 + w_pts]
        sp = float(np.max(seg) - np.min(seg))
        if sp < min_50yr_psi_span:
            min_50yr_psi_span = sp
            min_50yr_t_center = float(0.5 * (tz[i0] + tz[i0 + w_pts - 1]))

    audit = {
        "system": "I2_aout4p3_A6_e050",
        "phase_idx": 0,
        "integrator": "ias15_eps1e9",
        "t_full_span_yr": [0.0, 8000.0],
        "t_zoom_span_yr": [2800.0, 3100.0],
        "a_b_zoom_start": float(abz[0]),
        "a_b_zoom_end": float(abz[-1]),
        "e_zoom_start": float(ez[0]),
        "e_zoom_end": float(ez[-1]),
        "e_at_8000yr": float(ep_rec[-1]),
        "theta_zoom_span_deg": float(np.max(thz_unw) - np.min(thz_unw)),
        "psi_zoom_total_span_deg": float(np.max(psiz_unw) - np.min(psiz_unw)),
        "psi_zoom_net_cycles": float((psiz_unw[-1] - psiz_unw[0]) / 360.0),
        "min_50yr_psi_span_deg": min_50yr_psi_span,
        "min_50yr_psi_t_center_yr": min_50yr_t_center,
        "wall_sec": time.perf_counter() - t0,
    }
    with open(os.path.join(S2_DATA, "i2_part3_migrating_psi_audit.json"), "w") as f:
        json.dump(audit, f, indent=2)
    return audit


def main() -> None:
    t0_all = time.perf_counter()
    states_path = os.path.join(REPO_ROOT, "round-05", "cross-review", "followup", "data", "states.csv")
    df_st = pd.read_csv(states_path)
    sub = df_st[(np.isclose(df_st["e"], 0.225)) & (df_st["fit"] == "as_is")].copy()
    row_n = sub[sub["seed"] == "Neon"].iloc[0]
    row_c = sub[sub["seed"] == "Codex"].iloc[0]

    # Save exact initial 3-body Cartesian coordinates for both replayed states
    init_save = []
    v_b = math.sqrt(G_ASTRO * 1.0 / A_B_I2)
    for r in (row_n, row_c):
        jc = jacobi_constant_cr3bp(
            A_B_I2,
            float(r["x"]),
            0.0,
            float(r["vx"]),
            float(r["vy"]),
            -0.5 * A_B_I2,
            0.0,
            +0.5 * A_B_I2,
            0.0,
        )
        init_save.append({
            "seed": str(r["seed"]),
            "fit": str(r["fit"]),
            "a_b": A_B_I2,
            "s1_x": -0.5 * A_B_I2,
            "s1_y": 0.0,
            "s1_vx": 0.0,
            "s1_vy": -0.5 * v_b,
            "s2_x": +0.5 * A_B_I2,
            "s2_y": 0.0,
            "s2_vx": 0.0,
            "s2_vy": +0.5 * v_b,
            "p_x": float(r["x"]),
            "p_y": 0.0,
            "p_vx": float(r["vx"]),
            "p_vy": float(r["vy"]),
            "archived_rel_a": float(r["rel_a"]),
            "archived_err_e": float(r["err_e"]),
            "E_inert_0": jc["E_inert"],
            "L_z_0": jc["L_z"],
            "C_J_0": jc["C_J"],
            "T_b_0": jc["T_b"],
        })
    df_init_i2 = pd.DataFrame(init_save)
    df_init_i2.to_csv(os.path.join(S2_DATA, "i2_replay_initial_states.csv"), index=False)
    print("=== [I2 Part 1] Replaying exact Neon & Codex (e=0.225, as_is) states ===", flush=True)
    print(df_init_i2[["seed", "p_x", "p_vx", "p_vy", "E_inert_0", "L_z_0", "C_J_0", "T_b_0"]].to_string(index=False), flush=True)

    p1_jobs = []
    for r in (row_n, row_c):
        sname, x0, vx0, vy0 = str(r["seed"]), float(r["x"]), float(r["vx"]), float(r["vy"])
        for int_label, integrator, wdt, eps in [
            ("whfast_1p25e4", "whfast", 1.25e-4, 0.0),
            ("whfast_6p25e5", "whfast", 6.25e-5, 0.0),
            ("ias15_1e9", "ias15", 1.25e-4, 1e-9),
            ("ias15_1e11", "ias15", 1.25e-4, 1e-11),
        ]:
            p1_jobs.append((sname, x0, vx0, vy0, int_label, integrator, wdt, eps))

    p1_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_part1_worker, j) for j in p1_jobs]):
            sname, int_label, rows, tr = fut.result()
            p1_rows.extend(rows)
            if int_label == "ias15_1e9":
                # Save full 288-yr subset of IAS15 timeseries for plotting
                m = tr["t"] <= 288.0 + 1e-9
                np.savez_compressed(
                    os.path.join(S2_TS, f"i2_replay_{sname}_{int_label}.npz"),
                    t=tr["t"][m],
                    r=tr["r"][m],
                    a=tr["a"][m],
                    e=tr["e"][m],
                    varpi=tr["varpi"][m],
                    lam_p=tr["lam_p"][m],
                    lam_b=tr["lam_b"][m],
                    C_J=tr["C_J"][m],
                )
    df_p1 = pd.DataFrame(p1_rows).sort_values(["seed", "t_win_yr", "integrator_cfg"]).reset_index(drop=True)
    df_p1.to_csv(os.path.join(S2_DATA, "i2_part1_state_replay.csv"), index=False)
    print("\n  Part 1 summary at t_win = 288 yr:", flush=True)
    print(
        df_p1[df_p1["t_win_yr"] == 288.0][
            ["seed", "integrator_cfg", "C_J_0", "C_J_max_rel_drift", "a_g", "e_free_derot", "w_fft_hann", "w_unw_ols", "w_phasor_fit", "psi_span_deg", "psi_net_cycles"]
        ].to_string(index=False),
        flush=True,
    )

    print("\n=== [I2 Part 2] Long-window (100 yr) rematching & 1D vx branch scan ===", flush=True)
    rematch_specs = [
        ("Neon_seed_lb0", float(row_n["x"]), float(row_n["vx"]), float(row_n["vy"]), 0.0),
        ("Codex_seed_lb0", float(row_c["x"]), float(row_c["vx"]), float(row_c["vy"]), 0.0),
        ("Midpoint_seed_lb0", 0.5 * (float(row_n["x"]) + float(row_c["x"])), 0.5 * (float(row_n["vx"]) + float(row_c["vx"])), 0.5 * (float(row_n["vy"]) + float(row_c["vy"])), 0.0),
        ("Neon_seed_lb45", float(row_n["x"]), float(row_n["vx"]), float(row_n["vy"]), 45.0),
        ("Neon_seed_lb90", float(row_n["x"]), float(row_n["vx"]), float(row_n["vy"]), 90.0),
        ("Neon_seed_lb135", float(row_n["x"]), float(row_n["vx"]), float(row_n["vy"]), 135.0),
    ]
    p2_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        fmap = {
            ex.submit(solve_long_window_state, A_B_I2, A_P_I2, E_TARGET_I2, x, vx, vy, lb, 100.0, 8): label
            for label, x, vx, vy, lb in rematch_specs
        }
        for fut, label in fmap.items():
            res = fut.result()
            res["case_label"] = label
            p2_rows.append(res)
    df_p2 = pd.DataFrame(p2_rows).sort_values("case_label").reset_index(drop=True)
    df_p2.to_csv(os.path.join(S2_DATA, "i2_part2_longwindow_rematch.csv"), index=False)
    print(
        df_p2[
            ["case_label", "converged_long", "long_err_ag_rel", "long_err_e_vec", "C_J_0", "a_g_288yr", "e_free_288yr", "w_fft_288yr", "psi_span_288yr_deg"]
        ].to_string(index=False),
        flush=True,
    )

    # 1D scan along Neon -> Codex line (alpha in [-0.25, 1.25], 25 pts)
    alphas = np.linspace(-0.25, 1.25, 25)
    scan_jobs = [
        (float(a), float(row_n["x"]), float(row_n["vx"]), float(row_n["vy"]), float(row_c["x"]), float(row_c["vx"]), float(row_c["vy"]))
        for a in alphas
    ]
    scan_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_vx_scan_worker, j) for j in scan_jobs]):
            scan_rows.append(fut.result())
    df_scan = pd.DataFrame(scan_rows).sort_values("alpha_neon_to_codex").reset_index(drop=True)
    df_scan.to_csv(os.path.join(S2_DATA, "i2_part2_branch_scan.csv"), index=False)

    print("\n=== [I2 Part 3A] 3-radius non-resonant bracketing control for 11:2 causality ===", flush=True)
    radii = [
        ("ref_inner_nonres", 0.1008),
        ("target_11to2", A_B_I2),
        ("ref_outer_nonres", 0.0984),
    ]
    e_grid = [0.10, 0.125, 0.15, 0.175, 0.20, 0.225]
    p3a_jobs = [(rname, ab, ev, 0.0) for rname, ab in radii for ev in e_grid]
    p3a_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_part3a_worker, j) for j in p3a_jobs]):
            p3a_rows.append(fut.result())
    df_p3a = pd.DataFrame(p3a_rows).sort_values(["a_b", "e_target"]).reset_index(drop=True)
    df_p3a.to_csv(os.path.join(S2_DATA, "i2_part3_11to2_controls.csv"), index=False)
    print(
        df_p3a[
            ["radius_label", "a_b", "e_target", "w_fft_hann", "psi_span_deg", "psi_net_cycles", "psi_reversals", "disrupted"]
        ].to_string(index=False),
        flush=True,
    )

    print("\n=== [I2 Part 3B] 4-phase psi_0 sweep (e=0.175, 0.20) across all 3 radii ===", flush=True)
    p3b_jobs = [
        (rname, ab, ev, lb)
        for rname, ab in radii
        for ev in (0.175, 0.20)
        for lb in (0.0, 45.0, 90.0, 135.0)
    ]
    p3b_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_part3a_worker, j) for j in p3b_jobs]):
            p3b_rows.append(fut.result())
    df_p3b = pd.DataFrame(p3b_rows).sort_values(["e_target", "a_b", "lambda_b0_deg"]).reset_index(drop=True)
    df_p3b.to_csv(os.path.join(S2_DATA, "i2_part3_psi_phase_sweep.csv"), index=False)
    for (ev, rname), g in df_p3b.groupby(["e_target", "radius_label"]):
        ok = g[~g["disrupted"] & np.isfinite(g["w_fft_hann"])]
        spread = float(ok["w_fft_hann"].max() - ok["w_fft_hann"].min()) if len(ok) > 1 else float("nan")
        print(
            f"  e={ev:.3f} {rname:16s}: w_fft in [{ok['w_fft_hann'].min():.5f}, {ok['w_fft_hann'].max():.5f}] "
            f"(spread={spread:.5f} rad/yr), psi_span_med={ok['psi_span_deg'].median():.1f} deg",
            flush=True,
        )

    print("\n=== [I2 Part 3C] Migrating 4-body I2 (4.3 AU) p=0 IAS15 psi(t) vs theta(t) audit ===", flush=True)
    mig_audit = run_migrating_i2_p0_psi_audit()
    print(json.dumps(mig_audit, indent=2), flush=True)

    total_wall = time.perf_counter() - t0_all
    with open(os.path.join(S2_DATA, "i2_mechanism_meta.json"), "w") as f:
        json.dump(
            {
                "stage": "I2_MECHANISM_TEST",
                "prereg_version": PREREG_S2_VERSION,
                "wall_sec": total_wall,
                "migrating_audit": mig_audit,
            },
            f,
            indent=2,
        )
    print(f"\nI2 mechanism suite completed in {total_wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
