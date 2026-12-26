"""
Round 05 Stage 5 (Neon Independent) — Shared Primitives:
  1) Exact analytic 2-body Kepler propagator + complex-step exact tangent map (zero truncation/cancellation);
  2) Kick-consistent observational burst-copy diagnostic (applying ALL scheduled contractions inside
     every 22-yr burst window) with BOTH inertial-frame and outer-companion co-rotating matched-azimuth
     CubicSpline orbit-shape geometry;
  3) Exact first-order variational FTLE runner logging exact unreset cumulative log stretch at exact
     shared segment boundaries (390, 774, 780, 1224, 1230, 1500) for both 6-seg and 30-seg reset intervals.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import rebound
from scipy.interpolate import CubicSpline

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S5_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S5_DATA = os.path.join(S5_DIR, "data")
S5_TS = os.path.join(S5_DATA, "timeseries")
S5_FIG = os.path.join(S5_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S5_DIR, "..", "..", ".."))
S4_SRC = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "src")

os.makedirs(S5_TS, exist_ok=True)
os.makedirs(S5_FIG, exist_ok=True)

if S4_SRC not in sys.path:
    sys.path.insert(0, S4_SRC)

from common_s4 import (  # noqa: E402
    BURST_CHECKPOINTS_YR,
    G_ASTRO,
    L0_SCALE_AU,
    UNITS_META,
    V0_SCALE_AU_YR,
    _apply_binary_homothety,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    angle_diff_rad,
    build_kepler_control_sim,
    build_v1_4body_sim,
    compute_unlock_marker,
    extract_full_snapshot,
    load_v1_setup,
)

# Exact shared segment boundaries (matching cross-review matched_growth.csv and TASK-05-05 §2)
SHARED_SEG_BOUNDARIES = (0, 390, 774, 780, 1224, 1230, 1500)


# ---------------------------------------------------------------------------
# 1. Analytic 2-Body Kepler Propagator + Complex-Step Exact Tangent Map
# ---------------------------------------------------------------------------
def _analytic_kepler_state_complex(x0, y0, vx0, vy0, t_yr: float, mu: float = G_ASTRO):
    """
    Exact planar 2-body Keplerian state propagation supporting real or complex inputs
    (for exact complex-step differentiation with h = 1e-30j -> machine-precision tangent map!).
    """
    r0 = np.sqrt(x0 * x0 + y0 * y0)
    v2 = vx0 * vx0 + vy0 * vy0
    a = 1.0 / (2.0 / r0 - v2 / mu)
    n = np.sqrt(mu / (a * a * a))
    h = x0 * vy0 - y0 * vx0
    # Eccentricity vector
    ex = (vy0 * h) / mu - x0 / r0
    ey = -(vx0 * h) / mu - y0 / r0
    e = np.sqrt(ex * ex + ey * ey)
    c_w = ex / e
    s_w = ey / e
    # Transform initial position to perifocal frame (p, q)
    p0 = x0 * c_w + y0 * s_w
    q0 = -x0 * s_w + y0 * c_w
    # Initial eccentric anomaly E0 from cos E0 = (p0/a + e), sin E0 = q0/(a*sqrt(1-e^2))
    sq = np.sqrt(1.0 - e * e)
    cE0 = p0 / a + e
    sE0 = q0 / (a * sq)
    # Complex-safe atan2: E0 = -i log((cE0 + i sE0)/sqrt(cE0^2+sE0^2)) -> real part + exact analytic derivative
    E0 = np.arctan2(np.real(sE0), np.real(cE0))
    if np.iscomplexobj(x0) or np.iscomplexobj(y0) or np.iscomplexobj(vx0) or np.iscomplexobj(vy0):
        # Exact first-order complex-step angle: atan2(s, c) = real + i*(c*ds - s*dc)/(c^2+s^2)
        cr, sr = np.real(cE0), np.real(sE0)
        ci, si = np.imag(cE0), np.imag(sE0)
        E0 = E0 + 1j * (cr * si - sr * ci) / (cr * cr + sr * sr)

    M0 = E0 - e * np.sin(E0)
    M = M0 + n * t_yr
    # Reduce real part of M modulo 2*pi for fast Newton convergence while preserving imaginary part
    M_red = (np.real(M) % (2.0 * math.pi)) + (1j * np.imag(M) if np.iscomplexobj(M) else 0.0)
    E = M_red + e * np.sin(M_red)
    for _ in range(12):
        f = E - e * np.sin(E) - M_red
        fp = 1.0 - e * np.cos(E)
        dE = f / fp
        E = E - dE
        if abs(np.real(dE)) < 1e-15 and abs(np.imag(dE)) < 1e-35:
            break

    cE = np.cos(E)
    sE = np.sin(E)
    p = a * (cE - e)
    q = a * sq * sE
    r = a * (1.0 - e * cE)
    vp = -n * a * a * sE / r
    vq = n * a * a * sq * cE / r

    x = p * c_w - q * s_w
    y = p * s_w + q * c_w
    vx = vp * c_w - vq * s_w
    vy = vp * s_w + vq * c_w
    return x, y, vx, vy


def compute_analytic_kepler_benchmark(irow: Dict[str, float], seg_edges: np.ndarray) -> Dict[str, object]:
    """
    Compute exact analytic Kepler trajectory and exact tangent-map cumulative log stretch
    for an initial x perturbation (L0, 0, 0, 0) at all segment boundaries via complex-step differentiation.
    """
    x0 = float(irow["p_rel_x"])
    y0 = float(irow["p_rel_y"])
    vx0 = float(irow["p_rel_vx"])
    vy0 = float(irow["p_rel_vy"])
    h_cs = 1e-30

    n_seg = len(seg_edges) - 1
    pos_x = np.empty(n_seg + 1)
    pos_y = np.empty(n_seg + 1)
    cum_log = np.empty(n_seg + 1)
    u_orth = np.empty(n_seg + 1)

    for k, tk in enumerate(seg_edges):
        xc, yc, vxc, vyc = _analytic_kepler_state_complex(x0 + 1j * h_cs * L0_SCALE_AU, y0, vx0, vy0, float(tk))
        pos_x[k] = float(np.real(xc))
        pos_y[k] = float(np.real(yc))
        wx = float(np.imag(xc) / h_cs) / L0_SCALE_AU
        wy = float(np.imag(yc) / h_cs) / L0_SCALE_AU
        wvx = float(np.imag(vxc) / h_cs) / V0_SCALE_AU_YR
        wvy = float(np.imag(vyc) / h_cs) / V0_SCALE_AU_YR
        wn = math.sqrt(wx * wx + wy * wy + wvx * wvx + wvy * wvy)
        cum_log[k] = math.log(max(wn, 1e-300))

        # Exact instantaneous flow unit vector
        rx, ry = float(np.real(xc)), float(np.real(yc))
        vx, vy = float(np.real(vxc)), float(np.real(vyc))
        r3 = (rx * rx + ry * ry) ** 1.5
        ax, ay = -G_ASTRO * rx / r3, -G_ASTRO * ry / r3
        zd = np.array([vx / L0_SCALE_AU, vy / L0_SCALE_AU, ax / V0_SCALE_AU_YR, ay / V0_SCALE_AU_YR])
        zu = zd / np.linalg.norm(zd)
        wu = np.array([wx, wy, wvx, wvy]) / wn
        par = abs(float(np.dot(wu, zu)))
        u_orth[k] = math.sqrt(max(0.0, 1.0 - par * par))

    rates = {}
    for wname, s0, s1 in [
        ("early_390_774", 390, 774),
        ("precursor_780_1224", 780, 1224),
        ("late_1230_1500", 1230, 1500),
        ("full_0_1500", 0, 1500),
    ]:
        dt_w = float(seg_edges[s1] - seg_edges[s0])
        cl_w = float(cum_log[s1] - cum_log[s0])
        rates[wname] = {"dt_yr": dt_w, "cum_log": cl_w, "rate_yr_inv": cl_w / dt_w}

    return {
        "t_yr": seg_edges,
        "pos_x": pos_x,
        "pos_y": pos_y,
        "cum_log": cum_log,
        "u_orth": u_orth,
        "rates": rates,
    }


# ---------------------------------------------------------------------------
# 2. Kick-Consistent Observational Burst-Copy Diagnostic (Inertial + Rotating)
# ---------------------------------------------------------------------------
def run_kick_consistent_burst(
    sim: rebound.Simulation,
    seg_idx: int,
    seg_edges: np.ndarray,
    tau_ab: float,
    is_kepler: bool,
    is_static: bool,
    apply_kicks: bool,
    integrator: str,
    whfast_dt: float,
    burst_yr: float = 22.0,
    dt_burst: float = 0.004,
    n_az_bins: int = 180,
) -> Dict[str, object]:
    """
    Non-intrusive burst-copy diagnostic starting at exact segment boundary seg_edges[seg_idx].
    When apply_kicks=True (and neither Kepler nor static), applies ALL scheduled split-step
    binary homothety contractions inside [t0, t0 + burst_yr] at exact segment boundaries!
    Measures BOTH:
      - Inertial-frame 5-yr & 20-yr averaged elements + matched-azimuth r_inert(phi_p), AND
      - Outer-companion co-rotating matched-azimuth r_rot(phi_p - lam_out) (preserving
        evection-locked apsidal orientation without 20-yr inertial precession washout!).
    """
    sim_b = sim.copy()
    if integrator == "whfast":
        _rebind_whfast(sim_b, whfast_dt)

    t0 = float(sim_b.t)
    t_max_b = min(t0 + burst_yr, float(seg_edges[-1]))
    n_steps = max(10, int(round((t_max_b - t0) / dt_burst)))
    t_grid = t0 + np.arange(n_steps + 1) * dt_burst

    r_arr = np.empty(n_steps + 1)
    a_arr = np.empty(n_steps + 1)
    e_arr = np.empty(n_steps + 1)
    ex_arr = np.empty(n_steps + 1)
    ey_arr = np.empty(n_steps + 1)
    X_arr = np.empty(n_steps + 1)
    Y_arr = np.empty(n_steps + 1)
    lam_arr = np.empty(n_steps + 1)
    phi_arr = np.empty(n_steps + 1)
    lo_arr = np.empty(n_steps + 1)
    px_arr = np.empty(n_steps + 1)
    py_arr = np.empty(n_steps + 1)

    do_kicks = apply_kicks and (not is_kepler) and (not is_static)
    cur_seg = seg_idx
    seg_started = False
    t_seg_prev = t0
    dt_cur_seg = 0.0
    kicks_applied_in_burst = 0

    for k, tk in enumerate(t_grid):
        if k > 0:
            if not do_kicks:
                sim_b.integrate(float(tk), exact_finish_time=0 if integrator == "whfast" else 1)
            else:
                # Advance smoothly across any scheduled segment boundary <= tk
                step_guard = (whfast_dt * 1.1) if integrator == "whfast" else 1e-10
                while sim_b.t < float(tk) - 1e-11:
                    if not seg_started:
                        if cur_seg >= len(seg_edges) - 1:
                            sim_b.integrate(float(tk), exact_finish_time=0 if integrator == "whfast" else 1)
                            break
                        t_seg_prev = float(sim_b.t)
                        t_seg_aim = float(seg_edges[cur_seg + 1])
                        dt_cur_seg = t_seg_aim - t_seg_prev
                        _apply_binary_homothety(sim_b, math.exp(0.5 * dt_cur_seg / tau_ab))
                        if integrator == "whfast":
                            _rebind_whfast(sim_b, whfast_dt)
                        seg_started = True
                    t_seg_aim = float(seg_edges[cur_seg + 1])
                    if float(tk) < t_seg_aim - step_guard:
                        sim_b.integrate(float(tk), exact_finish_time=0 if integrator == "whfast" else 1)
                        break
                    else:
                        if sim_b.t < t_seg_aim - 1e-12:
                            sim_b.integrate(t_seg_aim, exact_finish_time=0 if integrator == "whfast" else 1)
                        dt_rem = (float(sim_b.t) - t_seg_prev) - 0.5 * dt_cur_seg
                        _apply_binary_homothety(sim_b, math.exp(dt_rem / tau_ab))
                        if integrator == "whfast":
                            _rebind_whfast(sim_b, whfast_dt)
                        kicks_applied_in_burst += 1
                        cur_seg += 1
                        seg_started = False
                        if float(tk) <= float(sim_b.t) + 1e-11:
                            break

        sn = extract_full_snapshot(sim_b, is_kepler=is_kepler)
        rx, ry = sn["px_rel"], sn["py_rel"]
        r_arr[k] = math.hypot(rx, ry)
        a_arr[k] = sn["a_p"]
        e_arr[k] = sn["e_p"]
        ex_arr[k] = sn["ex"]
        ey_arr[k] = sn["ey"]
        X_arr[k] = sn["X"]
        Y_arr[k] = sn["Y"]
        lam_arr[k] = sn["lam_p"]
        phi_arr[k] = sn["phi_p"]
        lo_arr[k] = sn["lam_out"]
        px_arr[k] = rx
        py_arr[k] = ry

    lam_unw = np.unwrap(lam_arr)
    phi_unw = np.unwrap(phi_arr)
    lo_unw = np.unwrap(lo_arr)
    # Co-rotating azimuth relative to outer companion (for Kepler, lo_unw == 0 -> coincides with inertial)
    phi_rot_unw = phi_unw - lo_unw

    m5 = (t_grid - t0) <= 5.0 + 1e-9
    m20 = (t_grid - t0) <= 20.0 + 1e-9

    def avg_stats(mask: np.ndarray) -> Dict[str, float]:
        ex_m = float(np.mean(ex_arr[mask]))
        ey_m = float(np.mean(ey_arr[mask]))
        X_m = float(np.mean(X_arr[mask]))
        Y_m = float(np.mean(Y_arr[mask]))
        dt_w = float(t_grid[mask][-1] - t_grid[mask][0])
        return {
            "a_g": float(np.mean(r_arr[mask])),
            "a_osc_mean": float(np.mean(a_arr[mask])),
            "ex": ex_m,
            "ey": ey_m,
            "e_vec": math.hypot(ex_m, ey_m),
            "varpi": math.atan2(ey_m, ex_m),
            "X": X_m,
            "Y": Y_m,
            "E_rot_norm": math.hypot(X_m, Y_m),
            "theta": math.atan2(math.sin(2.0 * math.atan2(Y_m, X_m)), math.cos(2.0 * math.atan2(Y_m, X_m))),
            "n_mean": float((lam_unw[mask][-1] - lam_unw[mask][0]) / max(dt_w, 1e-12)),
        }

    az_grid = np.linspace(0.0, 2.0 * math.pi, n_az_bins, endpoint=False)

    def build_az_profile(ang_20: np.ndarray) -> np.ndarray:
        if len(ang_20) < 20 or (not np.all(np.diff(ang_20) > 0.0)):
            return np.full(n_az_bins, np.nan)
        cs_r = CubicSpline(ang_20, r_arr[m20])
        k0 = int(math.ceil(ang_20[0] / (2.0 * math.pi)))
        k1 = int(math.floor(ang_20[-1] / (2.0 * math.pi))) - 1
        if k1 < k0:
            return np.full(n_az_bins, np.nan)
        revs = np.arange(k0, k1 + 1)
        phi_eval = (2.0 * math.pi * revs[:, None]) + az_grid[None, :]
        return np.mean(cs_r(phi_eval), axis=0)

    r_prof_inert_20 = build_az_profile(phi_unw[m20])
    r_prof_rot_20 = build_az_profile(phi_rot_unw[m20])

    return {
        "t_yr": t0,
        "t_end_20_yr": float(t_grid[m20][-1]),
        "kicks_applied_in_burst": kicks_applied_in_burst,
        "osc": {
            "px_rel": float(px_arr[0]),
            "py_rel": float(py_arr[0]),
            "a_p": float(a_arr[0]),
            "e_p": float(e_arr[0]),
            "ex": float(ex_arr[0]),
            "ey": float(ey_arr[0]),
            "lam_p": float(lam_arr[0]),
            "phi_p": float(phi_arr[0]),
        },
        "avg5": avg_stats(m5),
        "avg20": avg_stats(m20),
        "r_prof_inert_20": r_prof_inert_20,
        "r_prof_rot_20": r_prof_rot_20,
    }


# ---------------------------------------------------------------------------
# 3. Exact First-Order Variational FTLE Runner (Exact Shared Segment Boundaries)
# ---------------------------------------------------------------------------
def run_s5_variational_x(
    tag: str,
    phase_idx: int,
    cal: Dict[str, float],
    irow: Dict[str, float],
    integrator: str,
    whfast_dt: float,
    ias15_eps: float,
    dx_pert_au: float = 0.0,
    is_kepler: bool = False,
    is_static: bool = False,
    reset_intervals: Tuple[int, ...] = (6, 30),
) -> Dict[str, object]:
    """
    Propagate exact first-order variational equations for initial x perturbation (L0, 0, 0, 0)
    with one probe per reset interval in reset_intervals (e.g. 6 seg ~ 93 yr, 30 seg ~ 465 yr).
    Logs exact unreset instantaneous cumulative log stretch at EVERY shared segment boundary
    (0, 390, 774, 780, 1224, 1230, 1500) so window comparisons have ZERO boundary straddling.
    """
    t0_wall = time.perf_counter()
    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    if is_kepler:
        sim = build_kepler_control_sim(irow=irow, integrator=integrator, whfast_dt=whfast_dt, ias15_eps=ias15_eps, dx_pert_au=dx_pert_au)
        ref_idx = 1
        massive_indices = [0]
    else:
        sim = build_v1_4body_sim(cal=cal, irow=irow, integrator=integrator, whfast_dt=whfast_dt, ias15_eps=ias15_eps, dx_pert_au=dx_pert_au)
        ref_idx = 2
        massive_indices = [0, 1, 3]

    use_tp_var = (integrator == "ias15")
    vsets = []
    for _ in reset_intervals:
        if use_tp_var:
            vs = sim.add_variation(testparticle=ref_idx)
            vp = vs.particles[0]
        else:
            vs = sim.add_variation()
            vp = vs.particles[ref_idx]
        vp.x = float(L0_SCALE_AU)
        vp.y = 0.0
        vp.vx = 0.0
        vp.vy = 0.0
        vsets.append(vs)

    if integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    else:
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)

    n_p = len(reset_intervals)
    cum_log = [0.0 for _ in range(n_p)]
    step_t: List[List[float]] = [[] for _ in range(n_p)]
    step_cl: List[List[float]] = [[] for _ in range(n_p)]
    bound_t: Dict[int, float] = {0: 0.0}
    bound_cl: List[Dict[int, float]] = [{0: 0.0} for _ in range(n_p)]

    max_kick_j_err = 0.0
    max_star_var = 0.0
    do_kicks = (not is_kepler) and (not is_static)

    # Save reference planet relative positions at segment boundaries for analytic Kepler verification
    ref_x_hist = np.empty(n_segments + 1)
    ref_y_hist = np.empty(n_segments + 1)
    sn0 = extract_full_snapshot(sim, is_kepler=is_kepler)
    ref_x_hist[0], ref_y_hist[0] = sn0["px_rel"], sn0["py_rel"]

    def read_v() -> np.ndarray:
        arr = np.empty((n_p, 4))
        for j, vs in enumerate(vsets):
            vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
            arr[j] = [vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR]
        return arr

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev

        if do_kicks:
            wb = read_v()
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            wa = read_v()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        sim.integrate(t_aim, exact_finish_time=0 if integrator == "whfast" else 1)
        t_now = float(sim.t)

        if do_kicks:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            wb = read_v()
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            wa = read_v()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        seg_num = s + 1
        sn = extract_full_snapshot(sim, is_kepler=is_kepler)
        ref_x_hist[seg_num], ref_y_hist[seg_num] = sn["px_rel"], sn["py_rel"]

        # Record exact instantaneous cumulative log stretch at shared boundaries BEFORE any reset
        if seg_num in SHARED_SEG_BOUNDARIES:
            bound_t[seg_num] = t_now
            wv = read_v()
            for j in range(n_p):
                wn = float(np.linalg.norm(wv[j]))
                bound_cl[j][seg_num] = cum_log[j] + math.log(max(wn, 1e-300))

        # Periodic renormalization on each probe's own schedule
        any_reset = False
        for j, iseg in enumerate(reset_intervals):
            if (seg_num % iseg == 0) or (seg_num == n_segments):
                vs = vsets[j]
                if not use_tp_var:
                    for mi in massive_indices:
                        pm = vs.particles[mi]
                        max_star_var = max(max_star_var, abs(pm.x), abs(pm.y), abs(pm.vx), abs(pm.vy))
                vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
                w = np.array([vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR])
                wn = float(np.linalg.norm(w))
                cum_log[j] += math.log(max(wn, 1e-300))
                step_t[j].append(t_now)
                step_cl[j].append(cum_log[j])
                vp.x /= wn
                vp.y /= wn
                vp.vx /= wn
                vp.vy /= wn
                any_reset = True

        if any_reset and integrator == "whfast":
            _rebind_whfast(sim, whfast_dt)

    # Package exact shared-boundary AND original-window rates for each reset interval
    rows = []
    npz_out: Dict[str, object] = {"units_json": json.dumps(UNITS_META)}
    for j, iseg in enumerate(reset_intervals):
        t_arr = np.array(step_t[j])
        cl_arr = np.array(step_cl[j])
        npz_out[f"s{iseg}_t"] = t_arr
        npz_out[f"s{iseg}_cum_log"] = cl_arr

        def b_metrics(s0: int, s1: int) -> Tuple[float, float, float]:
            dt_w = bound_t[s1] - bound_t[s0]
            cl_w = bound_cl[j][s1] - bound_cl[j][s0]
            return dt_w, cl_w, cl_w / dt_w

        dt_e, cl_e, r_e = b_metrics(390, 774)
        dt_p, cl_p, r_p = b_metrics(780, 1224)
        dt_l, cl_l, r_l = b_metrics(1230, 1500)
        dt_f, cl_f, r_f = b_metrics(0, 1500)

        # Also compute Stage 4 original window convention (12k-19k, 19k-end) for direct side-by-side comparison
        dt_steps = np.diff(np.concatenate([[0.0], t_arr]))
        ls_steps = np.diff(np.concatenate([[0.0], cl_arr]))
        m_12_19 = (t_arr > 12000.0) & (t_arr <= 19000.0)
        m_19_end = (t_arr > 19000.0) & (t_arr <= 23246.0)
        orig_12_19 = float(np.sum(ls_steps[m_12_19]) / max(np.sum(dt_steps[m_12_19]), 1e-9))
        orig_19_end = float(np.sum(ls_steps[m_19_end]) / max(np.sum(dt_steps[m_19_end]), 1e-9))

        rows.append({
            "tag": tag,
            "phase_idx": phase_idx,
            "is_kepler": is_kepler,
            "is_static": is_static,
            "integrator": integrator,
            "whfast_dt": whfast_dt,
            "ias15_eps": ias15_eps,
            "dx_pert_au": dx_pert_au,
            "reset_segs": iseg,
            "max_kick_j_err": max_kick_j_err,
            "max_star_var": max_star_var,
            "dt_390_774": dt_e,
            "cl_390_774": cl_e,
            "rate_390_774": r_e,
            "dt_780_1224": dt_p,
            "cl_780_1224": cl_p,
            "rate_780_1224": r_p,
            "dt_1230_1500": dt_l,
            "cl_1230_1500": cl_l,
            "rate_1230_1500": r_l,
            "dt_0_1500": dt_f,
            "cl_0_1500": cl_f,
            "rate_0_1500": r_f,
            "orig_rate_12k_19k": orig_12_19,
            "orig_rate_19k_end": orig_19_end,
            "wall_sec": time.perf_counter() - t0_wall,
        })

    np.savez_compressed(os.path.join(S5_TS, f"s5_var_p{phase_idx}_{tag}.npz"), **npz_out)
    return {
        "tag": tag,
        "rows": rows,
        "ref_x_hist": ref_x_hist,
        "ref_y_hist": ref_y_hist,
        "bound_cl_s6": bound_cl[0],
        "wall_sec": time.perf_counter() - t0_wall,
    }


def run_static_fd_safe_check(
    cal: Dict[str, float],
    irow: Dict[str, float],
    ias15_eps: float = 1e-9,
    deltas: Tuple[float, ...] = (1e-7, 1e-8),
    reset_segs: int = 30,
) -> Dict[str, object]:
    """
    Cancellation-free finite-difference Benettin check (delta0 in {1e-7, 1e-8}, preserving ~8-9
    significant digits in float64) on the static 4-body control (tau_ab = inf) using IAS15
    with sim.N_active = 3 so massless reference and shadow particles share the identical 3-body
    gravitational field without mutual interaction.
    """
    t0_wall = time.perf_counter()
    n_segments = 1500
    t_end = float(cal["t_end"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    a_b0 = float(cal["a_b0_4b_cal"])
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(float(irow["lambda_b0_deg"])))
    sim.move_to_com()
    sim.add(
        m=0.03,
        primary=sim.com(),
        a=4.0,
        e=0.0,
        inc=0.0,
        Omega=0.0,
        omega=0.0,
        M=math.radians(float(irow["lambda_out0_deg"])),
    )
    sim.move_to_com()
    # Binary barycenter in COM frame before adding massless particles
    bc_x = 0.5 * (sim.particles[0].x + sim.particles[1].x)
    bc_y = 0.5 * (sim.particles[0].y + sim.particles[1].y)
    bc_vx = 0.5 * (sim.particles[0].vx + sim.particles[1].vx)
    bc_vy = 0.5 * (sim.particles[0].vy + sim.particles[1].vy)

    px0 = bc_x + float(irow["p_rel_x"])
    py0 = bc_y + float(irow["p_rel_y"])
    pvx0 = bc_vx + float(irow["p_rel_vx"])
    pvy0 = bc_vy + float(irow["p_rel_vy"])

    sim.add(m=0.0, x=px0, y=py0, z=0.0, vx=pvx0, vy=pvy0, vz=0.0)  # idx 3: ref
    for d0 in deltas:
        sim.add(m=0.0, x=px0 + d0 * L0_SCALE_AU, y=py0, z=0.0, vx=pvx0, vy=pvy0, vz=0.0)
    sim.N_active = 3
    sim.integrator = "ias15"
    sim.integrator.epsilon = ias15_eps
    sim.dt = 1.25e-4

    n_d = len(deltas)
    cum_log = [0.0 for _ in range(n_d)]
    bound_t: Dict[int, float] = {0: 0.0}
    bound_cl: List[Dict[int, float]] = [{0: 0.0} for _ in range(n_d)]

    for s in range(n_segments):
        t_aim = float(seg_edges[s + 1])
        sim.integrate(t_aim, exact_finish_time=1)
        t_now = float(sim.t)
        seg_num = s + 1
        pref = sim.particles[3]

        if seg_num in SHARED_SEG_BOUNDARIES:
            bound_t[seg_num] = t_now
            for j, d0 in enumerate(deltas):
                ps = sim.particles[4 + j]
                w = np.array([
                    (ps.x - pref.x) / L0_SCALE_AU,
                    (ps.y - pref.y) / L0_SCALE_AU,
                    (ps.vx - pref.vx) / V0_SCALE_AU_YR,
                    (ps.vy - pref.vy) / V0_SCALE_AU_YR,
                ])
                wn = float(np.linalg.norm(w))
                bound_cl[j][seg_num] = cum_log[j] + math.log(max(wn / d0, 1e-300))

        if (seg_num % reset_segs == 0) or (seg_num == n_segments):
            for j, d0 in enumerate(deltas):
                ps = sim.particles[4 + j]
                w = np.array([
                    (ps.x - pref.x) / L0_SCALE_AU,
                    (ps.y - pref.y) / L0_SCALE_AU,
                    (ps.vx - pref.vx) / V0_SCALE_AU_YR,
                    (ps.vy - pref.vy) / V0_SCALE_AU_YR,
                ])
                wn = float(np.linalg.norm(w))
                cum_log[j] += math.log(max(wn / d0, 1e-300))
                scale = d0 / wn
                ps.x = pref.x + (ps.x - pref.x) * scale
                ps.y = pref.y + (ps.y - pref.y) * scale
                ps.vx = pref.vx + (ps.vx - pref.vx) * scale
                ps.vy = pref.vy + (ps.vy - pref.vy) * scale

    rows = []
    for j, d0 in enumerate(deltas):
        row = {"tag": f"static_fd_safe_d{d0:.0e}", "delta0": d0, "reset_segs": reset_segs}
        for wname, s0, s1 in [
            ("390_774", 390, 774),
            ("780_1224", 780, 1224),
            ("1230_1500", 1230, 1500),
            ("0_1500", 0, 1500),
        ]:
            dt_w = bound_t[s1] - bound_t[s0]
            cl_w = bound_cl[j][s1] - bound_cl[j][s0]
            row[f"cl_{wname}"] = cl_w
            row[f"rate_{wname}"] = cl_w / dt_w
        row["wall_sec"] = time.perf_counter() - t0_wall
        rows.append(row)
    return {"rows": rows, "wall_sec": time.perf_counter() - t0_wall}

