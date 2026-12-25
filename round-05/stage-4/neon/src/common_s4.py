"""
Round 05 Stage 4 (Neon Independent) — Shared Primitives, Non-Intrusive Diagnostics,
Matched-Azimuth Geometry Extractor, and Benettin FTLE Helpers.

Units throughout Stage 4:
  length   : AU
  time     : yr
  mass     : M_sun
  velocity : AU/yr
  angle    : rad (degrees explicitly labeled _deg)
  G        : 4 * pi^2 AU^3 yr^-2 M_sun^-1
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import rebound
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S4_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S4_DATA = os.path.join(S4_DIR, "data")
S4_TS = os.path.join(S4_DATA, "timeseries")
S4_FIG = os.path.join(S4_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S4_DIR, "..", "..", ".."))
S2_SRC = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "src")
S2_DATA = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data")
S3_DIR = os.path.join(REPO_ROOT, "round-05", "stage-3", "neon")

os.makedirs(S4_TS, exist_ok=True)
os.makedirs(S4_FIG, exist_ok=True)

if S2_SRC not in sys.path:
    sys.path.insert(0, S2_SRC)

from common_r5s2 import (  # noqa: E402
    G_ASTRO,
    _apply_binary_homothety,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    classify_evection_r4,
    compute_unwrapped_theta_deg,
    evection_reference_scales,
)

# Natural dimensionless phase-space scales for V1 (4.0 AU, a_p0 ~ 0.30 AU, M_b = 1.0 M_sun)
L0_SCALE_AU = 0.2999893524657287
V0_SCALE_AU_YR = math.sqrt(G_ASTRO * 1.0 / L0_SCALE_AU)  # 11.471981373... AU/yr

UNITS_META = {
    "length": "AU",
    "time": "yr",
    "mass": "M_sun",
    "velocity": "AU/yr",
    "angle": "rad",
    "G_ASTRO": float(G_ASTRO),
    "L0_SCALE_AU": float(L0_SCALE_AU),
    "V0_SCALE_AU_YR": float(V0_SCALE_AU_YR),
}

# Pre-registered 34 diagnostic checkpoint epochs (yr) for burst-copy averaging & matched-azimuth sections
BURST_CHECKPOINTS_YR = np.array(
    list(range(0, 12001, 1000)) + list(range(12500, 23001, 500)) + [23200],
    dtype=float,
)


def verify_stage3_seal() -> Dict[str, object]:
    """Verify all files listed in round-05/stage-3/neon/seal_final.txt."""
    seal_path = os.path.join(S3_DIR, "seal_final.txt")
    n_ok = 0
    with open(seal_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected_hash, rel_path = line.split(None, 1)
            full_path = os.path.join(REPO_ROOT, rel_path)
            actual_hash = hashlib.sha256(open(full_path, "rb").read()).hexdigest()
            if actual_hash != expected_hash:
                raise RuntimeError(f"Stage 3 seal mismatch on {rel_path}: {actual_hash} != {expected_hash}")
            n_ok += 1
    return {"seal_path": seal_path, "n_verified": n_ok, "status": "OK"}


def load_v1_setup() -> Tuple[Dict[str, float], pd.DataFrame]:
    """Load exact Stage 2/3 V1 (4.0 AU) calibration and 16-phase Cartesian initial states."""
    with open(os.path.join(S2_DATA, "v1_calibration.json"), "r") as f:
        cal = json.load(f)
    df_init = pd.read_csv(os.path.join(S2_DATA, "v1_16phase_initial_states.csv"))
    return cal, df_init


def build_v1_4body_sim(
    cal: Dict[str, float],
    irow: Dict[str, float],
    integrator: str = "whfast",
    whfast_dt: float = 1.25e-4,
    ias15_eps: float = 1e-9,
    dx_pert_au: float = 0.0,
    extra_shadow_deltas: Optional[List[Tuple[float, float, float, float]]] = None,
) -> rebound.Simulation:
    """
    Build V1 4.0 AU 4-body simulation with exact archived Cartesian start.
    CRITICAL: Any massless shadow particles (extra_shadow_deltas = [(dx, dy, dvx, dvy), ...])
    are inserted immediately after particle 2 and STRICTLY BEFORE the outer companion (last particle)
    so WHFast Jacobi coordinates use the exact binary barycenter (M_b = 1.0 M_sun) for every test particle.
    """
    a_b0 = float(cal["a_b0_4b_cal"])
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(float(irow["lambda_b0_deg"])))
    sim.move_to_com()

    px0 = float(irow["p_rel_x"]) + dx_pert_au
    py0 = float(irow["p_rel_y"])
    pvx0 = float(irow["p_rel_vx"])
    pvy0 = float(irow["p_rel_vy"])
    sim.add(m=0.0, x=px0, y=py0, z=0.0, vx=pvx0, vy=pvy0, vz=0.0)

    if extra_shadow_deltas:
        for ddx, ddy, ddvx, ddvy in extra_shadow_deltas:
            sim.add(
                m=0.0,
                x=px0 + float(ddx),
                y=py0 + float(ddy),
                z=0.0,
                vx=pvx0 + float(ddvx),
                vy=pvy0 + float(ddvy),
                vz=0.0,
            )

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

    if integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    elif integrator == "ias15":
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)
    else:
        raise ValueError(f"Unsupported integrator: {integrator}")
    return sim


def build_kepler_control_sim(
    irow: Dict[str, float],
    integrator: str = "ias15",
    whfast_dt: float = 1.25e-4,
    ias15_eps: float = 1e-9,
    dx_pert_au: float = 0.0,
    extra_shadow_deltas: Optional[List[Tuple[float, float, float, float]]] = None,
) -> rebound.Simulation:
    """
    Build regular integrable 2-body Kepler control (single central mass M = 1.0 M_sun,
    NO binary quadrupole, NO outer companion, NO kicks) using the exact same relative planet state.
    """
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=1.0, x=0.0, y=0.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
    px0 = float(irow["p_rel_x"]) + dx_pert_au
    py0 = float(irow["p_rel_y"])
    pvx0 = float(irow["p_rel_vx"])
    pvy0 = float(irow["p_rel_vy"])
    sim.add(m=0.0, x=px0, y=py0, z=0.0, vx=pvx0, vy=pvy0, vz=0.0)

    if extra_shadow_deltas:
        for ddx, ddy, ddvx, ddvy in extra_shadow_deltas:
            sim.add(
                m=0.0,
                x=px0 + float(ddx),
                y=py0 + float(ddy),
                z=0.0,
                vx=pvx0 + float(ddvx),
                vy=pvy0 + float(ddvy),
                vz=0.0,
            )

    if integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    elif integrator == "ias15":
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)
    else:
        raise ValueError(f"Unsupported integrator: {integrator}")
    return sim


def extract_full_snapshot(sim: rebound.Simulation, is_kepler: bool = False) -> Dict[str, float]:
    """Read complete Cartesian states and osculating orbital elements without mutating sim."""
    if is_kepler:
        p0, pp = sim.particles[0], sim.particles[1]
        rr = np.array([pp.x - p0.x, pp.y - p0.y, 0.0])
        vv = np.array([pp.vx - p0.vx, pp.vy - p0.vy, 0.0])
        orb_p = _osculating_elements_rel(rr, vv, G_ASTRO * float(p0.m))
        ep = float(orb_p["e"])
        wp = float(orb_p["varpi"])
        return {
            "t_yr": float(sim.t),
            "px_rel": float(rr[0]),
            "py_rel": float(rr[1]),
            "pvx_rel": float(vv[0]),
            "pvy_rel": float(vv[1]),
            "px_inert": float(pp.x),
            "py_inert": float(pp.y),
            "pvx_inert": float(pp.vx),
            "pvy_inert": float(pp.vy),
            "s1_x": float(p0.x),
            "s1_y": float(p0.y),
            "s1_vx": float(p0.vx),
            "s1_vy": float(p0.vy),
            "s2_x": float("nan"),
            "s2_y": float("nan"),
            "s2_vx": float("nan"),
            "s2_vy": float("nan"),
            "out_x": float("nan"),
            "out_y": float("nan"),
            "out_vx": float("nan"),
            "out_vy": float("nan"),
            "a_b": float("nan"),
            "lam_b": float("nan"),
            "lam_out": 0.0,
            "a_p": float(orb_p["a"]),
            "e_p": ep,
            "varpi_p": wp,
            "lam_p": float(orb_p["lam"]),
            "phi_p": math.atan2(float(rr[1]), float(rr[0])),
            "ex": ep * math.cos(wp),
            "ey": ep * math.sin(wp),
            "X": ep * math.cos(wp),
            "Y": ep * math.sin(wp),
        }

    p0, p1, pp, pout = sim.particles[0], sim.particles[1], sim.particles[2], sim.particles[-1]
    m_c, r_c, v_c = _bary_state([p0, p1])
    orb_b = _osculating_elements_rel(
        np.array([p1.x - p0.x, p1.y - p0.y, 0.0]),
        np.array([p1.vx - p0.vx, p1.vy - p0.vy, 0.0]),
        G_ASTRO * float(m_c),
    )
    rr = np.array([pp.x, pp.y, 0.0]) - r_c
    vv = np.array([pp.vx, pp.vy, 0.0]) - v_c
    orb_p = _osculating_elements_rel(rr, vv, G_ASTRO * float(m_c))
    m_in, r_in, v_in = _bary_state([p0, p1, pp])
    orb_o = _osculating_elements_rel(
        np.array([pout.x, pout.y, 0.0]) - r_in,
        np.array([pout.vx, pout.vy, 0.0]) - v_in,
        G_ASTRO * float(m_in + pout.m),
    )
    ep = float(orb_p["e"])
    wp = float(orb_p["varpi"])
    lo = float(orb_o["lam"])
    th1 = wp - lo
    return {
        "t_yr": float(sim.t),
        "px_rel": float(rr[0]),
        "py_rel": float(rr[1]),
        "pvx_rel": float(vv[0]),
        "pvy_rel": float(vv[1]),
        "px_inert": float(pp.x),
        "py_inert": float(pp.y),
        "pvx_inert": float(pp.vx),
        "pvy_inert": float(pp.vy),
        "s1_x": float(p0.x),
        "s1_y": float(p0.y),
        "s1_vx": float(p0.vx),
        "s1_vy": float(p0.vy),
        "s2_x": float(p1.x),
        "s2_y": float(p1.y),
        "s2_vx": float(p1.vx),
        "s2_vy": float(p1.vy),
        "out_x": float(pout.x),
        "out_y": float(pout.y),
        "out_vx": float(pout.vx),
        "out_vy": float(pout.vy),
        "a_b": float(orb_b["a"]),
        "lam_b": float(orb_b["lam"]),
        "lam_out": lo,
        "a_p": float(orb_p["a"]),
        "e_p": ep,
        "varpi_p": wp,
        "lam_p": float(orb_p["lam"]),
        "phi_p": math.atan2(float(rr[1]), float(rr[0])),
        "ex": ep * math.cos(wp),
        "ey": ep * math.sin(wp),
        "X": ep * math.cos(th1),
        "Y": ep * math.sin(th1),
    }


def run_burst_copy_diagnostic(
    sim: rebound.Simulation,
    is_kepler: bool,
    integrator: str,
    whfast_dt: float,
    burst_yr: float = 22.0,
    dt_burst: float = 0.002,
    n_az_bins: int = 180,
) -> Dict[str, object]:
    """
    Non-intrusive burst-copy diagnostic at checkpoint t_k = sim.t.
    Integrates sim.copy() for burst_yr at dt_burst to measure:
      1) Instantaneous osculating elements at t_k;
      2) Physical-window averaged elements over BOTH W = 5.0 yr and W = 20.0 yr
         (guiding radius a_g = <r_rel>, mean osculating a_p, smoothed eccentricity vector (ex, ey),
          smoothed outer evection vector (X, Y), mean orbital frequency n_mean);
      3) Phase-removed matched-azimuth orbit-shape profiles r_bar(phi), vr_bar(phi), vt_bar(phi),
         ex_bar(phi), ey_bar(phi) on n_az_bins uniform azimuths in [0, 2*pi), using CubicSpline
         on strictly monotonic unwrapped azimuth phi_p (and single-revolution profile r_rev0(phi)).
    """
    sim_b = sim.copy()
    if integrator == "whfast":
        _rebind_whfast(sim_b, whfast_dt)

    t0 = float(sim_b.t)
    n_steps = int(round(burst_yr / dt_burst))
    t_grid = t0 + np.arange(n_steps + 1) * dt_burst

    r_arr = np.empty(n_steps + 1)
    vr_arr = np.empty(n_steps + 1)
    vt_arr = np.empty(n_steps + 1)
    a_arr = np.empty(n_steps + 1)
    e_arr = np.empty(n_steps + 1)
    ex_arr = np.empty(n_steps + 1)
    ey_arr = np.empty(n_steps + 1)
    X_arr = np.empty(n_steps + 1)
    Y_arr = np.empty(n_steps + 1)
    lam_arr = np.empty(n_steps + 1)
    phi_arr = np.empty(n_steps + 1)
    px_arr = np.empty(n_steps + 1)
    py_arr = np.empty(n_steps + 1)

    for k, tk in enumerate(t_grid):
        if k > 0:
            sim_b.integrate(float(tk), exact_finish_time=0 if integrator == "whfast" else 1)
        sn = extract_full_snapshot(sim_b, is_kepler=is_kepler)
        rx, ry = sn["px_rel"], sn["py_rel"]
        vx, vy = sn["pvx_rel"], sn["pvy_rel"]
        rmag = math.hypot(rx, ry)
        r_arr[k] = rmag
        vr_arr[k] = (rx * vx + ry * vy) / max(rmag, 1e-15)
        vt_arr[k] = (rx * vy - ry * vx) / max(rmag, 1e-15)
        a_arr[k] = sn["a_p"]
        e_arr[k] = sn["e_p"]
        ex_arr[k] = sn["ex"]
        ey_arr[k] = sn["ey"]
        X_arr[k] = sn["X"]
        Y_arr[k] = sn["Y"]
        lam_arr[k] = sn["lam_p"]
        phi_arr[k] = sn["phi_p"]
        px_arr[k] = rx
        py_arr[k] = ry

    lam_unw = np.unwrap(lam_arr)
    phi_unw = np.unwrap(phi_arr)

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
            "e_scalar": float(np.mean(e_arr[mask])),
            "varpi": math.atan2(ey_m, ex_m),
            "X": X_m,
            "Y": Y_m,
            "theta": math.atan2(math.sin(2.0 * math.atan2(Y_m, X_m)), math.cos(2.0 * math.atan2(Y_m, X_m))),
            "n_mean": float((lam_unw[mask][-1] - lam_unw[mask][0]) / max(dt_w, 1e-12)),
        }

    # Matched-azimuth cubic-spline interpolation over all complete revolutions inside [0, 20] yr
    az_grid = np.linspace(0.0, 2.0 * math.pi, n_az_bins, endpoint=False)
    r_prof_20 = np.full(n_az_bins, np.nan)
    vr_prof_20 = np.full(n_az_bins, np.nan)
    vt_prof_20 = np.full(n_az_bins, np.nan)
    ex_prof_20 = np.full(n_az_bins, np.nan)
    ey_prof_20 = np.full(n_az_bins, np.nan)
    r_prof_rev0 = np.full(n_az_bins, np.nan)
    sec0 = {"r": float("nan"), "vr": float("nan"), "vt": float("nan"), "ex": float("nan"), "ey": float("nan"), "a": float("nan")}
    n_revs_used = 0

    phi20 = phi_unw[m20]
    if np.all(np.diff(phi20) > 0.0):
        cs_r = CubicSpline(phi20, r_arr[m20])
        cs_vr = CubicSpline(phi20, vr_arr[m20])
        cs_vt = CubicSpline(phi20, vt_arr[m20])
        cs_ex = CubicSpline(phi20, ex_arr[m20])
        cs_ey = CubicSpline(phi20, ey_arr[m20])
        cs_a = CubicSpline(phi20, a_arr[m20])

        k_start = int(math.ceil(phi20[0] / (2.0 * math.pi)))
        k_end = int(math.floor(phi20[-1] / (2.0 * math.pi))) - 1
        if k_end >= k_start:
            revs = np.arange(k_start, k_end + 1)
            n_revs_used = int(len(revs))
            phi_eval = (2.0 * math.pi * revs[:, None]) + az_grid[None, :]
            r_eval = cs_r(phi_eval)
            vr_eval = cs_vr(phi_eval)
            vt_eval = cs_vt(phi_eval)
            ex_eval = cs_ex(phi_eval)
            ey_eval = cs_ey(phi_eval)
            a_eval = cs_a(phi_eval)

            r_prof_20 = np.mean(r_eval, axis=0)
            vr_prof_20 = np.mean(vr_eval, axis=0)
            vt_prof_20 = np.mean(vt_eval, axis=0)
            ex_prof_20 = np.mean(ex_eval, axis=0)
            ey_prof_20 = np.mean(ey_eval, axis=0)
            r_prof_rev0 = r_eval[0]

            # Matched phi_p = 0 (mod 2*pi) Poincare section average over [0, 20] yr
            sec0 = {
                "r": float(np.mean(r_eval[:, 0])),
                "vr": float(np.mean(vr_eval[:, 0])),
                "vt": float(np.mean(vt_eval[:, 0])),
                "ex": float(np.mean(ex_eval[:, 0])),
                "ey": float(np.mean(ey_eval[:, 0])),
                "a": float(np.mean(a_eval[:, 0])),
            }

    return {
        "t_yr": t0,
        "osc": {
            "px_rel": float(px_arr[0]),
            "py_rel": float(py_arr[0]),
            "r": float(r_arr[0]),
            "a_p": float(a_arr[0]),
            "e_p": float(e_arr[0]),
            "ex": float(ex_arr[0]),
            "ey": float(ey_arr[0]),
            "X": float(X_arr[0]),
            "Y": float(Y_arr[0]),
            "lam_p": float(lam_arr[0]),
            "phi_p": float(phi_arr[0]),
        },
        "avg5": avg_stats(m5),
        "avg20": avg_stats(m20),
        "n_revs_20yr": n_revs_used,
        "sec0": sec0,
        "r_prof_20": r_prof_20,
        "vr_prof_20": vr_prof_20,
        "vt_prof_20": vt_prof_20,
        "ex_prof_20": ex_prof_20,
        "ey_prof_20": ey_prof_20,
        "r_prof_rev0": r_prof_rev0,
    }


def smooth_detrended_angle(t: np.ndarray, ang_unw: np.ndarray, sigma_yr: float) -> np.ndarray:
    """Linearly detrend an unwrapped monotonically increasing angle, apply Gaussian filter, add trend back."""
    dt = float(np.median(np.diff(t)))
    sig_pts = sigma_yr / dt
    tc = t - t[0]
    slope = float((ang_unw[-1] - ang_unw[0]) / max(tc[-1], 1e-12))
    resid = ang_unw - (ang_unw[0] + slope * tc)
    resid_sm = gaussian_filter1d(resid, sigma=sig_pts, mode="nearest")
    return ang_unw[0] + slope * tc + resid_sm


def compute_unlock_marker(t: np.ndarray, X: np.ndarray, Y: np.ndarray) -> Tuple[float, float, float]:
    """
    Task B unlock marker: first t > 6000 yr where unwrapped theta = 2*(varpi_p - lam_out)
    departs > 180 deg from its [6000, 12000] yr median. Also returns late A_theta and late dtheta.
    """
    th_deg = compute_unwrapped_theta_deg(X, Y)
    m_base = (t >= 6000.0) & (t <= 12000.0)
    center = float(np.median(th_deg[m_base])) if np.any(m_base) else float(th_deg[0])
    idx = np.flatnonzero((t > 6000.0) & (np.abs(th_deg - center) > 180.0))
    t_unlock = float(t[idx[0]]) if len(idx) else float("nan")
    m_late = t >= (t[-1] - 0.15 * t[-1])
    th_late = th_deg[m_late]
    # Wrapped late amplitude relative to circular mean
    th_rad_late = np.radians(th_late)
    cmean = math.atan2(float(np.mean(np.sin(th_rad_late))), float(np.mean(np.cos(th_rad_late))))
    diff_late = np.degrees(np.arctan2(np.sin(th_rad_late - cmean), np.cos(th_rad_late - cmean)))
    A_late = float(np.max(np.abs(diff_late)))
    dth_late = float(np.max(th_late) - np.min(th_late))
    return t_unlock, A_late, dth_late


def angle_diff_rad(a: float, b: float) -> float:
    """Wrapped signed angular difference a - b in (-pi, pi]."""
    return float(math.atan2(math.sin(a - b), math.cos(a - b)))
