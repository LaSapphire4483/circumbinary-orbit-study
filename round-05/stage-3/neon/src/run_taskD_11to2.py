"""
Round 05 Stage 3 (Neon Independent) — Task D: 11:2 Concomitant Phenomenon vs. Direct Cause.
  D1: 4.3 AU p=0 over t in [2800, 3100] yr (fixed contraction schedule, IAS15 eps=1e-9,
      dense dt=0.002 yr via non-intrusive per-kick sub-integration), offline subsampling at
      {0.04, 0.02, 0.01, 0.005, 0.002} yr + Gaussian-smoothed eccentricity-vector / detrended
      mean-longitude angles (sigma = 0.1, 0.2, 0.4 yr, trimmed to [2802, 3098] yr), compared
      on exact matched window with cross-review/zoom.csv.
  D2: 4.0 AU p=0, 7, 15 (1500 kicks) + p=15 (2000 kicks), dense non-intrusive dt=0.01 yr
      over t in [19000, 23245.3] yr, evaluating pre-specified independent timing events
      (t_psi_turn, t_theta_unlock, lag across sigma={0.12, 0.25, 0.50} yr and W={50, 100} yr)
      AND reproducing Codex's 100-yr bin metrics (windows.csv).
  D3: Matched-Jacobi-constant (exact C_J held equal to <1e-12) static 4-phase control at 4.3 AU
      across ref_inner (0.1008), target_11to2 (0.099606), ref_outer (0.0984) at e=0.175, 0.20.
"""

from __future__ import annotations

import argparse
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
from scipy.ndimage import gaussian_filter1d

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S3_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S3_DATA = os.path.join(S3_DIR, "data")
S3_TS = os.path.join(S3_DATA, "timeseries")
REPO_ROOT = os.path.abspath(os.path.join(S3_DIR, "..", "..", ".."))
S2_SRC = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "src")
S2_DATA = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data")
XREV_DIR = os.path.join(REPO_ROOT, "round-05", "stage-2", "cross-review")
os.makedirs(S3_TS, exist_ok=True)

if S2_SRC not in sys.path:
    sys.path.insert(0, S2_SRC)

from common_r5s2 import (  # noqa: E402
    G_ASTRO,
    _apply_binary_homothety,
    _bary_state,
    _measure_short_period_mean_state,
    _osculating_elements_rel,
    _rebind_whfast,
    jacobi_constant_cr3bp,
    solve_mean_matched_planet_state,
)
from run_i2_mechanism import (  # noqa: E402
    A_P_I2,
    W_BIN_I2_QUAD,
    analyze_window_observables,
    integrate_cr3bp_fixed_ab,
)


def smooth_detrended_angle(t: np.ndarray, ang_unw: np.ndarray, sigma_yr: float) -> np.ndarray:
    """Linearly detrend an unwrapped monotonically increasing angle, apply Gaussian filter, and add trend back."""
    dt = float(np.median(np.diff(t)))
    sig_pts = sigma_yr / dt
    tc = t - t[0]
    slope = float((ang_unw[-1] - ang_unw[0]) / max(tc[-1], 1e-12))
    resid = ang_unw - (ang_unw[0] + slope * tc)
    resid_sm = gaussian_filter1d(resid, sigma=sig_pts, mode="nearest")
    return ang_unw[0] + slope * tc + resid_sm


def extract_4body_angles(sim: rebound.Simulation) -> Tuple[float, float, float, float, float, float, float, float]:
    """Return (t, a_b, e_p, varpi_p, lam_p, lam_b, lam_out, phi_p)."""
    p0, p1, pp, pout = sim.particles[0], sim.particles[1], sim.particles[2], sim.particles[3]
    m_c, r_c, v_c = _bary_state([p0, p1])
    orb_b = _osculating_elements_rel(
        np.array([p1.x - p0.x, p1.y - p0.y, 0.0]),
        np.array([p1.vx - p0.vx, p1.vy - p0.vy, 0.0]),
        G_ASTRO * 1.0,
    )
    rr = np.array([pp.x, pp.y, 0.0]) - r_c
    vv = np.array([pp.vx, pp.vy, 0.0]) - v_c
    orb_p = _osculating_elements_rel(rr, vv, G_ASTRO * m_c)
    m_in, r_in, v_in = _bary_state([p0, p1, pp])
    orb_o = _osculating_elements_rel(
        np.array([pout.x, pout.y, 0.0]) - r_in,
        np.array([pout.vx, pout.vy, 0.0]) - v_in,
        G_ASTRO * (m_in + pout.m),
    )
    return (
        float(sim.t),
        float(orb_b["a"]),
        float(orb_p["e"]),
        float(orb_p["varpi"]),
        float(orb_p["lam"]),
        float(orb_b["lam"]),
        float(orb_o["lam"]),
        math.atan2(float(rr[1]), float(rr[0])),
    )


def run_d1_4p3_aliasing() -> None:
    t0 = time.perf_counter()
    print("=== [Task D.1] 4.3 AU p=0 (2800-3100 yr) IAS15 dense dt=0.002 yr aliasing & mean-angle audit ===", flush=True)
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
        a_b0=a_b0, target_a_g=a_p0, target_e_free=e_p0,
        target_varpi_rad=varpi_p0, lambda_b0_deg=lb0, M_p0_deg=mp0, whfast_dt=1.25e-4,
    )
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    sim.add(m=0.03, primary=sim.com(), a=4.3, e=0.0, inc=0.0, Omega=0.0, omega=0.0, M=math.radians(lo0))
    sim.move_to_com()
    sim.integrator = "ias15"
    sim.integrator.epsilon = 1e-9
    sim.dt = 1.25e-4

    # Advance strictly along exact Stage 2 kick_dt_yr schedule up to 3100 yr;
    # for kick intervals overlapping [2800, 3100], sample densely at dt=0.002 yr using a copy
    # of the kick-interval integration so contraction times are strictly fixed!
    dt_dense = 0.002
    n_dense = int(round(300.0 / dt_dense))  # 150,000 intervals -> 150,001 pts
    t_grid = np.linspace(2800.0, 3100.0, n_dense + 1)
    ab_arr = np.empty(n_dense + 1)
    ep_arr = np.empty(n_dense + 1)
    wp_arr = np.empty(n_dense + 1)
    lp_arr = np.empty(n_dense + 1)
    lb_arr = np.empty(n_dense + 1)
    lo_arr = np.empty(n_dense + 1)
    ph_arr = np.empty(n_dense + 1)

    t_now = 0.0
    k_kick = 1
    obs_idx = 0
    while t_now < 3100.0 - 1e-9:
        t_next = min(3100.0, k_kick * kick_dt_yr)
        dt_seg = t_next - t_now
        _apply_binary_homothety(sim, math.exp(0.5 * dt_seg / tau_ab))

        if t_next >= 2800.0 - 1e-9 and t_now <= 3100.0 + 1e-9:
            # Integrate a copy through dense output times inside [t_now, t_next] while main sim advances directly
            sim_sub = sim.copy()
            while obs_idx <= n_dense and t_grid[obs_idx] <= t_next + 1e-9:
                t_g = float(t_grid[obs_idx])
                if t_g > sim_sub.t + 1e-11:
                    sim_sub.integrate(t_g, exact_finish_time=1)
                # Note: at t_g inside the half-kicked drift, record exact state; at segment end apply 2nd half-kick on copy
                if abs(t_g - t_next) <= 1e-9:
                    sim_end_c = sim_sub.copy()
                    _apply_binary_homothety(sim_end_c, math.exp(0.5 * dt_seg / tau_ab))
                    vals = extract_4body_angles(sim_end_c)
                else:
                    vals = extract_4body_angles(sim_sub)
                ab_arr[obs_idx], ep_arr[obs_idx], wp_arr[obs_idx], lp_arr[obs_idx], lb_arr[obs_idx], lo_arr[obs_idx], ph_arr[obs_idx] = vals[1:]
                obs_idx += 1

        sim.integrate(t_next, exact_finish_time=1)
        _apply_binary_homothety(sim, math.exp(0.5 * dt_seg / tau_ab))
        t_now = sim.t
        k_kick += 1

    assert obs_idx == n_dense + 1, f"Expected {n_dense+1} samples, got {obs_idx}"
    # Verify consistency at Stage 2 0.04 yr samples
    z_s2 = np.load(os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "timeseries", "i2_migrating_p0_psi_zoom.npz"))
    max_de_vs_s2 = float(np.max(np.abs(ep_arr[::20] - z_s2["e_zoom"])))
    print(f"  Dense IAS15 2800-3100 yr done ({time.perf_counter()-t0:.1f}s); max|Δe| vs Stage 2 0.04yr = {max_de_vs_s2:.3e}", flush=True)

    # 1. Offline subsampling of raw osculating unwrap(psi)
    psi_raw_wrap = np.arctan2(np.sin(11.0 * lp_arr - 2.0 * lb_arr - 9.0 * wp_arr), np.cos(11.0 * lp_arr - 2.0 * lb_arr - 9.0 * wp_arr))
    raw_rows = []
    for dt_sub in (0.04, 0.02, 0.01, 0.005, 0.002):
        stride = int(round(dt_sub / dt_dense))
        ps = np.unwrap(psi_raw_wrap[::stride])
        dstep = np.abs(np.diff(ps))
        raw_rows.append({
            "dt_yr": dt_sub,
            "n_pts": int(len(ps)),
            "raw_psi_net_cycles": float((ps[-1] - ps[0]) / (2.0 * math.pi)),
            "raw_psi_span_cycles": float((np.max(ps) - np.min(ps)) / (2.0 * math.pi)),
            "max_step_rad": float(np.max(dstep)),
            "frac_steps_gt_2rad": float(np.mean(dstep > 2.0)),
        })
    df_raw = pd.DataFrame(raw_rows)
    df_raw.to_csv(os.path.join(S3_DATA, "taskD_d1_raw_subsampling.csv"), index=False)

    # Low-e ill-conditioning diagnostics
    e_min = float(np.min(ep_arr))
    t_emin = float(t_grid[int(np.argmin(ep_arr))])
    n_e_lt_002 = int(np.sum(ep_arr < 0.002))
    n_e_lt_005 = int(np.sum(ep_arr < 0.005))

    # 2. Nonsingular mean angles from Gaussian-smoothed eccentricity vector & detrended unwrapped longitudes
    # Unwrap lb and lp at dt=0.002 yr (well below Nyquist: T_b=0.0314 -> 15.7 pts/orbit, T_p=0.172 -> 86 pts/orbit!)
    lp_unw = np.unwrap(lp_arr)
    lb_unw = np.unwrap(lb_arr)
    phi_unw = np.unwrap(ph_arr)
    ex_arr = ep_arr * np.cos(wp_arr)
    ey_arr = ep_arr * np.sin(wp_arr)

    mean_rows = []
    m_trim = (t_grid >= 2802.0 - 1e-9) & (t_grid <= 3098.0 + 1e-9)
    t_tr = t_grid[m_trim]
    for sig in (0.1, 0.2, 0.4):
        sig_pts = sig / dt_dense
        ex_sm = gaussian_filter1d(ex_arr, sigma=sig_pts, mode="nearest")
        ey_sm = gaussian_filter1d(ey_arr, sigma=sig_pts, mode="nearest")
        e_sm = np.hypot(ex_sm, ey_sm)
        wp_sm = np.unwrap(np.arctan2(ey_sm, ex_sm))
        lp_sm = smooth_detrended_angle(t_grid, lp_unw, sig)
        lb_sm = smooth_detrended_angle(t_grid, lb_unw, sig)
        phi_sm = smooth_detrended_angle(t_grid, phi_unw, sig)

        for lon_mode, lp_use in [("mean_longitude_lam_p", lp_sm), ("orbital_azimuth_phi_p", phi_sm)]:
            psi_m = 11.0 * lp_use - 2.0 * lb_sm - 9.0 * wp_sm
            psi_tr = psi_m[m_trim]
            e_tr = e_sm[m_trim]
            net_cyc = float((psi_tr[-1] - psi_tr[0]) / (2.0 * math.pi))
            span_cyc = float((np.max(psi_tr) - np.min(psi_tr)) / (2.0 * math.pi))
            # Count direction reversals on 1-yr stride to measure macroscopic reversals
            stride_1yr = int(round(1.0 / dt_dense))
            d1 = np.diff(psi_tr[::stride_1yr])
            reversals_1yr = int(np.sum(np.sign(d1[:-1]) * np.sign(d1[1:]) < 0))
            # Min 50-yr window span
            w50 = int(round(50.0 / dt_dense))
            min_50_cyc = min(
                float((np.max(psi_tr[i : i + w50]) - np.min(psi_tr[i : i + w50])) / (2.0 * math.pi))
                for i in range(0, len(psi_tr) - w50, int(round(1.0 / dt_dense)))
            )
            mean_rows.append({
                "sigma_yr": sig,
                "longitude_proxy": lon_mode,
                "window_yr": "2802-3098",
                "mean_psi_net_cycles": net_cyc,
                "mean_psi_span_cycles": span_cyc,
                "min_50yr_span_cycles": min_50_cyc,
                "min_e_sm_in_window": float(np.min(e_tr)),
                "reversals_1yr_step": reversals_1yr,
            })
            if sig == 0.2 and lon_mode == "mean_longitude_lam_p":
                np.savez_compressed(
                    os.path.join(S3_TS, "taskD_d1_4p3_mean_psi_sig0p2.npz"),
                    t_yr=t_tr[::10], psi_mean_cycles=(psi_tr[::10] - psi_tr[0]) / (2.0 * math.pi),
                    e_sm=e_tr[::10], e_raw=ep_arr[m_trim][::10],
                )

    df_mean = pd.DataFrame(mean_rows)
    df_mean.to_csv(os.path.join(S3_DATA, "taskD_d1_mean_angles.csv"), index=False)

    # Compare against Codex zoom.csv on exact matched window [2802, 3098] yr
    df_cz = pd.read_csv(os.path.join(XREV_DIR, "zoom.csv"))
    codex_zoom_info = {"columns": list(df_cz.columns), "n_rows": int(len(df_cz))}
    tcol = [c for c in df_cz.columns if c.lower().startswith("t")][0]
    m_cz = (df_cz[tcol] >= 2802.0 - 1e-6) & (df_cz[tcol] <= 3098.0 + 1e-6)
    codex_zoom_info["t_min"] = float(df_cz[tcol].min())
    codex_zoom_info["t_max"] = float(df_cz[tcol].max())
    codex_zoom_info["n_in_2802_3098"] = int(m_cz.sum())
    # If Codex zoom.csv has smoothed/psi columns, record their net change on [2802, 3098]
    for c in df_cz.columns:
        if "psi" in c.lower():
            sub_v = df_cz.loc[m_cz, c].dropna().to_numpy(dtype=float)
            if len(sub_v) >= 2:
                codex_zoom_info[f"codex_{c}_net"] = float(sub_v[-1] - sub_v[0])

    summary_d1 = {
        "max_de_vs_stage2_0p04": max_de_vs_s2,
        "e_min_raw": e_min,
        "t_at_e_min_yr": t_emin,
        "n_pts_e_lt_0p002": n_e_lt_002,
        "n_pts_e_lt_0p005": n_e_lt_005,
        "codex_zoom_matched": codex_zoom_info,
        "wall_sec": time.perf_counter() - t0,
    }
    with open(os.path.join(S3_DATA, "taskD_d1_summary.json"), "w") as f:
        json.dump(summary_d1, f, indent=2)

    print("  Raw osculating unwrap(psi) subsampling:")
    print(df_raw.to_string(index=False))
    print(f"  Low-e conditioning: e_min={e_min:.6f} at t={t_emin:.3f} yr; n(e<0.002)={n_e_lt_002}, n(e<0.005)={n_e_lt_005}")
    print("  Gaussian mean-angle psi on [2802, 3098] yr:")
    print(df_mean.to_string(index=False))
    print("  Codex zoom.csv info:", codex_zoom_info, flush=True)


def _d2_late_worker(job: Tuple) -> Dict[str, object]:
    """Integrate 4.0 AU phase on fixed n_segments schedule, sampling non-intrusively at dt=0.01 yr over [19000, t_end]."""
    t0 = time.perf_counter()
    cal, irow, n_seg = job
    pidx = int(irow["phase_idx"])
    a_b0 = float(cal["a_b0_4b_cal"])
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    whfast_dt = 1.25e-4

    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(float(irow["lambda_b0_deg"])))
    sim.move_to_com()
    sim.add(
        m=0.0, x=float(irow["p_rel_x"]), y=float(irow["p_rel_y"]), z=0.0,
        vx=float(irow["p_rel_vx"]), vy=float(irow["p_rel_vy"]), vz=0.0,
    )
    sim.add(
        m=0.03, primary=sim.com(), a=4.0, e=0.0, inc=0.0, Omega=0.0, omega=0.0,
        M=math.radians(float(irow["lambda_out0_deg"])),
    )
    sim.move_to_com()
    _rebind_whfast(sim, whfast_dt)

    t_start_dense = 19000.0
    dt_dense = 0.01
    n_dense = int(math.floor((t_end - t_start_dense) / dt_dense))
    t_grid = t_start_dense + np.arange(n_dense + 1) * dt_dense
    ab_arr = np.empty(n_dense + 1)
    ep_arr = np.empty(n_dense + 1)
    wp_arr = np.empty(n_dense + 1)
    lp_arr = np.empty(n_dense + 1)
    lb_arr = np.empty(n_dense + 1)
    lo_arr = np.empty(n_dense + 1)
    ph_arr = np.empty(n_dense + 1)

    seg_edges = np.linspace(0.0, t_end, n_seg + 1)
    t_now = 0.0
    obs_idx = 0

    for s in range(n_seg):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev

        if t_aim >= t_start_dense - 1e-9 and obs_idx <= n_dense:
            # Non-intrusive copy for dense sampling across this segment
            sim_sub = sim.copy()
            _apply_binary_homothety(sim_sub, math.exp(0.5 * dt_sub / tau_ab))
            _rebind_whfast(sim_sub, whfast_dt)
            while obs_idx <= n_dense and t_grid[obs_idx] <= t_aim + 1e-9:
                t_g = float(t_grid[obs_idx])
                if t_g > sim_sub.t + 1e-11:
                    sim_sub.integrate(t_g, exact_finish_time=0)
                vals = extract_4body_angles(sim_sub)
                ab_arr[obs_idx], ep_arr[obs_idx], wp_arr[obs_idx], lp_arr[obs_idx], lb_arr[obs_idx], lo_arr[obs_idx], ph_arr[obs_idx] = vals[1:]
                obs_idx += 1

        _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
        _rebind_whfast(sim, whfast_dt)
        sim.integrate(t_aim, exact_finish_time=0)
        t_now = sim.t
        dt_rem = (t_now - t_prev) - 0.5 * dt_sub
        _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
        _rebind_whfast(sim, whfast_dt)

    # Unwrap at dt=0.01 yr (T_b=0.0302 yr -> 3.02 pts/orbit -> check! Wait: lb advances 2*pi/0.0302*0.01 = 2.08 rad < pi! Safe!)
    # Double check max step of lb_unw and lp_unw
    lb_unw = np.unwrap(lb_arr)
    lp_unw = np.unwrap(lp_arr)
    phi_unw = np.unwrap(ph_arr)
    lo_unw = np.unwrap(lo_arr)
    ex_arr = ep_arr * np.cos(wp_arr)
    ey_arr = ep_arr * np.sin(wp_arr)

    events = []
    bins_100 = []
    for sig in (0.12, 0.25, 0.50):
        sig_pts = sig / dt_dense
        ex_sm = gaussian_filter1d(ex_arr, sigma=sig_pts, mode="nearest")
        ey_sm = gaussian_filter1d(ey_arr, sigma=sig_pts, mode="nearest")
        wp_sm = np.unwrap(np.arctan2(ey_sm, ex_sm))
        lb_sm = smooth_detrended_angle(t_grid, lb_unw, sig)
        lo_sm = smooth_detrended_angle(t_grid, lo_unw, sig)

        for lon_mode, lp_raw in [("mean_longitude_lam_p", lp_unw), ("orbital_azimuth_phi_p", phi_unw)]:
            lp_sm = smooth_detrended_angle(t_grid, lp_raw, sig)
            psi_m = 11.0 * lp_sm - 2.0 * lb_sm - 9.0 * wp_sm
            th_m = 2.0 * (wp_sm - lo_sm)

            # Save decimated (0.5 yr) timeseries for sigma=0.25, lam_p
            if abs(sig - 0.25) < 1e-6 and lon_mode == "mean_longitude_lam_p":
                st = 50
                np.savez_compressed(
                    os.path.join(S3_TS, f"taskD_d2_p{pidx}_seg{n_seg}.npz"),
                    t_yr=t_grid[::st], a_b=ab_arr[::st], e_sm=np.hypot(ex_sm[::st], ey_sm[::st]),
                    psi_deg=np.degrees(psi_m[::st]), theta_deg=np.degrees(th_m[::st]),
                )

            # Pre-specified Neon independent events:
            # 1) t_psi_turn: first t >= 19500 where rolling W-yr net dpsi < 0 sustained for >= 100 yr
            for W_yr in (50.0, 100.0):
                w_pts = int(round(W_yr / dt_dense))
                s_pts = int(round(10.0 / dt_dense))
                t_starts = t_grid[:-w_pts:s_pts]
                dpsi = psi_m[w_pts::s_pts] - psi_m[:-w_pts:s_pts]
                # Find first index >= 19500 where dpsi < 0 for 10 consecutive 10-yr steps (100 yr sustained)
                t_psi_turn = float("nan")
                for idx in range(len(t_starts) - 10):
                    if t_starts[idx] >= 19500.0 and np.all(dpsi[idx : idx + 10] < 0.0):
                        t_psi_turn = float(t_starts[idx])
                        break

                # 2) t_theta_unlock: first t >= 19500 where theta_m departs > 180 deg (and > 360 deg) from [19000, 20000] center
                m_base = (t_grid >= 19000.0) & (t_grid <= 20000.0)
                th_ctr = float(np.median(th_m[m_base]))
                dth_abs = np.abs(np.degrees(th_m - th_ctr))
                i180 = np.where((t_grid >= 19500.0) & (dth_abs > 180.0))[0]
                i360 = np.where((t_grid >= 19500.0) & (dth_abs > 360.0))[0]
                t_th_180 = float(t_grid[i180[0]]) if len(i180) > 0 else float("nan")
                t_th_360 = float(t_grid[i360[0]]) if len(i360) > 0 else float("nan")

                # 3) Codex-style 100-yr non-overlapping bin definitions (for direct comparison with windows.csv)
                t_psi_bin100 = float("nan")
                t_th_bin100 = float("nan")
                if W_yr == 100.0:
                    for b0 in range(19100, 23200, 100):
                        i0 = int(round((b0 - t_start_dense) / dt_dense))
                        i1 = int(round((b0 + 100 - t_start_dense) / dt_dense))
                        if i1 >= len(t_grid):
                            break
                        dp_deg = float(np.degrees(psi_m[i1] - psi_m[i0]))
                        dt_deg = float(np.degrees(th_m[i1] - th_m[i0]))
                        if not math.isfinite(t_psi_bin100) and dp_deg < 0.0:
                            t_psi_bin100 = float(b0)
                        if not math.isfinite(t_th_bin100) and dt_deg < -180.0:
                            t_th_bin100 = float(b0)
                        if abs(sig - 0.25) < 1e-6 and lon_mode == "orbital_azimuth_phi_p":
                            bins_100.append({
                                "phase_idx": pidx, "n_segments": n_seg, "t_bin_start": b0,
                                "dpsi_deg": dp_deg, "dtheta_deg": dt_deg,
                            })

                events.append({
                    "phase_idx": pidx,
                    "n_segments": n_seg,
                    "sigma_yr": sig,
                    "longitude_proxy": lon_mode,
                    "window_W_yr": W_yr,
                    "t_psi_turn_yr": t_psi_turn,
                    "t_theta_unlock_180_yr": t_th_180,
                    "t_theta_unlock_360_yr": t_th_360,
                    "lag_180_minus_psi_yr": t_th_180 - t_psi_turn if (math.isfinite(t_th_180) and math.isfinite(t_psi_turn)) else float("nan"),
                    "codex_bin100_psi_neg_start": t_psi_bin100,
                    "codex_bin100_th_drop180_start": t_th_bin100,
                    "codex_bin100_lag_yr": t_th_bin100 - t_psi_bin100 if (math.isfinite(t_th_bin100) and math.isfinite(t_psi_bin100)) else float("nan"),
                })

    return {"phase_idx": pidx, "n_segments": n_seg, "events": events, "bins_100": bins_100, "wall_sec": time.perf_counter() - t0}


def run_d2_4p0_timing() -> None:
    t0 = time.perf_counter()
    print("\n=== [Task D.2] 4.0 AU p=0, 7, 15 (1500 kicks) + p=15 (2000 kicks) late inner/outer angle timing ===", flush=True)
    with open(os.path.join(S2_DATA, "v1_calibration.json")) as f:
        cal = json.load(f)
    df_init = pd.read_csv(os.path.join(S2_DATA, "v1_16phase_initial_states.csv"))

    jobs = [
        (cal, df_init[df_init["phase_idx"] == 0].iloc[0].to_dict(), 1500),
        (cal, df_init[df_init["phase_idx"] == 7].iloc[0].to_dict(), 1500),
        (cal, df_init[df_init["phase_idx"] == 15].iloc[0].to_dict(), 1500),
        (cal, df_init[df_init["phase_idx"] == 15].iloc[0].to_dict(), 2000),
    ]
    all_ev = []
    all_bins = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_d2_late_worker, j) for j in jobs]):
            res = fut.result()
            all_ev.extend(res["events"])
            all_bins.extend(res["bins_100"])
            print(f"  Done D2 p={res['phase_idx']:2d} seg={res['n_segments']} ({res['wall_sec']:.1f}s)", flush=True)

    df_ev = pd.DataFrame(all_ev).sort_values(["phase_idx", "n_segments", "longitude_proxy", "sigma_yr", "window_W_yr"]).reset_index(drop=True)
    df_ev.to_csv(os.path.join(S3_DATA, "taskD_d2_timing_events.csv"), index=False)
    df_bins = pd.DataFrame(all_bins).sort_values(["phase_idx", "n_segments", "t_bin_start"]).reset_index(drop=True)
    df_bins.to_csv(os.path.join(S3_DATA, "taskD_d2_bins100.csv"), index=False)

    print("\n  Independent & Codex-bin timing summary (W=100 yr, sigma=0.25 yr):")
    sub = df_ev[(df_ev["window_W_yr"] == 100.0) & np.isclose(df_ev["sigma_yr"], 0.25)]
    print(
        sub[
            ["phase_idx", "n_segments", "longitude_proxy", "t_psi_turn_yr", "t_theta_unlock_180_yr", "lag_180_minus_psi_yr", "codex_bin100_psi_neg_start", "codex_bin100_th_drop180_start", "codex_bin100_lag_yr"]
        ].to_string(index=False),
        flush=True,
    )
    with open(os.path.join(S3_DATA, "taskD_d2_meta.json"), "w") as f:
        json.dump({"wall_sec": time.perf_counter() - t0}, f, indent=2)


def _solve_exact_cj_state(job: Tuple) -> Dict[str, object]:
    """
    Match exact CR3BP Jacobi constant C_J == C_J_ref algebraically (to machine precision ~1e-14!)
    while solving 2D Newton in (x0, vx0) to match 50-orbit (ex_free=e_target, ey_free=0) at lambda_b0.
    Then integrate 288 yr with IAS15 (eps=1e-9) to test if static 4-phase precession splitting
    persists when C_J is held EXACTLY constant!
    """
    rad_label, a_b, e_target, lam_b0, cj_ref, x_seed, vx_seed = job
    m1 = m2 = 0.5
    n_b = math.sqrt(G_ASTRO * 1.0 / (a_b**3))
    x1 = -0.5 * a_b * math.cos(math.radians(lam_b0))
    y1 = -0.5 * a_b * math.sin(math.radians(lam_b0))
    x2 = +0.5 * a_b * math.cos(math.radians(lam_b0))
    y2 = +0.5 * a_b * math.sin(math.radians(lam_b0))

    def vy_from_cj(x: float, vx: float) -> float:
        r1 = math.hypot(x - x1, -y1)
        r2 = math.hypot(x - x2, -y2)
        phi2 = 2.0 * G_ASTRO * (m1 / r1 + m2 / r2)
        disc = (n_b * x) ** 2 + phi2 - vx * vx - cj_ref
        if disc <= 0.0:
            return float("nan")
        return n_b * x + math.sqrt(disc)

    u = np.array([x_seed, vx_seed], dtype=float)
    eps_u = np.array([1e-4 * A_P_I2, 1e-4 * 13.0])

    def eval_2d(uv: np.ndarray) -> Tuple[np.ndarray, float, bool]:
        vy = vy_from_cj(float(uv[0]), float(uv[1]))
        if not math.isfinite(vy):
            return np.array([1.0, 1.0]), float("nan"), True
        st = _measure_short_period_mean_state(
            a_b=a_b, r0=np.array([uv[0], 0.0, 0.0]), v0=np.array([uv[1], vy, 0.0]),
            lambda_b0_deg=lam_b0, n_bin_orbits=50, whfast_dt=1.25e-4,
        )
        return np.array([st["ex_free"] - e_target, st["ey_free"]]), vy, False

    res, vy, bad = eval_2d(u)
    conv = False
    for _ in range(8):
        if (not bad) and math.hypot(res[0], res[1]) < 5e-5:
            conv = True
            break
        J = np.zeros((2, 2))
        ok_j = True
        for j in range(2):
            du = np.zeros(2)
            du[j] = eps_u[j]
            rp, _, bp = eval_2d(u + du)
            if bp:
                ok_j = False
                break
            J[:, j] = (rp - res) / eps_u[j]
        if not ok_j:
            break
        try:
            step = -np.linalg.solve(J, res)
        except np.linalg.LinAlgError:
            break
        alpha = 1.0
        cur_n = math.hypot(res[0], res[1])
        imp = False
        for _ls in range(6):
            cand = u + alpha * step
            cr, cvy, cb = eval_2d(cand)
            if (not cb) and math.hypot(cr[0], cr[1]) < cur_n:
                u, res, vy, bad = cand, cr, cvy, cb
                imp = True
                break
            alpha *= 0.5
        if not imp:
            break

    if (not bad) and math.hypot(res[0], res[1]) < 5e-5:
        conv = True

    tr = integrate_cr3bp_fixed_ab(
        a_b=a_b, x0=float(u[0]), y0=0.0, vx0=float(u[1]), vy0=float(vy),
        lambda_b0_deg=lam_b0, t_span=288.0, dt_samp=0.04, integrator="ias15", ias15_eps=1e-9,
    )
    obs = analyze_window_observables(tr, a_b, 288.0, W_BIN_I2_QUAD) if not tr["disrupted"] else {"valid": False}
    return {
        "radius_label": rad_label,
        "a_b": a_b,
        "e_target": e_target,
        "lambda_b0_deg": lam_b0,
        "C_J_target": cj_ref,
        "C_J_actual": float(obs.get("C_J_0", float("nan"))),
        "abs_dC_J": abs(float(obs.get("C_J_0", float("nan"))) - cj_ref),
        "converged_2d": bool(conv),
        "res_e_short50": float(math.hypot(res[0], res[1])) if not bad else float("nan"),
        "a_g_288yr": float(obs.get("a_g", float("nan"))),
        "e_free_288yr": float(obs.get("e_free_derot", float("nan"))),
        "w_fft_hann": float(obs.get("w_fft_hann", float("nan"))),
        "psi_span_deg": float(obs.get("psi_span_deg", float("nan"))),
        "disrupted": bool(tr["disrupted"]),
    }


def run_d3_matched_cj_control() -> None:
    t0 = time.perf_counter()
    print("\n=== [Task D.3] Matched-Jacobi-Constant (exact C_J) static 4-phase control at 4.3 AU ===", flush=True)
    df3b = pd.read_csv(os.path.join(S2_DATA, "i2_part3_psi_phase_sweep.csv"))
    jobs = []
    for (ev, rlab), g in df3b.groupby(["e_target", "radius_label"]):
        g0 = g[np.isclose(g["lambda_b0_deg"], 0.0)].iloc[0]
        cj_ref = float(g0["C_J_0"])
        a_b = float(g0["a_b"])
        for _, row in g.iterrows():
            jobs.append((str(rlab), a_b, float(ev), float(row["lambda_b0_deg"]), cj_ref, float(row["x0"]), float(row["vx0"])))

    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_solve_exact_cj_state, j) for j in jobs]):
            rows.append(fut.result())
    df_cj = pd.DataFrame(rows).sort_values(["e_target", "a_b", "lambda_b0_deg"]).reset_index(drop=True)
    df_cj.to_csv(os.path.join(S3_DATA, "taskD_d3_matched_cj_4phase.csv"), index=False)

    print("  Matched-C_J static 4-phase spread summary:")
    for (ev, rlab), g in df_cj.groupby(["e_target", "radius_label"]):
        ok = g[~g["disrupted"] & np.isfinite(g["w_fft_hann"])]
        print(
            f"    e={ev:.3f} {rlab:16s}: max|ΔC_J|={ok['abs_dC_J'].max():.2e}, "
            f"conv={int(ok['converged_2d'].sum())}/4, "
            f"Δa_g={ok['a_g_288yr'].max()-ok['a_g_288yr'].min():.5f}, "
            f"Δe_free={ok['e_free_288yr'].max()-ok['e_free_288yr'].min():.5f}, "
            f"Δw_fft={ok['w_fft_hann'].max()-ok['w_fft_hann'].min():.5f} rad/yr",
            flush=True,
        )
    with open(os.path.join(S3_DATA, "taskD_d3_meta.json"), "w") as f:
        json.dump({"wall_sec": time.perf_counter() - t0}, f, indent=2)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["d1", "d2", "d3", "all"], default="all")
    args = parser.parse_args()
    if args.part in ("d1", "all"):
        run_d1_4p3_aliasing()
    if args.part in ("d2", "all"):
        run_d2_4p0_timing()
    if args.part in ("d3", "all"):
        run_d3_matched_cj_control()


if __name__ == "__main__":
    main()
