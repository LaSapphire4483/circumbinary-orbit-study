"""
Round 05 Stage 3 (Neon Independent) — Task B: Separating Contraction Segmentation
from Output Sampling at V1 (4.0 AU), plus IAS15 / dt/2 and Shadow-Orbit Chaos Controls.

Modes:
  --part b1     : Offline 4x subsampling of existing Stage 2 cadence_4x files (501 pts) + loop audit.
  --part b2     : Non-intrusive 2x2 factorial ({1500, 2000} kicks x {501, 2001} outputs) on p=7, 0, 15,
                  verifying bit-for-bit state invariance against zero-intermediate-observation reference.
  --part b3     : p=7 IAS15 & WHFast dt/2 on both 1500 and 2000 schedules, plus fixed-1500 shadow-orbit
                  chaos tests (dx0 = +-1e-10 AU) on p=7, 0, 15.
  --part all    : Run b1 -> b2 -> b3 sequentially.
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

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S3_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S3_DATA = os.path.join(S3_DIR, "data")
S3_TS = os.path.join(S3_DATA, "timeseries")
REPO_ROOT = os.path.abspath(os.path.join(S3_DIR, "..", "..", ".."))
S2_SRC = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "src")
S2_DATA = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data")
S2_TS = os.path.join(S2_DATA, "timeseries")
os.makedirs(S3_TS, exist_ok=True)

if S2_SRC not in sys.path:
    sys.path.insert(0, S2_SRC)

from common_r5s2 import (  # noqa: E402
    G_ASTRO,
    _apply_binary_homothety,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    classify_evection_r4,
    compute_unpadded_sm_efinal,
    compute_unwrapped_theta_deg,
    evection_reference_scales,
)


def _extract_obs(sim: rebound.Simulation) -> Tuple[float, float, float, float, float, float, float, float, float]:
    """Read instantaneous orbital observables from sim without modifying sim."""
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
    ep = float(orb_p["e"])
    ap = float(orb_p["a"])
    wp = float(orb_p["varpi"])
    lo = float(orb_o["lam"])
    th1 = wp - lo
    return (
        float(sim.t),
        ep * math.cos(th1),
        ep * math.sin(th1),
        ep,
        ap,
        float(orb_b["a"]),
        float(pp.x),
        float(pp.y),
        float(pp.vx),
    )


def integrate_fixed_schedule_nonintrusive(
    cal: Dict[str, float],
    irow: Dict[str, float],
    n_segments: int,
    n_out_dense: int = 2000,
    integrator: str = "whfast",
    whfast_dt: float = 1.25e-4,
    ias15_eps: float = 1e-9,
    dx_pert_au: float = 0.0,
    record_intermediate: bool = True,
) -> Dict[str, object]:
    """
    Integrate V1 4-body system with EXACTLY n_segments uniform binary-contraction segments.
    Observations at intermediate times not coinciding with a segment boundary are read
    strictly from sim.copy(), guaranteeing ZERO alteration of the main simulation state,
    step sequence, or contraction times!
    """
    t0_wall = time.perf_counter()
    a_b0 = float(cal["a_b0_4b_cal"])
    a_p0 = float(cal["a_p_res"])
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])

    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(float(irow["lambda_b0_deg"])))
    sim.move_to_com()
    sim.add(
        m=0.0,
        x=float(irow["p_rel_x"]) + dx_pert_au,
        y=float(irow["p_rel_y"]),
        z=0.0,
        vx=float(irow["p_rel_vx"]),
        vy=float(irow["p_rel_vy"]),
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
        raise ValueError(integrator)

    t_obs_grid = np.linspace(0.0, t_end, n_out_dense + 1)
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    t_rec = np.full(n_out_dense + 1, np.nan)
    X_rec = np.full(n_out_dense + 1, np.nan)
    Y_rec = np.full(n_out_dense + 1, np.nan)
    e_rec = np.full(n_out_dense + 1, np.nan)
    ap_rec = np.full(n_out_dense + 1, np.nan)
    ab_rec = np.full(n_out_dense + 1, np.nan)
    px_rec = np.full(n_out_dense + 1, np.nan)
    py_rec = np.full(n_out_dense + 1, np.nan)

    def store(k: int, vals: Tuple) -> None:
        t_rec[k], X_rec[k], Y_rec[k], e_rec[k], ap_rec[k], ab_rec[k], px_rec[k], py_rec[k] = vals[:8]

    store(0, _extract_obs(sim))
    obs_ptr = 1
    n_kicks_applied = 0
    disrupted = False
    t_now = 0.0

    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev

        # Collect any intermediate observation times strictly inside (t_prev, t_aim - 1e-9)
        inter_indices = []
        while obs_ptr <= n_out_dense and t_obs_grid[obs_ptr] < t_aim - 1e-7:
            inter_indices.append(obs_ptr)
            obs_ptr += 1

        if record_intermediate and inter_indices:
            for oi in inter_indices:
                t_o = float(t_obs_grid[oi])
                dt_o = t_o - t_prev
                sim_c = sim.copy()
                _apply_binary_homothety(sim_c, math.exp(0.5 * dt_o / tau_ab))
                if integrator == "whfast":
                    _rebind_whfast(sim_c, whfast_dt)
                sim_c.integrate(t_o, exact_finish_time=0 if integrator == "whfast" else 1)
                dt_rem_c = (sim_c.t - t_prev) - 0.5 * dt_o
                _apply_binary_homothety(sim_c, math.exp(dt_rem_c / tau_ab))
                store(oi, _extract_obs(sim_c))

        # Advance MAIN simulation strictly along the fixed contraction segment (UNMODIFIED by observations!)
        _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
        if integrator == "whfast":
            _rebind_whfast(sim, whfast_dt)
        try:
            sim.integrate(t_aim, exact_finish_time=0 if integrator == "whfast" else 1)
        except Exception:
            disrupted = True
            break
        t_now = sim.t
        dt_rem = (t_now - t_prev) - 0.5 * dt_sub
        _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
        if integrator == "whfast":
            _rebind_whfast(sim, whfast_dt)
        n_kicks_applied += 1

        # Record boundary observation if t_obs_grid[obs_ptr] coincides with t_aim
        if obs_ptr <= n_out_dense and abs(t_obs_grid[obs_ptr] - t_aim) <= 1e-6:
            vals = _extract_obs(sim)
            store(obs_ptr, vals)
            if (not math.isfinite(vals[3])) or vals[3] >= 0.90 or vals[4] <= 0.0 or vals[4] > 5.0 * a_p0 or vals[4] * (1.0 - vals[3]) < 1.2 * vals[5]:
                disrupted = True
                obs_ptr += 1
                break
            obs_ptr += 1

    valid = np.isfinite(t_rec)
    return {
        "t_yr": t_rec[valid],
        "X": X_rec[valid],
        "Y": Y_rec[valid],
        "e": e_rec[valid],
        "a_p": ap_rec[valid],
        "a_b": ab_rec[valid],
        "px": px_rec[valid],
        "py": py_rec[valid],
        "n_segments_req": n_segments,
        "n_kicks_applied": n_kicks_applied,
        "disrupted": disrupted,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def evaluate_series_metrics(
    t: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
    e: np.ndarray,
    a_b: np.ndarray,
    cal: Dict[str, float],
    n_pts_tag: int,
) -> Dict[str, object]:
    """Evaluate raw, Stage 2 original smoothed (w=5/15), and matched physical-window (~186 yr) metrics."""
    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)
    ab_eff = 0.10 * ((a_b / float(cal["ab_res_4b_mean"])) ** (float(cal["dlnw_dlnab_4b"]) / 2.0))
    sm_orig = 5 if n_pts_tag == 501 else 15
    # Matched physical trailing window (~186 yr): 5 pts at dt=46.49 yr -> 185.96 yr; 17 pts at dt=11.62 yr -> 185.96 yr
    sm_phys = 5 if n_pts_tag == 501 else 17

    cl_raw = classify_evection_r4(t, X, Y, ab_eff, sc, float(cal["t_in"]), float(cal["t_res"]), smooth_window_pts=1)
    cl_sm = classify_evection_r4(t, X, Y, ab_eff, sc, float(cal["t_in"]), float(cal["t_res"]), smooth_window_pts=sm_orig)
    e_vec_orig = compute_unpadded_sm_efinal(X, Y, sm_orig)
    e_vec_phys = compute_unpadded_sm_efinal(X, Y, sm_phys)
    e_sca_phys = float(np.mean(e[-sm_phys:]))
    th_unw = compute_unwrapped_theta_deg(X, Y)

    # Estimate unlock time (first t > 6000 where |theta_unw - med(6k..12k)| > 180 deg)
    m_mid = (t >= 6000.0) & (t <= 12000.0)
    th0 = float(np.median(th_unw[m_mid]))
    post = np.where((t > 6000.0) & (np.abs(th_unw - th0) > 180.0))[0]
    t_unlock = float(t[post[0]]) if len(post) > 0 else float("nan")

    return {
        "n_pts": int(len(t)),
        "outcome_raw": cl_raw["outcome"],
        "outcome_sm": cl_sm["outcome"],
        "A_theta_late_deg": float(cl_raw["A_theta_late_deg"]),
        "dtheta_unw_late_deg": float(cl_raw["dtheta_unw_late_deg"]),
        "e_final_raw": float(cl_raw["e_final"]),
        "e_final_vec_orig_sm": float(e_vec_orig),
        "e_final_vec_phys186": float(e_vec_phys),
        "e_final_scalar_phys186": float(e_sca_phys),
        "t_unlock_est_yr": t_unlock,
    }


def run_b1(cal: Dict[str, float]) -> None:
    print("=== [Task B.1] Offline 4x subsampling of Stage 2 cadence_4x & loop audit ===", flush=True)
    # Audit Stage 2 loop segment counts analytically
    t_end = float(cal["t_end"])
    kick_dt_yr = max(10.0, t_end / 1200.0)
    segs_500 = 500 * max(1, int(math.ceil((t_end / 500.0) / kick_dt_yr)))
    segs_2000 = 2000 * max(1, int(math.ceil((t_end / 2000.0) / kick_dt_yr)))
    print(f"  Stage 2 loop audit: kick_dt_yr={kick_dt_yr:.4f}, n_out=500 -> {segs_500} segments; n_out=2000 -> {segs_2000} segments", flush=True)

    rows = []
    for pidx in (7, 0, 15):
        z = np.load(os.path.join(S2_TS, f"v1_conv_p{pidx}_cadence_4x.npz"))
        m2001 = evaluate_series_metrics(z["t_yr"], z["X"], z["Y"], z["e"], z["a_b"], cal, 2001)
        m501 = evaluate_series_metrics(z["t_yr"][::4], z["X"][::4], z["Y"][::4], z["e"][::4], z["a_b"][::4], cal, 501)
        rows.append({"phase_idx": pidx, "view": "stage2_cadence4x_2001", **m2001})
        rows.append({"phase_idx": pidx, "view": "offline_subsampled_501", **m501})
    df_b1 = pd.DataFrame(rows)
    df_b1.to_csv(os.path.join(S3_DATA, "taskB_b1_offline_subsample.csv"), index=False)
    print(df_b1[["phase_idx", "view", "outcome_raw", "outcome_sm", "dtheta_unw_late_deg", "e_final_raw", "e_final_scalar_phys186"]].to_string(index=False), flush=True)


def _b2_worker(job: Tuple) -> Tuple[int, int, Dict[str, object]]:
    cal, irow, n_seg = job
    sol = integrate_fixed_schedule_nonintrusive(
        cal=cal, irow=irow, n_segments=n_seg, n_out_dense=2000,
        integrator="whfast", whfast_dt=1.25e-4, record_intermediate=True,
    )
    return int(irow["phase_idx"]), n_seg, sol


def run_b2(cal: Dict[str, float], df_init: pd.DataFrame) -> None:
    t0 = time.perf_counter()
    print("\n=== [Task B.2] Non-intrusive 2x2 factorial ({1500, 2000} kicks x {501, 2001} outputs) ===", flush=True)
    # First run zero-intermediate-observation reference on p=7 (1500 kicks) to verify bit-for-bit state identity!
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    ref_p7_501 = integrate_fixed_schedule_nonintrusive(
        cal=cal, irow=irow7, n_segments=1500, n_out_dense=500,
        integrator="whfast", whfast_dt=1.25e-4, record_intermediate=False,
    )

    jobs = []
    for pidx in (7, 0, 15):
        irow = df_init[df_init["phase_idx"] == pidx].iloc[0].to_dict()
        for n_seg in (1500, 2000):
            jobs.append((cal, irow, n_seg))

    sols: Dict[Tuple[int, int], Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_b2_worker, j) for j in jobs]):
            pidx, n_seg, sol = fut.result()
            sols[(pidx, n_seg)] = sol
            print(f"  Finished p={pidx:2d} n_seg={n_seg} (kicks={sol['n_kicks_applied']}, {sol['wall_sec']:.1f}s)", flush=True)

    # Verify bit-for-bit state invariance on p=7 (1500 kicks, 501 shared points)
    s7_1500 = sols[(7, 1500)]
    max_px_diff = float(np.max(np.abs(s7_1500["px"][::4] - ref_p7_501["px"])))
    max_py_diff = float(np.max(np.abs(s7_1500["py"][::4] - ref_p7_501["py"])))
    max_e_diff = float(np.max(np.abs(s7_1500["e"][::4] - ref_p7_501["e"])))
    z_s2_p7 = np.load(os.path.join(S2_TS, "v1_M4_p7.npz"))
    max_e_vs_s2 = float(np.max(np.abs(s7_1500["e"][::4] - z_s2_p7["e"])))
    print(
        f"  Non-intrusive state check on p=7 (1500 kicks): max|Δpx|={max_px_diff:.3e}, "
        f"max|Δpy|={max_py_diff:.3e}, max|Δe|={max_e_diff:.3e}, max|Δe vs Stage2 M4|={max_e_vs_s2:.3e}",
        flush=True,
    )

    rows = []
    for pidx in (7, 0, 15):
        for n_seg in (1500, 2000):
            sol = sols[(pidx, n_seg)]
            if pidx == 7:
                np.savez_compressed(
                    os.path.join(S3_TS, f"taskB_p7_whfast_seg{n_seg}.npz"),
                    t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"], a_b=sol["a_b"], px=sol["px"], py=sol["py"],
                )
            for n_pts, step in [(501, 4), (2001, 1)]:
                m = evaluate_series_metrics(
                    sol["t_yr"][::step], sol["X"][::step], sol["Y"][::step],
                    sol["e"][::step], sol["a_b"][::step], cal, n_pts,
                )
                rows.append({
                    "phase_idx": pidx,
                    "n_segments": n_seg,
                    "n_kicks_applied": int(sol["n_kicks_applied"]),
                    "output_pts": n_pts,
                    **m,
                    "wall_sec": float(sol["wall_sec"]),
                })
    df_b2 = pd.DataFrame(rows).sort_values(["phase_idx", "n_segments", "output_pts"]).reset_index(drop=True)
    df_b2.to_csv(os.path.join(S3_DATA, "taskB_b2_factorial.csv"), index=False)

    # Compute relative differences for pure sampling vs pure segmentation
    meta_b2 = {
        "nonintrusive_p7_1500_max_px_diff": max_px_diff,
        "nonintrusive_p7_1500_max_py_diff": max_py_diff,
        "nonintrusive_p7_1500_max_e_diff": max_e_diff,
        "p7_1500_max_e_diff_vs_stage2_M4": max_e_vs_s2,
        "wall_sec": time.perf_counter() - t0,
    }
    with open(os.path.join(S3_DATA, "taskB_b2_meta.json"), "w") as f:
        json.dump(meta_b2, f, indent=2)

    print(df_b2[["phase_idx", "n_segments", "output_pts", "outcome_raw", "outcome_sm", "e_final_raw", "e_final_vec_orig_sm", "e_final_scalar_phys186", "t_unlock_est_yr"]].to_string(index=False), flush=True)


def _b3_ctrl_worker(job: Tuple) -> Dict[str, object]:
    cal, irow, label, integrator, wdt, n_seg, dx_pert = job
    sol = integrate_fixed_schedule_nonintrusive(
        cal=cal, irow=irow, n_segments=n_seg, n_out_dense=500,
        integrator=integrator, whfast_dt=wdt, ias15_eps=1e-9,
        dx_pert_au=dx_pert, record_intermediate=False,
    )
    m = evaluate_series_metrics(sol["t_yr"], sol["X"], sol["Y"], sol["e"], sol["a_b"], cal, 501)
    pidx = int(irow["phase_idx"])
    np.savez_compressed(
        os.path.join(S3_TS, f"taskB_b3_p{pidx}_{label}.npz"),
        t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"], a_b=sol["a_b"], px=sol["px"], py=sol["py"],
    )
    return {
        "phase_idx": pidx,
        "variant": label,
        "integrator": integrator,
        "whfast_dt": wdt if integrator == "whfast" else float("nan"),
        "n_segments": n_seg,
        "n_kicks_applied": int(sol["n_kicks_applied"]),
        "dx_pert_au": dx_pert,
        **m,
        "wall_sec": float(sol["wall_sec"]),
    }


def run_b3(cal: Dict[str, float], df_init: pd.DataFrame) -> None:
    t0 = time.perf_counter()
    print("\n=== [Task B.3] p=7 IAS15 & WHFast dt/2 (1500 & 2000 kicks) + Shadow-Orbit Chaos Test ===", flush=True)
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    irow0 = df_init[df_init["phase_idx"] == 0].iloc[0].to_dict()
    irow15 = df_init[df_init["phase_idx"] == 15].iloc[0].to_dict()

    # Batch 1: 4 high-accuracy integrator controls on p=7 (run simultaneously on 4 cores!)
    ctrl_jobs = [
        (cal, irow7, "ias15_seg1500", "ias15", 1.25e-4, 1500, 0.0),
        (cal, irow7, "ias15_seg2000", "ias15", 1.25e-4, 2000, 0.0),
        (cal, irow7, "whfast_dt2_seg1500", "whfast", 6.25e-5, 1500, 0.0),
        (cal, irow7, "whfast_dt2_seg2000", "whfast", 6.25e-5, 2000, 0.0),
    ]
    ctrl_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_b3_ctrl_worker, j) for j in ctrl_jobs]):
            r = fut.result()
            ctrl_rows.append(r)
            print(
                f"  [p=7 ctrl] {r['variant']:18s}: raw={r['outcome_raw']:17s} sm={r['outcome_sm']:17s} "
                f"e_fin={r['e_final_raw']:.4f} sca186={r['e_final_scalar_phys186']:.4f} "
                f"t_un={r['t_unlock_est_yr']:.0f} ({r['wall_sec']:.1f}s)",
                flush=True,
            )
    df_ctrl = pd.DataFrame(ctrl_rows).sort_values("variant").reset_index(drop=True)
    df_ctrl.to_csv(os.path.join(S3_DATA, "taskB_b3_p7_controls.csv"), index=False)

    # Batch 2: Independent shadow-orbit Lyapunov divergence test (fixed 1500 kicks, WHFast dt=1.25e-4, dx0 = +-1e-10 AU)
    # Also include unperturbed reference for p=0, 15 (p=7 ref already saved in b2) so we have exact px, py
    shadow_jobs = [
        (cal, irow7, "shadow_ref", "whfast", 1.25e-4, 1500, 0.0),
        (cal, irow7, "shadow_plus1e10", "whfast", 1.25e-4, 1500, +1e-10),
        (cal, irow7, "shadow_minus1e10", "whfast", 1.25e-4, 1500, -1e-10),
        (cal, irow0, "shadow_ref", "whfast", 1.25e-4, 1500, 0.0),
        (cal, irow0, "shadow_plus1e10", "whfast", 1.25e-4, 1500, +1e-10),
        (cal, irow15, "shadow_ref", "whfast", 1.25e-4, 1500, 0.0),
        (cal, irow15, "shadow_plus1e10", "whfast", 1.25e-4, 1500, +1e-10),
    ]
    sh_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_b3_ctrl_worker, j) for j in shadow_jobs]):
            sh_rows.append(fut.result())

    # Compute shadow divergence metrics relative to shadow_ref for each phase
    out_sh = []
    for r in sh_rows:
        pidx = int(r["phase_idx"])
        if r["variant"] == "shadow_ref":
            out_sh.append({**r, "dr_10kyr_au": 0.0, "dr_18kyr_au": 0.0, "dr_21kyr_au": 0.0, "dr_end_au": 0.0, "log10_amp_end": float("nan")})
            continue
        z_ref = np.load(os.path.join(S3_TS, f"taskB_b3_p{pidx}_shadow_ref.npz"))
        z_cl = np.load(os.path.join(S3_TS, f"taskB_b3_p{pidx}_{r['variant']}.npz"))
        dr = np.hypot(z_cl["px"] - z_ref["px"], z_cl["py"] - z_ref["py"])
        t = z_ref["t_yr"]
        i10 = int(np.argmin(np.abs(t - 10000.0)))
        i18 = int(np.argmin(np.abs(t - 18000.0)))
        i21 = int(np.argmin(np.abs(t - 21000.0)))
        dr_end = float(dr[-1])
        out_sh.append({
            **r,
            "dr_10kyr_au": float(dr[i10]),
            "dr_18kyr_au": float(dr[i18]),
            "dr_21kyr_au": float(dr[i21]),
            "dr_end_au": dr_end,
            "log10_amp_end": math.log10(max(dr_end, 1e-16) / 1e-10),
        })
    df_sh = pd.DataFrame(out_sh).sort_values(["phase_idx", "variant"]).reset_index(drop=True)
    df_sh.to_csv(os.path.join(S3_DATA, "taskB_b3_shadow_chaos.csv"), index=False)
    print("\n=== [Task B.3] Independent Shadow-Orbit Chaos Audit (fixed 1500 kicks, dx0 = +-1e-10 AU) ===", flush=True)
    print(df_sh[["phase_idx", "variant", "outcome_raw", "e_final_raw", "t_unlock_est_yr", "dr_10kyr_au", "dr_18kyr_au", "dr_21kyr_au", "dr_end_au", "log10_amp_end"]].to_string(index=False), flush=True)
    with open(os.path.join(S3_DATA, "taskB_b3_meta.json"), "w") as f:
        json.dump({"wall_sec": time.perf_counter() - t0}, f, indent=2)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["b1", "b2", "b3", "all"], default="all")
    args = parser.parse_args()
    with open(os.path.join(S2_DATA, "v1_calibration.json")) as f:
        cal = json.load(f)
    df_init = pd.read_csv(os.path.join(S2_DATA, "v1_16phase_initial_states.csv"))

    if args.part in ("b1", "all"):
        run_b1(cal)
    if args.part in ("b2", "all"):
        run_b2(cal, df_init)
    if args.part in ("b3", "all"):
        run_b3(cal, df_init)


if __name__ == "__main__":
    main()
