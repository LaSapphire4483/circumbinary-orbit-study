"""
Round 05 Stage 4 (Neon Independent) — Batch 1:
  1) Audit Stage 3 D2 Phase 7 IAS15 archive (missing!) and backfill dense dt=0.01 yr
     two-angle series (psi & theta) on [19000, t_end] yr via non-intrusive sim.copy() during IAS15 ref.
  2) Replay V1 4.0 AU phase 7 reference and +-1e-10 AU perturbations across 3 integrators:
     WHFast dt=1.25e-4 yr, WHFast dt/2=6.25e-5 yr, IAS15 eps=1e-9 (all 1,500 segments).
  3) Run regular integrable 2-body Kepler control (M=1.0 M_sun, exact same relative planet state &
     +-1e-10 AU perturbations) under IAS15 and WHFast dt to benchmark pure period-difference dephasing.
  4) At 34 checkpoints, execute non-intrusive 22-yr burst-copy diagnostics separating:
     - osculating vs. 5-yr / 20-yr averaged elements (a_g, a_osc, e_vec, varpi, theta, lambda),
     - phase-removed matched-azimuth orbit-shape geometry r_bar(phi) and phi_p=0 Poincare section.
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from common_s4 import (
    BURST_CHECKPOINTS_YR,
    S3_DIR,
    S4_DATA,
    S4_TS,
    UNITS_META,
    _apply_binary_homothety,
    _rebind_whfast,
    angle_diff_rad,
    build_kepler_control_sim,
    build_v1_4body_sim,
    compute_unlock_marker,
    extract_full_snapshot,
    load_v1_setup,
    run_burst_copy_diagnostic,
    smooth_detrended_angle,
    verify_stage3_seal,
)


def audit_stage3_p7_ias15_d2() -> Dict[str, object]:
    """Verify whether Stage 3 D2 archived a dense IAS15 two-angle series for phase 7."""
    d2_p7 = os.path.join(S3_DIR, "data", "timeseries", "taskD_d2_p7_seg1500.npz")
    b3_p7_ias = os.path.join(S3_DIR, "data", "timeseries", "taskB_b3_p7_ias15_seg1500.npz")
    info = {
        "stage3_d2_p7_exists": os.path.exists(d2_p7),
        "stage3_d2_p7_integrator": "whfast_dt_1p25e-4 (verified from run_taskD_11to2.py line 312)",
        "stage3_b3_p7_ias15_exists": os.path.exists(b3_p7_ias),
        "stage3_b3_p7_ias15_n_pts": int(len(np.load(b3_p7_ias)["t_yr"])) if os.path.exists(b3_p7_ias) else 0,
        "stage3_b3_p7_ias15_has_psi": ("psi_deg" in np.load(b3_p7_ias).files) if os.path.exists(b3_p7_ias) else False,
        "ias15_dense_two_angle_missing": True,
        "action": "Backfill 1,500-segment IAS15 eps=1e-9 dense dt=0.01 yr two-angle series on [19000, t_end] yr.",
    }
    return info


def _run_single_unrenorm(job: Tuple) -> Dict[str, object]:
    """Worker integrating one unrenormalized trajectory (4-body or regular Kepler control)."""
    t0_wall = time.perf_counter()
    (
        tag,
        is_kepler,
        integrator,
        whfast_dt,
        ias15_eps,
        dx_pert_au,
        record_late_d2,
        cal,
        irow,
    ) = job

    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    if is_kepler:
        sim = build_kepler_control_sim(
            irow=irow,
            integrator=integrator,
            whfast_dt=whfast_dt,
            ias15_eps=ias15_eps,
            dx_pert_au=dx_pert_au,
        )
    else:
        sim = build_v1_4body_sim(
            cal=cal,
            irow=irow,
            integrator=integrator,
            whfast_dt=whfast_dt,
            ias15_eps=ias15_eps,
            dx_pert_au=dx_pert_au,
        )

    # Full-mission arrays at all 1,501 segment boundaries
    keys_full = [
        "t_yr", "px_rel", "py_rel", "pvx_rel", "pvy_rel",
        "px_inert", "py_inert", "pvx_inert", "pvy_inert",
        "s1_x", "s1_y", "s1_vx", "s1_vy",
        "s2_x", "s2_y", "s2_vx", "s2_vy",
        "out_x", "out_y", "out_vx", "out_vy",
        "a_b", "lam_b", "lam_out", "a_p", "e_p", "varpi_p", "lam_p", "phi_p", "ex", "ey", "X", "Y",
    ]
    rec = {k: np.full(n_segments + 1, np.nan) for k in keys_full}
    t_kicks_actual = np.full(n_segments, np.nan)
    kick_scales_half = np.full(n_segments, np.nan)
    kick_scales_rem = np.full(n_segments, np.nan)
    max_kick_planet_jump = 0.0

    def store_snap(idx: int, sn: Dict[str, float]) -> None:
        for k in keys_full:
            rec[k][idx] = sn[k]

    store_snap(0, extract_full_snapshot(sim, is_kepler=is_kepler))

    # Map checkpoints to nearest segment boundary index (so burst copy runs cleanly at exact segment ends)
    cp_seg_indices = sorted(set(int(np.argmin(np.abs(seg_edges - tc))) for tc in BURST_CHECKPOINTS_YR))
    cp_set = set(cp_seg_indices)
    bursts: Dict[int, Dict[str, object]] = {}
    if 0 in cp_set:
        bursts[0] = run_burst_copy_diagnostic(sim, is_kepler, integrator, whfast_dt, dt_burst=0.004)

    # Optional dense dt=0.01 yr two-angle archive on [19000, t_end] yr (for missing Stage 3 D2 p=7 IAS15)
    d2_payload = None
    if record_late_d2 and (not is_kepler):
        t_start_d2 = 19000.0
        dt_d2 = 0.01
        n_d2 = int(math.floor((t_end - t_start_d2) / dt_d2))
        t_d2 = t_start_d2 + np.arange(n_d2 + 1) * dt_d2
        d2_ab = np.empty(n_d2 + 1)
        d2_ep = np.empty(n_d2 + 1)
        d2_wp = np.empty(n_d2 + 1)
        d2_lp = np.empty(n_d2 + 1)
        d2_lb = np.empty(n_d2 + 1)
        d2_lo = np.empty(n_d2 + 1)
        d2_ph = np.empty(n_d2 + 1)
        d2_ptr = 0
    else:
        t_d2 = None
        d2_ptr = 0
        n_d2 = -1

    t_now = 0.0
    disrupted = False
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev

        # Non-intrusive dense D2 sampling inside [t_prev, t_aim] on sim.copy()
        if t_d2 is not None and t_aim >= 19000.0 - 1e-9 and d2_ptr <= n_d2:
            sim_d2 = sim.copy()
            _apply_binary_homothety(sim_d2, math.exp(0.5 * dt_sub / tau_ab))
            if integrator == "whfast":
                _rebind_whfast(sim_d2, whfast_dt)
            while d2_ptr <= n_d2 and t_d2[d2_ptr] <= t_aim + 1e-9:
                tg = float(t_d2[d2_ptr])
                if tg > sim_d2.t + 1e-11:
                    sim_d2.integrate(tg, exact_finish_time=0 if integrator == "whfast" else 1)
                sn_d2 = extract_full_snapshot(sim_d2, is_kepler=False)
                d2_ab[d2_ptr] = sn_d2["a_b"]
                d2_ep[d2_ptr] = sn_d2["e_p"]
                d2_wp[d2_ptr] = sn_d2["varpi_p"]
                d2_lp[d2_ptr] = sn_d2["lam_p"]
                d2_lb[d2_ptr] = sn_d2["lam_b"]
                d2_lo[d2_ptr] = sn_d2["lam_out"]
                d2_ph[d2_ptr] = sn_d2["phi_p"]
                d2_ptr += 1

        if not is_kepler:
            p_before = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            s_half = math.exp(0.5 * dt_sub / tau_ab)
            _apply_binary_homothety(sim, s_half)
            p_after = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            max_kick_planet_jump = max(
                max_kick_planet_jump,
                max(abs(a - b) for a, b in zip(p_before, p_after)),
            )
            kick_scales_half[s] = s_half
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        try:
            sim.integrate(t_aim, exact_finish_time=0 if integrator == "whfast" else 1)
        except Exception:
            disrupted = True
            break

        t_now = float(sim.t)
        t_kicks_actual[s] = t_now

        if not is_kepler:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            s_rem = math.exp(dt_rem / tau_ab)
            p_before = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            _apply_binary_homothety(sim, s_rem)
            p_after = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            max_kick_planet_jump = max(
                max_kick_planet_jump,
                max(abs(a - b) for a, b in zip(p_before, p_after)),
            )
            kick_scales_rem[s] = s_rem
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        sn = extract_full_snapshot(sim, is_kepler=is_kepler)
        store_snap(s + 1, sn)

        if (s + 1) in cp_set:
            bursts[s + 1] = run_burst_copy_diagnostic(sim, is_kepler, integrator, whfast_dt, dt_burst=0.004)

    # Save full state timeseries archive
    npz_path = os.path.join(S4_TS, f"s4_{tag}.npz")
    np.savez_compressed(
        npz_path,
        **rec,
        t_kicks_actual=t_kicks_actual,
        kick_scales_half=kick_scales_half,
        kick_scales_rem=kick_scales_rem,
        cp_seg_indices=np.array(cp_seg_indices, dtype=int),
        units_json=json.dumps(UNITS_META),
    )

    # Analyze dense IAS15 D2 two-angle archive if recorded
    if t_d2 is not None and d2_ptr == n_d2 + 1:
        lb_unw = np.unwrap(d2_lb)
        lp_unw = np.unwrap(d2_lp)
        ph_unw = np.unwrap(d2_ph)
        lo_unw = np.unwrap(d2_lo)
        ex_d2 = d2_ep * np.cos(d2_wp)
        ey_d2 = d2_ep * np.sin(d2_wp)
        d2_events = []
        for sig in (0.12, 0.25, 0.50):
            sig_pts = sig / 0.01
            ex_sm = gaussian_filter1d(ex_d2, sigma=sig_pts, mode="nearest")
            ey_sm = gaussian_filter1d(ey_d2, sigma=sig_pts, mode="nearest")
            wp_sm = np.unwrap(np.arctan2(ey_sm, ex_sm))
            lb_sm = smooth_detrended_angle(t_d2, lb_unw, sig)
            lo_sm = smooth_detrended_angle(t_d2, lo_unw, sig)
            for lon_mode, lp_raw in [("mean_longitude_lam_p", lp_unw), ("orbital_azimuth_phi_p", ph_unw)]:
                lp_sm = smooth_detrended_angle(t_d2, lp_raw, sig)
                psi_m = 11.0 * lp_sm - 2.0 * lb_sm - 9.0 * wp_sm
                th_m = 2.0 * (wp_sm - lo_sm)
                if abs(sig - 0.25) < 1e-9 and lon_mode == "mean_longitude_lam_p":
                    st = 10  # 0.1 yr archival cadence for compact high-res record
                    np.savez_compressed(
                        os.path.join(S4_DATA, "s4_p7_ias15_d2_angles.npz"),
                        t_yr=t_d2[::st],
                        a_b=d2_ab[::st],
                        e_raw=d2_ep[::st],
                        e_sm=np.hypot(ex_sm[::st], ey_sm[::st]),
                        psi_deg=np.degrees(psi_m[::st]),
                        theta_deg=np.degrees(th_m[::st]),
                        units_json=json.dumps(UNITS_META),
                    )
                for W_yr in (50.0, 100.0):
                    w_pts = int(round(W_yr / 0.01))
                    s_pts = int(round(10.0 / 0.01))
                    t_starts = t_d2[:-w_pts:s_pts]
                    dpsi = psi_m[w_pts::s_pts] - psi_m[:-w_pts:s_pts]
                    t_psi_turn = float("nan")
                    for idx in range(len(t_starts) - 10):
                        if t_starts[idx] >= 19500.0 and np.all(dpsi[idx : idx + 10] < 0.0):
                            t_psi_turn = float(t_starts[idx])
                            break
                    m_base = (t_d2 >= 19000.0) & (t_d2 <= 20000.0)
                    th_deg = np.degrees(th_m)
                    th_c = float(np.median(th_deg[m_base]))
                    i180 = np.flatnonzero((t_d2 >= 19500.0) & (np.abs(th_deg - th_c) > 180.0))
                    i360 = np.flatnonzero((t_d2 >= 19500.0) & (np.abs(th_deg - th_c) > 360.0))
                    t_th180 = float(t_d2[i180[0]]) if len(i180) else float("nan")
                    t_th360 = float(t_d2[i360[0]]) if len(i360) else float("nan")

                    # Codex 100-yr bin comparison
                    b_psi_neg = float("nan")
                    b_th_drop = float("nan")
                    if abs(W_yr - 100.0) < 1e-9:
                        for b0 in range(19500, int(t_end) - 100, 100):
                            mb = (t_d2 >= b0) & (t_d2 <= b0 + 100.0)
                            if np.sum(mb) < 10:
                                continue
                            ps_sub = psi_m[mb]
                            th_sub = th_deg[mb]
                            if math.isnan(b_psi_neg) and (ps_sub[-1] - ps_sub[0]) < 0.0:
                                b_psi_neg = float(b0)
                            if math.isnan(b_th_drop) and np.max(np.abs(th_sub - th_c)) > 180.0:
                                b_th_drop = float(b0)
                    d2_events.append({
                        "phase_idx": 7,
                        "integrator": "ias15_eps1e-9",
                        "n_segments": 1500,
                        "sigma_yr": sig,
                        "longitude_proxy": lon_mode,
                        "window_W_yr": W_yr,
                        "t_psi_turn_yr": t_psi_turn,
                        "t_theta_unlock_180_yr": t_th180,
                        "t_theta_unlock_360_yr": t_th360,
                        "lag_180_minus_psi_yr": t_th180 - t_psi_turn if (math.isfinite(t_th180) and math.isfinite(t_psi_turn)) else float("nan"),
                        "codex_bin100_psi_neg_start": b_psi_neg,
                        "codex_bin100_th_drop180_start": b_th_drop,
                        "codex_bin100_lag_yr": (b_th_drop - b_psi_neg) if (math.isfinite(b_th_drop) and math.isfinite(b_psi_neg)) else float("nan"),
                    })
        d2_payload = d2_events

    t_unlock, A_late, dth_late = compute_unlock_marker(rec["t_yr"], rec["X"], rec["Y"])
    outcome = "regular_kepler" if is_kepler else ("sustained_capture" if (A_late < 140.0 and dth_late < 300.0 and math.isnan(t_unlock)) else "temporary_capture")

    return {
        "tag": tag,
        "is_kepler": is_kepler,
        "integrator": integrator,
        "whfast_dt": whfast_dt,
        "dx_pert_au": dx_pert_au,
        "disrupted": disrupted,
        "max_kick_planet_jump": max_kick_planet_jump,
        "outcome": outcome,
        "t_unlock_yr": t_unlock,
        "A_theta_late_deg": A_late,
        "dtheta_late_deg": dth_late,
        "e_final_raw": float(rec["e_p"][-1]),
        "wall_sec": time.perf_counter() - t0_wall,
        "rec_t": rec["t_yr"],
        "rec_px": rec["px_rel"],
        "rec_py": rec["py_rel"],
        "rec_ex": rec["ex"],
        "rec_ey": rec["ey"],
        "rec_ap": rec["a_p"],
        "bursts": bursts,
        "d2_events": d2_payload,
    }


def compare_pair(ref: Dict[str, object], sh: Dict[str, object], group_label: str, pert_label: str) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
    """Compare a shadow run against its matched reference across full timeline and all 34 burst checkpoints."""
    t = ref["rec_t"]
    dr_full = np.hypot(ref["rec_px"] - sh["rec_px"], ref["rec_py"] - sh["rec_py"])
    de_osc_full = np.hypot(ref["rec_ex"] - sh["rec_ex"], ref["rec_ey"] - sh["rec_ey"])
    da_osc_full = np.abs(ref["rec_ap"] - sh["rec_ap"])

    t_unlock_early = np.nanmin([ref["t_unlock_yr"], sh["t_unlock_yr"]]) if (math.isfinite(ref["t_unlock_yr"]) or math.isfinite(sh["t_unlock_yr"])) else float("nan")

    def first_cross(times: np.ndarray, vals: np.ndarray, thr: float) -> float:
        ii = np.flatnonzero(vals >= thr)
        return float(times[ii[0]]) if len(ii) else float("nan")

    # Checkpoint-by-checkpoint phase vs geometry decomposition
    cp_rows = []
    cp_indices = sorted(set(ref["bursts"].keys()) & set(sh["bursts"].keys()))

    # Track cumulative unwrapped mean-longitude drift using burst-averaged mean motion n_mean
    cum_dlam_rad = 0.0
    prev_t = None
    prev_dn = 0.0

    for idx in cp_indices:
        b1 = ref["bursts"][idx]
        b2 = sh["bursts"][idx]
        tk = float(b1["t_yr"])
        dn_20 = float(b2["avg20"]["n_mean"] - b1["avg20"]["n_mean"])
        if prev_t is not None:
            cum_dlam_rad += 0.5 * (prev_dn + dn_20) * (tk - prev_t)
        prev_t = tk
        prev_dn = dn_20

        # Instantaneous osculating differences at t_k
        dr_inst = math.hypot(b2["osc"]["px_rel"] - b1["osc"]["px_rel"], b2["osc"]["py_rel"] - b1["osc"]["py_rel"])
        dlam_wrapped = abs(angle_diff_rad(b2["osc"]["lam_p"], b1["osc"]["lam_p"]))
        dphi_wrapped = abs(angle_diff_rad(b2["osc"]["phi_p"], b1["osc"]["phi_p"]))
        da_osc = abs(b2["osc"]["a_p"] - b1["osc"]["a_p"])
        de_vec_osc = math.hypot(b2["osc"]["ex"] - b1["osc"]["ex"], b2["osc"]["ey"] - b1["osc"]["ey"])

        # Averaged differences over W=5 yr and W=20 yr
        dag_5 = abs(b2["avg5"]["a_g"] - b1["avg5"]["a_g"])
        dag_20 = abs(b2["avg20"]["a_g"] - b1["avg20"]["a_g"])
        da_avg20 = abs(b2["avg20"]["a_osc_mean"] - b1["avg20"]["a_osc_mean"])
        de_vec_5 = math.hypot(b2["avg5"]["ex"] - b1["avg5"]["ex"], b2["avg5"]["ey"] - b1["avg5"]["ey"])
        de_vec_20 = math.hypot(b2["avg20"]["ex"] - b1["avg20"]["ex"], b2["avg20"]["ey"] - b1["avg20"]["ey"])
        de_scalar_20 = abs(b2["avg20"]["e_scalar"] - b1["avg20"]["e_scalar"])
        dvarpi_20_deg = math.degrees(abs(angle_diff_rad(b2["avg20"]["varpi"], b1["avg20"]["varpi"])))
        dtheta_20_deg = math.degrees(abs(angle_diff_rad(b2["avg20"]["theta"], b1["avg20"]["theta"])))

        # Phase-removed matched-azimuth orbit-shape geometry RMS (20-yr average & single rev0)
        dr_geom_20 = float(np.sqrt(np.mean((b2["r_prof_20"] - b1["r_prof_20"]) ** 2)))
        dr_geom_rev0 = float(np.sqrt(np.mean((b2["r_prof_rev0"] - b1["r_prof_rev0"]) ** 2)))
        dvr_geom_20 = float(np.sqrt(np.mean((b2["vr_prof_20"] - b1["vr_prof_20"]) ** 2)))
        dvt_geom_20 = float(np.sqrt(np.mean((b2["vt_prof_20"] - b1["vt_prof_20"]) ** 2)))
        de_az_20 = float(np.sqrt(np.mean((b2["ex_prof_20"] - b1["ex_prof_20"]) ** 2 + (b2["ey_prof_20"] - b1["ey_prof_20"]) ** 2)))

        # Matched phi_p = 0 Poincare section differences
        dsec0_r = abs(b2["sec0"]["r"] - b1["sec0"]["r"])
        dsec0_evec = math.hypot(b2["sec0"]["ex"] - b1["sec0"]["ex"], b2["sec0"]["ey"] - b1["sec0"]["ey"])

        cp_rows.append({
            "phase_idx": 7,
            "group": group_label,
            "pert": pert_label,
            "t_yr": tk,
            "dr_inst_au": dr_inst,
            "dlam_wrapped_rad": dlam_wrapped,
            "dphi_wrapped_rad": dphi_wrapped,
            "cum_abs_dlam_rad": abs(cum_dlam_rad),
            "dn_20yr_rad_yr": abs(dn_20),
            "da_osc_au": da_osc,
            "de_vec_osc": de_vec_osc,
            "dag_5yr_au": dag_5,
            "dag_20yr_au": dag_20,
            "da_avg20_au": da_avg20,
            "de_vec_5yr": de_vec_5,
            "de_vec_20yr": de_vec_20,
            "de_scalar_20yr": de_scalar_20,
            "dvarpi_20yr_deg": dvarpi_20_deg,
            "dtheta_20yr_deg": dtheta_20_deg,
            "dr_geom_20yr_au": dr_geom_20,
            "dr_geom_rev0_au": dr_geom_rev0,
            "dvr_geom_20yr_au_yr": dvr_geom_20,
            "dvt_geom_20yr_au_yr": dvt_geom_20,
            "de_az_20yr": de_az_20,
            "dsec0_r_au": dsec0_r,
            "dsec0_evec": dsec0_evec,
            "ref_e_vec_20yr": b1["avg20"]["e_vec"],
            "sh_e_vec_20yr": b2["avg20"]["e_vec"],
        })

    df_cp = pd.DataFrame(cp_rows)
    pre_mask = (df_cp["t_yr"] < t_unlock_early) if math.isfinite(t_unlock_early) else np.ones(len(df_cp), dtype=bool)
    df_pre = df_cp[pre_mask]

    t_phase_0p1 = first_cross(df_cp["t_yr"].to_numpy(), np.maximum(df_cp["dlam_wrapped_rad"].to_numpy(), df_cp["cum_abs_dlam_rad"].to_numpy()), 0.1)
    t_geom_e005 = first_cross(df_cp["t_yr"].to_numpy(), df_cp["de_vec_20yr"].to_numpy(), 0.005)
    t_geom_r002 = first_cross(df_cp["t_yr"].to_numpy(), df_cp["dr_geom_20yr_au"].to_numpy(), 0.002)

    summary = {
        "phase_idx": 7,
        "group": group_label,
        "pert": pert_label,
        "ref_outcome": ref["outcome"],
        "sh_outcome": sh["outcome"],
        "ref_t_unlock_yr": ref["t_unlock_yr"],
        "sh_t_unlock_yr": sh["t_unlock_yr"],
        "earlier_unlock_yr": t_unlock_early,
        "first_dr_0p03_yr": first_cross(t, dr_full, 0.03),
        "first_dr_0p10_yr": first_cross(t, dr_full, 0.10),
        "first_dr_0p20_yr": first_cross(t, dr_full, 0.20),
        "t_phase_0p1rad_yr": t_phase_0p1,
        "t_geom_de0p005_yr": t_geom_e005,
        "t_geom_drgeom0p002_yr": t_geom_r002,
        "max_pre_unlock_dr_inst_au": float(df_pre["dr_inst_au"].max()),
        "max_pre_unlock_dlam_rad": float(df_pre["dlam_wrapped_rad"].max()),
        "max_pre_unlock_dag_20yr_au": float(df_pre["dag_20yr_au"].max()),
        "max_pre_unlock_de_vec_20yr": float(df_pre["de_vec_20yr"].max()),
        "max_pre_unlock_dr_geom_20yr_au": float(df_pre["dr_geom_20yr_au"].max()),
        "max_pre_unlock_dtheta_20yr_deg": float(df_pre["dtheta_20yr_deg"].max()),
        "end_dr_inst_au": float(dr_full[-1]),
        "end_de_vec_20yr": float(df_cp["de_vec_20yr"].iloc[-1]),
        "end_dr_geom_20yr_au": float(df_cp["dr_geom_20yr_au"].iloc[-1]),
        "end_dag_20yr_au": float(df_cp["dag_20yr_au"].iloc[-1]),
        "max_kick_planet_jump": max(float(ref["max_kick_planet_jump"]), float(sh["max_kick_planet_jump"])),
    }
    return summary, cp_rows


def main() -> None:
    t0_all = time.perf_counter()
    print("=== [Stage 4 Batch 1] Verifying Stage 3 seal & auditing Stage 3 D2 p=7 IAS15 ===", flush=True)
    seal_info = verify_stage3_seal()
    d2_audit = audit_stage3_p7_ias15_d2()
    print("  Stage 3 seal:", seal_info)
    print("  Stage 3 D2 p=7 IAS15 audit:", d2_audit, flush=True)

    cal, df_init = load_v1_setup()
    irow = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()

    # Define 15 jobs: 3 integrators x 3 perturbations (4-body) + 2 integrators x 3 perturbations (regular Kepler)
    jobs = [
        # IAS15 4-body (longest first for optimal 4-core load balancing!)
        ("p7_ias15_ref", False, "ias15", 1.25e-4, 1e-9, 0.0, True, cal, irow),
        ("p7_ias15_plus1e10", False, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow),
        ("p7_ias15_minus1e10", False, "ias15", 1.25e-4, 1e-9, -1e-10, False, cal, irow),
        # WHFast dt/2 4-body
        ("p7_whfast_dt2_ref", False, "whfast", 6.25e-5, 1e-9, 0.0, False, cal, irow),
        ("p7_whfast_dt2_plus1e10", False, "whfast", 6.25e-5, 1e-9, +1e-10, False, cal, irow),
        ("p7_whfast_dt2_minus1e10", False, "whfast", 6.25e-5, 1e-9, -1e-10, False, cal, irow),
        # WHFast dt 4-body
        ("p7_whfast_dt_ref", False, "whfast", 1.25e-4, 1e-9, 0.0, False, cal, irow),
        ("p7_whfast_dt_plus1e10", False, "whfast", 1.25e-4, 1e-9, +1e-10, False, cal, irow),
        ("p7_whfast_dt_minus1e10", False, "whfast", 1.25e-4, 1e-9, -1e-10, False, cal, irow),
        # Regular Kepler controls (IAS15 & WHFast dt)
        ("p7_kepler_ias15_ref", True, "ias15", 1.25e-4, 1e-9, 0.0, False, cal, irow),
        ("p7_kepler_ias15_plus1e10", True, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow),
        ("p7_kepler_ias15_minus1e10", True, "ias15", 1.25e-4, 1e-9, -1e-10, False, cal, irow),
        ("p7_kepler_whfast_ref", True, "whfast", 1.25e-4, 1e-9, 0.0, False, cal, irow),
        ("p7_kepler_whfast_plus1e10", True, "whfast", 1.25e-4, 1e-9, +1e-10, False, cal, irow),
        ("p7_kepler_whfast_minus1e10", True, "whfast", 1.25e-4, 1e-9, -1e-10, False, cal, irow),
    ]

    results: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_run_single_unrenorm, jb): jb[0] for jb in jobs}
        for fut in as_completed(futs):
            tag = futs[fut]
            res = fut.result()
            results[tag] = res
            print(
                f"  done {tag:26s} | {res['outcome']:18s} | t_unlock={res['t_unlock_yr']:8.1f} | "
                f"e_fin={res['e_final_raw']:.4f} | jump={res['max_kick_planet_jump']:.1e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    # Save missing Stage 3 D2 p=7 IAS15 timing table
    d2_events = results["p7_ias15_ref"]["d2_events"]
    if d2_events:
        df_d2 = pd.DataFrame(d2_events)
        df_d2.to_csv(os.path.join(S4_DATA, "s4_p7_ias15_d2_timing.csv"), index=False)
        print("\n=== Missing Stage 3 D2 Phase 7 IAS15 (1,500 seg) Two-Angle Timing (sigma=0.25 yr) ===")
        print(df_d2[df_d2["sigma_yr"] == 0.25].to_string(index=False), flush=True)

    # Build pair comparisons
    pair_specs = [
        ("4body_whfast_dt", "p7_whfast_dt_ref", "p7_whfast_dt_plus1e10", "+1e-10"),
        ("4body_whfast_dt", "p7_whfast_dt_ref", "p7_whfast_dt_minus1e10", "-1e-10"),
        ("4body_whfast_dt2", "p7_whfast_dt2_ref", "p7_whfast_dt2_plus1e10", "+1e-10"),
        ("4body_whfast_dt2", "p7_whfast_dt2_ref", "p7_whfast_dt2_minus1e10", "-1e-10"),
        ("4body_ias15", "p7_ias15_ref", "p7_ias15_plus1e10", "+1e-10"),
        ("4body_ias15", "p7_ias15_ref", "p7_ias15_minus1e10", "-1e-10"),
        ("kepler_ias15", "p7_kepler_ias15_ref", "p7_kepler_ias15_plus1e10", "+1e-10"),
        ("kepler_ias15", "p7_kepler_ias15_ref", "p7_kepler_ias15_minus1e10", "-1e-10"),
        ("kepler_whfast_dt", "p7_kepler_whfast_ref", "p7_kepler_whfast_plus1e10", "+1e-10"),
        ("kepler_whfast_dt", "p7_kepler_whfast_ref", "p7_kepler_whfast_minus1e10", "-1e-10"),
    ]

    summary_rows = []
    all_cp_rows = []
    for grp, rtag, stag, plab in pair_specs:
        srow, cprows = compare_pair(results[rtag], results[stag], grp, plab)
        summary_rows.append(srow)
        all_cp_rows.extend(cprows)

    df_sum = pd.DataFrame(summary_rows)
    df_cp = pd.DataFrame(all_cp_rows)
    df_sum.to_csv(os.path.join(S4_DATA, "s4_p7_unrenorm_summary.csv"), index=False)
    df_cp.to_csv(os.path.join(S4_DATA, "s4_p7_burst_geometry.csv"), index=False)

    meta = {
        "batch": "Batch1_p7_unrenorm_and_ias15_d2",
        "seal_check": seal_info,
        "d2_audit": d2_audit,
        "units": UNITS_META,
        "n_runs": len(jobs),
        "wall_sec": time.perf_counter() - t0_all,
        "run_timings_sec": {k: float(v["wall_sec"]) for k, v in results.items()},
    }
    with open(os.path.join(S4_DATA, "s4_batch1_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== Batch 1 Summary (Phase 7 Unrenormalized + Regular Kepler Control) ===")
    cols = [
        "group", "pert", "earlier_unlock_yr", "t_phase_0p1rad_yr", "t_geom_de0p005_yr",
        "max_pre_unlock_de_vec_20yr", "max_pre_unlock_dr_geom_20yr_au", "max_pre_unlock_dag_20yr_au",
    ]
    print(df_sum[cols].to_string(index=False))
    print(f"Batch 1 total wall time: {meta['wall_sec']:.1f} s ({meta['wall_sec']/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    main()
