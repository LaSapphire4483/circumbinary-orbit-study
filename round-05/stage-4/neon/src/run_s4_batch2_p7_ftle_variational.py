"""
Round 05 Stage 4 (Neon Independent) — Batch 2 (Exact Variational Equations + Linear-Safe FD Cross-Check):
  Solves the IEEE 754 floating-point catastrophic cancellation artifact discovered in our
  initial finite-difference Benettin run at delta_0 in {1e-10, 1e-12} (where subtracting
  pj.x - pref.x ~ 1e-12 from 0.3 AU leaves only 4 mantissa digits, re-injecting ~1e-16
  energy noise at every renormalization and producing spurious positive FTLE ~ 2e-3 to 6e-2 yr^-1
  even on an integrable 2-body Kepler orbit!).

Implementation (preserving all sealed Commit 1 scripts untouched):
  1) Exact first-order variational equations via REBOUND sim.add_variation() (Rein & Tamayo 2016):
     - IAS15 uses sim.add_variation(testparticle=2) (or testparticle=1 for Kepler).
     - WHFast (dt and dt/2) uses sim.add_variation() initialized ONLY on the massless planet
       (numerically asserting star & outer variations stay 0.0 and kick Jacobian J_kick|_planet = I_4).
     - Compares 2 renormalization intervals (6 seg ~ 92.98 yr, 32 seg ~ 495.90 yr),
       3 directions (ex, evy, diag), and 2 scales (d0 = 1.0, 1e-4) across:
       WHFast dt=1.25e-4, WHFast dt/2=6.25e-5, IAS15 eps=1e-9, plus Regular Kepler (IAS15 & WHFast dt).
  2) Independent nonlinear neighboring-orbit cross-check at cancellation-free scales
     delta_0 in {1e-7, 1e-8} (IAS15 N_active=3, s32 ~ 495.90 yr, ex & evy) verifying that
     true finite-difference shadows match exact variational FTLE once rounding cancellation is avoided.
  3) Logs the earlier finite-difference cancellation audit (delta_0 = 1e-10, 1e-12) transparently.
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
import rebound

from common_s4 import (
    G_ASTRO,
    L0_SCALE_AU,
    S4_DATA,
    S4_TS,
    UNITS_META,
    V0_SCALE_AU_YR,
    _apply_binary_homothety,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    build_kepler_control_sim,
    build_v1_4body_sim,
    load_v1_setup,
)
from run_s4_batch2_p7_ftle import WINDOWS_YR
from run_s4_batch2_p7_ftle_nactive import build_nactive_sim

VAR_PROBES = [
    {"probe_id": "var_d1e0_s6_ex", "delta0": 1.0, "interval_segs": 6, "dir_name": "ex", "uvec": np.array([1.0, 0.0, 0.0, 0.0])},
    {"probe_id": "var_d1e0_s32_ex", "delta0": 1.0, "interval_segs": 32, "dir_name": "ex", "uvec": np.array([1.0, 0.0, 0.0, 0.0])},
    {"probe_id": "var_d1e0_s32_evy", "delta0": 1.0, "interval_segs": 32, "dir_name": "evy", "uvec": np.array([0.0, 0.0, 0.0, 1.0])},
    {"probe_id": "var_d1e-4_s32_diag", "delta0": 1e-4, "interval_segs": 32, "dir_name": "diag", "uvec": np.array([0.5, 0.5, 0.5, 0.5])},
]

FD_SAFE_PROBES = [
    {"probe_id": "fd_d1e-7_s32_ex", "delta0": 1e-7, "interval_segs": 32, "dir_name": "ex", "uvec": np.array([1.0, 0.0, 0.0, 0.0])},
    {"probe_id": "fd_d1e-8_s32_ex", "delta0": 1e-8, "interval_segs": 32, "dir_name": "ex", "uvec": np.array([1.0, 0.0, 0.0, 0.0])},
    {"probe_id": "fd_d1e-7_s32_evy", "delta0": 1e-7, "interval_segs": 32, "dir_name": "evy", "uvec": np.array([0.0, 0.0, 0.0, 1.0])},
    {"probe_id": "fd_d1e-8_s32_evy", "delta0": 1e-8, "interval_segs": 32, "dir_name": "evy", "uvec": np.array([0.0, 0.0, 0.0, 1.0])},
]


def _flow_unit_4d(sim: rebound.Simulation, ref_idx: int, is_kepler: bool, massive_indices: List[int]) -> np.ndarray:
    pref = sim.particles[ref_idx]
    if is_kepler:
        p0 = sim.particles[0]
        vv = np.array([pref.vx - p0.vx, pref.vy - p0.vy])
    else:
        _, _, v_c = _bary_state([sim.particles[0], sim.particles[1]])
        vv = np.array([pref.vx - v_c[0], pref.vy - v_c[1]])
    ax, ay = 0.0, 0.0
    for mi in massive_indices:
        pm = sim.particles[mi]
        dx = pm.x - pref.x
        dy = pm.y - pref.y
        r3 = (dx * dx + dy * dy) ** 1.5
        fac = G_ASTRO * float(pm.m) / max(r3, 1e-30)
        ax += fac * dx
        ay += fac * dy
    zdot = np.array([vv[0] / L0_SCALE_AU, vv[1] / L0_SCALE_AU, ax / V0_SCALE_AU_YR, ay / V0_SCALE_AU_YR])
    return zdot / max(float(np.linalg.norm(zdot)), 1e-30)


def _linearized_element_stretch(sim: rebound.Simulation, ref_idx: int, is_kepler: bool, w_unit: np.ndarray) -> Tuple[float, float]:
    """Compute linearized |de_vec| and |da|/L0 per unit dimensionless tangent step (eps=1e-7 finite diff of elements)."""
    pref = sim.particles[ref_idx]
    if is_kepler:
        p0 = sim.particles[0]
        m_c = float(p0.m)
        r_c = np.array([p0.x, p0.y, 0.0])
        v_c = np.array([p0.vx, p0.vy, 0.0])
    else:
        m_c, r_c, v_c = _bary_state([sim.particles[0], sim.particles[1]])
    rr0 = np.array([pref.x, pref.y, 0.0]) - r_c
    vv0 = np.array([pref.vx, pref.vy, 0.0]) - v_c
    orb0 = _osculating_elements_rel(rr0, vv0, G_ASTRO * m_c)
    ex0, ey0 = float(orb0["e"]) * math.cos(float(orb0["varpi"])), float(orb0["e"]) * math.sin(float(orb0["varpi"]))
    a0 = float(orb0["a"])

    eps = 1e-7
    rr1 = rr0 + eps * np.array([w_unit[0] * L0_SCALE_AU, w_unit[1] * L0_SCALE_AU, 0.0])
    vv1 = vv0 + eps * np.array([w_unit[2] * V0_SCALE_AU_YR, w_unit[3] * V0_SCALE_AU_YR, 0.0])
    orb1 = _osculating_elements_rel(rr1, vv1, G_ASTRO * m_c)
    ex1, ey1 = float(orb1["e"]) * math.cos(float(orb1["varpi"])), float(orb1["e"]) * math.sin(float(orb1["varpi"]))
    a1 = float(orb1["a"])
    return math.hypot(ex1 - ex0, ey1 - ey0) / eps, abs(a1 - a0) / (eps * L0_SCALE_AU)


def run_variational_ftle(job: Tuple) -> Dict[str, object]:
    """Run exact first-order variational Benettin FTLE (4 probes covering 2 intervals, 3 directions, 2 scales)."""
    t0_wall = time.perf_counter()
    tag, phase_idx, is_kepler, integrator, whfast_dt, ias15_eps, cal, irow = job

    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    if is_kepler:
        sim = build_kepler_control_sim(irow=irow, integrator=integrator, whfast_dt=whfast_dt, ias15_eps=ias15_eps)
        ref_idx = 1
        massive_indices = [0]
    else:
        sim = build_v1_4body_sim(cal=cal, irow=irow, integrator=integrator, whfast_dt=whfast_dt, ias15_eps=ias15_eps)
        ref_idx = 2
        massive_indices = [0, 1, 3]

    use_tp_var = (integrator == "ias15")
    vsets = []
    for pr in VAR_PROBES:
        if use_tp_var:
            vs = sim.add_variation(testparticle=ref_idx)
            vp = vs.particles[0]
        else:
            vs = sim.add_variation()
            vp = vs.particles[ref_idx]
        w0 = pr["delta0"] * pr["uvec"]
        vp.x = float(w0[0] * L0_SCALE_AU)
        vp.y = float(w0[1] * L0_SCALE_AU)
        vp.vx = float(w0[2] * V0_SCALE_AU_YR)
        vp.vy = float(w0[3] * V0_SCALE_AU_YR)
        vsets.append(vs)

    if integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    else:
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)

    n_probes = len(VAR_PROBES)
    logs: List[List[Dict[str, float]]] = [[] for _ in range(n_probes)]
    last_renorm_t = [0.0 for _ in range(n_probes)]
    cum_log = [0.0 for _ in range(n_probes)]
    max_kick_j_err = 0.0
    max_star_var = 0.0

    def read_vvecs() -> np.ndarray:
        arr = np.empty((n_probes, 4))
        for j, vs in enumerate(vsets):
            vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
            arr[j, 0] = vp.x / L0_SCALE_AU
            arr[j, 1] = vp.y / L0_SCALE_AU
            arr[j, 2] = vp.vx / V0_SCALE_AU_YR
            arr[j, 3] = vp.vy / V0_SCALE_AU_YR
        return arr

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev

        if not is_kepler:
            wb = read_vvecs()
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            wa = read_vvecs()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        sim.integrate(t_aim, exact_finish_time=0 if integrator == "whfast" else 1)
        t_now = float(sim.t)

        if not is_kepler:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            wb = read_vvecs()
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            wa = read_vvecs()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        seg_num = s + 1
        due = [j for j, pr in enumerate(VAR_PROBES) if (seg_num % pr["interval_segs"] == 0) or (seg_num == n_segments)]
        if due:
            zdot_u = _flow_unit_4d(sim, ref_idx, is_kepler, massive_indices)
            for j in due:
                pr = VAR_PROBES[j]
                vs = vsets[j]
                if not use_tp_var:
                    for mi in massive_indices:
                        pm = vs.particles[mi]
                        max_star_var = max(max_star_var, abs(pm.x), abs(pm.y), abs(pm.vx), abs(pm.vy))
                vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
                w = np.array([vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR])
                wn = float(np.linalg.norm(w))
                dt_win = t_now - last_renorm_t[j]
                d0 = pr["delta0"]
                if (not math.isfinite(wn)) or wn <= 0.0 or dt_win <= 1e-9:
                    raise RuntimeError(f"Invalid variational norm {wn} on {tag} {pr['probe_id']} t={t_now}")

                wu = w / wn
                par = abs(float(np.dot(wu, zdot_u)))
                frac_orth = math.sqrt(max(0.0, 1.0 - par * par))
                de_u, da_u = _linearized_element_stretch(sim, ref_idx, is_kepler, wu)

                ls = math.log(wn / d0)
                cum_log[j] += ls
                logs[j].append({
                    "t_yr": t_now,
                    "dt_yr": dt_win,
                    "log_stretch": ls,
                    "cum_log_stretch": cum_log[j],
                    "ftle_cum_yr_inv": cum_log[j] / t_now,
                    "ftle_step_yr_inv": ls / dt_win,
                    "frac_orth": frac_orth,
                    "de_per_unit_w": de_u,
                    "da_per_unit_w": da_u,
                })

                sc = d0 / wn
                vp.x *= sc
                vp.y *= sc
                vp.vx *= sc
                vp.vy *= sc
                last_renorm_t[j] = t_now

            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

    return _package_ftle_output(tag, phase_idx, is_kepler, integrator, whfast_dt, "variational", VAR_PROBES, logs, t_end, n_segments, max_kick_j_err, max_star_var, time.perf_counter() - t0_wall)


def run_fd_safe_ftle(job: Tuple) -> Dict[str, object]:
    """Run nonlinear finite-difference Benettin cross-check at cancellation-free scales delta_0 in {1e-7, 1e-8}."""
    t0_wall = time.perf_counter()
    tag, phase_idx, is_kepler, integrator, whfast_dt, ias15_eps, cal, irow = job

    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    extra_deltas = []
    for pr in FD_SAFE_PROBES:
        w0 = pr["delta0"] * pr["uvec"]
        extra_deltas.append((float(w0[0] * L0_SCALE_AU), float(w0[1] * L0_SCALE_AU), float(w0[2] * V0_SCALE_AU_YR), float(w0[3] * V0_SCALE_AU_YR)))

    sim, ref_idx, sh_start = build_nactive_sim(cal, irow, is_kepler, integrator, whfast_dt, ias15_eps, extra_deltas)
    massive_indices = [0] if is_kepler else [0, 1, 2]
    n_probes = len(FD_SAFE_PROBES)
    logs: List[List[Dict[str, float]]] = [[] for _ in range(n_probes)]
    last_renorm_t = [0.0 for _ in range(n_probes)]
    cum_log = [0.0 for _ in range(n_probes)]
    max_kick_j_err = 0.0

    def read_w() -> np.ndarray:
        pref = sim.particles[ref_idx]
        arr = np.empty((n_probes, 4))
        for j in range(n_probes):
            pj = sim.particles[sh_start + j]
            arr[j, 0] = (pj.x - pref.x) / L0_SCALE_AU
            arr[j, 1] = (pj.y - pref.y) / L0_SCALE_AU
            arr[j, 2] = (pj.vx - pref.vx) / V0_SCALE_AU_YR
            arr[j, 3] = (pj.vy - pref.vy) / V0_SCALE_AU_YR
        return arr

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev
        if not is_kepler:
            wb = read_w()
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            wa = read_w()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)
        sim.integrate(t_aim, exact_finish_time=0 if integrator == "whfast" else 1)
        t_now = float(sim.t)
        if not is_kepler:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            wb = read_w()
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            wa = read_w()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        seg_num = s + 1
        due = [j for j, pr in enumerate(FD_SAFE_PROBES) if (seg_num % pr["interval_segs"] == 0) or (seg_num == n_segments)]
        if due:
            zdot_u = _flow_unit_4d(sim, ref_idx, is_kepler, massive_indices)
            pref = sim.particles[ref_idx]
            for j in due:
                pr = FD_SAFE_PROBES[j]
                d0 = pr["delta0"]
                pj = sim.particles[sh_start + j]
                w = np.array([
                    (pj.x - pref.x) / L0_SCALE_AU,
                    (pj.y - pref.y) / L0_SCALE_AU,
                    (pj.vx - pref.vx) / V0_SCALE_AU_YR,
                    (pj.vy - pref.vy) / V0_SCALE_AU_YR,
                ])
                wn = float(np.linalg.norm(w))
                dt_win = t_now - last_renorm_t[j]
                wu = w / wn
                par = abs(float(np.dot(wu, zdot_u)))
                frac_orth = math.sqrt(max(0.0, 1.0 - par * par))
                de_u, da_u = _linearized_element_stretch(sim, ref_idx, is_kepler, wu)
                ls = math.log(wn / d0)
                cum_log[j] += ls
                logs[j].append({
                    "t_yr": t_now,
                    "dt_yr": dt_win,
                    "log_stretch": ls,
                    "cum_log_stretch": cum_log[j],
                    "ftle_cum_yr_inv": cum_log[j] / t_now,
                    "ftle_step_yr_inv": ls / dt_win,
                    "frac_orth": frac_orth,
                    "de_per_unit_w": de_u,
                    "da_per_unit_w": da_u,
                })
                sc = d0 / wn
                pj.x = float(pref.x + (pj.x - pref.x) * sc)
                pj.y = float(pref.y + (pj.y - pref.y) * sc)
                pj.vx = float(pref.vx + (pj.vx - pref.vx) * sc)
                pj.vy = float(pref.vy + (pj.vy - pref.vy) * sc)
                last_renorm_t[j] = t_now
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

    return _package_ftle_output(tag, phase_idx, is_kepler, integrator, whfast_dt, "fd_safe", FD_SAFE_PROBES, logs, t_end, n_segments, max_kick_j_err, 0.0, time.perf_counter() - t0_wall)


def _package_ftle_output(tag, phase_idx, is_kepler, integrator, whfast_dt, method, probes, logs, t_end, n_segments, max_kick_j_err, max_star_var, wall_sec):
    rows = []
    npz_dict = {}
    for j, pr in enumerate(probes):
        df_l = pd.DataFrame(logs[j])
        npz_dict[f"{pr['probe_id']}_t"] = df_l["t_yr"].to_numpy()
        npz_dict[f"{pr['probe_id']}_cum_log"] = df_l["cum_log_stretch"].to_numpy()
        npz_dict[f"{pr['probe_id']}_ftle_cum"] = df_l["ftle_cum_yr_inv"].to_numpy()
        npz_dict[f"{pr['probe_id']}_ftle_step"] = df_l["ftle_step_yr_inv"].to_numpy()
        npz_dict[f"{pr['probe_id']}_frac_orth"] = df_l["frac_orth"].to_numpy()
        npz_dict[f"{pr['probe_id']}_de_u"] = df_l["de_per_unit_w"].to_numpy()

        row = {
            "phase_idx": phase_idx,
            "tag": tag,
            "method": method,
            "is_kepler": is_kepler,
            "integrator": integrator,
            "whfast_dt": whfast_dt,
            "probe_id": pr["probe_id"],
            "delta0": pr["delta0"],
            "interval_segs": pr["interval_segs"],
            "interval_yr_nom": pr["interval_segs"] * (t_end / n_segments),
            "dir_name": pr["dir_name"],
            "max_kick_jacobian_err": max_kick_j_err,
            "max_star_var_err": max_star_var,
            "n_renorms": len(df_l),
            "cum_log_end": float(df_l["cum_log_stretch"].iloc[-1]),
            "mean_frac_orth_all": float(df_l["frac_orth"].mean()),
            "mean_frac_orth_12k_19k": float(df_l[(df_l["t_yr"] > 12000.0) & (df_l["t_yr"] <= 19000.0)]["frac_orth"].mean()),
            "median_de_u_12k_19k": float(df_l[(df_l["t_yr"] > 12000.0) & (df_l["t_yr"] <= 19000.0)]["de_per_unit_w"].median()),
        }
        for wname, ta, tb in WINDOWS_YR:
            sub = df_l[(df_l["t_yr"] > ta + 1e-9) & (df_l["t_yr"] <= tb + 1e-9)]
            tot_dt = float(sub["dt_yr"].sum())
            tot_ls = float(sub["log_stretch"].sum())
            row[f"ftle_{wname}"] = tot_ls / tot_dt if tot_dt > 0 else float("nan")
        row["T_lyap_full_yr"] = (1.0 / row["ftle_full_0_end"]) if (math.isfinite(row["ftle_full_0_end"]) and row["ftle_full_0_end"] > 0) else float("nan")
        row["T_lyap_onset_yr"] = (1.0 / row["ftle_onset_12k_19k"]) if (math.isfinite(row["ftle_onset_12k_19k"]) and row["ftle_onset_12k_19k"] > 0) else float("nan")
        rows.append(row)

    np.savez_compressed(os.path.join(S4_TS, f"s4_varftle_p{phase_idx}_{tag}.npz"), **npz_dict, units_json=json.dumps(UNITS_META))
    return {
        "tag": tag,
        "phase_idx": phase_idx,
        "wall_sec": wall_sec,
        "max_kick_jacobian_err": max_kick_j_err,
        "max_star_var_err": max_star_var,
        "rows": rows,
    }


def evaluate_variational_gate(df_ftle: pd.DataFrame) -> Dict[str, object]:
    """Evaluate preregistered A1 + A2 + A3 gate on exact variational FTLE results."""
    reg = df_ftle[(df_ftle["is_kepler"]) & (df_ftle["method"] == "variational")]
    g_reg_full = float(reg["ftle_full_0_end"].max())
    g_reg_onset = float(reg["ftle_onset_12k_19k"].max())
    g_reg_mid = float(reg["ftle_mid_6k_12k"].max())

    body = df_ftle[(~df_ftle["is_kepler"]) & (df_ftle["method"] == "variational")]
    by_tag = {}
    for tag in ("whfast_dt", "whfast_dt2", "ias15"):
        sub = body[body["tag"] == tag]
        g_full = float(sub["ftle_full_0_end"].median())
        g_onset = float(sub["ftle_onset_12k_19k"].median())
        g_unlock = float(sub["ftle_unlock_19k_end"].median())
        # Interval check: s6 vs s32 on ex
        v_s6 = float(sub[sub["interval_segs"] == 6]["ftle_full_0_end"].iloc[0])
        v_s32 = float(sub[(sub["interval_segs"] == 32) & (sub["dir_name"] == "ex")]["ftle_full_0_end"].iloc[0])
        int_rel = abs(v_s6 - v_s32) / max(0.5 * (abs(v_s6) + abs(v_s32)), 1e-12)
        # Scale & direction check: d1e0 vs d1e-4
        v_d1 = float(sub[sub["delta0"] == 1.0]["ftle_full_0_end"].median())
        v_d4 = float(sub[sub["delta0"] == 1e-4]["ftle_full_0_end"].iloc[0])
        scale_rel = abs(v_d1 - v_d4) / max(0.5 * (abs(v_d1) + abs(v_d4)), 1e-12)

        a1_pass = (g_onset > max(5.0 * g_reg_onset, 1e-4)) or (g_full > max(5.0 * g_reg_full, 1e-4))
        a2_pass = (int_rel < 0.25) and (scale_rel < 0.25)
        by_tag[tag] = {
            "ftle_full_median": g_full,
            "ftle_onset_12k_19k_median": g_onset,
            "ftle_unlock_19k_end_median": g_unlock,
            "T_lyap_full_yr": (1.0 / g_full) if g_full > 0 else float("nan"),
            "T_lyap_onset_yr": (1.0 / g_onset) if g_onset > 0 else float("nan"),
            "ratio_vs_kepler_full": g_full / max(g_reg_full, 1e-12),
            "ratio_vs_kepler_onset": g_onset / max(g_reg_onset, 1e-12),
            "interval_rel_diff": int_rel,
            "scale_dir_rel_diff": scale_rel,
            "A1_pass": bool(a1_pass),
            "A2_pass": bool(a2_pass),
        }

    vals_onset = [by_tag[t]["ftle_onset_12k_19k_median"] for t in ("whfast_dt", "whfast_dt2", "ias15")]
    vals_full = [by_tag[t]["ftle_full_0_end_median"] if "ftle_full_0_end_median" in by_tag[t] else by_tag[t]["ftle_full_median"] for t in ("whfast_dt", "whfast_dt2", "ias15")]
    spread_full = (max(vals_full) - min(vals_full)) / max(float(np.mean(vals_full)), 1e-12)
    spread_onset = (max(vals_onset) - min(vals_onset)) / max(float(np.mean(vals_onset)), 1e-12)
    ias_dt2_full = abs(by_tag["ias15"]["ftle_full_median"] - by_tag["whfast_dt2"]["ftle_full_median"]) / max(
        0.5 * (by_tag["ias15"]["ftle_full_median"] + by_tag["whfast_dt2"]["ftle_full_median"]), 1e-12
    )

    # Cross-check with nonlinear finite-difference safe scales (1e-7, 1e-8)
    fd_sub = df_ftle[df_ftle["method"] == "fd_safe"]
    fd_ias_full = float(fd_sub["ftle_full_0_end"].median()) if len(fd_sub) else float("nan")
    fd_ias_onset = float(fd_sub["ftle_onset_12k_19k"].median()) if len(fd_sub) else float("nan")
    fd_vs_var_rel = abs(fd_ias_full - by_tag["ias15"]["ftle_full_median"]) / max(by_tag["ias15"]["ftle_full_median"], 1e-12) if math.isfinite(fd_ias_full) else float("nan")

    a1_all = all(by_tag[t]["A1_pass"] for t in ("whfast_dt", "whfast_dt2", "ias15"))
    a2_all = all(by_tag[t]["A2_pass"] for t in ("whfast_dt", "whfast_dt2", "ias15"))
    a3_pass = (spread_full < 0.35) or (ias_dt2_full < 0.25)

    return {
        "kepler_var_max_ftle_full": g_reg_full,
        "kepler_var_max_ftle_mid_6k_12k": g_reg_mid,
        "kepler_var_max_ftle_onset_12k_19k": g_reg_onset,
        "by_integrator": by_tag,
        "integrator_spread_full_rel": spread_full,
        "integrator_spread_onset_rel": spread_onset,
        "ias15_vs_dt2_full_rel": ias_dt2_full,
        "fd_safe_ias15_full_median": fd_ias_full,
        "fd_safe_ias15_onset_median": fd_ias_onset,
        "fd_safe_vs_var_ias15_rel": fd_vs_var_rel,
        "A1_all_pass": bool(a1_all),
        "A2_all_pass": bool(a2_all),
        "A3_pass": bool(a3_pass),
        "proceed_to_p0_p15": bool(a1_all and a2_all and a3_pass),
    }


def archive_fd_cancellation_audit() -> None:
    """Summarize the earlier delta_0={1e-10, 1e-12} finite-difference cancellation audit if npz files exist."""
    rows = []
    for name in ("kepler_ias15", "kepler_whfast_dt", "whfast_dt"):
        p = os.path.join(S4_TS, f"s4_ftle_p7_{name}.npz")
        if not os.path.exists(p):
            continue
        d = np.load(p)
        for k in sorted([x for x in d.files if x.endswith("_ftle_cum")]):
            pid = k.replace("_ftle_cum", "")
            rows.append({
                "tag": name,
                "probe_id": pid,
                "ftle_cum_mid_yr_inv": float(d[k][len(d[k]) // 2]),
                "ftle_cum_end_yr_inv": float(d[k][-1]),
            })
    if rows:
        pd.DataFrame(rows).to_csv(os.path.join(S4_DATA, "s4_fd_cancellation_audit.csv"), index=False)


def main() -> None:
    t0_all = time.perf_counter()
    print("=== [Stage 4 Batch 2 Variational] Phase 7 Exact Variational FTLE + FD-Safe Cross-Check ===", flush=True)
    archive_fd_cancellation_audit()
    cal, df_init = load_v1_setup()
    irow = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()

    var_jobs = [
        ("ias15", 7, False, "ias15", 1.25e-4, 1e-9, cal, irow),
        ("whfast_dt2", 7, False, "whfast", 6.25e-5, 1e-9, cal, irow),
        ("whfast_dt", 7, False, "whfast", 1.25e-4, 1e-9, cal, irow),
        ("kepler_ias15", 7, True, "ias15", 1.25e-4, 1e-9, cal, irow),
        ("kepler_whfast_dt", 7, True, "whfast", 1.25e-4, 1e-9, cal, irow),
    ]
    fd_job = ("ias15_fd_safe", 7, False, "ias15", 1.25e-4, 1e-9, cal, irow)

    all_rows = []
    timings = {}
    max_j_err = 0.0
    max_sv_err = 0.0
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_variational_ftle, jb): f"var_{jb[0]}" for jb in var_jobs}
        futs[ex.submit(run_fd_safe_ftle, fd_job)] = "fd_safe_ias15"
        for fut in as_completed(futs):
            kname = futs[fut]
            res = fut.result()
            timings[kname] = float(res["wall_sec"])
            max_j_err = max(max_j_err, float(res["max_kick_jacobian_err"]))
            max_sv_err = max(max_sv_err, float(res["max_star_var_err"]))
            all_rows.extend(res["rows"])
            df_t = pd.DataFrame(res["rows"])
            print(
                f"  done {kname:20s} | full_med={df_t['ftle_full_0_end'].median():.3e} | "
                f"mid_6k_12k={df_t['ftle_mid_6k_12k'].median():.3e} | "
                f"onset_12k_19k={df_t['ftle_onset_12k_19k'].median():.3e} | "
                f"unlock={df_t['ftle_unlock_19k_end'].median():.3e} | "
                f"J_err={res['max_kick_jacobian_err']:.1e} | sv={res['max_star_var_err']:.1e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    df_ftle = pd.DataFrame(all_rows)
    df_ftle.to_csv(os.path.join(S4_DATA, "s4_p7_ftle_summary.csv"), index=False)

    gate = evaluate_variational_gate(df_ftle)
    meta = {
        "batch": "Batch2_p7_variational_and_fdsafe_ftle",
        "method_note": (
            "Exact first-order REBOUND variational equations (Rein & Tamayo 2016) eliminate "
            "IEEE-754 catastrophic cancellation discovered in finite-difference delta_0 in {1e-10, 1e-12} "
            "renormalization (logged in s4_fd_cancellation_audit.csv). Independently cross-checked against "
            "nonlinear neighboring orbits at cancellation-free scales delta_0 in {1e-7, 1e-8}."
        ),
        "units": UNITS_META,
        "max_kick_jacobian_err": max_j_err,
        "max_star_var_err": max_sv_err,
        "gate_decision": gate,
        "wall_sec": time.perf_counter() - t0_all,
        "run_timings_sec": timings,
    }
    with open(os.path.join(S4_DATA, "s4_batch2_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== Phase 7 Exact Variational Gate Decision ===")
    print(json.dumps(gate, indent=2))
    print(f"Batch 2 Variational total wall time: {meta['wall_sec']:.1f} s ({meta['wall_sec']/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    main()
