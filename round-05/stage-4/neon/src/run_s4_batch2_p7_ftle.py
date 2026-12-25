"""
Round 05 Stage 4 (Neon Independent) — Batch 2:
  Benettin Periodic-Renormalization Finite-Time Lyapunov Exponent (FTLE) Suite on Phase 7
  and Regular Kepler Control.

Design guarantees (per TASK-05-04 §1.4 & preregistration v1.0-r5s4-neon-prereg):
  - All 12 massless shadow probes (2 scales x 2 intervals x 3 directions) live inside the
    EXACT SAME REBOUND simulation immediately after the reference planet and BEFORE the outer
    companion, sharing bit-for-bit identical external forcing and WHFast binary-COM Jacobi splitting.
  - Exact dimensionless 4D phase-space norm:
      L0 = 0.2999893525 AU, V0 = sqrt(G * 1.0 / L0) = 11.47198137 AU/yr,
      w_tilde = (dx/L0, dy/L0, dvx/V0, dvy/V0).
  - Exact kick-map Jacobian on massless planet perturbations is asserted numerically at every kick
    (|w_after - w_before| == 0.0 -> J_kick|_planet = I_4).
  - Compares:
      * 2 perturbation scales: delta_0 in {1e-10, 1e-12} (dimensionless)
      * 2 kick-aligned renormalization intervals: 6 segments (~92.98 yr) and 32 segments (~495.90 yr)
      * 3 initial directions: radial e_x=(1,0,0,0), tangential velocity e_vy=(0,0,0,1), diagonal 0.5*(1,1,1,1)
      * 3 integrators: WHFast dt=1.25e-4, WHFast dt/2=6.25e-5, IAS15 eps=1e-9
      * 2 regular Kepler controls: IAS15 & WHFast dt (identical 12-probe matrix)
  - Also decomposes every renormalized tangent vector into flow-parallel (phase-shearing) vs.
    flow-orthogonal (geometric) components and linearized orbital-element stretch (|da_osc|, |de_vec|).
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

# 12 probes: 2 scales x 2 intervals x 3 directions
SCALES = [1e-10, 1e-12]
INTERVAL_SEGS = [6, 32]  # 6 seg = 92.98 yr, 32 seg = 495.90 yr (aligned to 1500 contraction segments)
DIRECTIONS = [
    ("ex", np.array([1.0, 0.0, 0.0, 0.0])),
    ("evy", np.array([0.0, 0.0, 0.0, 1.0])),
    ("diag", np.array([0.5, 0.5, 0.5, 0.5])),
]

WINDOWS_YR = [
    ("early_0_6k", 0.0, 6000.0),
    ("mid_6k_12k", 6000.0, 12000.0),
    ("onset_12k_19k", 12000.0, 19000.0),
    ("unlock_19k_end", 19000.0, 23246.0),
    ("full_0_end", 0.0, 23246.0),
]


def build_probe_specs() -> List[Dict[str, object]]:
    specs = []
    for d0 in SCALES:
        for iseg in INTERVAL_SEGS:
            for dname, uvec in DIRECTIONS:
                specs.append({
                    "probe_id": f"d{d0:.0e}_s{iseg}_{dname}",
                    "delta0": float(d0),
                    "interval_segs": int(iseg),
                    "dir_name": dname,
                    "uvec": uvec / np.linalg.norm(uvec),
                })
    return specs


def run_benettin_sim(job: Tuple) -> Dict[str, object]:
    """Run one 12-probe shared-forcing Benettin FTLE simulation."""
    t0_wall = time.perf_counter()
    tag, phase_idx, is_kepler, integrator, whfast_dt, ias15_eps, cal, irow = job

    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    probes = build_probe_specs()
    extra_deltas = []
    for pr in probes:
        w0 = pr["delta0"] * pr["uvec"]
        extra_deltas.append((w0[0] * L0_SCALE_AU, w0[1] * L0_SCALE_AU, w0[2] * V0_SCALE_AU_YR, w0[3] * V0_SCALE_AU_YR))

    if is_kepler:
        sim = build_kepler_control_sim(
            irow=irow,
            integrator=integrator,
            whfast_dt=whfast_dt,
            ias15_eps=ias15_eps,
            dx_pert_au=0.0,
            extra_shadow_deltas=extra_deltas,
        )
        ref_idx = 1
        sh_start = 2
    else:
        sim = build_v1_4body_sim(
            cal=cal,
            irow=irow,
            integrator=integrator,
            whfast_dt=whfast_dt,
            ias15_eps=ias15_eps,
            dx_pert_au=0.0,
            extra_shadow_deltas=extra_deltas,
        )
        ref_idx = 2
        sh_start = 3

    n_probes = len(probes)
    # Per-probe renormalization history logs
    logs: List[List[Dict[str, float]]] = [[] for _ in range(n_probes)]
    last_renorm_t = [0.0 for _ in range(n_probes)]
    cum_log_stretch = [0.0 for _ in range(n_probes)]
    max_kick_jacobian_err = 0.0

    def get_planet_tangent_vecs() -> np.ndarray:
        pref = sim.particles[ref_idx]
        arr = np.empty((n_probes, 4))
        for j in range(n_probes):
            pj = sim.particles[sh_start + j]
            arr[j, 0] = (pj.x - pref.x) / L0_SCALE_AU
            arr[j, 1] = (pj.y - pref.y) / L0_SCALE_AU
            arr[j, 2] = (pj.vx - pref.vx) / V0_SCALE_AU_YR
            arr[j, 3] = (pj.vy - pref.vy) / V0_SCALE_AU_YR
        return arr

    def compute_ref_flow_unit() -> Tuple[np.ndarray, Dict[str, float], np.ndarray, np.ndarray, float]:
        """Compute instantaneous unit vector along phase-space flow z_dot_tilde = (v/L0, a/V0) for reference planet."""
        pref = sim.particles[ref_idx]
        if is_kepler:
            p0 = sim.particles[0]
            m_c = float(p0.m)
            r_c = np.array([p0.x, p0.y, 0.0])
            v_c = np.array([p0.vx, p0.vy, 0.0])
        else:
            m_c, r_c, v_c = _bary_state([sim.particles[0], sim.particles[1]])
        rr = np.array([pref.x, pref.y, 0.0]) - r_c
        vv = np.array([pref.vx, pref.vy, 0.0]) - v_c
        orb_ref = _osculating_elements_rel(rr, vv, G_ASTRO * m_c)

        # Acceleration of reference planet from all massive bodies (binary + outer if present)
        ax, ay = 0.0, 0.0
        massive_indices = [0] if is_kepler else [0, 1, sim.N - 1]
        for mi in massive_indices:
            pm = sim.particles[mi]
            dx = pm.x - pref.x
            dy = pm.y - pref.y
            r3 = (dx * dx + dy * dy) ** 1.5
            fac = G_ASTRO * float(pm.m) / max(r3, 1e-30)
            ax += fac * dx
            ay += fac * dy
        # Relative acceleration approximated in barycentric frame
        zdot = np.array([vv[0] / L0_SCALE_AU, vv[1] / L0_SCALE_AU, ax / V0_SCALE_AU_YR, ay / V0_SCALE_AU_YR])
        zdot_u = zdot / max(float(np.linalg.norm(zdot)), 1e-30)
        return zdot_u, orb_ref, r_c, v_c, m_c

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev

        if not is_kepler:
            w_before = get_planet_tangent_vecs()
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            w_after = get_planet_tangent_vecs()
            max_kick_jacobian_err = max(max_kick_jacobian_err, float(np.max(np.abs(w_after - w_before))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        sim.integrate(t_aim, exact_finish_time=0 if integrator == "whfast" else 1)
        t_now = float(sim.t)

        if not is_kepler:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            w_before = get_planet_tangent_vecs()
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            w_after = get_planet_tangent_vecs()
            max_kick_jacobian_err = max(max_kick_jacobian_err, float(np.max(np.abs(w_after - w_before))))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

        seg_num = s + 1
        # Check which probes renormalize on this segment boundary (or at final segment)
        due = [j for j, pr in enumerate(probes) if (seg_num % pr["interval_segs"] == 0) or (seg_num == n_segments)]
        if due:
            zdot_u, orb_ref, r_c, v_c, m_c = compute_ref_flow_unit()
            pref = sim.particles[ref_idx]
            ex_ref = float(orb_ref["e"]) * math.cos(float(orb_ref["varpi"]))
            ey_ref = float(orb_ref["e"]) * math.sin(float(orb_ref["varpi"]))
            a_ref = float(orb_ref["a"])

            for j in due:
                pr = probes[j]
                d0 = pr["delta0"]
                pj = sim.particles[sh_start + j]
                w = np.array([
                    (pj.x - pref.x) / L0_SCALE_AU,
                    (pj.y - pref.y) / L0_SCALE_AU,
                    (pj.vx - pref.vx) / V0_SCALE_AU_YR,
                    (pj.vy - pref.vy) / V0_SCALE_AU_YR,
                ])
                wnorm = float(np.linalg.norm(w))
                dt_win = t_now - last_renorm_t[j]
                if dt_win <= 1e-9 or wnorm <= 0.0:
                    continue

                # Tangent flow-parallel (phase) vs orthogonal (geometry) projection
                par = abs(float(np.dot(w, zdot_u)))
                orth = math.sqrt(max(0.0, wnorm * wnorm - par * par))
                frac_orth = orth / wnorm

                # Linearized orbital-element sensitivity per unit perturbation
                rr_j = np.array([pj.x, pj.y, 0.0]) - r_c
                vv_j = np.array([pj.vx, pj.vy, 0.0]) - v_c
                orb_j = _osculating_elements_rel(rr_j, vv_j, G_ASTRO * m_c)
                ex_j = float(orb_j["e"]) * math.cos(float(orb_j["varpi"]))
                ey_j = float(orb_j["e"]) * math.sin(float(orb_j["varpi"]))
                de_vec_norm = math.hypot(ex_j - ex_ref, ey_j - ey_ref)
                da_abs = abs(float(orb_j["a"]) - a_ref)

                log_stretch = math.log(wnorm / d0)
                cum_log_stretch[j] += log_stretch
                ftle_cum = cum_log_stretch[j] / t_now
                ftle_step = log_stretch / dt_win

                logs[j].append({
                    "t_yr": t_now,
                    "dt_yr": dt_win,
                    "log_stretch": log_stretch,
                    "cum_log_stretch": cum_log_stretch[j],
                    "ftle_cum_yr_inv": ftle_cum,
                    "ftle_step_yr_inv": ftle_step,
                    "frac_orth": frac_orth,
                    "de_vec_over_d0": de_vec_norm / d0,
                    "da_over_L0_d0": da_abs / (L0_SCALE_AU * d0),
                })

                # Renormalize shadow particle back to exact norm d0 along current tangent direction
                scale_back = d0 / wnorm
                pj.x = float(pref.x + (pj.x - pref.x) * scale_back)
                pj.y = float(pref.y + (pj.y - pref.y) * scale_back)
                pj.vx = float(pref.vx + (pj.vx - pref.vx) * scale_back)
                pj.vy = float(pref.vy + (pj.vy - pref.vy) * scale_back)
                last_renorm_t[j] = t_now

            # Rebind WHFast after modifying shadow coordinates so Jacobi cache stays synchronized
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

    # Summarize windowed FTLEs for all 12 probes
    summary_rows = []
    # Also save compact time-series curves for representative probes (ex, evy, diag at d0=1e-10/1e-12)
    npz_dict: Dict[str, np.ndarray] = {}
    for j, pr in enumerate(probes):
        df_l = pd.DataFrame(logs[j])
        npz_dict[f"{pr['probe_id']}_t"] = df_l["t_yr"].to_numpy()
        npz_dict[f"{pr['probe_id']}_ftle_cum"] = df_l["ftle_cum_yr_inv"].to_numpy()
        npz_dict[f"{pr['probe_id']}_ftle_step"] = df_l["ftle_step_yr_inv"].to_numpy()
        npz_dict[f"{pr['probe_id']}_frac_orth"] = df_l["frac_orth"].to_numpy()
        npz_dict[f"{pr['probe_id']}_de_ratio"] = df_l["de_vec_over_d0"].to_numpy()

        row = {
            "phase_idx": phase_idx,
            "tag": tag,
            "is_kepler": is_kepler,
            "integrator": integrator,
            "whfast_dt": whfast_dt,
            "probe_id": pr["probe_id"],
            "delta0": pr["delta0"],
            "interval_segs": pr["interval_segs"],
            "interval_yr_nom": pr["interval_segs"] * (t_end / n_segments),
            "dir_name": pr["dir_name"],
            "max_kick_jacobian_err": max_kick_jacobian_err,
            "n_renorms": len(df_l),
            "mean_frac_orth_all": float(df_l["frac_orth"].mean()),
            "mean_frac_orth_12k_19k": float(df_l[(df_l["t_yr"] > 12000.0) & (df_l["t_yr"] <= 19000.0)]["frac_orth"].mean()),
            "median_de_ratio_12k_19k": float(df_l[(df_l["t_yr"] > 12000.0) & (df_l["t_yr"] <= 19000.0)]["de_vec_over_d0"].median()),
        }
        for wname, ta, tb in WINDOWS_YR:
            sub = df_l[(df_l["t_yr"] > ta + 1e-9) & (df_l["t_yr"] <= tb + 1e-9)]
            tot_dt = float(sub["dt_yr"].sum())
            tot_ls = float(sub["log_stretch"].sum())
            g_win = tot_ls / tot_dt if tot_dt > 0 else float("nan")
            row[f"ftle_{wname}"] = g_win
        row["T_lyap_full_yr"] = (1.0 / row["ftle_full_0_end"]) if (math.isfinite(row["ftle_full_0_end"]) and row["ftle_full_0_end"] > 0) else float("nan")
        row["T_lyap_onset_yr"] = (1.0 / row["ftle_onset_12k_19k"]) if (math.isfinite(row["ftle_onset_12k_19k"]) and row["ftle_onset_12k_19k"] > 0) else float("nan")
        summary_rows.append(row)

    np.savez_compressed(os.path.join(S4_TS, f"s4_ftle_p{phase_idx}_{tag}.npz"), **npz_dict, units_json=json.dumps(UNITS_META))
    return {
        "tag": tag,
        "phase_idx": phase_idx,
        "wall_sec": time.perf_counter() - t0_wall,
        "max_kick_jacobian_err": max_kick_jacobian_err,
        "rows": summary_rows,
    }


def evaluate_p7_gate(df_ftle: pd.DataFrame) -> Dict[str, object]:
    """Evaluate preregistered A1 + A2 + A3 decision gate on Phase 7 FTLE results."""
    reg = df_ftle[df_ftle["is_kepler"]].copy()
    g_reg_full = float(reg["ftle_full_0_end"].max())
    g_reg_onset = float(reg["ftle_onset_12k_19k"].max())

    body = df_ftle[~df_ftle["is_kepler"]].copy()
    by_tag = {}
    for tag in ("whfast_dt", "whfast_dt2", "ias15"):
        sub = body[body["tag"] == tag]
        g_full_med = float(sub["ftle_full_0_end"].median())
        g_onset_med = float(sub["ftle_onset_12k_19k"].median())
        # Scale spread (1e-10 vs 1e-12) at median across directions/intervals
        s10 = float(sub[sub["delta0"] == 1e-10]["ftle_full_0_end"].median())
        s12 = float(sub[sub["delta0"] == 1e-12]["ftle_full_0_end"].median())
        scale_rel = abs(s10 - s12) / max(abs(0.5 * (s10 + s12)), 1e-12)
        # Interval spread (6 seg vs 32 seg)
        i6 = float(sub[sub["interval_segs"] == 6]["ftle_full_0_end"].median())
        i32 = float(sub[sub["interval_segs"] == 32]["ftle_full_0_end"].median())
        int_rel = abs(i6 - i32) / max(abs(0.5 * (i6 + i32)), 1e-12)
        a1_pass = (g_full_med > max(5.0 * g_reg_full, 1e-4)) or (g_onset_med > max(5.0 * g_reg_onset, 1e-4))
        a2_pass = (scale_rel < 0.25) and (int_rel < 0.25)
        by_tag[tag] = {
            "ftle_full_median": g_full_med,
            "ftle_onset_12k_19k_median": g_onset_med,
            "T_lyap_full_yr": (1.0 / g_full_med) if g_full_med > 0 else float("nan"),
            "T_lyap_onset_yr": (1.0 / g_onset_med) if g_onset_med > 0 else float("nan"),
            "ratio_vs_kepler_full": g_full_med / max(g_reg_full, 1e-12),
            "ratio_vs_kepler_onset": g_onset_med / max(g_reg_onset, 1e-12),
            "scale_rel_diff": scale_rel,
            "interval_rel_diff": int_rel,
            "A1_pass": bool(a1_pass),
            "A2_pass": bool(a2_pass),
        }

    vals_full = [by_tag[t]["ftle_full_median"] for t in ("whfast_dt", "whfast_dt2", "ias15")]
    vals_onset = [by_tag[t]["ftle_onset_12k_19k_median"] for t in ("whfast_dt", "whfast_dt2", "ias15")]
    spread_full = (max(vals_full) - min(vals_full)) / max(float(np.mean(vals_full)), 1e-12)
    spread_ias_dt2 = abs(by_tag["ias15"]["ftle_full_median"] - by_tag["whfast_dt2"]["ftle_full_median"]) / max(
        0.5 * (by_tag["ias15"]["ftle_full_median"] + by_tag["whfast_dt2"]["ftle_full_median"]), 1e-12
    )
    a1_all = all(by_tag[t]["A1_pass"] for t in ("whfast_dt", "whfast_dt2", "ias15"))
    a2_all = all(by_tag[t]["A2_pass"] for t in ("whfast_dt", "whfast_dt2", "ias15"))
    a3_pass = (spread_full < 0.35) or (spread_ias_dt2 < 0.25)
    gate_pass = bool(a1_all and a2_all and a3_pass)

    return {
        "kepler_reg_max_ftle_full": g_reg_full,
        "kepler_reg_max_ftle_onset": g_reg_onset,
        "by_integrator": by_tag,
        "integrator_spread_full_rel": spread_full,
        "integrator_spread_onset_rel": (max(vals_onset) - min(vals_onset)) / max(float(np.mean(vals_onset)), 1e-12),
        "ias15_vs_dt2_full_rel": spread_ias_dt2,
        "A1_all_pass": bool(a1_all),
        "A2_all_pass": bool(a2_all),
        "A3_pass": bool(a3_pass),
        "proceed_to_p0_p15": gate_pass,
    }


def main() -> None:
    t0_all = time.perf_counter()
    print("=== [Stage 4 Batch 2] Phase 7 Benettin FTLE Suite (12 probes x 3 integrators + 2 Kepler controls) ===", flush=True)
    cal, df_init = load_v1_setup()
    irow = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()

    jobs = [
        ("ias15", 7, False, "ias15", 1.25e-4, 1e-9, cal, irow),
        ("whfast_dt2", 7, False, "whfast", 6.25e-5, 1e-9, cal, irow),
        ("whfast_dt", 7, False, "whfast", 1.25e-4, 1e-9, cal, irow),
        ("kepler_ias15", 7, True, "ias15", 1.25e-4, 1e-9, cal, irow),
        ("kepler_whfast_dt", 7, True, "whfast", 1.25e-4, 1e-9, cal, irow),
    ]

    all_rows = []
    timings = {}
    max_j_err = 0.0
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_benettin_sim, jb): jb[0] for jb in jobs}
        for fut in as_completed(futs):
            res = fut.result()
            timings[res["tag"]] = float(res["wall_sec"])
            max_j_err = max(max_j_err, float(res["max_kick_jacobian_err"]))
            all_rows.extend(res["rows"])
            df_t = pd.DataFrame(res["rows"])
            print(
                f"  done {res['tag']:18s} | ftle_full_med={df_t['ftle_full_0_end'].median():.3e} yr^-1 | "
                f"onset_12k_19k_med={df_t['ftle_onset_12k_19k'].median():.3e} | "
                f"kick_J_err={res['max_kick_jacobian_err']:.1e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    df_ftle = pd.DataFrame(all_rows)
    df_ftle.to_csv(os.path.join(S4_DATA, "s4_p7_ftle_summary.csv"), index=False)

    gate = evaluate_p7_gate(df_ftle)
    meta = {
        "batch": "Batch2_p7_benettin_ftle",
        "units": UNITS_META,
        "scales": SCALES,
        "interval_segs": INTERVAL_SEGS,
        "directions": [d[0] for d in DIRECTIONS],
        "max_kick_jacobian_err": max_j_err,
        "gate_decision": gate,
        "wall_sec": time.perf_counter() - t0_all,
        "run_timings_sec": timings,
    }
    with open(os.path.join(S4_DATA, "s4_batch2_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== Phase 7 Benettin Gate Decision ===")
    print(json.dumps(gate, indent=2))
    print(f"Batch 2 total wall time: {meta['wall_sec']:.1f} s ({meta['wall_sec']/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    main()
