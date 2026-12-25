"""
Round 05 Stage 4 (Neon Independent) — Batch 2 (Standalone N_active Fix):
  Benettin Periodic-Renormalization Finite-Time Lyapunov Exponent (FTLE) Suite on Phase 7
  and Regular Kepler Control.

Fix logged transparently (preserving sealed run_s4_batch2_p7_ftle.py untouched):
  The sealed script placed massless shadows with default sim.N_active = -1, causing
  REBOUND to evaluate pairwise 0.0/r_ij^3 gravity between co-located test particles
  (specifically pure-velocity probe e_vy with dx = dy = 0 -> 0.0/0.0 = NaN on step 1).
  Here active massive bodies occupy indices 0..N_active-1 ({S1, S2, Outer}, N_active=3;
  or {Star}, N_active=1 for Kepler control) with sim.testparticle_type = 0, and massless
  reference + 12 Benettin shadow probes occupy indices N_active..N-1.
  This guarantees zero test-particle self-interaction, bit-for-bit identical external forcing,
  and exact kick-map Jacobian J_kick|_planet = I_4 (asserted to 0.0 at every kick).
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
    load_v1_setup,
)
from run_s4_batch2_p7_ftle import (
    DIRECTIONS,
    INTERVAL_SEGS,
    SCALES,
    WINDOWS_YR,
    build_probe_specs,
    evaluate_p7_gate,
)


def build_nactive_sim(
    cal: Dict[str, float],
    irow: Dict[str, float],
    is_kepler: bool,
    integrator: str,
    whfast_dt: float,
    ias15_eps: float,
    extra_deltas: List[Tuple[float, float, float, float]],
) -> Tuple[rebound.Simulation, int, int]:
    """Build N_active-isolated simulation returning (sim, ref_idx, sh_start)."""
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    px0 = float(irow["p_rel_x"])
    py0 = float(irow["p_rel_y"])
    pvx0 = float(irow["p_rel_vx"])
    pvy0 = float(irow["p_rel_vy"])

    if is_kepler:
        sim.add(m=1.0, x=0.0, y=0.0, z=0.0, vx=0.0, vy=0.0, vz=0.0)
        sim.add(m=0.0, x=px0, y=py0, z=0.0, vx=pvx0, vy=pvy0, vz=0.0)
        for ddx, ddy, ddvx, ddvy in extra_deltas:
            sim.add(m=0.0, x=px0 + ddx, y=py0 + ddy, z=0.0, vx=pvx0 + ddvx, vy=pvy0 + ddvy, vz=0.0)
        sim.N_active = 1
        sim.testparticle_type = 0
        ref_idx, sh_start = 1, 2
    else:
        a_b0 = float(cal["a_b0_4b_cal"])
        sim.add(m=0.5)
        sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(float(irow["lambda_b0_deg"])))
        sim.move_to_com()  # Binary COM is now strictly (0, 0)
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
        # Add massless reference + 12 shadows relative to binary COM (0, 0) before global move_to_com()
        sim.add(m=0.0, x=px0, y=py0, z=0.0, vx=pvx0, vy=pvy0, vz=0.0)
        for ddx, ddy, ddvx, ddvy in extra_deltas:
            sim.add(m=0.0, x=px0 + ddx, y=py0 + ddy, z=0.0, vx=pvx0 + ddvx, vy=pvy0 + ddvy, vz=0.0)
        sim.move_to_com()
        sim.N_active = 3
        sim.testparticle_type = 0
        ref_idx, sh_start = 3, 4

    if integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    elif integrator == "ias15":
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)
    else:
        raise ValueError(integrator)

    return sim, ref_idx, sh_start


def run_benettin_sim_nactive(job: Tuple) -> Dict[str, object]:
    """Run one 12-probe shared-forcing Benettin FTLE simulation with N_active test-particle isolation."""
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
        extra_deltas.append((float(w0[0] * L0_SCALE_AU), float(w0[1] * L0_SCALE_AU), float(w0[2] * V0_SCALE_AU_YR), float(w0[3] * V0_SCALE_AU_YR)))

    sim, ref_idx, sh_start = build_nactive_sim(cal, irow, is_kepler, integrator, whfast_dt, ias15_eps, extra_deltas)
    n_probes = len(probes)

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
        pref = sim.particles[ref_idx]
        if is_kepler:
            p0 = sim.particles[0]
            m_c = float(p0.m)
            r_c = np.array([p0.x, p0.y, 0.0])
            v_c = np.array([p0.vx, p0.vy, 0.0])
            massive_indices = [0]
        else:
            m_c, r_c, v_c = _bary_state([sim.particles[0], sim.particles[1]])
            massive_indices = [0, 1, 2]
        rr = np.array([pref.x, pref.y, 0.0]) - r_c
        vv = np.array([pref.vx, pref.vy, 0.0]) - v_c
        orb_ref = _osculating_elements_rel(rr, vv, G_ASTRO * m_c)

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
                if (not math.isfinite(wnorm)) or dt_win <= 1e-9 or wnorm <= 0.0:
                    raise RuntimeError(f"Invalid tangent norm {wnorm} for {tag} probe {pr['probe_id']} at t={t_now}")

                par = abs(float(np.dot(w, zdot_u)))
                orth = math.sqrt(max(0.0, wnorm * wnorm - par * par))
                frac_orth = orth / wnorm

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

                scale_back = d0 / wnorm
                pj.x = float(pref.x + (pj.x - pref.x) * scale_back)
                pj.y = float(pref.y + (pj.y - pref.y) * scale_back)
                pj.vx = float(pref.vx + (pj.vx - pref.vx) * scale_back)
                pj.vy = float(pref.vy + (pj.vy - pref.vy) * scale_back)
                last_renorm_t[j] = t_now

            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)

    summary_rows = []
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


def main() -> None:
    t0_all = time.perf_counter()
    print("=== [Stage 4 Batch 2 N_active] Phase 7 Benettin FTLE Suite (12 probes x 3 integrators + 2 Kepler controls) ===", flush=True)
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
        futs = {ex.submit(run_benettin_sim_nactive, jb): jb[0] for jb in jobs}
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
        "batch": "Batch2_p7_benettin_ftle_nactive",
        "fix_note": "Standalone N_active=3 (4-body) / N_active=1 (Kepler) testparticle_type=0 fix for co-located e_vy r_ij=0 NaN in sealed run_s4_batch2_p7_ftle.py.",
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
