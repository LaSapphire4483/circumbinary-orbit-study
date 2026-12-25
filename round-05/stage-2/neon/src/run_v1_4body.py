"""
Round 05 Stage 2 (Neon Independent) — Step 2 of V1 (4.0 AU):
  Reads exact sealed initial states from v1_16phase_initial_states.csv (sealed BEFORE running M4!).
  Modes:
    --mode main  : Run M4_4body_direct (WHFast dt=1.25e-4, n_out=500) on all 16 phases (0..15).
    --mode conv  : Run IAS15 (eps=1e-9, n_out=2000) on p=0, and whfast_dt_half (dt=6.25e-5)
                   + cadence_4x (n_out=2000) on p=0, 7, 15.
    --mode score : Combine sealed ODE predictions with M4 & convergence results, scoring
                   original P-R5-5 verbatim AND additional Stage 2 criteria separately.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List

import numpy as np
import pandas as pd
import rebound

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_r5s2 import (  # noqa: E402
    G_ASTRO,
    PREREG_S2_VERSION,
    S2_DATA,
    S2_TS,
    SEED_V1,
    _apply_binary_homothety,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    classify_evection_r4,
    compute_unpadded_sm_efinal,
    compute_unwrapped_theta_deg,
    evection_reference_scales,
    exact_mcnemar_pvalue,
    extract_cartesian_dict,
    wilson_ci,
)


def run_v1_4body_from_sealed_state(
    cal: Dict[str, float],
    irow: Dict[str, float],
    integrator: str = "whfast",
    whfast_dt: float = 1.25e-4,
    ias15_eps: float = 1e-9,
    n_out: int = 500,
) -> Dict[str, object]:
    """Integrate V1 4-body system starting from the exact sealed Cartesian state in v1_16phase_initial_states.csv."""
    t0_wall = time.perf_counter()
    a_b0 = float(cal["a_b0_4b_cal"])
    a_p0 = float(cal["a_p_res"])
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    kick_dt_yr = max(10.0, t_end / 1200.0)

    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(float(irow["lambda_b0_deg"])))
    sim.move_to_com()
    sim.add(
        m=0.0,
        x=float(irow["p_rel_x"]),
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

    # Verify exact reproduction of sealed barycentric Cartesian coordinates
    cart_check = extract_cartesian_dict(sim)
    max_cart_diff = max(abs(cart_check[k] - float(irow[k])) for k in cart_check)
    if max_cart_diff > 1e-12:
        raise RuntimeError(f"Initial Cartesian mismatch {max_cart_diff:.3e} on phase {irow['phase_idx']}")

    if integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    elif integrator == "ias15":
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)
    else:
        raise ValueError(integrator)

    t_grid = np.linspace(0.0, t_end, n_out + 1)
    t_rec = np.empty(n_out + 1)
    X_rec = np.empty(n_out + 1)
    Y_rec = np.empty(n_out + 1)
    e_rec = np.empty(n_out + 1)
    ap_rec = np.empty(n_out + 1)
    rp_rec = np.empty(n_out + 1)
    ab_rec = np.empty(n_out + 1)
    h_rec = np.empty(n_out + 1)
    lam_b_rec = np.empty(n_out + 1)
    lam_p_rec = np.empty(n_out + 1)
    varpi_p_rec = np.empty(n_out + 1)
    lam_out_rec = np.empty(n_out + 1)

    r_min_star = float("inf")
    disrupted = False
    reason = ""
    actual_n = 0

    def record(idx: int) -> bool:
        nonlocal r_min_star, reason
        p0, p1, pp, pout = sim.particles[0], sim.particles[1], sim.particles[2], sim.particles[3]
        m_c, r_c, v_c = _bary_state([p0, p1])
        orb_b = _osculating_elements_rel(
            np.array([p1.x - p0.x, p1.y - p0.y, 0.0]),
            np.array([p1.vx - p0.vx, p1.vy - p0.vy, 0.0]),
            G_ASTRO * 1.0,
        )
        ab = float(orb_b["a"])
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

        d_star = min(math.hypot(pp.x - p0.x, pp.y - p0.y), math.hypot(pp.x - p1.x, pp.y - p1.y))
        r_min_star = min(r_min_star, d_star)

        t_rec[idx] = sim.t
        X_rec[idx] = ep * math.cos(th1)
        Y_rec[idx] = ep * math.sin(th1)
        e_rec[idx] = ep
        ap_rec[idx] = ap
        rp_rec[idx] = float(orb_p["r"])
        ab_rec[idx] = ab
        h_rec[idx] = float(rr[0] * vv[1] - rr[1] * vv[0])
        lam_b_rec[idx] = float(orb_b["lam"])
        lam_p_rec[idx] = float(orb_p["lam"])
        varpi_p_rec[idx] = wp
        lam_out_rec[idx] = lo

        if not math.isfinite(ep):
            reason = "nonfinite_e"
            return True
        if ep >= 0.90:
            reason = "e>=0.90"
            return True
        if ap <= 0.0:
            reason = "ap<=0"
            return True
        if ap > 5.0 * a_p0:
            reason = "ap>5ap0"
            return True
        if ap * (1.0 - ep) < 1.2 * ab:
            reason = "q<1.2ab"
            return True
        return False

    disrupted = record(0)
    actual_n = 1
    t_now = 0.0
    for k in range(1, n_out + 1):
        if disrupted:
            break
        t_target = float(t_grid[k])
        dt_seg = t_target - t_now
        n_sub = max(1, int(math.ceil(dt_seg / kick_dt_yr)))
        dt_sub = dt_seg / n_sub
        for _ in range(n_sub):
            t_prev = t_now
            t_aim = t_now + dt_sub
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)
            try:
                sim.integrate(t_aim, exact_finish_time=0 if integrator == "whfast" else 1)
            except Exception as exc:
                disrupted = True
                reason = f"integrator_err:{exc}"
                break
            t_now = sim.t
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            if integrator == "whfast":
                _rebind_whfast(sim, whfast_dt)
            p0, p1, pp = sim.particles[0], sim.particles[1], sim.particles[2]
            r_min_star = min(r_min_star, min(math.hypot(pp.x - p0.x, pp.y - p0.y), math.hypot(pp.x - p1.x, pp.y - p1.y)))
        if not disrupted:
            disrupted = record(k)
            actual_n = k + 1

    t_out = t_rec[:actual_n]
    X_out = X_rec[:actual_n]
    Y_out = Y_rec[:actual_n]
    common_ok = bool((not disrupted) and abs(float(t_out[-1]) - t_end) <= 0.01 * t_end)
    return {
        "t_yr": t_out,
        "X": X_out,
        "Y": Y_out,
        "e": e_rec[:actual_n],
        "a_p": ap_rec[:actual_n],
        "r_p": rp_rec[:actual_n],
        "a_b": ab_rec[:actual_n],
        "h_spec": h_rec[:actual_n],
        "lam_b": lam_b_rec[:actual_n],
        "lam_p": lam_p_rec[:actual_n],
        "varpi_p": varpi_p_rec[:actual_n],
        "lam_out": lam_out_rec[:actual_n],
        "theta_unw_deg": compute_unwrapped_theta_deg(X_out, Y_out),
        "r_min_star": float(r_min_star),
        "disrupted": bool(disrupted),
        "disrupt_reason": reason,
        "t_final": float(t_out[-1]),
        "common_endpoint_reached": common_ok,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def _worker_4body(job: Dict[str, object]) -> Dict[str, object]:
    cal = job["cal"]
    irow = job["irow"]
    variant = str(job["variant"])
    pidx = int(irow["phase_idx"])
    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)

    if variant == "M4_4body_direct":
        integrator, wdt, n_out, sm_pts = "whfast", 1.25e-4, 500, 5
        ts_name = f"v1_M4_p{pidx}.npz"
    elif variant == "whfast_dt_half":
        integrator, wdt, n_out, sm_pts = "whfast", 6.25e-5, 500, 5
        ts_name = f"v1_conv_p{pidx}_{variant}.npz"
    elif variant == "cadence_4x":
        integrator, wdt, n_out, sm_pts = "whfast", 1.25e-4, 2000, 15
        ts_name = f"v1_conv_p{pidx}_{variant}.npz"
    elif variant == "ias15_eps1e9":
        integrator, wdt, n_out, sm_pts = "ias15", 1.25e-4, 2000, 15
        ts_name = f"v1_conv_p{pidx}_{variant}.npz"
    else:
        raise ValueError(variant)

    sol = run_v1_4body_from_sealed_state(
        cal=cal,
        irow=irow,
        integrator=integrator,
        whfast_dt=wdt,
        ias15_eps=1e-9,
        n_out=n_out,
    )
    ab_eff = 0.10 * ((sol["a_b"] / float(cal["ab_res_4b_mean"])) ** (float(cal["dlnw_dlnab_4b"]) / 2.0))
    cl = classify_evection_r4(
        sol["t_yr"],
        sol["X"],
        sol["Y"],
        ab_eff,
        sc,
        float(cal["t_in"]),
        float(cal["t_res"]),
        disrupted_flag=bool(sol["disrupted"]),
        smooth_window_pts=1,
    )
    cl_sm = classify_evection_r4(
        sol["t_yr"],
        sol["X"],
        sol["Y"],
        ab_eff,
        sc,
        float(cal["t_in"]),
        float(cal["t_res"]),
        disrupted_flag=bool(sol["disrupted"]),
        smooth_window_pts=sm_pts,
    )
    e_fin_sm_unpad = compute_unpadded_sm_efinal(sol["X"], sol["Y"], window_pts=sm_pts)

    np.savez_compressed(
        os.path.join(S2_TS, ts_name),
        t_yr=sol["t_yr"],
        X=sol["X"],
        Y=sol["Y"],
        e=sol["e"],
        a_p=sol["a_p"],
        r_p=sol["r_p"],
        a_b=sol["a_b"],
        h_spec=sol["h_spec"],
        theta_unw_deg=sol["theta_unw_deg"],
        lam_b=sol["lam_b"],
        lam_p=sol["lam_p"],
        varpi_p=sol["varpi_p"],
        lam_out=sol["lam_out"],
    )

    return {
        "system_label": "V1_aout4p0_A6_e050",
        "a_out": 4.0,
        "phase_idx": pidx,
        "theta0_deg": float(irow["theta0_deg"]),
        "lambda_out0_deg": float(irow["lambda_out0_deg"]),
        "lambda_b0_deg": float(irow["lambda_b0_deg"]),
        "M_p0_deg": float(irow["M_p0_deg"]),
        "model": variant,
        "model_role": "primary_4body" if variant == "M4_4body_direct" else "convergence_check",
        "integrator": integrator,
        "whfast_dt": wdt if integrator == "whfast" else float("nan"),
        "n_out": n_out,
        "sm_pts": sm_pts,
        "outcome": cl["outcome"],
        "outcome_sm5": cl_sm["outcome"],
        "ever_captured": bool(cl["ever_captured"]),
        "sustained_capture": bool(cl["sustained_capture"]),
        "temporary_capture": bool(cl["temporary_capture"]),
        "disrupted": bool(sol["disrupted"] or cl["outcome"] == "disruption"),
        "disrupt_reason": str(sol["disrupt_reason"]),
        "indeterminate": bool(cl["outcome"] == "indeterminate"),
        "sol_success": not str(sol["disrupt_reason"]).startswith("integrator_err"),
        "t_final": float(sol["t_final"]),
        "common_endpoint_reached": bool(sol["common_endpoint_reached"] and cl["outcome"] != "indeterminate"),
        "e_in": float(cl["e_in"]),
        "e_growth": float(cl["e_max"] - float(cal["e0"])),
        "e_max": float(cl["e_max"]),
        "e_final": float(cl["e_final"]),
        "e_final_sm5_r4": float(cl_sm["e_final"]),
        "e_final_sm_unpadded": float(e_fin_sm_unpad),
        "A_theta_late_deg": float(cl["A_theta_late_deg"]),
        "dtheta_unw_late_deg": float(cl["dtheta_unw_late_deg"]),
        "theta_unw_net_deg": float(sol["theta_unw_deg"][-1] - sol["theta_unw_deg"][0]),
        "r_min_star_au": float(sol["r_min_star"]),
        "wall_sec": float(sol["wall_sec"]),
    }


def score_v1() -> None:
    """Score original P-R5-5 verbatim AND additional Stage 2 criteria separately."""
    df_ode = pd.read_csv(os.path.join(S2_DATA, "v1_ode_predictions.csv"))
    df_m4 = pd.read_csv(os.path.join(S2_DATA, "v1_4body_16phase.csv"))
    conv_path = os.path.join(S2_DATA, "v1_convergence.csv")
    df_conv = pd.read_csv(conv_path) if os.path.exists(conv_path) else pd.DataFrame()

    # Combine unified comparison table
    common_cols = [
        "system_label", "a_out", "phase_idx", "theta0_deg", "lambda_out0_deg", "lambda_b0_deg", "M_p0_deg",
        "model", "model_role", "outcome", "outcome_sm5", "ever_captured", "sustained_capture",
        "temporary_capture", "disrupted", "indeterminate", "t_final", "common_endpoint_reached",
        "e_in", "e_growth", "e_max", "e_final", "e_final_sm5_r4", "e_final_sm_unpadded",
        "A_theta_late_deg", "dtheta_unw_late_deg", "theta_unw_net_deg", "wall_sec",
    ]
    df_all = pd.concat([df_ode[common_cols], df_m4[common_cols]], ignore_index=True)
    df_all = df_all.sort_values(["model", "phase_idx"]).reset_index(drop=True)
    df_all.to_csv(os.path.join(S2_DATA, "v1_full_comparison.csv"), index=False)

    m4 = df_m4.set_index("phase_idx").sort_index()
    summary_rows = []
    paired_details: Dict[str, object] = {}

    for mname in ["M0_emp1D_r4", "M2_emp2D_nonsep", "M1_emp1D_unclamped", "M_quad_ode", "M4_4body_direct"]:
        g = df_all[df_all["model"] == mname].set_index("phase_idx").sort_index()
        N = len(g)
        ns = int(g["sustained_capture"].sum())
        nt = int(g["temporary_capture"].sum())
        npas = int((g["outcome"] == "passage").sum())
        nd = int(g["disrupted"].sum())
        ni = int(g["indeterminate"].sum())
        nunrun = 16 - N
        nev = int(g["ever_captured"].sum())
        n_comp = int(g["common_endpoint_reached"].sum())
        ps, lo, hi = wilson_ci(ns, 16)
        bound_lo = ns / 16.0
        bound_hi = (ns + ni + nunrun) / 16.0

        # Strict common-endpoint rule: NEVER replace missing common endpoint with early-stop value
        e_fin_full16 = float(g["e_final"].mean()) if (N == 16 and n_comp == 16) else float("nan")
        e_fin_comp = float(g[g["common_endpoint_reached"]]["e_final"].mean()) if n_comp > 0 else float("nan")
        e_fin_sm_comp = float(g[g["common_endpoint_reached"]]["e_final_sm_unpadded"].mean()) if n_comp > 0 else float("nan")

        if mname != "M4_4body_direct":
            c_m = g["sustained_capture"].astype(bool)
            c_4 = m4["sustained_capture"].astype(bool)
            missed_ids = [int(i) for i in m4.index if c_4.loc[i] and not c_m.loc[i]]
            false_ids = [int(i) for i in m4.index if (not c_4.loc[i]) and c_m.loc[i]]
            agree_n = int((c_m == c_4).sum())
            p_mcn = exact_mcnemar_pvalue(len(missed_ids), len(false_ids))

            # Common-endpoint comparable pairs
            both_comp = g["common_endpoint_reached"].astype(bool) & m4["common_endpoint_reached"].astype(bool)
            n_pair_comp = int(both_comp.sum())
            mae_comp = float(np.mean(np.abs(g.loc[both_comp, "e_final"] - m4.loc[both_comp, "e_final"]))) if n_pair_comp > 0 else float("nan")
            mae_sm_comp = float(np.mean(np.abs(g.loc[both_comp, "e_final_sm_unpadded"] - m4.loc[both_comp, "e_final_sm_unpadded"]))) if n_pair_comp > 0 else float("nan")
            paired_details[mname] = {
                "agree_n": agree_n,
                "missed_capture_ids": missed_ids,
                "false_capture_ids": false_ids,
                "n_pair_common_endpoint": n_pair_comp,
                "paired_mae_common_endpoint": mae_comp,
                "paired_mae_sm_common_endpoint": mae_sm_comp,
                "mcnemar_p": p_mcn,
            }
        else:
            agree_n, n_pair_comp = 16, n_comp
            mae_comp, mae_sm_comp, p_mcn = 0.0, 0.0, float("nan")
            missed_ids, false_ids = [], []

        summary_rows.append({
            "model": mname,
            "model_role": str(g["model_role"].iloc[0]),
            "N_started": 16,
            "N_run": N,
            "n_unrun": nunrun,
            "n_ever": nev,
            "n_sust": ns,
            "n_temp": nt,
            "n_pass": npas,
            "n_dis": nd,
            "n_indet": ni,
            "n_common_endpoint": n_comp,
            "P_sust": ps,
            "P_sust_wilson_lo": lo,
            "P_sust_wilson_hi": hi,
            "P_sust_worst_lo": bound_lo,
            "P_sust_worst_hi": bound_hi,
            "e_final_mean_full16": e_fin_full16,
            "e_final_mean_common_only": e_fin_comp,
            "e_final_sm_mean_common_only": e_fin_sm_comp,
            "agree_vs_M4": agree_n,
            "n_missed_vs_M4": len(missed_ids),
            "n_false_vs_M4": len(false_ids),
            "n_pair_common_endpoint": n_pair_comp,
            "paired_mae_common": mae_comp,
            "paired_mae_sm_common": mae_sm_comp,
            "mcnemar_p_vs_M4": p_mcn,
        })

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(os.path.join(S2_DATA, "v1_summary_table.csv"), index=False)

    # Evaluate verbatim P-R5-5 criteria
    s_m0 = df_sum[df_sum["model"] == "M0_emp1D_r4"].iloc[0]
    s_m2 = df_sum[df_sum["model"] == "M2_emp2D_nonsep"].iloc[0]
    s_m4 = df_sum[df_sum["model"] == "M4_4body_direct"].iloc[0]

    # P-R5-5a: M0 point 0/16, tol <= 1/16
    if s_m0["n_unrun"] > 0:
        v_5a = "Unevaluable"
    elif s_m0["n_sust"] <= 1 and s_m0["P_sust_worst_hi"] <= 1.0 / 16.0 + 1e-12:
        v_5a = "Pass"
    elif s_m0["n_sust"] <= 1:
        v_5a = "Partial_or_Inconclusive"
    else:
        v_5a = "Falsified"

    # P-R5-5b: |P_sust(M2) - P_sust(M4)| <= 0.25 AND overlapping 95% Wilson CI
    dp_sust = abs(float(s_m2["P_sust"]) - float(s_m4["P_sust"]))
    ci_overlap = (float(s_m2["P_sust_wilson_lo"]) <= float(s_m4["P_sust_wilson_hi"])) and (
        float(s_m4["P_sust_wilson_lo"]) <= float(s_m2["P_sust_wilson_hi"])
    )
    if s_m2["n_unrun"] > 0 or s_m4["n_unrun"] > 0:
        v_5b = "Unevaluable"
    elif dp_sust <= 0.25 + 1e-12 and ci_overlap:
        v_5b = "Pass"
    elif dp_sust > 0.35 + 1e-12 and (not ci_overlap):
        v_5b = "Falsified"
    else:
        v_5b = "Partial_or_Inconclusive"

    # P-R5-5c: |mean(e_final M2) - mean(e_final M4)| <= 0.04 on full 16 common endpoints
    if int(s_m2["n_common_endpoint"]) < 16 or int(s_m4["n_common_endpoint"]) < 16:
        v_5c = "Unevaluable"
        de_fin_full = float("nan")
    else:
        de_fin_full = abs(float(s_m2["e_final_mean_full16"]) - float(s_m4["e_final_mean_full16"]))
        if de_fin_full <= 0.04 + 1e-12:
            v_5c = "Pass"
        elif de_fin_full <= 0.06 + 1e-12:
            v_5c = "Partial_or_Inconclusive"
        else:
            v_5c = "Falsified"

    # Convergence scoring (S2-V1-2): labels vs endpoints separately!
    conv_checks = []
    if len(df_conv) > 0:
        for _, r in df_conv.iterrows():
            pidx = int(r["phase_idx"])
            ref = m4.loc[pidx]
            label_match_raw = str(r["outcome"]) == str(ref["outcome"])
            label_match_sm = str(r["outcome_sm5"]) == str(ref["outcome_sm5"])
            both_common = bool(r["common_endpoint_reached"]) and bool(ref["common_endpoint_reached"])
            if both_common and float(ref["e_final"]) > 1e-9:
                rel_raw = abs(float(r["e_final"]) - float(ref["e_final"])) / float(ref["e_final"])
                rel_sm = abs(float(r["e_final_sm_unpadded"]) - float(ref["e_final_sm_unpadded"])) / float(ref["e_final_sm_unpadded"])
            else:
                rel_raw, rel_sm = float("nan"), float("nan")
            conv_checks.append({
                "phase_idx": pidx,
                "variant": str(r["model"]),
                "ref_outcome": str(ref["outcome"]),
                "var_outcome": str(r["outcome"]),
                "label_match_raw": label_match_raw,
                "label_match_sm": label_match_sm,
                "both_common_endpoint": both_common,
                "ref_e_final_raw": float(ref["e_final"]),
                "var_e_final_raw": float(r["e_final"]),
                "rel_diff_raw_pct": 100.0 * rel_raw if math.isfinite(rel_raw) else float("nan"),
                "ref_e_final_sm_unpad": float(ref["e_final_sm_unpadded"]),
                "var_e_final_sm_unpad": float(r["e_final_sm_unpadded"]),
                "rel_diff_sm_unpad_pct": 100.0 * rel_sm if math.isfinite(rel_sm) else float("nan"),
            })
        pd.DataFrame(conv_checks).to_csv(os.path.join(S2_DATA, "v1_convergence_comparison.csv"), index=False)

    scoring = {
        "prereg_version": PREREG_S2_VERSION,
        "prior_publicity_disclosure": "Original P-R5-5 was published in Stage 1 commit c137fef prior to Stage 2; V1 (4.0 AU) was never executed prior to Stage 2.",
        "original_P_R5_5": {
            "P_R5_5a_M0_sust": {
                "verdict": v_5a,
                "n_sust": int(s_m0["n_sust"]),
                "P_sust": float(s_m0["P_sust"]),
                "worst_bounds": [float(s_m0["P_sust_worst_lo"]), float(s_m0["P_sust_worst_hi"])],
            },
            "P_R5_5b_M2_vs_M4_P_sust": {
                "verdict": v_5b,
                "M2_n_sust": int(s_m2["n_sust"]),
                "M4_n_sust": int(s_m4["n_sust"]),
                "abs_diff_P_sust": dp_sust,
                "M2_wilson_95": [float(s_m2["P_sust_wilson_lo"]), float(s_m2["P_sust_wilson_hi"])],
                "M4_wilson_95": [float(s_m4["P_sust_wilson_lo"]), float(s_m4["P_sust_wilson_hi"])],
                "wilson_overlap": bool(ci_overlap),
            },
            "P_R5_5c_M2_vs_M4_e_final_full16": {
                "verdict": v_5c,
                "M2_n_common_endpoint": int(s_m2["n_common_endpoint"]),
                "M4_n_common_endpoint": int(s_m4["n_common_endpoint"]),
                "M2_e_final_full16": float(s_m2["e_final_mean_full16"]),
                "M4_e_final_full16": float(s_m4["e_final_mean_full16"]),
                "abs_diff_full16": de_fin_full,
                "common_subset_M2_mean": float(s_m2["e_final_mean_common_only"]),
                "common_subset_M4_mean": float(s_m4["e_final_mean_common_only"]),
            },
        },
        "additional_Stage2_criteria": {
            "paired_details": paired_details,
            "convergence_checks": conv_checks,
            "statistical_disclaimer": "Neither overlapping 95% Wilson intervals nor a large McNemar p-value demonstrates model equivalence.",
        },
    }
    with open(os.path.join(S2_DATA, "v1_scoring_summary.json"), "w") as f:
        json.dump(scoring, f, indent=2)

    print("\n=== V1 (4.0 AU) Full Summary Table ===", flush=True)
    print(
        df_sum[
            ["model", "n_sust", "n_temp", "n_pass", "n_dis", "n_indet", "n_common_endpoint", "P_sust", "e_final_mean_full16", "paired_mae_common", "mcnemar_p_vs_M4"]
        ].to_string(index=False),
        flush=True,
    )
    print("\n=== Verbatim P-R5-5 Verdicts ===", flush=True)
    print(json.dumps(scoring["original_P_R5_5"], indent=2), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["main", "conv", "score"], required=True)
    args = parser.parse_args()

    if args.mode == "score":
        score_v1()
        return

    with open(os.path.join(S2_DATA, "v1_calibration.json")) as f:
        cal = json.load(f)
    df_init = pd.read_csv(os.path.join(S2_DATA, "v1_16phase_initial_states.csv"))

    # Verify RNG order matches SEED_V1
    rng = np.random.default_rng(SEED_V1)
    for pidx in range(16):
        th0 = float(rng.uniform(0.0, 360.0))
        lo0 = float(rng.uniform(0.0, 360.0))
        lb0 = float(rng.uniform(0.0, 360.0))
        mp0 = float(rng.uniform(0.0, 360.0))
        r = df_init[df_init["phase_idx"] == pidx].iloc[0]
        assert abs(th0 - float(r["theta0_deg"])) < 1e-12
        assert abs(lo0 - float(r["lambda_out0_deg"])) < 1e-12
        assert abs(lb0 - float(r["lambda_b0_deg"])) < 1e-12
        assert abs(mp0 - float(r["M_p0_deg"])) < 1e-12

    t0 = time.perf_counter()
    if args.mode == "main":
        out_csv = os.path.join(S2_DATA, "v1_4body_16phase.csv")
        rows = pd.read_csv(out_csv).to_dict("records") if os.path.exists(out_csv) else []
        done = {int(r["phase_idx"]) for r in rows}
        jobs = [
            {"cal": cal, "irow": df_init[df_init["phase_idx"] == pidx].iloc[0].to_dict(), "variant": "M4_4body_direct"}
            for pidx in range(16)
            if pidx not in done
        ]
        print(f"=== [V1-4BODY main] Running {len(jobs)} phases across 4 cores ===", flush=True)
        if jobs:
            with ProcessPoolExecutor(max_workers=4) as ex:
                futs = [ex.submit(_worker_4body, j) for j in jobs]
                for idx, fut in enumerate(as_completed(futs), 1):
                    res = fut.result()
                    rows.append(res)
                    pd.DataFrame(rows).sort_values("phase_idx").to_csv(out_csv, index=False)
                    print(
                        f"  [{len(rows):2d}/16] p={res['phase_idx']:2d} -> {res['outcome']:17s} "
                        f"(sm5={res['outcome_sm5']:17s}) e_fin={res['e_final']:.4f} "
                        f"common={res['common_endpoint_reached']} dis={res['disrupted']} ({res['wall_sec']:.1f}s)",
                        flush=True,
                    )
        wall = time.perf_counter() - t0
        with open(os.path.join(S2_DATA, "v1_4body_main_meta.json"), "w") as f:
            json.dump({"stage": "V1_4BODY_MAIN", "wall_sec": wall, "n_completed": len(rows)}, f, indent=2)
        print(f"V1-4BODY main completed in {wall:.1f}s.", flush=True)

    elif args.mode == "conv":
        out_csv = os.path.join(S2_DATA, "v1_convergence.csv")
        rows = pd.read_csv(out_csv).to_dict("records") if os.path.exists(out_csv) else []
        done = {(int(r["phase_idx"]), str(r["model"])) for r in rows}
        conv_spec = [
            (0, "ias15_eps1e9"),
            (0, "whfast_dt_half"),
            (0, "cadence_4x"),
            (7, "whfast_dt_half"),
            (7, "cadence_4x"),
            (15, "whfast_dt_half"),
            (15, "cadence_4x"),
        ]
        jobs = [
            {"cal": cal, "irow": df_init[df_init["phase_idx"] == pidx].iloc[0].to_dict(), "variant": var}
            for pidx, var in conv_spec
            if (pidx, var) not in done
        ]
        print(f"=== [V1-4BODY conv] Running {len(jobs)} convergence checks across 4 cores ===", flush=True)
        if jobs:
            with ProcessPoolExecutor(max_workers=4) as ex:
                futs = [ex.submit(_worker_4body, j) for j in jobs]
                for idx, fut in enumerate(as_completed(futs), 1):
                    res = fut.result()
                    rows.append(res)
                    pd.DataFrame(rows).sort_values(["phase_idx", "model"]).to_csv(out_csv, index=False)
                    print(
                        f"  [{idx}/{len(jobs)}] p={res['phase_idx']:2d} {res['model']:14s} -> "
                        f"raw={res['outcome']:17s} sm={res['outcome_sm5']:17s} "
                        f"e_fin={res['e_final']:.4f} (sm_unpad={res['e_final_sm_unpadded']:.4f}) "
                        f"({res['wall_sec']:.1f}s)",
                        flush=True,
                    )
        wall = time.perf_counter() - t0
        with open(os.path.join(S2_DATA, "v1_4body_conv_meta.json"), "w") as f:
            json.dump({"stage": "V1_4BODY_CONV", "wall_sec": wall, "n_completed": len(rows)}, f, indent=2)
        print(f"V1-4BODY conv completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
