"""
Round 05 Stage 2 (Neon Independent) — Step 1 of V1 (4.0 AU):
  1. Calibrate V1 (4.0 AU, m_out=0.03 Msun, A=6, e0_norm=0.50, undamped) via frozen Stage 1 algorithm.
  2. Measure 84-point 2D precession surface w_4b(a_b, e) and audit missing/interpolated/extrapolated knots.
  3. Draw exact 16 phases from np.random.default_rng(2026122455) in mandated order
     (theta0_deg, lambda_out0_deg, lambda_b0_deg, M_p0_deg), solve mean-matched initial Cartesian states,
     and save all 16 angles, Cartesian coordinates, and calibration residuals.
  4. Integrate frozen primary models M0_emp1D_r4 & M2_emp2D_nonsep (plus separate controls
     M1_emp1D_unclamped & M_quad_ode) with real timings, solver telemetry, true sm5 labels,
     and unwrapped theta(t) time series.
  5. Outputs are sealed in seal_v1_ode.txt BEFORE M4 direct 4-body runs are executed!
"""

from __future__ import annotations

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
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_r5s2 import (  # noqa: E402
    G_ASTRO,
    PREREG_S2_VERSION,
    S2_DATA,
    S2_TS,
    SEED_V1,
    classify_evection_r4,
    compute_unpadded_sm_efinal,
    compute_unwrapped_theta_deg,
    evection_reference_scales,
    extract_cartesian_dict,
    integrate_model_ode_audited,
    make_2d_interpolator_audited,
    measure_surface_point_v1,
    setup_sweep_window,
    solve_mean_matched_planet_state,
    wilson_ci,
)


def calibrate_v1_audited() -> Dict[str, float]:
    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)
    ap = sc["a_p_res"]
    e0 = 0.50 * sc["e_scale"]
    n_out, w_zlk = sc["n_out"], sc["w_zlk_res"]

    def eval_w(ab: float) -> Dict[str, object]:
        return measure_surface_point_v1(("V1_aout4p0_A6_e050", 4.0, ap, ab, e0, sc["w_bin_res"], False))

    ab1, ab2 = 0.098, 0.102
    r1 = eval_w(ab1)
    r2 = eval_w(ab2)
    f1 = float(r1["w_4b"]) + 0.75 * w_zlk - n_out
    f2 = float(r2["w_4b"]) + 0.75 * w_zlk - n_out
    last_r = r2
    for _ in range(3):
        ab3 = ab2 - f2 * (ab2 - ab1) / (f2 - f1)
        r3 = eval_w(ab3)
        f3 = float(r3["w_4b"]) + 0.75 * w_zlk - n_out
        ab1, f1, ab2, f2 = ab2, f2, ab3, f3
        last_r = r3
    ab_res = ab2
    cal_freq_residual = float(f2)
    w_res_plus = float(eval_w(ab_res * 1.005)["w_4b"])
    w_res_minus = float(eval_w(ab_res * 0.995)["w_4b"])
    alpha_w = math.log(w_res_plus / w_res_minus) / math.log(1.005 / 0.995)

    win = setup_sweep_window(sc, 6.0, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
    a_b0_cal = ab_res * ((win["a_b0"] / 0.10) ** (2.0 / alpha_w))
    tau_ab_cal = win["tau_ab"] * (alpha_w / 2.0)
    ab_end_cal = a_b0_cal * math.exp(win["t_end"] / tau_ab_cal)
    return {
        "system_label": "V1_aout4p0_A6_e050",
        "m_out": 0.03,
        "a_out": 4.0,
        "A": 6.0,
        "e0_norm": 0.50,
        "a_p_res": float(ap),
        "e0": float(e0),
        "e_scale": float(sc["e_scale"]),
        "n_out": float(n_out),
        "w_zlk_res": float(w_zlk),
        "w_bin_res_quad": float(sc["w_bin_res"]),
        "w_lib_ref": float(sc["w_lib_ref"]),
        "T_lib_ref": float(sc["T_lib_ref"]),
        "ab_res_4b_mean": float(ab_res),
        "w_4b_at_ab_res": float(last_r["w_4b"]),
        "cal_freq_residual_rad_yr": float(cal_freq_residual),
        "cal_init_res_ag_rel": float(last_r["res_ag_rel"]),
        "cal_init_res_e": float(last_r["res_e"]),
        "ap_over_ab_res_4b": float(ap / ab_res),
        "dlnw_dlnab_4b": float(alpha_w),
        "a_b0_4b_cal": float(a_b0_cal),
        "tau_ab_4b_cal": float(tau_ab_cal),
        "ab_end_4b_cal": float(ab_end_cal),
        "ap_over_ab_end": float(ap / ab_end_cal),
        "t_in": float(win["t_in"]),
        "t_res": float(win["t_res"]),
        "t_end": float(win["t_end"]),
    }


def _build_initial_state_worker(job: Dict[str, float]) -> Dict[str, object]:
    """Solve mean-matched planet state and extract exact 4-body barycentric Cartesian initial coordinates."""
    t0 = time.perf_counter()
    a_b0 = float(job["a_b0_4b_cal"])
    a_p0 = float(job["a_p_res"])
    e_p0 = float(job["e0"])
    th0 = float(job["theta0_deg"])
    lo0 = float(job["lambda_out0_deg"])
    lb0 = float(job["lambda_b0_deg"])
    mp0 = float(job["M_p0_deg"])

    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lb0))
    sim.move_to_com()

    varpi_p0 = math.radians(lo0 + 0.5 * th0)
    r0, v0, init_diag = solve_mean_matched_planet_state(
        a_b0=a_b0,
        target_a_g=a_p0,
        target_e_free=e_p0,
        target_varpi_rad=varpi_p0,
        lambda_b0_deg=lb0,
        M_p0_deg=mp0,
        whfast_dt=1.25e-4,
    )
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    sim.add(m=0.03, primary=sim.com(), a=4.0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, M=math.radians(lo0))
    sim.move_to_com()
    cart0 = extract_cartesian_dict(sim)

    return {
        "phase_idx": int(job["phase_idx"]),
        "theta0_deg": th0,
        "lambda_out0_deg": lo0,
        "lambda_b0_deg": lb0,
        "M_p0_deg": mp0,
        "varpi_p0_deg": float(math.degrees(varpi_p0) % 360.0),
        "p_rel_x": float(r0[0]),
        "p_rel_y": float(r0[1]),
        "p_rel_vx": float(v0[0]),
        "p_rel_vy": float(v0[1]),
        **cart0,
        "init_a_g": float(init_diag["a_g"]),
        "init_R_g": float(init_diag["R_g"]),
        "init_R_n": float(init_diag["R_n"]),
        "init_e_free": float(init_diag["e_free"]),
        "init_varpi_free_deg": float(math.degrees(init_diag["varpi_free"]) % 360.0),
        "residual_ag_rel": float(init_diag["residual_ag_rel"]),
        "residual_e_vec": float(init_diag["residual_e_vec"]),
        "init_wall_sec": time.perf_counter() - t0,
    }


def main() -> None:
    t0_all = time.perf_counter()
    print("=== [V1-ODE 1/4] Calibrating V1 (4.0 AU) via frozen Stage 1 algorithm ===", flush=True)
    cal = calibrate_v1_audited()
    with open(os.path.join(S2_DATA, "v1_calibration.json"), "w") as f:
        json.dump(cal, f, indent=2)
    print(
        f"  V1 (4.0 AU): a_p_res={cal['a_p_res']:.6f}, a_b_res_4b={cal['ab_res_4b_mean']:.6f} "
        f"(ap/ab={cal['ap_over_ab_res_4b']:.4f} -> {cal['ap_over_ab_end']:.4f}), "
        f"alpha_w={cal['dlnw_dlnab_4b']:.4f}, freq_res={cal['cal_freq_residual_rad_yr']:+.3e}, "
        f"t_end={cal['t_end']:.1f} yr",
        flush=True,
    )

    print("\n=== [V1-ODE 2/4] Measuring 84-point 2D surface w_4b(a_b, e) at V1 (4.0 AU) ===", flush=True)
    ab_v1 = np.linspace(cal["ab_end_4b_cal"] - 0.0008, cal["a_b0_4b_cal"] + 0.0005, 6)
    ab_v1 = np.sort(np.unique(np.append(ab_v1, cal["ab_res_4b_mean"])))
    e_v1 = [0.005, 0.015, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.225, 0.25]
    s_tasks = [
        ("V1_aout4p0_A6_e050", 4.0, cal["a_p_res"], float(ab), float(ev), cal["w_bin_res_quad"], False)
        for ab in ab_v1
        for ev in e_v1
    ]
    t_s0 = time.perf_counter()
    s_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(measure_surface_point_v1, t) for t in s_tasks]):
            s_rows.append(fut.result())
    df_s = pd.DataFrame(s_rows).sort_values(["a_b", "e_free"]).reset_index(drop=True)
    df_s.to_csv(os.path.join(S2_DATA, "v1_2d_surface.csv"), index=False)
    surf_wall = time.perf_counter() - t_s0

    interp_2d, ab_grid, e2_grid, measured_max_e2_per_ab, surf_audit = make_2d_interpolator_audited(
        df_s, "V1_aout4p0_A6_e050"
    )
    surf_audit["surface_wall_sec"] = surf_wall
    with open(os.path.join(S2_DATA, "v1_surface_audit.json"), "w") as f:
        json.dump(surf_audit, f, indent=2)

    print(
        f"  Surface done in {surf_wall:.1f}s: {surf_audit['n_total_knots']} knots, "
        f"missing={surf_audit['n_missing_raw']}, internal_interp={surf_audit['n_internal_interp']}, "
        f"trailing_extrap={surf_audit['n_trailing_extrap']}",
        flush=True,
    )
    for ab, g in df_s.groupby("a_b"):
        ok = g[np.isfinite(g["w_4b"])].sort_values("e_free")
        w0 = float(ok["w_4b"].iloc[0])
        imax = int(np.argmax(ok["w_4b"].to_numpy()))
        print(
            f"    a_b={ab:.6f} (ap/ab={float(ok['ap_over_ab'].iloc[0]):.4f}): "
            f"n_ok={len(ok)}/12, max_e={float(ok['e_free'].iloc[-1]):.3f}, "
            f"peak at e={float(ok['e_free'].iloc[imax]):.3f} ({100*(float(ok['w_4b'].iloc[imax])/w0-1):+.2f}%)",
            flush=True,
        )

    # Build M0 (1D fixed ab_res, e <= 0.20) & M1 (1D extended fixed ab_res, all valid e)
    g_res_m0 = df_s[
        np.isclose(df_s["a_b"], cal["ab_res_4b_mean"]) & np.isfinite(df_s["w_4b"]) & (df_s["e_free"] <= 0.201)
    ].sort_values("e_free")
    ep0, wp0 = g_res_m0["e_free"].to_numpy(dtype=float), g_res_m0["w_4b"].to_numpy(dtype=float)
    pq0 = np.polyfit(ep0[:3] ** 2, wp0[:3], 1)
    e2_0 = np.concatenate([[0.0], ep0**2])
    w_0 = np.concatenate([[pq0[1]], wp0])
    interp_1d_r4 = PchipInterpolator(e2_0, w_0, extrapolate=True)

    g_res_m1 = df_s[
        np.isclose(df_s["a_b"], cal["ab_res_4b_mean"]) & np.isfinite(df_s["w_4b"])
    ].sort_values("e_free")
    ep1, wp1 = g_res_m1["e_free"].to_numpy(dtype=float), g_res_m1["w_4b"].to_numpy(dtype=float)
    pq1 = np.polyfit(ep1[:3] ** 2, wp1[:3], 1)
    e2_1 = np.concatenate([[0.0], ep1**2])
    w_1 = np.concatenate([[pq1[1]], wp1])
    interp_1d_ext = PchipInterpolator(e2_1, w_1, extrapolate=True)

    print("\n=== [V1-ODE 3/4] Drawing 16 phases (SEED=2026122455) & solving Cartesian initial states ===", flush=True)
    rng = np.random.default_rng(SEED_V1)
    phase_jobs: List[Dict[str, float]] = []
    for pidx in range(16):
        th0 = float(rng.uniform(0.0, 360.0))
        lo0 = float(rng.uniform(0.0, 360.0))
        lb0 = float(rng.uniform(0.0, 360.0))
        mp0 = float(rng.uniform(0.0, 360.0))
        phase_jobs.append({
            **cal,
            "phase_idx": pidx,
            "theta0_deg": th0,
            "lambda_out0_deg": lo0,
            "lambda_b0_deg": lb0,
            "M_p0_deg": mp0,
        })

    init_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_build_initial_state_worker, j) for j in phase_jobs]):
            init_rows.append(fut.result())
    df_init = pd.DataFrame(init_rows).sort_values("phase_idx").reset_index(drop=True)
    df_init.to_csv(os.path.join(S2_DATA, "v1_16phase_initial_states.csv"), index=False)
    print(
        f"  Saved 16 initial states: max |res_ag_rel|={df_init['residual_ag_rel'].max():.3e}, "
        f"max |res_e_vec|={df_init['residual_e_vec'].max():.3e}",
        flush=True,
    )

    print("\n=== [V1-ODE 4/4] Running sealed ODE predictions (Primary: M0, M2; Controls: M1, M_quad_ode) ===", flush=True)
    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)
    models = [
        ("M0_emp1D_r4", "primary"),
        ("M2_emp2D_nonsep", "primary"),
        ("M1_emp1D_unclamped", "secondary_control"),
        ("M_quad_ode", "secondary_control"),
    ]
    ode_rows = []
    for _, irow in df_init.iterrows():
        pidx = int(irow["phase_idx"])
        th0 = float(irow["theta0_deg"])
        for mname, mrole in models:
            sol = integrate_model_ode_audited(
                mname,
                4.0,
                cal,
                th0,
                interp_1d_r4,
                float(e2_0[-1]),
                interp_1d_ext,
                float(e2_1[-1]),
                interp_2d,
                ab_grid,
                float(e2_grid[-1]),
                measured_max_e2_per_ab,
                n_out=500,
            )
            cl = classify_evection_r4(
                sol["t_yr"],
                sol["X"],
                sol["Y"],
                sol["a_b_eff"],
                sc,
                cal["t_in"],
                cal["t_res"],
                disrupted_flag=bool(sol["disrupted"]),
                smooth_window_pts=1,
            )
            cl_sm5 = classify_evection_r4(
                sol["t_yr"],
                sol["X"],
                sol["Y"],
                sol["a_b_eff"],
                sc,
                cal["t_in"],
                cal["t_res"],
                disrupted_flag=bool(sol["disrupted"]),
                smooth_window_pts=5,
            )
            theta_unw_deg = compute_unwrapped_theta_deg(sol["X"], sol["Y"])
            e_fin_sm_unpad = compute_unpadded_sm_efinal(sol["X"], sol["Y"], window_pts=5)

            if mname in ("M0_emp1D_r4", "M2_emp2D_nonsep"):
                np.savez_compressed(
                    os.path.join(S2_TS, f"v1_{mname}_p{pidx}.npz"),
                    t_yr=sol["t_yr"],
                    X=sol["X"],
                    Y=sol["Y"],
                    e=sol["e"],
                    a_b=sol["a_b"],
                    a_b_eff=sol["a_b_eff"],
                    theta_unw_deg=theta_unw_deg,
                )

            ode_rows.append({
                "system_label": "V1_aout4p0_A6_e050",
                "a_out": 4.0,
                "phase_idx": pidx,
                "theta0_deg": th0,
                "lambda_out0_deg": float(irow["lambda_out0_deg"]),
                "lambda_b0_deg": float(irow["lambda_b0_deg"]),
                "M_p0_deg": float(irow["M_p0_deg"]),
                "model": mname,
                "model_role": mrole,
                "outcome": cl["outcome"],
                "outcome_sm5": cl_sm5["outcome"],
                "ever_captured": bool(cl["ever_captured"]),
                "sustained_capture": bool(cl["sustained_capture"]),
                "temporary_capture": bool(cl["temporary_capture"]),
                "disrupted": bool(cl["outcome"] == "disruption" or sol["disrupted"]),
                "indeterminate": bool(cl["outcome"] == "indeterminate"),
                "sol_success": bool(sol["sol_success"]),
                "sol_status": int(sol["sol_status"]),
                "t_final": float(sol["t_final"]),
                "common_endpoint_reached": bool(sol["common_endpoint_reached"]),
                "e_in": float(cl["e_in"]),
                "e_growth": float(cl["e_max"] - cal["e0"]),
                "e_max": float(cl["e_max"]),
                "e_final": float(cl["e_final"]),
                "e_final_sm5_r4": float(cl_sm5["e_final"]),
                "e_final_sm_unpadded": float(e_fin_sm_unpad),
                "A_theta_late_deg": float(cl["A_theta_late_deg"]),
                "dtheta_unw_late_deg": float(cl["dtheta_unw_late_deg"]),
                "theta_unw_net_deg": float(theta_unw_deg[-1] - theta_unw_deg[0]),
                "ab_clamp_frac": float(sol["ab_clamp_frac"]),
                "e2_clamp_frac": float(sol["e2_clamp_frac"]),
                "e2_extrap_knot_frac": float(sol["e2_extrap_knot_frac"]),
                "wall_sec": float(sol["wall_sec"]),
            })

    df_ode = pd.DataFrame(ode_rows).sort_values(["model", "phase_idx"]).reset_index(drop=True)
    df_ode.to_csv(os.path.join(S2_DATA, "v1_ode_predictions.csv"), index=False)

    # Summarize ODE predictions (prior to running M4!)
    sum_rows = []
    for mname, g in df_ode.groupby("model", sort=False):
        N = len(g)
        ns = int(g["sustained_capture"].sum())
        nt = int(g["temporary_capture"].sum())
        npas = int((g["outcome"] == "passage").sum())
        nd = int(g["disrupted"].sum())
        ni = int(g["indeterminate"].sum())
        nev = int(g["ever_captured"].sum())
        n_comp = int(g["common_endpoint_reached"].sum())
        ps, lo, hi = wilson_ci(ns, N)
        e_fin_full = float(g["e_final"].mean()) if n_comp == N else float("nan")
        e_fin_comp = float(g[g["common_endpoint_reached"]]["e_final"].mean()) if n_comp > 0 else float("nan")
        sum_rows.append({
            "model": mname,
            "model_role": str(g["model_role"].iloc[0]),
            "N": N,
            "n_sust": ns,
            "n_temp": nt,
            "n_pass": npas,
            "n_dis": nd,
            "n_indet": ni,
            "n_ever": nev,
            "n_common_endpoint": n_comp,
            "P_sust": ps,
            "P_sust_lo": lo,
            "P_sust_hi": hi,
            "e_final_mean_full16": e_fin_full,
            "e_final_mean_comp": e_fin_comp,
            "max_e2_clamp_frac": float(g["e2_clamp_frac"].max()),
            "max_e2_extrap_frac": float(g["e2_extrap_knot_frac"].max()),
            "wall_sec_total": float(g["wall_sec"].sum()),
        })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(os.path.join(S2_DATA, "v1_ode_summary.csv"), index=False)

    total_wall = time.perf_counter() - t0_all
    meta = {
        "stage": "V1_ODE_SEALED_PRE_M4",
        "prereg_version": PREREG_S2_VERSION,
        "seed": SEED_V1,
        "wall_sec": total_wall,
        "surface_wall_sec": surf_wall,
    }
    with open(os.path.join(S2_DATA, "v1_ode_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== V1-ODE Sealed Summary (BEFORE running M4!) ===", flush=True)
    print(
        df_sum[
            ["model", "model_role", "n_sust", "n_temp", "n_pass", "n_dis", "n_common_endpoint", "P_sust", "e_final_mean_full16", "max_e2_extrap_frac"]
        ].to_string(index=False),
        flush=True,
    )
    print(f"\nV1-ODE completed in {total_wall:.1f}s. SEAL BEFORE RUNNING M4!", flush=True)


if __name__ == "__main__":
    main()
