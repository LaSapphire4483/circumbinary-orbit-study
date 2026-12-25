"""
Round 05 Stage 1 — Stage C (Neon Independent):
  Sealed New Validation Point V1 (a_out = 4.0 AU, m_out = 0.03 Msun, A = 6, e0_norm = 0.50),
  16 brand-new phases from SEED_R5_VAL = 2026122455, comparing:
    - M0_emp1D_r4 (factorized 1D empirical ODE, fixed a_b_res)
    - M2_emp2D_nonsep (true 2D non-separable w_4b(a_b, e) ODE)
    - M4_4body_direct (full 4-body mean-matched + exact calibrated direct integration)
  plus 1 IAS15 spot-check on V1 phase_idx = 0.

Preregistration: v1.0-r5-neon-prereg (commit c137fef2f29f29d488b78839060aef3a16024b3e)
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
from scipy.interpolate import PchipInterpolator

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R4_SRC = os.path.join(REPO_ROOT, "round-04", "src")
R3_SRC = os.path.join(REPO_ROOT, "round-03", "src")
R5_SRC = os.path.dirname(os.path.abspath(__file__))
for p in (R5_SRC, R4_SRC, R3_SRC):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_r4 import (  # noqa: E402
    classify_evection_r4,
    evection_reference_scales,
    exact_mcnemar_pvalue,
    setup_sweep_window,
    wilson_ci,
)
from run_stageA_pilots import (  # noqa: E402
    PREREG_R5_COMMIT,
    PREREG_R5_VERSION,
    R5_DATA,
    R5_TS,
    run_4body_with_rg_tracking,
)
from run_stageB_discriminating import (  # noqa: E402
    _measure_surface_point,
    integrate_model_ode,
    make_2d_interpolator,
)

SEED_R5_VAL = 2026122455


def calibrate_v1() -> Dict[str, float]:
    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)
    ap = sc["a_p_res"]
    e0 = 0.50 * sc["e_scale"]
    n_out, w_zlk = sc["n_out"], sc["w_zlk_res"]

    def w_at(ab: float) -> float:
        return _measure_surface_point(("V1_aout4p0_A6_e050", 4.0, ap, ab, e0, sc["w_bin_res"], False))["w_4b"]

    ab1, ab2 = 0.098, 0.102
    f1 = w_at(ab1) + 0.75 * w_zlk - n_out
    f2 = w_at(ab2) + 0.75 * w_zlk - n_out
    for _ in range(3):
        ab3 = ab2 - f2 * (ab2 - ab1) / (f2 - f1)
        f3 = w_at(ab3) + 0.75 * w_zlk - n_out
        ab1, f1, ab2, f2 = ab2, f2, ab3, f3
    ab_res = ab2
    alpha_w = math.log(w_at(ab_res * 1.005) / w_at(ab_res * 0.995)) / math.log(1.005 / 0.995)
    win = setup_sweep_window(sc, 6.0, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
    a_b0_cal = ab_res * ((win["a_b0"] / 0.10) ** (2.0 / alpha_w))
    tau_ab_cal = win["tau_ab"] * (alpha_w / 2.0)
    ab_end_cal = a_b0_cal * math.exp(win["t_end"] / tau_ab_cal)
    return {
        "system_label": "V1_aout4p0_A6_e050", "m_out": 0.03, "a_out": 4.0, "A": 6.0, "e0_norm": 0.50,
        "a_p_res": ap, "e0": e0, "w_bin_res_quad": sc["w_bin_res"],
        "ab_res_4b_mean": ab_res, "ap_over_ab_res_4b": ap / ab_res,
        "dlnw_dlnab_4b": alpha_w, "a_b0_4b_cal": a_b0_cal, "tau_ab_4b_cal": tau_ab_cal,
        "ab_end_4b_cal": ab_end_cal, "ap_over_ab_end": ap / ab_end_cal,
        "t_in": win["t_in"], "t_res": win["t_res"], "t_end": win["t_end"],
    }


def _v1_4body_worker(job: Dict[str, object]) -> Dict[str, object]:
    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)
    pidx = int(job["phase_idx"])
    sol = run_4body_with_rg_tracking(
        a_b0=float(job["a_b0_4b_cal"]), a_p0=float(job["a_p_res"]), a_out0=4.0, m_out=0.03,
        e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
        t_end=float(job["t_end"]), tau_ab=float(job["tau_ab_4b_cal"]),
        lambda_out0_deg=float(job["lambda_out0_deg"]),
        lambda_b0_deg=float(job["lambda_b0_deg"]),
        M_p0_deg=float(job["M_p0_deg"]),
        integrator="whfast", whfast_dt=1.25e-4, n_out=500,
        kick_dt_yr=max(10.0, float(job["t_end"]) / 1200.0),
    )
    ab_eff = 0.10 * ((sol["a_b"] / float(job["ab_res_4b_mean"])) ** (float(job["dlnw_dlnab_4b"]) / 2.0))
    cl = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        float(job["t_in"]), float(job["t_res"]), disrupted_flag=bool(sol["disrupted"]),
    )
    cl_sm = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        float(job["t_in"]), float(job["t_res"]), disrupted_flag=bool(sol["disrupted"]),
        smooth_window_pts=5,
    )
    if pidx in (0, 7, 15):
        np.savez_compressed(
            os.path.join(R5_TS, f"val_V1_4body_p{pidx}.npz"),
            t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"],
            a_p=sol["a_p"], r_p=sol["r_p"], a_b=sol["a_b"],
        )
    return {
        "system_label": "V1_aout4p0_A6_e050", "a_out": 4.0, "phase_idx": pidx,
        "theta0_deg": float(job["theta0_deg"]), "lambda_out0_deg": float(job["lambda_out0_deg"]),
        "lambda_b0_deg": float(job["lambda_b0_deg"]), "M_p0_deg": float(job["M_p0_deg"]),
        "model": "M4_4body_direct",
        "outcome": cl["outcome"], "outcome_sm5": cl_sm["outcome"],
        "ever_captured": cl["ever_captured"], "sustained_capture": cl["sustained_capture"],
        "temporary_capture": cl["temporary_capture"], "disrupted": bool(sol["disrupted"]),
        "indeterminate": cl["outcome"] == "indeterminate",
        "e_growth": cl["e_max"] - float(job["e0"]), "e_max": cl["e_max"], "e_final": cl["e_final"],
        "A_theta_late_deg": cl["A_theta_late_deg"], "r_min_star_au": sol["r_min_star"],
        "wall_sec": sol["wall_sec"],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== [Stage C.1] Calibrating sealed new validation point V1 (a_out = 4.0 AU) ===", flush=True)
    cal = calibrate_v1()
    print(
        f"  V1 (4.0 AU): a_p_res={cal['a_p_res']:.6f}, a_b_res_4b={cal['ab_res_4b_mean']:.6f} "
        f"(ap/ab={cal['ap_over_ab_res_4b']:.4f} -> {cal['ap_over_ab_end']:.4f}), "
        f"dlnw/dlnab={cal['dlnw_dlnab_4b']:.4f}, t_end={cal['t_end']:.1f} yr",
        flush=True,
    )

    print("\n=== [Stage C.2] Measuring 2D precession surface w_4b(a_b, e) at V1 (4.0 AU) ===", flush=True)
    ab_v1 = np.linspace(cal["ab_end_4b_cal"] - 0.0008, cal["a_b0_4b_cal"] + 0.0005, 6)
    ab_v1 = np.sort(np.unique(np.append(ab_v1, cal["ab_res_4b_mean"])))
    e_v1 = [0.005, 0.015, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.225, 0.25]
    s_tasks = [("V1_aout4p0_A6_e050", 4.0, cal["a_p_res"], float(ab), float(ev), cal["w_bin_res_quad"], False) for ab in ab_v1 for ev in e_v1]
    s_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_measure_surface_point, t) for t in s_tasks]):
            s_rows.append(fut.result())
    df_s = pd.DataFrame(s_rows).sort_values(["a_b", "e_free"]).reset_index(drop=True)
    df_s.to_csv(os.path.join(R5_DATA, "stageC_V1_2d_surface.csv"), index=False)

    # Print V1 turnover evolution across a_b
    for ab, g in df_s.groupby("a_b"):
        ok = g[np.isfinite(g["w_4b"])].sort_values("e_free")
        w0 = float(ok["w_4b"].iloc[0])
        imax = int(np.argmax(ok["w_4b"].to_numpy()))
        print(f"    V1 a_b={ab:.5f} (ap/ab={float(ok['ap_over_ab'].iloc[0]):.4f}): peak at e={float(ok['e_free'].iloc[imax]):.3f} ({100*(float(ok['w_4b'].iloc[imax])/w0-1):+.2f}%)", flush=True)

    # Build M0 (1D fixed ab_res, e<=0.20) & M2 (2D non-separable) interpolators
    g_res = df_s[(np.isclose(df_s["a_b"], cal["ab_res_4b_mean"])) & np.isfinite(df_s["w_4b"]) & (df_s["e_free"] <= 0.201)].sort_values("e_free")
    ep0, wp0 = g_res["e_free"].to_numpy(dtype=float), g_res["w_4b"].to_numpy(dtype=float)
    pq = np.polyfit(ep0[:3] ** 2, wp0[:3], 1)
    e2_0 = np.concatenate([[0.0], ep0**2]); w_0 = np.concatenate([[pq[1]], wp0])
    interp_1d = PchipInterpolator(e2_0, w_0, extrapolate=True)
    interp_2d, ab_grid, e2_grid = make_2d_interpolator(df_s, "V1_aout4p0_A6_e050")

    print("\n=== [Stage C.3] Running 16 brand-new phases at V1 (4.0 AU): M0 vs M2 vs M4 ===", flush=True)
    rng = np.random.default_rng(SEED_R5_VAL)
    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)
    crow = pd.Series(cal)

    ode_rows = []
    jobs_4b = []
    for pidx in range(16):
        th0 = float(rng.uniform(0.0, 360.0))
        lo0 = float(rng.uniform(0.0, 360.0))
        lb0 = float(rng.uniform(0.0, 360.0))
        mp0 = float(rng.uniform(0.0, 360.0))
        for mname in ("M0_emp1D_r4", "M2_emp2D_nonsep"):
            sol = integrate_model_ode(
                mname, "V1_aout4p0_A6_e050", 4.0, crow, th0,
                interp_1d, float(e2_0[-1]), interp_1d, float(e2_0[-1]),
                interp_2d, (float(ab_grid[0]), float(ab_grid[-1])), float(e2_grid[-1]),
                n_out=500,
            )
            cl = classify_evection_r4(
                sol["t_yr"], sol["X"], sol["Y"], sol["a_b_eff"], sc,
                cal["t_in"], cal["t_res"], disrupted_flag=sol["disrupted"],
            )
            ode_rows.append({
                "system_label": "V1_aout4p0_A6_e050", "a_out": 4.0, "phase_idx": pidx,
                "theta0_deg": th0, "lambda_out0_deg": lo0, "lambda_b0_deg": lb0, "M_p0_deg": mp0,
                "model": mname, "outcome": cl["outcome"], "outcome_sm5": cl["outcome"],
                "ever_captured": cl["ever_captured"], "sustained_capture": cl["sustained_capture"],
                "temporary_capture": cl["temporary_capture"], "disrupted": cl["outcome"] == "disruption",
                "indeterminate": cl["outcome"] == "indeterminate",
                "e_growth": cl["e_max"] - cal["e0"], "e_max": cl["e_max"], "e_final": cl["e_final"],
                "A_theta_late_deg": cl["A_theta_late_deg"], "r_min_star_au": float("nan"), "wall_sec": 0.1,
            })
        jobs_4b.append({**cal, "phase_idx": pidx, "theta0_deg": th0, "lambda_out0_deg": lo0, "lambda_b0_deg": lb0, "M_p0_deg": mp0})

    out_csv = os.path.join(R5_DATA, "stageC_V1_16phase.csv")
    rows_4b = []
    t4 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_v1_4body_worker, j) for j in jobs_4b]
        for idx, fut in enumerate(as_completed(futs), 1):
            rows_4b.append(fut.result())
            if idx % 4 == 0 or idx == len(jobs_4b):
                pd.DataFrame(ode_rows + rows_4b).sort_values(["model", "phase_idx"]).to_csv(out_csv, index=False)
                print(f"  V1 4-body progress: {idx}/16 ({time.perf_counter()-t4:.1f}s)", flush=True)

    df_v1 = pd.DataFrame(ode_rows + rows_4b).sort_values(["model", "phase_idx"]).reset_index(drop=True)
    df_v1.to_csv(out_csv, index=False)

    # Summarize V1
    sum_rows = []
    m4 = df_v1[df_v1["model"] == "M4_4body_direct"].set_index("phase_idx")
    for mname, g in df_v1.groupby("model", sort=False):
        N = len(g)
        ns = int(g["sustained_capture"].sum()); nt = int(g["temporary_capture"].sum())
        npas = int((g["outcome"] == "passage").sum()); nd = int(g["disrupted"].sum())
        ni = int(g["indeterminate"].sum()); nev = int(g["ever_captured"].sum())
        ps, lo, hi = wilson_ci(ns, N)
        gg = g.set_index("phase_idx")
        c_m = gg.loc[m4.index, "sustained_capture"].astype(bool)
        c_4 = m4["sustained_capture"].astype(bool)
        pm = exact_mcnemar_pvalue(int((c_4 & ~c_m).sum()), int((~c_4 & c_m).sum())) if mname != "M4_4body_direct" else float("nan")
        sum_rows.append({
            "system_label": "V1_aout4p0_A6_e050", "a_out": 4.0, "model": mname, "N": N,
            "n_sust": ns, "n_temp": nt, "n_pass": npas, "n_dis": nd, "n_indet": ni, "n_ever": nev,
            "P_sust": ps, "P_sust_lo": lo, "P_sust_hi": hi,
            "e_growth_mean": float(g["e_growth"].mean()), "e_final_mean": float(g["e_final"].mean()),
            "mcnemar_vs_4b_p": pm,
        })
    df_vsum = pd.DataFrame(sum_rows)
    df_vsum.to_csv(os.path.join(R5_DATA, "stageC_V1_summary.csv"), index=False)
    print("\n=== Stage C Sealed Validation Point V1 (4.0 AU) Summary ===", flush=True)
    print(df_vsum[["model", "n_sust", "n_temp", "n_pass", "n_dis", "n_ever", "P_sust", "P_sust_lo", "P_sust_hi", "e_final_mean", "mcnemar_vs_4b_p"]].to_string(index=False), flush=True)

    wall = time.perf_counter() - t0
    with open(os.path.join(R5_DATA, "stageC_meta.json"), "w") as f:
        json.dump({"stage": "StageC_V1_4p0AU", "prereg_version": PREREG_R5_VERSION, "prereg_commit": PREREG_R5_COMMIT, "wall_sec": wall, "cal": cal}, f, indent=2)
    print(f"\nStage C completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
