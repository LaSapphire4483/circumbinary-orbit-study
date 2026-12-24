"""
Round 04 Phase P3: Full 16-Phase Paired Attribution (Original + Fresh Confirmation
+ Positive Control B3_star_A10_e050).

Outputs:
  - round-04/data/b3_paired_16_original.csv
  - round-04/data/b3_paired_16_fresh.csv
  - round-04/data/b3_star_paired_16.csv
  - round-04/data/b3_paired_summary.csv
  - round-04/data/p3_meta.json
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List

import numpy as np
import pandas as pd

from common_r4 import (
    PREREG_COMMIT,
    PREREG_VERSION,
    R4_DATA_DIR,
    R4_TS_DIR,
    SEED_R4_FRESH,
    classify_evection_r4,
    evection_reference_scales,
    exact_mcnemar_pvalue,
    integrate_evection_single,
    recover_r3_initial_angles,
    run_evection_4body_r4,
    setup_sweep_window,
    wilson_ci,
)


def _run_paired_job(job: Dict[str, object]) -> Dict[str, object]:
    sc = evection_reference_scales(float(job["m_out"]), float(job["a_out"]), a_b_res=0.10)
    win = setup_sweep_window(sc, float(job["A"]), eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
    model_tag = str(job["model_tag"])
    pidx = int(job["phase_idx"])
    cid = str(job["case_id"])
    save_ts = bool(job.get("save_ts", False))

    if model_tag == "ode_quad":
        t0 = time.perf_counter()
        sol = integrate_evection_single(
            a_b0=win["a_b0"], a_p0=sc["a_p_res"], a_out0=float(job["a_out"]),
            m_out=float(job["m_out"]), e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
            t_end=win["t_end"], tau_ab=win["tau_ab"], n_out=500,
        )
        cl = classify_evection_r4(
            sol["t_yr"], sol["X"], sol["Y"], sol["a_b"], sc,
            win["t_in"], win["t_res"], disrupted_flag=bool(sol["disrupted_event"]),
        )
        if save_ts:
            np.savez_compressed(
                os.path.join(R4_TS_DIR, f"paired_{cid}_{model_tag}_p{pidx}.npz"),
                t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"], a_b=sol["a_b"],
            )
        return {
            "case_id": cid, "phase_set": job["phase_set"], "phase_idx": pidx,
            "model_tag": model_tag, "theta0_deg": float(job["theta0_deg"]),
            "lambda_out0_deg": float(job["lambda_out0_deg"]),
            "lambda_b0_deg": float(job["lambda_b0_deg"]),
            "M_p0_deg": float(job["M_p0_deg"]),
            "outcome": cl["outcome"],
            "outcome_smooth5": cl["outcome"],
            "ever_captured": cl["ever_captured"],
            "sustained_capture": cl["sustained_capture"],
            "temporary_capture": cl["temporary_capture"],
            "captured_before_disruption": cl["captured_before_disruption"],
            "e_in": cl["e_in"], "e_max": cl["e_max"], "e_final": cl["e_final"],
            "a_p_min": sc["a_p_res"], "a_p_max": sc["a_p_res"], "a_p_final": sc["a_p_res"],
            "r_min_star_au": float("nan"), "disrupt_reason": "",
            "A_theta_late_deg": cl["A_theta_late_deg"],
            "dtheta_unw_late_deg": cl["dtheta_unw_late_deg"],
            "t_event": cl["t_event"], "lock_duration_Tlib": cl["lock_duration_Tlib"],
            "locked_120": cl["thresh_locked"][120.0],
            "locked_150": cl["thresh_locked"][150.0],
            "locked_160": cl["thresh_locked"][160.0],
            "locked_170": cl["thresh_locked"][170.0],
            "wall_sec": time.perf_counter() - t0,
        }

    # 4-body variants
    init_mode = str(job["init_mode"])
    whfast_dt = float(job["whfast_dt"])
    a_b0_run = float(job["a_b0_run"])
    tau_run = float(job["tau_ab_run"])
    ab_map_mode = str(job["ab_map_mode"])

    sol = run_evection_4body_r4(
        a_b0=a_b0_run, a_p0=sc["a_p_res"], a_out0=float(job["a_out"]), m_out=float(job["m_out"]),
        e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
        t_end=win["t_end"], tau_ab=tau_run,
        lambda_out0_deg=float(job["lambda_out0_deg"]),
        lambda_b0_deg=float(job["lambda_b0_deg"]),
        M_p0_deg=float(job["M_p0_deg"]),
        init_mode=init_mode, integrator="whfast", whfast_dt=whfast_dt,
        n_out=500, kick_dt_yr=max(10.0, win["t_end"] / 1200.0),
    )
    if ab_map_mode == "r3_scale":
        ab_eff = sol["a_b"] / float(job["ab_sh_r3"])
    else:
        ab_eff = 0.10 * ((sol["a_b"] / float(job["ab_res_4b"])) ** (float(job["alpha_w"]) / 2.0))

    cl = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        win["t_in"], win["t_res"], disrupted_flag=bool(sol["disrupted"]),
    )
    cl_sm = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        win["t_in"], win["t_res"], disrupted_flag=bool(sol["disrupted"]),
        smooth_window_pts=5,
    )
    if save_ts:
        np.savez_compressed(
            os.path.join(R4_TS_DIR, f"paired_{cid}_{model_tag}_p{pidx}.npz"),
            t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"],
            a_p=sol["a_p"], a_b=sol["a_b"], theta0_deg=sol["theta0_deg"],
            phi41_deg=sol["phi41_deg"], phi51_deg=sol["phi51_deg"], r_star=sol["r_star"],
        )
    return {
        "case_id": cid, "phase_set": job["phase_set"], "phase_idx": pidx,
        "model_tag": model_tag, "theta0_deg": float(job["theta0_deg"]),
        "lambda_out0_deg": float(job["lambda_out0_deg"]),
        "lambda_b0_deg": float(job["lambda_b0_deg"]),
        "M_p0_deg": float(job["M_p0_deg"]),
        "outcome": cl["outcome"],
        "outcome_smooth5": cl_sm["outcome"],
        "ever_captured": cl["ever_captured"],
        "sustained_capture": cl["sustained_capture"],
        "temporary_capture": cl["temporary_capture"],
        "captured_before_disruption": cl["captured_before_disruption"],
        "e_in": cl["e_in"], "e_max": cl["e_max"], "e_final": cl["e_final"],
        "a_p_min": float(np.nanmin(sol["a_p"])),
        "a_p_max": float(np.nanmax(sol["a_p"])),
        "a_p_final": float(sol["a_p"][-1]),
        "r_min_star_au": sol["r_min_star"],
        "disrupt_reason": sol["disrupt_reason"],
        "A_theta_late_deg": cl["A_theta_late_deg"],
        "dtheta_unw_late_deg": cl["dtheta_unw_late_deg"],
        "t_event": cl["t_event"], "lock_duration_Tlib": cl["lock_duration_Tlib"],
        "locked_120": cl["thresh_locked"][120.0],
        "locked_150": cl["thresh_locked"][150.0],
        "locked_160": cl["thresh_locked"][160.0],
        "locked_170": cl["thresh_locked"][170.0],
        "wall_sec": sol["wall_sec"],
    }


def _execute_batch(jobs: List[Dict[str, object]], out_csv: str, label: str) -> pd.DataFrame:
    done = set()
    rows = []
    if os.path.exists(out_csv):
        old = pd.read_csv(out_csv)
        rows = old.to_dict("records")
        for r in rows:
            done.add((r["case_id"], r["phase_set"], int(r["phase_idx"]), r["model_tag"]))
    rem = [j for j in jobs if (j["case_id"], j["phase_set"], int(j["phase_idx"]), j["model_tag"]) not in done]
    print(f"\n=== [{label}] Running {len(rem)}/{len(jobs)} jobs across 4 cores ===", flush=True)
    t0 = time.perf_counter()
    if rem:
        with ProcessPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_run_paired_job, j) for j in rem]
            for idx, fut in enumerate(as_completed(futs), 1):
                rows.append(fut.result())
                if idx % 8 == 0 or idx == len(rem):
                    pd.DataFrame(rows).sort_values(["case_id", "model_tag", "phase_idx"]).to_csv(out_csv, index=False)
                    print(f"  {label}: {idx}/{len(rem)} ({time.perf_counter()-t0:.1f}s)", flush=True)
    df = pd.DataFrame(rows).sort_values(["case_id", "model_tag", "phase_idx"]).reset_index(drop=True)
    df.to_csv(out_csv, index=False)
    return df


def summarize_paired_tables() -> None:
    parts = []
    for fname in ("b3_paired_16_original.csv", "b3_paired_16_fresh.csv", "b3_star_paired_16.csv"):
        p = os.path.join(R4_DATA_DIR, fname)
        if os.path.exists(p):
            parts.append(pd.read_csv(p))
    if not parts:
        return
    df_all = pd.concat(parts, ignore_index=True)

    sum_rows = []
    for (cid, pset, mtag), g in df_all.groupby(["case_id", "phase_set", "model_tag"], sort=False):
        N = len(g)
        n_sust = int((g["outcome"] == "sustained_capture").sum())
        n_temp = int((g["outcome"] == "temporary_capture").sum())
        n_pass = int((g["outcome"] == "passage").sum())
        n_dis = int((g["outcome"] == "disruption").sum())
        n_ind = int((g["outcome"] == "indeterminate").sum())
        n_ever = int(g["ever_captured"].sum())
        n_cap_pre = int(g["captured_before_disruption"].sum())
        n_sust_sm5 = int((g["outcome_smooth5"] == "sustained_capture").sum())
        p_s, lo_s, hi_s = wilson_ci(n_sust, N)
        p_ev, lo_ev, hi_ev = wilson_ci(n_ever, N)

        # Paired McNemar against ode_quad in same (cid, pset)
        ode_g = df_all[(df_all["case_id"] == cid) & (df_all["phase_set"] == pset) & (df_all["model_tag"] == "ode_quad")].set_index("phase_idx")
        n11 = n10 = n01 = n00 = 0
        p_mcn = float("nan")
        dp_paired = float("nan")
        if len(ode_g) == N and mtag != "ode_quad":
            gg = g.set_index("phase_idx")
            o_cap = ode_g["sustained_capture"].astype(bool)
            m_cap = gg.loc[ode_g.index, "sustained_capture"].astype(bool)
            n11 = int((o_cap & m_cap).sum())
            n10 = int((o_cap & ~m_cap).sum())
            n01 = int((~o_cap & m_cap).sum())
            n00 = int((~o_cap & ~m_cap).sum())
            p_mcn = exact_mcnemar_pvalue(n10, n01)
            dp_paired = (m_cap.sum() - o_cap.sum()) / float(N)

        sum_rows.append({
            "case_id": cid, "phase_set": pset, "model_tag": mtag, "N": N,
            "n_sust": n_sust, "n_sust_sm5": n_sust_sm5, "n_temp": n_temp,
            "n_pass": n_pass, "n_dis": n_dis, "n_indet": n_ind,
            "n_ever_cap": n_ever, "n_cap_before_dis": n_cap_pre,
            "P_sust": p_s, "P_sust_lo": lo_s, "P_sust_hi": hi_s,
            "P_sust_indet_lo": n_sust / float(N),
            "P_sust_indet_hi": (n_sust + n_ind) / float(N),
            "P_ever": p_ev, "P_ever_lo": lo_ev, "P_ever_hi": hi_ev,
            "P_locked_120": float(g["locked_120"].mean()),
            "P_locked_150": float(g["locked_150"].mean()),
            "P_locked_160": float(g["locked_160"].mean()),
            "P_locked_170": float(g["locked_170"].mean()),
            "e_in_mean": float(g["e_in"].mean()),
            "e_max_mean": float(g["e_max"].mean()),
            "e_final_mean": float(g["e_final"].mean()),
            "pair_ode1_m1": n11, "pair_ode1_m0": n10, "pair_ode0_m1": n01, "pair_ode0_m0": n00,
            "delta_P_vs_ode": dp_paired, "mcnemar_p": p_mcn,
        })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(os.path.join(R4_DATA_DIR, "b3_paired_summary.csv"), index=False)
    print("\n=== Phase P3 Paired Summary ===", flush=True)
    print(df_sum[["case_id", "phase_set", "model_tag", "N", "n_sust", "n_temp", "n_pass", "n_dis", "n_ever_cap", "P_sust", "e_final_mean", "mcnemar_p"]].to_string(index=False), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", choices=["orig", "fresh_and_star", "all"], default="all")
    args = parser.parse_args()
    t0 = time.perf_counter()

    df_cal = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_detuning_audit.csv")).set_index("system_label")
    heavy_cal = df_cal.loc["B3_heavy_A6_e050"]
    star_cal = df_cal.loc["B3_star_A10_e050"]

    rec_heavy = recover_r3_initial_angles(("B3_heavy_A6_e050",))
    rec_star = recover_r3_initial_angles(("B3_star_A10_e050",))

    if args.part in ("orig", "all"):
        jobs_orig: List[Dict[str, object]] = []
        for r in rec_heavy:
            base = {
                "case_id": "B3_heavy_A6_e050", "phase_set": "original_16",
                "m_out": 0.03, "a_out": 3.5, "A": 6.0, "e0": r["e0"],
                "phase_idx": r["phase_idx"], "theta0_deg": r["theta0_deg"],
                "lambda_out0_deg": r["lambda_out0_deg"], "lambda_b0_deg": r["lambda_b0_deg"],
                "M_p0_deg": r["M_p0_deg"],
                "ab_sh_r3": float(heavy_cal["ab_hex_scale_r3"]),
                "ab_res_4b": float(heavy_cal["ab_res_4b_mean"]),
                "alpha_w": float(heavy_cal["dlnw_dlnab_4b"]),
                "save_ts": r["phase_idx"] in (0, 1, 2, 3),
            }
            jobs_orig.append({**base, "model_tag": "ode_quad"})
            jobs_orig.append({
                **base, "model_tag": "4b_osc_r3cal_dt5e4", "init_mode": "osculating_direct",
                "whfast_dt": 5e-4, "a_b0_run": float(heavy_cal["a_b0_ode"]) * float(heavy_cal["ab_hex_scale_r3"]),
                "tau_ab_run": float(heavy_cal["tau_ab_ode"]), "ab_map_mode": "r3_scale",
            })
            jobs_orig.append({
                **base, "model_tag": "4b_osc_r3cal_dt125e4", "init_mode": "osculating_direct",
                "whfast_dt": 1.25e-4, "a_b0_run": float(heavy_cal["a_b0_ode"]) * float(heavy_cal["ab_hex_scale_r3"]),
                "tau_ab_run": float(heavy_cal["tau_ab_ode"]), "ab_map_mode": "r3_scale",
            })
            jobs_orig.append({
                **base, "model_tag": "4b_mean_exactcal_dt125e4", "init_mode": "mean_matched",
                "whfast_dt": 1.25e-4, "a_b0_run": float(heavy_cal["a_b0_4b_cal"]),
                "tau_ab_run": float(heavy_cal["tau_ab_4b_cal"]), "ab_map_mode": "exact_4b",
            })
        _execute_batch(jobs_orig, os.path.join(R4_DATA_DIR, "b3_paired_16_original.csv"), "P3a_orig_16")

    if args.part in ("fresh_and_star", "all"):
        # Fresh 16 phases for B3_heavy_A6_e050
        sc_h = evection_reference_scales(0.03, 3.5, a_b_res=0.10)
        rng = np.random.default_rng(SEED_R4_FRESH)
        jobs_fresh: List[Dict[str, object]] = []
        for p_idx in range(16):
            th0 = float(rng.uniform(0.0, 360.0))
            lo0 = float(rng.uniform(0.0, 360.0))
            lb0 = float(rng.uniform(0.0, 360.0))
            mp0 = float(rng.uniform(0.0, 360.0))
            base = {
                "case_id": "B3_heavy_A6_e050", "phase_set": "fresh_16",
                "m_out": 0.03, "a_out": 3.5, "A": 6.0, "e0": 0.50 * sc_h["e_scale"],
                "phase_idx": p_idx, "theta0_deg": th0,
                "lambda_out0_deg": lo0, "lambda_b0_deg": lb0, "M_p0_deg": mp0,
                "ab_sh_r3": float(heavy_cal["ab_hex_scale_r3"]),
                "ab_res_4b": float(heavy_cal["ab_res_4b_mean"]),
                "alpha_w": float(heavy_cal["dlnw_dlnab_4b"]),
                "save_ts": p_idx in (0, 1),
            }
            jobs_fresh.append({**base, "model_tag": "ode_quad"})
            jobs_fresh.append({
                **base, "model_tag": "4b_mean_exactcal_dt125e4", "init_mode": "mean_matched",
                "whfast_dt": 1.25e-4, "a_b0_run": float(heavy_cal["a_b0_4b_cal"]),
                "tau_ab_run": float(heavy_cal["tau_ab_4b_cal"]), "ab_map_mode": "exact_4b",
            })
        _execute_batch(jobs_fresh, os.path.join(R4_DATA_DIR, "b3_paired_16_fresh.csv"), "P3b_fresh_16")

        # Positive control B3_star_A10_e050 (original 16 phases: ODE vs R3 osc vs mean_matched exactcal)
        jobs_star: List[Dict[str, object]] = []
        for r in rec_star:
            base = {
                "case_id": "B3_star_A10_e050", "phase_set": "original_16",
                "m_out": 0.50, "a_out": 15.0, "A": 10.0, "e0": r["e0"],
                "phase_idx": r["phase_idx"], "theta0_deg": r["theta0_deg"],
                "lambda_out0_deg": r["lambda_out0_deg"], "lambda_b0_deg": r["lambda_b0_deg"],
                "M_p0_deg": r["M_p0_deg"],
                "ab_sh_r3": float(star_cal["ab_hex_scale_r3"]),
                "ab_res_4b": float(star_cal["ab_res_4b_mean"]),
                "alpha_w": float(star_cal["dlnw_dlnab_4b"]),
                "save_ts": r["phase_idx"] in (0, 1),
            }
            jobs_star.append({**base, "model_tag": "ode_quad"})
            jobs_star.append({
                **base, "model_tag": "4b_osc_r3cal_dt8e4", "init_mode": "osculating_direct",
                "whfast_dt": 8e-4, "a_b0_run": float(star_cal["a_b0_ode"]) * float(star_cal["ab_hex_scale_r3"]),
                "tau_ab_run": float(star_cal["tau_ab_ode"]), "ab_map_mode": "r3_scale",
            })
            jobs_star.append({
                **base, "model_tag": "4b_mean_exactcal_dt4e4", "init_mode": "mean_matched",
                "whfast_dt": 4e-4, "a_b0_run": float(star_cal["a_b0_4b_cal"]),
                "tau_ab_run": float(star_cal["tau_ab_4b_cal"]), "ab_map_mode": "exact_4b",
            })
        _execute_batch(jobs_star, os.path.join(R4_DATA_DIR, "b3_star_paired_16.csv"), "P3c_star_16")

    summarize_paired_tables()
    wall = time.perf_counter() - t0
    meta_path = os.path.join(R4_DATA_DIR, f"p3_{args.part}_meta.json")
    with open(meta_path, "w") as f:
        json.dump({"stage": f"P3_{args.part}", "prereg_version": PREREG_VERSION, "prereg_commit": PREREG_COMMIT, "wall_sec": wall}, f, indent=2)
    print(f"\nPhase P3 ({args.part}) completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
