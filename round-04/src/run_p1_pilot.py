"""
Round 04 Phase P1: Exact Round 03 Recovery, Pilot Reproduction, and Convergence Gates.

Outputs:
  - round-04/data/b3_recovered_initial_states.csv
  - round-04/data/b3_pilot_convergence.csv
  - round-04/data/timeseries/pilot_*.npz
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

from common_r4 import (
    PREREG_COMMIT,
    PREREG_VERSION,
    R4_DATA_DIR,
    R4_TS_DIR,
    REPO_ROOT,
    build_4body_sim_osculating,
    classify_evection_r4,
    compute_r3_hex_shift,
    evection_reference_scales,
    extract_cartesian_dict,
    integrate_evection_single,
    recover_r3_initial_angles,
    run_evection_4body_r4,
    setup_sweep_window,
)


def export_recovered_states() -> Tuple[pd.DataFrame, Dict[str, float]]:
    print("=== [P1.1] Recovering Round 03 initial angles & barycentric Cartesian states ===", flush=True)
    r3_df = pd.read_csv(os.path.join(REPO_ROOT, "round-03", "data", "b3_4body_statistics.csv"))
    rows = recover_r3_initial_angles(("B3_heavy_A6_e050", "B3_star_A10_e050"))

    hex_shifts = {}
    hex_ratios = {}
    for cid, m_out, a_out in [("B3_heavy_A6_e050", 0.03, 3.5), ("B3_star_A10_e050", 0.50, 15.0)]:
        ab_sh, rat = compute_r3_hex_shift(m_out, a_out, a_b_res=0.10)
        hex_shifts[cid] = ab_sh
        hex_ratios[cid] = rat
        print(f"  {cid}: R3 FFT w_4b/w_quad = {rat:.6f}, ab_hex_scale = {ab_sh:.6f}", flush=True)

    full_rows = []
    max_angle_err = 0.0
    for r in rows:
        cid = r["case_id"]
        pidx = int(r["phase_idx"])
        r3_match = r3_df[(r3_df["case_id"] == cid) & (r3_df["phase_idx"] == pidx)].iloc[0]
        err = abs(float(r["theta0_deg"]) - float(r3_match["theta0_deg"]))
        max_angle_err = max(max_angle_err, err)
        ab_sh = hex_shifts[cid]
        a_b0_shifted = float(r["a_b0_unshifted"]) * ab_sh

        sim = build_4body_sim_osculating(
            a_b0=a_b0_shifted,
            a_p0=float(r["a_p_res"]),
            a_out0=float(r["a_out"]),
            m_out=float(r["m_out"]),
            e_p0=float(r["e0"]),
            theta0_deg=float(r["theta0_deg"]),
            lambda_out0_deg=float(r["lambda_out0_deg"]),
            lambda_b0_deg=float(r["lambda_b0_deg"]),
            M_p0_deg=float(r["M_p0_deg"]),
        )
        cart = extract_cartesian_dict(sim)
        full_rows.append({
            **r,
            "ab_hex_scale_r3": ab_sh,
            "w_4b_over_quad_r3": hex_ratios[cid],
            "a_b0_r3_shifted": a_b0_shifted,
            "r3_theta0_deg_archive": float(r3_match["theta0_deg"]),
            "theta0_recovery_err_deg": err,
            "r3_outcome_archive": str(r3_match["outcome"]),
            "r3_cap_before_dis_archive": bool(r3_match["captured_before_disruption"]),
            "r3_e_in_archive": float(r3_match["e_in"]),
            "r3_e_max_archive": float(r3_match["e_max"]),
            "r3_e_final_archive": float(r3_match["e_final"]),
            "theta_convention": "2*(varpi_p - lambda_out) mod 360",
            **cart,
        })

    df_rec = pd.DataFrame(full_rows)
    out_csv = os.path.join(R4_DATA_DIR, "b3_recovered_initial_states.csv")
    df_rec.to_csv(out_csv, index=False)
    print(f"  Exported {len(df_rec)} rows to {out_csv} (max |theta0_err| = {max_angle_err:.3e} deg)", flush=True)
    assert max_angle_err < 1e-12, f"Recovery mismatch: {max_angle_err}"
    return df_rec, hex_shifts


def _run_pilot_job(job: Dict[str, object]) -> Dict[str, object]:
    sc = evection_reference_scales(float(job["m_out"]), float(job["a_out"]), a_b_res=0.10)
    ab_sh = float(job["ab_hex_scale"])
    variant = str(job["variant"])
    cid = str(job["case_id"])
    pidx = int(job["phase_idx"])

    if variant == "cadence_4x_ext_window":
        win = setup_sweep_window(sc, float(job["A"]), eta_start=3.0, eta_end_target=-16.0, min_post_lib_cycles=24.0)
        n_out = 2000
        whfast_dt = float(job["whfast_dt_r3"])
        integrator = "whfast"
        kick_dt = max(10.0, win["t_end"] / 2400.0)
    else:
        win = setup_sweep_window(sc, float(job["A"]), eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
        if variant == "r3_exact":
            n_out = 500
            whfast_dt = float(job["whfast_dt_r3"])
            integrator = "whfast"
            kick_dt = float(job["kick_dt_yr_r3"])
        elif variant == "whfast_dt_half":
            n_out = 500
            whfast_dt = 0.5 * float(job["whfast_dt_r3"])
            integrator = "whfast"
            kick_dt = float(job["kick_dt_yr_r3"])
        elif variant == "whfast_dt_quarter":
            n_out = 500
            whfast_dt = 0.25 * float(job["whfast_dt_r3"])
            integrator = "whfast"
            kick_dt = float(job["kick_dt_yr_r3"])
        elif variant == "ias15_eps1e9":
            n_out = 2000
            whfast_dt = float(job["whfast_dt_r3"])
            integrator = "ias15"
            kick_dt = float(job["kick_dt_yr_r3"])
        elif variant == "ode_exact_same_phase":
            t0 = time.perf_counter()
            sol = integrate_evection_single(
                a_b0=win["a_b0"], a_p0=sc["a_p_res"], a_out0=float(job["a_out"]),
                m_out=float(job["m_out"]), e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
                t_end=win["t_end"], tau_ab=win["tau_ab"], n_out=2000,
            )
            cl = classify_evection_r4(
                sol["t_yr"], sol["X"], sol["Y"], sol["a_b"], sc,
                t_in=win["t_in"], t_res=win["t_res"], disrupted_flag=bool(sol["disrupted_event"]),
            )
            np.savez_compressed(
                os.path.join(R4_TS_DIR, f"pilot_{cid}_p{pidx}_{variant}.npz"),
                t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"], a_b=sol["a_b"],
            )
            return {
                "case_id": cid, "phase_idx": pidx, "variant": variant, "integrator": "DOP853",
                "whfast_dt": float("nan"), "n_out": 2000, "t_end": win["t_end"],
                "theta0_deg": float(job["theta0_deg"]),
                "outcome": cl["outcome"],
                "ever_captured": cl["ever_captured"],
                "sustained_capture": cl["sustained_capture"],
                "temporary_capture": cl["temporary_capture"],
                "captured_before_disruption": cl["captured_before_disruption"],
                "e_in": cl["e_in"], "e_max": cl["e_max"], "e_final": cl["e_final"],
                "a_p_min": sc["a_p_res"], "a_p_max": sc["a_p_res"], "a_p_final": sc["a_p_res"],
                "r_min_star_au": float("nan"), "disrupt_reason": "",
                "A_theta_late_deg": cl["A_theta_late_deg"],
                "t_event": cl["t_event"], "t_lock_start": cl["t_lock_start"],
                "lock_duration_Tlib": cl["lock_duration_Tlib"],
                "locked_120": cl["thresh_locked"][120.0],
                "locked_150": cl["thresh_locked"][150.0],
                "locked_160": cl["thresh_locked"][160.0],
                "locked_170": cl["thresh_locked"][170.0],
                "wall_sec": time.perf_counter() - t0,
            }
        else:
            raise ValueError(variant)

    a_b0_shifted = win["a_b0"] * ab_sh
    sol = run_evection_4body_r4(
        a_b0=a_b0_shifted, a_p0=sc["a_p_res"], a_out0=float(job["a_out"]), m_out=float(job["m_out"]),
        e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
        t_end=win["t_end"], tau_ab=win["tau_ab"],
        lambda_out0_deg=float(job["lambda_out0_deg"]),
        lambda_b0_deg=float(job["lambda_b0_deg"]),
        M_p0_deg=float(job["M_p0_deg"]),
        init_mode="osculating_direct",
        integrator=integrator,
        whfast_dt=whfast_dt,
        ias15_eps=1e-9,
        n_out=n_out,
        kick_dt_yr=kick_dt,
    )
    ab_eff = sol["a_b"] / ab_sh
    cl = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        t_in=win["t_in"], t_res=win["t_res"], disrupted_flag=bool(sol["disrupted"]),
    )
    # Also check smoothed (X, Y) classifier to see if synodic noise affects phase lock
    cl_sm = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        t_in=win["t_in"], t_res=win["t_res"], disrupted_flag=bool(sol["disrupted"]),
        smooth_window_pts=5,
    )
    np.savez_compressed(
        os.path.join(R4_TS_DIR, f"pilot_{cid}_p{pidx}_{variant}.npz"),
        t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"],
        a_p=sol["a_p"], a_b=sol["a_b"], theta0_deg=sol["theta0_deg"],
        phi41_deg=sol["phi41_deg"], phi51_deg=sol["phi51_deg"], r_star=sol["r_star"],
    )
    return {
        "case_id": cid, "phase_idx": pidx, "variant": variant, "integrator": integrator,
        "whfast_dt": whfast_dt if integrator == "whfast" else float("nan"),
        "n_out": n_out, "t_end": win["t_end"],
        "theta0_deg": float(job["theta0_deg"]),
        "outcome": cl["outcome"],
        "outcome_smooth5": cl_sm["outcome"],
        "ever_captured": cl["ever_captured"],
        "sustained_capture": cl["sustained_capture"],
        "temporary_capture": cl["temporary_capture"],
        "captured_before_disruption": cl["captured_before_disruption"],
        "cap_before_dis_smooth5": cl_sm["captured_before_disruption"],
        "e_in": cl["e_in"], "e_max": cl["e_max"], "e_final": cl["e_final"],
        "a_p_min": float(np.nanmin(sol["a_p"])),
        "a_p_max": float(np.nanmax(sol["a_p"])),
        "a_p_final": float(sol["a_p"][-1]),
        "r_min_star_au": sol["r_min_star"],
        "disrupt_reason": sol["disrupt_reason"],
        "A_theta_late_deg": cl["A_theta_late_deg"],
        "t_event": cl["t_event"], "t_lock_start": cl["t_lock_start"],
        "lock_duration_Tlib": cl["lock_duration_Tlib"],
        "locked_120": cl["thresh_locked"][120.0],
        "locked_150": cl["thresh_locked"][150.0],
        "locked_160": cl["thresh_locked"][160.0],
        "locked_170": cl["thresh_locked"][170.0],
        "wall_sec": sol["wall_sec"],
    }


def main() -> None:
    t_start = time.perf_counter()
    df_rec, hex_shifts = export_recovered_states()

    # Select 4 pilot trajectories per v1.0-r4-prereg Sec. 1.1
    pilots = [
        ("B3_heavy_A6_e050", 0),
        ("B3_heavy_A6_e050", 1),
        ("B3_heavy_A6_e050", 3),
        ("B3_star_A10_e050", 0),
    ]
    variants = [
        "ode_exact_same_phase",
        "r3_exact",
        "whfast_dt_half",
        "whfast_dt_quarter",
        "cadence_4x_ext_window",
        "ias15_eps1e9",
    ]
    jobs: List[Dict[str, object]] = []
    for cid, pidx in pilots:
        row = df_rec[(df_rec["case_id"] == cid) & (df_rec["phase_idx"] == pidx)].iloc[0].to_dict()
        for var in variants:
            jobs.append({**row, "ab_hex_scale": hex_shifts[cid], "variant": var})

    print(f"\n=== [P1.2] Running {len(jobs)} pilot & convergence simulations across 4 cores ===", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_run_pilot_job, j) for j in jobs]
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            rows.append(res)
            print(
                f"  [{idx:2d}/{len(jobs)}] {res['case_id']} p={res['phase_idx']} {res['variant']:22s} -> "
                f"{res['outcome']:17s} cap_pre={str(res['captured_before_disruption']):5s} "
                f"e_in={res['e_in']:.4f} e_max={res['e_max']:.4f} e_fin={res['e_final']:.4f} "
                f"r_min={res['r_min_star_au']:.4f} ({res['wall_sec']:.1f}s)",
                flush=True,
            )

    df_p1 = pd.DataFrame(rows).sort_values(["case_id", "phase_idx", "variant"]).reset_index(drop=True)
    out_csv = os.path.join(R4_DATA_DIR, "b3_pilot_convergence.csv")
    df_p1.to_csv(out_csv, index=False)

    # Evaluate P1 Pass Gates
    print("\n=== [P1.3] Phase P1 Gate Audit ===", flush=True)
    star0 = df_p1[(df_p1["case_id"] == "B3_star_A10_e050") & (df_p1["phase_idx"] == 0) & (df_p1["variant"] != "ode_exact_same_phase")]
    e_fin_ref = float(star0[star0["variant"] == "r3_exact"]["e_final"].iloc[0])
    # Compare across same-window variants (excluding ext_window which integrates deeper into resonance)
    star0_same = star0[star0["variant"] != "cadence_4x_ext_window"]
    rel_diff_star = float(np.max(np.abs(star0_same["e_final"] - e_fin_ref)) / e_fin_ref)
    star_all_sust = bool(np.all(star0["outcome"] == "sustained_capture"))
    print(f"  Positive control B3_star_A10_e050 p=0: all sustained={star_all_sust}, max same-window e_final rel diff={rel_diff_star:.4e}", flush=True)

    # Check exact R3 reproduction on r3_exact
    for cid, pidx in pilots:
        r3_row = df_rec[(df_rec["case_id"] == cid) & (df_rec["phase_idx"] == pidx)].iloc[0]
        p1_row = df_p1[(df_p1["case_id"] == cid) & (df_p1["phase_idx"] == pidx) & (df_p1["variant"] == "r3_exact")].iloc[0]
        print(
            f"  R3 replay {cid} p={pidx}: R3=({r3_row['r3_outcome_archive']}, e_fin={r3_row['r3_e_final_archive']:.5f}, "
            f"cap_pre={r3_row['r3_cap_before_dis_archive']}) vs "
            f"R4=({p1_row['outcome']}, e_fin={p1_row['e_final']:.5f}, cap_pre={p1_row['captured_before_disruption']})",
            flush=True,
        )

    wall_total = time.perf_counter() - t_start
    meta = {
        "stage": "P1_pilot_convergence",
        "prereg_version": PREREG_VERSION,
        "prereg_commit": PREREG_COMMIT,
        "wall_sec": wall_total,
        "star_p0_all_sustained": star_all_sust,
        "star_p0_same_window_efin_max_rel_diff": rel_diff_star,
    }
    with open(os.path.join(R4_DATA_DIR, "p1_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"\nPhase P1 completed in {wall_total:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
