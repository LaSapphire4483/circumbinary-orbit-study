"""
Round 04 Phase P4: Physical Mechanism Isolation (Higher-Order Static Precession,
Empirical 4-Body Nonlinearity ODE, 4:1/5:1 MMR & FFT Diagnostics) and
Independent Parameter-Point Validation (I1: a_out=5.2 AU; I2: a_out=4.3 AU).

Outputs:
  - round-04/data/b3_higher_order_ode.csv
  - round-04/data/b3_mmr_diagnostics.csv
  - round-04/data/b3_independent_points.csv
  - round-04/data/b3_independent_summary.csv
  - round-04/data/p4_meta.json
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

from common_r4 import (
    G_ASTRO,
    PREREG_COMMIT,
    PREREG_VERSION,
    R4_DATA_DIR,
    R4_TS_DIR,
    SEED_R4_IND,
    classify_evection_r4,
    evection_reference_scales,
    exact_mcnemar_pvalue,
    integrate_evection_highorder_ode,
    integrate_evection_single,
    recover_r3_initial_angles,
    run_evection_4body_r4,
    setup_sweep_window,
    wilson_ci,
)


def integrate_empirical_w4b_ode(
    cal_row: pd.Series,
    nl_df: pd.DataFrame,
    theta0_deg: float,
    n_out: int = 500,
) -> Dict[str, np.ndarray]:
    """
    2D averaged evection ODE replacing the static quadrupole precession w_bin(a_b, e)
    with the exact 4-body measured mean-element precession curve:
      w_emp(a_b, e) = w_4b(a_b_res_4b, e) * (a_b / a_b_res_4b)^(alpha_w)
    to test whether the non-secular rotating-binary apsidal-nonlinearity inversion alone
    quantitatively reproduces the 4-body passage/capture outcomes across B3_heavy, I2, I1, and B3_star!
    """
    m_out = float(cal_row["m_out"])
    a_out = float(cal_row["a_out"])
    sc = evection_reference_scales(m_out, a_out, a_b_res=0.10)
    win = setup_sweep_window(sc, float(cal_row["A"]), eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)

    sub = nl_df[(nl_df["system_label"] == cal_row.name) & (~nl_df["disrupted"]) & np.isfinite(nl_df["w_4b"])].sort_values("e_free")
    e_pts = sub["e_free"].to_numpy(dtype=float)
    w_pts = sub["w_4b"].to_numpy(dtype=float)
    # Mirror to e=0 smoothly using quadratic fit on lowest 3 points
    p_quad = np.polyfit(e_pts[:3] ** 2, w_pts[:3], 1)
    e2_knots = np.concatenate([[0.0], e_pts**2])
    w_knots = np.concatenate([[p_quad[1]], w_pts])
    interp_w = PchipInterpolator(e2_knots, w_knots, extrapolate=True)
    e2_max_valid = float(e2_knots[-1])

    ab_res = float(cal_row["ab_res_4b_mean"])
    alpha_w = float(cal_row["dlnw_dlnab_4b"])
    a_b0_cal = float(cal_row["a_b0_4b_cal"])
    tau_ab_cal = float(cal_row["tau_ab_4b_cal"])
    n_out_freq = sc["n_out"]
    w_zlk = sc["w_zlk_res"]

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        X, Y = float(y[0]), float(y[1])
        e2 = X * X + Y * Y
        if e2 >= 0.98:
            return np.array([0.0, 0.0])
        ab = a_b0_cal * math.exp(t / tau_ab_cal)
        e2_eval = min(e2, e2_max_valid)
        w_bin_emp = float(interp_w(e2_eval)) * ((ab / ab_res) ** alpha_w)
        sq = math.sqrt(max(1.0 - e2, 1e-6))
        w_circ = w_bin_emp + 0.75 * w_zlk * sq - n_out_freq
        A_ev = 3.75 * w_zlk * sq
        return np.array([-(w_circ - A_ev) * Y, +(w_circ + A_ev) * X])

    def ev_dis(t: float, y: np.ndarray) -> float:
        return 0.90 - math.hypot(y[0], y[1])

    ev_dis.terminal = True
    ev_dis.direction = -1

    th1_0 = 0.5 * math.radians(theta0_deg)
    e0 = float(cal_row["e0"])
    y0 = np.array([e0 * math.cos(th1_0), e0 * math.sin(th1_0)])
    t_eval = np.linspace(0.0, win["t_end"], n_out + 1)
    sol = solve_ivp(rhs, (0.0, win["t_end"]), y0, method="DOP853", t_eval=t_eval,
                    events=[ev_dis], rtol=1e-11, atol=1e-13)
    ab_arr = a_b0_cal * np.exp(sol.t / tau_ab_cal)
    ab_eff = 0.10 * ((ab_arr / ab_res) ** (alpha_w / 2.0))
    return {
        "t_yr": sol.t, "X": sol.y[0], "Y": sol.y[1],
        "e": np.hypot(sol.y[0], sol.y[1]), "a_b": ab_arr, "a_b_eff": ab_eff,
        "disrupted": bool(len(sol.t_events[0]) > 0),
    }


def run_higher_order_and_empirical_ode(df_cal: pd.DataFrame, df_nl: pd.DataFrame) -> None:
    print("=== [P4.1] Higher-order static precession & empirical w_4b(e) ODE attribution ===", flush=True)
    rec_heavy = recover_r3_initial_angles(("B3_heavy_A6_e050",))
    sc_h = evection_reference_scales(0.03, 3.5, a_b_res=0.10)
    win_h = setup_sweep_window(sc_h, 6.0, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)

    # Compute exact static resonance centers for hex and dotria so sweeps cross exact resonance
    def solve_static_ab_res(order: str) -> float:
        ap = sc_h["a_p_res"]
        e0 = 0.50 * sc_h["e_scale"]
        om = 1.0 - e0 * e0
        lo, hi = 0.085, 0.115
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            x = (mid / ap) ** 2
            w = sc_h["n_p"] * (3.0 / 16.0) * x / (om**2)
            if order in ("hex", "dotria"):
                w += sc_h["n_p"] * (45.0 / 512.0) * (x**2) * (1.0 + 0.75 * e0**2) / (om**4)
            if order == "dotria":
                w += sc_h["n_p"] * (525.0 / 16384.0) * (x**3) * (1.0 + 2.5 * e0**2 + 0.625 * e0**4) / (om**6)
            if w + 0.75 * sc_h["w_zlk_res"] < sc_h["n_out"]:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    rows = []
    for order in ("quad", "hex", "dotria"):
        ab_res_ord = 0.10 if order == "quad" else solve_static_ab_res(order)
        scale_ord = ab_res_ord / 0.10
        for r in rec_heavy:
            sol = integrate_evection_highorder_ode(
                a_b0=win_h["a_b0"] * scale_ord, a_p0=sc_h["a_p_res"], a_out0=3.5, m_out=0.03,
                e_p0=r["e0"], theta0_deg=r["theta0_deg"], t_end=win_h["t_end"], tau_ab=win_h["tau_ab"],
                order=order, n_out=500,
            )
            cl = classify_evection_r4(
                sol["t_yr"], sol["X"], sol["Y"], sol["a_b"] / scale_ord, sc_h,
                win_h["t_in"], win_h["t_res"], disrupted_flag=sol["disrupted"],
            )
            rows.append({
                "system_label": "B3_heavy_A6_e050", "ode_model": f"static_{order}",
                "ab_res_used": ab_res_ord, "phase_idx": r["phase_idx"], "theta0_deg": r["theta0_deg"],
                "outcome": cl["outcome"], "sustained_capture": cl["sustained_capture"],
                "temporary_capture": cl["temporary_capture"], "ever_captured": cl["ever_captured"],
                "e_max": cl["e_max"], "e_final": cl["e_final"],
            })

    # Empirical w_4b(e) ODE across ALL 4 systems on 16 phases
    cal_idx = df_cal.set_index("system_label")
    for slabel in ("B3_heavy_A6_e050", "I2_aout4p3_A6_e050", "I1_aout5p2_A6_e050", "B3_star_A10_e050"):
        crow = cal_idx.loc[slabel]
        sc = evection_reference_scales(float(crow["m_out"]), float(crow["a_out"]), a_b_res=0.10)
        win = setup_sweep_window(sc, float(crow["A"]), eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
        if slabel == "B3_heavy_A6_e050":
            th_list = [r["theta0_deg"] for r in rec_heavy]
        elif slabel == "B3_star_A10_e050":
            th_list = [r["theta0_deg"] for r in recover_r3_initial_angles(("B3_star_A10_e050",))]
        else:
            # Exact same phases as SEED_R4_IND for I1 and I2
            rng_i = np.random.default_rng(SEED_R4_IND + (1 if "I1" in slabel else 2))
            th_list = [float(rng_i.uniform(0.0, 360.0)) for _ in range(16)]
            # Note: consume remaining 3 angles per phase in ind_points using separate call order below
            rng_i2 = np.random.default_rng(SEED_R4_IND + (1 if "I1" in slabel else 2))
            th_list = []
            for _ in range(16):
                th_list.append(float(rng_i2.uniform(0.0, 360.0)))
                rng_i2.uniform(0.0, 360.0); rng_i2.uniform(0.0, 360.0); rng_i2.uniform(0.0, 360.0)

        for pidx, th0 in enumerate(th_list):
            sol = integrate_empirical_w4b_ode(crow, df_nl, th0, n_out=500)
            cl = classify_evection_r4(
                sol["t_yr"], sol["X"], sol["Y"], sol["a_b_eff"], sc,
                win["t_in"], win["t_res"], disrupted_flag=sol["disrupted"],
            )
            rows.append({
                "system_label": slabel, "ode_model": "empirical_w4b",
                "ab_res_used": float(crow["ab_res_4b_mean"]), "phase_idx": pidx, "theta0_deg": th0,
                "outcome": cl["outcome"], "sustained_capture": cl["sustained_capture"],
                "temporary_capture": cl["temporary_capture"], "ever_captured": cl["ever_captured"],
                "e_max": cl["e_max"], "e_final": cl["e_final"],
            })

    df_ho = pd.DataFrame(rows)
    df_ho.to_csv(os.path.join(R4_DATA_DIR, "b3_higher_order_ode.csv"), index=False)
    for (sl, md), g in df_ho.groupby(["system_label", "ode_model"], sort=False):
        print(
            f"  {sl:20s} {md:16s}: sust={int(g['sustained_capture'].sum()):2d}/16, "
            f"temp={int(g['temporary_capture'].sum()):2d}/16, "
            f"e_max_mean={g['e_max'].mean():.4f}, e_fin_mean={g['e_final'].mean():.4f}",
            flush=True,
        )


def run_mmr_diagnostics() -> None:
    print("\n=== [P4.2] 4:1 & 5:1 binary MMR angle and a_p jump diagnostics ===", flush=True)
    diag_rows = []
    for fname in sorted(os.listdir(R4_TS_DIR)):
        if not fname.endswith(".npz"):
            continue
        if not (fname.startswith("pilot_B3_heavy") or fname.startswith("paired_B3_heavy")):
            continue
        if "ode" in fname:
            continue
        d = np.load(os.path.join(R4_TS_DIR, fname))
        if "phi41_deg" not in d:
            continue
        t = d["t_yr"]
        ap = d["a_p"]
        ab = d["a_b"]
        e = d["e"]
        ratio = ap / np.maximum(ab, 1e-6)
        phi41 = np.radians(d["phi41_deg"])
        phi51 = np.radians(d["phi51_deg"])

        # Measure coherent phase concentration R = |<exp(i*phi)>| in sliding 50-pt windows
        def max_coherence(phi_arr: np.ndarray, wpts: int = 40) -> float:
            if len(phi_arr) < wpts:
                return float("nan")
            z = np.exp(1j * phi_arr)
            cs = np.cumsum(np.insert(z, 0, 0.0))
            means = np.abs((cs[wpts:] - cs[:-wpts]) / float(wpts))
            return float(np.max(means))

        valid = (ap > 0) & np.isfinite(ap)
        ap_v = ap[valid]
        rat_v = ratio[valid]
        # Relative a_p excursion before disruption
        ap_jump_pct = 100.0 * (np.percentile(ap_v, 99) - np.percentile(ap_v, 1)) / np.median(ap_v) if len(ap_v) > 20 else float("nan")
        crosses_41 = bool(np.min(rat_v) <= 2.520 <= np.max(rat_v)) if len(rat_v) > 5 else False
        crosses_51 = bool(np.min(rat_v) <= 2.924 <= np.max(rat_v)) if len(rat_v) > 5 else False
        # Peak FFT frequency of a_p(t) oscillation
        diag_rows.append({
            "file": fname, "n_pts": len(t), "t_end": float(t[-1]),
            "ap_over_ab_min": float(np.min(rat_v)), "ap_over_ab_max": float(np.max(rat_v)),
            "crosses_4to1_2p520": crosses_41, "crosses_5to1_2p924": crosses_51,
            "ap_p99_p01_span_pct": ap_jump_pct,
            "phi41_max_coherence": max_coherence(phi41[valid]),
            "phi51_max_coherence": max_coherence(phi51[valid]),
            "e_max": float(np.nanmax(e)),
            "r_min_star": float(np.nanmin(d["r_star"])) if "r_star" in d else float("nan"),
        })
    df_mmr = pd.DataFrame(diag_rows)
    df_mmr.to_csv(os.path.join(R4_DATA_DIR, "b3_mmr_diagnostics.csv"), index=False)
    print(f"  Saved {len(df_mmr)} MMR diagnostic rows to b3_mmr_diagnostics.csv", flush=True)


def _ind_worker(job: Dict[str, object]) -> Dict[str, object]:
    sc = evection_reference_scales(float(job["m_out"]), float(job["a_out"]), a_b_res=0.10)
    win = setup_sweep_window(sc, float(job["A"]), eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
    mtag = str(job["model_tag"])
    slabel = str(job["system_label"])
    pidx = int(job["phase_idx"])
    save_ts = pidx in (0, 1)

    if mtag == "ode_quad":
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
                os.path.join(R4_TS_DIR, f"ind_{slabel}_{mtag}_p{pidx}.npz"),
                t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"], a_b=sol["a_b"],
            )
        return {
            "system_label": slabel, "m_out": float(job["m_out"]), "a_out": float(job["a_out"]),
            "ap_over_ab_res": float(job["ap_over_ab_res"]), "phase_idx": pidx,
            "model_tag": mtag, "theta0_deg": float(job["theta0_deg"]),
            "outcome": cl["outcome"], "outcome_smooth5": cl["outcome"],
            "ever_captured": cl["ever_captured"], "sustained_capture": cl["sustained_capture"],
            "temporary_capture": cl["temporary_capture"],
            "captured_before_disruption": cl["captured_before_disruption"],
            "e_in": cl["e_in"], "e_max": cl["e_max"], "e_final": cl["e_final"],
            "r_min_star_au": float("nan"), "A_theta_late_deg": cl["A_theta_late_deg"],
            "locked_120": cl["thresh_locked"][120.0], "locked_150": cl["thresh_locked"][150.0],
            "locked_160": cl["thresh_locked"][160.0], "locked_170": cl["thresh_locked"][170.0],
            "wall_sec": time.perf_counter() - t0,
        }

    sol = run_evection_4body_r4(
        a_b0=float(job["a_b0_cal"]), a_p0=sc["a_p_res"], a_out0=float(job["a_out"]), m_out=float(job["m_out"]),
        e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
        t_end=win["t_end"], tau_ab=float(job["tau_ab_cal"]),
        lambda_out0_deg=float(job["lambda_out0_deg"]),
        lambda_b0_deg=float(job["lambda_b0_deg"]),
        M_p0_deg=float(job["M_p0_deg"]),
        init_mode="mean_matched", integrator="whfast", whfast_dt=float(job["whfast_dt"]),
        n_out=500, kick_dt_yr=max(10.0, win["t_end"] / 1200.0),
    )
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
            os.path.join(R4_TS_DIR, f"ind_{slabel}_{mtag}_p{pidx}.npz"),
            t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"],
            a_p=sol["a_p"], a_b=sol["a_b"], theta0_deg=sol["theta0_deg"],
            phi41_deg=sol["phi41_deg"], phi51_deg=sol["phi51_deg"], r_star=sol["r_star"],
        )
    return {
        "system_label": slabel, "m_out": float(job["m_out"]), "a_out": float(job["a_out"]),
        "ap_over_ab_res": float(job["ap_over_ab_res"]), "phase_idx": pidx,
        "model_tag": mtag, "theta0_deg": float(job["theta0_deg"]),
        "outcome": cl["outcome"], "outcome_smooth5": cl_sm["outcome"],
        "ever_captured": cl["ever_captured"], "sustained_capture": cl["sustained_capture"],
        "temporary_capture": cl["temporary_capture"],
        "captured_before_disruption": cl["captured_before_disruption"],
        "e_in": cl["e_in"], "e_max": cl["e_max"], "e_final": cl["e_final"],
        "r_min_star_au": sol["r_min_star"], "A_theta_late_deg": cl["A_theta_late_deg"],
        "locked_120": cl["thresh_locked"][120.0], "locked_150": cl["thresh_locked"][150.0],
        "locked_160": cl["thresh_locked"][160.0], "locked_170": cl["thresh_locked"][170.0],
        "wall_sec": sol["wall_sec"],
    }


def run_independent_points(df_cal: pd.DataFrame) -> None:
    print("\n=== [P4.3] Independent parameter-point validation: I1 (a_out=5.2 AU) & I2 (a_out=4.3 AU) ===", flush=True)
    cal_idx = df_cal.set_index("system_label")
    out_csv = os.path.join(R4_DATA_DIR, "b3_independent_points.csv")
    done = set()
    rows = []
    if os.path.exists(out_csv):
        old = pd.read_csv(out_csv)
        rows = old.to_dict("records")
        for r in rows:
            done.add((r["system_label"], int(r["phase_idx"]), r["model_tag"]))

    jobs: List[Dict[str, object]] = []
    for slabel, seed_off, wdt in [("I1_aout5p2_A6_e050", 1, 2.5e-4), ("I2_aout4p3_A6_e050", 2, 1.25e-4)]:
        crow = cal_idx.loc[slabel]
        rng = np.random.default_rng(SEED_R4_IND + seed_off)
        for pidx in range(16):
            th0 = float(rng.uniform(0.0, 360.0))
            lo0 = float(rng.uniform(0.0, 360.0))
            lb0 = float(rng.uniform(0.0, 360.0))
            mp0 = float(rng.uniform(0.0, 360.0))
            for mtag in ("ode_quad", "4b_mean_exactcal"):
                if (slabel, pidx, mtag) in done:
                    continue
                jobs.append({
                    "system_label": slabel, "m_out": float(crow["m_out"]), "a_out": float(crow["a_out"]),
                    "A": float(crow["A"]), "e0": float(crow["e0"]),
                    "ap_over_ab_res": float(crow["ap_over_ab_res_4b"]),
                    "ab_res_4b": float(crow["ab_res_4b_mean"]),
                    "alpha_w": float(crow["dlnw_dlnab_4b"]),
                    "a_b0_cal": float(crow["a_b0_4b_cal"]),
                    "tau_ab_cal": float(crow["tau_ab_4b_cal"]),
                    "whfast_dt": wdt, "phase_idx": pidx, "model_tag": mtag,
                    "theta0_deg": th0, "lambda_out0_deg": lo0, "lambda_b0_deg": lb0, "M_p0_deg": mp0,
                })

    t0 = time.perf_counter()
    if jobs:
        with ProcessPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_ind_worker, j) for j in jobs]
            for idx, fut in enumerate(as_completed(futs), 1):
                rows.append(fut.result())
                if idx % 8 == 0 or idx == len(jobs):
                    pd.DataFrame(rows).sort_values(["system_label", "model_tag", "phase_idx"]).to_csv(out_csv, index=False)
                    print(f"  Independent points: {idx}/{len(jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)

    df_ind = pd.DataFrame(rows).sort_values(["system_label", "model_tag", "phase_idx"]).reset_index(drop=True)
    df_ind.to_csv(out_csv, index=False)

    # Summarize I1 and I2 paired stats
    sum_rows = []
    for (slabel, mtag), g in df_ind.groupby(["system_label", "model_tag"], sort=False):
        N = len(g)
        n_sust = int((g["outcome"] == "sustained_capture").sum())
        n_temp = int((g["outcome"] == "temporary_capture").sum())
        n_pass = int((g["outcome"] == "passage").sum())
        n_dis = int((g["outcome"] == "disruption").sum())
        n_ind = int((g["outcome"] == "indeterminate").sum())
        n_ever = int(g["ever_captured"].sum())
        p_s, lo_s, hi_s = wilson_ci(n_sust, N)
        p_ev, lo_ev, hi_ev = wilson_ci(n_ever, N)
        p_mcn = float("nan")
        dp = float("nan")
        if mtag != "ode_quad":
            og = df_ind[(df_ind["system_label"] == slabel) & (df_ind["model_tag"] == "ode_quad")].set_index("phase_idx")
            gg = g.set_index("phase_idx")
            o_c = og["sustained_capture"].astype(bool)
            m_c = gg.loc[og.index, "sustained_capture"].astype(bool)
            n10 = int((o_c & ~m_c).sum())
            n01 = int((~o_c & m_c).sum())
            p_mcn = exact_mcnemar_pvalue(n10, n01)
            dp = (m_c.sum() - o_c.sum()) / float(N)
        sum_rows.append({
            "system_label": slabel, "ap_over_ab_res": float(g["ap_over_ab_res"].iloc[0]),
            "model_tag": mtag, "N": N,
            "n_sust": n_sust, "n_sust_sm5": int((g["outcome_smooth5"] == "sustained_capture").sum()),
            "n_temp": n_temp, "n_pass": n_pass, "n_dis": n_dis, "n_indet": n_ind,
            "n_ever_cap": n_ever, "P_sust": p_s, "P_sust_lo": lo_s, "P_sust_hi": hi_s,
            "P_ever": p_ev, "e_max_mean": float(g["e_max"].mean()), "e_final_mean": float(g["e_final"].mean()),
            "delta_P_vs_ode": dp, "mcnemar_p": p_mcn,
        })
    df_isum = pd.DataFrame(sum_rows)
    df_isum.to_csv(os.path.join(R4_DATA_DIR, "b3_independent_summary.csv"), index=False)
    print("\n=== Independent Points I1 & I2 Paired Summary ===", flush=True)
    print(df_isum[["system_label", "ap_over_ab_res", "model_tag", "n_sust", "n_temp", "n_pass", "n_dis", "n_ever_cap", "P_sust", "e_final_mean", "mcnemar_p"]].to_string(index=False), flush=True)


def main() -> None:
    t0 = time.perf_counter()
    df_cal = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_detuning_audit.csv"))
    df_nl = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_nonlinearity_curve.csv"))
    run_higher_order_and_empirical_ode(df_cal, df_nl)
    run_mmr_diagnostics()
    run_independent_points(df_cal)
    wall = time.perf_counter() - t0
    with open(os.path.join(R4_DATA_DIR, "p4_meta.json"), "w") as f:
        json.dump({"stage": "P4_mechanisms_and_ind_points", "prereg_version": PREREG_VERSION, "prereg_commit": PREREG_COMMIT, "wall_sec": wall}, f, indent=2)
    print(f"\nPhase P4 completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
