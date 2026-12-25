"""
Round 05 Stage 1 — Stage A (Neon Independent):
  1. Reconstruct and verify all 16 original phases & labels of I2 (4.3 AU) and controls (3.5 AU, 5.2 AU).
  2. Run the 5 mandated pilot trajectories (I2 phase_idx = 0, 7, 15; 3.5 AU phase_idx = 0; 5.2 AU phase_idx = 0)
     across r4_exact, whfast_dt_half, cadence_4x, and independent adaptive IAS15 (epsilon=1e-9).
  3. Measure both raw osculating and short-period-smoothed classifications, phase convention,
     and true guiding-center evolution R_g(t) vs osculating <a_osc>(t).

Preregistration: v1.0-r5-neon-prereg (commit c137fef2f29f29d488b78839060aef3a16024b3e)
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

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R4_SRC = os.path.join(REPO_ROOT, "round-04", "src")
R3_SRC = os.path.join(REPO_ROOT, "round-03", "src")
for p in (R4_SRC, R3_SRC):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_r4 import (  # noqa: E402
    G_ASTRO,
    SEED_R4_IND,
    _apply_binary_homothety,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    classify_evection_r4,
    evection_reference_scales,
    extract_cartesian_dict,
    recover_r3_initial_angles,
    setup_sweep_window,
    solve_mean_matched_planet_state,
)

PREREG_R5_VERSION = "v1.0-r5-neon-prereg"
PREREG_R5_COMMIT = "c137fef2f29f29d488b78839060aef3a16024b3e"

R5_DIR = os.path.join(REPO_ROOT, "round-05", "neon")
R5_DATA = os.path.join(R5_DIR, "data")
R5_TS = os.path.join(R5_DATA, "timeseries")
os.makedirs(R5_TS, exist_ok=True)


def run_4body_with_rg_tracking(
    a_b0: float,
    a_p0: float,
    a_out0: float,
    m_out: float,
    e_p0: float,
    theta0_deg: float,
    t_end: float,
    tau_ab: float,
    lambda_out0_deg: float,
    lambda_b0_deg: float,
    M_p0_deg: float,
    integrator: str = "whfast",
    whfast_dt: float = 1.25e-4,
    ias15_eps: float = 1e-9,
    n_out: int = 500,
    kick_dt_yr: float = 20.0,
) -> Dict[str, object]:
    """
    Mean-matched 4-body integrator that also records radial distance r_p(t) and orbital
    azimuth phi_p(t) relative to the binary barycenter so true guiding-center radius
    a_g(t) = <r_p> / (1 + 0.5*e^2) and mean osculating <a_osc>(t) are cleanly separated!
    """
    t0_wall = time.perf_counter()
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(lambda_b0_deg))
    sim.move_to_com()

    varpi_p0 = math.radians(lambda_out0_deg + 0.5 * theta0_deg)
    r0, v0, init_diag = solve_mean_matched_planet_state(
        a_b0=a_b0, target_a_g=a_p0, target_e_free=e_p0,
        target_varpi_rad=varpi_p0, lambda_b0_deg=lambda_b0_deg,
        M_p0_deg=M_p0_deg, whfast_dt=min(whfast_dt, 2.5e-4),
    )
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    sim.add(m=m_out, primary=sim.com(), a=a_out0, e=0.0, inc=0.0, Omega=0.0, omega=0.0, M=math.radians(lambda_out0_deg))
    sim.move_to_com()
    cart0 = extract_cartesian_dict(sim)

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
    h_rec = np.empty(n_out + 1)  # specific angular momentum |r x v| around binary barycenter!
    th_rec = np.empty(n_out + 1)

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
        th_rec[idx] = math.degrees((2.0 * th1) % (2.0 * math.pi))

        if (not math.isfinite(ep)) or ep >= 0.90 or ap <= 0.0 or ap > 5.0 * a_p0 or ap * (1.0 - ep) < 1.2 * ab:
            reason = "disrupted"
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
                reason = f"err:{exc}"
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

    return {
        "t_yr": t_rec[:actual_n], "X": X_rec[:actual_n], "Y": Y_rec[:actual_n],
        "e": e_rec[:actual_n], "a_p": ap_rec[:actual_n], "r_p": rp_rec[:actual_n],
        "a_b": ab_rec[:actual_n], "h_spec": h_rec[:actual_n], "theta0_deg": th_rec[:actual_n],
        "r_min_star": r_min_star, "disrupted": disrupted, "reason": reason,
        "wall_sec": time.perf_counter() - t0_wall, "init_cart": cart0, "init_diag": init_diag,
    }


def build_16phase_manifest() -> pd.DataFrame:
    print("=== [Stage A.1] Reconstructing 16-phase manifests for 3.5, 4.3 (I2), 5.2 (I1) AU ===", flush=True)
    df_cal = pd.read_csv(os.path.join(REPO_ROOT, "round-04", "data", "b3_detuning_audit.csv")).set_index("system_label")
    df_ind = pd.read_csv(os.path.join(REPO_ROOT, "round-04", "data", "b3_independent_points.csv"))
    df_ho = pd.read_csv(os.path.join(REPO_ROOT, "round-04", "data", "b3_higher_order_ode.csv"))
    df_p3 = pd.read_csv(os.path.join(REPO_ROOT, "round-04", "data", "b3_paired_16_original.csv"))

    rows = []
    # 3.5 AU (original 16)
    rec35 = recover_r3_initial_angles(("B3_heavy_A6_e050",))
    c35 = df_cal.loc["B3_heavy_A6_e050"]
    for r in rec35:
        pidx = int(r["phase_idx"])
        r4_4b = df_p3[(df_p3["model_tag"] == "4b_mean_exactcal_dt125e4") & (df_p3["phase_idx"] == pidx)].iloc[0]
        r4_em = df_ho[(df_ho["system_label"] == "B3_heavy_A6_e050") & (df_ho["ode_model"] == "empirical_w4b") & (df_ho["phase_idx"] == pidx)].iloc[0]
        rows.append({
            "system_label": "B3_heavy_A6_e050", "a_out": 3.5, "phase_idx": pidx,
            "theta0_deg": r["theta0_deg"], "lambda_out0_deg": r["lambda_out0_deg"],
            "lambda_b0_deg": r["lambda_b0_deg"], "M_p0_deg": r["M_p0_deg"],
            "a_p_res": float(c35["a_p_res"]), "e0": float(c35["e0"]),
            "a_b0_4b_cal": float(c35["a_b0_4b_cal"]), "ab_res_4b": float(c35["ab_res_4b_mean"]),
            "alpha_w": float(c35["dlnw_dlnab_4b"]), "tau_ab_4b_cal": float(c35["tau_ab_4b_cal"]),
            "t_in": float(c35["t_in"]), "t_res": float(c35["t_res"]), "t_end": float(c35["t_end"]),
            "whfast_dt_r4": 1.25e-4,
            "r4_emp1d_outcome": str(r4_em["outcome"]), "r4_emp1d_efin": float(r4_em["e_final"]),
            "r4_4body_outcome": str(r4_4b["outcome"]), "r4_4body_efin": float(r4_4b["e_final"]),
            "theta0_r4_diff_deg": abs(float(r["theta0_deg"]) - float(r4_4b["theta0_deg"])),
        })

    # 4.3 AU (I2) and 5.2 AU (I1)
    for slabel, aout, seed_off, wdt in [
        ("I2_aout4p3_A6_e050", 4.3, 2, 1.25e-4),
        ("I1_aout5p2_A6_e050", 5.2, 1, 2.5e-4),
    ]:
        crow = df_cal.loc[slabel]
        rng = np.random.default_rng(SEED_R4_IND + seed_off)
        for pidx in range(16):
            th0 = float(rng.uniform(0.0, 360.0))
            lo0 = float(rng.uniform(0.0, 360.0))
            lb0 = float(rng.uniform(0.0, 360.0))
            mp0 = float(rng.uniform(0.0, 360.0))
            r4_4b = df_ind[(df_ind["system_label"] == slabel) & (df_ind["model_tag"] == "4b_mean_exactcal") & (df_ind["phase_idx"] == pidx)].iloc[0]
            r4_em = df_ho[(df_ho["system_label"] == slabel) & (df_ho["ode_model"] == "empirical_w4b") & (df_ho["phase_idx"] == pidx)].iloc[0]
            rows.append({
                "system_label": slabel, "a_out": aout, "phase_idx": pidx,
                "theta0_deg": th0, "lambda_out0_deg": lo0, "lambda_b0_deg": lb0, "M_p0_deg": mp0,
                "a_p_res": float(crow["a_p_res"]), "e0": float(crow["e0"]),
                "a_b0_4b_cal": float(crow["a_b0_4b_cal"]), "ab_res_4b": float(crow["ab_res_4b_mean"]),
                "alpha_w": float(crow["dlnw_dlnab_4b"]), "tau_ab_4b_cal": float(crow["tau_ab_4b_cal"]),
                "t_in": float(crow["t_in"]), "t_res": float(crow["t_res"]), "t_end": float(crow["t_end"]),
                "whfast_dt_r4": wdt,
                "r4_emp1d_outcome": str(r4_em["outcome"]), "r4_emp1d_efin": float(r4_em["e_final"]),
                "r4_4body_outcome": str(r4_4b["outcome"]), "r4_4body_efin": float(r4_4b["e_final"]),
                "theta0_r4_diff_deg": abs(th0 - float(r4_4b["theta0_deg"])),
            })

    df_man = pd.DataFrame(rows)
    out_csv = os.path.join(R5_DATA, "r4_16phase_manifest.csv")
    df_man.to_csv(out_csv, index=False)
    max_err = float(df_man["theta0_r4_diff_deg"].max())
    print(f"  Exported {len(df_man)} manifest rows (max |theta0_diff| = {max_err:.3e} deg)", flush=True)
    assert max_err < 1e-12
    return df_man


def _pilot_worker(job: Dict[str, object]) -> Dict[str, object]:
    sc = evection_reference_scales(0.03, float(job["a_out"]), a_b_res=0.10)
    var = str(job["variant"])
    slabel = str(job["system_label"])
    pidx = int(job["phase_idx"])
    wdt_r4 = float(job["whfast_dt_r4"])

    if var == "r4_exact":
        integrator, wdt, n_out = "whfast", wdt_r4, 500
    elif var == "whfast_dt_half":
        integrator, wdt, n_out = "whfast", 0.5 * wdt_r4, 500
    elif var == "cadence_4x":
        integrator, wdt, n_out = "whfast", wdt_r4, 2000
    elif var == "ias15_eps1e9":
        integrator, wdt, n_out = "ias15", wdt_r4, 2000
    else:
        raise ValueError(var)

    sol = run_4body_with_rg_tracking(
        a_b0=float(job["a_b0_4b_cal"]), a_p0=float(job["a_p_res"]), a_out0=float(job["a_out"]),
        m_out=0.03, e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
        t_end=float(job["t_end"]), tau_ab=float(job["tau_ab_4b_cal"]),
        lambda_out0_deg=float(job["lambda_out0_deg"]),
        lambda_b0_deg=float(job["lambda_b0_deg"]),
        M_p0_deg=float(job["M_p0_deg"]),
        integrator=integrator, whfast_dt=wdt, ias15_eps=1e-9,
        n_out=n_out, kick_dt_yr=max(10.0, float(job["t_end"]) / 1200.0),
    )
    ab_eff = 0.10 * ((sol["a_b"] / float(job["ab_res_4b"])) ** (float(job["alpha_w"]) / 2.0))
    cl_raw = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        float(job["t_in"]), float(job["t_res"]), disrupted_flag=bool(sol["disrupted"]),
    )
    # Short-period smoothed mean elements (5 pts for n_out=500, 15 pts for n_out=2000)
    sm_pts = 5 if n_out == 500 else 15
    cl_sm = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        float(job["t_in"]), float(job["t_res"]), disrupted_flag=bool(sol["disrupted"]),
        smooth_window_pts=sm_pts,
    )

    # Compute start vs end guiding-center a_g = <r_p> / (1 + 0.5*<e_sm>^2) AND mean osculating <a_osc>
    k_win = max(25, len(sol["t_yr"]) // 12)
    # Use smoothed e for guiding-center conversion
    ker = np.ones(sm_pts) / float(sm_pts)
    e_sm = np.hypot(np.convolve(sol["X"], ker, mode="same"), np.convolve(sol["Y"], ker, mode="same"))
    ag_start = float(np.mean(sol["r_p"][:k_win])) / (1.0 + 0.5 * float(np.mean(e_sm[:k_win]) ** 2))
    ag_end = float(np.mean(sol["r_p"][-k_win:])) / (1.0 + 0.5 * float(np.mean(e_sm[-k_win:]) ** 2))
    aosc_start = float(np.mean(sol["a_p"][:k_win]))
    aosc_end = float(np.mean(sol["a_p"][-k_win:]))
    # Also compute Keplerian-equivalent a_h = h^2 / (mu * (1 - e^2))!
    h_start = float(np.mean(sol["h_spec"][:k_win]))
    h_end = float(np.mean(sol["h_spec"][-k_win:]))
    ah_start = (h_start**2) / (G_ASTRO * (1.0 - float(np.mean(e_sm[:k_win]) ** 2)))
    ah_end = (h_end**2) / (G_ASTRO * (1.0 - float(np.mean(e_sm[-k_win:]) ** 2)))

    np.savez_compressed(
        os.path.join(R5_TS, f"pilot_{slabel}_p{pidx}_{var}.npz"),
        t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"],
        a_p=sol["a_p"], r_p=sol["r_p"], a_b=sol["a_b"], h_spec=sol["h_spec"],
    )

    return {
        "system_label": slabel, "a_out": float(job["a_out"]), "phase_idx": pidx,
        "variant": var, "integrator": integrator, "whfast_dt": wdt if integrator == "whfast" else float("nan"),
        "n_out": n_out, "theta0_deg": float(job["theta0_deg"]),
        "outcome_raw": cl_raw["outcome"], "outcome_mean_sm": cl_sm["outcome"],
        "ever_captured": cl_raw["ever_captured"], "sustained_capture": cl_raw["sustained_capture"],
        "temporary_capture": cl_raw["temporary_capture"], "disrupted": bool(sol["disrupted"]),
        "e_in": cl_raw["e_in"], "e_max": cl_raw["e_max"], "e_final": cl_raw["e_final"],
        "e_final_mean_sm": cl_sm["e_final"],
        "A_theta_raw_deg": cl_raw["A_theta_late_deg"], "A_theta_sm_deg": cl_sm["A_theta_late_deg"],
        "a_g_start": ag_start, "a_g_end": ag_end, "delta_ag_pct": 100.0 * (ag_end - ag_start) / ag_start,
        "a_osc_start": aosc_start, "a_osc_end": aosc_end, "delta_aosc_pct": 100.0 * (aosc_end - aosc_start) / aosc_start,
        "a_h_start": ah_start, "a_h_end": ah_end, "delta_ah_pct": 100.0 * (ah_end - ah_start) / ah_start,
        "r_min_star_au": sol["r_min_star"], "wall_sec": sol["wall_sec"],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["whfast", "ias15", "all"], default="all")
    args = parser.parse_args()
    t0 = time.perf_counter()

    df_man = build_16phase_manifest()

    # Exact 5 mandated pilots: I2 (phase_idx=0, 7, 15) + 3.5 AU (p=0) + 5.2 AU (p=0)
    pilots = [
        ("I2_aout4p3_A6_e050", 0),
        ("I2_aout4p3_A6_e050", 7),
        ("I2_aout4p3_A6_e050", 15),
        ("B3_heavy_A6_e050", 0),
        ("I1_aout5p2_A6_e050", 0),
    ]
    if args.mode == "whfast":
        variants = ["r4_exact", "whfast_dt_half", "cadence_4x"]
    elif args.mode == "ias15":
        variants = ["ias15_eps1e9"]
    else:
        variants = ["r4_exact", "whfast_dt_half", "cadence_4x", "ias15_eps1e9"]

    out_csv = os.path.join(R5_DATA, "stageA_pilot_convergence.csv")
    rows = []
    done = set()
    if os.path.exists(out_csv):
        old = pd.read_csv(out_csv)
        rows = old.to_dict("records")
        for r in rows:
            done.add((r["system_label"], int(r["phase_idx"]), r["variant"]))

    jobs = []
    for sl, pidx in pilots:
        base = df_man[(df_man["system_label"] == sl) & (df_man["phase_idx"] == pidx)].iloc[0].to_dict()
        for v in variants:
            if (sl, pidx, v) not in done:
                jobs.append({**base, "variant": v})

    print(f"\n=== [Stage A.2] Running {len(jobs)} pilot jobs (mode={args.mode}) across 4 cores ===", flush=True)
    if jobs:
        with ProcessPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_pilot_worker, j) for j in jobs]
            for idx, fut in enumerate(as_completed(futs), 1):
                res = fut.result()
                rows.append(res)
                pd.DataFrame(rows).sort_values(["a_out", "phase_idx", "variant"]).to_csv(out_csv, index=False)
                print(
                    f"  [{idx:2d}/{len(jobs)}] a_out={res['a_out']:.1f} p={res['phase_idx']:2d} {res['variant']:14s} -> "
                    f"raw={res['outcome_raw']:17s} sm={res['outcome_mean_sm']:17s} "
                    f"e_fin={res['e_final']:.4f} (sm={res['e_final_mean_sm']:.4f}) "
                    f"d_ag={res['delta_ag_pct']:+.2f}% d_aosc={res['delta_aosc_pct']:+.2f}% ({res['wall_sec']:.1f}s)",
                    flush=True,
                )

    wall = time.perf_counter() - t0
    meta_p = os.path.join(R5_DATA, f"stageA_{args.mode}_meta.json")
    with open(meta_p, "w") as f:
        json.dump({"stage": f"StageA_{args.mode}", "prereg_version": PREREG_R5_VERSION, "prereg_commit": PREREG_R5_COMMIT, "wall_sec": wall}, f, indent=2)
    print(f"\nStage A ({args.mode}) completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
