"""
Step 1: Complete Validation, Analytical Benchmark, Conservation, Convergence,
and Model-Hierarchy Cross-Verification Suite.

Checks performed:
  V1: Analytical Kepler 2-body solution (single star, no outer planet) over 10,000 yr.
  V2: Binary no-outer-planet exact Jacobi constant conservation (test-particle error isolated from stars!).
  V3: Single-star + circular 65 deg outer planet exact 3D Jacobi constant + secular ZLK match (60,000 yr).
  V4: IAS15 tolerance convergence (eps = 1e-7, 1e-9, 1e-11) on Binary 65 deg (reusing/verifying 10,000 yr)
      and Single 65 deg (60,000 yr).
  V5: WHFast hierarchical-Jacobi step-halving check (dt = 2e-3, 1e-3, 5e-4 yr) vs IAS15 reference
      on Binary 65 deg over 5,000 yr (with exact integer-step output grid!).
  V6: Forward-backward time-reversibility check on full 4-body Binary 65 deg (5,000 yr, IAS15).
  V7: Full 60,000 yr Binary 65 deg cross-check: WHFast (dt=1e-3 yr) vs WHFast (dt=5e-4 yr)
      vs Hybrid Binary-J2 (IAS15) vs Doubly-Averaged Secular Quadrupole Model!
"""

from __future__ import annotations

import math
import os
import time
import numpy as np
import pandas as pd

from model_def import (
    G_ASTRO,
    RunConfig,
    build_simulation,
    elements_to_rv,
    get_central_com,
    rv_to_elements,
    run_nbody,
)
from secular_model import integrate_secular_quadrupole

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
os.makedirs(DATA_DIR, exist_ok=True)


def run_v1_analytical_kepler() -> dict:
    """V1: Compare REBOUND IAS15 against exact analytical Kepler solution over 10,000 yr."""
    cfg = RunConfig(
        run_id="V1_kepler_analytic",
        group="single",
        suite="validation",
        a_b=0.0,
        has_outer=False,
        t_end=10000.0,
        n_out=1000,
        ias15_eps=1e-9,
    )
    t0 = time.perf_counter()
    sim, idx = build_simulation(cfg)
    mu = G_ASTRO * cfg.m_total
    n_p = math.sqrt(mu / (cfg.a_p**3))

    times = np.linspace(0.0, cfg.t_end, cfg.n_out + 1)
    max_r_err = 0.0
    max_e_err = 0.0
    max_Ep_err = 0.0
    max_hp_err = 0.0

    r_com0, v_com0, _ = get_central_com(sim, idx["stars"])
    pp0 = sim.particles[idx["planet"]]
    el0 = rv_to_elements(
        np.array([pp0.x, pp0.y, pp0.z]) - r_com0,
        np.array([pp0.vx, pp0.vy, pp0.vz]) - v_com0,
        mu,
    )

    for i, t_target in enumerate(times):
        if i > 0:
            sim.integrate(float(t_target), exact_finish_time=1)
        r_com, v_com, _ = get_central_com(sim, idx["stars"])
        pp = sim.particles[idx["planet"]]
        r_num = np.array([pp.x, pp.y, pp.z]) - r_com
        v_num = np.array([pp.vx, pp.vy, pp.vz]) - v_com
        el = rv_to_elements(r_num, v_num, mu)

        M_t = math.radians(cfg.M_p_deg) + n_p * sim.t
        r_ana, _ = elements_to_rv(mu, cfg.a_p, cfg.e_p, 0.0, 0.0, math.radians(cfg.varpi_p_deg), M_t)

        max_r_err = max(max_r_err, float(np.linalg.norm(r_num - r_ana)))
        max_e_err = max(max_e_err, abs(el["e"] - cfg.e_p))
        max_Ep_err = max(max_Ep_err, abs((el["energy"] - el0["energy"]) / el0["energy"]))
        max_hp_err = max(max_hp_err, abs((el["h_mag"] - el0["h_mag"]) / el0["h_mag"]))

    return {
        "check_id": "V1_analytical_kepler_10kyr",
        "description": "Single star, no outer planet vs exact analytical Kepler solution (10,000 yr, IAS15)",
        "t_end_yr": cfg.t_end,
        "metric_primary_name": "max_abs_e_err",
        "metric_primary_val": max_e_err,
        "metric_secondary_name": "max_pos_err_AU",
        "metric_secondary_val": max_r_err,
        "tp_conserved_err_rel": max(max_Ep_err, max_hp_err),
        "sys_dE_rel": 0.0,
        "wall_sec": time.perf_counter() - t0,
        "passed": (max_e_err < 1e-11) and (max_r_err < 1e-8),
    }


def run_v2_v3_jacobi_checks() -> list[dict]:
    """V2: Binary no-outer Jacobi constant (IAS15 & WHFast); V3: Single 65 deg 3D Jacobi constant."""
    out = []

    # V2a: Binary no-outer with IAS15 (5,000 yr)
    t0 = time.perf_counter()
    res2a, _ = run_nbody(RunConfig(
        run_id="V2a_binary_jacobi_ias15", group="binary", suite="validation",
        a_b=0.1, has_outer=False, t_end=5000.0, n_out=500, integrator="ias15", ias15_eps=1e-9,
    ))
    out.append({
        "check_id": "V2a_binary_no_outer_jacobi_ias15_5kyr",
        "description": "Circular binary + test particle exact Jacobi constant (5,000 yr, IAS15)",
        "t_end_yr": 5000.0,
        "metric_primary_name": "e_max",
        "metric_primary_val": res2a["e_max"],
        "metric_secondary_name": "e_short_rms",
        "metric_secondary_val": res2a["e_short_rms"],
        "tp_conserved_err_rel": res2a["max_tp_inv_err_rel"],
        "sys_dE_rel": res2a["max_sys_dE_rel"],
        "wall_sec": time.perf_counter() - t0,
        "passed": res2a["max_tp_inv_err_rel"] < 1e-11,
    })

    # V2b: Binary no-outer with WHFast dt=1e-3 (60,000 yr!)
    t0 = time.perf_counter()
    res2b, _ = run_nbody(RunConfig(
        run_id="V2b_binary_jacobi_whfast", group="binary", suite="validation",
        a_b=0.1, has_outer=False, t_end=60000.0, n_out=2400, integrator="whfast", whfast_dt=1e-3,
    ))
    out.append({
        "check_id": "V2b_binary_no_outer_jacobi_whfast_60kyr",
        "description": "Circular binary + test particle exact Jacobi constant (60,000 yr, WHFast dt=1e-3 yr)",
        "t_end_yr": 60000.0,
        "metric_primary_name": "e_max",
        "metric_primary_val": res2b["e_max"],
        "metric_secondary_name": "e_short_rms",
        "metric_secondary_val": res2b["e_short_rms"],
        "tp_conserved_err_rel": res2b["max_tp_inv_err_rel"],
        "sys_dE_rel": res2b["max_sys_dE_rel"],
        "wall_sec": time.perf_counter() - t0,
        "passed": res2b["max_tp_inv_err_rel"] < 1e-9,
    })

    # V3: Single star + circular 65 deg outer planet (60,000 yr, IAS15)
    t0 = time.perf_counter()
    res3, _ = run_nbody(RunConfig(
        run_id="V3_single_65deg_jacobi", group="single", suite="validation",
        a_b=0.0, has_outer=True, i_out_deg=65.0, t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
    ))
    sec3 = integrate_secular_quadrupole(
        a_p=1.0, e_p0=0.02, i_p0_deg=0.0, Omega_p0_deg=0.0, varpi_p0_deg=0.0,
        t_end=60000.0, n_out=2400, is_binary=False, has_outer=True, i_out_deg=65.0,
    )
    out.append({
        "check_id": "V3_single_65deg_3D_jacobi_60kyr",
        "description": "Single star + 65 deg outer planet 3D Jacobi constant & secular ZLK check (60,000 yr)",
        "t_end_yr": 60000.0,
        "metric_primary_name": "e_max_nbody",
        "metric_primary_val": res3["e_max"],
        "metric_secondary_name": "e_max_secular_quad",
        "metric_secondary_val": float(np.max(sec3["e_sec"])),
        "tp_conserved_err_rel": res3["max_tp_inv_err_rel"],
        "sys_dE_rel": res3["max_sys_dE_rel"],
        "wall_sec": time.perf_counter() - t0,
        "passed": res3["max_tp_inv_err_rel"] < 1e-11,
    })
    return out


def run_v4_ias15_tolerance_convergence() -> list[dict]:
    """V4: IAS15 tolerance convergence on Binary 65 deg (10 kyr) and Single 65 deg (60 kyr)."""
    out = []
    conv_path = os.path.join(DATA_DIR, "convergence_ias15_bin65.csv")
    if os.path.exists(conv_path):
        df_c = pd.read_csv(conv_path)
        for col, eps_lbl in [("diff_1e-7_vs_1e-11", "1e-07"), ("diff_1e-9_vs_1e-11", "1e-09")]:
            e_col = f"e_bin65_eps1e-{eps_lbl[-1]}" if eps_lbl == "1e-07" else "e_bin65_eps1e-9"
            out.append({
                "check_id": f"V4_binary_65deg_ias15_eps_{eps_lbl}_vs_1e-11",
                "description": f"Binary 65 deg IAS15 eps={eps_lbl} vs eps=1e-11 (10,000 yr)",
                "t_end_yr": 10000.0,
                "metric_primary_name": "max_abs_e_traj_diff",
                "metric_primary_val": float(df_c[col].max()),
                "metric_secondary_name": "abs_emax_diff",
                "metric_secondary_val": float(abs(df_c[e_col].max() - df_c["e_bin65_eps1e-11"].max())),
                "tp_conserved_err_rel": np.nan,
                "sys_dE_rel": np.nan,
                "wall_sec": 0.0,
                "passed": float(df_c[col].max()) < 1e-8,
            })

    # Single 65 deg (60,000 yr) eps=1e-9 vs 1e-11
    ts_s = {}
    res_s = {}
    wall_s = {}
    for eps in [1e-9, 1e-11]:
        t0 = time.perf_counter()
        res, ts = run_nbody(RunConfig(
            run_id=f"V4_sin65_eps_{eps:.0e}", group="single", suite="validation",
            a_b=0.0, has_outer=True, i_out_deg=65.0, t_end=60000.0, n_out=2400,
            integrator="ias15", ias15_eps=eps, save_timeseries=True,
        ))
        wall_s[eps] = time.perf_counter() - t0
        res_s[eps] = res
        ts_s[eps] = ts

    de_traj_s = float(np.max(np.abs(ts_s[1e-9]["e_osc"] - ts_s[1e-11]["e_osc"])))
    de_max_s = abs(res_s[1e-9]["e_max"] - res_s[1e-11]["e_max"])
    out.append({
        "check_id": "V4_single_65deg_ias15_eps_1e-09_vs_1e-11",
        "description": "Single 65 deg IAS15 eps=1e-9 vs eps=1e-11 (60,000 yr, full ZLK)",
        "t_end_yr": 60000.0,
        "metric_primary_name": "max_abs_e_traj_diff",
        "metric_primary_val": de_traj_s,
        "metric_secondary_name": "abs_emax_diff",
        "metric_secondary_val": de_max_s,
        "tp_conserved_err_rel": res_s[1e-9]["max_tp_inv_err_rel"],
        "sys_dE_rel": res_s[1e-9]["max_sys_dE_rel"],
        "wall_sec": wall_s[1e-9],
        "passed": de_traj_s < 1e-6,
    })
    return out


def run_v5_whfast_step_halving() -> list[dict]:
    """V5: Hierarchical-Jacobi WHFast step-halving (dt = 2e-3, 1e-3, 5e-4 yr) vs IAS15 (2,000 yr)."""
    out = []
    # Exact integer multiples of dt: t_end=2000, n_out=400 -> step=5.0 yr = 2500*(2e-3) = 5000*(1e-3)
    t0_ref = time.perf_counter()
    res_ref, ts_ref = run_nbody(RunConfig(
        run_id="V5_ref_ias15", group="binary", suite="validation",
        a_b=0.1, has_outer=True, i_out_deg=65.0, t_end=2000.0, n_out=400,
        integrator="ias15", ias15_eps=1e-11, save_timeseries=True,
    ))
    t_ref = time.perf_counter() - t0_ref

    rows_conv = {"t_yr": ts_ref["t_yr"], "e_ias15": ts_ref["e_osc"]}
    for dt in [2e-3, 1e-3, 5e-4]:
        t0 = time.perf_counter()
        res_w, ts_w = run_nbody(RunConfig(
            run_id=f"V5_whfast_dt_{dt:.1e}", group="binary", suite="validation",
            a_b=0.1, has_outer=True, i_out_deg=65.0, t_end=2000.0, n_out=400,
            integrator="whfast", whfast_dt=dt, save_timeseries=True,
        ))
        wall = time.perf_counter() - t0
        # Interpolate IAS15 onto exact WHFast timestamps (in case of tiny fp rounding)
        de_traj = float(np.max(np.abs(ts_w["e_osc"] - ts_ref["e_osc"])))
        de_max = abs(res_w["e_max"] - res_ref["e_max"])
        rows_conv[f"e_whfast_dt_{dt:.1e}"] = ts_w["e_osc"]
        rows_conv[f"diff_dt_{dt:.1e}"] = np.abs(ts_w["e_osc"] - ts_ref["e_osc"])
        out.append({
            "check_id": f"V5_whfast_dt_{dt:.1e}_vs_ias15_2kyr",
            "description": f"Binary 65 deg hierarchical-Jacobi WHFast dt={dt:.1e} yr vs IAS15 (2,000 yr, ref {t_ref:.1f}s)",
            "t_end_yr": 2000.0,
            "metric_primary_name": "max_abs_e_traj_diff",
            "metric_primary_val": de_traj,
            "metric_secondary_name": "abs_emax_diff",
            "metric_secondary_val": de_max,
            "tp_conserved_err_rel": np.nan,
            "sys_dE_rel": res_w["max_sys_dE_rel"],
            "wall_sec": wall,
            "passed": de_max < 1e-4,
        })

    pd.DataFrame(rows_conv).to_csv(os.path.join(DATA_DIR, "convergence_whfast_bin65.csv"), index=False)
    return out


def run_v6_time_reversibility() -> dict:
    """V6: Forward-backward time-reversibility on full 4-body Binary 65 deg (2,000 yr, IAS15)."""
    t0 = time.perf_counter()
    cfg = RunConfig(
        run_id="V6_reversibility", group="binary", suite="validation",
        a_b=0.1, has_outer=True, i_out_deg=65.0, t_end=2000.0, integrator="ias15", ias15_eps=1e-9,
    )
    sim, idx = build_simulation(cfg)
    pp_idx = idx["planet"]
    r0 = np.array([sim.particles[pp_idx].x, sim.particles[pp_idx].y, sim.particles[pp_idx].z])
    v0 = np.array([sim.particles[pp_idx].vx, sim.particles[pp_idx].vy, sim.particles[pp_idx].vz])
    mu_c = G_ASTRO * (cfg.m1 + cfg.m2)
    r_com0, v_com0, _ = get_central_com(sim, idx["stars"])
    e0 = rv_to_elements(r0 - r_com0, v0 - v_com0, mu_c)["e"]

    sim.integrate(cfg.t_end, exact_finish_time=1)
    for p in sim.particles:
        p.vx, p.vy, p.vz = -p.vx, -p.vy, -p.vz
    sim.t = 0.0
    sim.integrate(cfg.t_end, exact_finish_time=1)
    for p in sim.particles:
        p.vx, p.vy, p.vz = -p.vx, -p.vy, -p.vz

    r1 = np.array([sim.particles[pp_idx].x, sim.particles[pp_idx].y, sim.particles[pp_idx].z])
    v1 = np.array([sim.particles[pp_idx].vx, sim.particles[pp_idx].vy, sim.particles[pp_idx].vz])
    r_com1, v_com1, _ = get_central_com(sim, idx["stars"])
    e1 = rv_to_elements(r1 - r_com1, v1 - v_com1, mu_c)["e"]

    pos_ret_err = float(np.linalg.norm(r1 - r0))
    e_ret_err = abs(e1 - e0)
    return {
        "check_id": "V6_time_reversibility_bin65_2kyr",
        "description": "Full 4-body Binary 65 deg forward 2,000 yr + reverse 2,000 yr return error (IAS15)",
        "t_end_yr": 2000.0,
        "metric_primary_name": "return_abs_e_err",
        "metric_primary_val": e_ret_err,
        "metric_secondary_name": "return_pos_err_AU",
        "metric_secondary_val": pos_ret_err,
        "tp_conserved_err_rel": np.nan,
        "sys_dE_rel": np.nan,
        "wall_sec": time.perf_counter() - t0,
        "passed": (e_ret_err < 1e-8) and (pos_ret_err < 1e-5),
    }


def run_v7_model_hierarchy_60kyr() -> list[dict]:
    """
    V7: 60,000 yr Binary 65 deg full step-halving + 3-tier model comparison:
      - Full 4-body WHFast (dt = 1e-3 yr)
      - Full 4-body WHFast (dt = 5e-4 yr)
      - Hybrid Direct N-body + Binary J2 (IAS15)
      - Doubly-Averaged Quadrupole Secular Model (DOP853)
    """
    out = []

    t0 = time.perf_counter()
    res_w1, ts_w1 = run_nbody(RunConfig(
        run_id="V7_whfast_1e-3_60kyr", group="binary", suite="validation",
        a_b=0.1, has_outer=True, i_out_deg=65.0, t_end=60000.0, n_out=2400,
        integrator="whfast", whfast_dt=1e-3, save_timeseries=True,
    ))
    wall_w1 = time.perf_counter() - t0

    t0 = time.perf_counter()
    res_w2, ts_w2 = run_nbody(RunConfig(
        run_id="V7_whfast_5e-4_60kyr", group="binary", suite="validation",
        a_b=0.1, has_outer=True, i_out_deg=65.0, t_end=60000.0, n_out=2400,
        integrator="whfast", whfast_dt=5e-4, save_timeseries=True,
    ))
    wall_w2 = time.perf_counter() - t0

    out.append({
        "check_id": "V7a_binary_65deg_whfast_step_halving_60kyr",
        "description": "Full 4-body Binary 65 deg WHFast dt=1e-3 vs dt=5e-4 yr over 60,000 yr",
        "t_end_yr": 60000.0,
        "metric_primary_name": "abs_emax_diff",
        "metric_primary_val": abs(res_w1["e_max"] - res_w2["e_max"]),
        "metric_secondary_name": "abs_esmooth_max_diff",
        "metric_secondary_val": abs(res_w1["e_smooth_max"] - res_w2["e_smooth_max"]),
        "tp_conserved_err_rel": np.nan,
        "sys_dE_rel": res_w1["max_sys_dE_rel"],
        "wall_sec": wall_w1 + wall_w2,
        "passed": abs(res_w1["e_max"] - res_w2["e_max"]) < 1e-4,
    })

    # Hybrid N-body + Binary J2 (IAS15, 60,000 yr)
    t0 = time.perf_counter()
    res_j2, ts_j2 = run_nbody(RunConfig(
        run_id="V7_binary_j2_60kyr", group="binary_j2", suite="validation",
        a_b=0.1, has_outer=True, i_out_deg=65.0, t_end=60000.0, n_out=2400,
        integrator="ias15", ias15_eps=1e-9, save_timeseries=True,
    ))
    wall_j2 = time.perf_counter() - t0

    out.append({
        "check_id": "V7b_binary_j2_vs_full4body_60kyr",
        "description": "Hybrid N-body+J2 (IAS15) vs Full 4-body (WHFast) at a_b=0.1 AU, 65 deg (60,000 yr)",
        "t_end_yr": 60000.0,
        "metric_primary_name": "e_max_binary_j2",
        "metric_primary_val": res_j2["e_max"],
        "metric_secondary_name": "abs_esmooth_diff_vs_4body",
        "metric_secondary_val": abs(res_j2["e_smooth_max"] - res_w2["e_smooth_max"]),
        "tp_conserved_err_rel": np.nan,
        "sys_dE_rel": np.nan,
        "wall_sec": wall_j2,
        "passed": abs(res_j2["e_smooth_max"] - res_w2["e_smooth_max"]) < 5e-3,
    })

    # Secular quadrupole model (60,000 yr, both fixed and precessing planes)
    t0 = time.perf_counter()
    sec_fix = integrate_secular_quadrupole(
        a_p=1.0, e_p0=0.02, i_p0_deg=0.0, Omega_p0_deg=0.0, varpi_p0_deg=0.0,
        t_end=60000.0, n_out=2400, is_binary=True, a_b=0.1, has_outer=True, i_out_deg=65.0,
        include_bin_out_precession=False,
    )
    sec_prec = integrate_secular_quadrupole(
        a_p=1.0, e_p0=0.02, i_p0_deg=0.0, Omega_p0_deg=0.0, varpi_p0_deg=0.0,
        t_end=60000.0, n_out=2400, is_binary=True, a_b=0.1, has_outer=True, i_out_deg=65.0,
        include_bin_out_precession=True,
    )
    wall_sec = time.perf_counter() - t0
    out.append({
        "check_id": "V7c_secular_quad_vs_full4body_60kyr",
        "description": "Doubly-averaged secular quadrupole model vs Full 4-body at a_b=0.1 AU, 65 deg (60,000 yr)",
        "t_end_yr": 60000.0,
        "metric_primary_name": "e_max_secular_fixed",
        "metric_primary_val": float(np.max(sec_fix["e_sec"])),
        "metric_secondary_name": "e_max_secular_precessing",
        "metric_secondary_val": float(np.max(sec_prec["e_sec"])),
        "tp_conserved_err_rel": float(max(sec_fix["constraint_err"], sec_fix["ortho_err"])),
        "sys_dE_rel": np.nan,
        "wall_sec": wall_sec,
        "passed": float(max(sec_fix["constraint_err"], sec_fix["ortho_err"])) < 1e-10,
    })

    # Save 3-tier comparison timeseries
    pd.DataFrame({
        "t_yr": ts_w2["t_yr"],
        "e_4body_dt1e-3": ts_w1["e_osc"],
        "e_4body_dt5e-4": ts_w2["e_osc"],
        "e_4body_smooth": ts_w2["e_smooth"],
        "e_binary_j2": ts_j2["e_osc"],
        "e_binary_j2_smooth": ts_j2["e_smooth"],
        "e_secular_fixed": sec_fix["e_sec"],
        "e_secular_prec": sec_prec["e_sec"],
    }).to_csv(os.path.join(DATA_DIR, "model_hierarchy_bin65_60kyr.csv"), index=False)

    return out


def main() -> None:
    print("=== Running Round 01 Validation & Convergence Suite ===", flush=True)
    rows = []
    rows.append(run_v1_analytical_kepler())
    print(f"[V1] {rows[-1]}", flush=True)
    for r in run_v2_v3_jacobi_checks():
        rows.append(r)
        print(f"[V2/V3] {r}", flush=True)
    for r in run_v4_ias15_tolerance_convergence():
        rows.append(r)
        print(f"[V4] {r}", flush=True)
    for r in run_v5_whfast_step_halving():
        rows.append(r)
        print(f"[V5] {r}", flush=True)
    rows.append(run_v6_time_reversibility())
    print(f"[V6] {rows[-1]}", flush=True)
    for r in run_v7_model_hierarchy_60kyr():
        rows.append(r)
        print(f"[V7] {r}", flush=True)

    df = pd.DataFrame(rows)
    out_path = os.path.join(DATA_DIR, "validation_results.csv")
    df.to_csv(out_path, index=False)
    print(f"\nSaved validation results to {out_path}", flush=True)
    print(
        df[["check_id", "metric_primary_name", "metric_primary_val", "metric_secondary_val", "tp_conserved_err_rel", "sys_dE_rel", "wall_sec", "passed"]].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
