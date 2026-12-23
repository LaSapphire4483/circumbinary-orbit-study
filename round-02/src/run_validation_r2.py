"""
Round 02 Independent Numerical Validation Suite (RV1 - RV5).

Verifies all new Round 02 physical & numerical modules before running main experiments:
  RV1: Finite-mass (m_p = 3e-3 M_sun = 3 M_J) full 4-body Binary 65 deg (60 kyr):
       total energy & angular momentum conservation + WHFast step-halving convergence.
  RV2a/b: Pure semi-major axis migration on isolated single star (tau_a = -2e4 yr, 2 kyr):
          REBOUNDx modify_orbits_forces (IAS15) & exact Keplerian split-step (WHFast),
          verifying |da/a_exp| < 1e-6 and zero spurious eccentricity drift.
  RV3: 1PN General Relativity precession rate (gr_potential) vs exact analytical formula.
  RV4: High-eccentricity unequal-mass binary (a_b=0.20, e_b=0.5, m1=0.7, m2=0.3, 65 deg, 5 kyr):
       WHFast step convergence vs IAS15 reference.
  RV5: Evection resonance capture 3-tier cross-check (Outer star m_out=0.5, a_out=15 AU,
       shrinking binary a_b: 0.105 -> 0.088 AU, coplanar 0 deg):
       Averaged Xu & Lai ODE vs Hybrid binary_j2 (IAS15) vs Full 4-body (WHFast split-step).

Saves outputs to round-02/data/validation_r2_results.csv and
round-02/data/validation_rv5_evection_crosscheck.csv.
"""

from __future__ import annotations

import os
import sys
import math
import time
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SRC_DIR)
DATA_DIR = os.path.join(ROOT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)
sys.path.insert(0, SRC_DIR)

from model_r2 import RunConfigR2, run_simulation_r2, build_simulation_r2, G_ASTRO, C_LIGHT_AU_YR, rv_to_elements
from evection_model import integrate_evection_ode


def run_rv1_finite_mass() -> list[dict]:
    print("[RV1] Finite-mass 3 M_J full 4-body Binary 65 deg conservation & step-halving (60 kyr)...", flush=True)
    c1 = RunConfigR2(
        run_id="RV1_dt5e-4", group="binary", suite="validation",
        m_p=3e-3, a_b=0.10, a_p=1.0, e_p=0.02, i_out_deg=65.0,
        t_end=60000.0, n_out=2400, integrator="whfast", whfast_dt=5e-4, save_timeseries=True,
    )
    c2 = RunConfigR2(
        run_id="RV1_dt2.5e-4", group="binary", suite="validation",
        m_p=3e-3, a_b=0.10, a_p=1.0, e_p=0.02, i_out_deg=65.0,
        t_end=60000.0, n_out=2400, integrator="whfast", whfast_dt=2.5e-4, save_timeseries=True,
    )
    s1, ts1 = run_simulation_r2(c1)
    s2, ts2 = run_simulation_r2(c2)
    de_max = abs(s1["e_max"] - s2["e_max"])
    de_smooth = abs(s1["e_smooth_max"] - s2["e_smooth_max"])
    passed = (s1["max_sys_dE_rel"] < 1e-10) and (s1["max_sys_dL_rel"] < 1e-11) and (de_max < 1e-5)
    print(f"   e_max(5e-4)={s1['e_max']:.6f}, e_max(2.5e-4)={s2['e_max']:.6f}, diff={de_max:.2e} (smooth diff={de_smooth:.2e}), dE={s1['max_sys_dE_rel']:.2e}, dL={s1['max_sys_dL_rel']:.2e} -> {'PASS' if passed else 'FAIL'}", flush=True)
    return [{
        "check_id": "RV1_finite_mass_3MJ_60kyr",
        "description": "Finite-mass m_p=3e-3 M_sun full 4-body Binary 65 deg (60 kyr): dE, dL & WHFast step-halving (5e-4 vs 2.5e-4)",
        "t_end_yr": 60000.0,
        "metric_1_name": "abs_emax_diff_dt5e-4_vs_2.5e-4",
        "metric_1_val": de_max,
        "metric_2_name": "max_sys_dE_rel",
        "metric_2_val": s1["max_sys_dE_rel"],
        "metric_3_name": "max_sys_dL_rel",
        "metric_3_val": s1["max_sys_dL_rel"],
        "wall_sec": s1["wall_sec"] + s2["wall_sec"],
        "passed": passed,
    }]


def run_rv2_migration() -> list[dict]:
    print("[RV2] Isolated single-star migration accuracy & zero spurious eccentricity (2 kyr)...")
    tau = -20000.0
    t_end = 2000.0
    a_exp = 1.0 * math.exp(t_end / tau)

    # RV2a: REBOUNDx modify_orbits_forces + IAS15
    ca = RunConfigR2(
        run_id="RV2a_rebx_ias15", group="single", suite="validation",
        has_outer=False, a_p=1.0, e_p=0.02, mig_target="planet", mig_tau_yr=tau,
        t_end=t_end, n_out=400, integrator="ias15", ias15_eps=1e-9,
    )
    sa, _ = run_simulation_r2(ca)
    a_err_a = abs(sa["a_p_final"] - a_exp) / a_exp
    e_err_a = abs(sa["e_max"] - 0.02)
    pass_a = (a_err_a < 1e-6) and (e_err_a < 1e-4)

    # RV2b: Exact Keplerian split-step + WHFast
    cb = RunConfigR2(
        run_id="RV2b_split_whfast", group="single", suite="validation",
        has_outer=False, a_p=1.0, e_p=0.02, mig_target="planet", mig_tau_yr=tau,
        mig_dt_step=1.0, t_end=t_end, n_out=400, integrator="whfast", whfast_dt=1e-3,
    )
    sb, _ = run_simulation_r2(cb)
    a_err_b = abs(sb["a_p_final"] - a_exp) / a_exp
    e_err_b = abs(sb["e_max"] - 0.02)
    pass_b = (a_err_b < 1e-6) and (e_err_b < 1e-5)

    print(f"   RV2a (IAS15 modify_orbits_forces): da_rel={a_err_a:.2e}, de={e_err_a:.2e} -> {'PASS' if pass_a else 'FAIL'}")
    print(f"   RV2b (WHFast split-step Kepler)  : da_rel={a_err_b:.2e}, de={e_err_b:.2e} -> {'PASS' if pass_b else 'FAIL'}")
    return [
        {
            "check_id": "RV2a_mig_reboundx_ias15",
            "description": "Isolated single star migration (tau_a=-2e4 yr, 2 kyr) via REBOUNDx modify_orbits_forces",
            "t_end_yr": t_end,
            "metric_1_name": "a_rel_err_vs_analytic",
            "metric_1_val": a_err_a,
            "metric_2_name": "max_abs_e_drift",
            "metric_2_val": e_err_a,
            "metric_3_name": "a_final_au",
            "metric_3_val": sa["a_p_final"],
            "wall_sec": sa["wall_sec"],
            "passed": pass_a,
        },
        {
            "check_id": "RV2b_mig_split_whfast",
            "description": "Isolated single star migration (tau_a=-2e4 yr, 2 kyr) via exact Keplerian split-step WHFast",
            "t_end_yr": t_end,
            "metric_1_name": "a_rel_err_vs_analytic",
            "metric_1_val": a_err_b,
            "metric_2_name": "max_abs_e_drift",
            "metric_2_val": e_err_b,
            "metric_3_name": "a_final_au",
            "metric_3_val": sb["a_p_final"],
            "wall_sec": sb["wall_sec"],
            "passed": pass_b,
        },
    ]


def run_rv3_gr_1pn() -> list[dict]:
    print("[RV3] 1PN General Relativity precession rate vs analytical formula (10 kyr)...")
    t0 = time.perf_counter()
    cfg = RunConfigR2(
        run_id="RV3_gr_1pn", group="single", suite="validation",
        has_outer=False, a_p=1.0, e_p=0.50, enable_gr=True,
        t_end=10000.0, n_out=100, integrator="ias15", ias15_eps=1e-11,
    )
    sim, idx = build_simulation_r2(cfg)
    sim.integrate(10000.0)
    p0, p1 = sim.particles[0], sim.particles[1]
    el = rv_to_elements(
        np.array([p1.x - p0.x, p1.y - p0.y, p1.z - p0.z]),
        np.array([p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz]),
        G_ASTRO * 1.0,
    )
    wdot_num = el["varpi"] / 10000.0
    wdot_ana = 3.0 * (G_ASTRO * 1.0) ** 1.5 / (C_LIGHT_AU_YR**2 * 1.0**2.5 * (1.0 - 0.50**2))
    rel_err = abs(wdot_num - wdot_ana) / wdot_ana
    wall = time.perf_counter() - t0
    passed = rel_err < 1e-3
    print(f"   wdot_num={wdot_num:.6e}, wdot_ana={wdot_ana:.6e}, rel_err={rel_err:.2e} -> {'PASS' if passed else 'FAIL'}")
    return [{
        "check_id": "RV3_gr_1pn_precession_10kyr",
        "description": "1PN GR apsidal precession rate (a=1 AU, e=0.5, 10 kyr) vs exact analytical formula",
        "t_end_yr": 10000.0,
        "metric_1_name": "wdot_rel_err",
        "metric_1_val": rel_err,
        "metric_2_name": "wdot_num_rad_yr",
        "metric_2_val": wdot_num,
        "metric_3_name": "wdot_ana_rad_yr",
        "metric_3_val": wdot_ana,
        "wall_sec": wall,
        "passed": passed,
    }]


def run_rv4_ecc_binary_conv() -> list[dict]:
    print("[RV4] High-eccentricity unequal binary (a_b=0.20, e_b=0.5, 0.7+0.3, 65 deg, 5 kyr) WHFast vs IAS15...")
    c_ref = RunConfigR2(
        run_id="RV4_ias15", group="binary", suite="validation",
        m1=0.7, m2=0.3, a_b=0.20, e_b=0.5, a_p=1.0, e_p=0.02, i_out_deg=65.0,
        t_end=5000.0, n_out=500, integrator="ias15", ias15_eps=1e-9,
    )
    c_wh = RunConfigR2(
        run_id="RV4_whfast_5e-4", group="binary", suite="validation",
        m1=0.7, m2=0.3, a_b=0.20, e_b=0.5, a_p=1.0, e_p=0.02, i_out_deg=65.0,
        t_end=5000.0, n_out=500, integrator="whfast", whfast_dt=5e-4,
    )
    s_ref, _ = run_simulation_r2(c_ref)
    s_wh, _ = run_simulation_r2(c_wh)
    de_max = abs(s_wh["e_max"] - s_ref["e_max"])
    de_sm = abs(s_wh["e_smooth_max"] - s_ref["e_smooth_max"])
    passed = (de_max < 1e-3) and (s_wh["max_sys_dE_rel"] < 1e-9)
    print(f"   IAS15 e_max={s_ref['e_max']:.6f} ({s_ref['wall_sec']:.1f}s) vs WHFast(5e-4) e_max={s_wh['e_max']:.6f} ({s_wh['wall_sec']:.1f}s), diff={de_max:.2e}, dE={s_wh['max_sys_dE_rel']:.2e} -> {'PASS' if passed else 'FAIL'}")
    return [{
        "check_id": "RV4_ecc_binary_eb0.5_whfast_vs_ias15",
        "description": "Eccentric unequal binary (a_b=0.20, e_b=0.5, 0.7+0.3, 65 deg, 5 kyr) WHFast(5e-4) vs IAS15",
        "t_end_yr": 5000.0,
        "metric_1_name": "abs_emax_diff",
        "metric_1_val": de_max,
        "metric_2_name": "abs_esmooth_diff",
        "metric_2_val": de_sm,
        "metric_3_name": "whfast_dE_rel",
        "metric_3_val": s_wh["max_sys_dE_rel"],
        "wall_sec": s_ref["wall_sec"] + s_wh["wall_sec"],
        "passed": passed,
    }]


def run_rv5_evection_crosscheck() -> list[dict]:
    print("[RV5] Evection capture 3-tier cross-check (Outer star m_out=0.5, a_out=15 AU, shrinking a_b: 0.105->0.088, 120 kyr)...")
    # Resonance at a_p=0.5009 for a_b=0.10, m_out=0.5, a_out=15.0
    # Start slightly above resonance a_b0 = 0.105, shrink with tau_ab = -6.8e5 yr over 120 kyr -> a_b_end = 0.0880
    # Resonance crossed around t ~ 33 kyr, then continues shrinking by ~12% -> analytic e_final ~ sqrt(1 - (0.088/0.100)) = 0.346!
    a_b0 = 0.105
    a_p0 = 0.5009
    a_out0 = 15.0
    m_out = 0.50
    tau_ab = -680000.0
    t_end = 120000.0

    # Tier 3: Averaged Xu & Lai evection ODE
    t0 = time.perf_counter()
    sol_ode = integrate_evection_ode(
        a_b0=a_b0, a_p0=a_p0, a_out0=a_out0, m_out=m_out,
        e_p0=0.02, theta0_deg=0.0, t_end=t_end, tau_ab=tau_ab, n_out=1200,
    )
    w_ode = time.perf_counter() - t0

    # Tier 2: Hybrid binary_j2 (IAS15 with smoothly decaying J2(t))
    c_j2 = RunConfigR2(
        run_id="RV5_binary_j2", group="binary_j2", suite="evection_mig",
        a_b=a_b0, a_p=a_p0, e_p=0.02, m_out=m_out, a_out=a_out0, i_out_deg=0.0,
        mig_target="binary", mig_tau_yr=tau_ab, mig_dt_step=25.0,
        t_end=t_end, n_out=1200, integrator="ias15", ias15_eps=1e-9, save_timeseries=True,
    )
    s_j2, ts_j2 = run_simulation_r2(c_j2)

    # Tier 1: Full 4-body N-body (WHFast dt=1e-3 + exact Keplerian binary shrinkage split-step!)
    c_4b = RunConfigR2(
        run_id="RV5_full4body", group="binary", suite="evection_mig",
        a_b=a_b0, a_p=a_p0, e_p=0.02, m_out=m_out, a_out=a_out0, i_out_deg=0.0,
        mig_target="binary", mig_tau_yr=tau_ab, mig_dt_step=25.0,
        t_end=t_end, n_out=1200, integrator="whfast", whfast_dt=1e-3, save_timeseries=True,
    )
    s_4b, ts_4b = run_simulation_r2(c_4b)

    # Save cross-check curves
    df_cc = pd.DataFrame({
        "t_yr": sol_ode["t_yr"],
        "a_b": sol_ode["a_b"],
        "e_ode": sol_ode["e_ev"],
        "e_binary_j2": ts_j2["e_smooth"],
        "e_full4body_raw": ts_4b["e_osc"],
        "e_full4body_smooth": ts_4b["e_smooth"],
    })
    df_cc.to_csv(os.path.join(DATA_DIR, "validation_rv5_evection_crosscheck.csv"), index=False)

    diff_j2_4b = abs(s_j2["e_final"] - s_4b["e_final"])
    diff_ode_4b = abs(sol_ode["e_final"] - s_4b["e_final"])
    passed = (s_4b["e_final"] > 0.25) and (diff_j2_4b < 0.03) and (diff_ode_4b < 0.03)
    print(f"   ODE e_final={sol_ode['e_final']:.4f} ({w_ode:.2f}s) | binary_j2 e_final={s_j2['e_final']:.4f} ({s_j2['wall_sec']:.1f}s) | full4body e_final={s_4b['e_final']:.4f} ({s_4b['wall_sec']:.1f}s) -> {'PASS' if passed else 'FAIL'}")
    return [{
        "check_id": "RV5_evection_capture_3tier_crosscheck",
        "description": "Evection capture (m_out=0.5, a_out=15, shrinking a_b: 0.105->0.088, 120 kyr): ODE vs binary_j2 vs full 4-body",
        "t_end_yr": t_end,
        "metric_1_name": "e_final_full4body",
        "metric_1_val": s_4b["e_final"],
        "metric_2_name": "abs_diff_j2_vs_4body",
        "metric_2_val": diff_j2_4b,
        "metric_3_name": "abs_diff_ode_vs_4body",
        "metric_3_val": diff_ode_4b,
        "wall_sec": w_ode + s_j2["wall_sec"] + s_4b["wall_sec"],
        "passed": passed,
    }]


def main() -> None:
    rows = []
    rows.extend(run_rv1_finite_mass())
    rows.extend(run_rv2_migration())
    rows.extend(run_rv3_gr_1pn())
    rows.extend(run_rv4_ecc_binary_conv())
    rows.extend(run_rv5_evection_crosscheck())

    df = pd.DataFrame(rows)
    out_csv = os.path.join(DATA_DIR, "validation_r2_results.csv")
    df.to_csv(out_csv, index=False)
    print("\n=== ROUND 02 VALIDATION SUMMARY ===")
    print(df[["check_id", "metric_1_name", "metric_1_val", "metric_2_val", "metric_3_val", "passed"]].to_string(index=False))
    if not df["passed"].all():
        print("WARNING: Some Round 02 validations did not pass!")
        sys.exit(1)
    print(f"ALL {len(df)} ROUND 02 VALIDATIONS PASSED! Saved to {out_csv}")


if __name__ == "__main__":
    main()
