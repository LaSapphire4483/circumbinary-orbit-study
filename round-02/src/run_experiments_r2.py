"""
Round 02 Parallel Experiment Driver with Incremental CSV Checkpointing.

Suites:
  - finite_mass  (R2-A): Finite inner-planet mass m_p in [0, 3e-3 M_sun] at baseline,
                         full 4-body Laplace transition (a_p=1.70..2.22 AU), and wide-binary edge.
  - evection_mig (R2-B): Dynamic migration sweeping across evection resonance (wdot_bin = n_out)
                         for outer giant planet (0.01 M_sun), closer heavier giant (0.03 M_sun),
                         and outer star control (0.50 M_sun), plus 2D averaged Xu & Lai ODE scan.
  - laplace_mig  (R2-C): Dynamic crossing of Laplace-radius transition (R ~ 1) via shrinking binary
                         (a_b: 0.05->0.01 AU) and full 4-body inward-migrating outer giant (8->3 AU).
  - ecc_binary   (R2-D1): Equal-mass (0.5+0.5, zero octupole) vs unequal-mass (0.7+0.3) eccentric
                          binaries e_b in {0.0, 0.1, 0.2, 0.3, 0.4, 0.5} at a_b=0.10 & 0.20 AU.
  - gr_1pn       (R2-D2): 1PN General Relativity control at i_out=65 and 85 deg.
  - long_300kyr  (R2-D3): 300,000 yr extended direct N-body horizon at protection window edges.

Usage:
  python3 round-02/src/run_experiments_r2.py --workers 4
  python3 round-02/src/run_experiments_r2.py --workers 4 --suites finite_mass gr_1pn
"""

from __future__ import annotations

import os
import sys
import math
import time
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import List, Dict, Any

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SRC_DIR)
DATA_DIR = os.path.join(ROOT_DIR, "data")
TS_DIR = os.path.join(DATA_DIR, "timeseries")
os.makedirs(TS_DIR, exist_ok=True)
sys.path.insert(0, SRC_DIR)

from model_r2 import RunConfigR2, run_simulation_r2
from evection_model import integrate_evection_ode, integrate_dynamic_laplace_secular


def build_all_configs_r2() -> List[RunConfigR2]:
    cfgs: List[RunConfigR2] = []

    # =====================================================================
    # SUITE R2-A: finite_mass (33 runs, 60 kyr, full direct N-body)
    # =====================================================================
    # A1: Baseline deep inside window (a_b=0.10, a_p=1.0, i_out=65 deg)
    mp_grid_a1 = [
        (0.0, "0"),
        (3e-6, "1Me"),
        (5e-5, "17Me"),
        (3e-4, "100Me"),
        (1e-3, "1MJ"),
        (3e-3, "3MJ"),
    ]
    for mp, tag in mp_grid_a1:
        save_ts = tag in ("0", "300Me", "100Me", "1MJ", "3MJ")
        cfgs.append(RunConfigR2(
            run_id=f"A1_single_mp{tag}", group="single", suite="finite_mass",
            m_p=mp, a_p=1.0, e_p=0.02, i_out_deg=65.0,
            t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
            save_timeseries=save_ts, note=f"A1 single m_p={mp}",
        ))
        cfgs.append(RunConfigR2(
            run_id=f"A1_binary_mp{tag}", group="binary", suite="finite_mass",
            m_p=mp, a_b=0.10, a_p=1.0, e_p=0.02, i_out_deg=65.0,
            t_end=60000.0, n_out=2400, integrator="whfast", whfast_dt=(5e-4 if mp >= 1e-3 else 1e-3),
            save_timeseries=save_ts, note=f"A1 binary m_p={mp}",
        ))

    # A2: Full 4-body Laplace transition edge (a_b=0.10, a_p in [1.70..2.22], R in [3.80..1.00])
    mp_grid_a2 = [(0.0, "0"), (3e-4, "100Me"), (3e-3, "3MJ")]
    for ap in [1.70, 1.85, 2.00, 2.22]:
        for mp, tag in mp_grid_a2:
            cfgs.append(RunConfigR2(
                run_id=f"A2_binary_ap{ap:.2f}_mp{tag}", group="binary", suite="finite_mass",
                m_p=mp, a_b=0.10, a_p=ap, e_p=0.02, i_out_deg=65.0,
                t_end=60000.0, n_out=2400, integrator="whfast", whfast_dt=(5e-4 if mp >= 1e-3 else 1e-3),
                save_timeseries=(ap in (1.85, 2.00, 2.22)),
                note=f"A2 full 4-body Laplace edge a_p={ap}, m_p={mp}",
            ))
    for mp, tag in mp_grid_a2:
        cfgs.append(RunConfigR2(
            run_id=f"A2_single_ap2.00_mp{tag}", group="single", suite="finite_mass",
            m_p=mp, a_p=2.00, e_p=0.02, i_out_deg=65.0,
            t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
            save_timeseries=(tag in ("0", "3MJ")),
            note=f"A2 single ref a_p=2.00, m_p={mp}",
        ))

    # A3: Wide-binary upper instability edge (a_b=0.42 & 0.49 AU, IAS15)
    for ab in [0.42, 0.49]:
        for mp, tag in mp_grid_a2:
            cfgs.append(RunConfigR2(
                run_id=f"A3_binary_ab{ab:.2f}_mp{tag}", group="binary", suite="finite_mass",
                m_p=mp, a_b=ab, a_p=1.0, e_p=0.02, i_out_deg=65.0,
                t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
                save_timeseries=True, note=f"A3 wide edge a_b={ab}, m_p={mp}",
            ))

    # =====================================================================
    # SUITE R2-B: evection_mig (21 N-body runs across mass & rate thresholds)
    # Using fast WHFast split-step (verified machine-precision in RV2b & 3-tier RV5!)
    # =====================================================================
    # B1: Baseline outer giant planet (m_out=0.01, a_out=6.0, a_b=0.10, a_p,ev=0.3579)
    # B1a: Inward planet migration (passage direction: a_p 0.375 -> 0.340)
    for tau, tend, tag in [(-2e5, 20000.0, "200kyr"), (-1e6, 98000.0, "1Myr")]:
        cfgs.append(RunConfigR2(
            run_id=f"B1_pass_single_tau{tag}", group="single", suite="evection_mig",
            a_b=0.10, a_p=0.375, e_p=0.02, m_out=0.01, a_out=6.0, i_out_deg=0.0,
            mig_target="planet", mig_tau_yr=tau, mig_dt_step=25.0, t_end=tend, n_out=1200,
            integrator="whfast", whfast_dt=2e-3, save_timeseries=True,
            note=f"B1 baseline inward passage single tau={tau}",
        ))
        cfgs.append(RunConfigR2(
            run_id=f"B1_pass_binary_j2_tau{tag}", group="binary", suite="evection_mig",
            a_b=0.10, a_p=0.375, e_p=0.02, m_out=0.01, a_out=6.0, i_out_deg=0.0,
            mig_target="planet", mig_tau_yr=tau, mig_dt_step=25.0, t_end=tend, n_out=1200,
            integrator="whfast", whfast_dt=1e-3, save_timeseries=True,
            note=f"B1 baseline inward passage full 4-body tau={tau}",
        ))
    # B1b: Outward planet migration (capture direction: a_p 0.345 -> 0.375)
    for tau, tend, tag in [(2e5, 17000.0, "200kyr"), (1e6, 84000.0, "1Myr")]:
        cfgs.append(RunConfigR2(
            run_id=f"B1_capAp_single_tau{tag}", group="single", suite="evection_mig",
            a_b=0.10, a_p=0.345, e_p=0.02, m_out=0.01, a_out=6.0, i_out_deg=0.0,
            mig_target="planet", mig_tau_yr=tau, mig_dt_step=25.0, t_end=tend, n_out=1200,
            integrator="whfast", whfast_dt=2e-3, save_timeseries=True,
            note=f"B1 baseline outward capture-dir single tau={tau}",
        ))
        cfgs.append(RunConfigR2(
            run_id=f"B1_capAp_binary_j2_tau{tag}", group="binary", suite="evection_mig",
            a_b=0.10, a_p=0.345, e_p=0.02, m_out=0.01, a_out=6.0, i_out_deg=0.0,
            mig_target="planet", mig_tau_yr=tau, mig_dt_step=25.0, t_end=tend, n_out=1200,
            integrator="whfast", whfast_dt=1e-3, save_timeseries=True,
            note=f"B1 baseline outward capture-dir full 4-body tau={tau}",
        ))
    # B1c: Shrinking inner binary at a_p=0.358 (a_b 0.106 -> 0.094, capture direction, 0 & 65 deg)
    for tau, tend, tag in [(-2e5, 24000.0, "200kyr"), (-1e6, 120000.0, "1Myr")]:
        for inc in (0.0, 65.0):
            cfgs.append(RunConfigR2(
                run_id=f"B1_capAb_j2_inc{int(inc)}_tau{tag}", group="binary", suite="evection_mig",
                a_b=0.106, a_p=0.358, e_p=0.02, m_out=0.01, a_out=6.0, i_out_deg=inc,
                mig_target="binary", mig_tau_yr=tau, mig_dt_step=25.0,
                t_end=tend, n_out=1200, integrator="whfast", whfast_dt=1e-3,
                save_timeseries=True, note=f"B1 baseline shrinking binary full 4-body inc={inc}, tau={tau}",
            ))
    # B1 full 4-body spot check at tau=-2e5 yr, coplanar
    cfgs.append(RunConfigR2(
        run_id="B1_capAb_4body_inc0_tau200kyr", group="binary", suite="evection_mig",
        a_b=0.106, a_p=0.358, e_p=0.02, m_out=0.01, a_out=6.0, i_out_deg=0.0,
        mig_target="binary", mig_tau_yr=-2e5, mig_dt_step=10.0,
        t_end=24000.0, n_out=1200, integrator="whfast", whfast_dt=1e-3,
        save_timeseries=True, note="B1 full 4-body high-res split-step baseline shrinking binary",
    ))

    # B2a: Closer heavier outer giant (m_out=0.03, a_out=3.5, a_p,ev=0.2833, first capture ~ 3.7e5 yr)
    for tau, tend, tag in [(-2e5, 36000.0, "200kyr"), (-1e6, 150000.0, "1Myr"), (-2.5e6, 280000.0, "2.5Myr")]:
        cfgs.append(RunConfigR2(
            run_id=f"B2_heavy_capAb_j2_tau{tag}", group="binary", suite="evection_mig",
            a_b=0.103, a_p=0.2833, e_p=0.02, m_out=0.03, a_out=3.5, i_out_deg=0.0,
            mig_target="binary", mig_tau_yr=tau, mig_dt_step=25.0,
            t_end=tend, n_out=1500, integrator="whfast", whfast_dt=1e-3,
            save_timeseries=True, note=f"B2 closer heavy giant full 4-body m_out=0.03, a_out=3.5, tau={tau}",
        ))
    cfgs.append(RunConfigR2(
        run_id="B2_heavy_single_ctrl", group="single", suite="evection_mig",
        a_p=0.2833, e_p=0.02, m_out=0.03, a_out=3.5, i_out_deg=0.0,
        mig_target="none", t_end=150000.0, n_out=1500, integrator="whfast", whfast_dt=2e-3,
        save_timeseries=True, note="B2 single control m_out=0.03, a_out=3.5",
    ))

    # B2b: Outer star contrast (m_out=0.50, a_out=15.0, a_p,ev=0.5009, first capture ~ 2.5e5 yr)
    for tau, tend, tag in [(-1.5e5, 36000.0, "150kyr"), (-6.8e5, 140000.0, "680kyr"), (-1.5e6, 260000.0, "1.5Myr")]:
        cfgs.append(RunConfigR2(
            run_id=f"B2_star_capAb_j2_tau{tag}", group="binary_j2" if tag == "680kyr" else "binary", suite="evection_mig",
            a_b=0.104, a_p=0.5009, e_p=0.02, m_out=0.50, a_out=15.0, i_out_deg=0.0,
            mig_target="binary", mig_tau_yr=tau, mig_dt_step=25.0,
            t_end=tend, n_out=1500,
            integrator=("ias15" if tag == "680kyr" else "whfast"), ias15_eps=1e-9, whfast_dt=1e-3,
            save_timeseries=True, note=f"B2 outer star m_out=0.5, a_out=15, shrinking a_b tau={tau}",
        ))
    # Full 4-body outer star capture + matched single-star outward planet migration control!
    cfgs.append(RunConfigR2(
        run_id="B2_star_capAb_4body_tau680kyr", group="binary", suite="evection_mig",
        a_b=0.104, a_p=0.5009, e_p=0.02, m_out=0.50, a_out=15.0, i_out_deg=0.0,
        mig_target="binary", mig_tau_yr=-6.8e5, mig_dt_step=25.0,
        t_end=140000.0, n_out=1400, integrator="whfast", whfast_dt=1e-3,
        save_timeseries=True, note="B2 full 4-body outer star capture verification",
    ))
    cfgs.append(RunConfigR2(
        run_id="B2_star_capAp_single_tau1Myr", group="single", suite="evection_mig",
        a_p=0.485, e_p=0.02, m_out=0.50, a_out=15.0, i_out_deg=0.0,
        mig_target="planet", mig_tau_yr=1.0e6, mig_dt_step=25.0, t_end=140000.0, n_out=1400,
        integrator="whfast", whfast_dt=2e-3, save_timeseries=True,
        note="B2 single-star control under identical outward migration with outer star",
    ))
    cfgs.append(RunConfigR2(
        run_id="B2_star_capAp_4body_tau1Myr", group="binary", suite="evection_mig",
        a_b=0.10, a_p=0.485, e_p=0.02, m_out=0.50, a_out=15.0, i_out_deg=0.0,
        mig_target="planet", mig_tau_yr=1.0e6, mig_dt_step=25.0,
        t_end=140000.0, n_out=1400, integrator="whfast", whfast_dt=1e-3,
        save_timeseries=True, note="B2 full 4-body outward planet migration with outer star",
    ))

    # =====================================================================
    # SUITE R2-C: laplace_mig (7 runs: dynamic crossing of R ~ 1)
    # =====================================================================
    # C1: Shrinking binary a_b: 0.05 -> 0.01 AU (R: 13.5 -> 0.54)
    ln_ratio_c1 = math.log(0.01 / 0.05)  # -1.6094379
    for tend, tag in [(100000.0, "100kyr"), (200000.0, "200kyr")]:
        tau_c1 = tend / ln_ratio_c1
        for inc in (65.0, 80.0):
            cfgs.append(RunConfigR2(
                run_id=f"C1_shrink_j2_inc{int(inc)}_{tag}", group="binary_j2", suite="laplace_mig",
                a_b=0.05, a_p=1.0, e_p=0.02, m_out=0.01, a_out=6.0, i_out_deg=inc,
                mig_target="binary", mig_tau_yr=tau_c1, mig_dt_step=25.0,
                t_end=tend, n_out=2000, integrator="ias15", ias15_eps=1e-9,
                save_timeseries=True, note=f"C1 dynamic Laplace crossing a_b 0.05->0.01 inc={inc}",
            ))
    # C2: Full 4-body inward-migrating outer giant a_out: 8.0 -> 3.0 AU over 80 kyr (i_out=65 deg)
    tau_c2 = 80000.0 / math.log(3.0 / 8.0)  # -81563.4 yr
    cfgs.append(RunConfigR2(
        run_id="C2_migOut_single_inc65", group="single", suite="laplace_mig",
        a_p=1.0, e_p=0.02, m_out=0.01, a_out=8.0, i_out_deg=65.0,
        mig_target="outer", mig_tau_yr=tau_c2, t_end=80000.0, n_out=2000,
        integrator="ias15", ias15_eps=1e-9, save_timeseries=True,
        note="C2 single control outer giant migrating 8->3 AU",
    ))
    for ab, dt_wh in [(0.05, 4e-4), (0.10, 1e-3)]:
        cfgs.append(RunConfigR2(
            run_id=f"C2_migOut_4body_ab{ab:.2f}_inc65", group="binary", suite="laplace_mig",
            a_b=ab, a_p=1.0, e_p=0.02, m_out=0.01, a_out=8.0, i_out_deg=65.0,
            mig_target="outer", mig_tau_yr=tau_c2, mig_dt_step=20.0,
            t_end=80000.0, n_out=2000, integrator="whfast", whfast_dt=dt_wh,
            save_timeseries=True, note=f"C2 full 4-body a_b={ab} outer giant migrating 8->3 AU",
        ))

    # =====================================================================
    # SUITE R2-D1: ecc_binary (40 runs, 60 kyr: equal vs unequal mass eccentric binaries)
    # =====================================================================
    for m1, m2, mtag in [(0.5, 0.5, "eq"), (0.7, 0.3, "uneq")]:
        for ab in (0.10, 0.20):
            for eb in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
                # Skip duplicate e_b=0 at ab=0.10 eq? Keep all for clean 2D matrix!
                # Choose accurate step size for eccentric binary (periapsis speed scales as sqrt((1+e)/(1-e)))
                if ab == 0.10:
                    dt_wh = 1e-3 if eb == 0.0 else (5e-4 if eb <= 0.3 else 2.5e-4)
                    integ = "whfast"
                else:
                    # ab = 0.20 (P_b = 0.0894 yr): WHFast dt=1e-3 for eb<=0.2, dt=5e-4 for eb<=0.5
                    # (verified in RV4 against IAS15!)
                    dt_wh = 1e-3 if eb <= 0.2 else 5e-4
                    integ = "whfast"
                for inc in (0.0, 65.0):
                    cfgs.append(RunConfigR2(
                        run_id=f"D1_{mtag}_ab{ab:.2f}_eb{eb:.1f}_inc{int(inc)}",
                        group="binary", suite="ecc_binary",
                        m1=m1, m2=m2, a_b=ab, e_b=eb, a_p=1.0, e_p=0.02,
                        i_out_deg=inc, t_end=60000.0, n_out=2400,
                        integrator=integ, whfast_dt=dt_wh,
                        save_timeseries=(eb in (0.0, 0.3, 0.5) and inc == 65.0),
                        note=f"D1 {mtag} a_b={ab}, e_b={eb}, inc={inc}",
                    ))

    # =====================================================================
    # SUITE R2-D2: gr_1pn (4 runs, 60 kyr: 1PN GR check at 65 & 85 deg)
    # =====================================================================
    for inc in (65.0, 85.0):
        cfgs.append(RunConfigR2(
            run_id=f"D2_single_inc{int(inc)}_GR", group="single", suite="gr_1pn",
            a_p=1.0, e_p=0.02, i_out_deg=inc, enable_gr=True,
            t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
            save_timeseries=True, note=f"D2 single inc={inc} with 1PN GR",
        ))
        cfgs.append(RunConfigR2(
            run_id=f"D2_binary_j2_inc{int(inc)}_GR", group="binary_j2", suite="gr_1pn",
            a_b=0.10, a_p=1.0, e_p=0.02, i_out_deg=inc, enable_gr=True,
            t_end=60000.0, n_out=2400, integrator="ias15", ias15_eps=1e-9,
            save_timeseries=True, note=f"D2 binary_j2 inc={inc} with 1PN GR",
        ))

    # =====================================================================
    # SUITE R2-D3: long_300kyr (7 runs, 300,000 yr direct N-body at window edges)
    # =====================================================================
    cfgs.append(RunConfigR2(
        run_id="D3_single_inc65_300kyr", group="single", suite="long_300kyr",
        a_p=1.0, e_p=0.02, i_out_deg=65.0,
        t_end=300000.0, n_out=3000, integrator="ias15", ias15_eps=1e-9,
        save_timeseries=True, note="D3 300 kyr single 65 deg control",
    ))
    for ab, integ, dt_wh in [
        (0.05, "whfast", 4e-4),
        (0.10, "whfast", 1e-3),
        (0.34, "whfast", 2e-3),
        (0.38, "whfast", 2e-3),
        (0.42, "ias15", 1e-3),
        (0.45, "ias15", 1e-3),
    ]:
        cfgs.append(RunConfigR2(
            run_id=f"D3_binary_ab{ab:.2f}_inc65_300kyr", group="binary", suite="long_300kyr",
            a_b=ab, a_p=1.0, e_p=0.02, i_out_deg=65.0,
            t_end=300000.0, n_out=3000, integrator=integ, ias15_eps=1e-9, whfast_dt=dt_wh,
            save_timeseries=True, note=f"D3 300 kyr full 4-body edge a_b={ab}",
        ))

    return cfgs


def _worker(cfg: RunConfigR2) -> Dict[str, Any]:
    summary, ts = run_simulation_r2(cfg)
    if ts is not None:
        pd.DataFrame(ts).to_csv(os.path.join(TS_DIR, f"{cfg.run_id}.csv"), index=False)
    return summary


def _ev_ode_worker(args):
    sys_name, mout, aout, apev, tau_abs, ln_span = args
    tend = tau_abs * ln_span
    sol = integrate_evection_ode(
        a_b0=0.1003, a_p0=apev, a_out0=aout, m_out=mout,
        e_p0=0.02, theta0_deg=0.0, t_end=tend, tau_ab=-tau_abs, n_out=100,
        rtol=1e-7, atol=1e-9, method="RK45", stop_if_uncaptured_ab=0.0985,
    )
    return {
        "system": sys_name,
        "m_out": mout,
        "a_out": aout,
        "a_p_ev": apev,
        "tau_ab_abs_yr": float(tau_abs),
        "t_end_yr": float(tend),
        "e_max": sol["e_max"],
        "e_final": sol["e_final"],
        "disrupted": sol["disrupted"],
        "captured": bool(sol["e_final"] > 0.15),
    }


def run_averaged_scans_r2() -> None:
    """Run fast 2D averaged Xu & Lai evection capture scan & dynamic Laplace secular check."""
    print("[Secular/Evection ODE] Running 2D evection capture scan across m_out & tau_ab...", flush=True)
    systems = [
        ("baseline_planet_0.01", 0.01, 6.0, 0.357877, 1.5e8),
        ("closer_heavy_0.03", 0.03, 3.5, 0.283316, 1.5e7),
        ("brown_dwarf_0.05", 0.05, 6.0, 0.355913, 2.0e7),
        ("outer_star_0.50", 0.50, 15.0, 0.500877, 5.0e6),
    ]
    # Shrink a_b from 0.1003 to 0.0900 across exact resonance at 0.10 (analytic captured e_final ~ 0.316)
    ln_span = abs(math.log(0.0900 / 0.1003))
    tasks = []
    for sys_name, mout, aout, apev, tau_max in systems:
        for tau_abs in np.geomspace(5e4, tau_max, 18):
            tasks.append((sys_name, mout, aout, apev, float(tau_abs), ln_span))

    with ProcessPoolExecutor(max_workers=4) as ex:
        rows = list(ex.map(_ev_ode_worker, tasks))

    df_ev = pd.DataFrame(rows)
    df_ev.to_csv(os.path.join(DATA_DIR, "evection_ode_scan.csv"), index=False)
    print(f"   Saved {len(df_ev)} averaged evection scan points to evection_ode_scan.csv", flush=True)

    # Also compute dynamic Laplace secular ODE counterparts for Suite R2-C1
    ln_c1 = math.log(0.01 / 0.05)
    c1_sec = {}
    for tend, tag in [(100000.0, "100kyr"), (200000.0, "200kyr")]:
        tau_c1 = tend / ln_c1
        for inc in (65.0, 80.0):
            sol = integrate_dynamic_laplace_secular(
                a_b0=0.05, a_p0=1.0, a_out0=6.0, m_out=0.01, i_out_deg=inc,
                e_p0=0.02, t_end=tend, tau_ab=tau_c1, n_out=2000,
            )
            c1_sec[f"t_yr_{tag}"] = sol["t_yr"]
            c1_sec[f"R_{tag}"] = sol["R_ratio"]
            c1_sec[f"e_sec_inc{int(inc)}_{tag}"] = sol["e_sec"]
    pd.DataFrame(c1_sec).to_csv(os.path.join(DATA_DIR, "laplace_dynamic_secular.csv"), index=False)
    print("   Saved dynamic Laplace secular curves to laplace_dynamic_secular.csv", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--suites", nargs="*", default=None)
    parser.add_argument("--skip-ode", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    all_cfgs = build_all_configs_r2()
    # Always write full initial conditions table
    pd.DataFrame([c.to_dict() for c in all_cfgs]).to_csv(
        os.path.join(DATA_DIR, "initial_conditions_r2.csv"), index=False
    )
    print(f"Total Round 02 N-body configs: {len(all_cfgs)}")

    if not args.skip_ode:
        run_averaged_scans_r2()

    res_csv = os.path.join(DATA_DIR, "experiment_results_r2.csv")
    existing: Dict[str, Dict[str, Any]] = {}
    if os.path.exists(res_csv) and not args.force:
        df_old = pd.read_csv(res_csv)
        for row in df_old.to_dict("records"):
            existing[row["run_id"]] = row

    order_map = {c.run_id: i for i, c in enumerate(all_cfgs)}
    if args.suites:
        target_cfgs = []
        for sname in args.suites:
            target_cfgs.extend([c for c in all_cfgs if c.suite == sname])
    else:
        target_cfgs = list(all_cfgs)

    todo = [c for c in target_cfgs if c.run_id not in existing]
    print(f"Target suite runs: {len(target_cfgs)} | Already done: {len(target_cfgs) - len(todo)} | To run: {len(todo)}")

    t0 = time.perf_counter()
    if todo:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_worker, c): c for c in todo}
            done_cnt = 0
            for fut in as_completed(futs):
                cfg = futs[fut]
                summary = fut.result()
                existing[cfg.run_id] = summary
                done_cnt += 1
                print(
                    f"  [{done_cnt:3d}/{len(todo)}] {cfg.run_id:34s} | {summary['status']:9s} "
                    f"| e_max={summary['e_max']:.4f} | e_fin={summary['e_final']:.4f} "
                    f"| q_min={summary['q_min_osc_au']:.3f} | {summary['wall_sec']:.1f}s",
                    flush=True,
                )
                # Checkpoint save
                ordered = sorted(existing.values(), key=lambda r: order_map.get(r["run_id"], 99999))
                pd.DataFrame(ordered).to_csv(res_csv, index=False)

    ordered = sorted(existing.values(), key=lambda r: order_map.get(r["run_id"], 99999))
    pd.DataFrame(ordered).to_csv(res_csv, index=False)
    print(f"Batch complete in {time.perf_counter() - t0:.1f}s. Total saved rows: {len(ordered)}/{len(all_cfgs)}")


if __name__ == "__main__":
    main()
