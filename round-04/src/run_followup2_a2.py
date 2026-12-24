"""
Round 04 Follow-Up 2: Direction A Unified Reference Frame Audit (fixing S1 0.02 vs 0.014508)
and Eligible-Denominator Screening for Combined Instability (E_B < 0.05 AND E_C < 0.05 -> test E_D > 0.20).

Outputs:
  - round-04/data/a2_frame_audit_r4.csv
  - round-04/data/a2_eligible_screening_r4.csv
  - round-04/data/a2_eligible_hits_controls_r4.csv
  - round-04/data/followup2_meta.json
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
import rebound

from common_r4 import (
    G_ASTRO,
    M_EARTH,
    M_JUP,
    PREREG_COMMIT,
    PREREG_VERSION,
    R4_DATA_DIR,
    SEED_R4_A2,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    run_four_system,
)


def run_four_system_unified_frame(
    system_type: str,
    a_b: float = 0.10,
    a_c: float = 0.50,
    m_c: float = 0.005813,
    e_c0: float = 0.01,
    a_p: float = 1.0,
    e_p0: float = 0.02,
    m_p: float = M_EARTH,
    has_outer: bool = True,
    m_out: float = 0.01,
    a_out: float = 6.0,
    e_out0: float = 0.0,
    i_out_deg: float = 65.0,
    phase_deg: float = 0.0,
    t_end: float = 40000.0,
    n_out: int = 800,
    whfast_dt: float = 5e-4,
) -> Dict[str, object]:
    """
    Unified-frame A/B/C/D integrator: BOTH initialization AND measurement of target planet p
    and interior companion c are strictly referenced to the CENTRAL HOST (single star in A/C,
    inner binary barycenter in B/D) — eliminating Round 03's Jacobi-init vs central-measure mismatch!
    """
    t0_wall = time.perf_counter()
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    is_binary = system_type in ("B", "D")
    has_comp = system_type in ("C", "D")

    if is_binary:
        sim.add(m=0.5)
        sim.add(m=0.5, a=a_b, e=0.0, inc=0.0, Omega=0.0, omega=0.0, f=math.radians(phase_deg))
        sim.move_to_com()
        n_central = 2
    else:
        sim.add(m=1.0)
        n_central = 1

    # Capture EXACT central-host barycenter (1.0 Msun at origin, zero velocity) BEFORE adding c or p!
    central_primary = sim.com()

    c_idx = None
    if has_comp:
        c_idx = sim.N
        sim.add(
            m=m_c, primary=central_primary, a=a_c, e=e_c0, inc=0.0,
            Omega=0.0, omega=math.radians(phase_deg + 37.0), M=math.radians(phase_deg + 113.0),
        )

    p_idx = sim.N
    # Strictly reference planet p to central_primary (NOT sim.com() which includes c!)
    sim.add(
        m=m_p, primary=central_primary, a=a_p, e=e_p0, inc=0.0,
        Omega=0.0, omega=math.radians(phase_deg), M=math.radians(phase_deg + 29.0),
    )

    if has_outer:
        sim.add(
            m=m_out, primary=sim.com(), a=a_out, e=e_out0, inc=math.radians(i_out_deg),
            Omega=0.0, omega=math.radians(phase_deg + 19.0), M=math.radians(phase_deg + 71.0),
        )

    sim.move_to_com()
    sim.exit_min_distance = 0.005
    sim.exit_max_distance = 35.0
    if not is_binary:
        sim.integrator = "mercurius"
        sim.dt = 0.0035
    else:
        _rebind_whfast(sim, whfast_dt)

    # Measure initial osculating elements relative to central host at t=0
    m_cent, r_cent, v_cent = _bary_state([sim.particles[i] for i in range(n_central)])
    pp = sim.particles[p_idx]
    orb0 = _osculating_elements_rel(
        np.array([pp.x, pp.y, pp.z]) - r_cent,
        np.array([pp.vx, pp.vy, pp.vz]) - v_cent,
        G_ASTRO * (m_cent + pp.m),
    )
    a_p_init = float(orb0["a"])
    e_p_init = float(orb0["e"])

    t_grid = np.linspace(0.0, t_end, n_out + 1)
    e_max = e_p_init
    ec_max = float("nan")
    r_min_pc = float("inf")
    escaped = False
    reason = ""

    for k in range(1, n_out + 1):
        try:
            sim.integrate(float(t_grid[k]), exact_finish_time=0)
        except Exception as exc:
            escaped = True
            reason = f"integrator_err:{exc}"
            break
        m_cent, r_cent, v_cent = _bary_state([sim.particles[i] for i in range(n_central)])
        pp = sim.particles[p_idx]
        orb_p = _osculating_elements_rel(
            np.array([pp.x, pp.y, pp.z]) - r_cent,
            np.array([pp.vx, pp.vy, pp.vz]) - v_cent,
            G_ASTRO * (m_cent + pp.m),
        )
        ep = float(orb_p["e"])
        ap = float(orb_p["a"])
        qp = float(orb_p["q"])
        if math.isfinite(ep):
            e_max = max(e_max, ep)
        if c_idx is not None:
            pc = sim.particles[c_idx]
            d_pc = math.sqrt((pp.x - pc.x)**2 + (pp.y - pc.y)**2 + (pp.z - pc.z)**2)
            r_min_pc = min(r_min_pc, d_pc)
            orb_c = _osculating_elements_rel(
                np.array([pc.x, pc.y, pc.z]) - r_cent,
                np.array([pc.vx, pc.vy, pc.vz]) - v_cent,
                G_ASTRO * (m_cent + pc.m),
            )
            ec = float(orb_c["e"])
            if math.isfinite(ec):
                ec_max = ec if not math.isfinite(ec_max) else max(ec_max, ec)
            if (not math.isfinite(ec)) or ec >= 0.99 or float(orb_c["a"]) <= 0.0:
                escaped = True
                reason = "companion_disrupted"
                break
        if (not math.isfinite(ep)) or ep >= 0.99 or ap <= 0.0 or ap > 20.0 * a_p or qp < (1.2 * a_b if is_binary else 0.01):
            escaped = True
            reason = "target_disrupted"
            break

    return {
        "system_type": system_type, "a_b": a_b, "a_c": a_c, "m_c_mj": m_c / M_JUP,
        "has_outer": has_outer, "phase_deg": phase_deg, "t_end": t_end,
        "a_p_init_meas": a_p_init, "e_p_init_meas": e_p_init,
        "e_p_max": e_max, "e_c_max": ec_max, "r_min_pc_au": r_min_pc,
        "escaped": escaped, "disrupt_reason": reason,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def _screen_pair_worker(args: Tuple) -> Dict[str, object]:
    a_b, a_c, m_c_mj = args
    m_c = m_c_mj * M_JUP
    res_c = run_four_system_unified_frame("C", a_b=a_b, a_c=a_c, m_c=m_c, t_end=30000.0, n_out=600)
    eligible = (not res_c["escaped"]) and (res_c["e_p_max"] < 0.05)
    out = {
        "a_b": a_b, "a_c": a_c, "m_c_mj": m_c_mj,
        "E_C": res_c["e_p_max"], "C_escaped": res_c["escaped"],
        "C_e_p_init": res_c["e_p_init_meas"], "C_ec_max": res_c["e_c_max"],
        "eligible_C": eligible,
        "E_D": float("nan"), "D_escaped": False, "D_reason": "", "D_r_min_pc": float("nan"),
        "E_D_no_outer": float("nan"), "D_no_outer_escaped": False,
        "hit_ED_gt_020": False,
    }
    if eligible:
        # Test D (perturber ON) and D_no_outer (perturber OFF control)
        res_d = run_four_system_unified_frame("D", a_b=a_b, a_c=a_c, m_c=m_c, has_outer=True, t_end=30000.0, n_out=600, whfast_dt=6e-4)
        res_d0 = run_four_system_unified_frame("D", a_b=a_b, a_c=a_c, m_c=m_c, has_outer=False, t_end=30000.0, n_out=600, whfast_dt=6e-4)
        out["E_D"] = res_d["e_p_max"]
        out["D_escaped"] = res_d["escaped"]
        out["D_reason"] = res_d["disrupt_reason"]
        out["D_r_min_pc"] = res_d["r_min_pc_au"]
        out["E_D_no_outer"] = res_d0["e_p_max"]
        out["D_no_outer_escaped"] = res_d0["escaped"]
        out["hit_ED_gt_020"] = bool(res_d["escaped"] or (res_d["e_p_max"] > 0.20))
    return out


def _ctrl_worker(args: Tuple) -> Dict[str, object]:
    ab, ac, mc_mj, ph, hout = args
    return run_four_system_unified_frame(
        "D", a_b=ab, a_c=ac, m_c=mc_mj * M_JUP, has_outer=hout,
        phase_deg=ph, t_end=30000.0, n_out=600, whfast_dt=6e-4,
    )


def main() -> None:
    t0 = time.perf_counter()
    print("=== [Follow-Up 2.1] Unified-frame S1 audit (eliminating R3 0.02 vs 0.014508 offset) ===", flush=True)
    audit_rows = []
    for stype in ("A", "B", "C", "D"):
        # Round 03 legacy initialization (short t_end=100 yr just to compare t=0 & full 20 kyr on unified)
        r_r3 = run_four_system(stype, a_b=0.10, a_c=0.50, m_c=0.005813, e_p0=0.02, m_p=M_EARTH, t_end=100.0, n_out=20, return_timeseries=True)
        e0_r3 = float(r_r3["timeseries"]["e_p"][0])
        a0_r3 = float(r_r3["timeseries"]["a_p"][0])
        r_r4 = run_four_system_unified_frame(stype, a_b=0.10, a_c=0.50, m_c=0.005813, e_p0=0.02, m_p=M_EARTH, t_end=30000.0, n_out=600)
        audit_rows.append({
            "system_type": stype,
            "r3_a_p0_meas": a0_r3, "r3_e_p0_meas": e0_r3,
            "r4_a_p0_meas": r_r4["a_p_init_meas"], "r4_e_p0_meas": r_r4["e_p_init_meas"],
            "r4_e_p_max_30kyr": r_r4["e_p_max"], "r4_escaped": r_r4["escaped"],
            "r4_r_min_pc_au": r_r4["r_min_pc_au"],
        })
        print(
            f"  System {stype}: R3_init=(a={a0_r3:.6f}, e={e0_r3:.6f}) -> "
            f"R4_unified=(a={r_r4['a_p_init_meas']:.6f}, e={r_r4['e_p_init_meas']:.6f}), "
            f"E_{stype}(30kyr)={r_r4['e_p_max']:.5f} (esc={r_r4['escaped']})",
            flush=True,
        )
    df_aud = pd.DataFrame(audit_rows)
    df_aud.to_csv(os.path.join(R4_DATA_DIR, "a2_frame_audit_r4.csv"), index=False)

    # Extract E_A and E_B baseline (a_b = 0.10)
    E_A_base = float(df_aud[df_aud["system_type"] == "A"]["r4_e_p_max_30kyr"].iloc[0])
    E_B_base = float(df_aud[df_aud["system_type"] == "B"]["r4_e_p_max_30kyr"].iloc[0])
    print(f"\n  Baseline unified-frame check: E_A={E_A_base:.4f} (>0.30 ok), E_B(a_b=0.10)={E_B_base:.4f} (<0.05: {E_B_base < 0.05})", flush=True)

    print("\n=== [Follow-Up 2.2] Screening (a_c in [0.15, 0.65], m_c in [1, 15] M_J) for eligible pairs (E_B<0.05 AND E_C<0.05) ===", flush=True)
    # 7 values of a_c x 6 values of m_c = 42 candidate pairs (fast single-star mercurius for C, ~1s each!)
    ac_grid = [0.15, 0.22, 0.30, 0.38, 0.46, 0.55, 0.65]
    mc_grid = [1.0, 2.5, 5.0, 8.0, 11.0, 15.0]
    tasks = [(0.10, ac, mc) for ac in ac_grid for mc in mc_grid]
    scr_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_screen_pair_worker, t) for t in tasks]):
            r = fut.result()
            r["E_A"] = E_A_base
            r["E_B"] = E_B_base
            r["eligible_both"] = bool((E_B_base < 0.05) and r["eligible_C"])
            scr_rows.append(r)

    df_scr = pd.DataFrame(scr_rows).sort_values(["a_c", "m_c_mj"]).reset_index(drop=True)
    df_scr.to_csv(os.path.join(R4_DATA_DIR, "a2_eligible_screening_r4.csv"), index=False)

    elig = df_scr[df_scr["eligible_both"]]
    hits = elig[elig["hit_ED_gt_020"]]
    print(f"  Screened {len(df_scr)} pairs: N_eligible (E_B<0.05 AND E_C<0.05) = {len(elig)}/{len(df_scr)}, hits (E_D>0.20 or dis) = {len(hits)}/{len(elig)}", flush=True)
    if len(elig) > 0:
        print(elig[["a_c", "m_c_mj", "E_B", "E_C", "E_D", "D_escaped", "E_D_no_outer", "D_no_outer_escaped", "D_r_min_pc", "hit_ED_gt_020"]].to_string(index=False), flush=True)

    # Multi-phase follow-up on any eligible hits (4 independent phases per hit)
    ctrl_rows = []
    if len(hits) > 0:
        print(f"\n=== [Follow-Up 2.3] Running 4-phase & perturber-off controls on {len(hits)} eligible hits ===", flush=True)
        rng = np.random.default_rng(SEED_R4_A2)
        phases = [float(x) for x in rng.uniform(0.0, 360.0, 4)]
        c_tasks = []
        for _, hrow in hits.head(4).iterrows():
            for ph in phases:
                for has_out in (True, False):
                    c_tasks.append((float(hrow["a_b"]), float(hrow["a_c"]), float(hrow["m_c_mj"]), ph, has_out))

        with ProcessPoolExecutor(max_workers=4) as ex:
            for fut in as_completed([ex.submit(_ctrl_worker, t) for t in c_tasks]):
                ctrl_rows.append(fut.result())
    pd.DataFrame(ctrl_rows).to_csv(os.path.join(R4_DATA_DIR, "a2_eligible_hits_controls_r4.csv"), index=False)

    wall = time.perf_counter() - t0
    with open(os.path.join(R4_DATA_DIR, "followup2_meta.json"), "w") as f:
        json.dump({
            "stage": "FollowUp2_A2_unified_and_screening",
            "prereg_version": PREREG_VERSION, "prereg_commit": PREREG_COMMIT,
            "wall_sec": wall, "N_screened": len(df_scr),
            "N_eligible": int(len(elig)), "N_hits": int(len(hits)),
        }, f, indent=2)
    print(f"\nFollow-Up 2 completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
