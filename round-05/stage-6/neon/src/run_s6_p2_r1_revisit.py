"""
Round 05 Stage 6 (Part 2, Neon Independent) — Stage 5 R1 Numerical Self-Check Revisit (`R1_v2`).

Addresses all items identified in Stage 5 cross-review §2–§3 and TASK-05-06 §2:
  1. Separates three clocks on WHFast Kepler:
       - t_target   = ideal segment edge seg_edges[k]
       - t_recorded = REBOUND sim.t (double-precision half-step accumulation)
       - t_int_step = reconstructed integer step count * dt
     and benchmarks against exact analytic complex-step Kepler at all three clocks.
  2. Saves exact pre-reset instantaneous cumulative log stretch at EVERY shared boundary
     (0, 390, 774, 780, 1224, 1230, 1500) directly inside the simulation loop — ZERO interpolation!
  3. Fixes probe count uniformly to 2 probes (s6, s30) across all controls & anchors, PLUS runs
     a dedicated 1-probe (s6 only) vs 2-probe (s6, s30) paired check on Phase 7 IAS15 dx0=0 to test
     whether probe-count differences explain the Stage 4 vs Stage 5 IAS15 late-window shift.
  4. Preserves original Stage 5 R1 scores separately and strictly gates Phases 0 & 15 extension.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S6_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S6_DATA = os.path.join(S6_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S6_DIR, "..", "..", ".."))
S4_SRC = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "src")
S5_SRC = os.path.join(REPO_ROOT, "round-05", "stage-5", "neon", "src")

os.makedirs(S6_DATA, exist_ok=True)
for p in (S5_SRC, S4_SRC):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_s4 import (  # noqa: E402
    L0_SCALE_AU,
    UNITS_META,
    V0_SCALE_AU_YR,
    _apply_binary_homothety,
    _rebind_whfast,
    build_kepler_control_sim,
    build_v1_4body_sim,
    load_v1_setup,
)
from common_s5 import (  # noqa: E402
    SHARED_SEG_BOUNDARIES,
    _analytic_kepler_state_complex,
)


def analytic_kepler_cum_log_at_times(irow: Dict[str, float], times: np.ndarray) -> np.ndarray:
    x0, y0 = float(irow["p_rel_x"]), float(irow["p_rel_y"])
    vx0, vy0 = float(irow["p_rel_vx"]), float(irow["p_rel_vy"])
    h_cs = 1e-30
    out = np.empty(len(times))
    for k, tk in enumerate(times):
        xc, yc, vxc, vyc = _analytic_kepler_state_complex(x0 + 1j * h_cs * L0_SCALE_AU, y0, vx0, vy0, float(tk))
        wx = float(np.imag(xc) / h_cs) / L0_SCALE_AU
        wy = float(np.imag(yc) / h_cs) / L0_SCALE_AU
        wvx = float(np.imag(vxc) / h_cs) / V0_SCALE_AU_YR
        wvy = float(np.imag(vyc) / h_cs) / V0_SCALE_AU_YR
        wn = math.sqrt(wx * wx + wy * wy + wvx * wvx + wvy * wvy)
        out[k] = math.log(max(wn, 1e-300))
    return out


def _run_var_exact_1224(job: Tuple) -> Dict[str, object]:
    t0_wall = time.perf_counter()
    tag, cal, irow, integ, wdt, eps, is_kep, is_stat, rints = job
    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    if is_kep:
        sim = build_kepler_control_sim(irow=irow, integrator=integ, whfast_dt=wdt, ias15_eps=eps, dx_pert_au=0.0)
        ref_idx = 1
        massive_indices = [0]
    else:
        sim = build_v1_4body_sim(cal=cal, irow=irow, integrator=integ, whfast_dt=wdt, ias15_eps=eps, dx_pert_au=0.0)
        ref_idx = 2
        massive_indices = [0, 1, 3]

    use_tp_var = (integ == "ias15")
    vsets = []
    for _ in rints:
        if use_tp_var:
            vs = sim.add_variation(testparticle=ref_idx)
            vp = vs.particles[0]
        else:
            vs = sim.add_variation()
            vp = vs.particles[ref_idx]
        vp.x = float(L0_SCALE_AU)
        vp.y = 0.0
        vp.vx = 0.0
        vp.vy = 0.0
        vsets.append(vs)

    if integ == "whfast":
        _rebind_whfast(sim, wdt)
    else:
        sim.integrator = "ias15"
        sim.integrator.epsilon = eps
        sim.dt = min(wdt, 2.5e-4)

    n_p = len(rints)
    cum_log = [0.0 for _ in range(n_p)]
    bound_t_target: Dict[int, float] = {0: 0.0}
    bound_t_rec: Dict[int, float] = {0: 0.0}
    bound_steps: Dict[int, int] = {0: 0}
    bound_cl: Dict[int, Dict[int, float]] = {iseg: {0: 0.0} for iseg in rints}
    max_kick_j_err = 0.0
    max_star_var = 0.0
    do_kicks = (not is_kep) and (not is_stat)

    def read_v() -> np.ndarray:
        arr = np.empty((n_p, 4))
        for j, vs in enumerate(vsets):
            vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
            arr[j] = [vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR]
        return arr

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev
        if do_kicks:
            wb = read_v()
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            wa = read_v()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integ == "whfast":
                _rebind_whfast(sim, wdt)

        sim.integrate(t_aim, exact_finish_time=0 if integ == "whfast" else 1)
        t_now = float(sim.t)

        if do_kicks:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            wb = read_v()
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            wa = read_v()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integ == "whfast":
                _rebind_whfast(sim, wdt)

        seg_num = s + 1
        # Record EXACT pre-reset instantaneous cumulative log stretch at EVERY shared boundary (including 1224!)
        if seg_num in SHARED_SEG_BOUNDARIES:
            bound_t_target[seg_num] = t_aim
            bound_t_rec[seg_num] = t_now
            bound_steps[seg_num] = int(round(t_now / wdt)) if integ == "whfast" else -1
            wv = read_v()
            for j, iseg in enumerate(rints):
                wn = float(np.linalg.norm(wv[j]))
                bound_cl[iseg][seg_num] = cum_log[j] + math.log(max(wn, 1e-300))

        any_reset = False
        for j, iseg in enumerate(rints):
            if (seg_num % iseg == 0) or (seg_num == n_segments):
                vs = vsets[j]
                if not use_tp_var:
                    for mi in massive_indices:
                        pm = vs.particles[mi]
                        max_star_var = max(max_star_var, abs(pm.x), abs(pm.y), abs(pm.vx), abs(pm.vy))
                vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
                w = np.array([vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR])
                wn = float(np.linalg.norm(w))
                cum_log[j] += math.log(max(wn, 1e-300))
                vp.x /= wn
                vp.y /= wn
                vp.vx /= wn
                vp.vy /= wn
                any_reset = True

        if any_reset and integ == "whfast":
            _rebind_whfast(sim, wdt)

    return {
        "tag": tag,
        "integrator": integ,
        "whfast_dt": wdt,
        "rints": rints,
        "max_kick_j_err": max_kick_j_err,
        "max_star_var": max_star_var,
        "bound_t_target": bound_t_target,
        "bound_t_rec": bound_t_rec,
        "bound_steps": bound_steps,
        "bound_cl": bound_cl,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def main() -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()

    print("=== [Stage 6 Part 2 - R1_v2] Three-Clock Audit + Exact Pre-Reset 1224 + Probe-Count Check ===", flush=True)
    jobs = [
        ("p7_ias15_2probe", cal, irow7, "ias15", 1.25e-4, 1e-9, False, False, (6, 30)),
        ("p7_ias15_1probe_s6", cal, irow7, "ias15", 1.25e-4, 1e-9, False, False, (6,)),
        ("static_ias15_2probe", cal, irow7, "ias15", 1.25e-4, 1e-9, False, True, (6, 30)),
        ("kepler_ias15_2probe", cal, irow7, "ias15", 1.25e-4, 1e-9, True, False, (6, 30)),
        ("kepler_whfast_dt_2probe", cal, irow7, "whfast", 1.25e-4, 1e-9, True, False, (6, 30)),
    ]

    res_map: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_run_var_exact_1224, jb): jb[0] for jb in jobs}
        for fut in as_completed(futs):
            tg = futs[fut]
            r = fut.result()
            res_map[tg] = r
            print(f"  done {tg:24s} | J={r['max_kick_j_err']:.1e} sv={r['max_star_var']:.1e} | {r['wall_sec']:.1f}s", flush=True)

    # 1. Three-clock Kepler verification
    chk_segs = [390, 774, 780, 1224, 1230, 1500]
    clock_audit = {}
    for tg in ("kepler_ias15_2probe", "kepler_whfast_dt_2probe"):
        r = res_map[tg]
        t_tgt = np.array([r["bound_t_target"][s] for s in chk_segs])
        t_rec = np.array([r["bound_t_rec"][s] for s in chk_segs])
        cl_num = np.array([r["bound_cl"][6][s] for s in chk_segs])
        cl_tgt = analytic_kepler_cum_log_at_times(irow7, t_tgt)
        cl_rec = analytic_kepler_cum_log_at_times(irow7, t_rec)
        entry = {
            "max_err_t_target": float(np.max(np.abs(cl_num - cl_tgt))),
            "max_err_t_recorded": float(np.max(np.abs(cl_num - cl_rec))),
        }
        if r["integrator"] == "whfast":
            t_int = np.array([r["bound_steps"][s] * r["whfast_dt"] for s in chk_segs])
            cl_int = analytic_kepler_cum_log_at_times(irow7, t_int)
            entry["max_err_t_int_step"] = float(np.max(np.abs(cl_num - cl_int)))
        clock_audit[tg] = entry

    # 2. Exact zero-interpolation s6 vs s30 reset invariance on ALL windows (including 780-1224!)
    reset_rows = []
    max_s6_s30_rel = 0.0
    for tg in ("p7_ias15_2probe", "static_ias15_2probe", "kepler_ias15_2probe", "kepler_whfast_dt_2probe"):
        r = res_map[tg]
        for wname, s0, s1 in [("780_1224", 780, 1224), ("1230_1500", 1230, 1500), ("0_1500", 0, 1500)]:
            dt_w = r["bound_t_rec"][s1] - r["bound_t_rec"][s0]
            r6 = (r["bound_cl"][6][s1] - r["bound_cl"][6][s0]) / dt_w
            r30 = (r["bound_cl"][30][s1] - r["bound_cl"][30][s0]) / dt_w
            rel = abs(r6 - r30) / max(abs(r6), 1e-12)
            max_s6_s30_rel = max(max_s6_s30_rel, rel)
            reset_rows.append({
                "tag": tg,
                "window": wname,
                "dt_yr": dt_w,
                "cl_s6": r["bound_cl"][6][s1] - r["bound_cl"][6][s0],
                "cl_s30": r["bound_cl"][30][s1] - r["bound_cl"][30][s0],
                "rate_s6": r6,
                "rate_s30": r30,
                "rel_diff": rel,
            })
    df_reset = pd.DataFrame(reset_rows)
    df_reset.to_csv(os.path.join(S6_DATA, "s6_p2_r1_revisit_resets.csv"), index=False)

    # 3. Probe-count sensitivity check (1 probe vs 2 probes on identical Phase 7 IAS15 dx0=0)
    r2 = res_map["p7_ias15_2probe"]
    r1 = res_map["p7_ias15_1probe_s6"]
    probe_cmp = {}
    for wname, s0, s1 in [("390_774", 390, 774), ("780_1224", 780, 1224), ("1230_1500", 1230, 1500), ("0_1500", 0, 1500)]:
        dt_w = r2["bound_t_rec"][s1] - r2["bound_t_rec"][s0]
        v2 = (r2["bound_cl"][6][s1] - r2["bound_cl"][6][s0]) / dt_w
        v1 = (r1["bound_cl"][6][s1] - r1["bound_cl"][6][s0]) / dt_w
        probe_cmp[wname] = {"rate_2probe": v2, "rate_1probe": v1, "abs_diff": abs(v2 - v1), "rel_diff": abs(v2 - v1) / max(abs(v2), 1e-12)}

    max_j = max(r["max_kick_j_err"] for r in res_map.values())
    max_sv = max(r["max_star_var"] for r in res_map.values())
    r1_v2_pass = (
        clock_audit["kepler_ias15_2probe"]["max_err_t_target"] < 1e-6
        and clock_audit["kepler_whfast_dt_2probe"]["max_err_t_int_step"] < 1e-6
        and max_s6_s30_rel < 1e-4
        and max_j == 0.0
        and max_sv == 0.0
    )

    out = {
        "stage": "Stage6_Part2_R1_v2_Revisit",
        "original_stage5_R1_preserved": "FAIL (2.67e-4 > 1e-4 on kepler_whfast_dt vs t_target; linear interp on s30 1224)",
        "clock_audit": clock_audit,
        "max_s6_vs_s30_exact_rel_diff": max_s6_s30_rel,
        "max_kick_j_err": max_j,
        "max_star_var": max_sv,
        "probe_count_1_vs_2_p7_ias15": probe_cmp,
        "R1_v2_pass": bool(r1_v2_pass),
        "wall_sec": time.perf_counter() - t0,
        "units": UNITS_META,
    }
    with open(os.path.join(S6_DATA, "s6_p2_r1_revisit_summary.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\n=== Stage 6 Part 2 R1_v2 Summary ===")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
