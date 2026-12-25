"""
Round 05 Stage 4 (Neon Independent) — Batch 2B (Convergence Resolution & Exploratory Cross-Phase Check):
  Triggered because Phase 7 exact variational FTLE passed A1 (15x-31x Kepler on [12k,19k] yr;
  300x-605x Kepler on [19k,23.2k] yr) and A2 (<2e-4 invariance across scales/intervals/directions),
  while full-mission A3 flagged 55% spread dominated by the post-unlock [21k, 23.2k] yr window.

Per TASK-05-04 ("若结论对数值设定敏感，优先解决收敛"):
  1) p7_ias15_eps1e11 (2 var probes): 100x tighter IAS15 tolerance (epsilon = 1e-11 vs 1e-9)
     to test whether pre-unlock FTLE converges and post-unlock spread is realization variance.
  2) p7_ias15_shadow_plus1e10 (2 var probes): exact same IAS15 (epsilon = 1e-9) started +1e-10 AU
     away to directly measure intrinsic chaotic realization-to-realization FTLE spread on the SAME integrator.
  3) p0_whfast_dt & p15_whfast_dt (4 var probes each): exploratory cross-phase variational FTLE check
     on phases 0 and 15 (kept within 21.0 min budget stop line; full IAS15 extension on p=0,15 deferred
     and transparently logged as unfinished/deferred per preregistration stopping rule).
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

from common_s4 import (
    L0_SCALE_AU,
    S4_DATA,
    S4_TS,
    UNITS_META,
    V0_SCALE_AU_YR,
    _apply_binary_homothety,
    _rebind_whfast,
    build_v1_4body_sim,
    load_v1_setup,
)
from run_s4_batch2_p7_ftle_variational import (
    VAR_PROBES,
    _flow_unit_4d,
    _linearized_element_stretch,
    _package_ftle_output,
    run_variational_ftle,
)

PROBES_2 = VAR_PROBES[:2]  # s6_ex and s32_ex (both intervals, fast on IAS15)


def run_ias15_2probe_var(job: Tuple) -> Dict[str, object]:
    """Run 2-probe testparticle=2 IAS15 variational FTLE with custom epsilon and optional dx_pert_au."""
    t0_wall = time.perf_counter()
    tag, phase_idx, ias15_eps, dx_pert_au, cal, irow = job

    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    sim = build_v1_4body_sim(
        cal=cal,
        irow=irow,
        integrator="ias15",
        whfast_dt=1.25e-4,
        ias15_eps=ias15_eps,
        dx_pert_au=dx_pert_au,
    )
    ref_idx = 2
    massive_indices = [0, 1, 3]
    vsets = []
    for pr in PROBES_2:
        vs = sim.add_variation(testparticle=ref_idx)
        vp = vs.particles[0]
        w0 = pr["delta0"] * pr["uvec"]
        vp.x = float(w0[0] * L0_SCALE_AU)
        vp.y = float(w0[1] * L0_SCALE_AU)
        vp.vx = float(w0[2] * V0_SCALE_AU_YR)
        vp.vy = float(w0[3] * V0_SCALE_AU_YR)
        vsets.append(vs)

    sim.integrator = "ias15"
    sim.integrator.epsilon = ias15_eps
    sim.dt = 1.25e-4

    n_probes = len(PROBES_2)
    logs: List[List[Dict[str, float]]] = [[] for _ in range(n_probes)]
    last_renorm_t = [0.0 for _ in range(n_probes)]
    cum_log = [0.0 for _ in range(n_probes)]
    max_kick_j_err = 0.0

    def read_v() -> np.ndarray:
        arr = np.empty((n_probes, 4))
        for j, vs in enumerate(vsets):
            vp = vs.particles[0]
            arr[j] = [vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR]
        return arr

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev

        wb = read_v()
        _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
        wa = read_v()
        max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))

        sim.integrate(t_aim, exact_finish_time=1)
        t_now = float(sim.t)

        dt_rem = (t_now - t_prev) - 0.5 * dt_sub
        wb = read_v()
        _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
        wa = read_v()
        max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))

        seg_num = s + 1
        due = [j for j, pr in enumerate(PROBES_2) if (seg_num % pr["interval_segs"] == 0) or (seg_num == n_segments)]
        if due:
            zdot_u = _flow_unit_4d(sim, ref_idx, False, massive_indices)
            for j in due:
                pr = PROBES_2[j]
                vp = vsets[j].particles[0]
                w = np.array([vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR])
                wn = float(np.linalg.norm(w))
                dt_win = t_now - last_renorm_t[j]
                d0 = pr["delta0"]
                wu = w / wn
                par = abs(float(np.dot(wu, zdot_u)))
                frac_orth = math.sqrt(max(0.0, 1.0 - par * par))
                de_u, da_u = _linearized_element_stretch(sim, ref_idx, False, wu)
                ls = math.log(wn / d0)
                cum_log[j] += ls
                logs[j].append({
                    "t_yr": t_now,
                    "dt_yr": dt_win,
                    "log_stretch": ls,
                    "cum_log_stretch": cum_log[j],
                    "ftle_cum_yr_inv": cum_log[j] / t_now,
                    "ftle_step_yr_inv": ls / dt_win,
                    "frac_orth": frac_orth,
                    "de_per_unit_w": de_u,
                    "da_per_unit_w": da_u,
                })
                sc = d0 / wn
                vp.x *= sc
                vp.y *= sc
                vp.vx *= sc
                vp.vy *= sc
                last_renorm_t[j] = t_now

    return _package_ftle_output(tag, phase_idx, False, "ias15", 1.25e-4, "variational_conv", PROBES_2, logs, t_end, n_segments, max_kick_j_err, 0.0, time.perf_counter() - t0_wall)


def main() -> None:
    t0_all = time.perf_counter()
    print("=== [Stage 4 Batch 2B] A3 Convergence Resolution (IAS15 eps=1e-11 & +1e-10 Shadow) + Exploratory p=0,15 ===", flush=True)
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    irow0 = df_init[df_init["phase_idx"] == 0].iloc[0].to_dict()
    irow15 = df_init[df_init["phase_idx"] == 15].iloc[0].to_dict()

    all_rows = []
    timings = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(run_ias15_2probe_var, ("ias15_eps1e11", 7, 1e-11, 0.0, cal, irow7)): "p7_ias15_eps1e11",
            ex.submit(run_ias15_2probe_var, ("ias15_shadow_plus1e10", 7, 1e-9, +1e-10, cal, irow7)): "p7_ias15_shadow_plus1e10",
            ex.submit(run_variational_ftle, ("whfast_dt", 0, False, "whfast", 1.25e-4, 1e-9, cal, irow0)): "p0_whfast_dt_var",
            ex.submit(run_variational_ftle, ("whfast_dt", 15, False, "whfast", 1.25e-4, 1e-9, cal, irow15)): "p15_whfast_dt_var",
        }
        for fut in as_completed(futs):
            kname = futs[fut]
            res = fut.result()
            timings[kname] = float(res["wall_sec"])
            all_rows.extend(res["rows"])
            df_t = pd.DataFrame(res["rows"])
            print(
                f"  done {kname:26s} | full_med={df_t['ftle_full_0_end'].median():.3e} | "
                f"mid_6k_12k={df_t['ftle_mid_6k_12k'].median():.3e} | "
                f"onset_12k_19k={df_t['ftle_onset_12k_19k'].median():.3e} | "
                f"unlock={df_t['ftle_unlock_19k_end'].median():.3e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    df_out = pd.DataFrame(all_rows)
    df_out.to_csv(os.path.join(S4_DATA, "s4_batch2b_conv_and_exploratory.csv"), index=False)

    meta = {
        "batch": "Batch2B_convergence_and_exploratory_p0_p15",
        "units": UNITS_META,
        "wall_sec": time.perf_counter() - t0_all,
        "run_timings_sec": timings,
    }
    with open(os.path.join(S4_DATA, "s4_batch2b_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"Batch 2B total wall time: {meta['wall_sec']:.1f} s ({meta['wall_sec']/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    main()
