"""
Round 05 Stage 6 (Part 2, Neon Independent) — Gate-Triggered Phases 0 & 15 Native IAS15 Extension.

Executed ONLY after `run_s6_p2_r1_revisit.py` passes R1_v2 (100% three-clock & exact 1224 pre-reset checks)
and within budget. Uses FIXED 2-probe (s6, s30) exact variational layout (zero interpolation at 1,224)
plus native IAS15 unrenormalized free shadows (ref, +-1e-10 AU) with kick-consistent co-rotating G_rot.
Explicitly marked as cross-phase verification on known phases, NOT blind out-of-sample tests.
Reserved unseen systems U1-U3 remain strictly untouched.
"""

from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S6_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S6_DATA = os.path.join(S6_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S6_DIR, "..", "..", ".."))
S4_SRC = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "src")
S5_SRC = os.path.join(REPO_ROOT, "round-05", "stage-5", "neon", "src")
for p in (S5_SRC, S4_SRC):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_s4 import (  # noqa: E402
    BURST_CHECKPOINTS_YR,
    UNITS_META,
    _apply_binary_homothety,
    build_v1_4body_sim,
    compute_unlock_marker,
    extract_full_snapshot,
    load_v1_setup,
)
from common_s5 import run_kick_consistent_burst  # noqa: E402
from run_s5_part2_p7_verification import summarize_dual_frame_pair  # noqa: E402
from run_s6_p2_r1_revisit import _run_var_exact_1224  # noqa: E402

S6_TS = os.path.join(S6_DATA, "timeseries")
os.makedirs(S6_TS, exist_ok=True)


def _run_unrenorm_s6_ias15(job):
    import math
    t0_wall = time.perf_counter()
    tag, pidx, dx, cal, irow = job
    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)
    sim = build_v1_4body_sim(cal=cal, irow=irow, integrator="ias15", whfast_dt=1.25e-4, ias15_eps=1e-9, dx_pert_au=dx)

    keys = ["t_yr", "px_rel", "py_rel", "pvx_rel", "pvy_rel", "a_b", "lam_out", "a_p", "e_p", "varpi_p", "X", "Y"]
    rec = {k: np.full(n_segments + 1, np.nan) for k in keys}
    sn0 = extract_full_snapshot(sim, is_kepler=False)
    for k in keys:
        rec[k][0] = sn0[k]
    cp_set = set(int(np.argmin(np.abs(seg_edges - tc))) for tc in BURST_CHECKPOINTS_YR)
    bursts_kicked = {}
    if 0 in cp_set:
        bursts_kicked[0] = run_kick_consistent_burst(sim, 0, seg_edges, tau_ab, False, False, True, "ias15", 1.25e-4)

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev
        _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
        sim.integrate(t_aim, exact_finish_time=1)
        t_now = float(sim.t)
        dt_rem = (t_now - t_prev) - 0.5 * dt_sub
        _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
        sn = extract_full_snapshot(sim, is_kepler=False)
        for k in keys:
            rec[k][s + 1] = sn[k]
        if (s + 1) in cp_set:
            bursts_kicked[s + 1] = run_kick_consistent_burst(sim, s + 1, seg_edges, tau_ab, False, False, True, "ias15", 1.25e-4)

    np.savez_compressed(os.path.join(S6_TS, f"s6_unrenorm_{tag}.npz"), **rec, units_json=json.dumps(UNITS_META))
    t_un, A_late, dth_late = compute_unlock_marker(rec["t_yr"], rec["X"], rec["Y"])
    outcome = "sustained_capture" if (A_late < 140.0 and dth_late < 300.0 and math.isnan(t_un)) else "temporary_capture"
    return {
        "tag": tag, "phase_idx": pidx, "is_static": False, "integrator": "ias15", "dx_pert_au": dx,
        "outcome": outcome, "t_unlock_yr": float(t_un), "e_final_raw": float(rec["e_p"][-1]),
        "rec_t": rec["t_yr"], "rec_px": rec["px_rel"], "rec_py": rec["py_rel"],
        "bursts_kicked": bursts_kicked, "bursts_nokick": {}, "wall_sec": time.perf_counter() - t0_wall,
    }


def main() -> None:
    t0 = time.perf_counter()
    r1_path = os.path.join(S6_DATA, "s6_p2_r1_revisit_summary.json")
    if not os.path.exists(r1_path):
        raise RuntimeError("Run run_s6_p2_r1_revisit.py first!")
    r1 = json.load(open(r1_path))
    if not r1.get("R1_v2_pass", False):
        out = {"executed": False, "reason": "R1_v2 gate did not pass", "wall_sec": time.perf_counter() - t0}
        json.dump(out, open(os.path.join(S6_DATA, "s6_p2_p0_p15_meta.json"), "w"), indent=2)
        print("Skipping Phases 0 & 15 extension: R1_v2 gate did not pass.")
        return

    cal, df_init = load_v1_setup()
    irow0 = df_init[df_init["phase_idx"] == 0].iloc[0].to_dict()
    irow15 = df_init[df_init["phase_idx"] == 15].iloc[0].to_dict()

    print("=== [Stage 6 Part 2 - Gate-Triggered] Phases 0 & 15 Native IAS15 Variational (Fixed 2-Probe) + Free Shadows ===", flush=True)
    var_jobs = [
        ("p0_ias15_2probe", cal, irow0, "ias15", 1.25e-4, 1e-9, False, False, (6, 30)),
        ("p15_ias15_2probe", cal, irow15, "ias15", 1.25e-4, 1e-9, False, False, (6, 30)),
    ]
    un_jobs = [
        ("p0_ias15_ref", 0, 0.0, cal, irow0),
        ("p0_ias15_plus1e10", 0, +1e-10, cal, irow0),
        ("p0_ias15_minus1e10", 0, -1e-10, cal, irow0),
        ("p15_ias15_ref", 15, 0.0, cal, irow15),
        ("p15_ias15_plus1e10", 15, +1e-10, cal, irow15),
        ("p15_ias15_minus1e10", 15, -1e-10, cal, irow15),
    ]

    var_res = {}
    un_res: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {}
        for jb in var_jobs:
            futs[ex.submit(_run_var_exact_1224, jb)] = ("var", jb[0])
        for jb in un_jobs[:2]:
            futs[ex.submit(_run_unrenorm_s6_ias15, jb)] = ("un", jb[0])
        for fut in as_completed(futs):
            kind, tg = futs[fut]
            r = fut.result()
            if kind == "var":
                var_res[tg] = r
            else:
                un_res[tg] = r
            print(f"  done waveA {kind:3s} {tg:22s} | {r['wall_sec']:.1f}s", flush=True)

    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_run_unrenorm_s6_ias15, jb): jb[0] for jb in un_jobs[2:]}
        for fut in as_completed(futs):
            tg = futs[fut]
            r = fut.result()
            un_res[tg] = r
            print(f"  done waveB un  {tg:22s} | {r['outcome']:17s} t_un={r['t_unlock_yr']:7.1f} | {r['wall_sec']:.1f}s", flush=True)

    # Summarize variational exact shared windows
    vrows = []
    for pidx, tg in [(0, "p0_ias15_2probe"), (15, "p15_ias15_2probe")]:
        r = var_res[tg]
        for iseg in (6, 30):
            def rate(s0, s1):
                return (r["bound_cl"][iseg][s1] - r["bound_cl"][iseg][s0]) / (r["bound_t_rec"][s1] - r["bound_t_rec"][s0])
            vrows.append({
                "phase_idx": pidx,
                "reset_segs": iseg,
                "rate_390_774": rate(390, 774),
                "rate_780_1224": rate(780, 1224),
                "rate_1230_1500": rate(1230, 1500),
                "rate_0_1500": rate(0, 1500),
                "max_kick_j_err": r["max_kick_j_err"],
                "max_star_var": r["max_star_var"],
            })
    pd.DataFrame(vrows).to_csv(os.path.join(S6_DATA, "s6_p2_p0_p15_ias15_var.csv"), index=False)

    srows = []
    for pidx, rtg, ptg, mtg in [(0, "p0_ias15_ref", "p0_ias15_plus1e10", "p0_ias15_minus1e10"),
                                (15, "p15_ias15_ref", "p15_ias15_plus1e10", "p15_ias15_minus1e10")]:
        for stg, plab in [(ptg, "+1e-10"), (mtg, "-1e-10")]:
            sr, _ = summarize_dual_frame_pair(un_res[rtg], un_res[stg], pidx, "4body_ias15", plab, use_nokick=False)
            srows.append(sr)
    df_sum = pd.DataFrame(srows)
    df_sum.to_csv(os.path.join(S6_DATA, "s6_p2_p0_p15_ias15_dualframe.csv"), index=False)

    meta = {"executed": True, "wall_sec": time.perf_counter() - t0, "units": UNITS_META}
    json.dump(meta, open(os.path.join(S6_DATA, "s6_p2_p0_p15_meta.json"), "w"), indent=2)
    print(pd.DataFrame(vrows).to_string(index=False))
    print(df_sum[["phase_idx", "pert", "earlier_unlock_yr", "first_D_0p1AU_yr", "first_G_rot_1pct_yr", "max_pre_G_rot_pct", "R3_rot_1pct_pre_unlock"]].to_string(index=False))
    print(f"Phases 0 & 15 extension completed in {meta['wall_sec']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
