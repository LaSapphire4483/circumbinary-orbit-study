"""
Round 05 Stage 6 (Part 1, Neon Independent) — Chunked Orchestrator for Group 4 Replication.

Why this wrapper exists:
  The monolithic `wave1` command in sealed `run_s6_p1_group4_replication.py` hit the VM's 600-s
  single-command timeout after completing both IAS15 pairs and half of WHFast negative. To keep
  every Commit 1 sealed file strictly unmodified (`seal_g4_prereg.txt`) while finishing well under
  600 s per command (and eliminating redundant reference-trajectory restarts between + and - signs),
  this thin wrapper imports the exact unmodified primitives (`build_restarted_sim_from_s4`,
  `integrate_20yr_window`, `pair_window_metrics`, `_worker_continuous_ias15`, `run_finalize`) from
  `run_s6_p1_group4_replication.py` and runs in four fast waves (~2–6 min each):
    1) --stage ias15_pairs  : Mode A restarted sweeps for ias15_minus1e10 & ias15_plus1e10 (shared ref)
    2) --stage whfast_pairs : Mode A restarted sweeps for whfast_dt_minus1e10 & whfast_dt_plus1e10 (shared ref)
    3) --stage cont_g4_sens : Mode B continuous IAS15 main runs for Group 4 (ref & -1e-10) + Mode C sensitivity
    4) --stage cont_static  : Mode B continuous IAS15 dense static 4-body control (ref & -1e-10, seg 1129..1361)
    5) --stage finalize     : Assemble Wave 1/2 metadata and call sealed `run_finalize()`
"""

from __future__ import annotations

import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from run_s6_p1_group4_replication import (
    CRITICAL_SEGS,
    S4_TS,
    S5_TS,
    S6_CACHE,
    S6_DATA,
    _worker_continuous_ias15,
    _worker_restarted_pair_chunk,
    build_restarted_sim_from_s4,
    compute_unlock_marker,
    integrate_20yr_window,
    load_v1_setup,
    pair_window_metrics,
    run_finalize,
)


def _compute_archive_audit() -> Dict[str, Dict[str, object]]:
    traj_pairs = [
        ("ias15_minus1e10", "s4_p7_ias15_ref", "s4_p7_ias15_minus1e10", "s5_unrenorm_p7_ias15_ref", "s5_unrenorm_p7_ias15_minus1e10"),
        ("ias15_plus1e10", "s4_p7_ias15_ref", "s4_p7_ias15_plus1e10", "s5_unrenorm_p7_ias15_ref", "s5_unrenorm_p7_ias15_plus1e10"),
        ("whfast_dt_minus1e10", "s4_p7_whfast_dt_ref", "s4_p7_whfast_dt_minus1e10", "s5_unrenorm_p7_whfast_dt_ref", "s5_unrenorm_p7_whfast_dt_minus1e10"),
        ("whfast_dt_plus1e10", "s4_p7_whfast_dt_ref", "s4_p7_whfast_dt_plus1e10", "s5_unrenorm_p7_whfast_dt_ref", "s5_unrenorm_p7_whfast_dt_plus1e10"),
    ]
    audit = {}
    for pname, r4, s4, r5, s5 in traj_pairs:
        dr4 = np.load(os.path.join(S4_TS, f"{r4}.npz"))
        ds4 = np.load(os.path.join(S4_TS, f"{s4}.npz"))
        dr5 = np.load(os.path.join(S5_TS, f"{r5}.npz"))
        ds5 = np.load(os.path.join(S5_TS, f"{s5}.npz"))
        common = sorted(set(dr4.files) & set(dr5.files) - {"units_json"})
        max_diff_r = max(float(np.max(np.abs(dr4[k] - dr5[k]))) for k in common)
        max_diff_s = max(float(np.max(np.abs(ds4[k] - ds5[k]))) for k in common)
        t_un_r, _, _ = compute_unlock_marker(dr4["t_yr"], dr4["X"], dr4["Y"])
        t_un_s, _, _ = compute_unlock_marker(ds4["t_yr"], ds4["X"], ds4["Y"])
        t_cut = min(float(t_un_r), float(t_un_s))
        cx = (0.5 * dr4["s1_x"] + 0.5 * dr4["s2_x"] + 0.03 * dr4["out_x"]) / 1.03
        cy = (0.5 * dr4["s1_y"] + 0.5 * dr4["s2_y"] + 0.03 * dr4["out_y"]) / 1.03
        cvx = (0.5 * dr4["s1_vx"] + 0.5 * dr4["s2_vx"] + 0.03 * dr4["out_vx"]) / 1.03
        cvy = (0.5 * dr4["s1_vy"] + 0.5 * dr4["s2_vy"] + 0.03 * dr4["out_vy"]) / 1.03
        seg_start = int(np.argmin(np.abs(dr4["t_yr"] - 17500.0)))
        eligible_segs = [int(i) for i in range(seg_start, 1500) if (float(dr4["t_yr"][i]) + 20.0) < t_cut]
        audit[pname] = {
            "common_fields_count": len(common),
            "max_abs_diff_s4_vs_s5_ref": max_diff_r,
            "max_abs_diff_s4_vs_s5_sh": max_diff_s,
            "t_unlock_ref_yr": float(t_un_r),
            "t_unlock_sh_yr": float(t_un_s),
            "t_cut_yr": t_cut,
            "max_com_pos_au": float(max(np.max(np.abs(cx)), np.max(np.abs(cy)))),
            "max_com_vel_au_yr": float(max(np.max(np.abs(cvx)), np.max(np.abs(cvy)))),
            "seg_start_nearest_17500": seg_start,
            "seg_end_strict_pre_unlock": eligible_segs[-1],
            "n_eligible_segs": len(eligible_segs),
        }
    return audit


def _worker_shared_ref_chunk(args: Tuple) -> List[Dict[str, object]]:
    """Compute ref once per segment, then pair with -1e-10 and +1e-10 (exact same physics, 33% fewer restarts)."""
    integ, ref_tag, minus_tag, plus_tag, name_m, name_p, segs_chunk, max_seg_m, max_seg_p, t_cut_m, t_cut_p, tau_ab, seg_edges = args
    wdt = 1.25e-4
    eps = 1e-9
    dr = np.load(os.path.join(S4_TS, f"{ref_tag}.npz"))
    dm = np.load(os.path.join(S4_TS, f"{minus_tag}.npz"))
    dp = np.load(os.path.join(S4_TS, f"{plus_tag}.npz"))

    def nxt(d, s):
        if (s + 1) >= len(d["t_yr"]):
            return None
        return (
            float(d["s1_x"][s + 1]), float(d["s1_y"][s + 1]),
            float(d["s2_x"][s + 1]), float(d["s2_y"][s + 1]),
            float(d["px_rel"][s + 1]), float(d["py_rel"][s + 1]),
            float(d["out_x"][s + 1]), float(d["out_y"][s + 1]),
        )

    rows = []
    for s in segs_chunk:
        sim_r = build_restarted_sim_from_s4(dr, s, integ, whfast_dt=wdt, ias15_eps=eps)
        br = integrate_20yr_window(
            sim_r, s, seg_edges, tau_ab, integ, whfast_dt=wdt, is_static=False,
            kick_scales_half=dr["kick_scales_half"], kick_scales_rem=dr["kick_scales_rem"],
            archived_next_state=nxt(dr, s), dt_burst=0.004,
        )
        if s <= max_seg_m:
            sim_m = build_restarted_sim_from_s4(dm, s, integ, whfast_dt=wdt, ias15_eps=eps)
            bm = integrate_20yr_window(
                sim_m, s, seg_edges, tau_ab, integ, whfast_dt=wdt, is_static=False,
                kick_scales_half=dm["kick_scales_half"], kick_scales_rem=dm["kick_scales_rem"],
                archived_next_state=nxt(dm, s), dt_burst=0.004,
            )
            rm = pair_window_metrics(br, bm, t_cut_m)
            rm.update({"pair": name_m, "integrator": integ, "ias15_eps": eps, "dt_burst_yr": 0.004})
            rows.append(rm)
        if s <= max_seg_p:
            sim_p = build_restarted_sim_from_s4(dp, s, integ, whfast_dt=wdt, ias15_eps=eps)
            bp = integrate_20yr_window(
                sim_p, s, seg_edges, tau_ab, integ, whfast_dt=wdt, is_static=False,
                kick_scales_half=dp["kick_scales_half"], kick_scales_rem=dp["kick_scales_rem"],
                archived_next_state=nxt(dp, s), dt_burst=0.004,
            )
            rp = pair_window_metrics(br, bp, t_cut_p)
            rp.update({"pair": name_p, "integrator": integ, "ias15_eps": eps, "dt_burst_yr": 0.004})
            rows.append(rp)
    return rows


def run_solver_pairs(solver_kind: str) -> None:
    t0 = time.perf_counter()
    cal, _ = load_v1_setup()
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, float(cal["t_end"]), 1501)
    audit = _compute_archive_audit()

    if solver_kind == "ias15":
        am, ap = audit["ias15_minus1e10"], audit["ias15_plus1e10"]
        spec = ("ias15", "s4_p7_ias15_ref", "s4_p7_ias15_minus1e10", "s4_p7_ias15_plus1e10",
                "ias15_minus1e10", "ias15_plus1e10", am["seg_end_strict_pre_unlock"], ap["seg_end_strict_pre_unlock"],
                am["t_cut_yr"], ap["t_cut_yr"])
        s0 = am["seg_start_nearest_17500"]
        s1 = max(am["seg_end_strict_pre_unlock"], ap["seg_end_strict_pre_unlock"])
    else:
        am, ap = audit["whfast_dt_minus1e10"], audit["whfast_dt_plus1e10"]
        spec = ("whfast", "s4_p7_whfast_dt_ref", "s4_p7_whfast_dt_minus1e10", "s4_p7_whfast_dt_plus1e10",
                "whfast_dt_minus1e10", "whfast_dt_plus1e10", am["seg_end_strict_pre_unlock"], ap["seg_end_strict_pre_unlock"],
                am["t_cut_yr"], ap["t_cut_yr"])
        s0 = am["seg_start_nearest_17500"]
        s1 = max(am["seg_end_strict_pre_unlock"], ap["seg_end_strict_pre_unlock"])

    segs = list(range(s0, s1 + 1))
    chunks = [list(c) for c in np.array_split(segs, 4) if len(c)]
    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [
            ex.submit(_worker_shared_ref_chunk, (spec[0], spec[1], spec[2], spec[3], spec[4], spec[5], ch, spec[6], spec[7], spec[8], spec[9], tau_ab, seg_edges))
            for ch in chunks
        ]
        for fut in as_completed(futs):
            res = fut.result()
            rows.extend(res)
            print(f"  done {solver_kind} chunk ({len(res)} pair-windows)", flush=True)

    df = pd.DataFrame(rows).sort_values(["pair", "segment"]).reset_index(drop=True)
    df.to_csv(os.path.join(S6_CACHE, f"dense_{solver_kind}.csv"), index=False)
    with open(os.path.join(S6_CACHE, f"dense_{solver_kind}_meta.json"), "w") as f:
        json.dump({"wall_sec": time.perf_counter() - t0, "n_rows": len(df)}, f, indent=2)
    print(f"{solver_kind}_pairs completed in {time.perf_counter() - t0:.1f} s ({len(df)} rows)", flush=True)


def run_cont_g4_and_sens() -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, float(cal["t_end"]), 1501)
    audit = _compute_archive_audit()
    t_cut_g4 = audit["ias15_minus1e10"]["t_cut_yr"]

    print("=== [Stage 6 Part 1] Mode B Continuous Group 4 + Mode C Sensitivity (4 cores) ===", flush=True)
    cont_jobs = [
        ("cont_p7_ias15_ref", False, 0.0, cal, irow7, list(CRITICAL_SEGS)),
        ("cont_p7_ias15_minus1e10", False, -1e-10, cal, irow7, list(CRITICAL_SEGS)),
    ]
    sens_jobs = [
        ("g4_eps1e11_dt004", "s4_p7_ias15_ref", "s4_p7_ias15_minus1e10", "ias15", 1.25e-4, 1e-11, 0.004, list(CRITICAL_SEGS), tau_ab, seg_edges, t_cut_g4),
        ("g4_eps1e9_dt001", "s4_p7_ias15_ref", "s4_p7_ias15_minus1e10", "ias15", 1.25e-4, 1e-9, 0.001, list(CRITICAL_SEGS), tau_ab, seg_edges, t_cut_g4),
        ("g4_eps1e11_dt001", "s4_p7_ias15_ref", "s4_p7_ias15_minus1e10", "ias15", 1.25e-4, 1e-11, 0.001, list(CRITICAL_SEGS), tau_ab, seg_edges, t_cut_g4),
    ]

    cont_res = {}
    sens_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {}
        for jb in cont_jobs:
            futs[ex.submit(_worker_continuous_ias15, jb)] = ("cont", jb[0])
        for jb in sens_jobs:
            futs[ex.submit(_worker_restarted_pair_chunk, jb)] = ("sens", jb[0])
        for fut in as_completed(futs):
            kind, tg = futs[fut]
            res = fut.result()
            if kind == "cont":
                cont_res[tg] = res
                print(f"  done cont {tg:24s} | t_un={res['t_unlock_yr']:.2f} | {res['wall_sec']:.1f}s", flush=True)
            else:
                sens_rows.extend(res)
                print(f"  done sens {tg:24s} ({len(res)} windows)", flush=True)

    df_sens = pd.DataFrame(sens_rows).sort_values(["pair", "segment"]).reset_index(drop=True)
    df_sens.to_csv(os.path.join(S6_DATA, "s6_p1_group4_sensitivity.csv"), index=False)

    d_r4 = np.load(os.path.join(S4_TS, "s4_p7_ias15_ref.npz"))
    d_m4 = np.load(os.path.join(S4_TS, "s4_p7_ias15_minus1e10.npz"))
    cont_audit = {}
    for tg, d4 in [("cont_p7_ias15_ref", d_r4), ("cont_p7_ias15_minus1e10", d_m4)]:
        px_diff = float(np.max(np.abs(np.array(cont_res[tg]["px_hist"]) - d4["px_rel"])))
        py_diff = float(np.max(np.abs(np.array(cont_res[tg]["py_hist"]) - d4["py_rel"])))
        cont_audit[tg] = {"max_pos_diff_vs_s4_au": max(px_diff, py_diff), "t_unlock_yr": cont_res[tg]["t_unlock_yr"], "wall_sec": cont_res[tg]["wall_sec"]}

    t_cut_cont = min(cont_res["cont_p7_ias15_ref"]["t_unlock_yr"], cont_res["cont_p7_ias15_minus1e10"]["t_unlock_yr"])
    cont_crit_rows = []
    for s in CRITICAL_SEGS:
        br = dict(cont_res["cont_p7_ias15_ref"]["bursts"][s])
        bs = dict(cont_res["cont_p7_ias15_minus1e10"]["bursts"][s])
        br["prof_rot"], br["prof_inert"] = np.array(br["prof_rot"]), np.array(br["prof_inert"])
        bs["prof_rot"], bs["prof_inert"] = np.array(bs["prof_rot"]), np.array(bs["prof_inert"])
        row = pair_window_metrics(br, bs, t_cut_cont)
        row["pair"] = "ias15_minus1e10_continuous"
        cont_crit_rows.append(row)

    pd.DataFrame(cont_crit_rows).to_csv(os.path.join(S6_DATA, "s6_p1_group4_continuous_critical.csv"), index=False)
    with open(os.path.join(S6_CACHE, "cont_g4_meta.json"), "w") as f:
        json.dump({"continuous_audit": cont_audit, "t_cut_cont_yr": t_cut_cont, "wall_sec": time.perf_counter() - t0}, f, indent=2)
    print(f"cont_g4_sens completed in {time.perf_counter() - t0:.1f} s", flush=True)


def run_cont_static() -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    audit = _compute_archive_audit()
    t_cut_g4 = audit["ias15_minus1e10"]["t_cut_yr"]
    static_segs = list(range(1129, 1362))

    print("=== [Stage 6 Part 1] Mode B Continuous Dense Static 4-Body Control (233 windows) ===", flush=True)
    jobs = [
        ("cont_static_ias15_ref", True, 0.0, cal, irow7, static_segs),
        ("cont_static_ias15_minus1e10", True, -1e-10, cal, irow7, static_segs),
    ]
    res_map = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(_worker_continuous_ias15, jb): jb[0] for jb in jobs}
        for fut in as_completed(futs):
            tg = futs[fut]
            r = fut.result()
            res_map[tg] = r
            print(f"  done {tg:28s} | bursts={len(r['bursts'])} | {r['wall_sec']:.1f}s", flush=True)

    static_rows = []
    for s in static_segs:
        br = dict(res_map["cont_static_ias15_ref"]["bursts"][s])
        bs = dict(res_map["cont_static_ias15_minus1e10"]["bursts"][s])
        br["prof_rot"], br["prof_inert"] = np.array(br["prof_rot"]), np.array(br["prof_inert"])
        bs["prof_rot"], bs["prof_inert"] = np.array(bs["prof_rot"]), np.array(bs["prof_inert"])
        row = pair_window_metrics(br, bs, t_cut_g4)
        row["pair"] = "static_ias15_minus1e10"
        static_rows.append(row)

    pd.DataFrame(static_rows).to_csv(os.path.join(S6_DATA, "s6_p1_static_dense_control.csv"), index=False)
    with open(os.path.join(S6_CACHE, "cont_static_meta.json"), "w") as f:
        json.dump(
            {
                "static_wall_sec": {"ref": res_map["cont_static_ias15_ref"]["wall_sec"], "minus1e10": res_map["cont_static_ias15_minus1e10"]["wall_sec"]},
                "wall_sec": time.perf_counter() - t0,
            },
            f,
            indent=2,
        )
    print(f"cont_static completed in {time.perf_counter() - t0:.1f} s", flush=True)


def run_chunked_finalize() -> None:
    audit = _compute_archive_audit()
    df_i = pd.read_csv(os.path.join(S6_CACHE, "dense_ias15.csv"))
    df_w = pd.read_csv(os.path.join(S6_CACHE, "dense_whfast.csv"))
    df_all = pd.concat([df_i, df_w], ignore_index=True).sort_values(["pair", "segment"]).reset_index(drop=True)
    df_all.to_csv(os.path.join(S6_DATA, "s6_p1_restarted_dense_4pairs.csv"), index=False)

    mi = json.load(open(os.path.join(S6_CACHE, "dense_ias15_meta.json")))
    mw = json.load(open(os.path.join(S6_CACHE, "dense_whfast_meta.json")))
    mg = json.load(open(os.path.join(S6_CACHE, "cont_g4_meta.json")))
    ms = json.load(open(os.path.join(S6_CACHE, "cont_static_meta.json")))

    with open(os.path.join(S6_CACHE, "wave1_meta.json"), "w") as f:
        json.dump({"archive_audit": audit, "wall_sec": float(mi["wall_sec"]) + float(mw["wall_sec"])}, f, indent=2)
    with open(os.path.join(S6_CACHE, "wave2_meta.json"), "w") as f:
        json.dump(
            {
                "continuous_audit": mg["continuous_audit"],
                "t_cut_cont_yr": mg["t_cut_cont_yr"],
                "static_wall_sec": ms["static_wall_sec"],
                "wall_sec": float(mg["wall_sec"]) + float(ms["wall_sec"]),
            },
            f,
            indent=2,
        )
    run_finalize()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["ias15_pairs", "whfast_pairs", "cont_g4_sens", "cont_static", "finalize"])
    args = ap.parse_args()
    if args.stage == "ias15_pairs":
        run_solver_pairs("ias15")
    elif args.stage == "whfast_pairs":
        run_solver_pairs("whfast")
    elif args.stage == "cont_g4_sens":
        run_cont_g4_and_sens()
    elif args.stage == "cont_static":
        run_cont_static()
    else:
        run_chunked_finalize()
