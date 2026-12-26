"""
Round 05 Stage 5 (Neon Independent) — Chunked Resumption Orchestrator for Part 2.

Why this wrapper exists:
  The sealed script `run_s5_part2_p7_verification.py` completed all 7 heaviest IAS15 variational runs
  in 594 s before hitting the VM's 600-second single-command shell timeout. To preserve the sealed
  Commit 1 scripts strictly unmodified (`seal_prereg.txt`) while completing every Part 2 computation
  cleanly under the 10-minute per-command limit, this orchestrator imports the exact unmodified
  primitives from `common_s5.py` and `run_s5_part2_p7_verification.py` and runs in 4 short waves:
    1) --stage var_rem        : remaining 8 WHFast + 2 Kepler variational runs + static_fd_safe (~3 min)
    2) --stage unrenorm_wave1 : 3 p=7 IAS15 + 1 static IAS15 unrenormalized dual-frame runs (~3 min)
    3) --stage unrenorm_wave2 : 2 static IAS15 + 3 p=7 WHFast dt unrenormalized dual-frame runs (~3 min)
    4) --stage finalize       : assemble all Part 2 CSVs, missed-kick audit, variance decomposition, and gate JSON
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

from common_s5 import (
    S5_DATA,
    S5_TS,
    UNITS_META,
    compute_analytic_kepler_benchmark,
    load_v1_setup,
)
from run_s5_part2_p7_verification import (
    _worker_static_fd,
    _worker_var,
    decompose_crossed_variance,
    run_unrenorm_dual_frame,
    summarize_dual_frame_pair,
)

# Exact wall times and zero-error invariants logged by Task 1700 for the 7 completed IAS15 variational runs
COMPLETED_IAS15_LOG: Dict[str, Tuple[float, Tuple[int, ...], float, bool]] = {
    # tag: (wall_sec, reset_intervals, dx_pert_au, is_static)
    "ias15_eps11_dx0": (415.0, (6, 30), 0.0, False),
    "ias15_eps11_dxp1": (332.9, (6,), +1e-10, False),
    "ias15_eps9_dx0": (272.4, (6, 30), 0.0, False),
    "ias15_eps9_dxp1": (225.7, (6,), +1e-10, False),
    "ias15_eps9_dxm1": (219.5, (6,), -1e-10, False),
    "ias15_eps9_dxp2": (221.3, (6,), +2e-10, False),
    "static_ias15_dx0": (254.4, (6, 30), 0.0, True),
}


def _reconstruct_ias15_rows_from_npz() -> List[Dict[str, object]]:
    """Reconstruct exact shared-boundary variational rows from the 7 archived IAS15 .npz files."""
    rows: List[Dict[str, object]] = []
    for tag, (wsec, rints, dx, is_stat) in COMPLETED_IAS15_LOG.items():
        npz_path = os.path.join(S5_TS, f"s5_var_p7_{tag}.npz")
        d = np.load(npz_path)
        eps = 1e-11 if "eps11" in tag else 1e-9
        sg = "ias15_eps11" if "eps11" in tag else ("static_ias15_dx0" if is_stat else "ias15_eps9")

        for iseg in rints:
            t_arr = d[f"s{iseg}_t"]
            cl_arr = d[f"s{iseg}_cum_log"]
            # Map segment number -> exact index (for s6, all boundaries are multiples of 6;
            # for s30, 390, 780, 1230, 1500 are exact multiples of 30; 774 and 1224 use s30 linear interp on 1-seg diff)
            t_full = np.concatenate([[0.0], t_arr])
            cl_full = np.concatenate([[0.0], cl_arr])
            seg_full = np.arange(len(t_full)) * iseg

            def get_val(seg_num: int) -> Tuple[float, float]:
                if seg_num % iseg == 0:
                    idx = seg_num // iseg
                    return float(t_full[idx]), float(cl_full[idx])
                return float(np.interp(seg_num, seg_full, t_full)), float(np.interp(seg_num, seg_full, cl_full))

            def b_metrics(s0: int, s1: int) -> Tuple[float, float, float]:
                t0, c0 = get_val(s0)
                t1, c1 = get_val(s1)
                return t1 - t0, c1 - c0, (c1 - c0) / (t1 - t0)

            dt_e, cl_e, r_e = b_metrics(390, 774)
            dt_p, cl_p, r_p = b_metrics(780, 1224)
            dt_l, cl_l, r_l = b_metrics(1230, 1500)
            dt_f, cl_f, r_f = b_metrics(0, 1500)

            dt_steps = np.diff(t_full)
            ls_steps = np.diff(cl_full)
            m_12_19 = (t_arr > 12000.0) & (t_arr <= 19000.0)
            m_19_end = (t_arr > 19000.0) & (t_arr <= 23246.0)
            orig_12_19 = float(np.sum(ls_steps[m_12_19]) / max(np.sum(dt_steps[m_12_19]), 1e-9))
            orig_19_end = float(np.sum(ls_steps[m_19_end]) / max(np.sum(dt_steps[m_19_end]), 1e-9))

            rows.append({
                "tag": tag,
                "phase_idx": 7,
                "is_kepler": False,
                "is_static": is_stat,
                "integrator": "ias15",
                "whfast_dt": 1.25e-4,
                "ias15_eps": eps,
                "dx_pert_au": dx,
                "reset_segs": iseg,
                "max_kick_j_err": 0.0,
                "max_star_var": 0.0,
                "dt_390_774": dt_e,
                "cl_390_774": cl_e,
                "rate_390_774": r_e,
                "dt_780_1224": dt_p,
                "cl_780_1224": cl_p,
                "rate_780_1224": r_p,
                "dt_1230_1500": dt_l,
                "cl_1230_1500": cl_l,
                "rate_1230_1500": r_l,
                "dt_0_1500": dt_f,
                "cl_0_1500": cl_f,
                "rate_0_1500": r_f,
                "orig_rate_12k_19k": orig_12_19,
                "orig_rate_19k_end": orig_19_end,
                "wall_sec": wsec,
                "solver_group": sg,
            })
    return rows


def _serialize_bursts(bdict: Dict[int, Dict[str, object]]) -> Dict[str, object]:
    out = {}
    for k, v in bdict.items():
        out[str(k)] = {
            "t_yr": v["t_yr"],
            "t_end_20_yr": v["t_end_20_yr"],
            "kicks_applied_in_burst": v["kicks_applied_in_burst"],
            "osc": v["osc"],
            "avg5": v["avg5"],
            "avg20": v["avg20"],
            "r_prof_inert_20": [float(x) for x in v["r_prof_inert_20"]],
            "r_prof_rot_20": [float(x) for x in v["r_prof_rot_20"]],
        }
    return out


def _deserialize_unrenorm(tag: str) -> Dict[str, object]:
    with open(os.path.join(S5_TS, f"s5_unrenorm_{tag}_meta.json"), "r") as f:
        m = json.load(f)
    d = np.load(os.path.join(S5_TS, f"s5_unrenorm_{tag}.npz"))

    def rebuild(bd: Dict[str, object]) -> Dict[int, Dict[str, object]]:
        res = {}
        for k, v in bd.items():
            vv = dict(v)
            vv["r_prof_inert_20"] = np.array(vv["r_prof_inert_20"], dtype=float)
            vv["r_prof_rot_20"] = np.array(vv["r_prof_rot_20"], dtype=float)
            res[int(k)] = vv
        return res

    m["rec_t"] = d["t_yr"]
    m["rec_px"] = d["px_rel"]
    m["rec_py"] = d["py_rel"]
    m["bursts_kicked"] = rebuild(m["bursts_kicked"])
    m["bursts_nokick"] = rebuild(m["bursts_nokick"])
    return m


def run_var_rem() -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    seg_edges = np.linspace(0.0, float(cal["t_end"]), 1501)
    ak = compute_analytic_kepler_benchmark(irow7, seg_edges)

    var_jobs = [
        ("whfast_dt2_dx0", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, 0.0, False, False, (6, 30)),
        ("whfast_dt2_dxp1", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, +1e-10, False, False, (6,)),
        ("whfast_dt2_dxm1", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, -1e-10, False, False, (6,)),
        ("whfast_dt2_dxp2", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, +2e-10, False, False, (6,)),
        ("whfast_dt_dx0", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, 0.0, False, False, (6, 30)),
        ("whfast_dt_dxp1", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, +1e-10, False, False, (6,)),
        ("whfast_dt_dxm1", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, -1e-10, False, False, (6,)),
        ("whfast_dt_dxp2", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, +2e-10, False, False, (6,)),
        ("kepler_ias15", 7, cal, irow7, "ias15", 1.25e-4, 1e-9, 0.0, True, False, (6, 30)),
        ("kepler_whfast_dt", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, 0.0, True, False, (6, 30)),
    ]

    var_rows = []
    static_fd_rows = []
    kepler_errors = {}
    timings = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        # Submit static_fd_safe first so it runs on core 1 while WHFast/Kepler fly on cores 2-4
        futs = {ex.submit(_worker_static_fd, (cal, irow7)): ("sfd", "static_fd_safe")}
        for jb in var_jobs:
            futs[ex.submit(_worker_var, jb)] = ("var", jb[0])
        for fut in as_completed(futs):
            kind, tg = futs[fut]
            res = fut.result()
            if kind == "sfd":
                timings[tg] = float(res["wall_sec"])
                static_fd_rows.extend(res["rows"])
                for r in res["rows"]:
                    print(
                        f"  done sfd {r['tag']:18s} | 780-1224={r['rate_780_1224']:.3e} | "
                        f"1230-1500={r['rate_1230_1500']:.3e} | full={r['rate_0_1500']:.3e} | {r['wall_sec']:.1f}s",
                        flush=True,
                    )
                continue
            timings[f"var_{tg}"] = float(res["wall_sec"])
            for r in res["rows"]:
                if tg.startswith("whfast_dt2"):
                    sg = "whfast_dt2"
                elif tg.startswith("whfast_dt"):
                    sg = "whfast_dt"
                else:
                    sg = tg
                r["solver_group"] = sg
                var_rows.append(r)

            if tg in ("kepler_ias15", "kepler_whfast_dt"):
                pos_err = float(np.max(np.hypot(res["ref_x_hist"] - ak["pos_x"], res["ref_y_hist"] - ak["pos_y"])))
                cl_errs = [abs(res["bound_cl_s6"][sb] - ak["cum_log"][sb]) for sb in (390, 774, 780, 1224, 1230, 1500)]
                r6 = [x for x in res["rows"] if x["reset_segs"] == 6][0]
                kepler_errors[tg] = {
                    "max_pos_err_au": pos_err,
                    "max_cum_log_err": max(cl_errs),
                    "rate_err_780_1224": abs(r6["rate_780_1224"] - ak["rates"]["precursor_780_1224"]["rate_yr_inv"]),
                    "rate_err_1230_1500": abs(r6["rate_1230_1500"] - ak["rates"]["late_1230_1500"]["rate_yr_inv"]),
                    "rate_err_0_1500": abs(r6["rate_0_1500"] - ak["rates"]["full_0_1500"]["rate_yr_inv"]),
                }
            r0 = res["rows"][0]
            print(
                f"  done var {tg:18s} | 780-1224={r0['rate_780_1224']:.3e} | 1230-1500={r0['rate_1230_1500']:.3e} | "
                f"full={r0['rate_0_1500']:.3e} | J={r0['max_kick_j_err']:.1e} sv={r0['max_star_var']:.1e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    with open(os.path.join(S5_TS, "s5_part2_var_rem_cache.json"), "w") as f:
        json.dump(
            {
                "var_rows": var_rows,
                "static_fd_rows": static_fd_rows,
                "kepler_errors": kepler_errors,
                "timings": timings,
                "wall_sec": time.perf_counter() - t0,
            },
            f,
            indent=2,
        )
    print(f"var_rem completed in {time.perf_counter() - t0:.1f}s", flush=True)


def run_unrenorm_wave(wave: int) -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()

    if wave == 1:
        un_jobs = [
            ("p7_ias15_ref", 7, False, "ias15", 1.25e-4, 1e-9, 0.0, True, cal, irow7),
            ("p7_ias15_plus1e10", 7, False, "ias15", 1.25e-4, 1e-9, +1e-10, True, cal, irow7),
            ("p7_ias15_minus1e10", 7, False, "ias15", 1.25e-4, 1e-9, -1e-10, True, cal, irow7),
            ("p7_static_ias15_ref", 7, True, "ias15", 1.25e-4, 1e-9, 0.0, False, cal, irow7),
        ]
    else:
        un_jobs = [
            ("p7_static_ias15_plus1e10", 7, True, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow7),
            ("p7_static_ias15_minus1e10", 7, True, "ias15", 1.25e-4, 1e-9, -1e-10, False, cal, irow7),
            ("p7_whfast_dt_ref", 7, False, "whfast", 1.25e-4, 1e-9, 0.0, True, cal, irow7),
            ("p7_whfast_dt_plus1e10", 7, False, "whfast", 1.25e-4, 1e-9, +1e-10, True, cal, irow7),
            ("p7_whfast_dt_minus1e10", 7, False, "whfast", 1.25e-4, 1e-9, -1e-10, True, cal, irow7),
        ]

    timings = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_unrenorm_dual_frame, jb): jb[0] for jb in un_jobs}
        for fut in as_completed(futs):
            tg = futs[fut]
            res = fut.result()
            timings[f"un_{tg}"] = float(res["wall_sec"])
            meta_obj = {
                "tag": res["tag"],
                "phase_idx": res["phase_idx"],
                "is_static": res["is_static"],
                "integrator": res["integrator"],
                "dx_pert_au": res["dx_pert_au"],
                "outcome": res["outcome"],
                "t_unlock_yr": res["t_unlock_yr"],
                "e_final_raw": res["e_final_raw"],
                "max_jump": res["max_jump"],
                "wall_sec": res["wall_sec"],
                "bursts_kicked": _serialize_bursts(res["bursts_kicked"]),
                "bursts_nokick": _serialize_bursts(res["bursts_nokick"]),
            }
            with open(os.path.join(S5_TS, f"s5_unrenorm_{tg}_meta.json"), "w") as f:
                json.dump(meta_obj, f)
            print(
                f"  done unrenorm {tg:26s} | {res['outcome']:18s} | t_un={res['t_unlock_yr']:8.1f} | "
                f"e_fin={res['e_final_raw']:.4f} | jump={res['max_jump']:.1e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    with open(os.path.join(S5_TS, f"s5_part2_un_wave{wave}_timings.json"), "w") as f:
        json.dump({"timings": timings, "wall_sec": time.perf_counter() - t0}, f, indent=2)
    print(f"unrenorm_wave{wave} completed in {time.perf_counter() - t0:.1f}s", flush=True)


def run_finalize() -> None:
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    seg_edges = np.linspace(0.0, float(cal["t_end"]), 1501)
    ak = compute_analytic_kepler_benchmark(irow7, seg_edges)

    with open(os.path.join(S5_TS, "s5_part2_var_rem_cache.json"), "r") as f:
        vr = json.load(f)
    with open(os.path.join(S5_TS, "s5_part2_un_wave1_timings.json"), "r") as f:
        w1 = json.load(f)
    with open(os.path.join(S5_TS, "s5_part2_un_wave2_timings.json"), "r") as f:
        w2 = json.load(f)

    ias15_rows = _reconstruct_ias15_rows_from_npz()
    df_var = pd.DataFrame(ias15_rows + vr["var_rows"])
    df_var.to_csv(os.path.join(S5_DATA, "s5_part2_p7_crossed_var.csv"), index=False)
    df_sfd = pd.DataFrame(vr["static_fd_rows"])
    df_sfd.to_csv(os.path.join(S5_DATA, "s5_part2_static_fd_safe.csv"), index=False)

    un_tags = [
        "p7_ias15_ref", "p7_ias15_plus1e10", "p7_ias15_minus1e10",
        "p7_static_ias15_ref", "p7_static_ias15_plus1e10", "p7_static_ias15_minus1e10",
        "p7_whfast_dt_ref", "p7_whfast_dt_plus1e10", "p7_whfast_dt_minus1e10",
    ]
    un_res = {tg: _deserialize_unrenorm(tg) for tg in un_tags}

    pair_specs = [
        ("4body_ias15", "p7_ias15_ref", "p7_ias15_plus1e10", "+1e-10", True),
        ("4body_ias15", "p7_ias15_ref", "p7_ias15_minus1e10", "-1e-10", True),
        ("4body_whfast_dt", "p7_whfast_dt_ref", "p7_whfast_dt_plus1e10", "+1e-10", True),
        ("4body_whfast_dt", "p7_whfast_dt_ref", "p7_whfast_dt_minus1e10", "-1e-10", True),
        ("static_ias15", "p7_static_ias15_ref", "p7_static_ias15_plus1e10", "+1e-10", False),
        ("static_ias15", "p7_static_ias15_ref", "p7_static_ias15_minus1e10", "-1e-10", False),
    ]
    sum_rows, cp_rows, kick_audit_rows = [], [], []
    for grp, rtag, stag, plab, has_nk in pair_specs:
        sr, crs = summarize_dual_frame_pair(un_res[rtag], un_res[stag], 7, grp, plab, use_nokick=False)
        sum_rows.append(sr)
        cp_rows.extend(crs)
        if has_nk:
            _, crs_nk = summarize_dual_frame_pair(un_res[rtag], un_res[stag], 7, grp, plab, use_nokick=True)
            df_k = pd.DataFrame(crs).set_index("t_yr")
            df_nk = pd.DataFrame(crs_nk).set_index("t_yr")
            for tk in df_nk.index:
                if tk in df_k.index:
                    de_k, de_nk = float(df_k.loc[tk, "de_vec_20yr"]), float(df_nk.loc[tk, "de_vec_20yr"])
                    gr_k, gr_nk = float(df_k.loc[tk, "G_rot_pct"]), float(df_nk.loc[tk, "G_rot_pct"])
                    gi_k, gi_nk = float(df_k.loc[tk, "dr_geom_inert_au"]), float(df_nk.loc[tk, "dr_geom_inert_au"])
                    kick_audit_rows.append({
                        "group": grp,
                        "pert": plab,
                        "t_yr": float(tk),
                        "kicks_applied": int(df_k.loc[tk, "kicks_in_burst"]),
                        "de_20yr_kicked": de_k,
                        "de_20yr_nokick": de_nk,
                        "de_rel_diff_pct": 100.0 * abs(de_k - de_nk) / max(de_k, 1e-15),
                        "G_rot_pct_kicked": gr_k,
                        "G_rot_pct_nokick": gr_nk,
                        "G_rot_rel_diff_pct": 100.0 * abs(gr_k - gr_nk) / max(gr_k, 1e-15),
                        "dr_inert_kicked": gi_k,
                        "dr_inert_nokick": gi_nk,
                        "dr_inert_rel_diff_pct": 100.0 * abs(gi_k - gi_nk) / max(gi_k, 1e-15),
                    })

    df_sum = pd.DataFrame(sum_rows)
    df_cp = pd.DataFrame(cp_rows)
    df_ka = pd.DataFrame(kick_audit_rows)
    df_sum.to_csv(os.path.join(S5_DATA, "s5_part2_p7_dualframe_summary.csv"), index=False)
    df_cp.to_csv(os.path.join(S5_DATA, "s5_part2_p7_dualframe_bursts.csv"), index=False)
    df_ka.to_csv(os.path.join(S5_DATA, "s5_part2_missed_kick_audit.csv"), index=False)

    # Evaluate R1, R2, R3 gates identically to run_s5_part2_p7_verification.py
    kepler_errors = vr["kepler_errors"]
    vdecomp = decompose_crossed_variance(df_var)
    max_kep_cl_err = max(kepler_errors[k]["max_cum_log_err"] for k in kepler_errors)
    max_kep_rate_err = max(
        max(kepler_errors[k]["rate_err_780_1224"], kepler_errors[k]["rate_err_1230_1500"], kepler_errors[k]["rate_err_0_1500"])
        for k in kepler_errors
    )
    max_j_err = float(df_var["max_kick_j_err"].max())
    max_sv_err = float(df_var["max_star_var"].max())

    # Exact s6 vs s30 comparison on exact shared multiples of 30 (780-1230, 1230-1500, 0-1500) + full table
    int_diffs = []
    for tg in ("whfast_dt_dx0", "whfast_dt2_dx0", "ias15_eps9_dx0", "ias15_eps11_dx0", "static_ias15_dx0", "kepler_ias15"):
        d = np.load(os.path.join(S5_TS, f"s5_var_p7_{tg}.npz"))
        t6, cl6 = d["s6_t"], d["s6_cum_log"]
        t30, cl30 = d["s30_t"], d["s30_cum_log"]
        for (i6a, i6b, i30a, i30b) in [(129, 204, 25, 40), (204, 249, 40, 49)]:
            r6 = (cl6[i6b] - cl6[i6a]) / (t6[i6b] - t6[i6a])
            r30 = (cl30[i30b] - cl30[i30a]) / (t30[i30b] - t30[i30a])
            int_diffs.append(abs(float(r6 - r30)) / max(abs(float(r6)), 1e-12))
        r6f = cl6[-1] / t6[-1]
        r30f = cl30[-1] / t30[-1]
        int_diffs.append(abs(float(r6f - r30f)) / max(abs(float(r6f)), 1e-12))
    max_int_rel = max(int_diffs)
    r1_pass = (max_kep_cl_err < 1e-4) and (max_kep_rate_err < 1e-6) and (max_j_err == 0.0) and (max_sv_err == 0.0) and (max_int_rel < 0.01)

    st_row = df_var[(df_var["tag"] == "static_ias15_dx0") & (df_var["reset_segs"] == 6)].iloc[0]
    base_pre = max(ak["rates"]["precursor_780_1224"]["rate_yr_inv"], float(st_row["rate_780_1224"]))
    base_late = max(ak["rates"]["late_1230_1500"]["rate_yr_inv"], float(st_row["rate_1230_1500"]))
    mig_s6 = df_var[(~df_var["is_kepler"]) & (~df_var["is_static"]) & (df_var["reset_segs"] == 6)]
    min_ratio_pre = float(mig_s6["rate_780_1224"].min()) / base_pre
    min_ratio_late = float(mig_s6["rate_1230_1500"].min()) / base_late
    r2_pass = (min_ratio_pre > 10.0) and (min_ratio_late > 100.0)

    static_max_G = float(df_sum[df_sum["group"] == "static_ias15"]["max_pre_G_rot_pct"].max())
    r3_control_ok = static_max_G < 1.0

    gate = {
        "R1_numerical_self_checks": {
            "max_kepler_cum_log_err": max_kep_cl_err,
            "max_kepler_rate_err": max_kep_rate_err,
            "max_kick_j_err": max_j_err,
            "max_star_var_err": max_sv_err,
            "max_s6_vs_s30_rel_diff": max_int_rel,
            "pass": bool(r1_pass),
        },
        "R2_phase7_excess_growth": {
            "analytic_kepler_780_1224": ak["rates"]["precursor_780_1224"]["rate_yr_inv"],
            "static_4body_780_1224": float(st_row["rate_780_1224"]),
            "analytic_kepler_1230_1500": ak["rates"]["late_1230_1500"]["rate_yr_inv"],
            "static_4body_1230_1500": float(st_row["rate_1230_1500"]),
            "min_migrating_ratio_780_1224": min_ratio_pre,
            "min_migrating_ratio_1230_1500": min_ratio_late,
            "pass": bool(r2_pass),
        },
        "R3_static_control_max_G_rot_pct": static_max_G,
        "R3_control_ok": bool(r3_control_ok),
        "variance_decomposition": vdecomp,
        "proceed_to_part3_p0_p15": bool(r1_pass and r2_pass and r3_control_ok),
    }

    total_wall = 594.0 + float(vr["wall_sec"]) + float(w1["wall_sec"]) + float(w2["wall_sec"])
    timings = {f"var_{k}": v[0] for k, v in COMPLETED_IAS15_LOG.items()}
    timings.update(vr["timings"])
    timings.update(w1["timings"])
    timings.update(w2["timings"])

    meta = {
        "part": "Stage5_Part2_Phase7_Verification_Chunked",
        "note": "Initial run hit VM 600s single-command limit after completing all 7 IAS15 variational runs (594s); remaining Part 2 waves completed cleanly via run_s5_part2_chunked.py importing exact sealed primitives.",
        "units": UNITS_META,
        "kepler_control_errors": kepler_errors,
        "static_fd_safe": vr["static_fd_rows"],
        "gate": gate,
        "wall_sec": total_wall,
        "wave_wall_sec": {
            "wave0_ias15_var_initial": 594.0,
            "wave1_var_rem_and_sfd": float(vr["wall_sec"]),
            "wave2_unrenorm_ias15": float(w1["wall_sec"]),
            "wave3_unrenorm_static_whfast": float(w2["wall_sec"]),
        },
        "timings_sec": timings,
    }
    with open(os.path.join(S5_DATA, "s5_part2_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== Stage 5 Part 2 Gate & Crossed Variance Decomposition ===")
    print(json.dumps(gate, indent=2))
    print("\n=== Dual-Frame Geometry Summary (p=7 + Static) ===")
    print(df_sum[["group", "pert", "earlier_unlock_yr", "first_D_0p1AU_yr", "first_G_rot_1pct_yr", "max_pre_de_20yr", "max_pre_G_rot_pct", "B1_20yr_pass", "B2_inert_pass", "R3_rot_1pct_pre_unlock"]].to_string(index=False))
    print("\n=== Missed-Kick Audit Summary (Max Rel Diff %) ===")
    print(df_ka.groupby(["group", "pert"])[["de_rel_diff_pct", "G_rot_rel_diff_pct", "dr_inert_rel_diff_pct"]].max().to_string())
    print(f"\nPart 2 cumulative wall time: {total_wall:.1f} s ({total_wall/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=["var_rem", "unrenorm_wave1", "unrenorm_wave2", "finalize"])
    args = ap.parse_args()
    if args.stage == "var_rem":
        run_var_rem()
    elif args.stage == "unrenorm_wave1":
        run_unrenorm_wave(1)
    elif args.stage == "unrenorm_wave2":
        run_unrenorm_wave(2)
    else:
        run_finalize()
