"""
Round 05 Stage 9 (Part 1, Neon Independent) — Final Four Segments Replication.

Implements frozen `preregistration_p1_last4.{zh,en}.md` using strictly Neon's own
pinned Stage 7/8 archived states (commit `a254c6f`) and Neon's own `canonical_s8.c` (L = 20).

Produces:
  - data/p1_seam_check.json
  - data/p1_old_vs_new_baseline.csv
  - data/p1_last4_branches.csv
  - data/p1_switch_velocity_audit.csv
  - data/p1_summary.json
  - data/p1_states/*.npz (raw segment-boundary states + compact downsampled inner-angle traces)
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S9_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S9_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1_states")
REPO_ROOT = os.path.abspath(os.path.join(S9_DIR, "..", "..", ".."))

S7_PRE_DIR = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states")
S8_POST_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "data", "p2_states")
S8_SRC_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "src")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

if S8_SRC_DIR not in sys.path:
    sys.path.insert(0, S8_SRC_DIR)

from run_s8_p1a_amplitude import bind_s8, compile_s8  # noqa: E402
from run_s8_p2_strength_competition import extract_full_elements  # noqa: E402

SEG_1230 = 1230
N_TOTAL_SEGS = 1500
WINDOWS = {
    1: {"old": (1346, 1350), "new": (1350, 1354), "loss_edge": 1354},
    6: {"old": (1318, 1322), "new": (1321, 1325), "loss_edge": 1325},
    9: {"old": (1376, 1380), "new": (1381, 1385), "loss_edge": 1385},
}
ARMS = [
    ("base",   0.0,  0.0,  0.0),
    ("no11",   0.0, -1.0,  0.0),
    ("half11", 0.0, -0.5,  0.0),
    ("no10",  -1.0,  0.0,  0.0),
    ("no12",   0.0,  0.0, -1.0),
]
CONFIGS = [
    ("tol12_s16k",   1e-12, 1e-14, 0,     16000),
    ("tol13_s16k",   1e-13, 1e-15, 0,     16000),
    ("tol13_s32k",   1e-13, 1e-15, 0,     32000),
    ("rk8_64k_s16k", 1e-13, 1e-15, 64000, 16000),
]


def load_full_baseline_archive(phase: int) -> Tuple[np.ndarray, np.ndarray, Dict[str, float]]:
    pre = np.load(os.path.join(S7_PRE_DIR, f"pre1230_own_p{phase:02d}.npz"))
    post = np.load(os.path.join(S8_POST_DIR, f"p2_p{phase:02d}_L20_w11_1000_tol13.npz"))
    pre_s = pre["states"].astype(np.float64)
    pre_t = pre["time"].astype(np.float64)
    post_s = post["states"].astype(np.float64)
    post_t = post["time"].astype(np.float64)

    seam_state_diff = float(np.max(np.abs(pre_s[SEG_1230] - post_s[0])))
    seam_time_diff = float(abs(pre_t[SEG_1230] - post_t[0]))
    if seam_state_diff >= 1e-14 or seam_time_diff >= 1e-14:
        raise RuntimeError(f"Seam mismatch on p{phase:02d}: state={seam_state_diff}, time={seam_time_diff}")

    full_s = np.concatenate([pre_s[:SEG_1230], post_s], axis=0)  # shape (1501, 4, 4)
    full_t = np.concatenate([pre_t[:SEG_1230], post_t], axis=0)  # shape (1501,)
    return full_s, full_t, {
        "seam_state_diff": seam_state_diff,
        "seam_time_diff": seam_time_diff,
        "n_edges": int(full_s.shape[0]),
    }


def centered_moving_average_range_deg(psi_unw_rad: np.ndarray, dt_yr: float, win_yr: float = 0.5) -> float:
    """Half-year centered moving average of unwrapped inner angle (valid interior), p2p range in deg."""
    w = max(1, int(round(win_yr / dt_yr)))
    if w >= len(psi_unw_rad):
        return math.degrees(float(np.ptp(psi_unw_rad)))
    cs = np.cumsum(np.insert(psi_unw_rad, 0, 0.0))
    sm = (cs[w:] - cs[:-w]) / float(w)
    return math.degrees(float(np.ptp(sm)))


def score_outer_angle(hist_s: np.ndarray, hist_t: np.ndarray, branch_seg_s: np.ndarray, branch_seg_t: np.ndarray, start_edge: int) -> Dict[str, object]:
    """Unwrap outer angle 2(varpi_p - lam_out) over full 0..end_edge segment-edge history."""
    full_s = np.concatenate([hist_s[:start_edge], branch_seg_s], axis=0)
    full_t = np.concatenate([hist_t[:start_edge], branch_seg_t], axis=0)
    el = extract_full_elements(full_s)
    th_unw = np.unwrap(el["theta_wrap"])
    ref_med = float(np.median(th_unw[(full_t >= 6000.0) & (full_t <= 12000.0)]))
    dth = np.degrees(th_unw - ref_med)

    m6k = full_t >= 6000.0
    hits = np.where(m6k & (np.abs(dth) > 180.0))[0]
    crossed = len(hits) > 0
    if crossed:
        k0 = int(hits[0])
        cross_dir = 1 if dth[k0] > 0.0 else -1
        above = np.abs(dth[k0:]) > 180.0
        n_returns = int(np.sum((~above[1:]) & above[:-1])) if len(above) > 1 else 0
    else:
        k0 = -1
        cross_dir = 0
        n_returns = 0

    return {
        "outer_crossed": crossed,
        "first_cross_edge": k0,
        "first_cross_t_yr": float(full_t[k0]) if crossed else float("nan"),
        "cross_dir": cross_dir,
        "n_returns": n_returns,
        "outer_start_deg": float(dth[start_edge]),
        "outer_end_deg": float(dth[-1]),
        "outer_window_deg": [float(x) for x in dth[start_edge:]],
    }


def _worker_run_window(job: Dict[str, object]) -> Dict[str, object]:
    t0_w = time.perf_counter()
    phase = int(job["phase"])
    win_kind = str(job["win_kind"])
    arm = str(job["arm"])
    cfg_name = str(job["cfg_name"])
    seg_start = int(job["seg_start"])
    seg_end = int(job["seg_end"])
    n_segs = seg_end - seg_start
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    fixed_steps = int(job["fixed_steps"])
    sub = int(job["sub"])
    dw10 = float(job["dw10"])
    dw11 = float(job["dw11"])
    dw12 = float(job["dw12"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])

    full_s, full_t, _ = load_full_baseline_archive(phase)
    y0 = full_s[seg_start].reshape(16).copy()
    t0 = float(full_t[seg_start])

    n_pts = n_segs * sub + 1
    out_s = np.empty((n_pts, 16), dtype=np.float64)
    out_t = np.empty(n_pts, dtype=np.float64)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)

    lib = bind_s8()
    lib.run_segments_s8(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, n_segs, seg_dt, tau_ab, rtol, atol, 20,
        dw10, dw11, dw12, 0.0, 11, 0.0,
        fixed_steps, sub,
        out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )

    st44 = out_s.reshape(n_pts, 4, 4)
    seg_edges_idx = np.arange(0, n_pts, sub)
    seg_states = st44[seg_edges_idx]
    seg_times = out_t[seg_edges_idx]

    # Compare endpoint state against archived baseline (meaningful for base arm)
    arch_end_diff = float(np.max(np.abs(seg_states[-1] - full_s[seg_end])))

    # Outer angle scoring along full 0..seg_end history
    outer = score_outer_angle(full_s, full_t, seg_states, seg_times, seg_start)

    # Dense inner angle metrics for k = 10, 11, 12
    el = extract_full_elements(st44)
    dt_samp = seg_dt / float(sub)
    inner_metrics = {}
    psi11_unw_save = None
    for k in (10, 11, 12):
        psi_u = np.unwrap(el["psi"][k])
        turns = float((psi_u[-1] - psi_u[0]) / (2.0 * math.pi))
        raw_rng = math.degrees(float(np.ptp(psi_u)))
        sm_rng = centered_moving_average_range_deg(psi_u, dt_samp, 0.5)
        max_step = float(np.max(np.abs(np.diff(psi_u))))
        inner_metrics[k] = {
            "turns": turns,
            "raw_range_deg": raw_rng,
            "sm05_range_deg": sm_rng,
            "max_step_rad": max_step,
        }
        if k == 11:
            psi11_unw_save = (psi_u - psi_u[0]) / (2.0 * math.pi)

    # Save raw segment-boundary states + compact downsampled (~1,600 pts) psi11 trace for plotting & audit
    if bool(job.get("save_npz", False)):
        stride = max(1, n_pts // 1600)
        tag = f"p1_p{phase:02d}_{win_kind}_{arm}_{cfg_name}"
        np.savez_compressed(
            os.path.join(STATES_DIR, f"{tag}.npz"),
            seg_states=seg_states,
            seg_times=seg_times,
            trace_t=out_t[::stride],
            trace_psi11_turns=psi11_unw_save[::stride],
            trace_e=el["e_p"][::stride],
            trace_a=el["a_p"][::stride],
            phase=phase, win_kind=win_kind, arm=arm, cfg_name=cfg_name,
            seg_start=seg_start, seg_end=seg_end,
            guard_hits=int(gh.value), n_accept=int(na.value), n_reject=int(nr.value),
        )

    return {
        "phase": phase,
        "win_kind": win_kind,
        "seg_start": seg_start,
        "seg_end": seg_end,
        "arm": arm,
        "cfg_name": cfg_name,
        "rtol": rtol,
        "fixed_steps": fixed_steps,
        "sub_per_seg": sub,
        "dt_samp_yr": dt_samp,
        "guard_hits": int(gh.value),
        "n_accept": int(na.value),
        "n_reject": int(nr.value),
        "arch_end_state_diff": arch_end_diff,
        "outer_crossed": outer["outer_crossed"],
        "first_cross_edge": outer["first_cross_edge"],
        "first_cross_t_yr": outer["first_cross_t_yr"],
        "cross_dir": outer["cross_dir"],
        "n_returns": outer["n_returns"],
        "outer_start_deg": outer["outer_start_deg"],
        "outer_end_deg": outer["outer_end_deg"],
        "turns_10": inner_metrics[10]["turns"],
        "raw_range_deg_10": inner_metrics[10]["raw_range_deg"],
        "sm05_range_deg_10": inner_metrics[10]["sm05_range_deg"],
        "max_step_rad_10": inner_metrics[10]["max_step_rad"],
        "turns_11": inner_metrics[11]["turns"],
        "raw_range_deg_11": inner_metrics[11]["raw_range_deg"],
        "sm05_range_deg_11": inner_metrics[11]["sm05_range_deg"],
        "max_step_rad_11": inner_metrics[11]["max_step_rad"],
        "turns_12": inner_metrics[12]["turns"],
        "raw_range_deg_12": inner_metrics[12]["raw_range_deg"],
        "sm05_range_deg_12": inner_metrics[12]["sm05_range_deg"],
        "max_step_rad_12": inner_metrics[12]["max_step_rad"],
        "wall_sec": time.perf_counter() - t0_w,
    }


def audit_switch_velocity_jumps() -> pd.DataFrame:
    """Compute exact physical velocity shift dv = dH_mod/dp at window start under fixed canonical (q, p)."""
    lib = bind_s8()
    rows = []
    for p in (1, 6, 9):
        full_s, full_t, _ = load_full_baseline_archive(p)
        s0 = WINDOWS[p]["new"][0]
        st = full_s[s0]
        t0 = float(full_t[s0])
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        v_norm = math.hypot(px, py)

        el0 = extract_full_elements(st.reshape(1, 4, 4))
        for arm, dw10, dw11, dw12 in ARMS:
            hmod = ctypes.c_double(0.0)
            grad = (ctypes.c_double * 4)()
            lib.eval_point_s8(
                qx, qy, px, py, a_b, lam_b, t0, 20,
                dw10, dw11, dw12, 0.0, 11, 0.0,
                ctypes.byref(hmod), grad,
            )
            dvx, dvy = float(grad[2]), float(grad[3])
            dv_norm = math.hypot(dvx, dvy)
            # Osculating elements if velocity were shifted by dv (canonical p vs physical v = p + dv)
            st_phys = st.copy()
            st_phys[3, 2] += dvx
            st_phys[3, 3] += dvy
            el1 = extract_full_elements(st_phys.reshape(1, 4, 4))
            dtheta = math.degrees(math.atan2(
                math.sin(float(el1["theta_wrap"][0] - el0["theta_wrap"][0])),
                math.cos(float(el1["theta_wrap"][0] - el0["theta_wrap"][0])),
            ))
            rows.append({
                "phase": p, "seg_start": s0, "arm": arm,
                "H_mod": float(hmod.value),
                "dvx_au_yr": dvx, "dvy_au_yr": dvy,
                "dv_norm_au_yr": dv_norm,
                "dv_over_v": dv_norm / v_norm,
                "da_osculating_au": float(el1["a_p"][0] - el0["a_p"][0]),
                "de_osculating": float(el1["e_p"][0] - el0["e_p"][0]),
                "dtheta_osculating_deg": dtheta,
            })
    return pd.DataFrame(rows)


def main() -> None:
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)
    compile_s8()

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])

    # 1. Seam continuity audit
    seam_info = {}
    for p in (1, 6, 9):
        _, _, si = load_full_baseline_archive(p)
        seam_info[f"p{p:02d}"] = si
    with open(os.path.join(DATA_DIR, "p1_seam_check.json"), "w", encoding="utf-8") as f:
        json.dump(seam_info, f, indent=2)
    print("Seam continuity check:", json.dumps(seam_info))

    # 2. Switch velocity audit under fixed canonical (q, p)
    df_vel = audit_switch_velocity_jumps()
    df_vel.to_csv(os.path.join(DATA_DIR, "p1_switch_velocity_audit.csv"), index=False)

    # 3. Old vs New baseline inner-angle check (6 windows x 2 sampling densities = 12 runs)
    old_new_jobs: List[Dict[str, object]] = []
    for p in (1, 6, 9):
        for wkind in ("old", "new"):
            s0, s1 = WINDOWS[p][wkind]
            for cname, rtol, atol, fsteps, sub in (
                ("tol13_s16k", 1e-13, 1e-15, 0, 16000),
                ("tol13_s32k", 1e-13, 1e-15, 0, 32000),
            ):
                old_new_jobs.append({
                    "phase": p, "win_kind": wkind, "seg_start": s0, "seg_end": s1,
                    "arm": "base", "cfg_name": cname, "rtol": rtol, "atol": atol,
                    "fixed_steps": fsteps, "sub": sub,
                    "dw10": 0.0, "dw11": 0.0, "dw12": 0.0,
                    "seg_dt": seg_dt, "tau_ab": tau_ab,
                    "save_npz": bool(wkind == "old" and cname == "tol13_s16k"),
                })

    print(f"\n=== [Stage 9 Part 1A] Old vs New Baseline Windows ({len(old_new_jobs)} runs) ===", flush=True)
    on_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_worker_run_window, jb) for jb in old_new_jobs]
        for fut in as_completed(futs):
            r = fut.result()
            on_rows.append(r)
            print(
                f"  p{r['phase']:02d} {r['win_kind']:3s} [{r['seg_start']}-{r['seg_end']}] {r['cfg_name']:10s} | "
                f"turns11={r['turns_11']:+7.4f} raw={r['raw_range_deg_11']:6.1f}° sm05={r['sm05_range_deg_11']:6.1f}° "
                f"max_step={r['max_step_rad_11']:.3f} | outer_hit={r['first_cross_edge']} end={r['outer_end_deg']:+7.2f}° ({r['wall_sec']:.1f}s)",
                flush=True,
            )
    df_on = pd.DataFrame(on_rows).sort_values(["phase", "win_kind", "cfg_name"])
    df_on.to_csv(os.path.join(DATA_DIR, "p1_old_vs_new_baseline.csv"), index=False)

    # 4. New-window 5-arm matched-state branches x 4 resolution/integrator configs (60 runs)
    br_jobs: List[Dict[str, object]] = []
    for p in (1, 6, 9):
        s0, s1 = WINDOWS[p]["new"]
        for arm, dw10, dw11, dw12 in ARMS:
            for cname, rtol, atol, fsteps, sub in CONFIGS:
                br_jobs.append({
                    "phase": p, "win_kind": "new", "seg_start": s0, "seg_end": s1,
                    "arm": arm, "cfg_name": cname, "rtol": rtol, "atol": atol,
                    "fixed_steps": fsteps, "sub": sub,
                    "dw10": dw10, "dw11": dw11, "dw12": dw12,
                    "seg_dt": seg_dt, "tau_ab": tau_ab,
                    "save_npz": bool(cname in ("tol13_s16k", "rk8_64k_s16k")),
                })

    print(f"\n=== [Stage 9 Part 1B] New-Window 5-Arm Matched Branches ({len(br_jobs)} runs) ===", flush=True)
    br_rows = []
    t0_b = time.perf_counter()
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_worker_run_window, jb) for jb in br_jobs]
        done = 0
        for fut in as_completed(futs):
            r = fut.result()
            br_rows.append(r)
            done += 1
            if r["cfg_name"] in ("tol13_s16k", "rk8_64k_s16k"):
                print(
                    f"  [{done:2d}/{len(br_jobs)}] p{r['phase']:02d} {r['arm']:6s} {r['cfg_name']:12s} | "
                    f"turns11={r['turns_11']:+7.3f} raw={r['raw_range_deg_11']:7.1f}° sm05={r['sm05_range_deg_11']:7.1f}° | "
                    f"crossed={str(r['outer_crossed']):5s} hit={r['first_cross_edge']:4d} end={r['outer_end_deg']:+7.2f}° gh={r['guard_hits']} ({r['wall_sec']:.1f}s)",
                    flush=True,
                )
    print(f"=== Finished {len(br_jobs)} branch runs in {time.perf_counter() - t0_b:.1f}s ===", flush=True)

    df_br = pd.DataFrame(br_rows).sort_values(["phase", "arm", "cfg_name"])
    df_br.to_csv(os.path.join(DATA_DIR, "p1_last4_branches.csv"), index=False)

    # 5. Summary & Frozen Gate Evaluation
    base_ok = True
    all_agree = True
    cell_summary = {}
    for p in (1, 6, 9):
        exp_edge = WINDOWS[p]["loss_edge"]
        for arm, _, _, _ in ARMS:
            sub_df = df_br[(df_br["phase"] == p) & (df_br["arm"] == arm)]
            crossed_set = set(bool(x) for x in sub_df["outer_crossed"])
            agree = len(crossed_set) == 1
            if not agree:
                all_agree = False
            if arm == "base":
                if not all(int(x) == exp_edge for x in sub_df["first_cross_edge"]):
                    base_ok = False
            r13 = sub_df[sub_df["cfg_name"] == "tol13_s16k"].iloc[0]
            cell_summary[f"p{p:02d}_{arm}"] = {
                "all_4_configs_agree_crossed": agree,
                "outer_crossed": bool(r13["outer_crossed"]),
                "first_cross_edge_tol13": int(r13["first_cross_edge"]),
                "outer_end_deg_tol13": float(r13["outer_end_deg"]),
                "outer_end_deg_spread_4cfg": float(sub_df["outer_end_deg"].max() - sub_df["outer_end_deg"].min()),
                "turns_11_tol13": float(r13["turns_11"]),
                "turns_11_spread_4cfg": float(sub_df["turns_11"].max() - sub_df["turns_11"].min()),
                "raw_range_deg_11_tol13": float(r13["raw_range_deg_11"]),
                "sm05_range_deg_11_tol13": float(r13["sm05_range_deg_11"]),
                "guard_hits_sum": int(sub_df["guard_hits"].sum()),
            }

    max_step_16k = float(df_br[df_br["sub_per_seg"] == 16000]["max_step_rad_11"].max())
    max_step_32k = float(df_br[df_br["sub_per_seg"] == 32000]["max_step_rad_11"].max())
    summary = {
        "baseline_exact_edge_gate_pass": base_ok,
        "all_15_cells_4cfg_agree_crossing": all_agree,
        "max_step_rad_11_s16k": max_step_16k,
        "max_step_rad_11_s32k": max_step_32k,
        "aliasing_gate_pass": bool(max_step_16k < 0.25 and max_step_32k < 0.13),
        "total_guard_hits": int(df_br["guard_hits"].sum()),
        "cells": cell_summary,
    }
    with open(os.path.join(DATA_DIR, "p1_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== STAGE 9 PART 1 GATE SUMMARY ===")
    print(json.dumps({k: v for k, v in summary.items() if k != "cells"}, indent=2))
    print("\n--- Switch Velocity Audit (canonical fixed p -> dv = dH_mod/dp) ---")
    print(df_vel[["phase", "arm", "dv_norm_au_yr", "dv_over_v", "de_osculating", "dtheta_osculating_deg"]].to_string(index=False))


if __name__ == "__main__":
    main()
