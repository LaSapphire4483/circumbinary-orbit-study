"""
Round 05 Stage 6 (Part 1, Neon Independent) — Native REBOUND/IAS15 Replication & Persistence Audit
of Group 4 (Phase 7, Outer 4.0 AU, IAS15 -1e-10 AU) + All Four Migrating Pairs & Dense Static Control.

All trajectory propagation and observable measurements use Neon's native REBOUND 5.2.5 (IAS15 / WHFast)
implementation. Published Stage 5 cross-review CSVs (`dense.csv`, `dop853.csv`) are read ONLY for
post-measurement numerical/classification scoring.

Modes:
  --wave wave1    : Archive audit, Mode A restarted dense sweeps for all 4 migrating pairs (seg 1129..cut),
                    and Mode C tighter-tolerance (eps=1e-11) & denser-sampling (dt=0.001 yr) checks on
                    all 8 critical Group 4 windows (1344, 1355-1361). (~1.5 min on 4 cores)
  --wave wave2    : Mode B continuous main-integration native IAS15 from t=0 (preserving full adaptive-step
                    history) for p7_ias15_ref, p7_ias15_minus1e10 (8 critical live burst copies) and
                    static_ias15_ref, static_ias15_minus1e10 (dense static control seg 1129..1361). (~4 min)
  --wave finalize : Assemble all CSVs, score against frozen 0.01 pp tolerance and G >= 1% classification,
                    compute persistence tables across buffers {0, 15.5, 50, 100} yr, and verify common
                    Stage 5 checkpoints.
  --wave all      : Run wave1 -> wave2 -> finalize sequentially.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import rebound
from scipy.interpolate import CubicSpline

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S6_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S6_DATA = os.path.join(S6_DIR, "data")
S6_CACHE = os.path.join(S6_DATA, "cache")
S6_FIG = os.path.join(S6_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S6_DIR, "..", "..", ".."))
S4_SRC = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "src")
S4_TS = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "data", "timeseries")
S5_TS = os.path.join(REPO_ROOT, "round-05", "stage-5", "neon", "data", "timeseries")
S5_DATA = os.path.join(REPO_ROOT, "round-05", "stage-5", "neon", "data")
CR_DIR = os.path.join(REPO_ROOT, "round-05", "stage-5", "cross-review")

os.makedirs(S6_CACHE, exist_ok=True)
os.makedirs(S6_FIG, exist_ok=True)

if S4_SRC not in sys.path:
    sys.path.insert(0, S4_SRC)

from common_s4 import (  # noqa: E402
    G_ASTRO,
    L0_SCALE_AU,
    UNITS_META,
    _apply_binary_homothety,
    _rebind_whfast,
    angle_diff_rad,
    build_v1_4body_sim,
    compute_unlock_marker,
    extract_full_snapshot,
    load_v1_setup,
)

CRITICAL_SEGS = (1344, 1355, 1356, 1357, 1358, 1359, 1360, 1361)
BUFFERS_YR = (0.0, 15.5, 50.0, 100.0)
FROZEN_TOL_PP = 0.01  # Frozen absolute numerical tolerance in percentage points


def build_restarted_sim_from_s4(
    d4: Dict[str, np.ndarray],
    seg_idx: int,
    integrator: str,
    whfast_dt: float = 1.25e-4,
    ias15_eps: float = 1e-9,
) -> rebound.Simulation:
    """
    Reconstruct full 4-body Cartesian state at archived segment boundary `seg_idx` from Stage 4 archive.
    Note: Initializes a FRESH integrator instance (adaptive-step history NOT retained for IAS15).
    """
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.t = float(d4["t_yr"][seg_idx])
    sim.add(
        m=0.5,
        x=float(d4["s1_x"][seg_idx]),
        y=float(d4["s1_y"][seg_idx]),
        z=0.0,
        vx=float(d4["s1_vx"][seg_idx]),
        vy=float(d4["s1_vy"][seg_idx]),
        vz=0.0,
    )
    sim.add(
        m=0.5,
        x=float(d4["s2_x"][seg_idx]),
        y=float(d4["s2_y"][seg_idx]),
        z=0.0,
        vx=float(d4["s2_vx"][seg_idx]),
        vy=float(d4["s2_vy"][seg_idx]),
        vz=0.0,
    )
    sim.add(
        m=0.0,
        x=float(d4["px_inert"][seg_idx]),
        y=float(d4["py_inert"][seg_idx]),
        z=0.0,
        vx=float(d4["pvx_inert"][seg_idx]),
        vy=float(d4["pvy_inert"][seg_idx]),
        vz=0.0,
    )
    sim.add(
        m=0.03,
        x=float(d4["out_x"][seg_idx]),
        y=float(d4["out_y"][seg_idx]),
        z=0.0,
        vx=float(d4["out_vx"][seg_idx]),
        vy=float(d4["out_vy"][seg_idx]),
        vz=0.0,
    )
    if integrator == "ias15":
        sim.integrator = "ias15"
        sim.integrator.epsilon = ias15_eps
        sim.dt = min(whfast_dt, 2.5e-4)
    elif integrator == "whfast":
        _rebind_whfast(sim, whfast_dt)
    else:
        raise ValueError(f"Unsupported integrator: {integrator}")
    return sim


def integrate_20yr_window(
    sim_start: rebound.Simulation,
    seg_idx: int,
    seg_edges: np.ndarray,
    tau_ab: float,
    integrator: str,
    whfast_dt: float = 1.25e-4,
    is_static: bool = False,
    kick_scales_half: Optional[np.ndarray] = None,
    kick_scales_rem: Optional[np.ndarray] = None,
    archived_next_state: Optional[Tuple[float, float, float, float, float, float, float, float]] = None,
    window_yr: float = 20.0,
    dt_burst: float = 0.004,
    n_az_bins: int = 180,
) -> Dict[str, object]:
    """
    Propagate a cloned or freshly restarted 4-body REBOUND simulation for exactly `window_yr` (20.0 yr),
    applying ALL scheduled split-step binary homothety contractions inside [t0, t0 + window_yr],
    sampling uniformly at `dt_burst` (0.004 yr or 0.001 yr), and extracting complete-revolution
    180-bin CubicSpline profiles in BOTH outer-companion co-rotating and inertial frames.

    If `archived_next_state` is provided, also records the exact 1-segment restart position residual
    at segment boundary `seg_idx + 1` (immediately after closing kick).
    """
    sim_b = sim_start.copy()
    if integrator == "whfast":
        _rebind_whfast(sim_b, whfast_dt)

    t0 = float(sim_b.t)
    n_steps = int(round(window_yr / dt_burst))
    t_grid = t0 + np.arange(n_steps + 1) * dt_burst

    r_arr = np.empty(n_steps + 1)
    ex_arr = np.empty(n_steps + 1)
    ey_arr = np.empty(n_steps + 1)
    X_arr = np.empty(n_steps + 1)
    Y_arr = np.empty(n_steps + 1)
    phi_arr = np.empty(n_steps + 1)
    lo_arr = np.empty(n_steps + 1)

    do_kicks = not is_static
    cur_seg = seg_idx
    seg_started = False
    t_seg_prev = t0
    dt_cur_seg = 0.0
    full_kicks_applied = 0
    half_kicks_applied = 0
    step_guard = (whfast_dt * 1.1) if integrator == "whfast" else 1e-10
    exact_flag = 0 if integrator == "whfast" else 1

    res_planet_au = float("nan")
    res_massive_au = float("nan")

    for k, tk in enumerate(t_grid):
        if k > 0:
            if not do_kicks:
                sim_b.integrate(float(tk), exact_finish_time=exact_flag)
            else:
                while sim_b.t < float(tk) - 1e-11:
                    if not seg_started:
                        if cur_seg >= len(seg_edges) - 1:
                            sim_b.integrate(float(tk), exact_finish_time=exact_flag)
                            break
                        t_seg_prev = float(sim_b.t)
                        t_seg_aim = float(seg_edges[cur_seg + 1])
                        dt_cur_seg = t_seg_aim - t_seg_prev
                        if kick_scales_half is not None and cur_seg < len(kick_scales_half):
                            sc_h = float(kick_scales_half[cur_seg])
                        else:
                            sc_h = math.exp(0.5 * dt_cur_seg / tau_ab)
                        _apply_binary_homothety(sim_b, sc_h)
                        half_kicks_applied += 1
                        if integrator == "whfast":
                            _rebind_whfast(sim_b, whfast_dt)
                        seg_started = True

                    t_seg_aim = float(seg_edges[cur_seg + 1])
                    if float(tk) < t_seg_aim - step_guard:
                        sim_b.integrate(float(tk), exact_finish_time=exact_flag)
                        break
                    else:
                        if sim_b.t < t_seg_aim - 1e-12:
                            sim_b.integrate(t_seg_aim, exact_finish_time=exact_flag)
                        if kick_scales_rem is not None and cur_seg < len(kick_scales_rem):
                            sc_r = float(kick_scales_rem[cur_seg])
                        else:
                            dt_rem = (float(sim_b.t) - t_seg_prev) - 0.5 * dt_cur_seg
                            sc_r = math.exp(dt_rem / tau_ab)
                        _apply_binary_homothety(sim_b, sc_r)
                        half_kicks_applied += 1
                        full_kicks_applied += 1
                        if integrator == "whfast":
                            _rebind_whfast(sim_b, whfast_dt)

                        # Record exact 1-segment restart residual right after closing kick of initial segment
                        if cur_seg == seg_idx and archived_next_state is not None:
                            s1x, s1y, s2x, s2y, px, py, ox, oy = archived_next_state
                            sn_chk = extract_full_snapshot(sim_b, is_kepler=False)
                            res_planet_au = math.hypot(sn_chk["px_rel"] - px, sn_chk["py_rel"] - py)
                            res_massive_au = max(
                                math.hypot(sn_chk["s1_x"] - s1x, sn_chk["s1_y"] - s1y),
                                math.hypot(sn_chk["s2_x"] - s2x, sn_chk["s2_y"] - s2y),
                                math.hypot(sn_chk["out_x"] - ox, sn_chk["out_y"] - oy),
                            )

                        cur_seg += 1
                        seg_started = False
                        if float(tk) <= float(sim_b.t) + 1e-11:
                            break

        sn = extract_full_snapshot(sim_b, is_kepler=False)
        r_arr[k] = math.hypot(sn["px_rel"], sn["py_rel"])
        ex_arr[k] = sn["ex"]
        ey_arr[k] = sn["ey"]
        X_arr[k] = sn["X"]
        Y_arr[k] = sn["Y"]
        phi_arr[k] = sn["phi_p"]
        lo_arr[k] = sn["lam_out"]

    phi_unw = np.unwrap(phi_arr)
    lo_unw = np.unwrap(lo_arr)
    phi_rot_unw = phi_unw - lo_unw
    az_grid = np.linspace(0.0, 2.0 * math.pi, n_az_bins, endpoint=False)

    def build_az_profile(ang: np.ndarray) -> Tuple[np.ndarray, int]:
        if len(ang) < 20 or (not np.all(np.diff(ang) > 0.0)):
            return np.full(n_az_bins, np.nan), 0
        cs_r = CubicSpline(ang, r_arr)
        k0 = int(math.ceil(ang[0] / (2.0 * math.pi)))
        k1 = int(math.floor(ang[-1] / (2.0 * math.pi))) - 1
        if k1 < k0:
            return np.full(n_az_bins, np.nan), 0
        revs = np.arange(k0, k1 + 1)
        phi_eval = (2.0 * math.pi * revs[:, None]) + az_grid[None, :]
        return np.mean(cs_r(phi_eval), axis=0), int(len(revs))

    prof_inert, nrev_inert = build_az_profile(phi_unw)
    prof_rot, nrev_rot = build_az_profile(phi_rot_unw)

    return {
        "seg_idx": seg_idx,
        "t_start": t0,
        "t_end": float(t_grid[-1]),
        "full_kicks_applied": full_kicks_applied,
        "half_kicks_applied": half_kicks_applied,
        "nrev_rot": nrev_rot,
        "nrev_inert": nrev_inert,
        "a_g": float(np.mean(r_arr)),
        "ex_mean": float(np.mean(ex_arr)),
        "ey_mean": float(np.mean(ey_arr)),
        "X_mean": float(np.mean(X_arr)),
        "Y_mean": float(np.mean(Y_arr)),
        "prof_inert": prof_inert,
        "prof_rot": prof_rot,
        "res_planet_au": res_planet_au,
        "res_massive_au": res_massive_au,
    }


def pair_window_metrics(b_ref: Dict[str, object], b_sh: Dict[str, object], t_cut: float) -> Dict[str, object]:
    """Combine ref and shadow 20-yr burst outputs into G (%), inertial metrics, and unlock margin."""
    dr_rot = float(np.sqrt(np.mean((b_sh["prof_rot"] - b_ref["prof_rot"]) ** 2)))
    dr_inert = float(np.sqrt(np.mean((b_sh["prof_inert"] - b_ref["prof_inert"]) ** 2)))
    G_pct = 100.0 * dr_rot / L0_SCALE_AU
    de_20 = math.hypot(b_sh["ex_mean"] - b_ref["ex_mean"], b_sh["ey_mean"] - b_ref["ey_mean"])
    dE_rot = math.hypot(b_sh["X_mean"] - b_ref["X_mean"], b_sh["Y_mean"] - b_ref["Y_mean"])
    dag = abs(b_sh["a_g"] - b_ref["a_g"])
    t_end = float(b_ref["t_end"])
    return {
        "segment": int(b_ref["seg_idx"]),
        "t_start_yr": float(b_ref["t_start"]),
        "t_end_yr": t_end,
        "t_cut_yr": float(t_cut),
        "margin_to_unlock_yr": float(t_cut - t_end),
        "G_pct": G_pct,
        "hit_1pct": bool(G_pct >= 1.0),
        "dr_rot_au": dr_rot,
        "dr_inert_au": dr_inert,
        "de_vec_20yr": de_20,
        "dE_rot_20yr": dE_rot,
        "dag_20yr_au": dag,
        "full_kicks_ref": int(b_ref["full_kicks_applied"]),
        "half_kicks_ref": int(b_ref["half_kicks_applied"]),
        "nrev_rot_ref": int(b_ref["nrev_rot"]),
        "nrev_rot_sh": int(b_sh["nrev_rot"]),
        "restart_res_ref_planet_au": float(b_ref["res_planet_au"]),
        "restart_res_sh_planet_au": float(b_sh["res_planet_au"]),
        "restart_res_max_massive_au": max(float(b_ref["res_massive_au"]), float(b_sh["res_massive_au"])),
    }


def _worker_restarted_pair_chunk(args: Tuple) -> List[Dict[str, object]]:
    pair_name, ref_tag, sh_tag, integ, wdt, eps, dt_burst, seg_list, tau_ab, seg_edges, t_cut = args
    d_ref = np.load(os.path.join(S4_TS, f"{ref_tag}.npz"))
    d_sh = np.load(os.path.join(S4_TS, f"{sh_tag}.npz"))
    out = []
    for s in seg_list:
        sim_r = build_restarted_sim_from_s4(d_ref, s, integ, whfast_dt=wdt, ias15_eps=eps)
        sim_s = build_restarted_sim_from_s4(d_sh, s, integ, whfast_dt=wdt, ias15_eps=eps)
        nxt_r = (
            float(d_ref["s1_x"][s + 1]), float(d_ref["s1_y"][s + 1]),
            float(d_ref["s2_x"][s + 1]), float(d_ref["s2_y"][s + 1]),
            float(d_ref["px_rel"][s + 1]), float(d_ref["py_rel"][s + 1]),
            float(d_ref["out_x"][s + 1]), float(d_ref["out_y"][s + 1]),
        ) if (s + 1) < len(d_ref["t_yr"]) else None
        nxt_s = (
            float(d_sh["s1_x"][s + 1]), float(d_sh["s1_y"][s + 1]),
            float(d_sh["s2_x"][s + 1]), float(d_sh["s2_y"][s + 1]),
            float(d_sh["px_rel"][s + 1]), float(d_sh["py_rel"][s + 1]),
            float(d_sh["out_x"][s + 1]), float(d_sh["out_y"][s + 1]),
        ) if (s + 1) < len(d_sh["t_yr"]) else None

        br = integrate_20yr_window(
            sim_r, s, seg_edges, tau_ab, integ, whfast_dt=wdt, is_static=False,
            kick_scales_half=d_ref["kick_scales_half"], kick_scales_rem=d_ref["kick_scales_rem"],
            archived_next_state=nxt_r, dt_burst=dt_burst,
        )
        bs = integrate_20yr_window(
            sim_s, s, seg_edges, tau_ab, integ, whfast_dt=wdt, is_static=False,
            kick_scales_half=d_sh["kick_scales_half"], kick_scales_rem=d_sh["kick_scales_rem"],
            archived_next_state=nxt_s, dt_burst=dt_burst,
        )
        row = pair_window_metrics(br, bs, t_cut)
        row["pair"] = pair_name
        row["integrator"] = integ
        row["ias15_eps"] = eps
        row["dt_burst_yr"] = dt_burst
        out.append(row)
    return out


def _worker_continuous_ias15(args: Tuple) -> Dict[str, object]:
    """
    Mode B: Continuous native REBOUND/IAS15 main integration from t = 0 (retaining full adaptive-step
    history), cloning live `sim.copy()` at requested segment indices `capture_segs`.
    """
    t0_wall = time.perf_counter()
    tag, is_static, dx, cal, irow, capture_segs = args
    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)
    cap_set = set(capture_segs)

    sim = build_v1_4body_sim(cal=cal, irow=irow, integrator="ias15", whfast_dt=1.25e-4, ias15_eps=1e-9, dx_pert_au=dx)

    t_hist = np.empty(n_segments + 1)
    X_hist = np.empty(n_segments + 1)
    Y_hist = np.empty(n_segments + 1)
    px_hist = np.empty(n_segments + 1)
    py_hist = np.empty(n_segments + 1)

    sn0 = extract_full_snapshot(sim, is_kepler=False)
    t_hist[0], X_hist[0], Y_hist[0], px_hist[0], py_hist[0] = sn0["t_yr"], sn0["X"], sn0["Y"], sn0["px_rel"], sn0["py_rel"]

    bursts: Dict[int, Dict[str, object]] = {}
    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev
        if not is_static:
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
        sim.integrate(t_aim, exact_finish_time=1)
        t_now = float(sim.t)
        if not is_static:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))

        seg_num = s + 1
        sn = extract_full_snapshot(sim, is_kepler=False)
        t_hist[seg_num], X_hist[seg_num], Y_hist[seg_num] = sn["t_yr"], sn["X"], sn["Y"]
        px_hist[seg_num], py_hist[seg_num] = sn["px_rel"], sn["py_rel"]

        if seg_num in cap_set:
            b = integrate_20yr_window(
                sim, seg_num, seg_edges, tau_ab, "ias15", whfast_dt=1.25e-4, is_static=is_static, dt_burst=0.004
            )
            bursts[seg_num] = {
                "seg_idx": b["seg_idx"],
                "t_start": b["t_start"],
                "t_end": b["t_end"],
                "full_kicks_applied": b["full_kicks_applied"],
                "half_kicks_applied": b["half_kicks_applied"],
                "nrev_rot": b["nrev_rot"],
                "nrev_inert": b["nrev_inert"],
                "a_g": b["a_g"],
                "ex_mean": b["ex_mean"],
                "ey_mean": b["ey_mean"],
                "X_mean": b["X_mean"],
                "Y_mean": b["Y_mean"],
                "prof_inert": [float(x) for x in b["prof_inert"]],
                "prof_rot": [float(x) for x in b["prof_rot"]],
                "res_planet_au": 0.0,
                "res_massive_au": 0.0,
            }

    t_un, _, _ = compute_unlock_marker(t_hist, X_hist, Y_hist)
    return {
        "tag": tag,
        "is_static": is_static,
        "dx_pert_au": dx,
        "t_unlock_yr": float(t_un),
        "t_hist": [float(x) for x in t_hist],
        "px_hist": [float(x) for x in px_hist],
        "py_hist": [float(x) for x in py_hist],
        "bursts": bursts,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def evaluate_persistence(df_pair: pd.DataFrame, t_cut: float) -> List[Dict[str, object]]:
    """
    Evaluate persistence metrics across buffers {0, 15.5, 50, 100} yr:
      - any_hit           : >= 1 window with G >= 1.0% ending strictly before t_cut - buffer
      - three_disjoint    : exists s with s, s+2, s+4 all >= 1.0% (31 yr apart, strictly non-overlapping)
      - five_consecutive  : exists s with s, s+1, s+2, s+3, s+4 all >= 1.0% (includes both intervening windows)
    """
    rows = []
    df_s = df_pair.sort_values("segment").reset_index(drop=True)
    for buf in BUFFERS_YR:
        sub = df_s[df_s["t_end_yr"] < (t_cut - buf)].copy()
        hit_map = {int(r["segment"]): bool(r["G_pct"] >= 1.0) for _, r in sub.iterrows()}
        t_map = {int(r["segment"]): float(r["t_start_yr"]) for _, r in sub.iterrows()}
        segs = sorted(hit_map.keys())
        hits = [s for s in segs if hit_map[s]]
        disj_starts = [s for s in segs if hit_map.get(s, False) and hit_map.get(s + 2, False) and hit_map.get(s + 4, False)]
        five_starts = [s for s in segs if all(hit_map.get(s + k, False) for k in range(5))]

        # Longest consecutive run of G >= 1%
        longest = 0
        cur = 0
        for s in segs:
            if hit_map[s]:
                cur += 1
                longest = max(longest, cur)
            else:
                cur = 0

        rows.append({
            "pair": str(df_s["pair"].iloc[0]),
            "buffer_yr": float(buf),
            "n_eligible_windows": int(len(sub)),
            "any_hit_count": int(len(hits)),
            "any_hit_pass": bool(len(hits) >= 1),
            "first_hit_seg": int(hits[0]) if hits else -1,
            "first_hit_t_yr": t_map[hits[0]] if hits else float("nan"),
            "three_disjoint_count": int(len(disj_starts)),
            "three_disjoint_pass": bool(len(disj_starts) >= 1),
            "first_disjoint_seg": int(disj_starts[0]) if disj_starts else -1,
            "first_disjoint_t_yr": t_map[disj_starts[0]] if disj_starts else float("nan"),
            "five_consecutive_count": int(len(five_starts)),
            "five_consecutive_pass": bool(len(five_starts) >= 1),
            "first_five_seg": int(five_starts[0]) if five_starts else -1,
            "first_five_t_yr": t_map[five_starts[0]] if five_starts else float("nan"),
            "longest_consecutive_hits": int(longest),
            "max_G_pct": float(sub["G_pct"].max()) if len(sub) else float("nan"),
            "t_cut_yr": float(t_cut),
        })
    return rows


def run_wave1() -> None:
    t0 = time.perf_counter()
    cal, _ = load_v1_setup()
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, 1501)

    print("=== [Stage 6 Part 1 - Wave 1] Archive Audit + Mode A Restarted Dense Sweeps + Mode C Sensitivity ===", flush=True)
    # 1. Audit Stage 4 vs Stage 5 shared fields + independent unlock recovery
    traj_pairs = [
        ("ias15_minus1e10", "s4_p7_ias15_ref", "s4_p7_ias15_minus1e10", "s5_unrenorm_p7_ias15_ref", "s5_unrenorm_p7_ias15_minus1e10", "ias15", 1.25e-4, 1e-9),
        ("ias15_plus1e10", "s4_p7_ias15_ref", "s4_p7_ias15_plus1e10", "s5_unrenorm_p7_ias15_ref", "s5_unrenorm_p7_ias15_plus1e10", "ias15", 1.25e-4, 1e-9),
        ("whfast_dt_minus1e10", "s4_p7_whfast_dt_ref", "s4_p7_whfast_dt_minus1e10", "s5_unrenorm_p7_whfast_dt_ref", "s5_unrenorm_p7_whfast_dt_minus1e10", "whfast", 1.25e-4, 1e-9),
        ("whfast_dt_plus1e10", "s4_p7_whfast_dt_ref", "s4_p7_whfast_dt_plus1e10", "s5_unrenorm_p7_whfast_dt_ref", "s5_unrenorm_p7_whfast_dt_plus1e10", "whfast", 1.25e-4, 1e-9),
    ]

    archive_audit = {}
    pair_specs = []
    for pname, r4, s4, r5, s5, integ, wdt, eps in traj_pairs:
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
        # COM drift check
        cx = (0.5 * dr4["s1_x"] + 0.5 * dr4["s2_x"] + 0.03 * dr4["out_x"]) / 1.03
        cy = (0.5 * dr4["s1_y"] + 0.5 * dr4["s2_y"] + 0.03 * dr4["out_y"]) / 1.03
        cvx = (0.5 * dr4["s1_vx"] + 0.5 * dr4["s2_vx"] + 0.03 * dr4["out_vx"]) / 1.03
        cvy = (0.5 * dr4["s1_vy"] + 0.5 * dr4["s2_vy"] + 0.03 * dr4["out_vy"]) / 1.03
        seg_start = int(np.argmin(np.abs(dr4["t_yr"] - 17500.0)))
        eligible_segs = [int(i) for i in range(seg_start, 1500) if (float(dr4["t_yr"][i]) + 20.0) < t_cut]
        archive_audit[pname] = {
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
        pair_specs.append((pname, r4, s4, integ, wdt, eps, eligible_segs, t_cut))
        print(
            f"  Audit {pname:20s}: S4-vs-S5 diff={max(max_diff_r, max_diff_s):.1e} | "
            f"t_un(ref/sh)={t_un_r:.2f}/{t_un_s:.2f} -> cut={t_cut:.2f} | segs {eligible_segs[0]}..{eligible_segs[-1]} ({len(eligible_segs)})",
            flush=True,
        )

    # 2. Dispatch Mode A restarted dense sweeps (chunked cleanly across 4 cores) + Mode C sensitivity checks
    jobs = []
    for pname, r4, s4, integ, wdt, eps, segs, t_cut in pair_specs:
        # Split each pair into 4 equal chunks for fast parallel speedup
        chunks = [list(c) for c in np.array_split(segs, 4) if len(c)]
        for ch in chunks:
            jobs.append(("dense", (pname, r4, s4, integ, wdt, eps, 0.004, ch, tau_ab, seg_edges, t_cut)))

    # Mode C: Tighter tolerance & denser sampling on Group 4 critical 8 windows
    t_cut_g4 = archive_audit["ias15_minus1e10"]["t_cut_yr"]
    for label, eps_c, dt_c in [
        ("g4_eps1e11_dt004", 1e-11, 0.004),
        ("g4_eps1e9_dt001", 1e-9, 0.001),
        ("g4_eps1e11_dt001", 1e-11, 0.001),
    ]:
        jobs.append(("sens", (label, "s4_p7_ias15_ref", "s4_p7_ias15_minus1e10", "ias15", 1.25e-4, eps_c, dt_c, list(CRITICAL_SEGS), tau_ab, seg_edges, t_cut_g4)))

    dense_rows: List[Dict[str, object]] = []
    sens_rows: List[Dict[str, object]] = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_restarted_pair_chunk, jb[1]): (jb[0], jb[1][0], len(jb[1][7])) for jb in jobs}
        for fut in as_completed(futs):
            kind, pname, nseg = futs[fut]
            res = fut.result()
            if kind == "dense":
                dense_rows.extend(res)
            else:
                sens_rows.extend(res)
            print(f"  done {kind:5s} {pname:20s} ({nseg:3d} windows)", flush=True)

    df_dense = pd.DataFrame(dense_rows).sort_values(["pair", "segment"]).reset_index(drop=True)
    df_sens = pd.DataFrame(sens_rows).sort_values(["pair", "segment"]).reset_index(drop=True)
    df_dense.to_csv(os.path.join(S6_DATA, "s6_p1_restarted_dense_4pairs.csv"), index=False)
    df_sens.to_csv(os.path.join(S6_DATA, "s6_p1_group4_sensitivity.csv"), index=False)

    with open(os.path.join(S6_CACHE, "wave1_meta.json"), "w") as f:
        json.dump({"archive_audit": archive_audit, "wall_sec": time.perf_counter() - t0}, f, indent=2)

    print(f"Wave 1 completed in {time.perf_counter() - t0:.1f} s", flush=True)


def run_wave2() -> None:
    t0 = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    static_segs = list(range(1129, 1362))

    print("=== [Stage 6 Part 1 - Wave 2] Mode B Continuous IAS15 Main Runs (Group 4 + Dense Static Control) ===", flush=True)
    jobs = [
        ("cont_p7_ias15_ref", False, 0.0, cal, irow7, list(CRITICAL_SEGS)),
        ("cont_p7_ias15_minus1e10", False, -1e-10, cal, irow7, list(CRITICAL_SEGS)),
        ("cont_static_ias15_ref", True, 0.0, cal, irow7, static_segs),
        ("cont_static_ias15_minus1e10", True, -1e-10, cal, irow7, static_segs),
    ]
    results = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_continuous_ias15, jb): jb[0] for jb in jobs}
        for fut in as_completed(futs):
            tg = futs[fut]
            res = fut.result()
            results[tg] = res
            print(f"  done {tg:28s} | t_un={res['t_unlock_yr']:.2f} | bursts={len(res['bursts'])} | {res['wall_sec']:.1f}s", flush=True)

    # Verify continuous main runs against Stage 4 archive bit/machine agreement
    d_r4 = np.load(os.path.join(S4_TS, "s4_p7_ias15_ref.npz"))
    d_m4 = np.load(os.path.join(S4_TS, "s4_p7_ias15_minus1e10.npz"))
    cont_audit = {}
    for tg, d4 in [("cont_p7_ias15_ref", d_r4), ("cont_p7_ias15_minus1e10", d_m4)]:
        px_diff = float(np.max(np.abs(np.array(results[tg]["px_hist"]) - d4["px_rel"])))
        py_diff = float(np.max(np.abs(np.array(results[tg]["py_hist"]) - d4["py_rel"])))
        cont_audit[tg] = {
            "max_pos_diff_vs_s4_au": max(px_diff, py_diff),
            "t_unlock_yr": results[tg]["t_unlock_yr"],
            "wall_sec": results[tg]["wall_sec"],
        }

    # Build Mode B continuous critical-window table for Group 4
    t_cut_cont = min(results["cont_p7_ias15_ref"]["t_unlock_yr"], results["cont_p7_ias15_minus1e10"]["t_unlock_yr"])
    cont_crit_rows = []
    for s in CRITICAL_SEGS:
        br = dict(results["cont_p7_ias15_ref"]["bursts"][s])
        bs = dict(results["cont_p7_ias15_minus1e10"]["bursts"][s])
        br["prof_rot"], br["prof_inert"] = np.array(br["prof_rot"]), np.array(br["prof_inert"])
        bs["prof_rot"], bs["prof_inert"] = np.array(bs["prof_rot"]), np.array(bs["prof_inert"])
        row = pair_window_metrics(br, bs, t_cut_cont)
        row["pair"] = "ias15_minus1e10_continuous"
        cont_crit_rows.append(row)

    # Build dense static 4-body control table over seg 1129..1361 (compared against Group 4 t_cut)
    static_rows = []
    for s in static_segs:
        br = dict(results["cont_static_ias15_ref"]["bursts"][s])
        bs = dict(results["cont_static_ias15_minus1e10"]["bursts"][s])
        br["prof_rot"], br["prof_inert"] = np.array(br["prof_rot"]), np.array(br["prof_inert"])
        bs["prof_rot"], bs["prof_inert"] = np.array(bs["prof_rot"]), np.array(bs["prof_inert"])
        row = pair_window_metrics(br, bs, t_cut_cont)
        row["pair"] = "static_ias15_minus1e10"
        static_rows.append(row)

    pd.DataFrame(cont_crit_rows).to_csv(os.path.join(S6_DATA, "s6_p1_group4_continuous_critical.csv"), index=False)
    pd.DataFrame(static_rows).to_csv(os.path.join(S6_DATA, "s6_p1_static_dense_control.csv"), index=False)

    with open(os.path.join(S6_CACHE, "wave2_meta.json"), "w") as f:
        json.dump(
            {
                "continuous_audit": cont_audit,
                "t_cut_cont_yr": t_cut_cont,
                "static_wall_sec": {
                    "ref": results["cont_static_ias15_ref"]["wall_sec"],
                    "minus1e10": results["cont_static_ias15_minus1e10"]["wall_sec"],
                },
                "wall_sec": time.perf_counter() - t0,
            },
            f,
            indent=2,
        )
    print(f"Wave 2 completed in {time.perf_counter() - t0:.1f} s", flush=True)


def run_finalize() -> None:
    w1 = json.load(open(os.path.join(S6_CACHE, "wave1_meta.json")))
    w2 = json.load(open(os.path.join(S6_CACHE, "wave2_meta.json")))
    df_dense = pd.read_csv(os.path.join(S6_DATA, "s6_p1_restarted_dense_4pairs.csv"))
    df_sens = pd.read_csv(os.path.join(S6_DATA, "s6_p1_group4_sensitivity.csv"))
    df_cont = pd.read_csv(os.path.join(S6_DATA, "s6_p1_group4_continuous_critical.csv"))
    df_stat = pd.read_csv(os.path.join(S6_DATA, "s6_p1_static_dense_control.csv"))

    # External replication targets (comparison ONLY, never used in measurement)
    df_cr_dense = pd.read_csv(os.path.join(CR_DIR, "dense.csv"))
    df_cr_dop = pd.read_csv(os.path.join(CR_DIR, "dop853.csv"))
    df_s5_bursts = pd.read_csv(os.path.join(S5_DATA, "s5_part2_p7_dualframe_bursts.csv"))

    # 1. Critical 8 windows comparison table (Restarted vs Continuous vs Sensitivity vs dense.csv & dop853.csv)
    g4_rest = df_dense[(df_dense["pair"] == "ias15_minus1e10") & (df_dense["segment"].isin(CRITICAL_SEGS))].set_index("segment")
    g4_cont = df_cont.set_index("segment")
    cr_d64 = df_cr_dense[(df_cr_dense["solver"] == "ias15") & (df_cr_dense["n"] == 64000) & (df_cr_dense["sign"] == -1)].set_index("segment")
    cr_dop = df_cr_dop[(df_cr_dop["solver"] == "ias15") & (df_cr_dop["sign"] == -1)].set_index("segment")
    s_e11 = df_sens[df_sens["pair"] == "g4_eps1e11_dt004"].set_index("segment")
    s_d01 = df_sens[df_sens["pair"] == "g4_eps1e9_dt001"].set_index("segment")
    s_bth = df_sens[df_sens["pair"] == "g4_eps1e11_dt001"].set_index("segment")

    crit_rows = []
    for s in CRITICAL_SEGS:
        r_re = g4_rest.loc[s]
        r_co = g4_cont.loc[s]
        g_re = float(r_re["G_pct"])
        g_co = float(r_co["G_pct"])
        g_d64 = float(cr_d64.loc[s, "G_pct"])
        g_dop = float(cr_dop.loc[s, "dop_pct"])
        g_e11 = float(s_e11.loc[s, "G_pct"])
        g_d01 = float(s_d01.loc[s, "G_pct"])
        g_bth = float(s_bth.loc[s, "G_pct"])

        crit_rows.append({
            "segment": s,
            "t_start_yr": float(r_re["t_start_yr"]),
            "t_end_yr": float(r_re["t_end_yr"]),
            "margin_to_unlock_yr": float(r_re["margin_to_unlock_yr"]),
            "G_restarted_pct": g_re,
            "G_continuous_pct": g_co,
            "abs_diff_rest_vs_cont_pp": abs(g_re - g_co),
            "G_eps1e11_dt004_pct": g_e11,
            "G_eps1e9_dt001_pct": g_d01,
            "G_eps1e11_dt001_pct": g_bth,
            "target_dense64k_pct": g_d64,
            "target_dop853_pct": g_dop,
            "abs_diff_vs_dense64k_pp": abs(g_re - g_d64),
            "abs_diff_vs_dop853_pp": abs(g_re - g_dop),
            "num_pass_0p01pp_dense64k": bool(abs(g_re - g_d64) <= FROZEN_TOL_PP),
            "num_pass_0p01pp_dop853": bool(abs(g_re - g_dop) <= FROZEN_TOL_PP),
            "class_restarted_ge1pct": bool(g_re >= 1.0),
            "class_continuous_ge1pct": bool(g_co >= 1.0),
            "class_sens_all_agree": bool(len({g_re >= 1.0, g_co >= 1.0, g_e11 >= 1.0, g_d01 >= 1.0, g_bth >= 1.0}) == 1),
            "class_matches_targets": bool((g_re >= 1.0) == (g_d64 >= 1.0) == (g_dop >= 1.0)),
            "de_vec_20yr": float(r_re["de_vec_20yr"]),
            "dr_inert_au": float(r_re["dr_inert_au"]),
            "dag_20yr_au": float(r_re["dag_20yr_au"]),
            "full_kicks_applied": int(r_re["full_kicks_ref"]),
            "half_kicks_applied": int(r_re["half_kicks_ref"]),
            "restart_res_ref_planet_au": float(r_re["restart_res_ref_planet_au"]),
            "restart_res_sh_planet_au": float(r_re["restart_res_sh_planet_au"]),
        })
    df_crit = pd.DataFrame(crit_rows)
    df_crit.to_csv(os.path.join(S6_DATA, "s6_p1_group4_critical_windows_adjudication.csv"), index=False)

    # 2. Persistence table across all 4 migrating pairs + dense static control
    pers_rows = []
    for pname in ("ias15_minus1e10", "ias15_plus1e10", "whfast_dt_minus1e10", "whfast_dt_plus1e10"):
        sub = df_dense[df_dense["pair"] == pname]
        t_cut = w1["archive_audit"][pname]["t_cut_yr"]
        pers_rows.extend(evaluate_persistence(sub, t_cut))
    pers_rows.extend(evaluate_persistence(df_stat, w1["archive_audit"]["ias15_minus1e10"]["t_cut_yr"]))
    df_pers = pd.DataFrame(pers_rows)
    df_pers.to_csv(os.path.join(S6_DATA, "s6_p1_persistence_4pairs_and_static.csv"), index=False)

    # 3. Common Stage 5 checkpoints comparison (all 4 migrating pairs)
    s5_map = [
        ("ias15_minus1e10", "4body_ias15", -1e-10),
        ("ias15_plus1e10", "4body_ias15", +1e-10),
        ("whfast_dt_minus1e10", "4body_whfast_dt", -1e-10),
        ("whfast_dt_plus1e10", "4body_whfast_dt", +1e-10),
    ]
    common_cp_rows = []
    for pname, s5_grp, s5_pert in s5_map:
        sub6 = df_dense[df_dense["pair"] == pname]
        sub5 = df_s5_bursts[(df_s5_bursts["group"] == s5_grp) & (df_s5_bursts["pert"].astype(float) == s5_pert)]
        for _, r5 in sub5.iterrows():
            tk = float(r5["t_yr"])
            m6 = sub6[np.abs(sub6["t_start_yr"] - tk) < 1e-4]
            if len(m6):
                r6 = m6.iloc[0]
                common_cp_rows.append({
                    "pair": pname,
                    "segment": int(r6["segment"]),
                    "t_start_yr": float(r6["t_start_yr"]),
                    "G_s6_restarted_pct": float(r6["G_pct"]),
                    "G_s5_continuous_pct": float(r5["G_rot_pct"]),
                    "abs_diff_s6_vs_s5_pp": abs(float(r6["G_pct"]) - float(r5["G_rot_pct"])),
                    "class_agree": bool((float(r6["G_pct"]) >= 1.0) == (float(r5["G_rot_pct"]) >= 1.0)),
                })
    df_ccp = pd.DataFrame(common_cp_rows)
    df_ccp.to_csv(os.path.join(S6_DATA, "s6_p1_common_stage5_checkpoints.csv"), index=False)

    # 4. WHFast dt -1e-10 counterexample dip inspection (segments 1354..1359)
    whf_neg = df_dense[(df_dense["pair"] == "whfast_dt_minus1e10") & (df_dense["segment"].between(1354, 1359))][
        ["segment", "t_start_yr", "t_end_yr", "margin_to_unlock_yr", "G_pct", "hit_1pct", "de_vec_20yr"]
    ].to_dict(orient="records")

    # 5. Formal Group 4 verdict per pre-registered categories
    g4_p0 = df_pers[(df_pers["pair"] == "ias15_minus1e10") & (df_pers["buffer_yr"] == 0.0)].iloc[0]
    g4_p15 = df_pers[(df_pers["pair"] == "ias15_minus1e10") & (df_pers["buffer_yr"] == 15.5)].iloc[0]
    g4_p100 = df_pers[(df_pers["pair"] == "ias15_minus1e10") & (df_pers["buffer_yr"] == 100.0)].iloc[0]

    all_num_pass = bool(df_crit["num_pass_0p01pp_dense64k"].all() and df_crit["num_pass_0p01pp_dop853"].all())
    all_cls_pass = bool(df_crit["class_matches_targets"].all() and df_crit["class_sens_all_agree"].all())
    max_rc_diff = float(df_crit["abs_diff_rest_vs_cont_pp"].max())
    if (not all_num_pass) or (not all_cls_pass) or (max_rc_diff > FROZEN_TOL_PP):
        verdict = "INSUFFICIENT_OR_DISCREPANCY"
    elif bool(g4_p15["three_disjoint_pass"]) and bool(g4_p15["five_consecutive_pass"]):
        verdict = "SUPPORT_BUFFER_ROBUST"
    elif bool(g4_p100["any_hit_pass"]) and bool(g4_p0["three_disjoint_pass"]) and bool(g4_p0["five_consecutive_pass"]):
        verdict = "PARTIAL_SUPPORT_LATE_ONSET_BUFFER_SENSITIVE"
    else:
        verdict = "REFUTATION"

    summary = {
        "stage": "Round 05 Stage 6 Part 1 (Group 4 Native IAS15 Replication)",
        "verdict_group4": verdict,
        "frozen_num_tol_pp": FROZEN_TOL_PP,
        "critical_8_windows_all_num_pass_dense64k": bool(df_crit["num_pass_0p01pp_dense64k"].all()),
        "critical_8_windows_all_num_pass_dop853": bool(df_crit["num_pass_0p01pp_dop853"].all()),
        "critical_8_windows_all_class_match": bool(df_crit["class_matches_targets"].all()),
        "critical_8_windows_all_sens_class_agree": bool(df_crit["class_sens_all_agree"].all()),
        "max_abs_diff_vs_dense64k_pp": float(df_crit["abs_diff_vs_dense64k_pp"].max()),
        "max_abs_diff_vs_dop853_pp": float(df_crit["abs_diff_vs_dop853_pp"].max()),
        "max_abs_diff_restarted_vs_continuous_pp": max_rc_diff,
        "max_restart_residual_g4_planet_au": float(max(df_crit["restart_res_ref_planet_au"].max(), df_crit["restart_res_sh_planet_au"].max())),
        "borderline_seg1356_values": {
            "restarted_e9_dt004": float(df_crit[df_crit["segment"] == 1356]["G_restarted_pct"].iloc[0]),
            "continuous_e9_dt004": float(df_crit[df_crit["segment"] == 1356]["G_continuous_pct"].iloc[0]),
            "restarted_e11_dt004": float(df_crit[df_crit["segment"] == 1356]["G_eps1e11_dt004_pct"].iloc[0]),
            "restarted_e9_dt001": float(df_crit[df_crit["segment"] == 1356]["G_eps1e9_dt001_pct"].iloc[0]),
            "restarted_e11_dt001": float(df_crit[df_crit["segment"] == 1356]["G_eps1e11_dt001_pct"].iloc[0]),
        },
        "common_stage5_checkpoints_count": int(len(df_ccp)),
        "common_stage5_max_abs_diff_pp": float(df_ccp["abs_diff_s6_vs_s5_pp"].max()),
        "common_stage5_all_class_agree": bool(df_ccp["class_agree"].all()),
        "static_dense_control_max_G_pct": float(df_stat["G_pct"].max()),
        "static_dense_control_n_windows": int(len(df_stat)),
        "whfast_neg_counterexample_1354_1359": whf_neg,
        "archive_audit": w1["archive_audit"],
        "continuous_audit": w2["continuous_audit"],
        "wall_sec_wave1": float(w1["wall_sec"]),
        "wall_sec_wave2": float(w2["wall_sec"]),
        "wall_sec_total": float(w1["wall_sec"]) + float(w2["wall_sec"]),
        "units": UNITS_META,
    }
    with open(os.path.join(S6_DATA, "s6_p1_group4_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print("\n=== Stage 6 Part 1 — Group 4 Critical 8 Windows Adjudication ===")
    print(
        df_crit[[
            "segment", "t_start_yr", "margin_to_unlock_yr", "G_restarted_pct", "G_continuous_pct",
            "G_eps1e11_dt001_pct", "target_dense64k_pct", "abs_diff_vs_dense64k_pp", "class_matches_targets",
        ]].to_string(index=False)
    )
    print("\n=== Stage 6 Part 1 — Persistence Across All 4 Pairs + Dense Static Control ===")
    print(
        df_pers[[
            "pair", "buffer_yr", "n_eligible_windows", "any_hit_count",
            "three_disjoint_count", "five_consecutive_count", "longest_consecutive_hits", "max_G_pct",
        ]].to_string(index=False)
    )
    print("\n=== Final Group 4 Verdict ===")
    print(json.dumps({k: summary[k] for k in (
        "verdict_group4", "max_abs_diff_vs_dense64k_pp", "max_abs_diff_vs_dop853_pp",
        "max_abs_diff_restarted_vs_continuous_pp", "max_restart_residual_g4_planet_au",
        "common_stage5_max_abs_diff_pp", "static_dense_control_max_G_pct", "wall_sec_total",
    )}, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--wave", default="all", choices=["all", "wave1", "wave2", "finalize"])
    args = ap.parse_args()
    if args.wave == "wave1":
        run_wave1()
    elif args.wave == "wave2":
        run_wave2()
    elif args.wave == "finalize":
        run_finalize()
    else:
        run_wave1()
        run_wave2()
        run_finalize()
