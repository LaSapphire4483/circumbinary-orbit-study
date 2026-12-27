"""
Round 05 Stage 10 (Part 2, Neon Independent) — Edge 1300 Midpoint (m) vs Duration (w) Decomposition.

Implements frozen `preregistration_p2_1300.{zh,en}.md`:
  - Shared initial state: V1 Phase 9 (`p09`) archived edge 1300 (`states[70]` of Stage 8
    `p2_p09_L20_w11_1000_tol13.npz`, joined seamlessly with Stage 7 `pre1230_own_p09.npz`).
  - Modifies ONLY 10:2 (retaining 11:2 and 12:2 at L = 20) via canonical_s10.c exact knot alignment
    with zero extra binary homothety contraction.
  - Primary 10-arm matrix x 3 numerical settings (`tol12`, `tol13`, `rk8_64k`), 200 segs (1300 -> 1500):
      base;
      w = 0.0 instantaneous at m in {0, 0.25, 0.5, 0.75, 1.0};
      w = 0.5 half-cosine fade at m in {0.25, 0.5, 0.75};
      w = 1.0 half-cosine fade at m = 0.5.
  - Dense switching-window diagnostics ([1299, 1300] pre-switch + [1300, 1303] at sub=16,000 pts/seg,
    dt=0.3538 d) on `tol13` and `rk8_64k`, recording exact step velocity/element jumps, outer angle,
    inner angles psi_10 & psi_11, eccentricity, and velocity.
  - Conditional pre-registered follow-up probe (`--mode probe`, <= 12 runs on `tol13` & `rk8_64k`).
"""

from __future__ import annotations

import argparse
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
S10_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S10_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
REPO_ROOT = os.path.abspath(os.path.join(S10_DIR, "..", "..", ".."))

S8_SRC_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "src")
S9_STATES_DIR = os.path.join(REPO_ROOT, "round-05", "stage-9", "neon", "data", "p2_states")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

for d_add in (SRC_DIR, S8_SRC_DIR):
    if d_add not in sys.path:
        sys.path.insert(0, d_add)

from run_s8_p2_strength_competition import _is_escaped_44, extract_full_elements  # noqa: E402
from run_s10_p1_1360 import (  # noqa: E402
    _centered_ma_range_deg,
    bind_s10,
    compile_s10,
    load_p09_joined,
    reconstruct_physical_states,
    score_outer_full,
)

SEG_START = 1300
N_TOTAL_SEGS = 1500
N_POST = N_TOTAL_SEGS - SEG_START  # 200

PRIMARY_ARMS: List[Tuple[str, float, float, float]] = [
    # (arm_name, dw10, m_seg, w_seg)
    ("base", 0.0, float("nan"), float("nan")),
    ("step_m000", -1.0, 0.00, 0.0),
    ("step_m025", -1.0, 0.25, 0.0),
    ("step_m050", -1.0, 0.50, 0.0),
    ("step_m075", -1.0, 0.75, 0.0),
    ("step_m100", -1.0, 1.00, 0.0),
    ("ramp05_m025", -1.0, 0.25, 0.5),
    ("ramp05_m050", -1.0, 0.50, 0.5),
    ("ramp05_m075", -1.0, 0.75, 0.5),
    ("ramp10_m050", -1.0, 0.50, 1.0),
]

PROBE_ARMS: List[Tuple[str, float, float, float]] = [
    # Micro-phase offsets around m=0.5 (~ +/-0.25, +/-0.5 planet orbits)
    ("probe_step_m0494", -1.0, 0.494, 0.0),
    ("probe_step_m0497", -1.0, 0.497, 0.0),
    ("probe_step_m0503", -1.0, 0.503, 0.0),
    ("probe_step_m0506", -1.0, 0.506, 0.0),
    # Short smooth ramps centered at m=0.5 (zero Delta-v discontinuity, minimal duration)
    ("probe_ramp002_m050", -1.0, 0.50, 0.02),
    ("probe_ramp010_m050", -1.0, 0.50, 0.10),
]

SETTINGS: Dict[str, Tuple[float, float, int]] = {
    # cfg_name: (rtol, atol, fixed_steps_seg)
    "tol12": (1e-12, 1e-14, 0),
    "tol13": (1e-13, 1e-15, 0),
    "rk8_64k": (0.0, 0.0, 64000),
}


def arm_ramp_times(t0: float, seg_dt: float, m: float, w: float) -> Tuple[float, float]:
    if not math.isfinite(m) or not math.isfinite(w):
        return t0, 0.0
    if w <= 0.0:
        return t0 + m * seg_dt, 0.0
    return t0 + (m - 0.5 * w) * seg_dt, w * seg_dt


def _run_c_segments(
    y0: np.ndarray, t0: float, n_segs: int, seg_dt: float, tau_ab: float,
    rtol: float, atol: float, fixed_steps_seg: int, sub_per_seg: int,
    dw10: float, t_ramp_start: float, t_ramp_dur: float
) -> Tuple[np.ndarray, np.ndarray, int, int, int]:
    lib = bind_s10()
    n_out = n_segs * sub_per_seg + 1
    out_s = np.empty((n_out, 16), dtype=np.float64)
    out_t = np.empty(n_out, dtype=np.float64)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)
    y0_c = np.ascontiguousarray(y0.reshape(16), dtype=np.float64)
    lib.run_segments_s10(
        y0_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        float(t0), int(n_segs), float(seg_dt), float(tau_ab),
        float(rtol), float(atol), 20,
        float(dw10), 0.0, 0.0,
        0.0, 11, 0.0,
        float(t_ramp_start), float(t_ramp_dur),
        int(fixed_steps_seg), int(sub_per_seg),
        out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )
    return out_s.reshape(n_out, 4, 4), out_t, int(gh.value), int(na.value), int(nr.value)


def _locate_first_guard_seg(
    y0: np.ndarray, t0: float, n_segs: int, seg_dt: float, tau_ab: float,
    rtol: float, atol: float, fixed_steps_seg: int,
    dw10: float, t_ramp_start: float, t_ramp_dur: float
) -> int:
    """If a trajectory hits any guard, walk segment-by-segment to identify the exact first guard segment."""
    y_cur = y0.copy()
    t_cur = t0
    for s in range(n_segs):
        st1, t1, gh, _, _ = _run_c_segments(
            y_cur, t_cur, 1, seg_dt, tau_ab, rtol, atol, fixed_steps_seg, 1,
            dw10, t_ramp_start, t_ramp_dur,
        )
        if gh > 0:
            return SEG_START + s + 1
        y_cur = st1[-1].reshape(16)
        t_cur = float(t1[-1])
    return -1


def unit_check_p2(cal: Dict[str, float]) -> Dict[str, object]:
    """Run all 4 pre-registered unit tests for Part 2 before executing main runs."""
    os.makedirs(DATA_DIR, exist_ok=True)
    full_s, full_t, seam = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    y1300 = full_s[SEG_START].reshape(16).copy()
    t1300 = float(full_t[SEG_START])

    # 1. Exact match vs Stage 9 archived 1300 step & ramp1 (tol13)
    s9_step = np.load(os.path.join(S9_STATES_DIR, "p2_1300_no10_step_tol13.npz"))["states"]
    s9_ramp = np.load(os.path.join(S9_STATES_DIR, "p2_1300_no10_ramp1_tol13.npz"))["states"]
    st_step, _, gh1, _, _ = _run_c_segments(y1300, t1300, 10, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, -1.0, t1300, 0.0)
    st_ramp, _, gh2, _, _ = _run_c_segments(y1300, t1300, 10, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, -1.0, t1300, seg_dt)
    diff_s9_step = float(np.max(np.abs(st_step - s9_step[:11])))
    diff_s9_ramp = float(np.max(np.abs(st_ramp - s9_ramp[:11])))

    # 2. Zero extra binary homothety contraction at segment 1301 across all within-segment knot arms
    st_base_rk, _, _, _, _ = _run_c_segments(y1300, t1300, 2, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, 0.0, t1300, 0.0)
    st_base_t13, _, _, _, _ = _run_c_segments(y1300, t1300, 2, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, 0.0, t1300, 0.0)
    db_ref_rk = float(math.hypot(st_base_rk[1, 1, 0] - st_base_rk[1, 0, 0], st_base_rk[1, 1, 1] - st_base_rk[1, 0, 1]))
    db_ref_t13 = float(math.hypot(st_base_t13[1, 1, 0] - st_base_t13[1, 0, 0], st_base_t13[1, 1, 1] - st_base_t13[1, 0, 1]))

    max_db_err_rk = 0.0
    max_db_err_t13 = 0.0
    for name, dw10, m, w in PRIMARY_ARMS:
        if name == "base":
            continue
        trs, trd = arm_ramp_times(t1300, seg_dt, m, w)
        sr, _, _, _, _ = _run_c_segments(y1300, t1300, 1, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, dw10, trs, trd)
        sa, _, _, _, _ = _run_c_segments(y1300, t1300, 1, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, dw10, trs, trd)
        dbr = math.hypot(sr[1, 1, 0] - sr[1, 0, 0], sr[1, 1, 1] - sr[1, 0, 1])
        dba = math.hypot(sa[1, 1, 0] - sa[1, 0, 0], sa[1, 1, 1] - sa[1, 0, 1])
        max_db_err_rk = max(max_db_err_rk, abs(dbr - db_ref_rk))
        max_db_err_t13 = max(max_db_err_t13, abs(dba - db_ref_t13))

    # 3. Exact equivalence of step_m100 from 1300 vs step from base's edge-1301 state over 1301..1320
    s_m100_rk, t_m100_rk, _, _, _ = _run_c_segments(
        y1300, t1300, 20, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, -1.0, t1300 + seg_dt, 0.0
    )
    y1301_rk = st_base_rk[1].reshape(16).copy()
    t1301 = t1300 + seg_dt
    s_from1301_rk, _, _, _, _ = _run_c_segments(
        y1301_rk, t1301, 19, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, -1.0, t1301, 0.0
    )
    diff_m100_rk = float(np.max(np.abs(s_m100_rk[1:] - s_from1301_rk)))

    # 4. Pre-switch continuity: base [1299 -> 1300] at sub=16000 matches archived states[70]
    y1299 = full_s[SEG_START - 1].reshape(16).copy()
    t1299 = float(full_t[SEG_START - 1])
    s_pre, _, _, _, _ = _run_c_segments(y1299, t1299, 1, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, 0.0, t1299, 0.0)
    pre_seam_diff = float(np.max(np.abs(s_pre[-1] - full_s[SEG_START])))

    passed = bool(
        seam["seam_state_diff"] == 0.0
        and seam["seam_time_diff"] == 0.0
        and gh1 == 0 and gh2 == 0
        and diff_s9_step < 1e-14
        and diff_s9_ramp < 1e-14
        and max_db_err_rk < 1e-15
        and max_db_err_t13 < 1e-15
        and diff_m100_rk < 1e-14
        and pre_seam_diff < 1e-11
    )
    res = {
        "seam_state_diff": seam["seam_state_diff"],
        "seam_time_diff": seam["seam_time_diff"],
        "t_1300": t1300,
        "s10_vs_s9_1300_step_max_diff": diff_s9_step,
        "s10_vs_s9_1300_ramp1_max_diff": diff_s9_ramp,
        "max_dbin_1301_err_rk8_64k_AU": max_db_err_rk,
        "max_dbin_1301_err_tol13_AU": max_db_err_t13,
        "step_m100_vs_start1301_max_diff_rk8_64k": diff_m100_rk,
        "pre_1299_to_1300_seam_diff_tol13": pre_seam_diff,
        "pass": passed,
    }
    with open(os.path.join(DATA_DIR, "p2_unit_check.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2), flush=True)
    if not passed:
        raise RuntimeError(f"Part 2 unit check FAILED: {res}")
    return res


def _run_one_long_job(args: Tuple[str, float, float, float, str, float, float, int, float, float, str]) -> Dict[str, object]:
    arm_name, dw10, m_seg, w_seg, cfg_name, rtol, atol, fixed_steps, seg_dt, tau_ab, prefix = args
    os.makedirs(STATES_DIR, exist_ok=True)
    tag = f"{prefix}_{arm_name}_{cfg_name}"
    out_path = os.path.join(STATES_DIR, f"{tag}.npz")

    full_s, full_t, _ = load_p09_joined()
    y0 = full_s[SEG_START].reshape(16).copy()
    t0 = float(full_t[SEG_START])
    trs, trd = arm_ramp_times(t0, seg_dt, m_seg, w_seg)

    if os.path.exists(out_path):
        d = np.load(out_path)
        return {
            "tag": tag, "arm": arm_name, "cfg": cfg_name, "cached": True,
            "guard_hits": int(d["guard_hits"]), "wall_sec": float(d["wall_sec"]),
        }

    t_start = time.perf_counter()
    states, times, gh, na, nr = _run_c_segments(
        y0, t0, N_POST, seg_dt, tau_ab, rtol, atol, fixed_steps, 1, dw10, trs, trd
    )
    first_guard_seg = -1
    if gh > 0:
        first_guard_seg = _locate_first_guard_seg(
            y0, t0, N_POST, seg_dt, tau_ab, rtol, atol, fixed_steps, dw10, trs, trd
        )
    wall = time.perf_counter() - t_start

    np.savez_compressed(
        out_path,
        states=states,
        time=times,
        arm=arm_name,
        cfg=cfg_name,
        dw10=dw10,
        m_seg=m_seg,
        w_seg=w_seg,
        t_ramp_start=trs,
        t_ramp_dur=trd,
        guard_hits=gh,
        first_guard_seg=first_guard_seg,
        n_accept=na,
        n_reject=nr,
        wall_sec=wall,
    )
    return {
        "tag": tag, "arm": arm_name, "cfg": cfg_name, "cached": False,
        "guard_hits": gh, "first_guard_seg": first_guard_seg, "wall_sec": wall,
    }


def run_long_matrix(
    arms: List[Tuple[str, float, float, float]], cfg_names: List[str],
    cal: Dict[str, float], prefix: str = "p2_1300", max_workers: int = 4
) -> None:
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    jobs = []
    for cfg_name in cfg_names:
        rtol, atol, fsteps = SETTINGS[cfg_name]
        for arm_name, dw10, m_seg, w_seg in arms:
            jobs.append((arm_name, dw10, m_seg, w_seg, cfg_name, rtol, atol, fsteps, seg_dt, tau_ab, prefix))

    print(f"Launching {len(jobs)} jobs ({prefix}, settings={cfg_names}, workers={max_workers})...", flush=True)
    t0_wall = time.perf_counter()
    with ProcessPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_run_one_long_job, j) for j in jobs]
        for f in as_completed(futs):
            r = f.result()
            status = "CACHED" if r["cached"] else f"{r['wall_sec']:.1f}s"
            print(f"  done {r['tag']:34s} | guards={r['guard_hits']} | {status}", flush=True)
    print(f"Batch complete in {time.perf_counter() - t0_wall:.1f}s.", flush=True)


def _eval_switch_jump_at_state(st44: np.ndarray, t_val: float, dw10: float) -> Dict[str, float]:
    """Compute exact physical velocity jump Delta_v and instantaneous osculating element jumps at switch instant."""
    lib = bind_s10()
    bc = 0.5 * (st44[0] + st44[1])
    qx, qy = float(st44[3, 0] - bc[0]), float(st44[3, 1] - bc[1])
    px, py = float(st44[3, 2] - bc[2]), float(st44[3, 3] - bc[3])
    dbx, dby = float(st44[1, 0] - st44[0, 0]), float(st44[1, 1] - st44[0, 1])
    a_b = math.hypot(dbx, dby)
    lam_b = math.atan2(dby, dbx)
    hmod = ctypes.c_double(0.0)
    grad = (ctypes.c_double * 4)()
    lib.eval_point_s10(
        qx, qy, px, py, a_b, lam_b, float(t_val), 20,
        float(dw10), 0.0, 0.0, 0.0, 11, 0.0,
        ctypes.byref(hmod), grad,
    )
    dvx, dvy = float(grad[2]), float(grad[3])
    dv_norm = math.hypot(dvx, dvy)
    v_norm_pre = math.hypot(px, py)
    st_post = st44.copy()
    st_post[3, 2] += dvx
    st_post[3, 3] += dvy

    el = extract_full_elements(np.stack([st44, st_post], axis=0))
    # Inner angles psi_k = k*lam_p - 2*lam_b - (k-2)*varpi_p
    lam_p = el["lam_p"]
    varpi_p = el["varpi_p"]
    lam_b_arr = np.array([lam_b, lam_b])
    psi10 = np.arctan2(np.sin(10.0 * lam_p - 2.0 * lam_b_arr - 8.0 * varpi_p),
                       np.cos(10.0 * lam_p - 2.0 * lam_b_arr - 8.0 * varpi_p))
    psi11 = np.arctan2(np.sin(11.0 * lam_p - 2.0 * lam_b_arr - 9.0 * varpi_p),
                       np.cos(11.0 * lam_p - 2.0 * lam_b_arr - 9.0 * varpi_p))

    def _wrap_diff_deg(a1: float, a0: float) -> float:
        d = (a1 - a0 + math.pi) % (2.0 * math.pi) - math.pi
        return math.degrees(d)

    return {
        "t_switch_yr": float(t_val),
        "H_mod_switch": float(hmod.value),
        "dvx_au_yr": dvx,
        "dvy_au_yr": dvy,
        "dv_norm_au_yr": dv_norm,
        "dv_rel_v": dv_norm / max(v_norm_pre, 1e-30),
        "a_pre_AU": float(el["a"][0]),
        "da_jump_AU": float(el["a"][1] - el["a"][0]),
        "e_pre": float(el["e"][0]),
        "de_jump": float(el["e"][1] - el["e"][0]),
        "theta_pre_deg": math.degrees(float(el["theta_wrap"][0])),
        "dtheta_jump_deg": _wrap_diff_deg(float(el["theta_wrap"][1]), float(el["theta_wrap"][0])),
        "varpi_pre_deg": math.degrees(float(varpi_p[0])),
        "dvarpi_jump_deg": _wrap_diff_deg(float(varpi_p[1]), float(varpi_p[0])),
        "psi10_pre_deg": math.degrees(float(psi10[0])),
        "dpsi10_jump_deg": _wrap_diff_deg(float(psi10[1]), float(psi10[0])),
        "psi11_pre_deg": math.degrees(float(psi11[0])),
        "dpsi11_jump_deg": _wrap_diff_deg(float(psi11[1]), float(psi11[0])),
    }


def _extract_dense_angles(states: np.ndarray) -> Dict[str, np.ndarray]:
    el = extract_full_elements(states)
    dbx = states[:, 1, 0] - states[:, 0, 0]
    dby = states[:, 1, 1] - states[:, 0, 1]
    lam_b = np.arctan2(dby, dbx)
    lam_p = el["lam_p"]
    varpi_p = el["varpi_p"]
    psi10_w = np.arctan2(np.sin(10.0 * lam_p - 2.0 * lam_b - 8.0 * varpi_p),
                         np.cos(10.0 * lam_p - 2.0 * lam_b - 8.0 * varpi_p))
    psi11_w = np.arctan2(np.sin(11.0 * lam_p - 2.0 * lam_b - 9.0 * varpi_p),
                         np.cos(11.0 * lam_p - 2.0 * lam_b - 9.0 * varpi_p))
    bc_v = 0.5 * (states[:, 0, 2:4] + states[:, 1, 2:4])
    vp_can = np.hypot(states[:, 3, 2] - bc_v[:, 0], states[:, 3, 3] - bc_v[:, 1])
    return {
        "a": el["a"],
        "e": el["e"],
        "theta_wrap": el["theta_wrap"],
        "psi10_u": np.unwrap(psi10_w),
        "psi11_u": np.unwrap(psi11_w),
        "vp_can": vp_can,
    }


def run_switch_window(cal: Dict[str, float]) -> None:
    """Run dense switching-window diagnostics [1299, 1300] + [1300, 1303] (sub=16,000, dt=0.3538 d)."""
    os.makedirs(STATES_DIR, exist_ok=True)
    full_s, full_t, _ = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    sub = 16000
    n_sw_segs = 3  # 1300 -> 1303

    # Reference median outer angle from full baseline history [6000, 12000]
    el_hist = extract_full_elements(full_s[:SEG_START + 1])
    th_hist_u = np.unwrap(el_hist["theta_wrap"])
    t_hist = full_t[:SEG_START + 1]
    ref_med = float(np.median(th_hist_u[(t_hist >= 6000.0) & (t_hist <= 12000.0)]))
    th_1300_ref = float(th_hist_u[SEG_START])
    th_1299_ref = float(th_hist_u[SEG_START - 1])

    # 1. Pre-switch segment [1299, 1300] under rk8_64k and tol13
    y1299 = full_s[SEG_START - 1].reshape(16).copy()
    t1299 = float(full_t[SEG_START - 1])
    y1300 = full_s[SEG_START].reshape(16).copy()
    t1300 = float(full_t[SEG_START])

    jump_rows: List[Dict[str, object]] = []
    win_rows: List[Dict[str, object]] = []

    for cfg_name in ("rk8_64k", "tol13"):
        rtol, atol, fsteps = SETTINGS[cfg_name]
        pre_s, pre_t, _, _, _ = _run_c_segments(
            y1299, t1299, 1, seg_dt, tau_ab, rtol, atol, fsteps, sub, 0.0, t1299, 0.0
        )
        pre_ang = _extract_dense_angles(pre_s)
        pre_th_u = np.unwrap(pre_ang["theta_wrap"])
        pre_th_u += (th_1299_ref - pre_th_u[0])
        pre_dth = np.degrees(pre_th_u - ref_med)

        # Save decimated pre-switch trace (every 16th point -> 1000 pts/seg, dt=5.66 d)
        stride_plot = 16
        np.savez_compressed(
            os.path.join(STATES_DIR, f"swtrace_pre1299_{cfg_name}.npz"),
            seg=1299.0 + (pre_t[::stride_plot] - t1299) / seg_dt,
            t_yr=pre_t[::stride_plot],
            dth_can_deg=pre_dth[::stride_plot],
            e=pre_ang["e"][::stride_plot],
            a=pre_ang["a"][::stride_plot],
            psi10_u=pre_ang["psi10_u"][::stride_plot],
            psi11_u=pre_ang["psi11_u"][::stride_plot],
            vp_can=pre_ang["vp_can"][::stride_plot],
        )

        # Run all 10 arms over [1300, 1303]
        for arm_name, dw10, m_seg, w_seg in PRIMARY_ARMS:
            trs, trd = arm_ramp_times(t1300, seg_dt, m_seg, w_seg)
            sw_s, sw_t, gh, _, _ = _run_c_segments(
                y1300, t1300, n_sw_segs, seg_dt, tau_ab, rtol, atol, fsteps, sub, dw10, trs, trd
            )
            ang = _extract_dense_angles(sw_s)
            th_u = np.unwrap(ang["theta_wrap"])
            th_u += (th_1300_ref - th_u[0])
            dth_can = np.degrees(th_u - ref_med)

            # Physical velocity trace on decimated grid (every 16th point -> 3001 pts)
            idx_p = np.arange(0, len(sw_t), stride_plot)
            phys_p, dv_p = reconstruct_physical_states(sw_s[idx_p], sw_t[idx_p], dw10, trs, trd)
            el_p = extract_full_elements(phys_p)
            th_pu = np.unwrap(el_p["theta_wrap"])
            # align to canonical at t=t1300 before/after switch
            d0_wrap = (float(el_p["theta_wrap"][0]) - float(ang["theta_wrap"][0]) + math.pi) % (2.0 * math.pi) - math.pi
            th_pu += (th_1300_ref + d0_wrap - th_pu[0])
            dth_phys_p = np.degrees(th_pu - ref_med)
            bc_vp = 0.5 * (phys_p[:, 0, 2:4] + phys_p[:, 1, 2:4])
            vp_phys_p = np.hypot(phys_p[:, 3, 2] - bc_vp[:, 0], phys_p[:, 3, 3] - bc_vp[:, 1])

            np.savez_compressed(
                os.path.join(STATES_DIR, f"swtrace_{arm_name}_{cfg_name}.npz"),
                seg=1300.0 + (sw_t[idx_p] - t1300) / seg_dt,
                t_yr=sw_t[idx_p],
                dth_can_deg=dth_can[idx_p],
                dth_phys_deg=dth_phys_p,
                dv_norm=dv_p,
                e=ang["e"][idx_p],
                a=ang["a"][idx_p],
                psi10_u=ang["psi10_u"][idx_p],
                psi11_u=ang["psi11_u"][idx_p],
                vp_can=ang["vp_can"][idx_p],
                vp_phys=vp_phys_p,
            )

            # Exact switch jump for instantaneous step arms
            if dw10 != 0.0 and w_seg == 0.0:
                idx_sw = int(round(m_seg * sub))
                jinfo = _eval_switch_jump_at_state(sw_s[idx_sw], float(sw_t[idx_sw]), dw10)
                jinfo["arm"] = arm_name
                jinfo["cfg"] = cfg_name
                jinfo["m_seg"] = m_seg
                jinfo["dth_can_at_switch_deg"] = float(dth_can[idx_sw])
                jump_rows.append(jinfo)

            # Window summary metrics over [1300, 1301] (switch seg) and [1301, 1303] (post-switch)
            dt_yr = seg_dt / float(sub)
            m01 = slice(0, sub + 1)
            m13 = slice(sub, 3 * sub + 1)
            win_rows.append({
                "arm": arm_name,
                "cfg": cfg_name,
                "m_seg": m_seg,
                "w_seg": w_seg,
                "guard_hits_sw": gh,
                "dth_can_1301_deg": float(dth_can[sub]),
                "dth_can_1303_deg": float(dth_can[-1]),
                "e_mean_1300_1301": float(np.mean(ang["e"][m01])),
                "e_max_1300_1301": float(np.max(ang["e"][m01])),
                "e_mean_1301_1303": float(np.mean(ang["e"][m13])),
                "e_max_1301_1303": float(np.max(ang["e"][m13])),
                "e_at_1303": float(ang["e"][-1]),
                "a_at_1303": float(ang["a"][-1]),
                "psi10_turns_1300_1301": float((ang["psi10_u"][sub] - ang["psi10_u"][0]) / (2.0 * math.pi)),
                "psi10_turns_1301_1303": float((ang["psi10_u"][-1] - ang["psi10_u"][sub]) / (2.0 * math.pi)),
                "psi11_turns_1300_1301": float((ang["psi11_u"][sub] - ang["psi11_u"][0]) / (2.0 * math.pi)),
                "psi11_turns_1301_1303": float((ang["psi11_u"][-1] - ang["psi11_u"][sub]) / (2.0 * math.pi)),
                "psi11_ma05_range_1300_1303_deg": _centered_ma_range_deg(ang["psi11_u"], dt_yr, 0.5),
                "max_dv_1300_1303_au_yr": float(np.max(dv_p)),
            })
            print(f"  sw-window {arm_name:14s} [{cfg_name:7s}] | e1303={ang['e'][-1]:.5f} | dth1303={dth_can[-1]:+7.2f} deg | psi11_turns_13={win_rows[-1]['psi11_turns_1301_1303']:+.3f}", flush=True)

    pd.DataFrame(jump_rows).to_csv(os.path.join(DATA_DIR, "p2_switch_jumps.csv"), index=False)
    pd.DataFrame(win_rows).to_csv(os.path.join(DATA_DIR, "p2_switch_window_summary.csv"), index=False)
    print("Saved p2_switch_jumps.csv and p2_switch_window_summary.csv.", flush=True)


def summarize_matrix(
    arms: List[Tuple[str, float, float, float]], cfg_names: List[str],
    cal: Dict[str, float], prefix: str = "p2_1300", out_prefix: str = "p2_1300"
) -> None:
    full_s, full_t, _ = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    ev_rows: List[Dict[str, object]] = []
    ret_rows: List[Dict[str, object]] = []

    for cfg_name in cfg_names:
        for arm_name, dw10, m_seg, w_seg in arms:
            tag = f"{prefix}_{arm_name}_{cfg_name}"
            p = os.path.join(STATES_DIR, f"{tag}.npz")
            if not os.path.exists(p):
                raise FileNotFoundError(f"Missing run archive: {p}")
            d = np.load(p)
            states = d["states"]
            times = d["time"]
            gh = int(d["guard_hits"])
            fg = int(d["first_guard_seg"])
            trs = float(d["t_ramp_start"])
            trd = float(d["t_ramp_dur"])

            valid_end = (fg - 1) if (gh > 0 and fg > SEG_START) else N_TOTAL_SEGS
            n_val = valid_end - SEG_START + 1
            st_v = states[:n_val]
            t_v = times[:n_val]

            sc_can = score_outer_full(full_s, full_t, st_v, t_v, SEG_START)
            phys_s, dv_norms = reconstruct_physical_states(st_v, t_v, dw10, trs, trd)
            sc_phys = score_outer_full(full_s, full_t, phys_s, t_v, SEG_START)

            # Check escape on valid window
            esc_edge = -1
            for k_i in range(len(st_v)):
                if _is_escaped_44(st_v[k_i]):
                    esc_edge = SEG_START + k_i
                    break

            max_dth_diff = float(np.max(np.abs(sc_phys["dth_post"] - sc_can["dth_post"])))
            # State divergence at edge 1301 vs base of same cfg
            base_p = os.path.join(STATES_DIR, f"p2_1300_base_{cfg_name}.npz")
            dx_1301_au = float("nan")
            de_1301 = float("nan")
            if os.path.exists(base_p):
                bs = np.load(base_p)["states"]
                dx_1301_au = float(math.hypot(st_v[1, 3, 0] - bs[1, 3, 0], st_v[1, 3, 1] - bs[1, 3, 1]))
                el_1301 = extract_full_elements(np.stack([bs[1], st_v[1]], axis=0))
                de_1301 = float(el_1301["e"][1] - el_1301["e"][0])

            ev_rows.append({
                "tag": tag,
                "arm": arm_name,
                "cfg": cfg_name,
                "m_seg": m_seg,
                "w_seg": w_seg,
                "valid_end_seg": valid_end,
                "first_guard_seg": fg,
                "guard_hits": gh,
                "escaped": esc_edge >= 0,
                "escape_edge": esc_edge,
                "crossed_can": sc_can["crossed"],
                "first_cross_edge": sc_can["first_cross_edge"],
                "first_cross_t_yr": sc_can["first_cross_t_yr"],
                "cross_dir": sc_can["cross_dir"],
                "first_3consec_edge": sc_can["first_3consec_edge"],
                "n_returns": sc_can["n_returns"],
                "return_edges": json.dumps(sc_can["return_edges"]),
                "outer_end_deg": sc_can["outer_end_deg"],
                "first_cross_edge_phys": sc_phys["first_cross_edge"],
                "first_3consec_edge_phys": sc_phys["first_3consec_edge"],
                "max_abs_dtheta_phys_minus_can_deg": max_dth_diff,
                "max_dv_edge_au_yr": float(np.max(dv_norms)),
                "dx_1301_vs_base_AU": dx_1301_au,
                "de_1301_vs_base": de_1301,
                "wall_sec": float(d["wall_sec"]),
            })

            if sc_can["n_returns"] > 0:
                dth_post = sc_can["dth_post"]
                # Record every excursion above 180 deg
                ab = np.abs(dth_post) > 180.0
                pad = np.concatenate(([False], ab, [False]))
                diff = np.diff(pad.astype(np.int8))
                starts = np.where(diff == 1)[0]
                ends = np.where(diff == -1)[0] - 1
                for ex_i, (s_i, e_i) in enumerate(zip(starts, ends)):
                    seg_vals = dth_post[s_i:e_i + 1]
                    pk_idx = int(np.argmax(np.abs(seg_vals)))
                    ret_rows.append({
                        "tag": tag, "arm": arm_name, "cfg": cfg_name,
                        "excursion_idx": ex_i + 1,
                        "start_edge": SEG_START + int(s_i),
                        "end_edge": SEG_START + int(e_i),
                        "len_edges": int(e_i - s_i + 1),
                        "peak_dth_deg": float(seg_vals[pk_idx]),
                        "returned_next_edge": bool(e_i + 1 < len(dth_post)),
                        "next_in_range_dth_deg": float(dth_post[e_i + 1]) if (e_i + 1 < len(dth_post)) else float("nan"),
                    })

    df = pd.DataFrame(ev_rows)
    # Add delta vs paired base of same cfg
    base_map = df[df["arm"] == "base"].set_index("cfg")["first_cross_edge"].to_dict()
    if not base_map and os.path.exists(os.path.join(DATA_DIR, "p2_1300_events.csv")):
        df_main = pd.read_csv(os.path.join(DATA_DIR, "p2_1300_events.csv"))
        base_map = df_main[df_main["arm"] == "base"].set_index("cfg")["first_cross_edge"].to_dict()
    df["base_edge_same_cfg"] = df["cfg"].map(base_map)
    df["delta_vs_base_segs"] = np.where(df["crossed_can"], df["first_cross_edge"] - df["base_edge_same_cfg"], np.nan)
    df["delta_vs_base_yr"] = df["delta_vs_base_segs"] * seg_dt
    df.to_csv(os.path.join(DATA_DIR, f"{out_prefix}_events.csv"), index=False)

    if ret_rows:
        pd.DataFrame(ret_rows).to_csv(os.path.join(DATA_DIR, f"{out_prefix}_returns.csv"), index=False)
    else:
        pd.DataFrame(columns=[
            "tag", "arm", "cfg", "excursion_idx", "start_edge", "end_edge",
            "len_edges", "peak_dth_deg", "returned_next_edge", "next_in_range_dth_deg"
        ]).to_csv(os.path.join(DATA_DIR, f"{out_prefix}_returns.csv"), index=False)

    # Path decomposition table (only for primary matrix)
    if out_prefix == "p2_1300":
        dec_rows = []
        for cfg_name in cfg_names:
            sub_df = df[df["cfg"] == cfg_name].set_index("arm")
            t_b = int(sub_df.loc["base", "first_cross_edge"])
            t_00 = int(sub_df.loc["step_m000", "first_cross_edge"])
            t_25_0 = int(sub_df.loc["step_m025", "first_cross_edge"])
            t_50_0 = int(sub_df.loc["step_m050", "first_cross_edge"])
            t_75_0 = int(sub_df.loc["step_m075", "first_cross_edge"])
            t_10_0 = int(sub_df.loc["step_m100", "first_cross_edge"])
            t_25_r = int(sub_df.loc["ramp05_m025", "first_cross_edge"])
            t_50_r = int(sub_df.loc["ramp05_m050", "first_cross_edge"])
            t_75_r = int(sub_df.loc["ramp05_m075", "first_cross_edge"])
            t_50_1 = int(sub_df.loc["ramp10_m050", "first_cross_edge"])

            d_tot = t_50_1 - t_00
            d_mid = t_50_0 - t_00
            d_dur = t_50_1 - t_50_0
            denom = abs(d_mid) + abs(d_dur)
            dec_rows.append({
                "cfg": cfg_name,
                "T_base": t_b,
                "T_m000_w0": t_00,
                "T_m025_w0": t_25_0,
                "T_m050_w0": t_50_0,
                "T_m075_w0": t_75_0,
                "T_m100_w0": t_10_0,
                "T_m025_w05": t_25_r,
                "T_m050_w05": t_50_r,
                "T_m075_w05": t_75_r,
                "T_m050_w10": t_50_1,
                "d_tot_segs": d_tot,
                "d_tot_yr": d_tot * seg_dt,
                "d_mid_segs": d_mid,
                "d_mid_yr": d_mid * seg_dt,
                "d_dur_segs": d_dur,
                "d_dur_yr": d_dur * seg_dt,
                "abs_share_mid": abs(d_mid) / denom if denom > 0 else float("nan"),
                "abs_share_dur": abs(d_dur) / denom if denom > 0 else float("nan"),
                "delta_dur_m025_segs": t_25_r - t_25_0,
                "delta_dur_m025_yr": (t_25_r - t_25_0) * seg_dt,
                "delta_dur_m050_segs": t_50_r - t_50_0,
                "delta_dur_m050_yr": (t_50_r - t_50_0) * seg_dt,
                "delta_dur_m075_segs": t_75_r - t_75_0,
                "delta_dur_m075_yr": (t_75_r - t_75_0) * seg_dt,
                "delta_w10_minus_w05_m050_segs": t_50_1 - t_50_r,
                "delta_w10_minus_w05_m050_yr": (t_50_1 - t_50_r) * seg_dt,
            })
        dec_df = pd.DataFrame(dec_rows)
        dec_df.to_csv(os.path.join(DATA_DIR, "p2_1300_decomposition.csv"), index=False)
        print("\n=== DECOMPOSITION SUMMARY ===", flush=True)
        print(dec_df.to_string(index=False), flush=True)

    print(f"\n=== EVENTS ({out_prefix}) ===", flush=True)
    cols = ["arm", "cfg", "first_cross_edge", "first_3consec_edge", "n_returns",
            "first_cross_edge_phys", "delta_vs_base_segs", "guard_hits", "outer_end_deg"]
    print(df[cols].to_string(index=False), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["unit", "main", "switch", "summarize", "probe"], required=True)
    parser.add_argument("--settings", default="tol12,tol13,rk8_64k")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)

    compile_s10()
    cfg_list = [s.strip() for s in args.settings.split(",") if s.strip()]

    if args.mode == "unit":
        unit_check_p2(cal)
    elif args.mode == "main":
        run_long_matrix(PRIMARY_ARMS, cfg_list, cal, prefix="p2_1300", max_workers=args.workers)
    elif args.mode == "switch":
        run_switch_window(cal)
    elif args.mode == "summarize":
        summarize_matrix(PRIMARY_ARMS, cfg_list, cal, prefix="p2_1300", out_prefix="p2_1300")
    elif args.mode == "probe":
        probe_cfgs = [c for c in cfg_list if c in ("tol13", "rk8_64k")] or ["tol13", "rk8_64k"]
        run_long_matrix(PROBE_ARMS, probe_cfgs, cal, prefix="p2_probe", max_workers=args.workers)
        summarize_matrix(PROBE_ARMS, probe_cfgs, cal, prefix="p2_probe", out_prefix="p2_probe")


if __name__ == "__main__":
    main()
