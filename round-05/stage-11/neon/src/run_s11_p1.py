"""
Round 05 Stage 11 Part 1 (Neon Independent) — 403-Year Smooth-Ramp Gap & Two Numerical Discrepancies.

Implements frozen `preregistration_p1.{zh,en}.md`:
  - Reuses exact `canonical_s11.c` physics (bit-for-bit identical to Stage 10 `canonical_s10.c`, plus
    per-segment accepted/rejected step, guard, and homothety-kick telemetry).
  - Part 1A (3 arms): base, ramp025_m050 (0.50, 0.25), ramp050_m050 (0.50, 0.50).
  - Part 1B (3 arms): ramp050_m025 (0.25, 0.50), step_m025 (0.25, 0.00), ramp010_m050 (0.50, 0.10).
  - 7 numerical settings: tol12, tol13, tol14 (adaptive RKF7(8)) and rk8_64k, rk8_96k, rk8_128k, rk8_160k
    (fixed-step RK8), plus optional budgeted deeper refinement (`rk8_192k`, `tol145`) via `--mode refine`.
  - Records canonical & physical-velocity first crossing, centered 3-point median, first 3-consecutive,
    all returns, peak absolute departure, edge-1301 snapshot, per-setting divergence milestones (1, 10, 90 deg),
    and Stage 10 Section 4.1 erratum audit across all 42 archived Stage 10 trajectories.
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S11_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S11_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1_states")
REPO_ROOT = os.path.abspath(os.path.join(S11_DIR, "..", "..", ".."))

S7_PRE_DIR = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states")
S8_POST_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "data", "p2_states")
S8_SRC_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "src")
S10_DATA_DIR = os.path.join(REPO_ROOT, "round-05", "stage-10", "neon", "data")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

if S8_SRC_DIR not in sys.path:
    sys.path.insert(0, S8_SRC_DIR)

from run_s8_p2_strength_competition import _is_escaped_44, extract_full_elements  # noqa: E402

C_SRC_S11 = os.path.join(SRC_DIR, "canonical_s11.c")
SO_PATH_S11 = os.path.join(SRC_DIR, "libcanonical_s11.so")

SEG_1230 = 1230
SEG_START = 1300
N_TOTAL_SEGS = 1500
N_POST = N_TOTAL_SEGS - SEG_START  # 200

P1_ARMS: List[Tuple[str, float, float, float, str]] = [
    # (arm_name, dw10, m_seg, w_seg, group)
    ("base", 0.0, float("nan"), float("nan"), "1A_1B"),
    ("ramp025_m050", -1.0, 0.50, 0.25, "1A"),
    ("ramp050_m050", -1.0, 0.50, 0.50, "1A"),
    ("ramp050_m025", -1.0, 0.25, 0.50, "1B"),
    ("step_m025", -1.0, 0.25, 0.00, "1B"),
    ("ramp010_m050", -1.0, 0.50, 0.10, "1B"),
]

SETTINGS_S11: Dict[str, Tuple[float, float, int]] = {
    "tol12": (1e-12, 1e-14, 0),
    "tol13": (1e-13, 1e-15, 0),
    "tol14": (1e-14, 1e-16, 0),
    "tol145": (3e-15, 3e-17, 0),
    "rk8_64k": (0.0, 0.0, 64000),
    "rk8_96k": (0.0, 0.0, 96000),
    "rk8_128k": (0.0, 0.0, 128000),
    "rk8_160k": (0.0, 0.0, 160000),
    "rk8_192k": (0.0, 0.0, 192000),
}


def compile_s11() -> None:
    cmd = ["gcc", "-O3", "-march=native", "-Wall", "-Wextra", "-shared", "-fPIC", C_SRC_S11, "-lm", "-o", SO_PATH_S11]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    if res.stderr.strip():
        raise RuntimeError(f"Compiler warnings in canonical_s11.c:\n{res.stderr}")


def bind_s11() -> ctypes.CDLL:
    lib = ctypes.CDLL(SO_PATH_S11)
    lib.eval_point_s10.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s10.restype = None

    lib.run_segments_s10.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_segments_s10.restype = None

    lib.run_segments_s11.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_segments_s11.restype = None
    return lib


def load_p09_joined() -> Tuple[np.ndarray, np.ndarray, Dict[str, float]]:
    pre = np.load(os.path.join(S7_PRE_DIR, "pre1230_own_p09.npz"))
    post = np.load(os.path.join(S8_POST_DIR, "p2_p09_L20_w11_1000_tol13.npz"))
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    s_diff = float(np.max(np.abs(pre_s[SEG_1230] - post_s[0])))
    t_diff = float(abs(pre_t[SEG_1230] - post_t[0]))
    if s_diff > 1e-15 or t_diff > 1e-15:
        raise RuntimeError(f"Seam mismatch: s_diff={s_diff}, t_diff={t_diff}")
    full_s = np.concatenate([pre_s[:SEG_1230], post_s], axis=0)
    full_t = np.concatenate([pre_t[:SEG_1230], post_t], axis=0)
    return full_s, full_t, {"seam_state_diff": s_diff, "seam_time_diff": t_diff, "t_1300": float(full_t[SEG_START])}


def arm_ramp_times(t0: float, seg_dt: float, m: float, w: float) -> Tuple[float, float]:
    if not math.isfinite(m) or not math.isfinite(w):
        return t0, 0.0
    if w <= 0.0:
        return t0 + m * seg_dt, 0.0
    return t0 + (m - 0.5 * w) * seg_dt, w * seg_dt


def run_c_s11(
    y0: np.ndarray, t0: float, n_segs: int, seg_dt: float, tau_ab: float,
    rtol: float, atol: float, fixed_steps_seg: int, sub_per_seg: int,
    dw10: float, t_ramp_start: float, t_ramp_dur: float
) -> Dict[str, object]:
    lib = bind_s11()
    n_out = n_segs * sub_per_seg + 1
    out_s = np.empty((n_out, 16), dtype=np.float64)
    out_t = np.empty(n_out, dtype=np.float64)
    seg_acc = np.empty(n_segs, dtype=np.int64)
    seg_rej = np.empty(n_segs, dtype=np.int64)
    seg_gh = np.empty(n_segs, dtype=np.int64)
    hk = ctypes.c_int64(0)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)
    y0_c = np.ascontiguousarray(y0.reshape(16), dtype=np.float64)
    lib.run_segments_s11(
        y0_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        float(t0), int(n_segs), float(seg_dt), float(tau_ab),
        float(rtol), float(atol), 20,
        float(dw10), 0.0, 0.0,
        0.0, 11, 0.0,
        float(t_ramp_start), float(t_ramp_dur),
        int(fixed_steps_seg), int(sub_per_seg),
        out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        seg_acc.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        seg_rej.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        seg_gh.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(hk), ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )
    fg_hits = np.where(seg_gh > 0)[0]
    first_guard_seg = int(SEG_START + fg_hits[0] + 1) if len(fg_hits) > 0 else -1
    return {
        "states": out_s.reshape(n_out, 4, 4),
        "time": out_t,
        "seg_accept": seg_acc,
        "seg_reject": seg_rej,
        "seg_guards": seg_gh,
        "homothety_kicks": int(hk.value),
        "guard_hits": int(gh.value),
        "first_guard_seg": first_guard_seg,
        "n_accept": int(na.value),
        "n_reject": int(nr.value),
    }


def reconstruct_physical_states_s11(
    seg_states: np.ndarray, seg_times: np.ndarray, dw10: float, t_ramp_start: float, t_ramp_dur: float
) -> Tuple[np.ndarray, np.ndarray]:
    lib = bind_s11()
    phys_s = seg_states.copy()
    dv_norms = np.zeros(len(seg_times), dtype=np.float64)
    if dw10 == 0.0:
        return phys_s, dv_norms
    for i in range(len(seg_times)):
        ti = float(seg_times[i])
        if t_ramp_dur > 0.0:
            s = max(0.0, min(1.0, (ti - t_ramp_start) / t_ramp_dur))
            f_r = 0.5 * (1.0 - math.cos(math.pi * s))
        else:
            f_r = 1.0 if ti >= t_ramp_start - 1e-12 else 0.0
        dw_eff = f_r * dw10
        if dw_eff == 0.0:
            continue
        st = seg_states[i]
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        hmod = ctypes.c_double(0.0)
        grad = (ctypes.c_double * 4)()
        lib.eval_point_s10(
            qx, qy, px, py, a_b, lam_b, ti, 20,
            dw_eff, 0.0, 0.0, 0.0, 11, 0.0,
            ctypes.byref(hmod), grad,
        )
        phys_s[i, 3, 2] += float(grad[2])
        phys_s[i, 3, 3] += float(grad[3])
        dv_norms[i] = math.hypot(float(grad[2]), float(grad[3]))
    return phys_s, dv_norms


def score_outer_s11(
    hist_s: np.ndarray, hist_t: np.ndarray, post_s: np.ndarray, post_t: np.ndarray, start_edge: int
) -> Dict[str, object]:
    """Score outer angle 2(varpi_p - lam_out): first crossing, centered 3-pt median, 3-consec, returns, peak."""
    full_s = np.concatenate([hist_s[:start_edge], post_s], axis=0)
    full_t = np.concatenate([hist_t[:start_edge], post_t], axis=0)
    el = extract_full_elements(full_s)
    th_u = np.unwrap(el["theta_wrap"])
    ref_med = float(np.median(th_u[(full_t >= 6000.0) & (full_t <= 12000.0)]))
    dth = np.degrees(th_u - ref_med)

    m6k = full_t >= 6000.0
    above = m6k & (np.abs(dth) > 180.0)
    hits = np.where(above)[0]
    crossed = len(hits) > 0

    # Centered 3-point median strictly requiring 1 subsequent edge (valid indices 1..len-2)
    med3 = np.full_like(dth, np.nan)
    for j in range(1, len(dth) - 1):
        med3[j] = float(np.median(dth[j - 1:j + 2]))
    m_med3 = m6k & np.isfinite(med3) & (np.abs(med3) > 180.0)
    hits_med3 = np.where(m_med3)[0]
    first_med3 = int(hits_med3[0]) if len(hits_med3) > 0 else -1

    if crossed:
        k0 = int(hits[0])
        cdir = 1 if dth[k0] > 0.0 else -1
        first_3c = -1
        for idx in range(k0, len(above) - 2):
            if above[idx] and above[idx + 1] and above[idx + 2]:
                first_3c = idx
                break
        ret_edges = [int(idx) for idx in range(k0 + 1, len(above)) if (not above[idx]) and above[idx - 1]]
    else:
        k0, cdir, first_3c, ret_edges = -1, 0, -1, []

    dth_post = dth[start_edge:]
    pk_i = int(np.argmax(np.abs(dth_post)))
    return {
        "crossed": crossed,
        "first_cross_edge": k0,
        "first_cross_t_yr": float(full_t[k0]) if crossed else float("nan"),
        "cross_dir": cdir,
        "first_med3_edge": first_med3,
        "first_3consec_edge": first_3c,
        "n_returns": len(ret_edges),
        "return_edges": ret_edges,
        "peak_abs_dth_deg": float(abs(dth_post[pk_i])),
        "peak_abs_dth_edge": int(start_edge + pk_i),
        "outer_end_deg": float(dth[-1]),
        "dth_post": dth_post,
    }


def unit_check_s11(cal: Dict[str, float]) -> Dict[str, object]:
    """Verify seam, canonical_s11 == canonical_s10 bit-for-bit, exact step counts, zero extra contraction."""
    os.makedirs(DATA_DIR, exist_ok=True)
    full_s, full_t, seam = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    y0 = full_s[SEG_START].reshape(16).copy()
    t0 = float(full_t[SEG_START])

    # 1. Bit-for-bit equality run_segments_s11 vs run_segments_s10 on ramp025_m050 (rk8_64k & tol13)
    lib = bind_s11()
    trs, trd = arm_ramp_times(t0, seg_dt, 0.50, 0.25)
    s10_out = np.empty((4, 16), dtype=np.float64)
    t10_out = np.empty(4, dtype=np.float64)
    gh, na, nr = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)
    lib.run_segments_s10(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, 3, seg_dt, tau_ab, 0.0, 0.0, 20,
        -1.0, 0.0, 0.0, 0.0, 11, 0.0, trs, trd, 64000, 1,
        s10_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t10_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )
    r11_rk = run_c_s11(y0, t0, 3, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, -1.0, trs, trd)
    diff_s11_s10_rk = float(np.max(np.abs(r11_rk["states"] - s10_out.reshape(4, 4, 4))))

    # 2. Exact binary separation & homothety kick count across all 6 Part 1 arms on rk8_128k
    r_base = run_c_s11(y0, t0, 1, seg_dt, tau_ab, 0.0, 0.0, 128000, 1, 0.0, t0, 0.0)
    db_ref = math.hypot(r_base["states"][1, 1, 0] - r_base["states"][1, 0, 0],
                        r_base["states"][1, 1, 1] - r_base["states"][1, 0, 1])
    max_db_err = 0.0
    step_counts_ok = True
    hk_ok = True
    for name, dw10, m, w, _ in P1_ARMS:
        if name == "base":
            continue
        ts, td = arm_ramp_times(t0, seg_dt, m, w)
        rr = run_c_s11(y0, t0, 1, seg_dt, tau_ab, 0.0, 0.0, 128000, 1, dw10, ts, td)
        db = math.hypot(rr["states"][1, 1, 0] - rr["states"][1, 0, 0],
                        rr["states"][1, 1, 1] - rr["states"][1, 0, 1])
        max_db_err = max(max_db_err, abs(db - db_ref))
        if int(rr["seg_accept"][0]) != 128000:
            step_counts_ok = False
        if int(rr["homothety_kicks"]) != 2:
            hk_ok = False

    passed = bool(
        seam["seam_state_diff"] == 0.0
        and seam["seam_time_diff"] == 0.0
        and diff_s11_s10_rk == 0.0
        and max_db_err < 1e-14
        and step_counts_ok
        and hk_ok
    )
    res = {
        "seam_state_diff": seam["seam_state_diff"],
        "seam_time_diff": seam["seam_time_diff"],
        "t_1300": t0,
        "s11_vs_s10_3seg_rk8_64k_max_diff": diff_s11_s10_rk,
        "max_dbin_1301_err_rk8_128k_AU": max_db_err,
        "exact_128k_steps_all_arms": step_counts_ok,
        "exact_2_homothety_kicks_per_seg": hk_ok,
        "pass": passed,
    }
    with open(os.path.join(DATA_DIR, "p1_unit_check.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2), flush=True)
    if not passed:
        raise RuntimeError(f"Stage 11 Part 1 unit check FAILED: {res}")
    return res


def _run_one_p1_job(args: Tuple[str, float, float, float, str, str, float, float, int, float, float]) -> Dict[str, object]:
    arm_name, dw10, m_seg, w_seg, group, cfg_name, rtol, atol, fsteps, seg_dt, tau_ab = args
    os.makedirs(STATES_DIR, exist_ok=True)
    tag = f"p1_1300_{arm_name}_{cfg_name}"
    out_path = os.path.join(STATES_DIR, f"{tag}.npz")
    if os.path.exists(out_path):
        d = np.load(out_path)
        return {
            "tag": tag, "cached": True, "guard_hits": int(d["guard_hits"]),
            "n_accept": int(d["n_accept"]), "wall_sec": float(d["wall_sec"]),
        }

    full_s, full_t, _ = load_p09_joined()
    y0 = full_s[SEG_START].reshape(16).copy()
    t0 = float(full_t[SEG_START])
    trs, trd = arm_ramp_times(t0, seg_dt, m_seg, w_seg)

    t_st = time.perf_counter()
    res = run_c_s11(y0, t0, N_POST, seg_dt, tau_ab, rtol, atol, fsteps, 1, dw10, trs, trd)
    wall = time.perf_counter() - t_st

    np.savez_compressed(
        out_path,
        states=res["states"],
        time=res["time"],
        seg_accept=res["seg_accept"],
        seg_reject=res["seg_reject"],
        seg_guards=res["seg_guards"],
        homothety_kicks=res["homothety_kicks"],
        guard_hits=res["guard_hits"],
        first_guard_seg=res["first_guard_seg"],
        n_accept=res["n_accept"],
        n_reject=res["n_reject"],
        arm=arm_name,
        group=group,
        cfg=cfg_name,
        dw10=dw10,
        m_seg=m_seg,
        w_seg=w_seg,
        t_ramp_start=trs,
        t_ramp_dur=trd,
        rtol=rtol,
        atol=atol,
        fixed_steps_seg=fsteps,
        wall_sec=wall,
    )
    return {
        "tag": tag, "cached": False, "guard_hits": res["guard_hits"],
        "n_accept": res["n_accept"], "wall_sec": wall,
    }


def run_wave(arm_names: List[str], cfg_names: List[str], cal: Dict[str, float], workers: int = 4) -> None:
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    arm_map = {a[0]: a for a in P1_ARMS}
    jobs = []
    for cfg in cfg_names:
        rtol, atol, fsteps = SETTINGS_S11[cfg]
        for an in arm_names:
            arm_name, dw10, m_seg, w_seg, grp = arm_map[an]
            jobs.append((arm_name, dw10, m_seg, w_seg, grp, cfg, rtol, atol, fsteps, seg_dt, tau_ab))

    print(f"Launching {len(jobs)} Part 1 jobs (arms={arm_names}, cfgs={cfg_names}, workers={workers})...", flush=True)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_run_one_p1_job, j) for j in jobs]
        for f in as_completed(futs):
            r = f.result()
            st = "CACHED" if r["cached"] else f"{r['wall_sec']:.1f}s"
            print(f"  done {r['tag']:36s} | steps={r['n_accept']:10d} | guards={r['guard_hits']} | {st}", flush=True)
    print(f"Wave finished in {time.perf_counter() - t0:.1f}s.", flush=True)


def audit_s10_sec41() -> pd.DataFrame:
    """Independently re-audit all 30 Stage 10 Part 2 + 12 Stage 10 Part 1 trajectories for phys vs can outer angle."""
    full_s, full_t, _ = load_p09_joined()
    rows = []

    # Part 2 (30 primary 1300 runs)
    df2 = pd.read_csv(os.path.join(S10_DATA_DIR, "p2_1300_events.csv"))
    for _, r in df2.iterrows():
        p = os.path.join(S10_DATA_DIR, "p2_states", f"{r['tag']}.npz")
        d = np.load(p)
        st, tm = d["states"], d["time"]
        dw10 = float(d["dw10"])
        trs, trd = float(d["t_ramp_start"]), float(d["t_ramp_dur"])
        sc_c = score_outer_s11(full_s, full_t, st, tm, 1300)
        ps, _ = reconstruct_physical_states_s11(st, tm, dw10, trs, trd)
        sc_p = score_outer_s11(full_s, full_t, ps, tm, 1300)
        diff = np.abs(sc_p["dth_post"] - sc_c["dth_post"])
        imax = int(np.argmax(diff))
        rows.append({
            "suite": "S10_P2_1300",
            "tag": r["tag"],
            "first_cross_can": sc_c["first_cross_edge"],
            "first_cross_phys": sc_p["first_cross_edge"],
            "med3_can": sc_c["first_med3_edge"],
            "med3_phys": sc_p["first_med3_edge"],
            "c3_can": sc_c["first_3consec_edge"],
            "c3_phys": sc_p["first_3consec_edge"],
            "ret_can": sc_c["n_returns"],
            "ret_phys": sc_p["n_returns"],
            "any_event_change": bool(
                (sc_c["first_cross_edge"] != sc_p["first_cross_edge"])
                or (sc_c["first_med3_edge"] != sc_p["first_med3_edge"])
                or (sc_c["first_3consec_edge"] != sc_p["first_3consec_edge"])
                or (sc_c["n_returns"] != sc_p["n_returns"])
            ),
            "max_abs_dtheta_deg": float(diff[imax]),
            "max_diff_edge": int(1300 + imax),
            "diff_at_cross_deg": float(diff[sc_c["first_cross_edge"] - 1300]) if sc_c["crossed"] else float("nan"),
        })

    # Part 1 (12 1360 runs)
    df1 = pd.read_csv(os.path.join(S10_DATA_DIR, "p1_1360_events.csv"))
    for _, r in df1.iterrows():
        p = os.path.join(S10_DATA_DIR, "p1_states", f"{r['tag']}.npz")
        d = np.load(p)
        st, tm = d["states"], d["time"]
        dw10 = 0.0 if r["arm"] == "base" else -1.0
        trs = float(tm[0])
        trd = float(tm[1] - tm[0]) if dw10 != 0.0 else 0.0
        sc_c = score_outer_s11(full_s, full_t, st, tm, 1360)
        ps, _ = reconstruct_physical_states_s11(st, tm, dw10, trs, trd)
        sc_p = score_outer_s11(full_s, full_t, ps, tm, 1360)
        diff = np.abs(sc_p["dth_post"] - sc_c["dth_post"])
        imax = int(np.argmax(diff))
        rows.append({
            "suite": "S10_P1_1360",
            "tag": r["tag"],
            "first_cross_can": sc_c["first_cross_edge"],
            "first_cross_phys": sc_p["first_cross_edge"],
            "med3_can": sc_c["first_med3_edge"],
            "med3_phys": sc_p["first_med3_edge"],
            "c3_can": sc_c["first_3consec_edge"],
            "c3_phys": sc_p["first_3consec_edge"],
            "ret_can": sc_c["n_returns"],
            "ret_phys": sc_p["n_returns"],
            "any_event_change": bool(
                (sc_c["first_cross_edge"] != sc_p["first_cross_edge"])
                or (sc_c["first_med3_edge"] != sc_p["first_med3_edge"])
                or (sc_c["first_3consec_edge"] != sc_p["first_3consec_edge"])
                or (sc_c["n_returns"] != sc_p["n_returns"])
            ),
            "max_abs_dtheta_deg": float(diff[imax]),
            "max_diff_edge": int(1360 + imax),
            "diff_at_cross_deg": float(diff[sc_c["first_cross_edge"] - 1360]) if sc_c["crossed"] else float("nan"),
        })

    adf = pd.DataFrame(rows)
    adf.to_csv(os.path.join(DATA_DIR, "p1_s10_sec41_erratum_audit.csv"), index=False)
    for suite in ("S10_P2_1300", "S10_P1_1360"):
        sub = adf[adf["suite"] == suite]
        print(
            f"  Audit {suite}: n={len(sub)}, max_diff={sub['max_abs_dtheta_deg'].max():.6f} deg "
            f"(at {sub.loc[sub['max_abs_dtheta_deg'].idxmax(), 'tag']}), any_event_change={int(sub['any_event_change'].sum())}",
            flush=True,
        )
    return adf


def summarize_p1(cfg_names: List[str], cal: Dict[str, float]) -> None:
    full_s, full_t, _ = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)

    ev_rows = []
    edge1301_rows = []
    dth_cache: Dict[Tuple[str, str], np.ndarray] = {}
    st_cache: Dict[Tuple[str, str], np.ndarray] = {}

    for cfg in cfg_names:
        for arm_name, dw10, m_seg, w_seg, grp in P1_ARMS:
            tag = f"p1_1300_{arm_name}_{cfg}"
            p = os.path.join(STATES_DIR, f"{tag}.npz")
            if not os.path.exists(p):
                continue
            d = np.load(p)
            st, tm = d["states"], d["time"]
            gh, fg = int(d["guard_hits"]), int(d["first_guard_seg"])
            trs, trd = float(d["t_ramp_start"]), float(d["t_ramp_dur"])
            valid_end = (fg - 1) if (gh > 0 and fg > SEG_START) else N_TOTAL_SEGS
            n_val = valid_end - SEG_START + 1
            st_v, t_v = st[:n_val], tm[:n_val]

            sc_c = score_outer_s11(full_s, full_t, st_v, t_v, SEG_START)
            ps, dv = reconstruct_physical_states_s11(st_v, t_v, dw10, trs, trd)
            sc_p = score_outer_s11(full_s, full_t, ps, t_v, SEG_START)

            esc_edge = -1
            for k_i in range(len(st_v)):
                if _is_escaped_44(st_v[k_i]):
                    esc_edge = SEG_START + k_i
                    break

            dth_cache[(arm_name, cfg)] = sc_c["dth_post"]
            st_cache[(arm_name, cfg)] = st_v

            # Edge 1301 orbital elements & inner angles
            el1 = extract_full_elements(st_v[1:2])
            lam_b1, lam_p1, vp1 = float(el1["lam_b"][0]), float(el1["lam_p"][0]), float(el1["varpi_p"][0])
            psi10_1 = math.degrees(math.atan2(math.sin(10 * lam_p1 - 2 * lam_b1 - 8 * vp1),
                                              math.cos(10 * lam_p1 - 2 * lam_b1 - 8 * vp1)))
            psi11_1 = math.degrees(math.atan2(math.sin(11 * lam_p1 - 2 * lam_b1 - 9 * vp1),
                                              math.cos(11 * lam_p1 - 2 * lam_b1 - 9 * vp1)))
            edge1301_rows.append({
                "arm": arm_name, "cfg": cfg, "m_seg": m_seg, "w_seg": w_seg,
                "a_1301_AU": float(el1["a_p"][0]), "e_1301": float(el1["e_p"][0]),
                "d_bin_1301_AU": float(el1["d_bin"][0]),
                "varpi_1301_deg": math.degrees(vp1), "lam_p_1301_deg": math.degrees(lam_p1),
                "dth_can_1301_deg": float(sc_c["dth_post"][1]),
                "dth_phys_1301_deg": float(sc_p["dth_post"][1]),
                "psi10_1301_deg": psi10_1, "psi11_1301_deg": psi11_1,
            })

            ev_rows.append({
                "tag": tag, "group": grp, "arm": arm_name, "cfg": cfg,
                "m_seg": m_seg, "w_seg": w_seg,
                "valid_end_seg": valid_end, "first_guard_seg": fg, "guard_hits": gh,
                "escaped": esc_edge >= 0, "escape_edge": esc_edge,
                "crossed_can": sc_c["crossed"],
                "first_cross_edge": sc_c["first_cross_edge"],
                "first_cross_t_yr": sc_c["first_cross_t_yr"],
                "cross_dir": sc_c["cross_dir"],
                "first_med3_edge": sc_c["first_med3_edge"],
                "first_3consec_edge": sc_c["first_3consec_edge"],
                "n_returns": sc_c["n_returns"],
                "return_edges": json.dumps(sc_c["return_edges"]),
                "peak_abs_dth_deg": sc_c["peak_abs_dth_deg"],
                "peak_abs_dth_edge": sc_c["peak_abs_dth_edge"],
                "outer_end_deg": sc_c["outer_end_deg"],
                "first_cross_edge_phys": sc_p["first_cross_edge"],
                "first_med3_edge_phys": sc_p["first_med3_edge"],
                "first_3consec_edge_phys": sc_p["first_3consec_edge"],
                "max_abs_dtheta_phys_minus_can_deg": float(np.max(np.abs(sc_p["dth_post"] - sc_c["dth_post"]))),
                "total_accept_steps": int(d["n_accept"]),
                "total_reject_steps": int(d["n_reject"]),
                "homothety_kicks": int(d["homothety_kicks"]),
                "wall_sec": float(d["wall_sec"]),
            })

    df = pd.DataFrame(ev_rows)
    base_map = df[df["arm"] == "base"].set_index("cfg")["first_cross_edge"].to_dict()
    df["base_edge_same_cfg"] = df["cfg"].map(base_map)
    df["delta_vs_base_segs"] = np.where(df["crossed_can"], df["first_cross_edge"] - df["base_edge_same_cfg"], np.nan)
    df["delta_vs_base_yr"] = df["delta_vs_base_segs"] * seg_dt
    df.to_csv(os.path.join(DATA_DIR, "p1_events.csv"), index=False)
    pd.DataFrame(edge1301_rows).to_csv(os.path.join(DATA_DIR, "p1_edge1301_snapshot.csv"), index=False)

    # Part 1A 403-yr smooth-pair summary
    p1a_rows = []
    for cfg in cfg_names:
        sub = df[df["cfg"] == cfg].set_index("arm")
        if not {"base", "ramp025_m050", "ramp050_m050"}.issubset(sub.index):
            continue
        tb = int(sub.loc["base", "first_cross_edge"])
        tq = int(sub.loc["ramp025_m050", "first_cross_edge"])
        th = int(sub.loc["ramp050_m050", "first_cross_edge"])
        gap = (th - tq) if (th > 0 and tq > 0) else -999
        p1a_rows.append({
            "cfg": cfg, "T_quarter_025": tq, "T_base": tb, "T_half_050": th,
            "quarter_lt_base": bool(tq > 0 and tb > 0 and tq < tb),
            "half_gt_base": bool(th > 0 and tb > 0 and th > tb),
            "gap_half_minus_quarter_segs": gap,
            "gap_half_minus_quarter_yr": gap * seg_dt if gap != -999 else float("nan"),
            "within_26_pm_1": bool(25 <= gap <= 27),
            "med3_quarter": int(sub.loc["ramp025_m050", "first_med3_edge"]),
            "med3_base": int(sub.loc["base", "first_med3_edge"]),
            "med3_half": int(sub.loc["ramp050_m050", "first_med3_edge"]),
        })
    p1a_df = pd.DataFrame(p1a_rows)
    p1a_df.to_csv(os.path.join(DATA_DIR, "p1a_smooth_pair_summary.csv"), index=False)

    # Pairwise divergence table vs highest fixed-step (rk8_160k) and highest adaptive (tol14)
    div_rows = []
    for arm_name, _, _, _, _ in P1_ARMS:
        for ref_cfg in ("rk8_160k", "tol14"):
            if (arm_name, ref_cfg) not in dth_cache:
                continue
            d_ref = dth_cache[(arm_name, ref_cfg)]
            s_ref = st_cache[(arm_name, ref_cfg)]
            for cfg in cfg_names:
                if cfg == ref_cfg or (arm_name, cfg) not in dth_cache:
                    continue
                d_c = dth_cache[(arm_name, cfg)]
                s_c = st_cache[(arm_name, cfg)]
                n = min(len(d_ref), len(d_c))
                ad = np.abs(d_c[:n] - d_ref[:n])
                sd = np.linalg.norm((s_c[:n] - s_ref[:n]).reshape(n, 16), axis=1)

                def _first_gt(thr: float) -> int:
                    h = np.where(ad > thr)[0]
                    return int(SEG_START + h[0]) if len(h) > 0 else -1

                div_rows.append({
                    "arm": arm_name, "cfg": cfg, "ref_cfg": ref_cfg,
                    "dth_1301_deg": float(ad[1]), "dstate_1301": float(sd[1]),
                    "dth_1303_deg": float(ad[3]), "dstate_1303": float(sd[3]),
                    "dth_1350_deg": float(ad[50]), "dstate_1350": float(sd[50]),
                    "dth_1380_deg": float(ad[80]), "dstate_1380": float(sd[80]),
                    "first_gt_1deg_edge": _first_gt(1.0),
                    "first_gt_10deg_edge": _first_gt(10.0),
                    "first_gt_90deg_edge": _first_gt(90.0),
                    "max_dth_deg": float(np.max(ad)),
                })
    pd.DataFrame(div_rows).to_csv(os.path.join(DATA_DIR, "p1_divergence_table.csv"), index=False)

    print("\n=== PART 1A: 403-YEAR SMOOTH PAIR ===")
    print(p1a_df.to_string(index=False))
    print("\n=== PART 1 ALL EVENTS ===")
    cols = ["arm", "cfg", "first_cross_edge", "first_med3_edge", "first_3consec_edge",
            "n_returns", "peak_abs_dth_deg", "outer_end_deg", "first_cross_edge_phys", "total_accept_steps", "guard_hits"]
    print(df[cols].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["unit", "run", "summarize", "audit_s10"], required=True)
    parser.add_argument("--arms", default="all")
    parser.add_argument("--settings", default="tol12,tol13,tol14,rk8_64k,rk8_96k,rk8_128k,rk8_160k")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    compile_s11()

    all_arms = [a[0] for a in P1_ARMS]
    arm_list = all_arms if args.arms == "all" else [s.strip() for s in args.arms.split(",") if s.strip()]
    cfg_list = [s.strip() for s in args.settings.split(",") if s.strip()]

    if args.mode == "unit":
        unit_check_s11(cal)
    elif args.mode == "run":
        run_wave(arm_list, cfg_list, cal, workers=args.workers)
    elif args.mode == "summarize":
        summarize_p1(cfg_list, cal)
    elif args.mode == "audit_s10":
        audit_s10_sec41()


if __name__ == "__main__":
    main()
