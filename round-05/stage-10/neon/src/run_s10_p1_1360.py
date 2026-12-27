"""
Round 05 Stage 10 (Part 1, Neon Strictly Blinded Independent Replication) — Edge 1360 Half-Cosine Fade Counterexample.

Implements frozen `preregistration_p1_1360.{zh,en}.md`:
  - Inputs: V1 Phase 9 only, joined Stage 7 `pre1230_own_p09.npz` + Stage 8 `p2_p09_L20_w11_1000_tol13.npz` (`states[130]` = edge 1360).
  - Arms: `base` (unmodified) and `no10_ramp1` (half-cosine fade of 10:2 over [1360, 1361], retaining 11:2 and 12:2 at L = 20).
  - Same-integration dense runs (`sub = 16,000` pts/seg, dt = 0.3538 days) across 3 settings (`tol12_s16k`, `tol13_s16k`, `rk8_64k_s16k`)
    + coarse `sub = 1` references (`tol12_s1`, `tol13_s1`, `rk8_64k_s1`) to cleanly separate reintegration path drift from fixed-trajectory cadence/offset sensitivity.
  - Strict active-pair rule: pair (k, k+1) is inactive (`N/A`) whenever either retained fraction w_k(t) == 0 or w_{k+1}(t) == 0.
  - Separate reporting for strictly preceding `[1360, seg_loss-1]`, including crossing segment `[1360, seg_loss]`, and crossing segment alone `[seg_loss-1, seg_loss]`.
  - Independent 2D direct potential projection (`512x256`) verification at every active pair's peak-S state.
"""

from __future__ import annotations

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
S10_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S10_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1_states")
REPO_ROOT = os.path.abspath(os.path.join(S10_DIR, "..", "..", ".."))

S7_PRE_DIR = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states")
S8_POST_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "data", "p2_states")
S8_SRC_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "src")
S9_SRC_DIR = os.path.join(REPO_ROOT, "round-05", "stage-9", "neon", "src")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

for d_add in (S8_SRC_DIR, S9_SRC_DIR):
    if d_add not in sys.path:
        sys.path.insert(0, d_add)

from run_s8_p1a_amplitude import direct_potential_projection  # noqa: E402
from run_s8_p2_strength_competition import _is_escaped_44, extract_full_elements  # noqa: E402
from run_s9_p2_timing_overlap import bind_s9, compile_s9  # noqa: E402

C_SRC_S10 = os.path.join(SRC_DIR, "canonical_s10.c")
SO_PATH_S10 = os.path.join(SRC_DIR, "libcanonical_s10.so")

SEG_1230 = 1230
SEG_START = 1360
N_TOTAL_SEGS = 1500
N_POST = N_TOTAL_SEGS - SEG_START  # 140


def compile_s10() -> None:
    cmd = ["gcc", "-O3", "-march=native", "-Wall", "-Wextra", "-shared", "-fPIC", C_SRC_S10, "-lm", "-o", SO_PATH_S10]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    if res.stderr.strip():
        raise RuntimeError(f"Compiler warnings in canonical_s10.c:\n{res.stderr}")


def bind_s10() -> ctypes.CDLL:
    lib = ctypes.CDLL(SO_PATH_S10)
    lib.eval_point_s10.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s10.restype = None

    lib.eval_amp_s10.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double]
    lib.eval_amp_s10.restype = ctypes.c_double

    lib.eval_widths_batch_s10.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_widths_batch_s10.restype = None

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
    return full_s, full_t, {"seam_state_diff": s_diff, "seam_time_diff": t_diff, "t_1360": float(full_t[SEG_START])}


def unit_check_s10(cal: Dict[str, float]) -> Dict[str, object]:
    """Verify canonical_s10 matches canonical_s9 bit-for-bit on 1360 ramp1 and batch widths match scalar eval_amp."""
    compile_s9()
    lib9 = bind_s9()
    lib10 = bind_s10()
    full_s, full_t, _ = load_p09_joined()
    y0 = full_s[SEG_START].reshape(16).copy()
    t0 = float(full_t[SEG_START])
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])

    s9_o = np.empty((4, 16), dtype=np.float64); t9_o = np.empty(4, dtype=np.float64)
    s10_o = np.empty((4, 16), dtype=np.float64); t10_o = np.empty(4, dtype=np.float64)
    g9, a9, r9 = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)
    g10, a10, r10 = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)

    lib9.run_segments_s9(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, 3, seg_dt, tau_ab, 1e-13, 1e-15, 20,
        -1.0, 0.0, 0.0, 0.0, 11, 0.0, t0, seg_dt, 0, 1,
        s9_o.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t9_o.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(g9), ctypes.byref(a9), ctypes.byref(r9),
    )
    lib10.run_segments_s10(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, 3, seg_dt, tau_ab, 1e-13, 1e-15, 20,
        -1.0, 0.0, 0.0, 0.0, 11, 0.0, t0, seg_dt, 0, 1,
        s10_o.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t10_o.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(g10), ctypes.byref(a10), ctypes.byref(r10),
    )
    ramp_diff = float(np.max(np.abs(s10_o - s9_o)))

    # Batch width vs scalar check
    es = np.array([0.10, 0.25, 0.35, 0.45], dtype=np.float64)
    als = np.array([0.15, 0.16, 0.17, 0.14], dtype=np.float64)
    h10 = np.empty(4); h11 = np.empty(4); h12 = np.empty(4)
    lib10.eval_widths_batch_s10(
        4, es.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        als.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 20,
        h10.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        h11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        h12.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    w_err = 0.0
    for i in range(4):
        for k, arr in ((10, h10), (11, h11), (12, h12)):
            ref = math.sqrt((16.0 / 3.0) * abs(float(lib10.eval_amp_s10(k, 20, float(es[i]), float(als[i])))))
            w_err = max(w_err, abs(arr[i] - ref) / max(ref, 1e-30))

    res = {
        "s10_vs_s9_1360_ramp1_max_diff": ramp_diff,
        "batch_vs_scalar_width_rel_err": w_err,
        "pass": bool(ramp_diff == 0.0 and w_err < 1e-14),
    }
    with open(os.path.join(DATA_DIR, "p1_unit_check.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"  Unit check canonical_s10: ramp_diff={ramp_diff:.3e}, width_rel_err={w_err:.3e}, pass={res['pass']}", flush=True)
    if not res["pass"]:
        raise RuntimeError(f"canonical_s10 unit check failed: {res}")
    return res


def reconstruct_physical_states(
    seg_states: np.ndarray, seg_times: np.ndarray, dw10: float, t_ramp_start: float, t_ramp_dur: float
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute physical-velocity state array (v_phys = p + dH_mod/dp) at every post-1360 segment edge."""
    lib = bind_s10()
    phys_s = seg_states.copy()
    dv_norms = np.zeros(len(seg_times), dtype=np.float64)
    for i in range(len(seg_times)):
        ti = float(seg_times[i])
        if dw10 == 0.0:
            continue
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


def score_outer_full(hist_s: np.ndarray, hist_t: np.ndarray, post_s: np.ndarray, post_t: np.ndarray, start_edge: int) -> Dict[str, object]:
    """Score outer angle 2(varpi_p - lam_out): first crossing, direction, first 3-consecutive, all returns, endpoint."""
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
    if crossed:
        k0 = int(hits[0])
        cdir = 1 if dth[k0] > 0.0 else -1
        # First of 3 consecutive edges with |dth| > 180
        first_3c = -1
        for idx in range(k0, len(above) - 2):
            if above[idx] and above[idx + 1] and above[idx + 2]:
                first_3c = idx
                break
        # All return edges (edge where |dth| drops back <= 180 after being > 180)
        ret_edges = [int(idx) for idx in range(k0 + 1, len(above)) if (not above[idx]) and above[idx - 1]]
    else:
        k0, cdir, first_3c, ret_edges = -1, 0, -1, []

    return {
        "crossed": crossed,
        "first_cross_edge": k0,
        "first_cross_t_yr": float(full_t[k0]) if crossed else float("nan"),
        "cross_dir": cdir,
        "first_3consec_edge": first_3c,
        "first_3consec_t_yr": float(full_t[first_3c]) if first_3c >= 0 else float("nan"),
        "n_returns": len(ret_edges),
        "return_edges": ret_edges,
        "outer_end_deg": float(dth[-1]),
        "dth_post": dth[start_edge:],
    }


def _longest_true_days(mask: np.ndarray, dt_yr: float) -> float:
    if len(mask) == 0 or not np.any(mask):
        return 0.0
    padded = np.concatenate(([False], mask, [False]))
    diff = np.diff(padded.astype(np.int8))
    st = np.where(diff == 1)[0]
    en = np.where(diff == -1)[0]
    return int(np.max(en - st)) * dt_yr * 365.25


def _centered_ma_range_deg(psi_u: np.ndarray, dt_yr: float, win_yr: float = 0.5) -> float:
    w = max(1, int(round(win_yr / dt_yr)))
    if w >= len(psi_u):
        return math.degrees(float(np.ptp(psi_u)))
    cs = np.cumsum(np.insert(psi_u, 0, 0.0))
    sm = (cs[w:] - cs[:-w]) / float(w)
    return math.degrees(float(np.ptp(sm)))


def _eval_pair_window(
    t_arr: np.ndarray, a_arr: np.ndarray, e_arr: np.ndarray, db_arr: np.ndarray,
    hw_k: np.ndarray, hw_kp1: np.ndarray, w_k: np.ndarray, w_kp1: np.ndarray,
    k: int, dt_yr: float, t_hi: float, t_lo: float, t0_1360: float, seg_dt: float
) -> Dict[str, object]:
    """Compute strict active-pair overlap S and simultaneous occupancy on [t_lo, t_hi]."""
    m_win = (t_arr >= t_lo - 1e-12) & (t_arr <= t_hi + 1e-12)
    # Pair is ACTIVE strictly where BOTH retained fractions > 0
    m_act = m_win & (w_k > 0.0) & (w_kp1 > 0.0)
    n_act = int(np.sum(m_act))
    if n_act == 0:
        return {
            "active": False, "n_active_samples": 0, "active_dur_yr": 0.0,
            "S_peak": float("nan"), "t_S_peak_yr": float("nan"), "seg_S_peak": float("nan"),
            "e_at_peak": float("nan"), "alpha_at_peak": float("nan"), "w_k_at_peak": float("nan"),
            "n_S_gt1": 0, "dur_S_gt1_days": 0.0, "longest_S_gt1_days": 0.0,
            "joint_occ_samples": 0, "joint_occ_days": 0.0,
        }

    t_s = t_arr[m_act]
    a_s = a_arr[m_act]
    e_s = e_arr[m_act]
    db_s = db_arr[m_act]
    da_k = np.sqrt(w_k[m_act]) * hw_k[m_act] * a_s
    da_kp1 = np.sqrt(w_kp1[m_act]) * hw_kp1[m_act] * a_s
    ak_c = db_s * ((k / 2.0) ** (2.0 / 3.0))
    akp1_c = db_s * (((k + 1) / 2.0) ** (2.0 / 3.0))
    S = (da_k + da_kp1) / np.abs(akp1_c - ak_c)

    ipk = int(np.argmax(S))
    gt1 = S > 1.0
    occ = (np.abs(a_s - ak_c) <= da_k) & (np.abs(a_s - akp1_c) <= da_kp1)
    # Active span in years (inclusive endpoints -> (n-1)*dt for contiguous, or n*dt)
    act_yr = max(0.0, (n_act - 1) * dt_yr)

    return {
        "active": True,
        "n_active_samples": n_act,
        "active_dur_yr": act_yr,
        "S_peak": float(S[ipk]),
        "t_S_peak_yr": float(t_s[ipk]),
        "seg_S_peak": SEG_START + (float(t_s[ipk]) - t0_1360) / seg_dt,
        "e_at_peak": float(e_s[ipk]),
        "alpha_at_peak": float(db_s[ipk] / (2.0 * a_s[ipk])),
        "w_k_at_peak": float(w_k[m_act][ipk]),
        "n_S_gt1": int(np.sum(gt1)),
        "dur_S_gt1_days": float(np.sum(gt1)) * dt_yr * 365.25,
        "longest_S_gt1_days": _longest_true_days(gt1, dt_yr),
        "joint_occ_samples": int(np.sum(occ)),
        "joint_occ_days": float(np.sum(occ)) * dt_yr * 365.25,
    }


def _worker_run_1360(job: Dict[str, object]) -> Dict[str, object]:
    t0_w = time.perf_counter()
    arm = str(job["arm"])
    cfg_name = str(job["cfg_name"])
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    fixed_steps = int(job["fixed_steps"])
    sub = int(job["sub"])
    dw10 = float(job["dw10"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])

    full_s, full_t, _ = load_p09_joined()
    y_cur = full_s[SEG_START].reshape(16).copy()
    t0 = float(full_t[SEG_START])
    t_ramp_start = t0 if arm == "no10_ramp1" else 0.0
    t_ramp_dur = seg_dt if arm == "no10_ramp1" else 0.0

    lib = bind_s10()
    seg_states = [y_cur.reshape(4, 4).copy()]
    seg_times = [t0]
    out_s = np.empty((sub + 1, 16), dtype=np.float64)
    out_t = np.empty(sub + 1, dtype=np.float64)
    gh = ctypes.c_int64(0); na = ctypes.c_int64(0); nr = ctypes.c_int64(0)
    tot_gh = 0; tot_na = 0; tot_nr = 0
    first_guard_seg = -1
    guard_reason = "none"

    # For dense runs (sub > 1), retain per-segment within-segment elements through crossing segment
    # (actually store up to edge 1430 or first crossing + 2 segs to keep memory crisp, while continuing edge integration to 1500!)
    keep_dense_max_segs = 75 if sub > 1 else 0  # covers 1360..1435 comfortably past 1416
    d_t_list, d_a_list, d_e_list, d_db_list = [], [], [], []
    d_psi10_list, d_psi11_list, d_psi12_list = [], [], []

    for s in range(N_POST):
        t_seg0 = t0 + seg_dt * float(s)
        cur_sub = sub if s < keep_dense_max_segs else 1
        lib.run_segments_s10(
            y_cur.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            t_seg0, 1, seg_dt, tau_ab, rtol, atol, 20,
            dw10, 0.0, 0.0, 0.0, 11, 0.0,
            t_ramp_start, t_ramp_dur,
            fixed_steps, cur_sub,
            out_s[: cur_sub + 1].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t[: cur_sub + 1].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
        )
        tot_gh += int(gh.value); tot_na += int(na.value); tot_nr += int(nr.value)
        st_end = out_s[cur_sub].reshape(4, 4)
        esc = _is_escaped_44(st_end)
        if int(gh.value) > 0 or esc:
            first_guard_seg = SEG_START + s + 1
            guard_reason = "domain_exit_and_escape" if (int(gh.value) > 0 and esc) else ("domain_exit_e_ge_0p50" if int(gh.value) > 0 else "physical_escape")
            break
        if cur_sub > 1:
            sl = slice(0, cur_sub) if s < keep_dense_max_segs - 1 else slice(0, cur_sub + 1)
            el_s = extract_full_elements(out_s[sl].reshape(-1, 4, 4))
            d_t_list.append(out_t[sl].copy())
            d_a_list.append(el_s["a_p"])
            d_e_list.append(el_s["e_p"])
            d_db_list.append(el_s["d_bin"])
            d_psi10_list.append(el_s["psi"][10])
            d_psi11_list.append(el_s["psi"][11])
            d_psi12_list.append(el_s["psi"][12])
        seg_states.append(st_end.copy())
        seg_times.append(float(out_t[cur_sub]))
        y_cur = out_s[cur_sub].copy()

    seg_states_arr = np.asarray(seg_states, dtype=np.float64)
    seg_times_arr = np.asarray(seg_times, dtype=np.float64)

    # Outer angle scoring: canonical momentum AND physical velocity
    out_can = score_outer_full(full_s, full_t, seg_states_arr, seg_times_arr, SEG_START)
    phys_seg_s, dv_norms = reconstruct_physical_states(seg_states_arr, seg_times_arr, dw10, t_ramp_start, t_ramp_dur)
    out_phys = score_outer_full(full_s, full_t, phys_seg_s, seg_times_arr, SEG_START)
    max_dth_phys = float(np.max(np.abs(out_phys["dth_post"] - out_can["dth_post"])))

    # Save raw edge states
    tag = f"p1_1360_{arm}_{cfg_name}"
    np.savez_compressed(
        os.path.join(STATES_DIR, f"{tag}.npz"),
        seg_states=seg_states_arr, seg_times=seg_times_arr,
        phys_seg_states=phys_seg_s, dv_norms=dv_norms,
        arm=arm, cfg_name=cfg_name, sub=sub,
        guard_hits=tot_gh, first_guard_seg=first_guard_seg, guard_reason=guard_reason,
    )

    edge_rec = {
        "tag": tag, "arm": arm, "cfg_name": cfg_name, "sub": sub,
        "valid_end_seg": SEG_START + len(seg_times_arr) - 1,
        "first_guard_seg": first_guard_seg, "guard_reason": guard_reason, "guard_hits": tot_gh,
        "crossed_can": out_can["crossed"], "first_cross_edge": out_can["first_cross_edge"],
        "first_cross_t_yr": out_can["first_cross_t_yr"], "cross_dir": out_can["cross_dir"],
        "first_3consec_edge": out_can["first_3consec_edge"], "n_returns": out_can["n_returns"],
        "return_edges": json.dumps(out_can["return_edges"]),
        "outer_end_deg": out_can["outer_end_deg"],
        "first_cross_edge_phys": out_phys["first_cross_edge"],
        "first_3consec_edge_phys": out_phys["first_3consec_edge"],
        "max_abs_dtheta_phys_minus_can_deg": max_dth_phys,
        "max_dv_edge_au_yr": float(np.max(dv_norms)),
        "wall_sec": time.perf_counter() - t0_w,
    }

    overlap_rows: List[Dict[str, object]] = []
    cadence_rows: List[Dict[str, object]] = []
    slow_rows: List[Dict[str, object]] = []
    peak_verify_rows: List[Dict[str, object]] = []

    if sub > 1 and out_can["crossed"]:
        seg_loss = int(out_can["first_cross_edge"])
        t_loss = float(seg_times_arr[seg_loss - SEG_START])
        t_prev_loss = float(seg_times_arr[seg_loss - 1 - SEG_START])

        t_d = np.concatenate(d_t_list)
        a_d = np.concatenate(d_a_list)
        e_d = np.concatenate(d_e_list)
        db_d = np.concatenate(d_db_list)
        al_d = db_d / (2.0 * np.maximum(a_d, 1e-12))
        dt_d = seg_dt / float(sub)

        # Keep up to t_loss (+ small guard)
        m_keep = t_d <= t_loss + 1e-10
        t_d, a_d, e_d, db_d, al_d = t_d[m_keep], a_d[m_keep], e_d[m_keep], db_d[m_keep], al_d[m_keep]
        n_d = len(t_d)

        # Exact C vectorized L=20 bare half-widths
        hw10 = np.empty(n_d, dtype=np.float64)
        hw11 = np.empty(n_d, dtype=np.float64)
        hw12 = np.empty(n_d, dtype=np.float64)
        lib.eval_widths_batch_s10(
            n_d, e_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            al_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 20,
            hw10.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            hw11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            hw12.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )

        # Retained weights w_10(t), w_11=1, w_12=1
        if arm == "no10_ramp1":
            u_r = np.clip((t_d - t0) / seg_dt, 0.0, 1.0)
            w10_d = 0.5 * (1.0 + np.cos(math.pi * u_r))
            w10_d[t_d >= t0 + seg_dt - 1e-12] = 0.0  # strictly 0 once fade completes at 1361
        else:
            w10_d = np.ones(n_d, dtype=np.float64)
        w11_d = np.ones(n_d, dtype=np.float64)
        w12_d = np.ones(n_d, dtype=np.float64)

        # Save compact plotting trace (~2,000 pts across [1360, seg_loss])
        ak10 = db_d * (5.0 ** (2.0 / 3.0))
        ak11 = db_d * (5.5 ** (2.0 / 3.0))
        ak12 = db_d * (6.0 ** (2.0 / 3.0))
        S1011_act = np.where(w10_d > 0.0, (np.sqrt(w10_d) * hw10 + hw11) * a_d / np.abs(ak11 - ak10), np.nan)
        S1112_act = (hw11 + hw12) * a_d / np.abs(ak12 - ak11)
        pstep = max(1, n_d // 2000)
        np.savez_compressed(
            os.path.join(STATES_DIR, f"trace_{tag}.npz"),
            t=t_d[::pstep], a=a_d[::pstep], e=e_d[::pstep],
            w10=w10_d[::pstep], S1011_act=S1011_act[::pstep], S1112_act=S1112_act[::pstep],
            t_prev_loss=t_prev_loss, t_loss=t_loss, seg_loss=seg_loss,
        )

        # Evaluate strict preceding [1360, seg_loss-1], including crossing [1360, seg_loss], and crossing segment [seg_loss-1, seg_loss]
        win_defs = [
            ("strict_pre", t0, t_prev_loss),
            ("incl_cross", t0, t_loss),
            ("cross_seg_only", t_prev_loss, t_loss),
        ]
        for pair_name, k, hwk, hwkp1, wk, wkp1 in (
            ("10_11", 10, hw10, hw11, w10_d, w11_d),
            ("11_12", 11, hw11, hw12, w11_d, w12_d),
        ):
            for wname, tlo, thi in win_defs:
                rec = _eval_pair_window(t_d, a_d, e_d, db_d, hwk, hwkp1, wk, wkp1, k, dt_d, thi, tlo, t0, seg_dt)
                rec.update({"arm": arm, "cfg_name": cfg_name, "pair": pair_name, "window": wname, "seg_loss": seg_loss})
                overlap_rows.append(rec)

                # Independent 2D direct potential projection check at peak-S state for incl_cross & strict_pre
                if rec["active"] and wname in ("strict_pre", "incl_cross") and cfg_name in ("tol13_s16k", "rk8_64k_s16k"):
                    epk, alpk, wkpk = float(rec["e_at_peak"]), float(rec["alpha_at_peak"]), float(rec["w_k_at_peak"])
                    a20_k = abs(float(lib.eval_amp_s10(k, 20, epk, alpk)))
                    a06_k = abs(float(lib.eval_amp_s10(k, 6, epk, alpk)))
                    adir_k = abs(direct_potential_projection(epk, alpk, k, 512, 256))
                    a20_kp1 = abs(float(lib.eval_amp_s10(k + 1, 20, epk, alpk)))
                    a06_kp1 = abs(float(lib.eval_amp_s10(k + 1, 6, epk, alpk)))
                    adir_kp1 = abs(direct_potential_projection(epk, alpk, k + 1, 512, 256))
                    peak_verify_rows.append({
                        "arm": arm, "cfg_name": cfg_name, "pair": pair_name, "window": wname,
                        "S_peak_L20": rec["S_peak"], "e_peak": epk, "alpha_peak": alpk, "w_k_peak": wkpk,
                        "hw_k_L20": math.sqrt((16.0 / 3.0) * wkpk * a20_k),
                        "hw_k_dir512": math.sqrt((16.0 / 3.0) * wkpk * adir_k),
                        "hw_k_rel_err_L20_vs_dir": abs(math.sqrt(a20_k) / math.sqrt(adir_k) - 1.0),
                        "hw_k_rel_err_L6_vs_dir": abs(math.sqrt(a06_k) / math.sqrt(adir_k) - 1.0),
                        "hw_kp1_L20": math.sqrt((16.0 / 3.0) * a20_kp1),
                        "hw_kp1_dir512": math.sqrt((16.0 / 3.0) * adir_kp1),
                        "hw_kp1_rel_err_L20_vs_dir": abs(math.sqrt(a20_kp1) / math.sqrt(adir_kp1) - 1.0),
                        "hw_kp1_rel_err_L6_vs_dir": abs(math.sqrt(a06_kp1) / math.sqrt(adir_kp1) - 1.0),
                    })

        # Fixed-trajectory cadence & offset sensitivity on no10_ramp1 (tol13_s16k & rk8_64k_s16k)
        if arm == "no10_ramp1" and cfg_name in ("tol13_s16k", "rk8_64k_s16k"):
            for stride, offsets in ((1, [0]), (4, [0, 1, 2, 3]), (16, [0, 4, 8, 12]), (32, [0, 8, 16, 24]), (64, [0, 16, 32, 48])):
                for off in offsets:
                    sl = slice(off, n_d, stride)
                    dt_s = dt_d * stride
                    for pair_name, k, hwk, hwkp1, wk, wkp1 in (
                        ("10_11", 10, hw10, hw11, w10_d, w11_d),
                        ("11_12", 11, hw11, hw12, w11_d, w12_d),
                    ):
                        for wname, thi in (("strict_pre", t_prev_loss), ("incl_cross", t_loss)):
                            rec = _eval_pair_window(
                                t_d[sl], a_d[sl], e_d[sl], db_d[sl],
                                hwk[sl], hwkp1[sl], wk[sl], wkp1[sl],
                                k, dt_s, thi, t0, t0, seg_dt,
                            )
                            cadence_rows.append({
                                "arm": arm, "cfg_name": cfg_name, "pair": pair_name, "window": wname,
                                "stride": stride, "offset": off, "dt_days": dt_s * 365.25,
                                "S_peak": rec["S_peak"], "dur_S_gt1_days": rec["dur_S_gt1_days"],
                                "longest_S_gt1_days": rec["longest_S_gt1_days"],
                                "joint_occ_samples": rec["joint_occ_samples"],
                            })

        # Slow angles psi_10, psi_11, psi_12 over [1360, seg_loss] and final 4 segs [seg_loss-4, seg_loss]
        p10_u = np.unwrap(np.concatenate(d_psi10_list)[m_keep])
        p11_u = np.unwrap(np.concatenate(d_psi11_list)[m_keep])
        p12_u = np.unwrap(np.concatenate(d_psi12_list)[m_keep])
        t_last4 = float(seg_times_arr[max(0, seg_loss - 4 - SEG_START)])
        for sw_name, tlo_sw, thi_sw in (
            ("full_1360_to_loss", t0, t_loss),
            ("strict_pre_1360_to_prev", t0, t_prev_loss),
            ("last4_to_loss", t_last4, t_loss),
        ):
            ms = (t_d >= tlo_sw - 1e-12) & (t_d <= thi_sw + 1e-12)
            slow_rows.append({
                "arm": arm, "cfg_name": cfg_name, "span": sw_name, "dt_yr": dt_d,
                "turns_10": float((p10_u[ms][-1] - p10_u[ms][0]) / (2.0 * math.pi)),
                "turns_11": float((p11_u[ms][-1] - p11_u[ms][0]) / (2.0 * math.pi)),
                "turns_12": float((p12_u[ms][-1] - p12_u[ms][0]) / (2.0 * math.pi)),
                "raw_range_11_deg": math.degrees(float(np.ptp(p11_u[ms]))),
                "sm05_range_11_deg": _centered_ma_range_deg(p11_u[ms], dt_d, 0.5),
                "max_step_11_rad": float(np.max(np.abs(np.diff(p11_u[ms])))),
                "max_step_10_rad": float(np.max(np.abs(np.diff(p10_u[ms])))),
                "max_step_12_rad": float(np.max(np.abs(np.diff(p12_u[ms])))),
            })

    return {
        "edge": edge_rec, "overlap": overlap_rows, "cadence": cadence_rows,
        "slow": slow_rows, "peak_verify": peak_verify_rows,
    }


def main() -> None:
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)
    compile_s10()

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])

    _, _, seam_info = load_p09_joined()
    with open(os.path.join(DATA_DIR, "p1_seam_check.json"), "w", encoding="utf-8") as f:
        json.dump(seam_info, f, indent=2)
    print("Seam check:", json.dumps(seam_info), flush=True)

    unit_check_s10(cal)

    # 6 coarse (sub=1) + 6 same-integration dense (sub=16,000) runs = 12 runs total
    cfgs = [
        ("tol12_s1",     1e-12, 1e-14, 0,     1),
        ("tol13_s1",     1e-13, 1e-15, 0,     1),
        ("rk8_64k_s1",   1e-13, 1e-15, 64000, 1),
        ("tol12_s16k",   1e-12, 1e-14, 0,     16000),
        ("tol13_s16k",   1e-13, 1e-15, 0,     16000),
        ("rk8_64k_s16k", 1e-13, 1e-15, 64000, 16000),
    ]
    jobs = []
    for arm, dw10 in (("base", 0.0), ("no10_ramp1", -1.0)):
        for cname, rtol, atol, fsteps, sub in cfgs:
            jobs.append({
                "arm": arm, "cfg_name": cname, "rtol": rtol, "atol": atol,
                "fixed_steps": fsteps, "sub": sub, "dw10": dw10,
                "seg_dt": seg_dt, "tau_ab": tau_ab,
            })

    print(f"\n=== [Stage 10 Part 1] Launching {len(jobs)} 1360 runs on 4 workers ===", flush=True)
    t0_all = time.perf_counter()
    edges, overlaps, cadences, slows, pverifs = [], [], [], [], []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_worker_run_1360, jb) for jb in jobs]
        for fut in as_completed(futs):
            r = fut.result()
            e = r["edge"]
            edges.append(e)
            overlaps.extend(r["overlap"])
            cadences.extend(r["cadence"])
            slows.extend(r["slow"])
            pverifs.extend(r["peak_verify"])
            print(
                f"  {e['tag']:28s} | cross={e['first_cross_edge']:4d} (phys={e['first_cross_edge_phys']:4d}) "
                f"3consec={e['first_3consec_edge']:4d} ret={e['n_returns']} dir={e['cross_dir']:+d} "
                f"end={e['outer_end_deg']:+7.1f}° gh={e['guard_hits']} ({e['wall_sec']:.1f}s)",
                flush=True,
            )
    print(f"=== Finished all {len(jobs)} runs in {time.perf_counter() - t0_all:.1f}s ===", flush=True)

    df_e = pd.DataFrame(edges).sort_values(["arm", "sub", "cfg_name"])
    df_o = pd.DataFrame(overlaps).sort_values(["arm", "cfg_name", "pair", "window"])
    df_c = pd.DataFrame(cadences).sort_values(["arm", "cfg_name", "pair", "window", "stride", "offset"])
    df_s = pd.DataFrame(slows).sort_values(["arm", "cfg_name", "span"])
    df_pv = pd.DataFrame(pverifs).sort_values(["arm", "cfg_name", "pair", "window"])

    df_e.to_csv(os.path.join(DATA_DIR, "p1_1360_events.csv"), index=False)
    df_o.to_csv(os.path.join(DATA_DIR, "p1_1360_overlap_windows.csv"), index=False)
    df_c.to_csv(os.path.join(DATA_DIR, "p1_1360_cadence_offset.csv"), index=False)
    df_s.to_csv(os.path.join(DATA_DIR, "p1_1360_slow_angles.csv"), index=False)
    df_pv.to_csv(os.path.join(DATA_DIR, "p1_1360_peak_width_verify.csv"), index=False)

    print("\n=== PART 1 EVENTS TABLE ===")
    print(df_e[["arm", "cfg_name", "first_cross_edge", "first_cross_edge_phys", "first_3consec_edge", "n_returns", "return_edges", "max_abs_dtheta_phys_minus_can_deg"]].to_string(index=False))
    print("\n=== PART 1 ACTIVE-PAIR OVERLAP WINDOWS (no10_ramp1 & base) ===")
    print(df_o[["arm", "cfg_name", "pair", "window", "active", "active_dur_yr", "S_peak", "seg_S_peak", "dur_S_gt1_days", "longest_S_gt1_days", "joint_occ_samples"]].to_string(index=False))
    print("\n=== PART 1 SLOW ANGLES (last4_to_loss) ===")
    print(df_s[df_s["span"] == "last4_to_loss"][["arm", "cfg_name", "turns_10", "turns_11", "turns_12", "raw_range_11_deg", "sm05_range_11_deg", "max_step_11_rad"]].to_string(index=False))
    print("\n=== PART 1 PEAK WIDTH INDEPENDENT 2D DIRECT PROJECTION VERIFICATION ===")
    print(df_pv[["arm", "cfg_name", "pair", "window", "S_peak_L20", "hw_k_rel_err_L20_vs_dir", "hw_kp1_rel_err_L20_vs_dir", "hw_k_rel_err_L6_vs_dir"]].to_string(index=False))


if __name__ == "__main__":
    main()
