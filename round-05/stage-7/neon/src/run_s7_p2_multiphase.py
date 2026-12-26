"""
Round 05 Stage 7 (Part 2, Neon Independent) — Multi-Phase Causal Generalization Study on V1.

Strictly adheres to frozen `preregistration_phases.{zh,en}.md`:
  - System: V1 (`v1_calibration.json`, `v1_16phase_initial_states.csv`, outer 4 AU, 0.03 M_sun).
  - Reserved unseen systems U1-U3 are STRICTLY UNTOUCHED.
  - Primary sample: Phases 0, 15 (own 0->1,230 histories + Stage 5 Codex p0/p15 32000/64000 archives +
    separate full-run 0->1,500 canonical suite).
  - Calibration only (excluded from generalization tally): Phase 7.
  - Predetermined expansion order: [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14].
  - Integrator: clean 16D physical RKF7(8) (`canonical_s7.c`, use_var_20d=0) at rtol in {1e-12, 1e-13},
    atol = rtol/100, recording guard_hits, n_accept, n_reject, and raw segment-boundary states/times.
  - Five arms: base, w0p5 (k=11, dw=-0.5), w0 (k=11, dw=-1.0), sham (k=11, dw=-1.0, omega_off=2.5),
    ctrl_10to2_w0 (k=10, dw=-1.0).

CLI usage (chunked into < 320 s waves):
  python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave screen
  python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave primary
  python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave expand1
  python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave expand2
  python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave fullrun_p0
  python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave fullrun_p15
  python3 round-05/stage-7/neon/src/run_s7_p2_multiphase.py --wave analyze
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
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S7_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S7_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
REPO_ROOT = os.path.abspath(os.path.join(S7_DIR, "..", "..", ".."))

S7_C = os.path.join(SRC_DIR, "canonical_s7.c")
LIB_S7 = os.path.join(SRC_DIR, "libcanonical_s7.so")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "v1_calibration.json")
INIT_CSV = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "v1_16phase_initial_states.csv")
CODEX_S5_DIR = os.path.join(REPO_ROOT, "round-05", "stage-5", "codex", "results")

G_ASTRO = 4.0 * math.pi * math.pi
M_BIN = 1.0
M_OUT = 0.03
MU_BIN = G_ASTRO * M_BIN
MU_OUT = G_ASTRO * (M_BIN + M_OUT)

MODE_BASELINE_4BODY = 0
MODE_SINGLE_HARMONIC = 1
MODE_SHAM_OFFRES = 2

N_TOTAL_SEGS = 1500
SEG_START_LATE = 1230
N_POST_SEGS = N_TOTAL_SEGS - SEG_START_LATE  # 270

ARMS: List[Tuple[str, int, int, float, float]] = [
    ("base", MODE_BASELINE_4BODY, 11, 0.0, 0.0),
    ("w0p5", MODE_SINGLE_HARMONIC, 11, -0.5, 0.0),
    ("w0", MODE_SINGLE_HARMONIC, 11, -1.0, 0.0),
    ("sham", MODE_SHAM_OFFRES, 11, -1.0, 2.5),
    ("ctrl_10to2_w0", MODE_SINGLE_HARMONIC, 10, -1.0, 0.0),
]

CODEX_ARCHIVES = {
    "codex_p0_32k": (0, os.path.join(CODEX_S5_DIR, "p0_32000.npz")),
    "codex_p0_64k": (0, os.path.join(CODEX_S5_DIR, "p0_64000.npz")),
    "codex_p15_32k": (15, os.path.join(CODEX_S5_DIR, "p15_32000.npz")),
    "codex_p15_64k": (15, os.path.join(CODEX_S5_DIR, "p15_64000.npz")),
}

EXPANSION_WAVE1_PHASES = [1, 2, 3, 4, 5, 6]
EXPANSION_WAVE2_PHASES = [8, 9, 10, 11, 12, 13, 14]


def ensure_compiled() -> None:
    if not os.path.exists(LIB_S7):
        subprocess.run(
            ["gcc", "-O3", "-march=native", "-Wall", "-Wextra", "-shared", "-fPIC", S7_C, "-lm", "-o", LIB_S7],
            check=True,
        )


def _bind_s7() -> ctypes.CDLL:
    lib = ctypes.CDLL(LIB_S7)
    dp = ctypes.POINTER(ctypes.c_double)
    ip64 = ctypes.POINTER(ctypes.c_int64)
    lib.run_segment_audit.argtypes = [
        dp, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        dp, dp, dp, ip64, ip64, ip64,
    ]
    lib.run_segment_audit.restype = None
    return lib


def load_cal_and_init() -> Tuple[Dict[str, float], pd.DataFrame]:
    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    df = pd.read_csv(INIT_CSV)
    return cal, df


def row_to_y0_44(row: pd.Series) -> np.ndarray:
    return np.array(
        [
            [row["s1_x"], row["s1_y"], row["s1_vx"], row["s1_vy"]],
            [row["s2_x"], row["s2_y"], row["s2_vx"], row["s2_vy"]],
            [row["out_x"], row["out_y"], row["out_vx"], row["out_vy"]],
            [row["p_x"], row["p_y"], row["p_vx"], row["p_vy"]],
        ],
        dtype=np.float64,
    )


def extract_elements(states_n44: np.ndarray) -> Dict[str, np.ndarray]:
    s1 = states_n44[:, 0, :]
    s2 = states_n44[:, 1, :]
    out = states_n44[:, 2, :]
    pl = states_n44[:, 3, :]

    bc = 0.5 * (s1 + s2)
    q = pl[:, :2] - bc[:, :2]
    p = pl[:, 2:] - bc[:, 2:]

    r = np.hypot(q[:, 0], q[:, 1])
    v2 = p[:, 0] ** 2 + p[:, 1] ** 2
    inv_a = 2.0 / np.maximum(r, 1e-15) - v2 / MU_BIN
    a_p = np.where(np.abs(inv_a) > 1e-15, 1.0 / inv_a, np.nan)

    Lz = q[:, 0] * p[:, 1] - q[:, 1] * p[:, 0]
    ex = (p[:, 1] * Lz) / MU_BIN - q[:, 0] / np.maximum(r, 1e-15)
    ey = -(p[:, 0] * Lz) / MU_BIN - q[:, 1] / np.maximum(r, 1e-15)
    e_p = np.hypot(ex, ey)
    varpi_p = np.arctan2(ey, ex)

    # Planet mean longitude lam_p
    u = np.clip(ex ** 2 + ey ** 2, 0.0, 1.0 - 1e-15)
    eta = np.sqrt(1.0 - u)
    beta = 1.0 / (1.0 + eta)
    ap_pos = np.maximum(a_p, 1e-12)
    Se = (q[:, 0] * p[:, 0] + q[:, 1] * p[:, 1]) / np.sqrt(MU_BIN * ap_pos)
    cosF = q[:, 0] / ap_pos + ex - beta * Se * ey
    sinF = q[:, 1] / ap_pos + ey + beta * Se * ex
    lam_p = np.arctan2(sinF, cosF) - Se

    # Outer mean longitude lam_out
    oq = out[:, :2] - bc[:, :2]
    op = out[:, 2:] - bc[:, 2:]
    ro = np.hypot(oq[:, 0], oq[:, 1])
    vo2 = op[:, 0] ** 2 + op[:, 1] ** 2
    ao = 1.0 / (2.0 / ro - vo2 / MU_OUT)
    Lo = oq[:, 0] * op[:, 1] - oq[:, 1] * op[:, 0]
    exo = (op[:, 1] * Lo) / MU_OUT - oq[:, 0] / ro
    eyo = -(op[:, 0] * Lo) / MU_OUT - oq[:, 1] / ro
    uo = np.clip(exo ** 2 + eyo ** 2, 0.0, 1.0 - 1e-15)
    etao = np.sqrt(1.0 - uo)
    betao = 1.0 / (1.0 + etao)
    Seo = (oq[:, 0] * op[:, 0] + oq[:, 1] * op[:, 1]) / np.sqrt(MU_OUT * np.maximum(ao, 1e-12))
    cosFo = oq[:, 0] / ao + exo - betao * Seo * eyo
    sinFo = oq[:, 1] / ao + eyo + betao * Seo * exo
    lam_out = np.arctan2(sinFo, cosFo) - Seo

    db = s2[:, :2] - s1[:, :2]
    a_b = np.hypot(db[:, 0], db[:, 1])
    lam_b = np.arctan2(db[:, 1], db[:, 0])

    theta_wrap = np.arctan2(
        np.sin(2.0 * (varpi_p - lam_out)),
        np.cos(2.0 * (varpi_p - lam_out)),
    )
    psi_11_2 = np.arctan2(
        np.sin(11.0 * lam_p - 2.0 * lam_b - 9.0 * varpi_p),
        np.cos(11.0 * lam_p - 2.0 * lam_b - 9.0 * varpi_p),
    )
    # Instantaneous mean motions and secular precession proxy
    n_p = np.where(a_p > 0, np.sqrt(MU_BIN / np.maximum(a_p, 1e-12) ** 3), np.nan)
    n_b = np.sqrt(MU_BIN / np.maximum(a_b, 1e-12) ** 3)
    return {
        "a_p": a_p,
        "e_p": e_p,
        "varpi_p": varpi_p,
        "lam_p": lam_p,
        "lam_out": lam_out,
        "a_b": a_b,
        "lam_b": lam_b,
        "theta_wrap": theta_wrap,
        "psi_11_2": psi_11_2,
        "n_p": n_p,
        "n_b": n_b,
        "q": q,
    }


def _worker_integrate_16d(job: Dict[str, object]) -> Dict[str, object]:
    out_npz = str(job["out_npz"])
    if os.path.exists(out_npz) and not bool(job.get("force", False)):
        d = np.load(out_npz)
        return {
            "tag": str(job["tag"]),
            "skipped": True,
            "guard_hits": int(d["guard_hits"]),
            "n_accept": int(d["n_accept"]),
            "n_reject": int(d["n_reject"]),
            "wall_sec": 0.0,
        }

    t0_wall = time.perf_counter()
    y0 = np.asarray(job["y0"], dtype=np.float64).reshape(16)
    t0 = float(job["t0"])
    n_segs = int(job["n_segs"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    mode = int(job["mode"])
    k_target = int(job["k_target"])
    delta_w = float(job["delta_w"])
    omega_off = float(job["omega_off"])

    out_states = np.empty((n_segs + 1, 16), dtype=np.float64)
    out_t = np.empty(n_segs + 1, dtype=np.float64)
    out_cl = np.empty(n_segs + 1, dtype=np.float64)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)

    lib = _bind_s7()
    lib.run_segment_audit(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, n_segs, seg_dt, tau_ab, rtol, atol,
        mode, k_target, 0, 1, delta_w, omega_off,
        0, 0,  # clean 16D physical integration (use_var_20d=0)
        0.0, 0, 0.0,
        out_states.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_cl.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )

    states_44 = out_states.reshape(n_segs + 1, 4, 4)
    np.savez_compressed(
        out_npz,
        states=states_44,
        time=out_t,
        tag=str(job["tag"]),
        source=str(job["source"]),
        phase=int(job["phase"]),
        arm=str(job["arm"]),
        rtol=rtol,
        atol=atol,
        mode=mode,
        k_target=k_target,
        delta_w=delta_w,
        omega_off=omega_off,
        seg_start=int(job["seg_start"]),
        n_segs=n_segs,
        guard_hits=int(gh.value),
        n_accept=int(na.value),
        n_reject=int(nr.value),
    )
    return {
        "tag": str(job["tag"]),
        "skipped": False,
        "guard_hits": int(gh.value),
        "n_accept": int(na.value),
        "n_reject": int(nr.value),
        "wall_sec": time.perf_counter() - t0_wall,
    }


def analyze_trajectory(
    full_states: np.ndarray,
    full_t: np.ndarray,
    guard_hits: int,
    eval_start_seg: int = 1230,
) -> Dict[str, object]:
    """
    Reconstructs evection angle theta = 2*(varpi_p - lam_out), evaluates health / valid endpoint,
    and determines unlock time after 6,000 yr (plus 3-segment rolling median confirmation).
    """
    el = extract_elements(full_states)
    a_p = el["a_p"]
    e_p = el["e_p"]

    # Check segment-by-segment physical health (early-stop / escape detection)
    finite_ok = np.all(np.isfinite(full_states), axis=(1, 2))
    orb_ok = finite_ok & np.isfinite(a_p) & np.isfinite(e_p) & (a_p > 0.0) & (a_p < 5.0) & (e_p < 0.99)
    bad_idxs = np.where(~orb_ok)[0]
    if len(bad_idxs) > 0:
        valid_end_seg = max(0, int(bad_idxs[0]) - 1)
        early_stop = True
    else:
        valid_end_seg = len(full_t) - 1
        early_stop = False
    t_valid_end = float(full_t[valid_end_seg])

    # Unwrap theta over valid prefix
    v_sl = slice(0, valid_end_seg + 1)
    t_v = full_t[v_sl]
    theta_unw = np.unwrap(el["theta_wrap"][v_sl])

    # Reference median over 6,000-12,000 yr (within valid prefix)
    mask_ref = (t_v >= 6000.0) & (t_v <= 12000.0)
    if np.sum(mask_ref) >= 10:
        ref_med = float(np.median(theta_unw[mask_ref]))
        dtheta_deg = np.degrees(theta_unw - ref_med)
        # Check if trajectory ever captured/stayed locked in 6k-12k window (spread < 180 deg)
        p95_ref = float(np.percentile(np.abs(dtheta_deg[mask_ref]), 95))
        max_ref = float(np.max(np.abs(dtheta_deg[mask_ref])))
    else:
        ref_med = float("nan")
        dtheta_deg = np.full_like(theta_unw, np.nan)
        p95_ref = float("nan")
        max_ref = float("nan")

    # 3-segment rolling median for spike-robust confirmation
    dth_med3 = pd.Series(dtheta_deg).rolling(3, center=True, min_periods=1).median().to_numpy()

    mask_post6k = t_v >= 6000.0
    hits_raw = np.where(mask_post6k & (np.abs(dtheta_deg) > 180.0))[0]
    hits_med3 = np.where(mask_post6k & (np.abs(dth_med3) > 180.0))[0]

    unlocked = len(hits_raw) > 0
    if unlocked:
        k = int(hits_raw[0])
        seg_unlock = k
        t_unlock_seg = float(t_v[k])
        sign_unlock = 1 if dtheta_deg[k] > 0 else -1
        if k > 0:
            y0, y1 = float(abs(dtheta_deg[k - 1])), float(abs(dtheta_deg[k]))
            frac = (180.0 - y0) / (y1 - y0) if y1 > y0 else 0.0
            t_unlock_interp = float(t_v[k - 1] + frac * (t_v[k] - t_v[k - 1]))
        else:
            t_unlock_interp = t_unlock_seg
    else:
        seg_unlock = -1
        t_unlock_seg = float("nan")
        t_unlock_interp = float("nan")
        sign_unlock = 0

    t_unlock_med3 = float(t_v[int(hits_med3[0])]) if len(hits_med3) > 0 else float("nan")

    # Seg 1230 and post-1230 diagnostics
    s1230 = min(eval_start_seg, valid_end_seg)
    post_sl = slice(s1230, valid_end_seg + 1)
    # 11:2 proximity metric: ratio (11*n_p)/(2*n_b) (exact commensurability near 1.0, neglecting small 9*varpi_dot)
    ratio_11_2 = (11.0 * el["n_p"][post_sl]) / (2.0 * el["n_b"][post_sl])
    min_abs_11_2_detune = float(np.nanmin(np.abs(ratio_11_2 - 1.0))) if len(ratio_11_2) > 0 else float("nan")

    # Pre-1230 status classification
    if max_ref > 180.0 and p95_ref > 150.0:
        pre1230_status = "never_captured_or_early_6k_12k"
    elif unlocked and seg_unlock <= eval_start_seg:
        pre1230_status = "early_unlocked_pre_1230"
    elif early_stop and valid_end_seg < eval_start_seg:
        pre1230_status = "early_stop_pre_1230"
    else:
        pre1230_status = "locked_at_1230"

    return {
        "valid_end_seg": int(valid_end_seg),
        "t_valid_end": t_valid_end,
        "early_stop": bool(early_stop),
        "guard_hits": int(guard_hits),
        "healthy_full": bool((not early_stop) and (guard_hits == 0)),
        "pre1230_status": pre1230_status,
        "p95_dtheta_6k_12k": p95_ref,
        "max_dtheta_6k_12k": max_ref,
        "unlocked": bool(unlocked),
        "seg_unlock": int(seg_unlock),
        "t_unlock_seg": t_unlock_seg,
        "t_unlock_interp": t_unlock_interp,
        "t_unlock_med3": t_unlock_med3,
        "sign_unlock": int(sign_unlock),
        "a_p_1230": float(a_p[s1230]),
        "e_p_1230": float(e_p[s1230]),
        "dtheta_1230_deg": float(dtheta_deg[s1230]) if s1230 < len(dtheta_deg) else float("nan"),
        "psi_11_2_1230_deg": float(np.degrees(el["psi_11_2"][s1230])),
        "ratio_11_2_1230": float((11.0 * el["n_p"][s1230]) / (2.0 * el["n_b"][s1230])),
        "min_abs_11_2_detune_post": min_abs_11_2_detune,
        "e_max_post1230": float(np.nanmax(e_p[post_sl])) if len(e_p[post_sl]) > 0 else float("nan"),
        "e_mean_post1230": float(np.nanmean(e_p[post_sl])) if len(e_p[post_sl]) > 0 else float("nan"),
        "e_end": float(e_p[valid_end_seg]),
        "a_min_post1230": float(np.nanmin(a_p[post_sl])) if len(a_p[post_sl]) > 0 else float("nan"),
        "a_max_post1230": float(np.nanmax(a_p[post_sl])) if len(a_p[post_sl]) > 0 else float("nan"),
        "max_abs_dtheta_post1230": float(np.nanmax(np.abs(dtheta_deg[post_sl]))) if len(dtheta_deg[post_sl]) > 0 else float("nan"),
        "lam_b_valid": el["lam_b"][v_sl],
    }


def pair_delay_metrics(base_an: Dict[str, object], arm_an: Dict[str, object]) -> Dict[str, object]:
    """
    Computes exact paired unlock delay dt = t_unlock(arm) - t_unlock(base) with strict censoring and
    common-valid-endpoint rules (early stops NEVER counted as locked).
    """
    t_common = min(float(base_an["t_valid_end"]), float(arm_an["t_valid_end"]))
    base_un = bool(base_an["unlocked"]) and (float(base_an["t_unlock_seg"]) <= t_common + 1e-6)
    arm_un = bool(arm_an["unlocked"]) and (float(arm_an["t_unlock_seg"]) <= t_common + 1e-6)
    tb = float(base_an["t_unlock_seg"]) if base_un else float("nan")
    ta = float(arm_an["t_unlock_seg"]) if arm_un else float("nan")

    # Binary phase drift over common valid post-1230 range
    n_c = min(len(base_an["lam_b_valid"]), len(arm_an["lam_b_valid"]))
    if n_c > SEG_START_LATE:
        dlb = arm_an["lam_b_valid"][SEG_START_LATE:n_c] - base_an["lam_b_valid"][SEG_START_LATE:n_c]
        max_dlb = float(np.max(np.abs(np.arctan2(np.sin(dlb), np.cos(dlb)))))
    else:
        max_dlb = float("nan")

    # Determine censoring type & bound
    # Note: if arm stopped early before unlocking, we only know arm stayed locked up to t_common, NOT T_end!
    if base_un and arm_un:
        dt = ta - tb
        censor = "exact"
        dt_str = f"{dt:+.1f}"
    elif base_un and (not arm_un):
        dt = t_common - tb
        censor = "lower_bound" if arm_an["healthy_full"] else "lower_bound_early_stop"
        dt_str = f"> {dt:+.1f}"
    elif (not base_un) and arm_un:
        dt = ta - t_common
        censor = "upper_bound_rev" if base_an["healthy_full"] else "upper_bound_early_stop"
        dt_str = f"< {dt:+.1f}"
    else:
        dt = float("nan")
        censor = "both_locked_undecidable" if (base_an["healthy_full"] and arm_an["healthy_full"]) else "early_stop_undecidable"
        dt_str = "undecidable"

    # Single-tolerance directional bin
    if censor == "exact":
        if dt >= 1500.0:
            cat = "strong_delay"
        elif dt >= 300.0:
            cat = "moderate_delay"
        elif dt > -300.0:
            cat = "tiny_null"
        else:
            cat = "reversed"
    elif censor.startswith("lower_bound"):
        if dt >= 1500.0:
            cat = "strong_delay"
        elif dt >= 300.0:
            cat = "moderate_delay"
        else:
            cat = "undecidable_short_lb"
    elif censor.startswith("upper_bound"):
        if dt <= -300.0:
            cat = "reversed"
        else:
            cat = "undecidable_short_ub"
    else:
        cat = "undecidable"

    return {
        "t_common": t_common,
        "base_unlocked_common": base_un,
        "arm_unlocked_common": arm_un,
        "t_unlock_base": tb,
        "t_unlock_arm": ta,
        "delta_t_val": dt,
        "censor_type": censor,
        "delta_t_label": dt_str,
        "single_tol_cat": cat,
        "max_abs_dlam_b_rad": max_dlb,
        "any_early_stop": bool(base_an["early_stop"] or arm_an["early_stop"]),
        "any_guard_hit": bool((base_an["guard_hits"] > 0) or (arm_an["guard_hits"] > 0)),
    }


def run_job_batch(jobs: List[Dict[str, object]], label: str) -> None:
    t0 = time.perf_counter()
    print(f"\n=== [Stage 7 Part 2 | {label}] Launching {len(jobs)} jobs on 4 workers ===", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_integrate_16d, jb): jb for jb in jobs}
        done_n = 0
        for fut in as_completed(futs):
            r = fut.result()
            done_n += 1
            if (not r["skipped"]) or (done_n <= 4) or (done_n == len(jobs)):
                st = "cached" if r["skipped"] else f"gh={r['guard_hits']} acc={r['n_accept']} rej={r['n_reject']} ({r['wall_sec']:.1f}s)"
                print(f"  [{done_n:2d}/{len(jobs):2d}] {r['tag']:34s} | {st}", flush=True)
    print(f"=== [{label}] Finished in {time.perf_counter() - t0:.1f}s ===", flush=True)


def wave_screen(cal: Dict[str, float], df_init: pd.DataFrame) -> None:
    seg_dt = float(cal["t_end"]) / N_TOTAL_SEGS
    tau_ab = float(cal["tau_ab_4b_cal"])
    jobs = []
    for _, row in df_init.iterrows():
        p = int(row["phase_idx"])
        jobs.append({
            "tag": f"pre1230_own_p{p:02d}",
            "source": f"own_p{p:02d}",
            "phase": p,
            "arm": "pre1230_base",
            "y0": row_to_y0_44(row),
            "t0": 0.0,
            "seg_start": 0,
            "n_segs": SEG_START_LATE,
            "seg_dt": seg_dt,
            "tau_ab": tau_ab,
            "rtol": 1e-13,
            "atol": 1e-15,
            "mode": MODE_BASELINE_4BODY,
            "k_target": 11,
            "delta_w": 0.0,
            "omega_off": 0.0,
            "out_npz": os.path.join(STATES_DIR, f"pre1230_own_p{p:02d}.npz"),
        })
    run_job_batch(jobs, "Wave 0: 16-phase 0->1230 screening")

    # Immediately analyze and write wave0 screening table
    rows = []
    for p in range(16):
        d = np.load(os.path.join(STATES_DIR, f"pre1230_own_p{p:02d}.npz"))
        an = analyze_trajectory(d["states"], d["time"], int(d["guard_hits"]), eval_start_seg=SEG_START_LATE)
        rows.append({
            "source": f"own_p{p:02d}",
            "phase": p,
            "role": "primary" if p in (0, 15) else ("calibration" if p == 7 else "expansion"),
            "pre1230_status": an["pre1230_status"],
            "p95_dtheta_6k_12k": an["p95_dtheta_6k_12k"],
            "max_dtheta_6k_12k": an["max_dtheta_6k_12k"],
            "unlocked_pre1230": an["unlocked"],
            "seg_unlock_pre1230": an["seg_unlock"],
            "t_unlock_pre1230": an["t_unlock_seg"],
            "a_p_1230": an["a_p_1230"],
            "e_p_1230": an["e_p_1230"],
            "dtheta_1230_deg": an["dtheta_1230_deg"],
            "psi_11_2_1230_deg": an["psi_11_2_1230_deg"],
            "ratio_11_2_1230": an["ratio_11_2_1230"],
            "guard_hits": int(d["guard_hits"]),
            "n_accept": int(d["n_accept"]),
            "n_reject": int(d["n_reject"]),
        })

    # Also check Codex Stage 5 p0/p15 archives up to seg 1230 (and full 0->1500 raw baseline)
    for cname, (p, cpath) in CODEX_ARCHIVES.items():
        cd = np.load(cpath)
        st = cd["states"][:, :4, :].astype(np.float64)
        tm = cd["t"].astype(np.float64)
        an_pre = analyze_trajectory(st[: SEG_START_LATE + 1], tm[: SEG_START_LATE + 1], 0, eval_start_seg=SEG_START_LATE)
        an_full = analyze_trajectory(st, tm, 0, eval_start_seg=SEG_START_LATE)
        rows.append({
            "source": cname,
            "phase": p,
            "role": "primary_codex_archive",
            "pre1230_status": an_pre["pre1230_status"],
            "p95_dtheta_6k_12k": an_pre["p95_dtheta_6k_12k"],
            "max_dtheta_6k_12k": an_pre["max_dtheta_6k_12k"],
            "unlocked_pre1230": an_pre["unlocked"],
            "seg_unlock_pre1230": an_pre["seg_unlock"],
            "t_unlock_pre1230": an_pre["t_unlock_seg"],
            "a_p_1230": an_pre["a_p_1230"],
            "e_p_1230": an_pre["e_p_1230"],
            "dtheta_1230_deg": an_pre["dtheta_1230_deg"],
            "psi_11_2_1230_deg": an_pre["psi_11_2_1230_deg"],
            "ratio_11_2_1230": an_pre["ratio_11_2_1230"],
            "guard_hits": 0,
            "n_accept": 0,
            "n_reject": 0,
            "raw_codex_full_unlocked": an_full["unlocked"],
            "raw_codex_full_t_unlock": an_full["t_unlock_seg"],
        })

    df_scr = pd.DataFrame(rows)
    df_scr.to_csv(os.path.join(DATA_DIR, "p2_wave0_screen_16phases.csv"), index=False)
    print("\n--- Wave 0 Screening Summary ---")
    print(df_scr[["source", "role", "pre1230_status", "t_unlock_pre1230", "e_p_1230", "dtheta_1230_deg", "ratio_11_2_1230"]].to_string(index=False))


def _build_late_jobs_for_source(
    source: str,
    phase: int,
    y1230: np.ndarray,
    t1230: float,
    cal: Dict[str, float],
    arms_subset: Optional[List[str]] = None,
) -> List[Dict[str, object]]:
    seg_dt = float(cal["t_end"]) / N_TOTAL_SEGS
    tau_ab = float(cal["tau_ab_4b_cal"])
    jobs = []
    for arm_name, mode, kt, dw, om in ARMS:
        if arms_subset is not None and arm_name not in arms_subset:
            continue
        for rtol in (1e-12, 1e-13):
            rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
            tag = f"late_{source}_{arm_name}_{rtag}"
            jobs.append({
                "tag": tag,
                "source": source,
                "phase": phase,
                "arm": arm_name,
                "y0": y1230,
                "t0": t1230,
                "seg_start": SEG_START_LATE,
                "n_segs": N_POST_SEGS,
                "seg_dt": seg_dt,
                "tau_ab": tau_ab,
                "rtol": rtol,
                "atol": rtol / 100.0,
                "mode": mode,
                "k_target": kt,
                "delta_w": dw,
                "omega_off": om,
                "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
            })
    return jobs


def wave_primary(cal: Dict[str, float]) -> None:
    jobs: List[Dict[str, object]] = []
    # Own p0, p15, p7
    for p in (0, 15, 7):
        d = np.load(os.path.join(STATES_DIR, f"pre1230_own_p{p:02d}.npz"))
        jobs.extend(_build_late_jobs_for_source(f"own_p{p:02d}", p, d["states"][SEG_START_LATE], float(d["time"][SEG_START_LATE]), cal))
    # Codex Stage 5 p0/p15 archives
    for cname, (p, cpath) in CODEX_ARCHIVES.items():
        cd = np.load(cpath)
        y1230 = cd["states"][SEG_START_LATE, :4, :].astype(np.float64)
        t1230 = float(cd["t"][SEG_START_LATE])
        jobs.extend(_build_late_jobs_for_source(cname, p, y1230, t1230, cal))
    run_job_batch(jobs, "Wave 1: Primary p0/p15 + Codex archives + Cal p7 (late 1230->1500)")


def wave_expand(cal: Dict[str, float], phase_list: List[int], label: str) -> None:
    df_scr = pd.read_csv(os.path.join(DATA_DIR, "p2_wave0_screen_16phases.csv"))
    status_map = {str(r["source"]): str(r["pre1230_status"]) for _, r in df_scr.iterrows()}
    jobs: List[Dict[str, object]] = []
    for p in phase_list:
        src = f"own_p{p:02d}"
        d = np.load(os.path.join(STATES_DIR, f"pre1230_{src}.npz"))
        st = status_map.get(src, "locked_at_1230")
        # Full 5-arm suite for phases locked at 1230; base+w0 sanity check for pre-1230 ineligible phases
        arms_sub = None if st == "locked_at_1230" else ["base", "w0"]
        jobs.extend(_build_late_jobs_for_source(src, p, d["states"][SEG_START_LATE], float(d["time"][SEG_START_LATE]), cal, arms_subset=arms_sub))
    run_job_batch(jobs, label)


def wave_fullrun(cal: Dict[str, float], df_init: pd.DataFrame, phase: int) -> None:
    seg_dt = float(cal["t_end"]) / N_TOTAL_SEGS
    tau_ab = float(cal["tau_ab_4b_cal"])
    row = df_init[df_init["phase_idx"] == phase].iloc[0]
    y0 = row_to_y0_44(row)
    jobs = []
    for arm_name, mode, kt, dw, om in ARMS:
        for rtol in (1e-12, 1e-13):
            rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
            tag = f"full_own_p{phase:02d}_{arm_name}_{rtag}"
            jobs.append({
                "tag": tag,
                "source": f"own_p{phase:02d}",
                "phase": phase,
                "arm": arm_name,
                "y0": y0,
                "t0": 0.0,
                "seg_start": 0,
                "n_segs": N_TOTAL_SEGS,
                "seg_dt": seg_dt,
                "tau_ab": tau_ab,
                "rtol": rtol,
                "atol": rtol / 100.0,
                "mode": mode,
                "k_target": kt,
                "delta_w": dw,
                "omega_off": om,
                "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
            })
    run_job_batch(jobs, f"Wave 4: Separate Full-Run 0->1500 on primary Phase {phase}")


def wave_analyze() -> None:
    df_scr = pd.read_csv(os.path.join(DATA_DIR, "p2_wave0_screen_16phases.csv"))
    role_map = {str(r["source"]): str(r["role"]) for _, r in df_scr.iterrows()}
    pre_status_map = {str(r["source"]): str(r["pre1230_status"]) for _, r in df_scr.iterrows()}

    # Load pre-1230 histories for concatenation
    pre_hist: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for p in range(16):
        src = f"own_p{p:02d}"
        d = np.load(os.path.join(STATES_DIR, f"pre1230_{src}.npz"))
        pre_hist[src] = (d["states"].astype(np.float64), d["time"].astype(np.float64))
    for cname, (_, cpath) in CODEX_ARCHIVES.items():
        cd = np.load(cpath)
        pre_hist[cname] = (cd["states"][: SEG_START_LATE + 1, :4, :].astype(np.float64), cd["t"][: SEG_START_LATE + 1].astype(np.float64))

    # 1. Analyze all late-intervention runs
    late_rows = []
    late_an_map: Dict[Tuple[str, str, str], Dict[str, object]] = {}
    all_sources = [f"own_p{p:02d}" for p in range(16)] + list(CODEX_ARCHIVES.keys())

    for src in all_sources:
        pre_s, pre_t = pre_hist[src]
        for arm_name, _, _, _, _ in ARMS:
            for rtag, rtol in (("tol12", 1e-12), ("tol13", 1e-13)):
                tag = f"late_{src}_{arm_name}_{rtag}"
                fpath = os.path.join(STATES_DIR, f"{tag}.npz")
                if not os.path.exists(fpath):
                    continue
                d = np.load(fpath)
                full_s = np.concatenate([pre_s[:SEG_START_LATE], d["states"].astype(np.float64)], axis=0)
                full_t = np.concatenate([pre_t[:SEG_START_LATE], d["time"].astype(np.float64)], axis=0)
                an = analyze_trajectory(full_s, full_t, int(d["guard_hits"]), eval_start_seg=SEG_START_LATE)
                late_an_map[(src, arm_name, rtag)] = an
                late_rows.append({
                    "source": src,
                    "phase": int(d["phase"]),
                    "role": role_map.get(src, "unknown"),
                    "pre1230_status": pre_status_map.get(src, an["pre1230_status"]),
                    "arm": arm_name,
                    "rtag": rtag,
                    "rtol": rtol,
                    "unlocked": an["unlocked"],
                    "seg_unlock": an["seg_unlock"],
                    "t_unlock_seg": an["t_unlock_seg"],
                    "t_unlock_interp": an["t_unlock_interp"],
                    "t_unlock_med3": an["t_unlock_med3"],
                    "sign_unlock": an["sign_unlock"],
                    "early_stop": an["early_stop"],
                    "t_valid_end": an["t_valid_end"],
                    "guard_hits": int(d["guard_hits"]),
                    "n_accept": int(d["n_accept"]),
                    "n_reject": int(d["n_reject"]),
                    "e_p_1230": an["e_p_1230"],
                    "e_max_post1230": an["e_max_post1230"],
                    "e_end": an["e_end"],
                    "a_min_post1230": an["a_min_post1230"],
                    "a_max_post1230": an["a_max_post1230"],
                    "max_abs_dtheta_post1230": an["max_abs_dtheta_post1230"],
                    "min_abs_11_2_detune_post": an["min_abs_11_2_detune_post"],
                })

    df_late_all = pd.DataFrame(late_rows)
    df_late_all.to_csv(os.path.join(DATA_DIR, "p2_late_all_runs.csv"), index=False)

    # 2. Compute paired late-intervention summary (every arm vs base, combining tol12 & tol13 transparently)
    paired_rows = []
    for src in all_sources:
        p = int(df_scr[df_scr["source"] == src]["phase"].iloc[0])
        role = role_map[src]
        pre_st = pre_status_map[src]
        for arm_name in ("w0p5", "w0", "sham", "ctrl_10to2_w0"):
            if (src, "base", "tol12") not in late_an_map or (src, arm_name, "tol12") not in late_an_map:
                continue
            m12 = pair_delay_metrics(late_an_map[(src, "base", "tol12")], late_an_map[(src, arm_name, "tol12")])
            m13 = pair_delay_metrics(late_an_map[(src, "base", "tol13")], late_an_map[(src, arm_name, "tol13")])

            if pre_st != "locked_at_1230":
                combined_cat = "pre1230_ineligible"
            elif m12["single_tol_cat"] == m13["single_tol_cat"]:
                combined_cat = m12["single_tol_cat"]
            elif {m12["single_tol_cat"], m13["single_tol_cat"]} == {"strong_delay", "moderate_delay"}:
                combined_cat = "moderate_delay"
            else:
                combined_cat = f"tol_split({m12['single_tol_cat']}|{m13['single_tol_cat']})"

            paired_rows.append({
                "source": src,
                "phase": p,
                "role": role,
                "pre1230_status": pre_st,
                "arm": arm_name,
                "t_base_12": m12["t_unlock_base"],
                "t_arm_12": m12["t_unlock_arm"],
                "dt_12": m12["delta_t_val"],
                "censor_12": m12["censor_type"],
                "label_12": m12["delta_t_label"],
                "cat_12": m12["single_tol_cat"],
                "t_base_13": m13["t_unlock_base"],
                "t_arm_13": m13["t_unlock_arm"],
                "dt_13": m13["delta_t_val"],
                "censor_13": m13["censor_type"],
                "label_13": m13["delta_t_label"],
                "cat_13": m13["single_tol_cat"],
                "combined_cat": combined_cat,
                "max_dlb_12": m12["max_abs_dlam_b_rad"],
                "max_dlb_13": m13["max_abs_dlam_b_rad"],
                "any_early_stop": bool(m12["any_early_stop"] or m13["any_early_stop"]),
                "any_guard_hit": bool(m12["any_guard_hit"] or m13["any_guard_hit"]),
            })

    df_paired = pd.DataFrame(paired_rows)
    df_paired.to_csv(os.path.join(DATA_DIR, "p2_late_paired_summary.csv"), index=False)

    # 3. Analyze separate full-run 0->1500 suite on primary p0 & p15
    full_rows = []
    full_an_map: Dict[Tuple[int, str, str], Dict[str, object]] = {}
    for p in (0, 15):
        for arm_name, _, _, _, _ in ARMS:
            for rtag, rtol in (("tol12", 1e-12), ("tol13", 1e-13)):
                tag = f"full_own_p{p:02d}_{arm_name}_{rtag}"
                fpath = os.path.join(STATES_DIR, f"{tag}.npz")
                if not os.path.exists(fpath):
                    continue
                d = np.load(fpath)
                an = analyze_trajectory(d["states"].astype(np.float64), d["time"].astype(np.float64), int(d["guard_hits"]), eval_start_seg=SEG_START_LATE)
                full_an_map[(p, arm_name, rtag)] = an
                full_rows.append({
                    "phase": p,
                    "arm": arm_name,
                    "rtag": rtag,
                    "rtol": rtol,
                    "pre1230_status": an["pre1230_status"],
                    "unlocked": an["unlocked"],
                    "seg_unlock": an["seg_unlock"],
                    "t_unlock_seg": an["t_unlock_seg"],
                    "t_unlock_interp": an["t_unlock_interp"],
                    "t_unlock_med3": an["t_unlock_med3"],
                    "early_stop": an["early_stop"],
                    "t_valid_end": an["t_valid_end"],
                    "guard_hits": int(d["guard_hits"]),
                    "n_accept": int(d["n_accept"]),
                    "n_reject": int(d["n_reject"]),
                    "e_max_post1230": an["e_max_post1230"],
                    "e_end": an["e_end"],
                })

    df_full = pd.DataFrame(full_rows)
    df_full.to_csv(os.path.join(DATA_DIR, "p2_fullrun_p0_p15.csv"), index=False)

    full_paired_rows = []
    for p in (0, 15):
        for arm_name in ("w0p5", "w0", "sham", "ctrl_10to2_w0"):
            if (p, "base", "tol12") not in full_an_map or (p, arm_name, "tol12") not in full_an_map:
                continue
            m12 = pair_delay_metrics(full_an_map[(p, "base", "tol12")], full_an_map[(p, arm_name, "tol12")])
            m13 = pair_delay_metrics(full_an_map[(p, "base", "tol13")], full_an_map[(p, arm_name, "tol13")])
            full_paired_rows.append({
                "phase": p,
                "arm": arm_name,
                "t_base_12": m12["t_unlock_base"],
                "t_arm_12": m12["t_unlock_arm"],
                "label_12": m12["delta_t_label"],
                "cat_12": m12["single_tol_cat"],
                "t_base_13": m13["t_unlock_base"],
                "t_arm_13": m13["t_unlock_arm"],
                "label_13": m13["delta_t_label"],
                "cat_13": m13["single_tol_cat"],
                "any_early_stop": bool(m12["any_early_stop"] or m13["any_early_stop"]),
                "any_guard_hit": bool(m12["any_guard_hit"] or m13["any_guard_hit"]),
            })
    df_full_paired = pd.DataFrame(full_paired_rows)
    df_full_paired.to_csv(os.path.join(DATA_DIR, "p2_fullrun_paired_summary.csv"), index=False)

    # Build top-level Part 2 summary JSON (excluding Phase 7 from generalization tally!)
    own_w0 = df_paired[(df_paired["source"].str.startswith("own_p")) & (df_paired["arm"] == "w0") & (df_paired["phase"] != 7)]
    cat_counts = own_w0["combined_cat"].value_counts().to_dict()
    elig_w0 = own_w0[own_w0["pre1230_status"] == "locked_at_1230"]
    elig_cat_counts = elig_w0["combined_cat"].value_counts().to_dict()

    # Among eligible phases where base actually unlocked at both tols (decidable base), count positive delay
    decidable_w0 = elig_w0[~elig_w0["combined_cat"].isin(["undecidable"])]
    n_pos_both = int(elig_w0["combined_cat"].isin(["strong_delay", "moderate_delay"]).sum())
    n_strong = int((elig_w0["combined_cat"] == "strong_delay").sum())
    n_elig = int(len(elig_w0))
    n_decidable = int(len(decidable_w0))

    summary = {
        "n_own_phases_excluding_p7": int(len(own_w0)),
        "n_pre1230_ineligible_excl_p7": int((own_w0["pre1230_status"] != "locked_at_1230").sum()),
        "n_locked_at_1230_excl_p7": n_elig,
        "n_decidable_excl_p7": n_decidable,
        "w0_all15_category_counts": cat_counts,
        "w0_eligible_category_counts": elig_cat_counts,
        "w0_positive_delay_both_tols": n_pos_both,
        "w0_strong_delay_ge1500_both_tols": n_strong,
        "w0_positive_rate_of_eligible": (n_pos_both / n_elig) if n_elig > 0 else float("nan"),
        "w0_positive_rate_of_decidable": (n_pos_both / n_decidable) if n_decidable > 0 else float("nan"),
        "total_late_runs": int(len(df_late_all)),
        "total_full_runs": int(len(df_full)),
        "any_guard_hits_late": int(df_late_all["guard_hits"].sum()) if len(df_late_all) > 0 else 0,
        "any_early_stops_late": int(df_late_all["early_stop"].sum()) if len(df_late_all) > 0 else 0,
    }
    with open(os.path.join(DATA_DIR, "p2_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== Part 2 Analysis Summary (excluding calibration p7) ===")
    print(json.dumps(summary, indent=2))
    print("\n--- w0 Late-Intervention Paired Results (all sources) ---")
    cols = ["source", "role", "pre1230_status", "t_base_12", "label_12", "t_base_13", "label_13", "combined_cat"]
    print(df_paired[df_paired["arm"] == "w0"][cols].to_string(index=False))
    if len(df_full_paired) > 0:
        print("\n--- Separate Full-Run 0->1500 Paired Results (p0, p15) ---")
        print(df_full_paired.to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--wave",
        required=True,
        choices=["screen", "primary", "expand1", "expand2", "fullrun_p0", "fullrun_p15", "analyze"],
    )
    args = parser.parse_args()

    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)
    ensure_compiled()
    cal, df_init = load_cal_and_init()

    if args.wave == "screen":
        wave_screen(cal, df_init)
    elif args.wave == "primary":
        wave_primary(cal)
    elif args.wave == "expand1":
        wave_expand(cal, EXPANSION_WAVE1_PHASES, "Wave 2: Predetermined expansion phases [1..6]")
    elif args.wave == "expand2":
        wave_expand(cal, EXPANSION_WAVE2_PHASES, "Wave 3: Predetermined expansion phases [8..14]")
    elif args.wave == "fullrun_p0":
        wave_fullrun(cal, df_init, 0)
    elif args.wave == "fullrun_p15":
        wave_fullrun(cal, df_init, 15)
    elif args.wave == "analyze":
        wave_analyze()


if __name__ == "__main__":
    main()
