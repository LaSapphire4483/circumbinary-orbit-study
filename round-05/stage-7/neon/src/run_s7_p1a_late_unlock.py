"""
Round 05 Stage 7 (Part 1A, Neon Independent) — Independent Replication of the Very Late Unlock Counterexample.

Implements frozen preregistration_p1_1a1b:
  1A.1 Long-range paired replay (seg 1,230 -> 1,500, 270 segs) from Stage 6 Archives A (coarse.npz)
       and B (fine.npz) using unmodified Stage 6 canonical_11to2_v2.c (both reference flags and
       -fno-math-errno check) PLUS Stage 7 canonical_s7.c for exact guard-hit and step-count audits.
  1A.2 Local dense restart from Stage 6 cross-review coarse_off_12.npz states[258] (global seg 1,488,
       t = 23,059.31 yr, 12 segments -> 1,500, 1,600 samples/segment = 19,200 samples) at rtol=1e-12
       and rtol=1e-13: segment-boundary angle, Hann-weighted co-rotating eccentricity vector W_k,
       canonical momentum p vs physical velocity dq/dt = p + dH_11:2/dp, and guard-domain audit.
  1A.3 Switch & driver sensitivity checks (NOT counted as independent physical samples):
       (i) 2-segment smooth cosine ramp vs immediate switch;
       (ii) fixed-step RK8 identical massive-body driver (max |d_lam_b| == 0) vs adaptive coupled driver.

Outputs:
  data/p1a_long_range.csv
  data/p1a_local_dense.csv
  data/p1a_sensitivity.csv
  data/p1a_summary.json
  data/p1a_states/*.npz   (raw segment-boundary states and times)
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S7_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S7_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1a_states")
REPO_ROOT = os.path.abspath(os.path.join(S7_DIR, "..", "..", ".."))

S6_NEON_C = os.path.join(REPO_ROOT, "round-05", "stage-6", "neon", "src", "canonical_11to2_v2.c")
S7_C = os.path.join(SRC_DIR, "canonical_s7.c")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "v1_calibration.json")
COARSE_NPZ = os.path.join(REPO_ROOT, "round-05", "stage-6", "codex", "inputs", "coarse.npz")
FINE_NPZ = os.path.join(REPO_ROOT, "round-05", "stage-6", "codex", "inputs", "fine.npz")
OFF12_NPZ = os.path.join(REPO_ROOT, "round-05", "stage-6", "cross-review", "replays", "coarse_off_12.npz")

LIB_S6_REF = os.path.join(SRC_DIR, "libcanonical_s6_ref.so")
LIB_S6_NOMATH = os.path.join(SRC_DIR, "libcanonical_s6_nomath.so")
LIB_S7 = os.path.join(SRC_DIR, "libcanonical_s7.so")

G_ASTRO = 4.0 * math.pi * math.pi
M_BIN = 1.0
M_OUT = 0.03
MU_BIN = G_ASTRO * M_BIN
MU_OUT = G_ASTRO * (M_BIN + M_OUT)

MODE_BASELINE_4BODY = 0
MODE_SINGLE_HARMONIC = 1


def compile_libraries() -> Dict[str, str]:
    cmds = {
        "s6_ref": (
            [
                "gcc", "-O3", "-march=native", "-shared", "-fPIC",
                S6_NEON_C, "-lm", "-o", LIB_S6_REF,
            ],
            LIB_S6_REF,
        ),
        "s6_nomath": (
            [
                "gcc", "-O3", "-march=native", "-fno-math-errno", "-fno-trapping-math",
                "-shared", "-fPIC", S6_NEON_C, "-lm", "-o", LIB_S6_NOMATH,
            ],
            LIB_S6_NOMATH,
        ),
        "s7": (
            [
                "gcc", "-O3", "-march=native", "-Wall", "-Wextra",
                "-shared", "-fPIC", S7_C, "-lm", "-o", LIB_S7,
            ],
            LIB_S7,
        ),
    }
    meta = {}
    for key, (cmd, out_so) in cmds.items():
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        meta[key] = {
            "cmd": " ".join(cmd),
            "stderr": proc.stderr.strip(),
            "so": out_so,
        }
    return meta


def _bind_s6(so_path: str) -> ctypes.CDLL:
    lib = ctypes.CDLL(so_path)
    dp = ctypes.POINTER(ctypes.c_double)
    lib.run_migrating_4body_var.argtypes = [
        dp, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        dp, dp, dp,
    ]
    lib.run_migrating_4body_var.restype = None
    return lib


def _bind_s7(so_path: str) -> ctypes.CDLL:
    lib = ctypes.CDLL(so_path)
    dp = ctypes.POINTER(ctypes.c_double)
    ip64 = ctypes.POINTER(ctypes.c_int64)

    lib.eval_point_diagnostics.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        dp, dp, dp,
    ]
    lib.eval_point_diagnostics.restype = None

    lib.run_segment_audit.argtypes = [
        dp, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        dp, dp, dp, ip64, ip64, ip64,
    ]
    lib.run_segment_audit.restype = None

    lib.run_burst_audit.argtypes = [
        dp, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        dp, ip64, ip64, ip64,
    ]
    lib.run_burst_audit.restype = None
    return lib


def extract_elements_from_states(states_n44: np.ndarray) -> Dict[str, np.ndarray]:
    """
    Independent reconstruction of planet & outer elements and evection angle theta = 2*(varpi_p - lam_out)
    directly from raw 4-body inertial Cartesian states (N, 4, 4): [S1, S2, Outer, Planet] x [x, y, vx, vy].
    """
    s1 = states_n44[:, 0, :]
    s2 = states_n44[:, 1, :]
    out = states_n44[:, 2, :]
    pl = states_n44[:, 3, :]

    bc = 0.5 * (s1 + s2)
    q = pl[:, :2] - bc[:, :2]
    p = pl[:, 2:] - bc[:, 2:]

    r = np.hypot(q[:, 0], q[:, 1])
    v2 = p[:, 0] ** 2 + p[:, 1] ** 2
    a_p = 1.0 / (2.0 / r - v2 / MU_BIN)
    Lz = q[:, 0] * p[:, 1] - q[:, 1] * p[:, 0]
    ex = (p[:, 1] * Lz) / MU_BIN - q[:, 0] / r
    ey = -(p[:, 0] * Lz) / MU_BIN - q[:, 1] / r
    e_p = np.hypot(ex, ey)
    varpi_p = np.arctan2(ey, ex)

    # Outer equinoctial mean longitude lam_out relative to binary COM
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

    # Binary orbital separation & phase
    db = s2[:, :2] - s1[:, :2]
    a_b = np.hypot(db[:, 0], db[:, 1])
    lam_b = np.arctan2(db[:, 1], db[:, 0])

    theta_wrap = np.arctan2(
        np.sin(2.0 * (varpi_p - lam_out)),
        np.cos(2.0 * (varpi_p - lam_out)),
    )
    return {
        "a_p": a_p,
        "e_p": e_p,
        "ex": ex,
        "ey": ey,
        "varpi_p": varpi_p,
        "lam_out": lam_out,
        "a_b": a_b,
        "lam_b": lam_b,
        "theta_wrap": theta_wrap,
        "q": q,
        "p": p,
    }


def analyze_full_history(
    pre_states: np.ndarray,
    pre_t: np.ndarray,
    post_states: np.ndarray,
    post_t: np.ndarray,
) -> Dict[str, object]:
    """
    Concatenates pre-intervention history (0..1230 inclusive, using [:1230] + post[0..270]) and
    evaluates independent unwrapped evection angle centered on 6,000-12,000 yr median.
    """
    full_states = np.concatenate([pre_states[:1230], post_states], axis=0)
    full_t = np.concatenate([pre_t[:1230], post_t], axis=0)
    el = extract_elements_from_states(full_states)
    theta_unw = np.unwrap(el["theta_wrap"])
    mask_ref = (full_t >= 6000.0) & (full_t <= 12000.0)
    ref_med = float(np.median(theta_unw[mask_ref]))
    dtheta_deg = np.degrees(theta_unw - ref_med)

    mask_post6k = full_t >= 6000.0
    idxs = np.where(mask_post6k & (np.abs(dtheta_deg) > 180.0))[0]
    unlocked = len(idxs) > 0
    if unlocked:
        k = int(idxs[0])
        t_unlock_seg = float(full_t[k])
        seg_unlock = int(k)
        sign_unlock = 1 if dtheta_deg[k] > 0 else -1
        # Linear interpolation between k-1 and k for continuous crossing estimate
        y0, y1 = float(abs(dtheta_deg[k - 1])), float(abs(dtheta_deg[k]))
        frac = (180.0 - y0) / (y1 - y0) if y1 > y0 else 0.0
        t_unlock_interp = float(full_t[k - 1] + frac * (full_t[k] - full_t[k - 1]))
    else:
        t_unlock_seg = float("nan")
        t_unlock_interp = float("nan")
        seg_unlock = -1
        sign_unlock = 0

    post_slice = slice(1230, len(full_t))
    return {
        "ref_med_rad": ref_med,
        "full_t": full_t,
        "dtheta_deg": dtheta_deg,
        "e_p": el["e_p"],
        "a_p": el["a_p"],
        "lam_b": el["lam_b"],
        "q": el["q"],
        "unlocked": unlocked,
        "seg_unlock": seg_unlock,
        "t_unlock_seg": t_unlock_seg,
        "t_unlock_interp": t_unlock_interp,
        "sign_unlock": sign_unlock,
        "max_abs_dtheta_post1230": float(np.max(np.abs(dtheta_deg[post_slice]))),
        "dtheta_end": float(dtheta_deg[-1]),
        "e_max_post1230": float(np.max(el["e_p"][post_slice])),
        "e_end": float(el["e_p"][-1]),
        "a_min_post1230": float(np.min(el["a_p"][post_slice])),
        "a_max_post1230": float(np.max(el["a_p"][post_slice])),
    }


def _worker_run_long(job: Dict[str, object]) -> Dict[str, object]:
    t0_wall = time.perf_counter()
    engine = str(job["engine"])
    y0 = np.asarray(job["y0"], dtype=np.float64).reshape(16)
    t0 = float(job["t0"])
    n_segs = int(job["n_segs"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    mode = int(job["mode"])
    delta_w = float(job["delta_w"])
    ramp_dur = float(job["ramp_dur"])
    fixed_step = int(job["fixed_step"])
    h_fixed = float(job["h_fixed"])
    use_var_20d = int(job["use_var_20d"])

    out_states = np.empty((n_segs + 1, 16), dtype=np.float64)
    out_t = np.empty(n_segs + 1, dtype=np.float64)
    out_cl = np.empty(n_segs + 1, dtype=np.float64)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)

    if engine in ("s6_ref", "s6_nomath"):
        lib = _bind_s6(LIB_S6_REF if engine == "s6_ref" else LIB_S6_NOMATH)
        t_dur = seg_dt * n_segs
        lib.run_migrating_4body_var(
            y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            n_segs, t_dur, tau_ab, rtol, atol,
            mode, 11, 0, 1, delta_w, 0.0, 6,
            out_states.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_cl.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        out_t = out_t + t0
    else:
        lib = _bind_s7(LIB_S7)
        lib.run_segment_audit(
            y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            t0, n_segs, seg_dt, tau_ab, rtol, atol,
            mode, 11, 0, 1, delta_w, 0.0, use_var_20d, 6,
            ramp_dur, fixed_step, h_fixed,
            out_states.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_cl.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
        )

    states_44 = out_states.reshape(n_segs + 1, 4, 4)
    out_npz = str(job["out_npz"])
    np.savez_compressed(
        out_npz,
        states=states_44,
        time=out_t,
        cl=out_cl,
        tag=str(job["tag"]),
        engine=engine,
        rtol=rtol,
        atol=atol,
        mode=mode,
        delta_w=delta_w,
        ramp_dur=ramp_dur,
        fixed_step=fixed_step,
        h_fixed=h_fixed,
        guard_hits=int(gh.value),
        n_accept=int(na.value),
        n_reject=int(nr.value),
    )
    return {
        "tag": str(job["tag"]),
        "engine": engine,
        "archive": str(job["archive"]),
        "arm": str(job["arm"]),
        "rtol": rtol,
        "ramp_segs": float(job["ramp_segs"]),
        "fixed_step": fixed_step,
        "h_fixed": h_fixed,
        "out_npz": out_npz,
        "guard_hits": int(gh.value),
        "n_accept": int(na.value),
        "n_reject": int(nr.value),
        "wall_sec": time.perf_counter() - t0_wall,
    }


def _worker_run_local_dense(job: Dict[str, object]) -> Dict[str, object]:
    t0_wall = time.perf_counter()
    y0 = np.asarray(job["y0"], dtype=np.float64).reshape(16)
    t0 = float(job["t0"])
    seg_idx = int(job["seg_idx"])
    n_segments = int(job["n_segments"])
    t_end = float(job["t_end"])
    tau_ab = float(job["tau_ab"])
    window_yr = float(job["window_yr"])
    n_steps = int(job["n_steps"])
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    mode = int(job["mode"])
    delta_w = float(job["delta_w"])

    out_states = np.empty((n_steps + 1, 16), dtype=np.float64)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)

    lib = _bind_s7(LIB_S7)
    lib.run_burst_audit(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, seg_idx, n_segments, t_end, tau_ab,
        window_yr, n_steps, rtol, atol,
        mode, 11, 0, 1, delta_w, 0.0,
        out_states.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )

    t_grid = t0 + (window_yr * np.arange(n_steps + 1, dtype=np.float64)) / n_steps
    states_44 = out_states.reshape(n_steps + 1, 4, 4)

    # Also compute physical velocity dq/dt = p + dH_11:2/dp at every 100th sample + all segment boundaries
    sample_stride = 100
    eval_idxs = sorted(set(list(range(0, n_steps + 1, sample_stride)) + list(range(0, n_steps + 1, 1600))))
    phys_states = states_44[eval_idxs].copy()
    for pos, idx in enumerate(eval_idxs):
        st = states_44[idx]
        bc_q = 0.5 * (st[0, :2] + st[1, :2])
        bc_p = 0.5 * (st[0, 2:] + st[1, 2:])
        qx, qy = float(st[3, 0] - bc_q[0]), float(st[3, 1] - bc_q[1])
        px, py = float(st[3, 2] - bc_p[0]), float(st[3, 3] - bc_p[1])
        a_b = float(math.hypot(st[1, 0] - st[0, 0], st[1, 1] - st[0, 1]))
        lam_b = float(math.atan2(st[1, 1] - st[0, 1], st[1, 0] - st[0, 0]))
        hmod = ctypes.c_double(0.0)
        cdel = (ctypes.c_double * 4)()
        vm2 = ctypes.c_double(0.0)
        lib.eval_point_diagnostics(
            qx, qy, px, py, a_b, lam_b, float(t_grid[idx]),
            mode, 11, 0, delta_w, 0.0,
            ctypes.byref(hmod), cdel, ctypes.byref(vm2),
        )
        # dq/dt = p + dH_mod/dp = p + cdel[0:2]
        phys_states[pos, 3, 2] += float(cdel[0])
        phys_states[pos, 3, 3] += float(cdel[1])

    out_npz = str(job["out_npz"])
    # Save segment-boundary states + dense summary (keep file lean: save every 10th dense point + all 13 boundaries)
    np.savez_compressed(
        out_npz,
        t_boundary=t_grid[::1600],
        states_boundary=states_44[::1600],
        t_dense=t_grid,
        eval_idxs=np.array(eval_idxs, dtype=np.int64),
        phys_states_eval=phys_states,
        can_states_eval=states_44[eval_idxs],
        guard_hits=int(gh.value),
        n_accept=int(na.value),
        n_reject=int(nr.value),
    )

    # Full dense elements for Hann analysis (in-memory return of compact arrays)
    el = extract_elements_from_states(states_44)
    return {
        "tag": str(job["tag"]),
        "rtol": rtol,
        "t_grid": t_grid,
        "theta_wrap": el["theta_wrap"],
        "e_p": el["e_p"],
        "a_p": el["a_p"],
        "eval_idxs": np.array(eval_idxs, dtype=np.int64),
        "can_states_eval": states_44[eval_idxs],
        "phys_states_eval": phys_states,
        "guard_hits": int(gh.value),
        "n_accept": int(na.value),
        "n_reject": int(nr.value),
        "out_npz": out_npz,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def first_div_time(t: np.ndarray, dq: np.ndarray, thresh: float) -> float:
    idxs = np.where(dq > thresh)[0]
    return float(t[idxs[0]]) if len(idxs) > 0 else float("nan")


def main() -> None:
    t0_all = time.perf_counter()
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)

    print("=== [Stage 7 Part 1A] Compiling canonical_11to2_v2.c (ref & nomath) and canonical_s7.c ===", flush=True)
    comp_meta = compile_libraries()
    for k, v in comp_meta.items():
        print(f"  compiled {k:10s}: stderr='{v['stderr']}'", flush=True)

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    n_total_segs = 1500
    seg_dt = t_end / n_total_segs
    seg_start = 1230
    n_post_segs = n_total_segs - seg_start  # 270

    arc_coarse = np.load(COARSE_NPZ)
    arc_fine = np.load(FINE_NPZ)
    arc_off12 = np.load(OFF12_NPZ)

    archives = {
        "coarse": {
            "states": arc_coarse["states"][:, :4, :].astype(np.float64),
            "t": arc_coarse["t"].astype(np.float64),
        },
        "fine": {
            "states": arc_fine["states"][:, :4, :].astype(np.float64),
            "t": arc_fine["t"].astype(np.float64),
        },
    }

    # Verify independent angle reconstruction on raw Stage 6 archives (0..1500)
    print("\n--- Archive baseline self-check (raw Stage 6 inputs 0..1500) ---", flush=True)
    raw_arc_summary = {}
    for aname, ad in archives.items():
        an = analyze_full_history(ad["states"], ad["t"], ad["states"][1230:], ad["t"][1230:])
        raw_arc_summary[aname] = {
            "ref_med_rad": an["ref_med_rad"],
            "unlocked": an["unlocked"],
            "seg_unlock": an["seg_unlock"],
            "t_unlock_seg": an["t_unlock_seg"],
            "t_unlock_interp": an["t_unlock_interp"],
            "e_max_post1230": an["e_max_post1230"],
            "e_end": an["e_end"],
        }
        print(
            f"  raw {aname:6s}: unlocked={an['unlocked']} seg={an['seg_unlock']} "
            f"t_unlock={an['t_unlock_seg']:.2f} yr (interp {an['t_unlock_interp']:.2f}) e_end={an['e_end']:.4f}",
            flush=True,
        )

    # Also verify coarse_off_12.npz independent reconstruction
    off12_an = analyze_full_history(
        archives["coarse"]["states"], archives["coarse"]["t"],
        arc_off12["states"].astype(np.float64), arc_off12["time"].astype(np.float64),
    )
    print(
        f"  ref coarse_off_12.npz: unlocked={off12_an['unlocked']} seg={off12_an['seg_unlock']} "
        f"t_unlock={off12_an['t_unlock_seg']:.2f} yr (interp {off12_an['t_unlock_interp']:.2f}) "
        f"e_max={off12_an['e_max_post1230']:.4f} e_end={off12_an['e_end']:.4f}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # Build Part 1A.1 (Long-range exact replication) + 1A.3 (Sensitivity) jobs
    # ------------------------------------------------------------------
    jobs: List[Dict[str, object]] = []

    # 1A.1: Unmodified Stage 6 s6_ref + s7 audit (adaptive, immediate switch, 20D)
    for aname in ("coarse", "fine"):
        y0 = archives[aname]["states"][seg_start]
        t0 = float(archives[aname]["t"][seg_start])
        for rtol in (1e-12, 1e-13):
            rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
            for arm, mode, dw in (("base", MODE_BASELINE_4BODY, 0.0), ("off", MODE_SINGLE_HARMONIC, -1.0)):
                # Primary unmodified Stage 6 library (reference flags)
                jobs.append({
                    "group": "1A1_s6_ref",
                    "tag": f"s6ref_{aname}_{arm}_{rtag}",
                    "engine": "s6_ref",
                    "archive": aname,
                    "arm": arm,
                    "y0": y0, "t0": t0, "n_segs": n_post_segs, "seg_dt": seg_dt, "tau_ab": tau_ab,
                    "rtol": rtol, "atol": rtol / 100.0, "mode": mode, "delta_w": dw,
                    "ramp_segs": 0.0, "ramp_dur": 0.0, "fixed_step": 0, "h_fixed": 0.0, "use_var_20d": 1,
                    "out_npz": os.path.join(STATES_DIR, f"s6ref_{aname}_{arm}_{rtag}.npz"),
                })
                # Stage 7 audit library (identical adaptive 20D + guard & step counters)
                jobs.append({
                    "group": "1A1_s7_audit",
                    "tag": f"s7aud_{aname}_{arm}_{rtag}",
                    "engine": "s7",
                    "archive": aname,
                    "arm": arm,
                    "y0": y0, "t0": t0, "n_segs": n_post_segs, "seg_dt": seg_dt, "tau_ab": tau_ab,
                    "rtol": rtol, "atol": rtol / 100.0, "mode": mode, "delta_w": dw,
                    "ramp_segs": 0.0, "ramp_dur": 0.0, "fixed_step": 0, "h_fixed": 0.0, "use_var_20d": 1,
                    "out_npz": os.path.join(STATES_DIR, f"s7aud_{aname}_{arm}_{rtag}.npz"),
                })
        # Compiler flag check (-fno-math-errno -fno-trapping-math) on coarse off tol12/tol13
        if aname == "coarse":
            for rtol in (1e-12, 1e-13):
                rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
                jobs.append({
                    "group": "1A1_s6_nomath",
                    "tag": f"s6nomath_{aname}_off_{rtag}",
                    "engine": "s6_nomath",
                    "archive": aname,
                    "arm": "off",
                    "y0": y0, "t0": t0, "n_segs": n_post_segs, "seg_dt": seg_dt, "tau_ab": tau_ab,
                    "rtol": rtol, "atol": rtol / 100.0, "mode": MODE_SINGLE_HARMONIC, "delta_w": -1.0,
                    "ramp_segs": 0.0, "ramp_dur": 0.0, "fixed_step": 0, "h_fixed": 0.0, "use_var_20d": 1,
                    "out_npz": os.path.join(STATES_DIR, f"s6nomath_{aname}_off_{rtag}.npz"),
                })

        # 1A.3 (i) Smooth 2-segment cosine ramp on off (tol12 & tol13)
        for rtol in (1e-12, 1e-13):
            rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
            jobs.append({
                "group": "1A3_ramp2",
                "tag": f"ramp2_{aname}_off_{rtag}",
                "engine": "s7",
                "archive": aname,
                "arm": "off_ramp2",
                "y0": y0, "t0": t0, "n_segs": n_post_segs, "seg_dt": seg_dt, "tau_ab": tau_ab,
                "rtol": rtol, "atol": rtol / 100.0, "mode": MODE_SINGLE_HARMONIC, "delta_w": -1.0,
                "ramp_segs": 2.0, "ramp_dur": 2.0 * seg_dt, "fixed_step": 0, "h_fixed": 0.0, "use_var_20d": 1,
                "out_npz": os.path.join(STATES_DIR, f"ramp2_{aname}_off_{rtag}.npz"),
            })

        # 1A.3 (ii) Fixed-step RK8 identical massive-body driver (16D, h_fixed = 0.0008 yr -> ~65 RK8 steps/binary orbit)
        for arm, mode, dw in (("base_fix", MODE_BASELINE_4BODY, 0.0), ("off_fix", MODE_SINGLE_HARMONIC, -1.0)):
            jobs.append({
                "group": "1A3_fixed_driver",
                "tag": f"fix8e4_{aname}_{arm}",
                "engine": "s7",
                "archive": aname,
                "arm": arm,
                "y0": y0, "t0": t0, "n_segs": n_post_segs, "seg_dt": seg_dt, "tau_ab": tau_ab,
                "rtol": 1e-13, "atol": 1e-15, "mode": mode, "delta_w": dw,
                "ramp_segs": 0.0, "ramp_dur": 0.0, "fixed_step": 1, "h_fixed": 0.0008, "use_var_20d": 0,
                "out_npz": os.path.join(STATES_DIR, f"fix8e4_{aname}_{arm}.npz"),
            })

    print(f"\n--- Launching {len(jobs)} Part 1A.1 + 1A.3 trajectories on 4 workers ---", flush=True)
    res_by_tag: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_run_long, jb): jb for jb in jobs}
        for fut in as_completed(futs):
            r = fut.result()
            res_by_tag[r["tag"]] = r
            print(
                f"  done {r['tag']:28s} | gh={r['guard_hits']} acc={r['n_accept']} rej={r['n_reject']} | {r['wall_sec']:.1f}s",
                flush=True,
            )

    # Analyze all long-range trajectories
    long_rows = []
    sens_rows = []
    analyses: Dict[str, Dict[str, object]] = {}
    for jb in jobs:
        tag = str(jb["tag"])
        r = res_by_tag[tag]
        d = np.load(r["out_npz"])
        aname = str(jb["archive"])
        an = analyze_full_history(
            archives[aname]["states"], archives[aname]["t"],
            d["states"], d["time"],
        )
        analyses[tag] = an

        # Compare against reference coarse_off_12.npz if applicable
        max_pos_diff_vs_ref = float("nan")
        if aname == "coarse" and "off" in str(jb["arm"]):
            max_pos_diff_vs_ref = float(np.max(np.abs(d["states"][:, 3, :2] - arc_off12["states"][:, 3, :2])))

        row = {
            "group": str(jb["group"]),
            "tag": tag,
            "engine": str(jb["engine"]),
            "archive": aname,
            "arm": str(jb["arm"]),
            "rtol": float(jb["rtol"]),
            "ramp_segs": float(jb["ramp_segs"]),
            "fixed_step": int(jb["fixed_step"]),
            "h_fixed": float(jb["h_fixed"]),
            "unlocked": bool(an["unlocked"]),
            "seg_unlock": int(an["seg_unlock"]),
            "t_unlock_seg": float(an["t_unlock_seg"]),
            "t_unlock_interp": float(an["t_unlock_interp"]),
            "sign_unlock": int(an["sign_unlock"]),
            "max_abs_dtheta_post1230": float(an["max_abs_dtheta_post1230"]),
            "dtheta_end": float(an["dtheta_end"]),
            "e_max_post1230": float(an["e_max_post1230"]),
            "e_end": float(an["e_end"]),
            "a_min_post1230": float(an["a_min_post1230"]),
            "a_max_post1230": float(an["a_max_post1230"]),
            "guard_hits": int(r["guard_hits"]),
            "n_accept": int(r["n_accept"]),
            "n_reject": int(r["n_reject"]),
            "max_pos_diff_vs_codex_off12": max_pos_diff_vs_ref,
            "wall_sec": float(r["wall_sec"]),
        }
        if str(jb["group"]).startswith("1A1"):
            long_rows.append(row)
        else:
            sens_rows.append(row)

    # Compute paired base-vs-off divergence & massive-body binary phase diff max |d_lam_b|
    pair_audits = []
    pair_specs = [
        ("s6ref", "coarse", "tol12", "s6ref_coarse_base_tol12", "s6ref_coarse_off_tol12"),
        ("s6ref", "coarse", "tol13", "s6ref_coarse_base_tol13", "s6ref_coarse_off_tol13"),
        ("s6ref", "fine", "tol12", "s6ref_fine_base_tol12", "s6ref_fine_off_tol12"),
        ("s6ref", "fine", "tol13", "s6ref_fine_base_tol13", "s6ref_fine_off_tol13"),
        ("s7aud", "coarse", "tol12", "s7aud_coarse_base_tol12", "s7aud_coarse_off_tol12"),
        ("s7aud", "coarse", "tol13", "s7aud_coarse_base_tol13", "s7aud_coarse_off_tol13"),
        ("s7aud", "fine", "tol12", "s7aud_fine_base_tol12", "s7aud_fine_off_tol12"),
        ("s7aud", "fine", "tol13", "s7aud_fine_base_tol13", "s7aud_fine_off_tol13"),
        ("ramp2", "coarse", "tol12", "s7aud_coarse_base_tol12", "ramp2_coarse_off_tol12"),
        ("ramp2", "coarse", "tol13", "s7aud_coarse_base_tol13", "ramp2_coarse_off_tol13"),
        ("ramp2", "fine", "tol12", "s7aud_fine_base_tol12", "ramp2_fine_off_tol12"),
        ("ramp2", "fine", "tol13", "s7aud_fine_base_tol13", "ramp2_fine_off_tol13"),
        ("fixed_driver", "coarse", "h8e4", "fix8e4_coarse_base_fix", "fix8e4_coarse_off_fix"),
        ("fixed_driver", "fine", "h8e4", "fix8e4_fine_base_fix", "fix8e4_fine_off_fix"),
    ]
    for label, aname, tlab, btag, otag in pair_specs:
        ab = analyses[btag]
        ao = analyses[otag]
        t_post = ab["full_t"][1230:]
        dq = np.hypot(ao["q"][1230:, 0] - ab["q"][1230:, 0], ao["q"][1230:, 1] - ab["q"][1230:, 1])
        dlb = np.abs(np.arctan2(np.sin(ao["lam_b"][1230:] - ab["lam_b"][1230:]), np.cos(ao["lam_b"][1230:] - ab["lam_b"][1230:])))
        # Also compare tol12 vs tol13 binary phase if relevant
        pair_audits.append({
            "pair": f"{label}_{aname}_{tlab}",
            "base_tag": btag,
            "off_tag": otag,
            "t_unlock_base": float(ab["t_unlock_seg"]),
            "t_unlock_off": float(ao["t_unlock_seg"]),
            "delta_t_unlock": float(ao["t_unlock_seg"] - ab["t_unlock_seg"]) if (ab["unlocked"] and ao["unlocked"]) else float("nan"),
            "off_unlocked": bool(ao["unlocked"]),
            "t_div_1e6_au": first_div_time(t_post, dq, 1e-6),
            "t_div_1e3_au": first_div_time(t_post, dq, 1e-3),
            "t_div_1e2_au": first_div_time(t_post, dq, 1e-2),
            "max_abs_dlam_b_rad": float(np.max(dlb)),
            "end_abs_dlam_b_rad": float(dlb[-1]),
        })

    # Also compare s6ref vs s7aud exact consistency & tol12 vs tol13 binary phase separation on coarse off
    cross_diffs = {}
    for aname in ("coarse", "fine"):
        for arm in ("base", "off"):
            for rtag in ("tol12", "tol13"):
                a1 = np.load(res_by_tag[f"s6ref_{aname}_{arm}_{rtag}"]["out_npz"])["states"]
                a2 = np.load(res_by_tag[f"s7aud_{aname}_{arm}_{rtag}"]["out_npz"])["states"]
                cross_diffs[f"s6ref_vs_s7aud_{aname}_{arm}_{rtag}"] = float(np.max(np.abs(a1 - a2)))
    for rtag in ("tol12", "tol13"):
        a1 = np.load(res_by_tag[f"s6ref_coarse_off_{rtag}"]["out_npz"])["states"]
        a2 = np.load(res_by_tag[f"s6nomath_coarse_off_{rtag}"]["out_npz"])["states"]
        cross_diffs[f"s6ref_vs_s6nomath_coarse_off_{rtag}"] = float(np.max(np.abs(a1 - a2)))

    # Tol12 vs tol13 binary phase drift on coarse off
    a12 = analyses["s6ref_coarse_off_tol12"]
    a13 = analyses["s6ref_coarse_off_tol13"]
    dlb_12_13 = np.abs(np.arctan2(np.sin(a12["lam_b"][1230:] - a13["lam_b"][1230:]), np.cos(a12["lam_b"][1230:] - a13["lam_b"][1230:])))
    cross_diffs["coarse_off_tol12_vs_tol13_max_dlam_b_rad"] = float(np.max(dlb_12_13))
    cross_diffs["coarse_off_tol12_vs_tol13_end_dlam_b_rad"] = float(dlb_12_13[-1])

    # ------------------------------------------------------------------
    # Part 1A.2: Local dense restart from coarse_off_12.npz states[258] (seg 1,488 -> 1,500)
    # ------------------------------------------------------------------
    print("\n--- Launching Part 1A.2 Local Dense Restart (seg 1,488 -> 1,500, 1,600 pts/seg = 19,200 pts) ---", flush=True)
    y_1488 = arc_off12["states"][258].astype(np.float64)
    t_1488 = float(arc_off12["time"][258])
    window_yr = t_end - t_1488
    pts_per_seg = 1600
    n_local_segs = 12
    n_local_steps = pts_per_seg * n_local_segs  # 19200

    local_jobs = []
    for rtol in (1e-12, 1e-13):
        rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
        local_jobs.append({
            "tag": f"local_off12_s1488_{rtag}",
            "y0": y_1488,
            "t0": t_1488,
            "seg_idx": 1488,
            "n_segments": n_total_segs,
            "t_end": t_end,
            "tau_ab": tau_ab,
            "window_yr": window_yr,
            "n_steps": n_local_steps,
            "rtol": rtol,
            "atol": rtol / 100.0,
            "mode": MODE_SINGLE_HARMONIC,
            "delta_w": -1.0,
            "out_npz": os.path.join(STATES_DIR, f"local_off12_s1488_{rtag}.npz"),
        })

    local_res = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(_worker_run_local_dense, jb): jb for jb in local_jobs}
        for fut in as_completed(futs):
            r = fut.result()
            local_res[r["tag"]] = r
            print(
                f"  done {r['tag']:26s} | gh={r['guard_hits']} acc={r['n_accept']} rej={r['n_reject']} | {r['wall_sec']:.1f}s",
                flush=True,
            )

    # Anchor continuous phase at seg 1488 from off12_an["dtheta_deg"][1488]
    ref_med_coarse = float(off12_an["ref_med_rad"])
    dtheta_at_1488_rad = math.radians(float(off12_an["dtheta_deg"][1488]))

    local_rows = []
    local_summary = {}
    hann_w = np.hanning(pts_per_seg + 1)
    hann_w = hann_w / np.sum(hann_w)

    for rtag in ("tol12", "tol13"):
        r = local_res[f"local_off12_s1488_{rtag}"]
        t_grid = r["t_grid"]
        theta_unw = np.unwrap(r["theta_wrap"])
        # Shift by integer multiple of 2*pi so point 0 matches dtheta_at_1488_rad + ref_med_coarse
        raw0 = float(theta_unw[0] - ref_med_coarse)
        k2pi = round((dtheta_at_1488_rad - raw0) / (2.0 * math.pi))
        dtheta_rad = (theta_unw - ref_med_coarse) + k2pi * 2.0 * math.pi
        dtheta_deg = np.degrees(dtheta_rad)
        e_p = r["e_p"]
        a_p = r["a_p"]

        # 1. Segment-boundary crossing (13 points: seg 1488..1500)
        b_idx = np.arange(0, n_local_steps + 1, pts_per_seg)
        b_t = t_grid[b_idx]
        b_dth = dtheta_deg[b_idx]
        b_hit = np.where(np.abs(b_dth) > 180.0)[0]
        b_unlocked = len(b_hit) > 0
        b_t_cross = float(b_t[b_hit[0]]) if b_unlocked else float("nan")
        b_sign = (1 if b_dth[b_hit[0]] > 0 else -1) if b_unlocked else 0

        # 2. Per-segment Hann-weighted co-rotating eccentricity vector W_k = <e_p * exp(i * dtheta / 2)>_Hann
        #    Note: theta = 2*(varpi_p - lam_out), so half-angle dtheta/2 rotates smoothly through +-90 deg
        #    when dtheta crosses +-180 deg (avoids 2*pi ambiguity in perihelion vs aphelion).
        seg_hann_t = []
        seg_hann_ang = []
        seg_hann_amp = []
        for ks in range(n_local_segs):
            i0 = ks * pts_per_seg
            i1 = i0 + pts_per_seg + 1
            z_seg = e_p[i0:i1] * np.exp(1j * 0.5 * dtheta_rad[i0:i1])
            Wk = complex(np.sum(hann_w * z_seg))
            seg_hann_t.append(float(0.5 * (t_grid[i0] + t_grid[i1 - 1])))
            seg_hann_amp.append(float(abs(Wk)))
            seg_hann_ang.append(float(np.angle(Wk)))
        seg_hann_dtheta_deg = np.degrees(2.0 * np.unwrap(np.array(seg_hann_ang)))
        # Align branch to start near dtheta_at_1488_rad
        shift_h = round((math.degrees(dtheta_at_1488_rad) - float(seg_hann_dtheta_deg[0])) / 360.0) * 360.0
        seg_hann_dtheta_deg = seg_hann_dtheta_deg + shift_h

        # Continuous sliding 1-segment Hann convolution for exact crossing time
        z_all = e_p * np.exp(1j * 0.5 * dtheta_rad)
        W_slide = np.convolve(z_all, hann_w, mode="valid")
        t_slide = t_grid[pts_per_seg // 2 : pts_per_seg // 2 + len(W_slide)]
        ang_slide = np.degrees(2.0 * np.unwrap(np.angle(W_slide)))
        shift_s = round((float(seg_hann_dtheta_deg[0]) - float(ang_slide[0])) / 360.0) * 360.0
        ang_slide = ang_slide + shift_s

        s_hit = np.where(np.abs(ang_slide) > 180.0)[0]
        s_unlocked = len(s_hit) > 0
        s_t_cross = float(t_slide[s_hit[0]]) if s_unlocked else float("nan")
        s_sign = (1 if ang_slide[s_hit[0]] > 0 else -1) if s_unlocked else 0

        # 3. Canonical momentum p vs physical velocity dq/dt = p + dH_11:2/dp
        el_can = extract_elements_from_states(r["can_states_eval"])
        el_phys = extract_elements_from_states(r["phys_states_eval"])
        diff_th_rad = np.arctan2(
            np.sin(el_phys["theta_wrap"] - el_can["theta_wrap"]),
            np.cos(el_phys["theta_wrap"] - el_can["theta_wrap"]),
        )
        max_diff_theta_deg = float(np.max(np.abs(np.degrees(diff_th_rad))))
        max_diff_e = float(np.max(np.abs(el_phys["e_p"] - el_can["e_p"])))
        max_diff_a = float(np.max(np.abs(el_phys["a_p"] - el_can["a_p"])))

        # Save per-segment Hann rows for plotting and CSV audit
        for ks in range(n_local_segs):
            local_rows.append({
                "rtol": r["rtol"],
                "rtag": rtag,
                "seg_start": 1488 + ks,
                "seg_end": 1489 + ks,
                "t_mid": seg_hann_t[ks],
                "t_boundary_end": float(b_t[ks + 1]),
                "dtheta_boundary_end_deg": float(b_dth[ks + 1]),
                "dtheta_hann_deg": float(seg_hann_dtheta_deg[ks]),
                "hann_e_amp": float(seg_hann_amp[ks]),
            })

        local_summary[rtag] = {
            "rtol": r["rtol"],
            "guard_hits": int(r["guard_hits"]),
            "n_accept": int(r["n_accept"]),
            "n_reject": int(r["n_reject"]),
            "e_min": float(np.min(e_p)),
            "e_max": float(np.max(e_p)),
            "a_min": float(np.min(a_p)),
            "a_max": float(np.max(a_p)),
            "guard_domain_clean": bool((r["guard_hits"] == 0) and (np.max(e_p) < 0.44) and (np.min(a_p) > 0.0) and (np.max(a_p) < 5.0)),
            "boundary_unlocked": b_unlocked,
            "boundary_t_cross": b_t_cross,
            "boundary_sign": b_sign,
            "hann_unlocked": s_unlocked,
            "hann_t_cross": s_t_cross,
            "hann_sign": s_sign,
            "hann_t_diff_vs_23129": float(s_t_cross - 23129.0) if s_unlocked else float("nan"),
            "hann_max_abs_deg": float(np.max(np.abs(ang_slide))),
            "hann_end_deg": float(ang_slide[-1]),
            "max_phys_minus_can_theta_deg": max_diff_theta_deg,
            "max_phys_minus_can_e": max_diff_e,
            "max_phys_minus_can_a": max_diff_a,
        }
        print(
            f"  local {rtag}: b_unlock={b_unlocked} ({b_t_cross:.2f} yr), "
            f"hann_unlock={s_unlocked} ({s_t_cross:.2f} yr, diff_23129={s_t_cross - 23129.0:+.2f} yr), "
            f"max|phys-can|_theta={max_diff_theta_deg:.4e} deg, e_max={np.max(e_p):.4f}, gh={r['guard_hits']}",
            flush=True,
        )

    # Evaluate frozen local gate
    l12 = local_summary["tol12"]
    l13 = local_summary["tol13"]
    local_gate_pass = bool(
        l12["hann_unlocked"]
        and l13["hann_unlocked"]
        and (l12["hann_sign"] == l13["hann_sign"])
        and (abs(l12["hann_t_diff_vs_23129"]) <= seg_dt)
        and (abs(l13["hann_t_diff_vs_23129"]) <= seg_dt)
        and l12["guard_domain_clean"]
        and l13["guard_domain_clean"]
    )

    # Save CSVs and master JSON
    df_long = pd.DataFrame(long_rows).sort_values(["archive", "engine", "rtol", "arm"])
    df_sens = pd.DataFrame(sens_rows).sort_values(["archive", "group", "rtol", "arm"])
    df_local = pd.DataFrame(local_rows)
    df_pairs = pd.DataFrame(pair_audits)

    df_long.to_csv(os.path.join(DATA_DIR, "p1a_long_range.csv"), index=False)
    df_sens.to_csv(os.path.join(DATA_DIR, "p1a_sensitivity.csv"), index=False)
    df_local.to_csv(os.path.join(DATA_DIR, "p1a_local_dense.csv"), index=False)
    df_pairs.to_csv(os.path.join(DATA_DIR, "p1a_pair_divergence.csv"), index=False)

    summary = {
        "compile_meta": comp_meta,
        "seg_dt_yr": seg_dt,
        "raw_archives": raw_arc_summary,
        "codex_coarse_off_12_ref": {
            "unlocked": off12_an["unlocked"],
            "seg_unlock": off12_an["seg_unlock"],
            "t_unlock_seg": off12_an["t_unlock_seg"],
            "t_unlock_interp": off12_an["t_unlock_interp"],
            "e_max_post1230": off12_an["e_max_post1230"],
            "e_end": off12_an["e_end"],
        },
        "cross_diffs": cross_diffs,
        "local_dense_1488": local_summary,
        "local_gate_pass": local_gate_pass,
        "pair_audits": pair_audits,
        "total_wall_sec": time.perf_counter() - t0_all,
    }
    with open(os.path.join(DATA_DIR, "p1a_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== Part 1A Complete in {summary['total_wall_sec']:.1f}s | local_gate_pass={local_gate_pass} ===", flush=True)


if __name__ == "__main__":
    main()
