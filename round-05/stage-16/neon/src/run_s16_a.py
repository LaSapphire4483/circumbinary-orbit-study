#!/usr/bin/env python3
"""
Round 05 Stage 16 Part A (Neon Independent) — Verification of Five-Hour Return,
243-Day Sampling Dispute (P-B1b Audit), and Stage 15 Y/D Separation Claims.

Strictly separates three evidence layers:
  Layer 1 (Archival Rescoring): A1 (8 B1 archives @ 64..32k + 1/5 P0 boxcars),
          A2 (full P-B1b audit vs B1-preregistered.csv),
          A4 (8 B2 archives @ 1, 64, 256/seg vs B-separation.csv).
  Layer 2 (Original-Code Every-Step Replays): A3 restarts of F 1383, X 1422, X 1423
          using Neon's RK8 (primary) and Codex's sealed Stage 15 stage.c (labeled separately).
  Layer 3 (Independent Every-Step Scoring & Offset Sweep): independent C observer
          verified line-by-line against post-late.csv + full origin-offset sweep.
"""

from __future__ import annotations

import ctypes
import hashlib
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE16_DIR = REPO_ROOT / "round-05" / "stage-16" / "neon"
DATA_DIR = STAGE16_DIR / "data"

S12_SHARED = REPO_ROOT / "round-05" / "stage-12" / "shared"
S15_SHARED = REPO_ROOT / "round-05" / "stage-15" / "shared"
S14_NEON = REPO_ROOT / "round-05" / "stage-14" / "neon"
S14_CODEX = REPO_ROOT / "round-05" / "stage-14" / "codex"
S15_NEON = REPO_ROOT / "round-05" / "stage-15" / "neon"
S15_CODEX = REPO_ROOT / "round-05" / "stage-15" / "codex"
S15_XREV = REPO_ROOT / "round-05" / "stage-15" / "cross-review"
S7_PRE = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

S12_CACHE = Path("/tmp/s12_ephem_cache")
S15_CACHE = Path("/tmp/s15_ephem_cache")
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s16_a"
)
NEON_C_SRC = STAGE16_DIR / "src" / "rk8_s16a.c"
NEON_SO = SCRATCH_DIR / "librk8_s16a.so"
CODEX_SO = SCRATCH_DIR / "libcodex_s15_sealed.so"

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
P0_YR = math.sqrt(0.3 ** 3)
DAYS_PER_YR = 365.25
HRS_PER_DAY = 24.0
SEG_1230 = 1230
SEG_1300 = 1300
SEG_1500 = 1500

ARM_WEIGHTS = {
    "full":   (0.0,  0.0),
    "drop10": (-1.0, 0.0),
    "drop11": (0.0, -1.0),
    "both":   (-1.0, -1.0),
}
ARM_CODE = {"full": "F", "drop10": "X", "drop11": "Y", "both": "D"}
CODEX_ARM_MASK = {"full": 0, "drop10": 1, "drop11": 2, "both": 3}


def ensure_neon_lib(force_rebuild: bool = True) -> ctypes.CDLL:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    if force_rebuild or not NEON_SO.exists():
        cmd = [
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
            "-shared", "-fPIC", str(NEON_C_SRC), "-lm", "-o", str(NEON_SO),
        ]
        subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(NEON_SO))
    lib.get_cells_nbytes.argtypes = []
    lib.get_cells_nbytes.restype = ctypes.c_size_t
    lib.eval_harm_s16a_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_harm_s16a_d.restype = ctypes.c_double
    lib.run_everystep_rk8_s16a.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int32),
    ]
    lib.run_everystep_rk8_s16a.restype = ctypes.c_int
    lib.eval_obs_series_s16a.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_obs_series_s16a.restype = ctypes.c_int
    return lib


def ensure_codex_sealed_lib() -> ctypes.CDLL:
    """Compile Codex's unmodified archived Stage 15 stage.c into scratch (read-only sealed replay)."""
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    cmd = [
        "sh", str(S12_SHARED / "compile.sh"), "-fPIC", "-shared",
        "-I", str(S12_SHARED), "-I", str(S15_CODEX / "src"),
        str(S15_CODEX / "src" / "stage.c"), "-o", str(CODEX_SO),
    ]
    subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(CODEX_SO))
    v = ctypes.c_void_p
    i = ctypes.c_int
    lib.segment15.argtypes = [v, i, i, i] + [v] * 8
    lib.segment15.restype = i
    return lib


def outer_angle_wrapped(states: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    bc = 0.5 * (states[:, 0, :] + states[:, 1, :])
    rp = states[:, 3, :2] - bc[:, :2]
    vp = states[:, 3, 2:] - bc[:, 2:]
    r = np.hypot(rp[:, 0], rp[:, 1])
    v2 = vp[:, 0] ** 2 + vp[:, 1] ** 2
    a_p = 1.0 / (2.0 / r - v2 / G_ASTRO)
    h_p = rp[:, 0] * vp[:, 1] - rp[:, 1] * vp[:, 0]
    ex = (vp[:, 1] * h_p) / G_ASTRO - rp[:, 0] / r
    ey = -(vp[:, 0] * h_p) / G_ASTRO - rp[:, 1] / r
    e_p = np.hypot(ex, ey)
    varpi_p = np.arctan2(ey, ex)

    ro = states[:, 2, :2] - bc[:, :2]
    vo = states[:, 2, 2:] - bc[:, 2:]
    R = np.hypot(ro[:, 0], ro[:, 1])
    mu_o = 1.03 * G_ASTRO
    a_o = 1.0 / (2.0 / R - (vo[:, 0] ** 2 + vo[:, 1] ** 2) / mu_o)
    H_o = ro[:, 0] * vo[:, 1] - ro[:, 1] * vo[:, 0]
    kx = (vo[:, 1] * H_o) / mu_o - ro[:, 0] / R
    ky = -(vo[:, 0] * H_o) / mu_o - ro[:, 1] / R
    beta_o = 1.0 / (1.0 + np.sqrt(1.0 - kx ** 2 - ky ** 2))
    Se_o = (ro[:, 0] * vo[:, 0] + ro[:, 1] * vo[:, 1]) / np.sqrt(mu_o * a_o)
    lam_o = np.arctan2(
        ro[:, 1] / a_o + ky + beta_o * Se_o * kx,
        ro[:, 0] / a_o + kx - beta_o * Se_o * ky,
    ) - Se_o
    return 2.0 * (varpi_p - lam_o), e_p, a_p


def load_base_history() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    pre = np.load(S7_PRE / "pre1230_own_p09.npz")
    post = np.load(S8_POST / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    assert np.array_equal(pre_s[SEG_1230], post_s[0])
    hist_s = np.concatenate([pre_s[:SEG_1230], post_s[:71]], axis=0)
    hist_t = np.concatenate([pre_t[:SEG_1230], post_t[:71]], axis=0)

    a12 = np.fromfile(S12_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert np.array_equal(a12[-1], a15[0])
    q12 = a12[::65, :, :, 0].copy()  # (201, 3, 4)
    q15 = a15[::65, :, :, 0].copy()  # (401, 3, 4)
    assert np.array_equal(q12[0], hist_s[SEG_1300, :3, :])

    th_w, _, _ = outer_angle_wrapped(hist_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    ref_med = float(np.median(th_u[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    return hist_s, hist_t, q12, q15, ref_med


def load_s14_edges_and_dense64(team: str, arm: str, n_st: int) -> Tuple[np.ndarray, np.ndarray]:
    if team == "N":
        z = np.load(S14_NEON / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
        return z["planet_edges"].astype(np.float64), z["planet_dense"].astype(np.float64)
    else:
        z = np.load(S14_CODEX / "data" / f"{arm}_{n_st}.npz")
        return z["state"][:, :, 0].astype(np.float64), z["dense"][:, :, :, 0].astype(np.float64)


def load_s15_b1(team: str, arm: str, n_st: int) -> Tuple[np.ndarray, np.ndarray]:
    if team == "N":
        z = np.load(S15_NEON / "data" / "b1_states" / f"b15_b1_{arm}_{n_st}.npz")
        return z["planet_edges"].astype(np.float64), z["planet_dense"].astype(np.float64)
    else:
        z = np.load(S15_CODEX / "data" / f"{arm}_{n_st}.npz")
        return z["state"].astype(np.float64), z["dense"].astype(np.float64)


def load_s15_b2(team: str, arm: str, n_st: int) -> Tuple[np.ndarray, np.ndarray]:
    if team == "N":
        z = np.load(S15_NEON / "data" / "b2_states" / f"b15_b2_{arm}_rk8_kahan_{n_st}.npz")
        return z["planet_edges"].astype(np.float64), z["planet_dense"].astype(np.float64)
    else:
        z = np.load(S15_CODEX / "data" / f"{arm}_{n_st}.npz")
        return z["state"].astype(np.float64), z["dense"].astype(np.float64)


def edge_offsets_from_s14(
    hist_s: np.ndarray, q12: np.ndarray, ref_med: float,
    pe14: np.ndarray, dw10: float, dw11: float, lib: ctypes.CDLL
) -> Tuple[np.ndarray, np.ndarray]:
    """Return unwrapped canonical & physical angle offsets (rad, minus ref_med) on edges 1300..1500."""
    post = np.empty((201, 4, 4), dtype=np.float64)
    post[:, :3, :] = q12
    post[:, 3, :] = pe14
    full_c = np.concatenate([hist_s[:SEG_1300], post], axis=0)
    th_wc, _, _ = outer_angle_wrapped(full_c)
    inc_c = np.diff(th_wc)
    th_uc = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc_c), np.cos(inc_c)))])
    off_c = th_uc[SEG_1300:] - ref_med

    if dw10 == 0.0 and dw11 == 0.0:
        return off_c, off_c.copy()

    post_p = post.copy()
    g = (ctypes.c_double * 4)()
    for idx in range(1, 201):
        st = post[idx]
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        dvx, dvy = 0.0, 0.0
        if dw10 != 0.0:
            lib.eval_harm_s16a_d(qx, qy, px, py, a_b, lam_b, 10, float(dw10), g)
            dvx += float(g[2]); dvy += float(g[3])
        if dw11 != 0.0:
            lib.eval_harm_s16a_d(qx, qy, px, py, a_b, lam_b, 11, float(dw11), g)
            dvx += float(g[2]); dvy += float(g[3])
        post_p[idx, 3, 2] += dvx
        post_p[idx, 3, 3] += dvy
    full_p = np.concatenate([hist_s[:SEG_1300], post_p], axis=0)
    th_wp, _, _ = outer_angle_wrapped(full_p)
    inc_p = np.diff(th_wp)
    th_up = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc_p), np.cos(inc_p)))])
    off_p = th_up[SEG_1300:] - ref_med
    return off_c, off_p


def unwrap_from_offset(th_w: np.ndarray, start_offset_rad: float) -> np.ndarray:
    inc = np.diff(th_w)
    th_u = np.concatenate([[start_offset_rad], start_offset_rad + np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    return np.degrees(th_u)


def centered_boxcar(y: np.ndarray, win: int) -> np.ndarray:
    assert win >= 1 and win % 2 == 1
    out = np.full_like(y, np.nan, dtype=np.float64)
    half = win // 2
    cs = np.concatenate([[0.0], np.cumsum(y, dtype=np.float64)])
    out[half:len(y) - half] = (cs[win:] - cs[:-win]) / float(win)
    return out


def extract_visits(seg_pos: np.ndarray, dth_deg: np.ndarray) -> Dict[str, object]:
    """Extract first/last exit, all return visits with BOTH lower (inside-span) & upper (outside-bracket) durations."""
    valid = np.isfinite(dth_deg)
    s_v = seg_pos[valid]
    y_v = dth_deg[valid]
    above = np.abs(y_v) > 180.0
    hits = np.flatnonzero(above)
    if len(hits) == 0:
        return {
            "crossed": False, "first_prev": -1.0, "first_pos": -1.0, "sign": 0,
            "last_exit": -1.0, "n_returns": 0, "visits": [],
            "max_lower_days": 0.0, "max_upper_days": 0.0, "max_detect_diff_days": 0.0,
            "max_depth_deg": 0.0,
        }
    k0 = int(hits[0])
    cdir = 1 if y_v[k0] > 0.0 else -1
    entries = [k0]
    visits = []
    in_start = -1
    for i in range(k0 + 1, len(above)):
        if (not above[i]) and above[i - 1]:
            in_start = i
        elif above[i] and (not above[i - 1]):
            entries.append(i)
            if in_start >= 0:
                in_end = i - 1
                depth = float(180.0 - np.min(np.abs(y_v[in_start:i])))
                lower_segs = float(s_v[in_end] - s_v[in_start])
                upper_segs = float(s_v[i] - s_v[in_start - 1])
                det_segs = float(s_v[i] - s_v[in_start])
                visits.append({
                    "prev_out": float(s_v[in_start - 1]),
                    "first_in": float(s_v[in_start]),
                    "last_in": float(s_v[in_end]),
                    "next_out": float(s_v[i]),
                    "n_inside_pts": int(i - in_start),
                    "depth_deg": depth,
                    "lower_days": lower_segs * H_SEG * DAYS_PER_YR,
                    "upper_days": upper_segs * H_SEG * DAYS_PER_YR,
                    "det_diff_days": det_segs * H_SEG * DAYS_PER_YR,
                    "truncated": False,
                })
                in_start = -1
    if in_start >= 0:
        in_end = len(above) - 1
        depth = float(180.0 - np.min(np.abs(y_v[in_start:])))
        lower_segs = float(s_v[in_end] - s_v[in_start])
        upper_segs = float(s_v[in_end] - s_v[in_start - 1])
        visits.append({
            "prev_out": float(s_v[in_start - 1]),
            "first_in": float(s_v[in_start]),
            "last_in": float(s_v[in_end]),
            "next_out": float("nan"),
            "n_inside_pts": int(len(above) - in_start),
            "depth_deg": depth,
            "lower_days": lower_segs * H_SEG * DAYS_PER_YR,
            "upper_days": upper_segs * H_SEG * DAYS_PER_YR,
            "det_diff_days": lower_segs * H_SEG * DAYS_PER_YR,
            "truncated": True,
        })
    return {
        "crossed": True,
        "first_prev": float(s_v[k0 - 1]) if k0 > 0 else float(s_v[k0]),
        "first_pos": float(s_v[k0]),
        "sign": cdir,
        "last_exit": float(s_v[entries[-1]]),
        "n_returns": len(visits),
        "visits": visits,
        "max_lower_days": max((v["lower_days"] for v in visits), default=0.0),
        "max_upper_days": max((v["upper_days"] for v in visits), default=0.0),
        "max_detect_diff_days": max((v["det_diff_days"] for v in visits), default=0.0),
        "max_depth_deg": max((v["depth_deg"] for v in visits), default=0.0),
    }


def eval_series_c(
    lib: ctypes.CDLL, cache_dir: Path, start_seg: int, n_segs: int, rate: int,
    q_edges: np.ndarray, yp_start: np.ndarray, p_dense: np.ndarray,
    dw10: float, dw11: float
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n_pts = n_segs * rate + 1
    th_c = np.empty(n_pts, dtype=np.float64)
    th_p = np.empty(n_pts, dtype=np.float64)
    ec = np.empty(n_pts, dtype=np.float64)
    ac = np.empty(n_pts, dtype=np.float64)
    ep = np.empty(n_pts, dtype=np.float64)
    ap = np.empty(n_pts, dtype=np.float64)
    rc = lib.eval_obs_series_s16a(
        str(cache_dir.resolve()).encode("utf-8"),
        start_seg, n_segs, rate,
        np.ascontiguousarray(q_edges.reshape(-1, 12), dtype=np.float64).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        np.ascontiguousarray(yp_start, dtype=np.float64).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        np.ascontiguousarray(p_dense, dtype=np.float64).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        float(dw10), float(dw11),
        th_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        th_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ac.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ep.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ap.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    assert rc == 0, f"eval_obs_series_s16a failed rc={rc}"
    return th_c, th_p, ec, ac


def run_part_a() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_neon_lib(force_rebuild=True)
    lib_c = ensure_codex_sealed_lib()
    hist_s, hist_t, q12, q15, ref_med = load_base_history()

    # =========================================================================
    # LAYER 1: ARCHIVAL RESCORING — A1 & A2 (8 Stage 15 B1 trajectories)
    # =========================================================================
    print("=== [A1/A2] Archival Rescoring of 8 Stage 15 B1 Raw Archives ===", flush=True)
    bit_rows = []
    cad_rows = []
    trans_rows = []
    x1423_rows = []
    sm_rows = []
    series_32k: Dict[Tuple[str, str, int, str], np.ndarray] = {}
    edge_off_cache: Dict[Tuple[str, str, int], Tuple[np.ndarray, np.ndarray]] = {}

    dt_yr_32k = H_SEG / 32000.0
    win_1p0 = int(round(P0_YR / dt_yr_32k))
    if win_1p0 % 2 == 0: win_1p0 += 1
    win_5p0 = int(round(5.0 * P0_YR / dt_yr_32k))
    if win_5p0 % 2 == 0: win_5p0 += 1
    assert win_1p0 == 339 and win_5p0 == 1697

    for team in ("C", "N"):
        for arm, start_seg in (("full", 1382), ("drop10", 1421)):
            dw10, dw11 = ARM_WEIGHTS[arm]
            n_segs = 4
            s0 = start_seg - SEG_1300
            for n_st in (96000, 128000):
                pe14, pd14_64 = load_s14_edges_and_dense64(team, arm, n_st)
                off_c_all, off_p_all = edge_offsets_from_s14(hist_s, q12, ref_med, pe14, dw10, dw11, lib)
                edge_off_cache[(team, arm, n_st)] = (off_c_all, off_p_all)

                pe15, pd15_32k = load_s15_b1(team, arm, n_st)
                exp_e = pe14[s0:s0 + n_segs + 1]
                exp_d64 = pd14_64[s0:s0 + n_segs]
                sub64 = pd15_32k[:, 499::500, :]
                bit_rows.append({
                    "team": team, "arm": ARM_CODE[arm], "n_steps_seg": n_st,
                    "edges_bitwise_vs_s14": bool(np.array_equal(pe15, exp_e)),
                    "dense64_bitwise_vs_s14": bool(np.array_equal(sub64, exp_d64)),
                    "max_edge_diff": float(np.max(np.abs(pe15 - exp_e))),
                    "max_dense64_diff": float(np.max(np.abs(sub64 - exp_d64))),
                })

                q_win = q12[s0:s0 + n_segs + 1]
                th_c, th_p, ec, ac = eval_series_c(lib, S12_CACHE, start_seg, n_segs, 32000, q_win, pe15[0], pd15_32k, dw10, dw11)
                off_c0 = float(off_c_all[s0])
                off_p0 = float(off_p_all[s0])
                seg_32k = start_seg + np.arange(n_segs * 32000 + 1, dtype=np.float64) / 32000.0
                dth_c = unwrap_from_offset(th_c, off_c0)
                dth_p = unwrap_from_offset(th_p, off_p0)
                w_err_c = float(np.max(np.abs(dth_c[::32000] - np.degrees(off_c_all[s0:s0 + n_segs + 1]))))
                w_err_p = float(np.max(np.abs(dth_p[::32000] - np.degrees(off_p_all[s0:s0 + n_segs + 1]))))
                assert w_err_c < 1e-9 and w_err_p < 1e-9

                series_32k[(team, ARM_CODE[arm], n_st, "canonical")] = dth_c
                series_32k[(team, ARM_CODE[arm], n_st, "velocity")] = dth_p

                for obs, th_raw, off0, dth_full in (("canonical", th_c, off_c0, dth_c), ("velocity", th_p, off_p0, dth_p)):
                    for rate in (64, 2000, 8000, 16000, 32000):
                        st = 32000 // rate
                        ev = extract_visits(seg_32k[::st], unwrap_from_offset(th_raw[::st], off0))
                        cad_rows.append({
                            "team": team, "arm": ARM_CODE[arm], "n_steps_seg": n_st, "obs": obs, "rate": rate,
                            "first_prev": ev["first_prev"], "first_pos": ev["first_pos"], "sign": ev["sign"],
                            "last_exit": ev["last_exit"], "n_returns": ev["n_returns"],
                            "max_lower_days": ev["max_lower_days"], "max_upper_days": ev["max_upper_days"],
                            "max_detect_diff_days": ev["max_detect_diff_days"], "max_depth_deg": ev["max_depth_deg"],
                            "winding_err_deg": w_err_c if obs == "canonical" else w_err_p,
                        })
                        if rate == 32000:
                            for idx_v, v in enumerate(ev["visits"], start=1):
                                trans_rows.append({
                                    "team": team, "arm": ARM_CODE[arm], "n_steps_seg": n_st, "obs": obs,
                                    "visit_idx": idx_v, **v,
                                })
                                if arm == "drop10" and obs == "canonical" and v["first_in"] <= 1423.046875 <= v["last_in"]:
                                    x1423_rows.append({
                                        "team": team, "n_steps_seg": n_st, **v,
                                    })

                    # 1 P0 and 5 P0 centered boxcars + separate raw endpoint drift vs 5 P0 last-segment OLS slope
                    raw_end_drift = float((dth_full[-1] - dth_full[0]) / (n_segs * H_SEG))
                    y1 = centered_boxcar(dth_full, win_1p0)
                    y5 = centered_boxcar(dth_full, win_5p0)
                    # Last-segment OLS regression slope on valid 5 P0 samples in [start_seg+3, start_seg+4]
                    m_last = (seg_32k >= start_seg + 3.0) & np.isfinite(y5)
                    t_yr_last = (seg_32k[m_last] - (start_seg + 3.0)) * H_SEG
                    slope_5p0_last = float(np.polyfit(t_yr_last, y5[m_last], 1)[0])
                    for flt, y_s, w_n in (("raw_32k", dth_full, 1), ("boxcar_1P0", y1, win_1p0), ("boxcar_5P0", y5, win_5p0)):
                        ev_s = extract_visits(seg_32k, y_s)
                        sm_rows.append({
                            "team": team, "arm": ARM_CODE[arm], "n_steps_seg": n_st, "obs": obs, "filter": flt,
                            "win_pts": w_n, "first_pos": ev_s["first_pos"], "last_exit": ev_s["last_exit"],
                            "n_returns": ev_s["n_returns"], "max_lower_days": ev_s["max_lower_days"],
                            "max_upper_days": ev_s["max_upper_days"], "max_depth_deg": ev_s["max_depth_deg"],
                            "raw_endpoint_drift_deg_per_yr": raw_end_drift,
                            "boxcar_5P0_last_seg_slope_deg_per_yr": slope_5p0_last,
                        })

    df_bit = pd.DataFrame(bit_rows)
    df_cad = pd.DataFrame(cad_rows)
    df_bit.to_csv(DATA_DIR / "a1_bitwise_vs_s14.csv", index=False)
    df_cad.to_csv(DATA_DIR / "a1_cadence_summary.csv", index=False)
    pd.DataFrame(trans_rows).to_csv(DATA_DIR / "a1_all_transitions_32k.csv", index=False)
    pd.DataFrame(x1423_rows).to_csv(DATA_DIR / "a1_x1423_return.csv", index=False)
    pd.DataFrame(sm_rows).to_csv(DATA_DIR / "a1_smoothing.csv", index=False)
    assert df_bit["edges_bitwise_vs_s14"].all() and df_bit["dense64_bitwise_vs_s14"].all()

    # A2: Full P-B1b audit vs round-05/stage-15/cross-review/B1-preregistered.csv
    ref_pb1b = pd.read_csv(S15_XREV / "B1-preregistered.csv")
    pb1b_rows = []
    h_over_8k_days = (H_SEG / 8000.0) * DAYS_PER_YR
    for _, r in ref_pb1b.iterrows():
        team, arm_c, n_st, obs = r["team"], r["arm"], int(r["n"]), r["obs"]
        sub = df_cad[(df_cad["team"] == team) & (df_cad["arm"] == arm_c) & (df_cad["n_steps_seg"] == n_st) & (df_cad["obs"] == obs)].set_index("rate")
        c8, c16, c32 = int(sub.loc[8000, "n_returns"]), int(sub.loc[16000, "n_returns"]), int(sub.loc[32000, "n_returns"])
        f8, f16, f32 = float(sub.loc[8000, "first_pos"]), float(sub.loc[16000, "first_pos"]), float(sub.loc[32000, "first_pos"])
        l8, l16, l32 = float(sub.loc[8000, "last_exit"]), float(sub.loc[16000, "last_exit"]), float(sub.loc[32000, "last_exit"])
        span = max(c8, c16, c32) - min(c8, c16, c32)
        first_days = (max(f8, f16, f32) - min(f8, f16, f32)) * H_SEG * DAYS_PER_YR
        last_days_3rate = (max(l8, l16, l32) - min(l8, l16, l32)) * H_SEG * DAYS_PER_YR
        last_days_8_32 = abs(l32 - l8) * H_SEG * DAYS_PER_YR
        grid_gap = float(np.max(np.abs(series_32k[(team, arm_c, 128000, obs)] - series_32k[(team, arm_c, 96000, obs)])))
        c_ok = (span <= 1)
        f_ok = (first_days <= h_over_8k_days + 1e-12)
        l_ok = (last_days_3rate <= h_over_8k_days + 1e-12)
        g_ok = (grid_gap < 0.5)
        pb1b_rows.append({
            "team": team, "arm": arm_c, "n": n_st, "obs": obs,
            "counts": f"{c8} {c16} {c32}", "span": span,
            "first_days": first_days, "last_days_3rate_range": last_days_3rate,
            "last_days_8k_to_32k": last_days_8_32, "last_8k": l8, "last_16k": l16, "last_32k": l32,
            "grid_gap": grid_gap,
            "count_ok": c_ok, "first_ok": f_ok, "last_ok": l_ok, "gap_ok": g_ok,
            "retrospective_on_codex": (team == "C"),
            "matches_ref_counts": (f"{c8} {c16} {c32}" == str(r["counts"])),
            "matches_ref_flags": (c_ok == bool(r["count_ok"]) and f_ok == bool(r["first_ok"]) and l_ok == bool(r["last_ok"]) and g_ok == bool(r["gap_ok"])),
            "abs_diff_last_days_vs_ref": abs(last_days_3rate - float(r["last_days"])),
            "abs_diff_grid_gap_vs_ref": abs(grid_gap - float(r["grid_gap"])),
        })
    df_pb1b = pd.DataFrame(pb1b_rows)
    df_pb1b.to_csv(DATA_DIR / "a2_pb1b_audit.csv", index=False)
    print(f"[A2] P-B1b audit: counts_match={df_pb1b['matches_ref_counts'].sum()}/16, flags_match={df_pb1b['matches_ref_flags'].sum()}/16, max_gap_diff={df_pb1b['abs_diff_grid_gap_vs_ref'].max():.2e} deg", flush=True)

    # =========================================================================
    # LAYER 2 & 3: EVERY-STEP REPLAYS (A3: F 1383, X 1422, X 1423)
    # =========================================================================
    print("=== [A3] Every-Step Replays (Neon RK8 primary; Codex sealed Stage 15 labeled separately) ===", flush=True)
    from scipy.integrate._ivp import dop853_coefficients as dc
    dop_a = np.ascontiguousarray(dc.A[:12, :12], dtype=np.float64)
    dop_w = np.ascontiguousarray(dc.B, dtype=np.float64)
    dop_c = np.ascontiguousarray(dc.C[:12], dtype=np.float64)

    replay_rows = []
    everystep_angles: Dict[Tuple[str, str, int, int, str], np.ndarray] = {}
    everystep_segpos: Dict[Tuple[int, int], np.ndarray] = {}

    for team in ("N", "C"):
        layer = "neon_rk8_original_replay" if team == "N" else "codex_sealed_stage15_replay"
        for arm, segs in (("full", [1383]), ("drop10", [1422, 1423])):
            dw10, dw11 = ARM_WEIGHTS[arm]
            w_start = 1382 if arm == "full" else 1421
            for n_st in (96000, 128000):
                pe15, pd15_32k = load_s15_b1(team, arm, n_st)
                off_c_all, off_p_all = edge_off_cache[(team, arm, n_st)]
                stride_32k = n_st // 32000

                for seg in segs:
                    rel_s = seg - w_start
                    yp0 = np.ascontiguousarray(pe15[rel_s], dtype=np.float64)
                    exp_32k = pd15_32k[rel_s]  # (32000, 4)
                    exp_end = pe15[rel_s + 1]

                    out_steps = np.empty((n_st, 4), dtype=np.float64)
                    t0 = time.monotonic()
                    if team == "N":
                        gh, gr = ctypes.c_int64(0), ctypes.c_int32(0)
                        rc = lib.run_everystep_rk8_s16a(
                            str(S12_CACHE.resolve()).encode("utf-8"),
                            seg, yp0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                            n_st, float(dw10), float(dw11),
                            out_steps.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                            ctypes.byref(gh), ctypes.byref(gr),
                        )
                        assert rc == 0 and gh.value == 0 and gr.value == 0
                    else:
                        cells_buf = np.fromfile(S12_CACHE / f"{seg}.cells", dtype=np.uint8)
                        q_in = yp0.copy()
                        peak = np.zeros(1, dtype=np.float64)
                        bad = np.zeros(1, dtype=np.int32)
                        nst_out = np.zeros(1, dtype=np.int32)
                        rc = lib_c.segment15(
                            cells_buf.ctypes.data, n_st, CODEX_ARM_MASK[arm], n_st,
                            dop_a.ctypes.data, dop_w.ctypes.data, dop_c.ctypes.data,
                            q_in.ctypes.data, out_steps.ctypes.data,
                            peak.ctypes.data, bad.ctypes.data, nst_out.ctypes.data,
                        )
                        assert rc == 0 and bad[0] == 0 and nst_out[0] == n_st
                    wall = round(time.monotonic() - t0, 3)

                    sub_32k = out_steps[stride_32k - 1::stride_32k]
                    bit_32k = bool(np.array_equal(sub_32k, exp_32k))
                    bit_end = bool(np.array_equal(out_steps[-1], exp_end))
                    max_d32 = float(np.max(np.abs(sub_32k - exp_32k)))
                    replay_rows.append({
                        "evidence_layer": layer, "team": team, "arm": ARM_CODE[arm],
                        "seg": seg, "n_steps_seg": n_st, "wall_sec": wall,
                        "bitwise_all_32k_pts": bit_32k, "bitwise_end_edge": bit_end,
                        "max_32k_state_diff": max_d32,
                    })
                    assert bit_32k and bit_end, f"Bitwise replay fail on {team} {arm} seg={seg} n={n_st}"

                    # Layer 3: Independent C observation at EVERY step (cadence = n_st)
                    s0_seg = seg - SEG_1300
                    q_seg = q12[s0_seg:s0_seg + 2]
                    th_c, th_p, _, _ = eval_series_c(lib, S12_CACHE, seg, 1, n_st, q_seg, yp0, out_steps, dw10, dw11)
                    dth_c = unwrap_from_offset(th_c, float(off_c_all[s0_seg]))
                    dth_p = unwrap_from_offset(th_p, float(off_p_all[s0_seg]))
                    assert abs(dth_c[-1] - math.degrees(float(off_c_all[s0_seg + 1]))) < 1e-9
                    assert abs(dth_p[-1] - math.degrees(float(off_p_all[s0_seg + 1]))) < 1e-9

                    everystep_angles[(team, ARM_CODE[arm], n_st, seg, "canonical")] = dth_c
                    everystep_angles[(team, ARM_CODE[arm], n_st, seg, "velocity")] = dth_p
                    everystep_segpos[(seg, n_st)] = seg + np.arange(n_st + 1, dtype=np.float64) / float(n_st)

    df_rep = pd.DataFrame(replay_rows)
    df_rep.to_csv(DATA_DIR / "a3_everystep_replay_verify.csv", index=False)
    print(f"[A3] Every-step replays: {len(df_rep)}/12 bitwise exact at ALL 32k common points!", flush=True)

    # Cross-check ALL 200 rows of round-05/stage-15/cross-review/post-late.csv
    df_pl = pd.read_csv(S15_XREV / "post-late.csv")
    pl_chk = []
    for _, row in df_pl.iterrows():
        team, arm_c, n_st, obs = row["team"], row["arm"], int(row["n"]), row["obs"]
        t_val = float(row["t"])
        k_step = int(round((t_val - 1423.0) * n_st))
        assert abs((1423.0 + k_step / n_st) - t_val) < 1e-12
        our_th = float(everystep_angles[(team, arm_c, n_st, 1423, obs)][k_step])
        our_margin = 180.0 - abs(our_th)
        pl_chk.append({
            "team": team, "n": n_st, "obs": obs, "t": t_val, "step_idx": k_step,
            "ref_theta": float(row["theta"]), "neon_indep_theta": our_th,
            "abs_theta_diff_deg": abs(our_th - float(row["theta"])),
            "ref_margin": float(row["margin"]), "neon_indep_margin": our_margin,
            "inside_flag": bool(abs(our_th) <= 180.0),
            "seen32k": bool(row["seen32k"]),
        })
    df_pl_chk = pd.DataFrame(pl_chk)
    df_pl_chk.to_csv(DATA_DIR / "a3_post_late_verify.csv", index=False)
    print(f"[A3] post-late.csv independent audit: {len(df_pl_chk)}/200 rows verified, max |delta theta| = {df_pl_chk['abs_theta_diff_deg'].max():.3e} deg", flush=True)

    # Analyze the late 1423.1009 window across all 4 X paths & both clocks + every-step X 1423.046875 & longest inside
    late_rows = []
    x_fullstep_rows = []
    for team in ("N", "C"):
        for n_st in (96000, 128000):
            s1422 = everystep_segpos[(1422, n_st)]
            s1423 = everystep_segpos[(1423, n_st)]
            s_both = np.concatenate([s1422[:-1], s1423])
            for obs in ("canonical", "velocity"):
                y22 = everystep_angles[(team, "X", n_st, 1422, obs)]
                y23 = everystep_angles[(team, "X", n_st, 1423, obs)]
                y_both = np.concatenate([y22[:-1], y23])
                ev_b = extract_visits(s_both, y_both)

                # Inspect late window [1423.1008, 1423.1011]
                m_w = (s1423 >= 1423.1008) & (s1423 <= 1423.1011)
                sw, yw = s1423[m_w], y23[m_w]
                inside = np.abs(yw) <= 180.0
                n_in = int(np.sum(inside))
                idx_min = int(np.argmin(np.abs(yw)))
                min_abs = float(abs(yw[idx_min]))
                if n_in > 0:
                    in_i = np.flatnonzero(inside)
                    i0, i1 = int(in_i[0]), int(in_i[-1])
                    prev_out = float(sw[i0 - 1])
                    first_in = float(sw[i0])
                    last_in = float(sw[i1])
                    next_out = float(sw[i1 + 1])
                    lo_hr = (last_in - first_in) * H_SEG * DAYS_PER_YR * HRS_PER_DAY
                    hi_hr = (next_out - prev_out) * H_SEG * DAYS_PER_YR * HRS_PER_DAY
                else:
                    prev_out = first_in = last_in = next_out = float("nan")
                    lo_hr = hi_hr = 0.0
                late_rows.append({
                    "team": team, "n_steps_seg": n_st, "obs": obs,
                    "n_consecutive_inside_steps": n_in,
                    "prev_outside": prev_out, "first_inside": first_in,
                    "last_inside": last_in, "next_outside": next_out,
                    "peak_depth_or_margin_deg": 180.0 - min_abs,
                    "t_at_peak": float(sw[idx_min]),
                    "lower_hours": lo_hr, "upper_hours": hi_hr,
                    "step_resolution_hours": (H_SEG / n_st) * DAYS_PER_YR * HRS_PER_DAY,
                })

                # Also capture the ~2-day canonical return near 1423.046875 & longest visit at every-step
                v1423 = [v for v in ev_b["visits"] if v["first_in"] <= 1423.046875 <= v["last_in"]]
                v_match = v1423[0] if v1423 else None
                x_fullstep_rows.append({
                    "team": team, "n_steps_seg": n_st, "obs": obs,
                    "n_returns_1422_1423": ev_b["n_returns"],
                    "first_exit": ev_b["first_pos"], "last_exit": ev_b["last_exit"],
                    "longest_lower_days": ev_b["max_lower_days"],
                    "longest_upper_days": ev_b["max_upper_days"],
                    "x1423_046875_lower_days": v_match["lower_days"] if v_match else float("nan"),
                    "x1423_046875_upper_days": v_match["upper_days"] if v_match else float("nan"),
                    "x1423_046875_depth_deg": v_match["depth_deg"] if v_match else float("nan"),
                })

    pd.DataFrame(late_rows).to_csv(DATA_DIR / "a3_late_visit_all4.csv", index=False)
    pd.DataFrame(x_fullstep_rows).to_csv(DATA_DIR / "a3_everystep_x_summary.csv", index=False)

    # Origin-offset sweep on Neon 128k X velocity across segment 1423 (rates: 32k, 16k, 8k, 2k)
    y_n128_v = everystep_angles[("N", "X", 128000, 1423, "velocity")]
    s_n128 = everystep_segpos[(1423, 128000)]
    # Recall right-endpoint grids take indices: (offset_from_1) + k*stride, for offset in 0..stride-1 (canonical right-endpoint has offset == stride - 1 -> step index stride, 2*stride, ..., n_st!)
    # Note: y_n128_v[0] is edge 1423.0, y_n128_v[1..128000] are step endpoints 1..128000.
    # Standard right-endpoint grid of rate R (stride = 128000 // R) samples step indices j = stride, 2*stride, ..., 128000 (i.e. j % stride == 0, which we label shift_steps = 0).
    # Shifted grid by shift_steps in 0..stride-1 samples step indices j = shift_steps, shift_steps + stride, ... (including 0 when shift_steps == 0).
    offset_rows = []
    for rate in (32000, 16000, 8000, 2000):
        stride = 128000 // rate
        for shift in range(stride):
            idxs = np.arange(shift, 128001, stride)
            sub_s = s_n128[idxs]
            sub_y = y_n128_v[idxs]
            # Check hits specifically inside the late 5-step window [1423.1009140625, 1423.1009453125]
            in_late = (sub_s >= 1423.10091) & (sub_s <= 1423.10095) & (np.abs(sub_y) <= 180.0)
            n_hits_late = int(np.sum(in_late))
            hit_t = float(sub_s[in_late][0]) if n_hits_late > 0 else float("nan")
            # Last exit on segment 1423 (after 1423.0)
            above = np.abs(sub_y) > 180.0
            # Find last re-exit (transition from inside to outside) on 1423
            reexits = [float(sub_s[j]) for j in range(1, len(above)) if above[j] and (not above[j - 1])]
            last_1423_exit = reexits[-1] if reexits else float("nan")
            offset_rows.append({
                "rate": rate, "stride_steps": stride, "shift_steps": shift,
                "is_standard_right_endpoint": (shift == 0),
                "detects_5hr_visit": (n_hits_late > 0),
                "n_hits_in_5hr_visit": n_hits_late,
                "first_detected_t": hit_t,
                "last_reexit_on_1423": last_1423_exit,
            })
    df_off = pd.DataFrame(offset_rows)
    df_off.to_csv(DATA_DIR / "a3_offset_sweep.csv", index=False)
    for rate in (32000, 16000, 8000, 2000):
        sub_o = df_off[df_off["rate"] == rate]
        std_det = bool(sub_o[sub_o["is_standard_right_endpoint"]]["detects_5hr_visit"].iloc[0])
        print(f"[A3] Offset sweep rate={rate:5d}/seg: {int(sub_o['detects_5hr_visit'].sum())}/{len(sub_o)} offsets detect 5-hr visit (std right-endpoint={std_det})", flush=True)

    # =========================================================================
    # LAYER 1: ARCHIVAL RESCORING — A4 (8 Stage 15 B2 trajectories: Y & D)
    # =========================================================================
    print("=== [A4] Archival Rescoring of 8 Stage 15 B2 Archives (Y & D, 1500..1900) ===", flush=True)
    b2_angles_256: Dict[Tuple[str, str, int, str], np.ndarray] = {}
    b2_peaks_rows = []
    for team in ("C", "N"):
        for arm in ("drop11", "both"):
            dw10, dw11 = ARM_WEIGHTS[arm]
            for n_st in (96000, 128000):
                pe14, _ = load_s14_edges_and_dense64(team, arm, n_st)
                off_c_all, off_p_all = edge_offsets_from_s14(hist_s, q12, ref_med, pe14, dw10, dw11, lib)
                pe15, pd15_256 = load_s15_b2(team, arm, n_st)
                assert np.array_equal(pe14[-1], pe15[0]), f"1500 join mismatch on {team} {arm} {n_st}"
                th_c, th_p, ec, ac = eval_series_c(lib, S15_CACHE, 1500, 400, 256, q15, pe15[0], pd15_256, dw10, dw11)
                dth_c = unwrap_from_offset(th_c, float(off_c_all[-1]))
                dth_p = unwrap_from_offset(th_p, float(off_p_all[-1]))
                b2_angles_256[(team, ARM_CODE[arm], n_st, "canonical")] = dth_c
                b2_angles_256[(team, ARM_CODE[arm], n_st, "velocity")] = dth_p
                seg256 = 1500.0 + np.arange(400 * 256 + 1, dtype=np.float64) / 256.0
                for obs, arr in (("canonical", dth_c), ("velocity", dth_p)):
                    pk_e_i = int(np.argmax(np.abs(arr[::256])))
                    pk_256_i = int(np.argmax(np.abs(arr)))
                    b2_peaks_rows.append({
                        "team": team, "arm": ARM_CODE[arm], "n_steps_seg": n_st, "obs": obs,
                        "edge_peak_abs_deg": float(abs(arr[::256][pk_e_i])), "edge_peak_at": 1500 + pk_e_i,
                        "dense256_peak_abs_deg": float(abs(arr[pk_256_i])), "dense256_peak_at": float(seg256[pk_256_i]),
                        "exceeds_60_deg": bool(abs(arr[pk_256_i]) > 60.0),
                        "end_1900_deg": float(arr[-1]),
                        "e_max_256": float(np.max(ec)),
                    })
    df_b2_pk = pd.DataFrame(b2_peaks_rows)
    df_b2_pk.to_csv(DATA_DIR / "a4_yd_peaks_audit.csv", index=False)

    # Compare all Y & D separation rows against round-05/stage-15/cross-review/B-separation.csv
    ref_sep = pd.read_csv(S15_XREV / "B-separation.csv")
    ref_yd = ref_sep[ref_sep["arm"].isin(["Y", "D"])].copy()
    seg256 = 1500.0 + np.arange(400 * 256 + 1, dtype=np.float64) / 256.0
    sep_rows = []
    for _, r in ref_yd.iterrows():
        arm_c, obs = r["arm"], r["obs"]
        l_team, l_n = r["left"][0], int(r["left"][1:]) * 1000
        r_team, r_n = r["right"][0], int(r["right"][1:]) * 1000
        rate = int(r["rate"])
        stride = 256 // rate
        a_l = b2_angles_256[(l_team, arm_c, l_n, obs)][::stride]
        a_r = b2_angles_256[(r_team, arm_c, r_n, obs)][::stride]
        s_g = seg256[::stride]
        diff = np.abs(a_l - a_r)
        pk_i = int(np.argmax(diff))
        o1 = float(s_g[np.flatnonzero(diff > 1.0)[0]]) if np.any(diff > 1.0) else -1.0
        o5 = float(s_g[np.flatnonzero(diff > 5.0)[0]]) if np.any(diff > 5.0) else -1.0
        o10 = float(s_g[np.flatnonzero(diff > 10.0)[0]]) if np.any(diff > 10.0) else -1.0
        o90 = float(s_g[np.flatnonzero(diff > 90.0)[0]]) if np.any(diff > 90.0) else -1.0
        sep_rows.append({
            "arm": arm_c, "obs": obs, "left": r["left"], "right": r["right"], "basis": r["basis"], "rate": rate,
            "init_deg": float(diff[0]), "end_deg": float(diff[-1]),
            "peak_deg": float(diff[pk_i]), "peak_at": float(s_g[pk_i]),
            "rms_deg": float(np.sqrt(np.mean(diff ** 2))),
            "over1": o1, "over5": o5, "over10": o10, "over90": o90,
            "ref_peak_deg": float(r["peak"]), "abs_diff_peak_vs_ref": abs(float(diff[pk_i]) - float(r["peak"])),
            "matches_ref_peak_at": abs(float(s_g[pk_i]) - float(r["at"])) < 1e-12,
        })
    df_sep = pd.DataFrame(sep_rows)
    df_sep.to_csv(DATA_DIR / "a4_yd_separation_audit.csv", index=False)

    # Spot check Y 96k at 1899.51953125
    idx_spot = int(round((1899.51953125 - 1500.0) * 256))
    y_c96_spot = float(b2_angles_256[("C", "Y", 96000, "canonical")][idx_spot])
    y_n96_spot = float(b2_angles_256[("N", "Y", 96000, "canonical")][idx_spot])
    summary = {
        "a1_bitwise_all_pass": bool(df_bit["edges_bitwise_vs_s14"].all() and df_bit["dense64_bitwise_vs_s14"].all()),
        "a2_pb1b_counts_match": f"{int(df_pb1b['matches_ref_counts'].sum())}/16",
        "a2_pb1b_flags_match": f"{int(df_pb1b['matches_ref_flags'].sum())}/16",
        "a2_pb1b_max_gap_diff_deg": float(df_pb1b["abs_diff_grid_gap_vs_ref"].max()),
        "a3_everystep_replays_bitwise": f"{int(df_rep['bitwise_all_32k_pts'].sum())}/12",
        "a3_post_late_max_theta_diff_deg": float(df_pl_chk["abs_theta_diff_deg"].max()),
        "a4_separation_rows_checked": len(df_sep),
        "a4_separation_max_peak_diff_deg": float(df_sep["abs_diff_peak_vs_ref"].max()),
        "a4_y96_1899_51953125_codex_deg": y_c96_spot,
        "a4_y96_1899_51953125_neon_deg": y_n96_spot,
        "a4_y96_1899_51953125_abs_diff_deg": abs(y_n96_spot - y_c96_spot),
        "a4_y_max_velocity_peak_deg": float(df_b2_pk[(df_b2_pk["arm"] == "Y") & (df_b2_pk["obs"] == "velocity")]["dense256_peak_abs_deg"].max()),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "gcc": subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0],
    }
    (DATA_DIR / "a_verification_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\n=== [Stage 16 Part A Summary] ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    run_part_a()
