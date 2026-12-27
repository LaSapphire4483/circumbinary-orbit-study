#!/usr/bin/env python3
"""
Round 05 Stage 12 Part A (Neon Independent) — Complete Driver for A1 & A2

Modes:
  check      : Verify Stage 11 inputs, compile canonical_s12_a.c, verify A2 shape identities
               and A1 Kahan isolation unit tests.
  a1_archive : Copy & rescore archived Stage 11 cross-review states with Neon's independent reader,
               verify archived massive-body bitwise equality, and record Stage 11 tol145 (1431->1477) separately.
  a1_replay  : Copy Codex cross-review code/inputs into isolated scratch space, compile and replay
               mass & both at 96k and 128k, check bitwise equality vs archive and between mass & both.
  a1_neon    : Run independent Neon RK8 paired 4-mode Kahan test (ordinary, mass, planet, both)
               at m=0.50, w=0.10 on 96k and 128k, verifying bitwise massive-body equality.
  a2_neon    : Run independent Neon RK8 shape-effect verification (base + 6 shapes across w in {0.25, 0.50},
               eps in {-0.30, 0, +0.30}) on 96k and 128k, evaluating all 6 within-duration contrasts.
  all        : Run all of the above in order.
"""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE_DIR = REPO_ROOT / "round-05" / "stage-12" / "neon"
SRC_DIR = STAGE_DIR / "src"
DATA_DIR = STAGE_DIR / "data"
A1_REPLAY_STATES_DIR = DATA_DIR / "a1_replay_states"
A1_NEON_STATES_DIR = DATA_DIR / "a1_neon_states"
A2_NEON_STATES_DIR = DATA_DIR / "a2_neon_states"

C_SRC = SRC_DIR / "canonical_s12_a.c"
SO_PATH = SRC_DIR / "libcanonical_s12_a.so"

S11_CODEX_DIR = REPO_ROOT / "round-05" / "stage-11" / "codex"
S11_XREV_DIR = REPO_ROOT / "round-05" / "stage-11" / "cross-review"
S11_NEON_DIR = REPO_ROOT / "round-05" / "stage-11" / "neon"

S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"
V1_CAL_PATH = REPO_ROOT / "round-05" / "stage-2" / "neon" / "data" / "v1_calibration.json"

SCRATCH_ROOT = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s12_a"
)

G_ASTRO = 4.0 * math.pi ** 2
SEG_1230 = 1230
SEG_START = 1300
SEG_END = 1500
N_SEGS = SEG_END - SEG_START  # 200
DENSE_PER_SEG = 64
FINE_SEG0 = 3200
COMPILE_FLAGS = [
    "-O3", "-march=native", "-fno-math-errno", "-ffp-contract=off",
    "-Wall", "-Wextra", "-shared", "-fPIC",
]

A2_ARMS = [
    ("base",   0.0,  None, None,  0.00),
    ("qminus", -1.0, 0.50, 0.25, -0.30),
    ("qcos",   -1.0, 0.50, 0.25,  0.00),
    ("qplus",  -1.0, 0.50, 0.25, +0.30),
    ("hminus", -1.0, 0.50, 0.50, -0.30),
    ("hcos",   -1.0, 0.50, 0.50,  0.00),
    ("hplus",  -1.0, 0.50, 0.50, +0.30),
]

A2_PAIRS = [
    ("hminus", "hcos"),
    ("hplus",  "hcos"),
    ("hplus",  "hminus"),
    ("qminus", "qcos"),
    ("qplus",  "qcos"),
    ("qplus",  "qminus"),
]

CODEX_A2_TARGETS = {
    "base": 1384,
    "qminus": 1380,
    "qcos": 1380,
    "qplus": 1383,
    "hminus": 1390,
    "hcos": 1406,
    "hplus": 1390,
}

CODEX_A2_DIRECTIONS = {
    ("hminus", "hcos"): -1,
    ("hplus",  "hcos"): -1,
    ("hplus",  "hminus"): 0,
    ("qminus", "qcos"): 0,
    ("qplus",  "qcos"): 1,
    ("qplus",  "qminus"): 1,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compile_s12a() -> None:
    cmd = ["gcc", *COMPILE_FLAGS, str(C_SRC), "-lm", "-o", str(SO_PATH)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    if res.stderr.strip():
        raise RuntimeError(f"Compiler warnings in canonical_s12_a.c:\n{res.stderr}")


def bind_s12a() -> ctypes.CDLL:
    lib = ctypes.CDLL(str(SO_PATH))
    lib.eval_shape_u.argtypes = [ctypes.c_double, ctypes.c_double]
    lib.eval_shape_u.restype = ctypes.c_double

    lib.eval_point_s12a.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s12a.restype = None

    lib.run_segments_s12a.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_segments_s12a.restype = None
    return lib


def load_cal_and_history() -> Tuple[Dict[str, float], np.ndarray, np.ndarray]:
    cal = json.loads(V1_CAL_PATH.read_text())
    seg_dt = float(cal["t_end"]) / 1500.0
    cal["seg_dt"] = seg_dt

    pre = np.load(S7_PRE_DIR / "pre1230_own_p09.npz")
    post = np.load(S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    if not np.array_equal(pre_s[SEG_1230], post_s[0]):
        raise RuntimeError("Seam state mismatch between pre1230 and post1230 archives!")
    if abs(float(pre_t[SEG_1230]) - float(post_t[0])) > 1e-12:
        raise RuntimeError("Seam time mismatch!")
    full_s = np.concatenate([pre_s[:SEG_1230], post_s], axis=0)
    full_t = np.concatenate([pre_t[:SEG_1230], post_t], axis=0)
    return cal, full_s, full_t


def outer_angle_wrapped(states: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute wrapped 2*(varpi_p - lam_out), planet eccentricity e_p, and semi-major axis a_p."""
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
    lam_o = np.arctan2(ro[:, 1] / a_o + ky + beta_o * Se_o * kx,
                       ro[:, 0] / a_o + kx - beta_o * Se_o * ky) - Se_o
    theta_wrap = 2.0 * (varpi_p - lam_o)
    return theta_wrap, e_p, a_p


def reconstruct_physical_states(
    seg_states: np.ndarray, dw10: float, has_removal_after_1300: bool
) -> Tuple[np.ndarray, np.ndarray]:
    """Reconstruct physical planet velocities v_phys = p + dH_mod/dp at edges 1300..end."""
    lib = bind_s12a()
    phys = seg_states.copy()
    dv_norm = np.zeros(len(seg_states), dtype=np.float64)
    if dw10 == 0.0 or not has_removal_after_1300:
        return phys, dv_norm
    # At edge 1300 (index 0), ramp has not started (m=0.50, w<=0.50 -> left>=0.25);
    # at edges 1301..1500 (index >= 1), ramp has completed (f_ramp == 1.0).
    for idx in range(1, len(seg_states)):
        st = seg_states[idx]
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        hmod = ctypes.c_double(0.0)
        grad = (ctypes.c_double * 4)()
        lib.eval_point_s12a(qx, qy, px, py, a_b, lam_b, float(dw10), 20, ctypes.byref(hmod), grad)
        phys[idx, 3, 2] += float(grad[2])
        phys[idx, 3, 3] += float(grad[3])
        dv_norm[idx] = math.hypot(float(grad[2]), float(grad[3]))
    return phys, dv_norm


def score_trajectory(
    hist_s: np.ndarray, hist_t: np.ndarray, post_s: np.ndarray, seg_dt: float,
    dw10: float = -1.0, has_removal_after_1300: bool = True
) -> Dict[str, object]:
    """Independent Neon event scorer returning all 4 clocks, returns, 1476-1478 offsets, peak & cutoff."""
    post_t = seg_dt * np.arange(SEG_START, SEG_START + len(post_s), dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_START], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_START], post_t], axis=0)

    def _score_one(states_full: np.ndarray) -> Dict[str, object]:
        th_w, e_p, a_p = outer_angle_wrapped(states_full)
        inc = np.diff(th_w)
        th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
        ref_med = float(np.median(th_u[(full_t >= 6000.0) & (full_t <= 12000.0)]))
        dth = np.degrees(th_u - ref_med)

        m6k = full_t >= 6000.0
        above = m6k & (np.abs(dth) > 180.0)
        hits = np.flatnonzero(above)
        crossed = len(hits) > 0

        # Centered 3-point median strictly requiring 1 edge on each side (reserves 1 edge at end)
        med3 = np.full_like(dth, np.nan)
        for j in range(1, len(dth) - 1):
            med3[j] = float(np.median(dth[j - 1:j + 2]))
        hits_med3 = np.flatnonzero(m6k & np.isfinite(med3) & (np.abs(med3) > 180.0))
        first_med3 = int(hits_med3[0]) if len(hits_med3) > 0 else -1

        if crossed:
            k0 = int(hits[0])
            cdir = 1 if dth[k0] > 0.0 else -1
            first_3c = -1
            for idx in range(k0, len(above) - 2):
                if above[idx] and above[idx + 1] and above[idx + 2]:
                    first_3c = idx
                    break
            ret_entries = [int(idx) for idx in range(k0 + 1, len(above)) if (not above[idx]) and above[idx - 1]]
            ret_total_edges = int(np.sum(~above[k0 + 1:]))
        else:
            k0, cdir, first_3c, ret_entries, ret_total_edges = -1, 0, -1, [], 0

        dth_post = dth[SEG_START:]
        e_post = e_p[SEG_START:]
        a_post = a_p[SEG_START:]
        pk_i = int(np.argmax(np.abs(dth_post)))
        # Escape diagnostic: unbound (a_p <= 0) or a_p > 5 AU or e_p >= 1
        esc_mask = (~np.isfinite(a_post)) | (a_post <= 0.0) | (a_post > 5.0) | (e_post >= 1.0)
        escaped = bool(np.any(esc_mask))
        esc_edge = int(SEG_START + int(np.flatnonzero(esc_mask)[0])) if escaped else -1

        return {
            "crossed": crossed,
            "raw": k0,
            "direction": cdir,
            "med3": first_med3,
            "persist3": first_3c,
            "n_return_entries": len(ret_entries),
            "return_edges": ret_entries,
            "n_return_total_edges": ret_total_edges,
            "peak_abs_deg": float(abs(dth_post[pk_i])),
            "peak_edge": int(SEG_START + pk_i),
            "theta_1476": float(dth[1476]) if len(dth) > 1476 else float("nan"),
            "theta_1477": float(dth[1477]) if len(dth) > 1477 else float("nan"),
            "theta_1478": float(dth[1478]) if len(dth) > 1478 else float("nan"),
            "theta_end": float(dth[-1]),
            "e_peak": float(np.nanmax(e_post)),
            "a_min": float(np.nanmin(a_post)),
            "a_max": float(np.nanmax(a_post)),
            "escaped": escaped,
            "escape_edge": esc_edge,
            "cutoff_seg": int(SEG_START + len(post_s) - 1),
            "dth_post": dth_post,
        }

    can = _score_one(full_s)
    phys_post, dv_norm = reconstruct_physical_states(post_s, dw10, has_removal_after_1300)
    phys_full = np.concatenate([hist_s[:SEG_START], phys_post], axis=0)
    phys = _score_one(phys_full)
    max_phys_diff = float(np.max(np.abs(phys["dth_post"] - can["dth_post"])))
    can["phys_raw"] = phys["raw"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["max_abs_phys_minus_can_deg"] = max_phys_diff
    can["max_dv_phys"] = float(np.max(dv_norm))
    return can


def compute_pair_divergence(
    edges1: np.ndarray, edges2: np.ndarray,
    dth1: np.ndarray, dth2: np.ndarray,
    dense1: np.ndarray | None = None, dense2: np.ndarray | None = None,
    fine1: np.ndarray | None = None, fine2: np.ndarray | None = None,
) -> Dict[str, object]:
    """Compare two trajectories for bitwise massive-body identity and planet/angle divergence."""
    n_common = min(len(edges1), len(edges2))
    e1, e2 = edges1[:n_common], edges2[:n_common]
    same_mass_edges = bool(np.array_equal(e1[:, :3, :], e2[:, :3, :]))
    max_mass_edge_diff = float(np.max(np.abs(e1[:, :3, :] - e2[:, :3, :])))

    same_mass_dense = None
    max_mass_dense_diff = float("nan")
    if dense1 is not None and dense2 is not None:
        m = min(len(dense1), len(dense2))
        same_mass_dense = bool(np.array_equal(dense1[:m, ..., :3, :], dense2[:m, ..., :3, :]))
        max_mass_dense_diff = float(np.max(np.abs(dense1[:m, ..., :3, :] - dense2[:m, ..., :3, :])))

    same_mass_fine = None
    max_mass_fine_diff = float("nan")
    if fine1 is not None and fine2 is not None:
        m = min(len(fine1), len(fine2))
        same_mass_fine = bool(np.array_equal(fine1[:m, :3, :], fine2[:m, :3, :]))
        max_mass_fine_diff = float(np.max(np.abs(fine1[:m, :3, :] - fine2[:m, :3, :])))

    # Planet position norm diff at each edge 1300..1500
    dx_p = np.hypot(e1[:, 3, 0] - e2[:, 3, 0], e1[:, 3, 1] - e2[:, 3, 1])
    dv_p = np.hypot(e1[:, 3, 2] - e2[:, 3, 2], e1[:, 3, 3] - e2[:, 3, 3])
    nz_p = np.flatnonzero(dx_p > 0.0)
    first_dx_edge = int(SEG_START + nz_p[0]) if len(nz_p) > 0 else -1

    # Fine seg-0 earliest planet divergence
    first_dx_fine_idx = -1
    first_dx_fine_AU = 0.0
    if fine1 is not None and fine2 is not None:
        m = min(len(fine1), len(fine2))
        dx_f = np.hypot(fine1[:m, 3, 0] - fine2[:m, 3, 0], fine1[:m, 3, 1] - fine2[:m, 3, 1])
        nz_f = np.flatnonzero(dx_f > 0.0)
        if len(nz_f) > 0:
            first_dx_fine_idx = int(nz_f[0])
            first_dx_fine_AU = float(dx_f[nz_f[0]])

    dd = dth1[:n_common] - dth2[:n_common]
    add = np.abs(dd)
    nz_th = np.flatnonzero(add > 0.0)
    first_dth_edge = int(SEG_START + nz_th[0]) if len(nz_th) > 0 else -1

    def first_over(thr: float) -> int:
        idx = np.flatnonzero(add > thr)
        return int(SEG_START + idx[0]) if len(idx) > 0 else -1

    return {
        "common_cutoff_seg": int(SEG_START + n_common - 1),
        "same_massive_edges": same_mass_edges,
        "max_massive_edge_diff": max_mass_edge_diff,
        "same_massive_dense": same_mass_dense,
        "max_massive_dense_diff": max_mass_dense_diff,
        "same_massive_fine": same_mass_fine,
        "max_massive_fine_diff": max_mass_fine_diff,
        "first_planet_diff_fine_idx": first_dx_fine_idx,
        "first_planet_diff_fine_AU": first_dx_fine_AU,
        "first_planet_diff_edge": first_dx_edge,
        "dx_p_1301_AU": float(dx_p[1]) if n_common > 1 else float("nan"),
        "dv_p_1301_AUyr": float(dv_p[1]) if n_common > 1 else float("nan"),
        "dx_p_1303_AU": float(dx_p[3]) if n_common > 3 else float("nan"),
        "first_dtheta_diff_edge": first_dth_edge,
        "dtheta_1301_deg": float(dd[1]) if n_common > 1 else float("nan"),
        "dtheta_1303_deg": float(dd[3]) if n_common > 3 else float("nan"),
        "first_over_1deg": first_over(1.0),
        "first_over_10deg": first_over(10.0),
        "first_over_90deg": first_over(90.0),
        "max_abs_dtheta_diff_deg": float(np.max(add)),
    }


def mode_check() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    compile_s12a()
    lib = bind_s12a()
    cal, full_s, full_t = load_cal_and_history()
    seg_dt = cal["seg_dt"]

    # 1. Verify Stage 11 Codex inputs.sha256 against repository copies
    sha_lines = (S11_CODEX_DIR / "inputs.sha256").read_text().strip().splitlines()
    input_checks = []
    for line in sha_lines:
        expected, rel = line.split()
        p = S11_XREV_DIR / rel
        actual = sha256_file(p)
        input_checks.append({"file": rel, "expected": expected, "actual": actual, "ok": actual == expected})
        if actual != expected:
            raise RuntimeError(f"Input SHA-256 mismatch for {rel}: {actual} != {expected}")

    # Verify our local Neon inputs match exact SHA-256 too
    local_map = {
        "inputs/p2_p09_L20_w11_1000_tol13.npz": S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz",
        "inputs/pre1230_own_p09.npz": S7_PRE_DIR / "pre1230_own_p09.npz",
        "inputs/v1_calibration.json": V1_CAL_PATH,
    }
    for row in input_checks:
        if row["file"] in local_map:
            loc_sha = sha256_file(local_map[row["file"]])
            if loc_sha != row["expected"]:
                raise RuntimeError(f"Local Neon input mismatch for {row['file']}")

    # 2. Verify A2 shape curve identities mathematically & numerically
    shape_rows = []
    u_grid = np.linspace(0.0, 1.0, 200001)
    du = u_grid[1] - u_grid[0]
    for w_seg in (0.25, 0.50):
        for eps in (-0.30, 0.0, +0.30):
            f_vals = np.array([lib.eval_shape_u(float(u), float(eps)) for u in u_grid], dtype=np.float64)
            # Exact analytic derivative dF/du = (pi/2)*sqrt(1-z)*(1 + eps*z*(3-5z)/2), z=(2x-1)^2
            x_g = 0.5 * (1.0 - np.cos(math.pi * u_grid))
            z_g = (2.0 * x_g - 1.0) ** 2
            df_analytic = 0.5 * math.pi * np.sqrt(np.maximum(0.0, 1.0 - z_g)) * (1.0 + 0.5 * eps * z_g * (3.0 - 5.0 * z_g))
            df_fd = np.gradient(f_vals, du)
            area_u = float(np.trapezoid(f_vals, u_grid))
            # Integer-step midpoint exposure over segment 1300 on 96k and 128k
            exposures = {}
            for n_st in (96000, 128000):
                left = int(round((0.50 - 0.5 * w_seg) * n_st))
                span = int(round(w_seg * n_st))
                us = (np.arange(span, dtype=np.float64) + 0.5) / span
                xs = 0.5 * (1.0 - np.cos(math.pi * us))
                ys = 2.0 * xs - 1.0
                fs = xs + eps * xs * (1.0 - xs) * ys ** 3
                # Total removed fraction over segment 0: 0 before left, fs inside span, 1 after left+span
                exp_frac = (float(np.sum(fs)) + float(n_st - left - span)) / float(n_st)
                exposures[n_st] = exp_frac
            idx_max = int(np.argmax(df_analytic))
            max_rate_u = float(df_analytic[idx_max])
            max_rate_yr = max_rate_u / (w_seg * seg_dt)
            sym_err = float(np.max(np.abs((f_vals + f_vals[::-1]) - 1.0)))
            row = {
                "w_seg": w_seg,
                "eps": eps,
                "F_before": float(lib.eval_shape_u(-0.01, eps)),
                "F_0": float(lib.eval_shape_u(0.0, eps)),
                "F_half": float(lib.eval_shape_u(0.5, eps)),
                "F_1": float(lib.eval_shape_u(1.0, eps)),
                "F_after": float(lib.eval_shape_u(1.01, eps)),
                "slope_0_analytic": float(df_analytic[0]),
                "slope_1_analytic": float(df_analytic[-1]),
                "slope_0_fd": float(df_fd[0]),
                "slope_1_fd": float(df_fd[-1]),
                "min_slope_analytic": float(np.min(df_analytic)),
                "max_slope_u_analytic": max_rate_u,
                "max_slope_u_err_vs_pi2": abs(max_rate_u - 0.5 * math.pi),
                "argmax_u": float(u_grid[idx_max]),
                "max_slope_yr": max_rate_yr,
                "max_slope_yr_exact": math.pi / (2.0 * w_seg * seg_dt),
                "area_u_trapz": area_u,
                "area_u_err": abs(area_u - 0.5),
                "symmetry_err": sym_err,
                "seg0_exposure_96k_H": exposures[96000],
                "seg0_exposure_128k_H": exposures[128000],
                "half_completion_t_offset_H": 0.50,
            }
            assert abs(row["F_0"]) == 0.0 and abs(row["F_1"] - 1.0) == 0.0
            assert abs(row["F_half"] - 0.5) < 1e-15
            assert row["min_slope_analytic"] >= 0.0
            assert row["max_slope_u_err_vs_pi2"] < 1e-14
            assert abs(row["argmax_u"] - 0.5) < 1e-12
            assert row["area_u_err"] < 1e-10
            assert abs(row["seg0_exposure_96k_H"] - 0.5) < 1e-12
            assert abs(row["seg0_exposure_128k_H"] - 0.5) < 1e-12
            shape_rows.append(row)
    pd.DataFrame(shape_rows).to_csv(DATA_DIR / "a2_shape_checks.csv", index=False)

    # 3. Verify 1-segment Kahan bitwise isolation on 96k (fast, ~0.08s)
    y0 = np.ascontiguousarray(full_s[SEG_START].reshape(16), dtype=np.float64)
    k_res = {}
    for km, name in ((0, "ordinary"), (1, "mass"), (2, "planet"), (3, "both")):
        edges = np.empty((2, 16), dtype=np.float64)
        gh, nst, hk = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)
        lib.run_segments_s12a(
            y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            1, seg_dt, float(cal["tau_ab_4b_cal"]), 96000, 20, -1.0, 0.0,
            43200, 9600, km, 0, 0,
            edges.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            None, None, None, ctypes.byref(gh), ctypes.byref(nst), ctypes.byref(hk),
        )
        k_res[name] = edges.reshape(2, 4, 4)

    iso_ord_pl = bool(np.array_equal(k_res["ordinary"][:, :3, :], k_res["planet"][:, :3, :]))
    iso_mass_both = bool(np.array_equal(k_res["mass"][:, :3, :], k_res["both"][:, :3, :]))
    diff_ord_mass = float(np.max(np.abs(k_res["ordinary"][1, :3, :] - k_res["mass"][1, :3, :])))
    diff_pl_ord_p = float(np.max(np.abs(k_res["ordinary"][1, 3, :] - k_res["planet"][1, 3, :])))
    assert iso_ord_pl and iso_mass_both, "Massive-body bitwise isolation failed!"
    assert diff_ord_mass > 0.0 and diff_pl_ord_p > 0.0, "Kahan compensation had zero effect!"

    gcc_ver = subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    cpu_model = ""
    for line in Path("/proc/cpuinfo").read_text().splitlines():
        if line.startswith("model name"):
            cpu_model = line.split(":", 1)[1].strip()
            break

    env_info = {
        "gcc_version": gcc_ver,
        "compile_flags": COMPILE_FLAGS,
        "cpu_model": cpu_model,
        "cpu_count": os.cpu_count(),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "float_format": "IEEE-754 binary64 (double), -ffp-contract=off",
        "seg_dt_yr": seg_dt,
        "tau_ab_4b_cal_yr": float(cal["tau_ab_4b_cal"]),
        "inputs_verified": input_checks,
        "kahan_1seg_isolation": {
            "ordinary_vs_planet_massive_bitwise_equal": iso_ord_pl,
            "mass_vs_both_massive_bitwise_equal": iso_mass_both,
            "ordinary_vs_mass_max_massive_diff": diff_ord_mass,
            "ordinary_vs_planet_max_planet_diff": diff_pl_ord_p,
        },
    }
    (DATA_DIR / "a_env_check.json").write_text(json.dumps(env_info, indent=2) + "\n")
    print("[check] OK: inputs verified, 6 A2 shapes verified, Kahan 1-seg bitwise isolation verified.")
    print(f"  ordinary vs mass max massive diff (seg 1301): {diff_ord_mass:.3e}")
    print(f"  ordinary vs planet max planet diff (seg 1301): {diff_pl_ord_p:.3e}")


def mode_a1_archive() -> None:
    """Layer 1: Rescore copies of archived Stage 11 cross-review states with Neon's independent reader."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    compile_s12a()
    cal, full_s, full_t = load_cal_and_history()
    seg_dt = cal["seg_dt"]

    copy_dir = SCRATCH_ROOT / "archive_copy"
    copy_dir.mkdir(parents=True, exist_ok=True)

    archived_specs = []
    for n_st in (96000, 128000):
        archived_specs.append((n_st, "w10", S11_XREV_DIR / "reference" / f"w10_{n_st}.npz"))
        for mode in ("mass", "tracer", "both"):
            archived_specs.append((n_st, mode, S11_XREV_DIR / "extra" / f"{mode}_{n_st}.npz"))

    sums_ref = pd.read_csv(S11_XREV_DIR / "sums.csv").set_index(["n", "addition"])
    rows = []
    loaded = {}
    for n_st, mode, src_p in archived_specs:
        dst_p = copy_dir / src_p.name
        shutil.copy2(src_p, dst_p)
        d = np.load(dst_p)
        st = d["states"].astype(np.float64)
        sc = score_trajectory(full_s, full_t, st, seg_dt, dw10=-1.0, has_removal_after_1300=True)
        loaded[(n_st, mode)] = (st, d["dense"].astype(np.float64), d["fine"].astype(np.float64), sc)

        ref = sums_ref.loc[(n_st, mode)]
        rows.append({
            "evidence_layer": "archive_rescore",
            "n_steps_seg": n_st,
            "mode": mode,
            "source_file": str(src_p.relative_to(REPO_ROOT)),
            "source_sha256": sha256_file(dst_p),
            "cutoff_seg": sc["cutoff_seg"],
            "raw": sc["raw"],
            "direction": sc["direction"],
            "med3": sc["med3"],
            "persist3": sc["persist3"],
            "phys_raw": sc["phys_raw"],
            "phys_med3": sc["phys_med3"],
            "phys_persist3": sc["phys_persist3"],
            "n_return_entries": sc["n_return_entries"],
            "return_edges": json.dumps(sc["return_edges"]),
            "n_return_total_edges": sc["n_return_total_edges"],
            "theta_1476_deg": sc["theta_1476"],
            "theta_1477_deg": sc["theta_1477"],
            "theta_1478_deg": sc["theta_1478"],
            "theta_end_deg": sc["theta_end"],
            "peak_abs_deg": sc["peak_abs_deg"],
            "peak_edge": sc["peak_edge"],
            "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
            "escaped": sc["escaped"],
            "sums_csv_T": int(ref["T"]),
            "sums_csv_dir": int(ref["direction"]),
            "matches_sums_csv_T_dir": (sc["raw"] == int(ref["T"]) and sc["direction"] == int(ref["direction"])),
            "theta_1477_diff_vs_sums_csv": sc["theta_1477"] - float(ref["theta1477"]),
        })

    df_res = pd.DataFrame(rows)
    df_res.to_csv(DATA_DIR / "a1_archive_rescore.csv", index=False)

    # Pairwise bitwise checks on archived copies
    pair_rows = []
    for n_st in (96000, 128000):
        for m1, m2 in (("mass", "both"), ("w10", "tracer")):
            st1, dn1, fn1, sc1 = loaded[(n_st, m1)]
            st2, dn2, fn2, sc2 = loaded[(n_st, m2)]
            div = compute_pair_divergence(st1, st2, sc1["dth_post"], sc2["dth_post"], dn1, dn2, fn1, fn2)
            div.update({
                "evidence_layer": "archive_rescore",
                "n_steps_seg": n_st,
                "mode1": m1,
                "mode2": m2,
                "T1": sc1["raw"],
                "T2": sc2["raw"],
                "dir1": sc1["direction"],
                "dir2": sc2["direction"],
            })
            pair_rows.append(div)
    pd.DataFrame(pair_rows).to_csv(DATA_DIR / "a1_archive_pairs.csv", index=False)

    # Separately tabulate Neon Stage 11 m=0.25, w=0.50, tol145 (crosses 1431, returns 1477)
    s11_p1 = pd.read_csv(S11_NEON_DIR / "data" / "p1_events.csv")
    tol145_row = s11_p1[s11_p1["tag"] == "p1_1300_ramp050_m025_tol145"].copy()
    tol145_row.to_csv(DATA_DIR / "a1_separate_tol145_1477.csv", index=False)

    print("[a1_archive] Rescored 8 archived runs:")
    print(df_res[["n_steps_seg", "mode", "raw", "direction", "theta_1476_deg", "theta_1477_deg", "theta_1478_deg", "matches_sums_csv_T_dir"]].to_string(index=False))


def _run_codex_scratch_job(args: Tuple[str, int, str]) -> Tuple[int, str, float, str]:
    scratch_dir, n_st, mode = args
    t0 = time.monotonic()
    cmd = [
        sys.executable, "-c",
        (
            "import sys, time; sys.path.insert(0, 'src'); "
            "import postcheck as pc; "
            f"pc.run_one((1300, {n_st}, '{mode}', time.monotonic() + 600))"
        ),
    ]
    res = subprocess.run(cmd, cwd=scratch_dir, capture_output=True, text=True, check=True)
    return n_st, mode, time.monotonic() - t0, res.stdout.strip()


def mode_a1_replay() -> None:
    """Layer 2: Actually rerun Codex's mass & both at 96k and 128k in isolated scratch space."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    A1_REPLAY_STATES_DIR.mkdir(parents=True, exist_ok=True)
    compile_s12a()
    cal, full_s, full_t = load_cal_and_history()
    seg_dt = cal["seg_dt"]

    replay_dir = SCRATCH_ROOT / "codex_replay"
    if replay_dir.exists():
        shutil.rmtree(replay_dir)
    replay_dir.mkdir(parents=True, exist_ok=True)
    shutil.copytree(S11_XREV_DIR / "src", replay_dir / "src")
    shutil.copytree(S11_XREV_DIR / "inputs", replay_dir / "inputs")
    shutil.copy2(S11_XREV_DIR / "postcheck.py", replay_dir / "postcheck.py")
    (replay_dir / "extra").mkdir(exist_ok=True)
    # Remove any pre-existing .so files in scratch src before compiling freshly
    for so_f in (replay_dir / "src").glob("*.so"):
        so_f.unlink()

    # Build flow, mass, both cleanly via Codex's own prepare()
    prep = subprocess.run(
        [sys.executable, "-c", "import sys; sys.path.insert(0,'src'); import postcheck as pc; pc.prepare()"],
        cwd=str(replay_dir), capture_output=True, text=True, check=True,
    )
    if prep.stderr.strip():
        print("[a1_replay] build stderr:", prep.stderr.strip())

    jobs = [(str(replay_dir), n_st, mode) for n_st in (96000, 128000) for mode in ("mass", "both")]
    t_all = time.monotonic()
    wall_map = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for n_st, mode, dt_s, out_s in ex.map(_run_codex_scratch_job, jobs):
            wall_map[(n_st, mode)] = dt_s
            print(f"[a1_replay] {mode}_{n_st} done in {dt_s:.1f}s: {out_s}")
    print(f"[a1_replay] All 4 Codex scratch replays finished in {time.monotonic() - t_all:.1f}s")

    rows = []
    replayed = {}
    for n_st in (96000, 128000):
        for mode in ("mass", "both"):
            rp_file = replay_dir / "extra" / f"{mode}_{n_st}.npz"
            ar_file = S11_XREV_DIR / "extra" / f"{mode}_{n_st}.npz"
            dr = np.load(rp_file)
            da = np.load(ar_file)
            st_r, dn_r, fn_r = dr["states"].astype(np.float64), dr["dense"].astype(np.float64), dr["fine"].astype(np.float64)
            st_a, dn_a, fn_a = da["states"].astype(np.float64), da["dense"].astype(np.float64), da["fine"].astype(np.float64)

            same_st_ar = bool(np.array_equal(st_r, st_a))
            same_dn_ar = bool(np.array_equal(dn_r, dn_a))
            same_fn_ar = bool(np.array_equal(fn_r, fn_a))
            max_st_ar = float(np.max(np.abs(st_r - st_a)))
            max_dn_ar = float(np.max(np.abs(dn_r - dn_a)))
            max_fn_ar = float(np.max(np.abs(fn_r - fn_a)))

            sc = score_trajectory(full_s, full_t, st_r, seg_dt, dw10=-1.0, has_removal_after_1300=True)
            replayed[(n_st, mode)] = (st_r, dn_r, fn_r, sc)

            # Archive compact replay states (all 201 edges + status + stats) in round-05/stage-12/neon/data/a1_replay_states/
            np.savez_compressed(
                A1_REPLAY_STATES_DIR / f"codex_replay_{mode}_{n_st}.npz",
                states=st_r,
                clock=dr["clock"],
                stats=dr["stats"],
                status=dr["status"],
                bad=dr["bad"],
                n=n_st,
                mode=mode,
                same_edges_vs_archive=same_st_ar,
                same_dense_vs_archive=same_dn_ar,
                same_fine_vs_archive=same_fn_ar,
            )

            rows.append({
                "evidence_layer": "codex_scratch_replay",
                "n_steps_seg": n_st,
                "mode": mode,
                "status": str(dr["status"]),
                "bad": int(dr["bad"]),
                "wall_sec": round(wall_map[(n_st, mode)], 2),
                "same_edges_vs_archive": same_st_ar,
                "same_dense_vs_archive": same_dn_ar,
                "same_fine_vs_archive": same_fn_ar,
                "max_edge_diff_vs_archive": max_st_ar,
                "max_dense_diff_vs_archive": max_dn_ar,
                "max_fine_diff_vs_archive": max_fn_ar,
                "cutoff_seg": sc["cutoff_seg"],
                "raw": sc["raw"],
                "direction": sc["direction"],
                "med3": sc["med3"],
                "persist3": sc["persist3"],
                "phys_raw": sc["phys_raw"],
                "phys_med3": sc["phys_med3"],
                "phys_persist3": sc["phys_persist3"],
                "n_return_entries": sc["n_return_entries"],
                "return_edges": json.dumps(sc["return_edges"]),
                "n_return_total_edges": sc["n_return_total_edges"],
                "theta_1476_deg": sc["theta_1476"],
                "theta_1477_deg": sc["theta_1477"],
                "theta_1478_deg": sc["theta_1478"],
                "theta_end_deg": sc["theta_end"],
                "peak_abs_deg": sc["peak_abs_deg"],
                "peak_edge": sc["peak_edge"],
                "escaped": sc["escaped"],
            })

    df_rp = pd.DataFrame(rows)
    df_rp.to_csv(DATA_DIR / "a1_codex_replay.csv", index=False)

    pair_rows = []
    for n_st in (96000, 128000):
        st1, dn1, fn1, sc1 = replayed[(n_st, "mass")]
        st2, dn2, fn2, sc2 = replayed[(n_st, "both")]
        div = compute_pair_divergence(st1, st2, sc1["dth_post"], sc2["dth_post"], dn1, dn2, fn1, fn2)
        div.update({
            "evidence_layer": "codex_scratch_replay",
            "n_steps_seg": n_st,
            "mode1": "mass",
            "mode2": "both",
            "T1": sc1["raw"],
            "T2": sc2["raw"],
            "dir1": sc1["direction"],
            "dir2": sc2["direction"],
        })
        pair_rows.append(div)
    df_pp = pd.DataFrame(pair_rows)
    df_pp.to_csv(DATA_DIR / "a1_codex_replay_pairs.csv", index=False)
    print(df_rp[["n_steps_seg", "mode", "same_edges_vs_archive", "same_dense_vs_archive", "same_fine_vs_archive", "raw", "direction", "theta_1476_deg", "theta_1477_deg"]].to_string(index=False))
    print(df_pp[["n_steps_seg", "same_massive_edges", "same_massive_dense", "same_massive_fine", "dx_p_1301_AU", "dtheta_1301_deg", "first_over_1deg", "first_over_10deg", "first_over_90deg", "T1", "T2"]].to_string(index=False))


def _run_neon_s12a_worker(job: Dict[str, object]) -> Dict[str, object]:
    t0 = time.monotonic()
    lib = bind_s12a()
    y0 = np.ascontiguousarray(job["y0"], dtype=np.float64)
    n_segs = int(job["n_segs"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])
    n_st = int(job["n_steps_seg"])
    dw10 = float(job["dw10"])
    shape_eps = float(job["shape_eps"])
    left_step = int(job["left_step"])
    span_steps = int(job["span_steps"])
    kahan_mode = int(job["kahan_mode"])
    save_dense = bool(job["save_dense"])
    dense_n = DENSE_PER_SEG if save_dense else 0
    fine_n = FINE_SEG0 if save_dense else 0

    out_edges = np.empty((n_segs + 1, 16), dtype=np.float64)
    out_dense = np.empty((n_segs * dense_n, 16), dtype=np.float64) if dense_n > 0 else None
    out_fine0 = np.empty((fine_n + 1, 16), dtype=np.float64) if fine_n > 0 else None
    seg_gh = np.empty(n_segs, dtype=np.int64)
    gh, nst, hk = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)

    lib.run_segments_s12a(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        n_segs, seg_dt, tau_ab, n_st, 20, dw10, shape_eps,
        left_step, span_steps, kahan_mode, dense_n, fine_n,
        out_edges.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_dense.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if out_dense is not None else None,
        out_fine0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if out_fine0 is not None else None,
        seg_gh.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(gh), ctypes.byref(nst), ctypes.byref(hk),
    )
    elapsed = time.monotonic() - t0
    edges = out_edges.reshape(n_segs + 1, 4, 4)
    dense = out_dense.reshape(n_segs, dense_n, 4, 4) if out_dense is not None else None
    fine0 = out_fine0.reshape(fine_n + 1, 4, 4) if out_fine0 is not None else None

    out_path = Path(job["out_path"])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_path,
        states=edges,
        time=seg_dt * np.arange(SEG_START, SEG_START + n_segs + 1, dtype=np.float64),
        seg_guards=seg_gh,
        guard_hits=int(gh.value),
        total_steps=int(nst.value),
        homothety_kicks=int(hk.value),
        tag=str(job["tag"]),
        n_steps_seg=n_st,
        kahan_mode=kahan_mode,
        dw10=dw10,
        shape_eps=shape_eps,
        left_step=left_step,
        span_steps=span_steps,
    )
    # Also write temporary dense/fine in scratch if requested for pairwise bitwise checks
    dense_scratch = None
    if save_dense:
        sdir = SCRATCH_ROOT / "neon_a1_dense"
        sdir.mkdir(parents=True, exist_ok=True)
        dense_scratch = str(sdir / f"{job['tag']}_df.npz")
        np.savez(dense_scratch, dense=dense, fine=fine0)

    return {
        "tag": job["tag"],
        "n_steps_seg": n_st,
        "mode": job["mode"],
        "wall_sec": round(elapsed, 2),
        "guard_hits": int(gh.value),
        "total_steps": int(nst.value),
        "homothety_kicks": int(hk.value),
        "out_path": str(out_path),
        "dense_scratch": dense_scratch,
    }


def mode_a1_neon() -> None:
    """Layer 3: Independent Neon RK8 4-mode Kahan paired test at m=0.50, w=0.10 (96k & 128k)."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    A1_NEON_STATES_DIR.mkdir(parents=True, exist_ok=True)
    compile_s12a()
    cal, full_s, full_t = load_cal_and_history()
    seg_dt = cal["seg_dt"]
    y0 = full_s[SEG_START].reshape(16).copy()

    kahan_modes = [(0, "ordinary"), (1, "mass"), (2, "planet"), (3, "both")]
    jobs = []
    for n_st in (96000, 128000):
        left = int(round(0.45 * n_st))
        span = int(round(0.10 * n_st))
        for km, name in kahan_modes:
            tag = f"a1_neon_{name}_{n_st}"
            jobs.append({
                "tag": tag,
                "mode": name,
                "y0": y0,
                "n_segs": N_SEGS,
                "seg_dt": seg_dt,
                "tau_ab": float(cal["tau_ab_4b_cal"]),
                "n_steps_seg": n_st,
                "dw10": -1.0,
                "shape_eps": 0.0,
                "left_step": left,
                "span_steps": span,
                "kahan_mode": km,
                "save_dense": True,
                "out_path": str(A1_NEON_STATES_DIR / f"{tag}.npz"),
            })

    t0 = time.monotonic()
    with ProcessPoolExecutor(max_workers=4) as ex:
        results = list(ex.map(_run_neon_s12a_worker, jobs))
    print(f"[a1_neon] All 8 independent RK8 runs completed in {time.monotonic() - t0:.1f}s")

    rows = []
    loaded = {}
    for res in results:
        n_st = int(res["n_steps_seg"])
        mode = str(res["mode"])
        d = np.load(res["out_path"])
        st = d["states"].astype(np.float64)
        df_tmp = np.load(res["dense_scratch"])
        dn, fn = df_tmp["dense"], df_tmp["fine"]
        sc = score_trajectory(full_s, full_t, st, seg_dt, dw10=-1.0, has_removal_after_1300=True)
        loaded[(n_st, mode)] = (st, dn, fn, sc)

        # Energy/L conservation on massive 3-body inside segment 1300..1500
        rows.append({
            "evidence_layer": "neon_independent_rk8",
            "n_steps_seg": n_st,
            "mode": mode,
            "wall_sec": res["wall_sec"],
            "total_steps": res["total_steps"],
            "guard_hits": res["guard_hits"],
            "homothety_kicks": res["homothety_kicks"],
            "cutoff_seg": sc["cutoff_seg"],
            "raw": sc["raw"],
            "direction": sc["direction"],
            "med3": sc["med3"],
            "persist3": sc["persist3"],
            "phys_raw": sc["phys_raw"],
            "phys_med3": sc["phys_med3"],
            "phys_persist3": sc["phys_persist3"],
            "n_return_entries": sc["n_return_entries"],
            "return_edges": json.dumps(sc["return_edges"]),
            "n_return_total_edges": sc["n_return_total_edges"],
            "theta_1476_deg": sc["theta_1476"],
            "theta_1477_deg": sc["theta_1477"],
            "theta_1478_deg": sc["theta_1478"],
            "theta_end_deg": sc["theta_end"],
            "peak_abs_deg": sc["peak_abs_deg"],
            "peak_edge": sc["peak_edge"],
            "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
            "escaped": sc["escaped"],
        })

    df_ev = pd.DataFrame(rows)
    df_ev.to_csv(DATA_DIR / "a1_neon_events.csv", index=False)

    pair_rows = []
    for n_st in (96000, 128000):
        for m1, m2 in (("ordinary", "planet"), ("mass", "both"), ("ordinary", "mass"), ("ordinary", "both")):
            st1, dn1, fn1, sc1 = loaded[(n_st, m1)]
            st2, dn2, fn2, sc2 = loaded[(n_st, m2)]
            div = compute_pair_divergence(st1, st2, sc1["dth_post"], sc2["dth_post"], dn1, dn2, fn1, fn2)
            div.update({
                "evidence_layer": "neon_independent_rk8",
                "n_steps_seg": n_st,
                "mode1": m1,
                "mode2": m2,
                "same_bg_pair": (m1, m2) in (("ordinary", "planet"), ("mass", "both")),
                "T1": sc1["raw"],
                "T2": sc2["raw"],
                "dir1": sc1["direction"],
                "dir2": sc2["direction"],
            })
            pair_rows.append(div)
    df_pr = pd.DataFrame(pair_rows)
    df_pr.to_csv(DATA_DIR / "a1_neon_pairs.csv", index=False)

    print(df_ev[["n_steps_seg", "mode", "raw", "direction", "med3", "persist3", "phys_raw", "n_return_entries", "theta_1477_deg", "theta_end_deg"]].to_string(index=False))
    print(df_pr[["n_steps_seg", "mode1", "mode2", "same_massive_edges", "same_massive_dense", "same_massive_fine", "dx_p_1301_AU", "first_over_1deg", "first_over_10deg", "first_over_90deg", "T1", "T2"]].to_string(index=False))


def mode_a2_neon() -> None:
    """Part A2: Independent Neon RK8 verification of the matched-shape effect (14 runs)."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    A2_NEON_STATES_DIR.mkdir(parents=True, exist_ok=True)
    compile_s12a()
    cal, full_s, full_t = load_cal_and_history()
    seg_dt = cal["seg_dt"]
    y0 = full_s[SEG_START].reshape(16).copy()

    jobs = []
    for n_st in (96000, 128000):
        for arm, dw10, m_seg, w_seg, eps in A2_ARMS:
            if m_seg is None:
                left, span = -1, 0
            else:
                left = int(round((m_seg - 0.5 * w_seg) * n_st))
                span = int(round(w_seg * n_st))
            tag = f"a2_neon_{arm}_{n_st}"
            jobs.append({
                "tag": tag,
                "mode": arm,
                "y0": y0,
                "n_segs": N_SEGS,
                "seg_dt": seg_dt,
                "tau_ab": float(cal["tau_ab_4b_cal"]),
                "n_steps_seg": n_st,
                "dw10": dw10,
                "shape_eps": eps,
                "left_step": left,
                "span_steps": span,
                "kahan_mode": 0,
                "save_dense": False,
                "out_path": str(A2_NEON_STATES_DIR / f"{tag}.npz"),
            })

    t0 = time.monotonic()
    with ProcessPoolExecutor(max_workers=4) as ex:
        results = list(ex.map(_run_neon_s12a_worker, jobs))
    print(f"[a2_neon] All 14 independent RK8 shape runs completed in {time.monotonic() - t0:.1f}s")

    arm_meta = {arm: (dw10, m_seg, w_seg, eps) for arm, dw10, m_seg, w_seg, eps in A2_ARMS}
    rows = []
    loaded = {}
    for res in results:
        n_st = int(res["n_steps_seg"])
        arm = str(res["mode"])
        dw10, m_seg, w_seg, eps = arm_meta[arm]
        d = np.load(res["out_path"])
        st = d["states"].astype(np.float64)
        sc = score_trajectory(full_s, full_t, st, seg_dt, dw10=dw10, has_removal_after_1300=(dw10 != 0.0))
        loaded[(n_st, arm)] = (st, sc)

        target_T = CODEX_A2_TARGETS[arm]
        rows.append({
            "n_steps_seg": n_st,
            "arm": arm,
            "w_seg": w_seg if w_seg is not None else float("nan"),
            "eps": eps,
            "wall_sec": res["wall_sec"],
            "total_steps": res["total_steps"],
            "guard_hits": res["guard_hits"],
            "cutoff_seg": sc["cutoff_seg"],
            "raw": sc["raw"],
            "direction": sc["direction"],
            "med3": sc["med3"],
            "persist3": sc["persist3"],
            "phys_raw": sc["phys_raw"],
            "phys_med3": sc["phys_med3"],
            "phys_persist3": sc["phys_persist3"],
            "n_return_entries": sc["n_return_entries"],
            "return_edges": json.dumps(sc["return_edges"]),
            "peak_abs_deg": sc["peak_abs_deg"],
            "peak_edge": sc["peak_edge"],
            "theta_end_deg": sc["theta_end"],
            "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
            "escaped": sc["escaped"],
            "codex_target_T": target_T,
            "diff_vs_codex_target": (sc["raw"] - target_T) if sc["raw"] > 0 else float("nan"),
            "exact_match_codex": (sc["raw"] == target_T),
        })

    df_ev = pd.DataFrame(rows)
    # Check massive-body bitwise identity across all 7 arms per resolution
    for n_st in (96000, 128000):
        base_st = loaded[(n_st, "base")][0]
        for arm, *_ in A2_ARMS:
            assert np.array_equal(base_st[:, :3, :], loaded[(n_st, arm)][0][:, :3, :]), f"Massive bg mismatch for {arm}_{n_st}!"

    # Compute delta vs base per resolution
    base_T_map = {n_st: loaded[(n_st, "base")][1]["raw"] for n_st in (96000, 128000)}
    df_ev["delta_vs_base_segs"] = [
        (int(r["raw"]) - base_T_map[int(r["n_steps_seg"])]) if int(r["raw"]) > 0 else float("nan")
        for _, r in df_ev.iterrows()
    ]
    df_ev["delta_vs_base_yr"] = df_ev["delta_vs_base_segs"] * seg_dt
    df_ev.to_csv(DATA_DIR / "a2_neon_events.csv", index=False)

    # All 6 within-duration pairwise comparisons
    dir_rows = []
    for left_arm, right_arm in A2_PAIRS:
        t96_l = loaded[(96000, left_arm)][1]["raw"]
        t96_r = loaded[(96000, right_arm)][1]["raw"]
        t128_l = loaded[(128000, left_arm)][1]["raw"]
        t128_r = loaded[(128000, right_arm)][1]["raw"]
        cens = int((t96_l < 0) or (t96_r < 0) or (t128_l < 0) or (t128_r < 0))
        d96 = (t96_l - t96_r) if (t96_l > 0 and t96_r > 0) else None
        d128 = (t128_l - t128_r) if (t128_l > 0 and t128_r > 0) else None
        if d96 is not None and d128 is not None and (d96 * d128 > 0) and (abs(d96) > 1) and (abs(d128) > 1):
            rob_sign = 1 if d128 > 0 else -1
        else:
            rob_sign = 0

        is_primary = (left_arm, right_arm) in (("hminus", "hcos"), ("hplus", "hcos"))
        within_16pm1 = (
            (d96 is not None and abs(d96 - (-16)) <= 1) and
            (d128 is not None and abs(d128 - (-16)) <= 1)
        ) if is_primary else None

        dir_rows.append({
            "left": left_arm,
            "right": right_arm,
            "T_left_96k": t96_l,
            "T_right_96k": t96_r,
            "delta_96k_segs": d96,
            "delta_96k_yr": round(d96 * seg_dt, 3) if d96 is not None else float("nan"),
            "T_left_128k": t128_l,
            "T_right_128k": t128_r,
            "delta_128k_segs": d128,
            "delta_128k_yr": round(d128 * seg_dt, 3) if d128 is not None else float("nan"),
            "robust_sign_neon": rob_sign,
            "censored": cens,
            "codex_robust_sign": CODEX_A2_DIRECTIONS[(left_arm, right_arm)],
            "matches_codex_direction": (rob_sign == CODEX_A2_DIRECTIONS[(left_arm, right_arm)]),
            "is_primary_248yr_test": is_primary,
            "within_16_pm_1_H": within_16pm1,
        })

    df_dir = pd.DataFrame(dir_rows)
    df_dir.to_csv(DATA_DIR / "a2_neon_directions.csv", index=False)
    print(df_ev[["n_steps_seg", "arm", "raw", "med3", "persist3", "phys_raw", "codex_target_T", "exact_match_codex"]].to_string(index=False))
    print("\n[a2_neon] All 6 within-duration contrasts:")
    print(df_dir[["left", "right", "delta_96k_segs", "delta_128k_segs", "delta_128k_yr", "robust_sign_neon", "codex_robust_sign", "matches_codex_direction", "within_16_pm_1_H"]].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 12 Part A (Neon Independent) Driver")
    parser.add_argument("--mode", choices=["check", "a1_archive", "a1_replay", "a1_neon", "a2_neon", "all"], required=True)
    args = parser.parse_args()
    if args.mode in ("check", "all"):
        mode_check()
    if args.mode in ("a1_archive", "all"):
        mode_a1_archive()
    if args.mode in ("a1_replay", "all"):
        mode_a1_replay()
    if args.mode in ("a1_neon", "all"):
        mode_a1_neon()
    if args.mode in ("a2_neon", "all"):
        mode_a2_neon()


if __name__ == "__main__":
    main()
