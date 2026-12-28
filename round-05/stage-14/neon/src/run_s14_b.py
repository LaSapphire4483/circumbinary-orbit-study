#!/usr/bin/env python3
"""
Round 05 Stage 14 Part B (Neon Independent) — Compensated 10:2 x 11:2 Factorial Driver

Matrix:
  4 arms (full, drop10, drop11, both)
  x 2 grids (96,000 and 128,000 steps/H)
  = 8 continuous compensated binary64 explicit RK8 integrations from edge 1300 (states[70])
    through 200 segments (1300 -> 1500 or last complete segment before a uniform guard).

Modes:
  check     : Verify Stage 12 shared MANIFEST, 200 .cells, 336x12 probes.csv ep_double hex exactness,
              exact edge-1300 initial state agreement, and run all pre-run unit tests:
                (1) zero-intervention identity
                (2) single vs combined linear vector-field superposition
                (3) scalar central finite-difference gradient check for BOTH k=10 (m=8) and k=11 (m=9)
                    plus phase & index checks across multiple orbital states.
  run_96k   : Execute all 4 arms at 96,000 steps/H in parallel (4 cores, resume-cached).
  run_128k  : Execute all 4 arms at 128,000 steps/H in parallel (4 cores, resume-cached).
  analyze   : Verify sample-by-sample agreement of drop10 and full vs Stage 12 Neon K archives,
              score all 8 paths on all 4 clocks (canonical + physical velocity with exact applied
              momentum derivatives), compute 2x2 simple effects & interaction I = D - X - Y + F
              (segments & years) with sampling-sensitivity flags, save per-segment trajectories &
              interaction curve, and compute 10:2 & 11:2 harmonic strengths and formal phases.
  all       : Run check, run_96k, run_128k, analyze in sequence.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import ctypes
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE14_DIR = REPO_ROOT / "round-05" / "stage-14" / "neon"
DATA_DIR = STAGE14_DIR / "data"
STATES_DIR = DATA_DIR / "b_states"

S12_SHARED_DIR = REPO_ROOT / "round-05" / "stage-12" / "shared"
S12_CODEX_INP = REPO_ROOT / "round-05" / "stage-12" / "codex" / "inputs" / "p2_p09_L20_w11_1000_tol13.npz"
S12_NEON_DIR = REPO_ROOT / "round-05" / "stage-12" / "neon"
S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

C_SRC = STAGE14_DIR / "src" / "factorial_rk8_s14b.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s14_b"
)
SCRATCH_SO = SCRATCH_DIR / "libfactorial_rk8_s14b.so"
DEFAULT_CACHE = Path("/tmp/s12_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
SEG_1230 = 1230
SEG_1300 = 1300
N_SEGS = 200
DENSE_PER_SEG = 64

ARMS: List[Tuple[str, float, float]] = [
    ("full",   0.0,  0.0),
    ("drop10", -1.0, 0.0),
    ("drop11", 0.0, -1.0),
    ("both",   -1.0, -1.0),
]
ARM_WEIGHTS = {name: (dw10, dw11) for name, dw10, dw11 in ARMS}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def decode_guard_reason(mask: int) -> str:
    if mask == 0:
        return "none"
    parts = []
    if mask & 1:
        parts.append("nonfinite")
    if mask & 2:
        parts.append("inv_a_le_0.2")
    if mask & 4:
        parts.append("u_ge_0.25")
    return "+".join(parts)


def ensure_lib(force_rebuild: bool = False) -> ctypes.CDLL:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    if force_rebuild or (not SCRATCH_SO.exists()):
        cmd = [
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra",
            "-shared", "-fPIC", str(C_SRC), "-lm", "-o", str(SCRATCH_SO),
        ]
        subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(SCRATCH_SO))
    lib.get_cells_nbytes.argtypes = []
    lib.get_cells_nbytes.restype = ctypes.c_size_t
    lib.probe_ep_double.argtypes = [
        ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.probe_ep_double.restype = None
    lib.eval_harm_s14b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_harm_s14b_d.restype = None
    lib.eval_rhs_s14b_d.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
    ]
    lib.eval_rhs_s14b_d.restype = None
    lib.run_factorial_rk8_s14b.argtypes = [
        ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_factorial_rk8_s14b.restype = ctypes.c_int
    return lib


def load_common_history_and_start() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    pre = np.load(S7_PRE_DIR / "pre1230_own_p09.npz")
    post_neon = np.load(S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz")
    post_codex = np.load(S12_CODEX_INP)
    assert np.array_equal(post_neon["states"][70], post_codex["states"][70]), "Edge-1300 states[70] mismatch!"

    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post_codex["states"].astype(np.float64), post_codex["time"].astype(np.float64)
    assert np.array_equal(pre_s[SEG_1230], post_s[0])
    hist_s = np.concatenate([pre_s[:SEG_1230], post_s], axis=0)
    hist_t = np.concatenate([pre_t[:SEG_1230], post_t], axis=0)

    anchors = np.fromfile(S12_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert anchors.shape == (13001, 3, 4, 2)
    q64_edges = anchors[::65, :, :, 0].copy()  # 201 edges: 1300..1500
    assert np.array_equal(q64_edges[0], hist_s[SEG_1300, :3, :])
    yp0 = hist_s[SEG_1300, 3, :].copy()
    return hist_s, hist_t, q64_edges, yp0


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


def score_factorial_path(
    hist_s: np.ndarray, hist_t: np.ndarray, q64_edges: np.ndarray,
    planet_edges: np.ndarray, dw10: float, dw11: float, lib: ctypes.CDLL
) -> Dict[str, object]:
    """Score a Stage 14 path from edge 1300 through stop_seg on all 4 clocks (canonical + physical velocity)."""
    n_pts = len(planet_edges)  # completed_segs + 1 (201 if full 200 segments completed)
    stop_seg = SEG_1300 + n_pts - 1
    post_s = np.empty((n_pts, 4, 4), dtype=np.float64)
    post_s[:, :3, :] = q64_edges[:n_pts]
    post_s[:, 3, :] = planet_edges

    post_t = H_SEG * np.arange(SEG_1300, SEG_1300 + n_pts, dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_1300], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_1300], post_t], axis=0)

    def _score_one(s_all: np.ndarray) -> Dict[str, object]:
        th_w, e_p, a_p = outer_angle_wrapped(s_all)
        inc = np.diff(th_w)
        th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
        ref_med = float(np.median(th_u[(full_t >= 6000.0) & (full_t <= 12000.0)]))
        dth = np.degrees(th_u - ref_med)

        m6k = full_t >= 6000.0
        above = m6k & (np.abs(dth) > 180.0)
        hits = np.flatnonzero(above)
        crossed = len(hits) > 0

        med3 = np.full_like(dth, np.nan)
        for j in range(1, len(dth) - 1):
            med3[j] = float(np.median(dth[j - 1:j + 2]))
        hits_m3 = np.flatnonzero(m6k & np.isfinite(med3) & (np.abs(med3) > 180.0))
        first_m3 = int(hits_m3[0]) if len(hits_m3) > 0 else -1
        sign_m3 = (1 if med3[first_m3] > 0.0 else -1) if first_m3 >= 0 else 0

        if crossed:
            k0 = int(hits[0])
            cdir = 1 if dth[k0] > 0.0 else -1
            first_3c = -1
            sign_3c = 0
            for idx in range(k0, len(above) - 2):
                if above[idx] and above[idx + 1] and above[idx + 2]:
                    first_3c = idx
                    sign_3c = 1 if dth[idx] > 0.0 else -1
                    break
            ret_edges = [int(idx) for idx in range(k0 + 1, len(above)) if (not above[idx]) and above[idx - 1]]
            reexit_edges = [int(idx) for idx in range(k0 + 1, len(above)) if above[idx] and (not above[idx - 1])]
        else:
            k0, cdir, first_3c, sign_3c, ret_edges, reexit_edges = -1, 0, -1, 0, [], []

        dth_post = dth[SEG_1300:]
        e_post = e_p[SEG_1300:]
        a_post = a_p[SEG_1300:]
        pk_i = int(np.argmax(np.abs(dth_post)))
        esc_mask = (~np.isfinite(a_post)) | (a_post <= 0.0) | (a_post > 5.0) | (e_post >= 1.0)
        escaped = bool(np.any(esc_mask))
        esc_edge = int(SEG_1300 + int(np.flatnonzero(esc_mask)[0])) if escaped else -1

        return {
            "crossed": crossed,
            "raw": k0,
            "sign": cdir,
            "med3": first_m3,
            "med3_sign": sign_m3,
            "persist3": first_3c,
            "persist3_sign": sign_3c,
            "n_returns": len(ret_edges),
            "return_edges": ret_edges,
            "reexit_edges": reexit_edges,
            "theta_end": float(dth[-1]),
            "peak_abs_deg": float(abs(dth_post[pk_i])),
            "peak_edge": int(SEG_1300 + pk_i),
            "e_peak": float(np.nanmax(e_post)),
            "a_min": float(np.nanmin(a_post)),
            "a_max": float(np.nanmax(a_post)),
            "escaped": escaped,
            "escape_edge": esc_edge,
            "stop_seg": stop_seg,
            "cutoff_raw": stop_seg,
            "cutoff_med3": stop_seg - 1,
            "cutoff_persist3": stop_seg - 2,
            "dth_post": dth_post,
            "e_post": e_post,
            "a_post": a_post,
        }

    can = _score_one(full_s)
    phys_post = post_s.copy()
    if dw10 != 0.0 or dw11 != 0.0:
        for idx in range(1, n_pts):  # at edge 1300 (idx=0), ramp frac == 0; from 1301 onward, frac == 1
            st = post_s[idx]
            bc = 0.5 * (st[0] + st[1])
            qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
            px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
            dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
            a_b = math.hypot(dbx, dby)
            lam_b = math.atan2(dby, dbx)
            hmod = ctypes.c_double(0.0)
            env = ctypes.c_double(0.0)
            phi = ctypes.c_double(0.0)
            g = (ctypes.c_double * 4)()
            dvx, dvy = 0.0, 0.0
            if dw10 != 0.0:
                lib.eval_harm_s14b_d(qx, qy, px, py, a_b, lam_b, 10, float(dw10), ctypes.byref(hmod), ctypes.byref(env), ctypes.byref(phi), g)
                dvx += float(g[2])
                dvy += float(g[3])
            if dw11 != 0.0:
                lib.eval_harm_s14b_d(qx, qy, px, py, a_b, lam_b, 11, float(dw11), ctypes.byref(hmod), ctypes.byref(env), ctypes.byref(phi), g)
                dvx += float(g[2])
                dvy += float(g[3])
            phys_post[idx, 3, 2] += dvx
            phys_post[idx, 3, 3] += dvy
    phys = _score_one(np.concatenate([hist_s[:SEG_1300], phys_post], axis=0))
    can["phys_raw"] = phys["raw"]
    can["phys_sign"] = phys["sign"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["phys_n_returns"] = phys["n_returns"]
    can["phys_return_edges"] = phys["return_edges"]
    can["phys_reexit_edges"] = phys["reexit_edges"]
    can["max_abs_phys_minus_can_deg"] = float(np.max(np.abs(phys["dth_post"] - can["dth_post"])))
    return can


def run_harmonic_unit_tests(lib: ctypes.CDLL, hist_s: np.ndarray, q64_edges: np.ndarray, yp0: np.ndarray) -> Dict[str, object]:
    """Run zero, single vs combined superposition, and scalar finite-difference checks for k=10 & k=11."""
    # Test states: edge 1300 (actual start) plus synthetic moderate-e and low-e test states
    test_cases = []
    # State 0: exact edge 1300
    st0 = hist_s[SEG_1300].copy()
    test_cases.append(("edge_1300_actual", st0[:3].reshape(12), st0[3].copy()))
    # State 1: moderate eccentricity test state (e ~ 0.25)
    bg1 = st0[:3].reshape(12).copy()
    bc1 = 0.5 * (st0[0] + st0[1])
    # Circular velocity v_c = sqrt(MU / r) at r = 1.0 AU, scaled for e = 0.25 at perihelion
    a_t, e_t = 1.05, 0.25
    r_p = a_t * (1.0 - e_t)
    v_p = math.sqrt(G_ASTRO * (1.0 + e_t) / r_p)
    yp1 = np.array([bc1[0] + r_p * math.cos(0.7), bc1[1] + r_p * math.sin(0.7),
                    bc1[2] - v_p * math.sin(0.7), bc1[3] + v_p * math.cos(0.7)], dtype=np.float64)
    test_cases.append(("synthetic_e0p25", bg1, yp1))
    # State 2: lower eccentricity test state (e ~ 0.08)
    a_t2, e_t2 = 0.98, 0.08
    r_p2 = a_t2 * (1.0 - e_t2)
    v_p2 = math.sqrt(G_ASTRO * (1.0 + e_t2) / r_p2)
    yp2 = np.array([bc1[0] + r_p2 * math.cos(-1.1), bc1[1] + r_p2 * math.sin(-1.1),
                    bc1[2] - v_p2 * math.sin(-1.1), bc1[3] + v_p2 * math.cos(-1.1)], dtype=np.float64)
    test_cases.append(("synthetic_e0p08", bg1, yp2))

    results = {"cases": [], "all_passed": True}
    eps = 1.0e-7

    for cname, bg, yp in test_cases:
        bg_c = np.ascontiguousarray(bg, dtype=np.float64)
        yp_c = np.ascontiguousarray(yp, dtype=np.float64)
        rhs_00 = np.empty(4, dtype=np.float64)
        rhs_10 = np.empty(4, dtype=np.float64)
        rhs_01 = np.empty(4, dtype=np.float64)
        rhs_11 = np.empty(4, dtype=np.float64)
        gr0 = ctypes.c_int(0)

        lib.eval_rhs_s14b_d(bg_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), yp_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 0.0, 0.0, rhs_00.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(gr0))
        assert gr0.value == 0
        lib.eval_rhs_s14b_d(bg_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), yp_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), -1.0, 0.0, rhs_10.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(gr0))
        assert gr0.value == 0
        lib.eval_rhs_s14b_d(bg_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), yp_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 0.0, -1.0, rhs_01.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(gr0))
        assert gr0.value == 0
        lib.eval_rhs_s14b_d(bg_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), yp_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), -1.0, -1.0, rhs_11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(gr0))
        assert gr0.value == 0

        # 1. Superposition check: (rhs_11 - rhs_00) vs (rhs_10 - rhs_00) + (rhs_01 - rhs_00)
        d_both = rhs_11 - rhs_00
        d_sum = (rhs_10 - rhs_00) + (rhs_01 - rhs_00)
        sup_abs = float(np.max(np.abs(d_both - d_sum)))
        sup_rel = sup_abs / max(float(np.max(np.abs(d_both))), 1e-30)

        # 2. Central finite difference check for k=10 (m=8) and k=11 (m=9) + independent phase check
        bc = 0.5 * (bg[:4] + bg[4:8])
        qv = np.array([yp[0] - bc[0], yp[1] - bc[1], yp[2] - bc[2], yp[3] - bc[3]], dtype=np.float64)
        a_b = math.hypot(bg[4] - bg[0], bg[5] - bg[1])
        lam_b = math.atan2(bg[5] - bg[1], bg[4] - bg[0])

        # Independent Keplerian orbital elements for phase verification
        r = math.hypot(qv[0], qv[1])
        v2 = qv[2] ** 2 + qv[3] ** 2
        a_p = 1.0 / (2.0 / r - v2 / G_ASTRO)
        h_p = qv[0] * qv[3] - qv[1] * qv[2]
        ex = (qv[3] * h_p) / G_ASTRO - qv[0] / r
        ey = -(qv[2] * h_p) / G_ASTRO - qv[1] / r
        e_p = math.hypot(ex, ey)
        varpi_p = math.atan2(ey, ex)
        beta = 1.0 / (1.0 + math.sqrt(1.0 - e_p ** 2))
        Se = (qv[0] * qv[2] + qv[1] * qv[3]) / math.sqrt(G_ASTRO * a_p)
        lam_p = math.atan2(qv[1] / a_p + ey + beta * Se * ex, qv[0] / a_p + ex - beta * Se * ey) - Se

        harm_checks = {}
        for k_val in (10, 11):
            m_exp = k_val - 2
            h0 = ctypes.c_double(0.0)
            env0 = ctypes.c_double(0.0)
            phi0 = ctypes.c_double(0.0)
            g_ana = (ctypes.c_double * 4)()
            lib.eval_harm_s14b_d(qv[0], qv[1], qv[2], qv[3], a_b, lam_b, k_val, -1.0, ctypes.byref(h0), ctypes.byref(env0), ctypes.byref(phi0), g_ana)
            g_ana_arr = np.array([g_ana[j] for j in range(4)], dtype=np.float64)

            # Verify zero dwk gives exact 0 gradient
            hz = ctypes.c_double(0.0)
            gz = (ctypes.c_double * 4)()
            lib.eval_harm_s14b_d(qv[0], qv[1], qv[2], qv[3], a_b, lam_b, k_val, 0.0, ctypes.byref(hz), None, None, gz)
            zero_ok = (hz.value == 0.0) and all(gz[j] == 0.0 for j in range(4))

            # Independent phase check: k*lam_p - 2*lam_b - (k-2)*varpi_p
            phi_indep = k_val * lam_p - 2.0 * lam_b - m_exp * varpi_p
            phi_err = abs((phi0.value - phi_indep + math.pi) % (2.0 * math.pi) - math.pi)

            # Central finite difference gradient check
            g_fd = np.empty(4, dtype=np.float64)
            for j in range(4):
                qp = qv.copy(); qp[j] += eps
                qm = qv.copy(); qm[j] -= eps
                hp = ctypes.c_double(0.0); hm = ctypes.c_double(0.0)
                gtmp = (ctypes.c_double * 4)()
                lib.eval_harm_s14b_d(qp[0], qp[1], qp[2], qp[3], a_b, lam_b, k_val, -1.0, ctypes.byref(hp), None, None, gtmp)
                lib.eval_harm_s14b_d(qm[0], qm[1], qm[2], qm[3], a_b, lam_b, k_val, -1.0, ctypes.byref(hm), None, None, gtmp)
                g_fd[j] = (hp.value - hm.value) / (2.0 * eps)

            fd_abs = float(np.max(np.abs(g_ana_arr - g_fd)))
            fd_rel = fd_abs / max(float(np.linalg.norm(g_ana_arr)), 1e-30)
            passed = bool(zero_ok and (phi_err < 1e-12) and (fd_rel < 1e-7))
            if not passed:
                results["all_passed"] = False
            harm_checks[f"k{k_val}"] = {
                "k": k_val,
                "m_ecc_power": m_exp,
                "H_val": float(h0.value),
                "env_amp": float(env0.value),
                "phi_rad": float(phi0.value),
                "phi_err_rad": float(phi_err),
                "zero_dw_exact": zero_ok,
                "grad_norm": float(np.linalg.norm(g_ana_arr)),
                "fd_max_abs_err": fd_abs,
                "fd_rel_err": fd_rel,
                "passed": passed,
            }

        sup_ok = bool(sup_rel < 1e-12)
        if not sup_ok:
            results["all_passed"] = False
        results["cases"].append({
            "case": cname,
            "e_p": float(e_p),
            "a_p": float(a_p),
            "superposition_abs_err": sup_abs,
            "superposition_rel_err": sup_rel,
            "superposition_ok": sup_ok,
            "harmonics": harm_checks,
        })
    return results


def mode_check(cache_dir: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Verify Stage 12 shared MANIFEST & 200 cells
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S12_SHARED_DIR, check=True)
    subprocess.run(["sha256sum", "-c", "--quiet", str(S12_SHARED_DIR / "cells.sha256")], cwd=cache_dir, check=True)

    # 2. Fresh compile & verify all 336x12 probes.csv ep_double hex words bit-for-bit
    lib = ensure_lib(force_rebuild=True)
    nbytes = lib.get_cells_nbytes()
    cell_cache: Dict[int, np.ndarray] = {}
    n_hex_ok, n_probes = 0, 0
    cols = [f"{k}{b}" for b in range(3) for k in ("x", "y", "vx", "vy")]
    out12 = (ctypes.c_double * 12)()
    with open(S12_SHARED_DIR / "probes.csv", newline="") as fp:
        for row in csv.DictReader(fp):
            seg, n_st, idx, c_val = int(row["segment"]), int(row["N"]), int(row["i"]), float(row["c"])
            if seg not in cell_cache:
                buf = np.fromfile(cache_dir / f"{seg}.cells", dtype=np.uint8)
                assert buf.size == nbytes
                cell_cache[seg] = buf
            lib.probe_ep_double(cell_cache[seg].ctypes.data, idx, c_val, n_st, out12)
            for m, col in enumerate(cols):
                assert float(out12[m]).hex() == row[col], f"Probe mismatch seg={seg} N={n_st} i={idx} {col}"
                n_hex_ok += 1
            n_probes += 1
    assert n_probes == 336 and n_hex_ok == 336 * 12

    # 3. Verify edge-1300 starting state & run harmonic unit tests
    hist_s, hist_t, q64_edges, yp0 = load_common_history_and_start()
    ut = run_harmonic_unit_tests(lib, hist_s, q64_edges, yp0)
    assert ut["all_passed"], f"Unit tests failed: {json.dumps(ut, indent=2)}"
    (DATA_DIR / "b_unit_tests.json").write_text(json.dumps(ut, indent=2) + "\n")

    gcc_ver = subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    info = {
        "stage12_shared_manifest_ok": True,
        "stage12_anchors_sha256": sha256_file(S12_SHARED_DIR / "anchors.bin"),
        "stage12_200_cells_ok": True,
        "probes_rows": n_probes,
        "probes_ep_double_hex_exact": f"{n_hex_ok}/{336 * 12}",
        "start_states70_sha256": hashlib.sha256(yp0.tobytes()).hexdigest(),
        "start_states70_hex": [float(x).hex() for x in yp0],
        "unit_tests_all_passed": ut["all_passed"],
        "gcc_version": gcc_ver,
        "compile_flags": "-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -lm",
        "platform": platform.platform(),
        "python": sys.version.split()[0],
    }
    (DATA_DIR / "b_setup_checks.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"[s14b:check] OK: MANIFEST, 200 .cells, probes {n_hex_ok}/4032 exact, edge-1300 states[70] exact, and ALL harmonic unit tests (k=10 & k=11 FD + superposition + zero + phase) PASSED!")
    for c in ut["cases"]:
        k10 = c["harmonics"]["k10"]
        k11 = c["harmonics"]["k11"]
        print(f"  {c['case']} (e={c['e_p']:.4f}): sup_rel={c['superposition_rel_err']:.2e}, k10 fd_rel={k10['fd_rel_err']:.2e} (phi_err={k10['phi_err_rad']:.1e}), k11 fd_rel={k11['fd_rel_err']:.2e} (phi_err={k11['phi_err_rad']:.1e})")


def _run_one_arm(job: Tuple[str, float, float, int, str, np.ndarray]) -> Dict[str, object]:
    arm, dw10, dw11, n_st, cache_dir_str, yp0 = job
    STATES_DIR.mkdir(parents=True, exist_ok=True)
    out_path = STATES_DIR / f"b14_{arm}_rk8_kahan_{n_st}.npz"
    if out_path.exists():
        z = np.load(out_path)
        return {
            "arm": arm, "n_steps_seg": n_st, "cached": True,
            "stop_seg": int(z["stop_seg"]), "total_steps": int(z["total_steps"]),
            "total_guards": int(z["total_guards"]), "guard_reason": str(z["guard_reason_str"]),
            "wall_sec": float(z["wall_sec"]),
        }

    lib = ensure_lib(force_rebuild=False)
    yp_init = np.ascontiguousarray(yp0, dtype=np.float64)
    left_step = (9 * n_st) // 20
    span_steps = n_st // 10

    out_edges = np.full((N_SEGS + 1, 4), np.nan, dtype=np.float64)
    out_dense = np.full((N_SEGS, DENSE_PER_SEG, 4), np.nan, dtype=np.float64)
    out_seg_guards = np.zeros(N_SEGS, dtype=np.int64)
    out_seg_reasons = np.zeros(N_SEGS, dtype=np.int32)
    out_seg_steps = np.zeros(N_SEGS, dtype=np.int64)
    completed_segs = ctypes.c_int32(0)
    total_guards = ctypes.c_int64(0)
    guard_reason = ctypes.c_int32(0)
    total_steps = ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_factorial_rk8_s14b(
        cache_dir_str.encode("utf-8"),
        yp_init.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        N_SEGS, n_st, float(dw10), float(dw11), left_step, span_steps, DENSE_PER_SEG,
        out_edges.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_dense.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_seg_guards.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        out_seg_reasons.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out_seg_steps.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(completed_segs),
        ctypes.byref(total_guards),
        ctypes.byref(guard_reason),
        ctypes.byref(total_steps),
    )
    wall = round(time.monotonic() - t0, 2)
    assert rc == 0, f"run_factorial_rk8_s14b failed rc={rc} on {arm}_{n_st}"
    n_comp = int(completed_segs.value)
    stop_seg = SEG_1300 + n_comp
    reason_str = decode_guard_reason(int(guard_reason.value))

    valid_edges = out_edges[:n_comp + 1].copy()
    valid_dense = out_dense[:n_comp].copy()
    assert np.isfinite(valid_edges).all() and np.isfinite(valid_dense).all()
    assert np.array_equal(valid_edges[0], yp_init)
    if n_comp > 0:
        assert np.array_equal(valid_edges[1:], valid_dense[:, -1, :])

    np.savez_compressed(
        out_path,
        planet_edges=valid_edges,
        planet_dense=valid_dense,
        seg_guards=out_seg_guards,
        seg_reasons=out_seg_reasons,
        seg_steps=out_seg_steps,
        completed_segs=n_comp,
        stop_seg=stop_seg,
        total_guards=int(total_guards.value),
        guard_reason=int(guard_reason.value),
        guard_reason_str=reason_str,
        total_steps=int(total_steps.value),
        timeout=False,
        wall_sec=wall,
        n_steps_seg=n_st,
        arm=arm,
        dw10=float(dw10),
        dw11=float(dw11),
        left_step=left_step,
        span_steps=span_steps,
    )
    return {
        "arm": arm, "n_steps_seg": n_st, "cached": False,
        "stop_seg": stop_seg, "total_steps": int(total_steps.value),
        "total_guards": int(total_guards.value), "guard_reason": reason_str,
        "wall_sec": wall,
    }


def mode_run_tier(n_target: int, cache_dir: Path, workers: int) -> None:
    ensure_lib(force_rebuild=False)
    _, _, _, yp0 = load_common_history_and_start()
    jobs = [(arm, dw10, dw11, n_target, str(cache_dir.resolve()), yp0) for arm, dw10, dw11 in ARMS]
    t0 = time.monotonic()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_run_one_arm, j) for j in jobs]
        for fut in cf.as_completed(futs):
            r = fut.result()
            print(
                f"[s14b:run_{n_target}] done {r['arm']}: stop={r['stop_seg']} steps={r['total_steps']} "
                f"guards={r['total_guards']} ({r['guard_reason']}) wall={r['wall_sec']}s cached={r['cached']}",
                flush=True,
            )
    print(f"[s14b:run_{n_target}] All 4 arms finished in {time.monotonic() - t0:.1f}s wall.")


def mode_analyze() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_lib(force_rebuild=False)
    hist_s, hist_t, q64_edges, _ = load_common_history_and_start()

    # 1. Sample-by-sample agreement of drop10 and full with Stage 12 Neon K archives
    s12_rows = []
    for n_st in (96000, 128000):
        for arm, s12_arm in (("drop10", "w10"), ("full", "base")):
            new_z = np.load(STATES_DIR / f"b14_{arm}_rk8_kahan_{n_st}.npz")
            old_z = np.load(S12_NEON_DIR / "data" / "b_states" / f"b_{s12_arm}_rk8_d_kahan_epdbl_{n_st}.npz")
            ne, oe = new_z["planet_edges"], old_z["planet_edges"]
            nd, od = new_z["planet_dense"], old_z["planet_dense"]
            same_shape = (ne.shape == oe.shape) and (nd.shape == od.shape)
            same_e = bool(same_shape and np.array_equal(ne, oe))
            same_d = bool(same_shape and np.array_equal(nd, od))
            max_e = float(np.max(np.abs(ne - oe))) if same_shape else float("nan")
            max_d = float(np.max(np.abs(nd - od))) if same_shape else float("nan")
            s12_rows.append({
                "arm": arm,
                "n_steps_seg": n_st,
                "s12_reference": f"b_{s12_arm}_rk8_d_kahan_epdbl_{n_st}.npz",
                "same_shape": same_shape,
                "same_201_edges_bitwise": same_e,
                "same_12800_dense_bitwise": same_d,
                "max_edge_diff": max_e,
                "max_dense_diff": max_d,
            })
    df_s12 = pd.DataFrame(s12_rows)
    df_s12.to_csv(DATA_DIR / "b_s12_agreement.csv", index=False)
    print("[s14b:analyze] Stage 12 Neon K Sample-by-Sample Agreement:")
    print(df_s12[["arm", "n_steps_seg", "same_201_edges_bitwise", "same_12800_dense_bitwise", "max_edge_diff", "max_dense_diff"]].to_string(index=False))

    # 2. Score all 8 runs on all 4 clocks
    ev_rows = []
    scored: Dict[Tuple[int, str], Dict[str, object]] = {}
    edges_map: Dict[Tuple[int, str], np.ndarray] = {}
    for n_st in (96000, 128000):
        for arm, dw10, dw11 in ARMS:
            z = np.load(STATES_DIR / f"b14_{arm}_rk8_kahan_{n_st}.npz")
            pe = z["planet_edges"].astype(np.float64)
            sc = score_factorial_path(hist_s, hist_t, q64_edges, pe, dw10, dw11, lib)
            scored[(n_st, arm)] = sc
            edges_map[(n_st, arm)] = pe
            ev_rows.append({
                "n_steps_seg": n_st,
                "arm": arm,
                "dw10": dw10,
                "dw11": dw11,
                "completed_segs": int(z["completed_segs"]),
                "stop_seg": int(z["stop_seg"]),
                "total_steps": int(z["total_steps"]),
                "total_guards": int(z["total_guards"]),
                "guard_reason": str(z["guard_reason_str"]),
                "timeout": bool(z["timeout"]),
                "wall_sec": float(z["wall_sec"]),
                "cutoff_raw": sc["cutoff_raw"],
                "cutoff_med3": sc["cutoff_med3"],
                "cutoff_persist3": sc["cutoff_persist3"],
                "crossed": sc["crossed"],
                "raw": sc["raw"],
                "sign": sc["sign"],
                "med3": sc["med3"],
                "med3_sign": sc["med3_sign"],
                "persist3": sc["persist3"],
                "persist3_sign": sc["persist3_sign"],
                "phys_raw": sc["phys_raw"],
                "phys_sign": sc["phys_sign"],
                "phys_med3": sc["phys_med3"],
                "phys_persist3": sc["phys_persist3"],
                "n_returns": sc["n_returns"],
                "return_edges": json.dumps(sc["return_edges"]),
                "reexit_edges": json.dumps(sc["reexit_edges"]),
                "phys_n_returns": sc["phys_n_returns"],
                "peak_abs_deg": sc["peak_abs_deg"],
                "peak_edge": sc["peak_edge"],
                "theta_end_deg": sc["theta_end"],
                "e_peak": sc["e_peak"],
                "a_min": sc["a_min"],
                "a_max": sc["a_max"],
                "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
                "escaped": sc["escaped"],
                "escape_edge": sc["escape_edge"],
            })
    df_ev = pd.DataFrame(ev_rows)
    df_ev.to_csv(DATA_DIR / "b_events.csv", index=False)
    print("\n[s14b:analyze] All 8 Compensated Factorial Paths (4 Clocks):")
    print(df_ev[["n_steps_seg", "arm", "stop_seg", "total_guards", "raw", "sign", "med3", "persist3", "phys_raw", "n_returns", "peak_abs_deg", "theta_end_deg", "e_peak"]].to_string(index=False))

    # 3. 2x2 Simple Effects & Interaction I = D - X - Y + F on each grid & each clock
    fac_rows = []
    for n_st in (96000, 128000):
        common_stop = min(int(scored[(n_st, a)]["stop_seg"]) for a, _, _ in ARMS)
        for clock, sign_col, cut_off in (
            ("raw", "sign", common_stop),
            ("med3", "med3_sign", common_stop - 1),
            ("persist3", "persist3_sign", common_stop - 2),
            ("phys_raw", "phys_sign", common_stop),
        ):
            vals = {}
            signs = {}
            cens = {}
            for a, _, _ in ARMS:
                t_v = int(scored[(n_st, a)][clock])
                s_v = int(scored[(n_st, a)][sign_col])
                is_cens = (t_v < 0) or (t_v > cut_off)
                vals[a] = t_v if not is_cens else -1
                signs[a] = s_v if not is_cens else 0
                cens[a] = is_cens
            F, X, Y, D = vals["full"], vals["drop10"], vals["drop11"], vals["both"]
            any_cens = any(cens.values())
            all_same_sign = (not any_cens) and (len(set(signs.values())) == 1)

            def diff_or_nan(a: int, b: int) -> float:
                return float(a - b) if (a >= 0 and b >= 0) else float("nan")

            d10_keep11 = diff_or_nan(X, F)
            d10_drop11 = diff_or_nan(D, Y)
            d11_keep10 = diff_or_nan(Y, F)
            d11_drop10 = diff_or_nan(D, X)
            inter_I = float(D - X - Y + F) if not any_cens else float("nan")

            opp_single = bool((not any_cens) and (d10_keep11 * d11_keep10 < 0))
            sign_rev_10 = bool((not any_cens) and (d10_keep11 * d10_drop11 < 0))
            sign_rev_11 = bool((not any_cens) and (d11_keep10 * d11_drop10 < 0))
            nonadd_only = bool((not any_cens) and (inter_I != 0) and (not opp_single) and (not sign_rev_10) and (not sign_rev_11))

            fac_rows.append({
                "n_steps_seg": n_st,
                "clock": clock,
                "four_way_common_cutoff": cut_off,
                "F_full": F, "X_drop10": X, "Y_drop11": Y, "D_both": D,
                "sign_F": signs["full"], "sign_X": signs["drop10"], "sign_Y": signs["drop11"], "sign_D": signs["both"],
                "any_censored": any_cens,
                "all_same_direction": all_same_sign,
                "X_minus_F_segs": d10_keep11, "X_minus_F_yr": d10_keep11 * H_SEG,
                "D_minus_Y_segs": d10_drop11, "D_minus_Y_yr": d10_drop11 * H_SEG,
                "Y_minus_F_segs": d11_keep10, "Y_minus_F_yr": d11_keep10 * H_SEG,
                "D_minus_X_segs": d11_drop10, "D_minus_X_yr": d11_drop10 * H_SEG,
                "I_segs": inter_I, "I_yr": inter_I * H_SEG,
                "opposite_single_effects": opp_single,
                "conditional_sign_reversal_10": sign_rev_10,
                "conditional_sign_reversal_11": sign_rev_11,
                "nonadditivity_only": nonadd_only,
                "res_check_abs_XF_gt_1": bool(abs(d10_keep11) > 1.0) if np.isfinite(d10_keep11) else False,
                "res_check_abs_DY_gt_1": bool(abs(d10_drop11) > 1.0) if np.isfinite(d10_drop11) else False,
                "res_check_abs_YF_gt_1": bool(abs(d11_keep10) > 1.0) if np.isfinite(d11_keep10) else False,
                "res_check_abs_DX_gt_1": bool(abs(d11_drop10) > 1.0) if np.isfinite(d11_drop10) else False,
                "res_check_abs_I_gt_2": bool(abs(inter_I) > 2.0) if np.isfinite(inter_I) else False,
            })
    df_fac = pd.DataFrame(fac_rows)
    df_fac.to_csv(DATA_DIR / "b_factorial_interaction.csv", index=False)
    print("\n[s14b:analyze] 2x2 Simple Effects & Interaction I = D - X - Y + F:")
    print(df_fac[["n_steps_seg", "clock", "F_full", "X_drop10", "Y_drop11", "D_both", "X_minus_F_segs", "D_minus_Y_segs", "Y_minus_F_segs", "D_minus_X_segs", "I_segs", "I_yr", "opposite_single_effects", "conditional_sign_reversal_10", "conditional_sign_reversal_11"]].to_string(index=False))

    # 4. Per-segment outer-angle trajectories, contrasts to full, and interaction trajectory I_theta(s)
    traj_rows = []
    for n_st in (96000, 128000):
        common_len = min(len(scored[(n_st, a)]["dth_post"]) for a, _, _ in ARMS)
        dF = scored[(n_st, "full")]["dth_post"][:common_len]
        dX = scored[(n_st, "drop10")]["dth_post"][:common_len]
        dY = scored[(n_st, "drop11")]["dth_post"][:common_len]
        dD = scored[(n_st, "both")]["dth_post"][:common_len]
        for k_i in range(common_len):
            seg = SEG_1300 + k_i
            traj_rows.append({
                "n_steps_seg": n_st,
                "edge": seg,
                "time_yr": seg * H_SEG,
                "theta_F_deg": float(dF[k_i]),
                "theta_X_deg": float(dX[k_i]),
                "theta_Y_deg": float(dY[k_i]),
                "theta_D_deg": float(dD[k_i]),
                "X_minus_F_deg": float(dX[k_i] - dF[k_i]),
                "Y_minus_F_deg": float(dY[k_i] - dF[k_i]),
                "D_minus_F_deg": float(dD[k_i] - dF[k_i]),
                "I_theta_deg": float(dD[k_i] - dX[k_i] - dY[k_i] + dF[k_i]),
            })
    df_tr = pd.DataFrame(traj_rows)
    df_tr.to_csv(DATA_DIR / "b_trajectories.csv", index=False)

    # 5. Harmonic diagnostics (10:2 & 11:2 envelope strength & formal phases on common window, 128k & 96k)
    harm_rows = []
    for n_st in (96000, 128000):
        common_len = min(len(edges_map[(n_st, a)]) for a, _, _ in ARMS)
        for arm, dw10, dw11 in ARMS:
            pe = edges_map[(n_st, arm)][:common_len]
            e_arr = scored[(n_st, arm)]["e_post"][:common_len]
            a_arr = scored[(n_st, arm)]["a_post"][:common_len]
            for k_i in range(common_len):
                seg = SEG_1300 + k_i
                bg_st = q64_edges[k_i]
                bc = 0.5 * (bg_st[0] + bg_st[1])
                qx, qy = float(pe[k_i, 0] - bc[0]), float(pe[k_i, 1] - bc[1])
                px, py = float(pe[k_i, 2] - bc[2]), float(pe[k_i, 3] - bc[3])
                a_b = math.hypot(float(bg_st[1, 0] - bg_st[0, 0]), float(bg_st[1, 1] - bg_st[0, 1]))
                lam_b = math.atan2(float(bg_st[1, 1] - bg_st[0, 1]), float(bg_st[1, 0] - bg_st[0, 0]))
                h10, env10, phi10 = ctypes.c_double(0.0), ctypes.c_double(0.0), ctypes.c_double(0.0)
                h11, env11, phi11 = ctypes.c_double(0.0), ctypes.c_double(0.0), ctypes.c_double(0.0)
                g = (ctypes.c_double * 4)()
                # Evaluate natural full-gravity Hamiltonian strength (dw = +1.0 for sign convention H = -MU*amp*Wr)
                lib.eval_harm_s14b_d(qx, qy, px, py, a_b, lam_b, 10, 1.0, ctypes.byref(h10), ctypes.byref(env10), ctypes.byref(phi10), g)
                lib.eval_harm_s14b_d(qx, qy, px, py, a_b, lam_b, 11, 1.0, ctypes.byref(h11), ctypes.byref(env11), ctypes.byref(phi11), g)
                harm_rows.append({
                    "n_steps_seg": n_st,
                    "arm": arm,
                    "edge": seg,
                    "e_p": float(e_arr[k_i]),
                    "a_p": float(a_arr[k_i]),
                    "env_10_AU2yr2": float(env10.value),
                    "env_11_AU2yr2": float(env11.value),
                    "H10_formal": float(h10.value),
                    "H11_formal": float(h11.value),
                    "phi10_deg": math.degrees(float(phi10.value)),
                    "phi11_deg": math.degrees(float(phi11.value)),
                    "term10_removed": bool(dw10 != 0.0 and seg >= 1301),
                    "term11_removed": bool(dw11 != 0.0 and seg >= 1301),
                })
    pd.DataFrame(harm_rows).to_csv(DATA_DIR / "b_harmonics.csv", index=False)
    print("\n[s14b:analyze] Saved b_s12_agreement.csv, b_events.csv, b_factorial_interaction.csv, b_trajectories.csv, b_harmonics.csv.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 14 Part B (Neon Independent) 10:2 x 11:2 Driver")
    parser.add_argument("--mode", choices=["check", "run_96k", "run_128k", "analyze", "all"], required=True)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.mode in ("check", "all"):
        mode_check(args.cache)
    if args.mode in ("run_96k", "all"):
        mode_run_tier(96000, args.cache, args.workers)
    if args.mode in ("run_128k", "all"):
        mode_run_tier(128000, args.cache, args.workers)
    if args.mode in ("analyze", "all"):
        mode_analyze()


if __name__ == "__main__":
    main()
