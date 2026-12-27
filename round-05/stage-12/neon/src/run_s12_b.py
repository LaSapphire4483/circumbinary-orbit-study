#!/usr/bin/env python3
"""
Round 05 Stage 12 Part B (Neon Independent) — Planet-Only Integration on Shared High-Precision Ephemeris

Modes:
  check   : Verify shared MANIFEST.sha256, anchors.bin SHA-256, 200 cached .cells against cells.sha256,
            and all 336 x 12 hex float64 probes in probes.csv via our own compiled C library.
  tier1   : Common minimum matrix + step refinement (rk8_d on ep_double: base 96k/128k, w10 96k/128k/160k/192k,
            each paired ordinary vs per-segment Kahan; 12 runs).
  tier2   : Independent symplectic solver family (gl6_d 3-stage Gauss-Legendre IRK6 on ep_double:
            base 128k, w10 96k/128k, each paired ordinary vs Kahan; 6 runs).
  tier3   : Higher-precision planet arithmetic on IDENTICAL ep_double background
            (rk8_ld 80-bit long double: base 128k, w10 96k/128k/160k;
             rk8_q128 128-bit __float128: w10 96k/128k; 6 runs).
  tier4   : Strictly segregated controls:
            (4a) Altered background evaluation precision ep_extended (rk8_ld: base 128k, w10 96k/128k/160k; 4 runs)
            (4b) Initial-condition ULP perturbation & FTLE probe on w10 (rk8_ld + ep_extended, 128k; 4 runs).
  analyze : Score all archived Part B runs using official anchors.bin high words q64, build pairwise
            divergence tables (edges 1301, 1303, >1 deg, >10 deg, >90 deg), and save CSV summaries.
"""

from __future__ import annotations

import argparse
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
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE_DIR = REPO_ROOT / "round-05" / "stage-12" / "neon"
SHARED_DIR = REPO_ROOT / "round-05" / "stage-12" / "shared"
SRC_DIR = STAGE_DIR / "src"
DATA_DIR = STAGE_DIR / "data"
B_STATES_DIR = DATA_DIR / "b_states"
B_SEG_STATES_DIR = DATA_DIR / "b_segregated_states"

C_SRC = SRC_DIR / "planet_ephem_s12b.c"
SO_PATH = SRC_DIR / "libplanet_ephem_s12b.so"

S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"
V1_CAL_PATH = REPO_ROOT / "round-05" / "stage-2" / "neon" / "data" / "v1_calibration.json"

DEFAULT_CACHE = Path("/tmp/s12_ephem_cache")
EXPECTED_ANCHORS_SHA256 = "93cb90f83ad87dcb386016f766df70b208c6ca5754fffc52ea50197de9b9bdf9"

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
SEG_1230 = 1230
SEG_START = 1300
SEG_END = 1500
N_SEGS = SEG_END - SEG_START
DENSE_PER_SEG = 64
FINE_SEG0 = 3200

COMPILE_FLAGS = [
    "-std=c11", "-O3", "-march=native", "-fno-math-errno",
    "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra",
    "-shared", "-fPIC",
]

SOLVER_IDS = {"rk8_d": 0, "gl6_d": 1, "rk8_ld": 2, "rk8_q128": 3}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compile_s12b() -> None:
    cmd = ["gcc", *COMPILE_FLAGS, str(C_SRC), "-lquadmath", "-lm", "-o", str(SO_PATH)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    if res.stderr.strip():
        raise RuntimeError(f"Compiler warnings in planet_ephem_s12b.c:\n{res.stderr}")


def bind_s12b() -> ctypes.CDLL:
    lib = ctypes.CDLL(str(SO_PATH))
    lib.get_cells_nbytes.argtypes = []
    lib.get_cells_nbytes.restype = ctypes.c_size_t

    lib.probe_ep_double.argtypes = [
        ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.probe_ep_double.restype = None

    lib.eval_point_s12b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s12b_d.restype = None

    lib.run_planet_ephem_s12b.argtypes = [
        ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_planet_ephem_s12b.restype = ctypes.c_int
    return lib


def load_shared_edges_and_history() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (hist_s, hist_t, q64_edges[201,3,4], yp0[4])."""
    pre = np.load(S7_PRE_DIR / "pre1230_own_p09.npz")
    post = np.load(S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    assert np.array_equal(pre_s[SEG_1230], post_s[0])
    hist_s = np.concatenate([pre_s[:SEG_1230], post_s], axis=0)
    hist_t = np.concatenate([pre_t[:SEG_1230], post_t], axis=0)

    anchors = np.fromfile(SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert anchors.shape == (13001, 3, 4, 2) and np.isfinite(anchors).all()
    q64_edges = anchors[::65, :, :, 0].copy()  # (201, 3, 4) official high words
    assert np.array_equal(q64_edges[0], hist_s[SEG_START, :3, :]), "Edge 1300 massive state mismatch!"
    yp0 = hist_s[SEG_START, 3, :].copy()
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
    lam_o = np.arctan2(ro[:, 1] / a_o + ky + beta_o * Se_o * kx,
                       ro[:, 0] / a_o + kx - beta_o * Se_o * ky) - Se_o
    return 2.0 * (varpi_p - lam_o), e_p, a_p


def score_planet_on_edges(
    hist_s: np.ndarray, hist_t: np.ndarray, q64_edges: np.ndarray,
    planet_edges: np.ndarray, dw10: float
) -> Dict[str, object]:
    """Assemble full 4-body edge states using official q64_edges and score all 4 clocks."""
    lib = bind_s12b()
    n_pts = len(planet_edges)
    post_s = np.empty((n_pts, 4, 4), dtype=np.float64)
    post_s[:, :3, :] = q64_edges[:n_pts]
    post_s[:, 3, :] = planet_edges

    post_t = H_SEG * np.arange(SEG_START, SEG_START + n_pts, dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_START], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_START], post_t], axis=0)

    def _score(s_all: np.ndarray) -> Dict[str, object]:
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

        if crossed:
            k0 = int(hits[0])
            cdir = 1 if dth[k0] > 0.0 else -1
            first_3c = -1
            for idx in range(k0, len(above) - 2):
                if above[idx] and above[idx + 1] and above[idx + 2]:
                    first_3c = idx
                    break
            ret_entries = [int(idx) for idx in range(k0 + 1, len(above)) if (not above[idx]) and above[idx - 1]]
            ret_total = int(np.sum(~above[k0 + 1:]))
        else:
            k0, cdir, first_3c, ret_entries, ret_total = -1, 0, -1, [], 0

        dth_post = dth[SEG_START:]
        e_post = e_p[SEG_START:]
        a_post = a_p[SEG_START:]
        pk_i = int(np.argmax(np.abs(dth_post)))
        esc_mask = (~np.isfinite(a_post)) | (a_post <= 0.0) | (a_post > 5.0) | (e_post >= 1.0)
        escaped = bool(np.any(esc_mask))
        esc_edge = int(SEG_START + int(np.flatnonzero(esc_mask)[0])) if escaped else -1

        return {
            "crossed": crossed,
            "raw": k0,
            "direction": cdir,
            "med3": first_m3,
            "persist3": first_3c,
            "n_return_entries": len(ret_entries),
            "return_edges": ret_entries,
            "n_return_total_edges": ret_total,
            "peak_abs_deg": float(abs(dth_post[pk_i])),
            "peak_edge": int(SEG_START + pk_i),
            "theta_1301": float(dth[1301]) if len(dth) > 1301 else float("nan"),
            "theta_1303": float(dth[1303]) if len(dth) > 1303 else float("nan"),
            "theta_1476": float(dth[1476]) if len(dth) > 1476 else float("nan"),
            "theta_1477": float(dth[1477]) if len(dth) > 1477 else float("nan"),
            "theta_1478": float(dth[1478]) if len(dth) > 1478 else float("nan"),
            "theta_end": float(dth[-1]),
            "e_peak": float(np.nanmax(e_post)),
            "a_min": float(np.nanmin(a_post)),
            "a_max": float(np.nanmax(a_post)),
            "escaped": escaped,
            "escape_edge": esc_edge,
            "cutoff_seg": int(SEG_START + n_pts - 1),
            "dth_post": dth_post,
        }

    can = _score(full_s)
    phys_post = post_s.copy()
    if dw10 != 0.0:
        for idx in range(1, n_pts):
            st = post_s[idx]
            bc = 0.5 * (st[0] + st[1])
            qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
            px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
            dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
            a_b = math.hypot(dbx, dby)
            lam_b = math.atan2(dby, dbx)
            hmod = ctypes.c_double(0.0)
            grad = (ctypes.c_double * 4)()
            lib.eval_point_s12b_d(qx, qy, px, py, a_b, lam_b, float(dw10), ctypes.byref(hmod), grad)
            phys_post[idx, 3, 2] += float(grad[2])
            phys_post[idx, 3, 3] += float(grad[3])
    phys_full = np.concatenate([hist_s[:SEG_START], phys_post], axis=0)
    phys = _score(phys_full)
    can["phys_raw"] = phys["raw"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["max_abs_phys_minus_can_deg"] = float(np.max(np.abs(phys["dth_post"] - can["dth_post"])))
    return can


def mode_check(cache_dir: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    compile_s12b()
    lib = bind_s12b()
    hist_s, hist_t, q64_edges, yp0 = load_shared_edges_and_history()

    # 1. Verify MANIFEST.sha256 & anchors.bin exact SHA-256
    manifest_rows = []
    for line in (SHARED_DIR / "MANIFEST.sha256").read_text().strip().splitlines():
        exp, fname = line.split()
        act = sha256_file(SHARED_DIR / fname)
        assert act == exp, f"MANIFEST mismatch on {fname}: {act} != {exp}"
        manifest_rows.append({"file": fname, "sha256": act, "ok": True})
    anchors_sha = sha256_file(SHARED_DIR / "anchors.bin")
    assert anchors_sha == EXPECTED_ANCHORS_SHA256, f"anchors.bin SHA mismatch: {anchors_sha}"

    # 2. Verify all 200 cached .cells blocks against cells.sha256
    cell_lines = (SHARED_DIR / "cells.sha256").read_text().strip().splitlines()
    assert len(cell_lines) == 200
    nbytes_expected = int(lib.get_cells_nbytes())
    for line in cell_lines:
        exp, cname = line.split()
        cp = cache_dir / cname
        assert cp.exists(), f"Missing cached cell block {cp}"
        assert cp.stat().st_size == nbytes_expected, f"Size mismatch on {cp}"
        act = sha256_file(cp)
        assert act == exp, f"Cell SHA mismatch on {cname}: {act} != {exp}"

    # 3. Verify ALL 336 rows x 12 hex floats of probes.csv using OUR OWN libplanet_ephem_s12b.so::probe_ep_double!
    loaded_grids: Dict[int, np.ndarray] = {}
    n_probes = 0
    n_values = 0
    with open(SHARED_DIR / "probes.csv", newline="") as fp:
        reader = csv.DictReader(fp)
        cols = [f"{k}{b}" for b in range(3) for k in ("x", "y", "vx", "vy")]
        for row in reader:
            seg = int(row["segment"])
            n_st = int(row["N"])
            idx = int(row["i"])
            c_val = float(row["c"])
            if seg not in loaded_grids:
                loaded_grids[seg] = np.fromfile(cache_dir / f"{seg}.cells", dtype=np.uint8)
            out = np.empty(12, dtype=np.float64)
            lib.probe_ep_double(loaded_grids[seg].ctypes.data, idx, c_val, n_st, out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
            for j, col in enumerate(cols):
                exp_hex = row[col]
                got_hex = float(out[j]).hex()
                assert got_hex == exp_hex, f"Probe mismatch seg={seg} N={n_st} i={idx} c={c_val} {col}: {got_hex} != {exp_hex}"
                n_values += 1
            n_probes += 1
    assert n_probes == 336 and n_values == 336 * 12

    # 4. Verify i=0, c=0 equals post-opening-contraction anchor[1] (NOT raw edge anchor[0])
    anchors = np.fromfile(SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    out0 = np.empty(12, dtype=np.float64)
    lib.probe_ep_double(loaded_grids[1300].ctypes.data, 0, 0.0, 96000, out0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    diff_vs_post_kick = float(np.max(np.abs(out0 - anchors[1, :, :, 0].reshape(12))))
    diff_vs_raw_edge = float(np.max(np.abs(out0 - anchors[0, :, :, 0].reshape(12))))
    assert diff_vs_post_kick < 1e-14 and diff_vs_raw_edge > 1e-5

    gcc_ver = subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    info = {
        "anchors_sha256": anchors_sha,
        "anchors_sha256_matches_task": anchors_sha == EXPECTED_ANCHORS_SHA256,
        "manifest_files_verified": len(manifest_rows),
        "cells_blocks_verified": len(cell_lines),
        "cell_block_nbytes": nbytes_expected,
        "probes_verified_rows": n_probes,
        "probes_verified_hex_values": n_values,
        "ep_double_seg1300_i0_c0_diff_vs_post_opening_kick": diff_vs_post_kick,
        "ep_double_seg1300_i0_c0_diff_vs_raw_edge1300": diff_vs_raw_edge,
        "edge1300_massive_bitwise_matches_p09_states70": True,
        "gcc_version": gcc_ver,
        "compile_flags": COMPILE_FLAGS,
        "float_precisions": {
            "rk8_d": "IEEE-754 binary64 (53-bit mantissa, eps=2.220e-16)",
            "gl6_d": "IEEE-754 binary64 (53-bit mantissa, 3-stage symplectic IRK6)",
            "rk8_ld": "x87 80-bit extended long double (64-bit mantissa, eps=1.084e-19)",
            "rk8_q128": "IEEE-754 binary128 __float128 (113-bit mantissa, eps=1.926e-34)",
        },
        "cache_dir": str(cache_dir),
    }
    (DATA_DIR / "b_ephem_check.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"[b:check] OK! MANIFEST ({len(manifest_rows)} files), 200/200 cells, and {n_probes}/336 probes ({n_values} hex values) verified 100% bit-for-bit!")


def build_jobs(tier: str, cache_dir: Path, yp0: np.ndarray) -> List[Dict[str, object]]:
    jobs: List[Dict[str, object]] = []

    def add(group: str, arm: str, solver: str, n_st: int, kahan: int, bg_mode: int = 0, dx0: float = 0.0) -> None:
        dw10 = 0.0 if arm == "base" else -1.0
        left = -1 if arm == "base" else int(round(0.45 * n_st))
        span = 0 if arm == "base" else int(round(0.10 * n_st))
        k_tag = "kahan" if kahan else ("ld" if solver == "rk8_ld" else ("q128" if solver == "rk8_q128" else "ord"))
        bg_tag = "epext" if bg_mode == 1 else "epdbl"
        pert_tag = "" if dx0 == 0.0 else (f"_dx{dx0:+.0e}".replace("+", "p").replace("-", "m"))
        tag = f"b_{arm}_{solver}_{k_tag}_{bg_tag}_{n_st}{pert_tag}"
        out_dir = B_SEG_STATES_DIR if (bg_mode == 1 or dx0 != 0.0) else B_STATES_DIR
        y_init = yp0.copy()
        y_init[0] += dx0
        jobs.append({
            "group": group,
            "tag": tag,
            "arm": arm,
            "solver": solver,
            "solver_id": SOLVER_IDS[solver],
            "n_steps_seg": n_st,
            "use_kahan": kahan,
            "bg_mode": bg_mode,
            "bg_label": "ep_extended" if bg_mode == 1 else "ep_double",
            "dx0_AU": dx0,
            "dw10": dw10,
            "left_step": left,
            "span_steps": span,
            "yp0": y_init,
            "cache_dir": str(cache_dir),
            "out_path": str(out_dir / f"{tag}.npz"),
        })

    if tier == "tier1":
        for n_st in (96000, 128000):
            for k in (0, 1):
                add("tier1_common", "base", "rk8_d", n_st, k, 0)
        for n_st in (96000, 128000, 160000, 192000):
            for k in (0, 1):
                add("tier1_common", "w10", "rk8_d", n_st, k, 0)
    elif tier == "tier2":
        for k in (0, 1):
            add("tier2_symplectic", "base", "gl6_d", 128000, k, 0)
        for n_st in (96000, 128000):
            for k in (0, 1):
                add("tier2_symplectic", "w10", "gl6_d", n_st, k, 0)
    elif tier == "tier3":
        add("tier3_highprec", "base", "rk8_ld", 128000, 0, 0)
        for n_st in (96000, 128000, 160000):
            add("tier3_highprec", "w10", "rk8_ld", n_st, 0, 0)
        for n_st in (96000, 128000):
            add("tier3_highprec", "w10", "rk8_q128", n_st, 0, 0)
    elif tier == "tier4":
        add("tier4a_ep_extended", "base", "rk8_ld", 128000, 0, 1)
        for n_st in (96000, 128000, 160000):
            add("tier4a_ep_extended", "w10", "rk8_ld", n_st, 0, 1)
        for dx0 in (-1e-15, +1e-15, -1e-13, +1e-13):
            add("tier4b_ftle_pert", "w10", "rk8_ld", 128000, 0, 1, dx0=dx0)
    return jobs


def _run_one_planet_job(job: Dict[str, object]) -> Dict[str, object]:
    out_path = Path(job["out_path"])
    if out_path.exists():
        d = np.load(out_path)
        return {
            "tag": job["tag"],
            "cached": True,
            "wall_sec": float(d["wall_sec"]),
            "guard_hits": int(d["guard_hits"]),
            "total_steps": int(d["total_steps"]),
        }

    t0 = time.monotonic()
    lib = bind_s12b()
    yp0 = np.ascontiguousarray(job["yp0"], dtype=np.float64)
    out_edges = np.empty((N_SEGS + 1, 4), dtype=np.float64)
    out_dense = np.empty((N_SEGS * DENSE_PER_SEG, 4), dtype=np.float64)
    out_fine0 = np.empty((FINE_SEG0 + 1, 4), dtype=np.float64)
    seg_gh = np.empty(N_SEGS, dtype=np.int64)
    gh, nst, iters = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)

    rc = lib.run_planet_ephem_s12b(
        str(job["cache_dir"]).encode("utf-8"),
        yp0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        N_SEGS, int(job["n_steps_seg"]),
        float(job["dw10"]), int(job["left_step"]), int(job["span_steps"]),
        int(job["solver_id"]), int(job["use_kahan"]), int(job["bg_mode"]),
        DENSE_PER_SEG, FINE_SEG0,
        out_edges.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_dense.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_fine0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        seg_gh.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(gh), ctypes.byref(nst), ctypes.byref(iters),
    )
    if rc != 0:
        raise RuntimeError(f"run_planet_ephem_s12b failed for {job['tag']} with rc={rc}")
    elapsed = time.monotonic() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out_path,
        planet_edges=out_edges,
        planet_dense=out_dense.reshape(N_SEGS, DENSE_PER_SEG, 4),
        planet_fine0=out_fine0,
        time=H_SEG * np.arange(SEG_START, SEG_END + 1, dtype=np.float64),
        seg_guards=seg_gh,
        guard_hits=int(gh.value),
        total_steps=int(nst.value),
        extra_iters=int(iters.value),
        wall_sec=round(elapsed, 2),
        tag=str(job["tag"]),
        group=str(job["group"]),
        arm=str(job["arm"]),
        solver=str(job["solver"]),
        n_steps_seg=int(job["n_steps_seg"]),
        use_kahan=int(job["use_kahan"]),
        bg_mode=int(job["bg_mode"]),
        bg_label=str(job["bg_label"]),
        dx0_AU=float(job["dx0_AU"]),
        dw10=float(job["dw10"]),
    )
    return {
        "tag": job["tag"],
        "cached": False,
        "wall_sec": round(elapsed, 2),
        "guard_hits": int(gh.value),
        "total_steps": int(nst.value),
    }


def run_tier(tier: str, cache_dir: Path, workers: int) -> None:
    compile_s12b()
    _, _, _, yp0 = load_shared_edges_and_history()
    jobs = build_jobs(tier, cache_dir, yp0)
    t0 = time.monotonic()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(_run_one_planet_job, jobs):
            tag = res["tag"]
            st = "CACHED" if res["cached"] else f"{res['wall_sec']:.1f}s"
            print(f"[{tier}] {tag}: {st}, steps={res['total_steps']}, guards={res['guard_hits']}", flush=True)
    print(f"[{tier}] Finished {len(jobs)} jobs in {time.monotonic() - t0:.1f}s")


def pair_metrics(
    tag1: str, d1: Dict[str, object], tag2: str, d2: Dict[str, object], label: str
) -> Dict[str, object]:
    pe1, pe2 = d1["planet_edges"], d2["planet_edges"]
    pf1, pf2 = d1["planet_fine0"], d2["planet_fine0"]
    dth1, dth2 = d1["sc"]["dth_post"], d2["sc"]["dth_post"]
    n_c = min(len(pe1), len(pe2))
    dx = np.hypot(pe1[:n_c, 0] - pe2[:n_c, 0], pe1[:n_c, 1] - pe2[:n_c, 1])
    dv = np.hypot(pe1[:n_c, 2] - pe2[:n_c, 2], pe1[:n_c, 3] - pe2[:n_c, 3])
    dxf = np.hypot(pf1[:, 0] - pf2[:, 0], pf1[:, 1] - pf2[:, 1])
    nz_f = np.flatnonzero(dxf > 0.0)
    dd = dth1[:n_c] - dth2[:n_c]
    add = np.abs(dd)

    def fover(thr: float) -> int:
        idx = np.flatnonzero(add > thr)
        return int(SEG_START + idx[0]) if len(idx) > 0 else -1

    return {
        "comparison_type": label,
        "tag1": tag1,
        "tag2": tag2,
        "common_cutoff_seg": int(SEG_START + n_c - 1),
        "T1": d1["sc"]["raw"],
        "dir1": d1["sc"]["direction"],
        "T2": d2["sc"]["raw"],
        "dir2": d2["sc"]["direction"],
        "same_crossing_decision": (d1["sc"]["raw"] == d2["sc"]["raw"] and d1["sc"]["direction"] == d2["sc"]["direction"]),
        "first_fine0_diff_idx": int(nz_f[0]) if len(nz_f) > 0 else -1,
        "first_fine0_diff_AU": float(dxf[nz_f[0]]) if len(nz_f) > 0 else 0.0,
        "dx_p_1301_AU": float(dx[1]),
        "dv_p_1301_AUyr": float(dv[1]),
        "dx_p_1303_AU": float(dx[3]),
        "dx_p_1350_AU": float(dx[50]),
        "dx_p_1400_AU": float(dx[100]),
        "dtheta_1301_deg": float(dd[1]),
        "dtheta_1303_deg": float(dd[3]),
        "dtheta_1350_deg": float(dd[50]),
        "dtheta_1400_deg": float(dd[100]),
        "first_over_1deg": fover(1.0),
        "first_over_10deg": fover(10.0),
        "first_over_90deg": fover(90.0),
        "max_abs_dtheta_diff_deg": float(np.max(add)),
        "max_dx_p_AU": float(np.max(dx)),
    }


def mode_analyze() -> None:
    compile_s12b()
    hist_s, hist_t, q64_edges, _ = load_shared_edges_and_history()

    # Load all completed runs from both common (ep_double) and segregated directories
    all_loaded: Dict[str, Dict[str, object]] = {}
    common_rows = []
    seg_ext_rows = []
    ftle_rows = []

    for dpath in sorted(list(B_STATES_DIR.glob("*.npz")) + list(B_SEG_STATES_DIR.glob("*.npz"))):
        z = np.load(dpath)
        tag = str(z["tag"])
        dw10 = float(z["dw10"])
        pe = z["planet_edges"].astype(np.float64)
        pf0 = z["planet_fine0"].astype(np.float64)
        sc = score_planet_on_edges(hist_s, hist_t, q64_edges, pe, dw10)
        all_loaded[tag] = {"planet_edges": pe, "planet_fine0": pf0, "sc": sc, "meta": z}

        row = {
            "tag": tag,
            "group": str(z["group"]),
            "arm": str(z["arm"]),
            "solver": str(z["solver"]),
            "n_steps_seg": int(z["n_steps_seg"]),
            "use_kahan": int(z["use_kahan"]),
            "bg_label": str(z["bg_label"]),
            "dx0_AU": float(z["dx0_AU"]),
            "total_steps": int(z["total_steps"]),
            "extra_iters": int(z["extra_iters"]),
            "guard_hits": int(z["guard_hits"]),
            "wall_sec": float(z["wall_sec"]),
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
            "theta_1301_deg": sc["theta_1301"],
            "theta_1303_deg": sc["theta_1303"],
            "theta_1476_deg": sc["theta_1476"],
            "theta_1477_deg": sc["theta_1477"],
            "theta_1478_deg": sc["theta_1478"],
            "theta_end_deg": sc["theta_end"],
            "peak_abs_deg": sc["peak_abs_deg"],
            "peak_edge": sc["peak_edge"],
            "e_peak": sc["e_peak"],
            "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
            "escaped": sc["escaped"],
            "escape_edge": sc["escape_edge"],
        }
        grp = row["group"]
        if grp == "tier4a_ep_extended":
            seg_ext_rows.append(row)
        elif grp == "tier4b_ftle_pert":
            ftle_rows.append(row)
        else:
            common_rows.append(row)

    df_common = pd.DataFrame(common_rows).sort_values(["arm", "group", "solver", "n_steps_seg", "use_kahan"])
    df_common.to_csv(DATA_DIR / "b_common_ep_double_events.csv", index=False)

    # Build matched-input pairwise table on ep_double
    pairs = []
    def add_pair(t1: str, t2: str, lbl: str) -> None:
        if t1 in all_loaded and t2 in all_loaded:
            pairs.append(pair_metrics(t1, all_loaded[t1], t2, all_loaded[t2], lbl))

    # 1. Ordinary vs Kahan paired tests on ep_double
    for n_st in (96000, 128000):
        add_pair(f"b_base_rk8_d_ord_epdbl_{n_st}", f"b_base_rk8_d_kahan_epdbl_{n_st}", "ord_vs_kahan_base_rk8")
    for n_st in (96000, 128000, 160000, 192000):
        add_pair(f"b_w10_rk8_d_ord_epdbl_{n_st}", f"b_w10_rk8_d_kahan_epdbl_{n_st}", "ord_vs_kahan_w10_rk8")
    add_pair("b_base_gl6_d_ord_epdbl_128000", "b_base_gl6_d_kahan_epdbl_128000", "ord_vs_kahan_base_gl6")
    for n_st in (96000, 128000):
        add_pair(f"b_w10_gl6_d_ord_epdbl_{n_st}", f"b_w10_gl6_d_kahan_epdbl_{n_st}", "ord_vs_kahan_w10_gl6")

    # 2. Cross-solver comparisons (rk8_d vs gl6_d on identical ep_double)
    add_pair("b_base_rk8_d_ord_epdbl_128000", "b_base_gl6_d_ord_epdbl_128000", "cross_solver_base_128k")
    for n_st in (96000, 128000):
        add_pair(f"b_w10_rk8_d_ord_epdbl_{n_st}", f"b_w10_gl6_d_ord_epdbl_{n_st}", "cross_solver_w10_ord")
        add_pair(f"b_w10_rk8_d_kahan_epdbl_{n_st}", f"b_w10_gl6_d_kahan_epdbl_{n_st}", "cross_solver_w10_kahan")

    # 3. High-precision self-convergence & double vs q128 reference on identical ep_double
    add_pair("b_w10_rk8_ld_ld_epdbl_96000", "b_w10_rk8_ld_ld_epdbl_128000", "highprec_step_conv_ld")
    add_pair("b_w10_rk8_ld_ld_epdbl_128000", "b_w10_rk8_ld_ld_epdbl_160000", "highprec_step_conv_ld")
    add_pair("b_w10_rk8_q128_q128_epdbl_96000", "b_w10_rk8_q128_q128_epdbl_128000", "highprec_step_conv_q128")
    add_pair("b_w10_rk8_ld_ld_epdbl_96000", "b_w10_rk8_q128_q128_epdbl_96000", "ld_vs_q128_same_N")
    add_pair("b_w10_rk8_ld_ld_epdbl_128000", "b_w10_rk8_q128_q128_epdbl_128000", "ld_vs_q128_same_N")

    ref_w10 = "b_w10_rk8_q128_q128_epdbl_128000"
    if ref_w10 in all_loaded:
        for t in sorted(all_loaded.keys()):
            if t.startswith("b_w10_") and "_epdbl_" in t and t != ref_w10:
                add_pair(t, ref_w10, "vs_q128_128k_epdbl_ref")
    ref_base = "b_base_rk8_ld_ld_epdbl_128000"
    if ref_base in all_loaded:
        for t in sorted(all_loaded.keys()):
            if t.startswith("b_base_") and "_epdbl_" in t and t != ref_base:
                add_pair(t, ref_base, "vs_ld_128k_base_ref")

    # 4. Segregated ep_double vs ep_extended comparisons
    add_pair("b_base_rk8_ld_ld_epdbl_128000", "b_base_rk8_ld_ld_epext_128000", "segregated_epdbl_vs_epext_base")
    for n_st in (96000, 128000, 160000):
        add_pair(f"b_w10_rk8_ld_ld_epdbl_{n_st}", f"b_w10_rk8_ld_ld_epext_{n_st}", "segregated_epdbl_vs_epext_w10")
    add_pair("b_w10_rk8_ld_ld_epext_96000", "b_w10_rk8_ld_ld_epext_128000", "segregated_epext_step_conv")
    add_pair("b_w10_rk8_ld_ld_epext_128000", "b_w10_rk8_ld_ld_epext_160000", "segregated_epext_step_conv")

    df_pairs = pd.DataFrame(pairs)
    df_pairs.to_csv(DATA_DIR / "b_pairwise_comparisons.csv", index=False)

    if seg_ext_rows:
        pd.DataFrame(seg_ext_rows).sort_values(["arm", "n_steps_seg"]).to_csv(
            DATA_DIR / "b_segregated_ep_extended.csv", index=False
        )

    # FTLE / ULP perturbation analysis relative to unperturbed b_w10_rk8_ld_ld_epext_128000
    ref_ftle = "b_w10_rk8_ld_ld_epext_128000"
    if ftle_rows and ref_ftle in all_loaded:
        pe0 = all_loaded[ref_ftle]["planet_edges"]
        dth0 = all_loaded[ref_ftle]["sc"]["dth_post"]
        ftle_out = []
        for r in ftle_rows:
            t = r["tag"]
            pe = all_loaded[t]["planet_edges"]
            dth = all_loaded[t]["sc"]["dth_post"]
            dr = np.hypot(pe[:, 0] - pe0[:, 0], pe[:, 1] - pe0[:, 1])
            dd = np.abs(dth - dth0)
            # Estimate effective e-folding Lyapunov timescale over edges 1301..1400 (100 segments = 1549.7 yr)
            dr_start = max(float(dr[1]), 1e-30)
            # Find first edge where dr > 1e-4 AU or edge 1400
            hi_idx = np.flatnonzero(dr[1:] > 1e-3)
            k_fit = int(hi_idx[0] + 1) if len(hi_idx) > 0 else 100
            k_fit = max(k_fit, 10)
            dt_yr = (k_fit - 1) * H_SEG
            ftle_yr = dt_yr / math.log(max(float(dr[k_fit]) / dr_start, 1.0001))
            r_out = dict(r)
            r_out["dx_p_1301_AU"] = float(dr[1])
            r_out["dx_p_1350_AU"] = float(dr[50])
            r_out["dx_p_1400_AU"] = float(dr[100])
            r_out["first_over_1deg"] = int(SEG_START + np.flatnonzero(dd > 1.0)[0]) if np.any(dd > 1.0) else -1
            r_out["first_over_10deg"] = int(SEG_START + np.flatnonzero(dd > 10.0)[0]) if np.any(dd > 10.0) else -1
            r_out["first_over_90deg"] = int(SEG_START + np.flatnonzero(dd > 90.0)[0]) if np.any(dd > 90.0) else -1
            r_out["max_abs_dtheta_diff_deg"] = float(np.max(dd))
            r_out["ftle_fit_end_edge"] = int(SEG_START + k_fit)
            r_out["eff_lyapunov_time_yr"] = round(ftle_yr, 2)
            ftle_out.append(r_out)
        pd.DataFrame(ftle_out).sort_values("dx0_AU").to_csv(DATA_DIR / "b_perturbation_ftle.csv", index=False)

    print("=== Part B Common ep_double Events ===")
    print(df_common[["arm", "solver", "n_steps_seg", "use_kahan", "raw", "direction", "med3", "persist3", "phys_raw", "n_return_entries", "theta_1477_deg", "theta_end_deg", "peak_abs_deg"]].to_string(index=False))
    if seg_ext_rows:
        print("\n=== Part B Segregated ep_extended Controls ===")
        print(pd.DataFrame(seg_ext_rows)[["arm", "solver", "n_steps_seg", "raw", "direction", "theta_1477_deg", "theta_end_deg", "peak_abs_deg"]].to_string(index=False))
    if ftle_rows and ref_ftle in all_loaded:
        print("\n=== Part B Perturbation / FTLE Probe (ep_extended 128k) ===")
        print(pd.read_csv(DATA_DIR / "b_perturbation_ftle.csv")[["dx0_AU", "raw", "direction", "first_over_1deg", "first_over_10deg", "first_over_90deg", "eff_lyapunov_time_yr", "theta_end_deg"]].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 12 Part B (Neon Independent) Driver")
    parser.add_argument("--mode", choices=["check", "tier1", "tier2", "tier3", "tier4", "analyze", "all"], required=True)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    if args.mode in ("check", "all"):
        mode_check(args.cache)
    if args.mode in ("tier1", "all"):
        run_tier("tier1", args.cache, args.workers)
    if args.mode in ("tier2", "all"):
        run_tier("tier2", args.cache, args.workers)
    if args.mode in ("tier3", "all"):
        run_tier("tier3", args.cache, args.workers)
    if args.mode in ("tier4", "all"):
        run_tier("tier4", args.cache, args.workers)
    if args.mode in ("analyze", "all"):
        mode_analyze()


if __name__ == "__main__":
    main()
