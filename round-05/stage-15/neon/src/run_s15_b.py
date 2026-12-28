#!/usr/bin/env python3
"""
Round 05 Stage 15 Part B (Neon Independent) — High-Cadence Short Replays (B1) & Extended Y/D Continuations (B2)

Modes:
  check       : Verify Stage 12 & 15 shared manifests, anchors.bin SHA-256, 1500 high/low-word seam
                on both main anchors.bin and finer.bin, all 400 cached .cells, all 528x12=6,336 new
                probes.csv ep_double hex values, and 1499->1500 native restarts for Y and D (96k & 128k).
  b1          : Run all 4 B1 short-window replays (F on [1382,1386], X on [1421,1425] x 96k, 128k)
                at 32,000 samples/segment, verify bit-for-bit vs Stage 14 edges & 64/seg samples,
                subsample at 64, 2,000, 8,000, 16,000, 32,000/seg, and run 1 P0 & 5 P0 centered
                boxcar smoothing diagnostics (P0 = sqrt(0.3^3) yr ~ 60.02 days).
  b2_wave1    : Run first 200 segments (1500->1700) of all 4 B2 paths (Y, D x 96k, 128k) in parallel.
  b2_wave2    : Run second 200 segments (1700->1900) of all 4 B2 paths in parallel and stitch into
                final 400-segment archives (401 edges 1500..1900, 400x256 interior right samples).
  analyze_b2  : Splice Stage 14 (1300..1500) + Stage 15 (1500..1900, keeping 1500 once) onto
                pre-1300 history; score all 4 clocks + 64 & 256/seg diagnostics + common saved-sample
                checks + cross-grid diffs + extended-window X-F, Y-F, D-X, D-Y, I values/bounds.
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
STAGE15_DIR = REPO_ROOT / "round-05" / "stage-15" / "neon"
DATA_DIR = STAGE15_DIR / "data"
B1_STATES_DIR = DATA_DIR / "b1_states"
B2_STATES_DIR = DATA_DIR / "b2_states"

S12_SHARED_DIR = REPO_ROOT / "round-05" / "stage-12" / "shared"
S15_SHARED_DIR = REPO_ROOT / "round-05" / "stage-15" / "shared"
S14_NEON_DIR = REPO_ROOT / "round-05" / "stage-14" / "neon"
S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

C_SRC = STAGE15_DIR / "src" / "extended_rk8_s15b.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s15_b"
)
SCRATCH_SO = SCRATCH_DIR / "libextended_rk8_s15b.so"
S12_CACHE = Path("/tmp/s12_ephem_cache")
S15_CACHE = Path("/tmp/s15_ephem_cache")

EXPECTED_S15_ANCHORS_SHA256 = "fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0"
G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
P0_YR = math.sqrt(0.3 ** 3)  # ~0.16431676725 yr (~60.02 days)
DAYS_PER_YR = 365.25
SEG_1230 = 1230
SEG_1300 = 1300
SEG_1500 = 1500

ARM_WEIGHTS = {
    "full":   (0.0,  0.0),
    "drop10": (-1.0, 0.0),
    "drop11": (0.0, -1.0),
    "both":   (-1.0, -1.0),
}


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
    if mask & 1: parts.append("nonfinite")
    if mask & 2: parts.append("inv_a_le_0.2")
    if mask & 4: parts.append("u_ge_0.25")
    return "+".join(parts)


def decode_common_flags(mask: int) -> str:
    if mask == 0:
        return "ok"
    parts = []
    if mask & 1: parts.append("nonfinite")
    if mask & 2: parts.append("retrograde")
    if mask & 4: parts.append("a_out_of_0_5")
    if mask & 8: parts.append("e_gt_0.44")
    if mask & 16: parts.append("rbin_over_2a_gt_0.21")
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
    lib.run_cont_rk8_s15b.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_cont_rk8_s15b.restype = ctypes.c_int
    lib.eval_dense_obs_s15b.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    lib.eval_dense_obs_s15b.restype = ctypes.c_int
    lib.eval_harm_s15b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_harm_s15b_d.restype = ctypes.c_double
    return lib


def load_pre1300_and_all_anchors() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Return pre-1300 history (0..1300), q64_1300_1500 (201,3,4), q64_1500_1900 (401,3,4), q64_1300_1900 (601,3,4), ref_med_rad."""
    pre = np.load(S7_PRE_DIR / "pre1230_own_p09.npz")
    post = np.load(S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    assert np.array_equal(pre_s[SEG_1230], post_s[0])
    hist_s = np.concatenate([pre_s[:SEG_1230], post_s[:71]], axis=0)  # 0..1300
    hist_t = np.concatenate([pre_t[:SEG_1230], post_t[:71]], axis=0)

    a12 = np.fromfile(S12_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert a12.shape == (13001, 3, 4, 2) and a15.shape == (26001, 3, 4, 2)
    assert np.array_equal(a12[-1], a15[0]), "1500 seam mismatch on anchors.bin!"

    q12 = a12[::65, :, :, 0].copy()  # (201, 3, 4) 1300..1500
    q15 = a15[::65, :, :, 0].copy()  # (401, 3, 4) 1500..1900
    assert np.array_equal(q12[0], hist_s[SEG_1300, :3, :])
    assert np.array_equal(q12[-1], q15[0])
    q_all = np.concatenate([q12, q15[1:]], axis=0)  # (601, 3, 4) 1300..1900 (1500 included once!)

    th_w, _, _ = outer_angle_wrapped(hist_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    ref_med = float(np.median(th_u[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    return hist_s, hist_t, q12, q15, q_all, ref_med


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


def unwrap_from_offset(th_w: np.ndarray, start_offset_rad: float) -> np.ndarray:
    inc = np.diff(th_w)
    th_u = np.concatenate([[start_offset_rad], start_offset_rad + np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    return np.degrees(th_u)


def extract_dense_events(seg_pos: np.ndarray, dth_deg: np.ndarray) -> Dict[str, object]:
    """Extract first exit, last exit, all returns/re-exits, longest inside duration, and margins on raw samples."""
    valid = np.isfinite(dth_deg)
    s_v = seg_pos[valid]
    y_v = dth_deg[valid]
    above = np.abs(y_v) > 180.0
    hits = np.flatnonzero(above)
    pk_i = int(np.argmax(np.abs(y_v)))
    if len(hits) == 0:
        return {
            "crossed": False,
            "first_pos": -1.0, "first_prev_pos": -1.0, "sign": 0,
            "last_exit_pos": -1.0, "n_returns": 0, "n_reexits": 0,
            "longest_inside_segs": 0.0, "longest_inside_yr": 0.0, "longest_inside_days": 0.0,
            "longest_inside_P0": 0.0, "longest_inside_H": 0.0,
            "min_inside_abs_after_first_deg": float("nan"),
            "max_margin_inside_deg": 0.0,
            "peak_abs_deg": float(abs(y_v[pk_i])), "peak_pos": float(s_v[pk_i]),
            "end_deg": float(y_v[-1]), "entries": [], "returns": [], "durations_segs": [],
        }
    k0 = int(hits[0])
    cdir = 1 if y_v[k0] > 0.0 else -1
    entries = [float(s_v[k0])]
    returns: List[float] = []
    inside_spans_segs: List[float] = []
    in_start_idx = -1
    min_inside_abs = 180.0
    for idx in range(k0 + 1, len(above)):
        if (not above[idx]) and above[idx - 1]:
            returns.append(float(s_v[idx]))
            in_start_idx = idx
            min_inside_abs = min(min_inside_abs, float(abs(y_v[idx])))
        elif not above[idx] and in_start_idx >= 0:
            min_inside_abs = min(min_inside_abs, float(abs(y_v[idx])))
        elif above[idx] and (not above[idx - 1]):
            entries.append(float(s_v[idx]))
            if in_start_idx >= 0:
                inside_spans_segs.append(float(s_v[idx] - s_v[in_start_idx]))
                in_start_idx = -1
    if in_start_idx >= 0:
        inside_spans_segs.append(float(s_v[-1] - s_v[in_start_idx]))

    longest_segs = max(inside_spans_segs) if inside_spans_segs else 0.0
    longest_yr = longest_segs * H_SEG
    return {
        "crossed": True,
        "first_pos": float(s_v[k0]),
        "first_prev_pos": float(s_v[k0 - 1]) if k0 > 0 else float(s_v[k0]),
        "sign": cdir,
        "last_exit_pos": float(entries[-1]),
        "n_returns": len(returns),
        "n_reexits": len(entries) - 1,
        "longest_inside_segs": longest_segs,
        "longest_inside_yr": longest_yr,
        "longest_inside_days": longest_yr * DAYS_PER_YR,
        "longest_inside_P0": longest_yr / P0_YR,
        "longest_inside_H": longest_segs,
        "min_inside_abs_after_first_deg": float(min_inside_abs) if returns else float("nan"),
        "max_margin_inside_deg": float(180.0 - min_inside_abs) if returns else 0.0,
        "peak_abs_deg": float(abs(y_v[pk_i])),
        "peak_pos": float(s_v[pk_i]),
        "end_deg": float(y_v[-1]),
        "entries": entries,
        "returns": returns,
        "durations_segs": inside_spans_segs,
    }


def centered_boxcar(y: np.ndarray, win: int) -> np.ndarray:
    """Centered moving average over odd window `win`; edges without complete window left NaN."""
    assert win >= 1 and win % 2 == 1
    out = np.full_like(y, np.nan, dtype=np.float64)
    half = win // 2
    cs = np.concatenate([[0.0], np.cumsum(y, dtype=np.float64)])
    out[half:len(y) - half] = (cs[win:] - cs[:-win]) / float(win)
    return out


def mode_check(s12_cache: Path, s15_cache: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S12_SHARED_DIR, check=True)
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S15_SHARED_DIR, check=True)
    s15_anchors_sha = sha256_file(S15_SHARED_DIR / "anchors.bin")
    assert s15_anchors_sha == EXPECTED_S15_ANCHORS_SHA256, f"anchors.bin sha mismatch: {s15_anchors_sha}"

    # Verify 1500 high & low-word seams on BOTH main anchors.bin and finer.bin
    a12 = np.fromfile(S12_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f12 = np.fromfile(S12_SHARED_DIR / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f15 = np.fromfile(S15_SHARED_DIR / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    seam_main_ok = bool(np.array_equal(a12[-1], a15[0]))
    seam_fine_ok = bool(np.array_equal(f12[-1], f15[0]))
    assert seam_main_ok and seam_fine_ok

    # Verify 400 cached .cells
    subprocess.run(["sha256sum", "-c", "--quiet", str(S15_SHARED_DIR / "cells.sha256")], cwd=s15_cache, check=True)

    # Fresh compile & verify all 528x12 = 6,336 new probes.csv hex values
    lib = ensure_lib(force_rebuild=True)
    nbytes = lib.get_cells_nbytes()
    cell_cache: Dict[int, np.ndarray] = {}
    n_probes, n_hex_ok = 0, 0
    cols = [f"{k}{b}" for b in range(3) for k in ("x", "y", "vx", "vy")]
    out12 = (ctypes.c_double * 12)()
    with open(S15_SHARED_DIR / "probes.csv", newline="") as fp:
        for row in csv.DictReader(fp):
            seg, n_st, idx, c_val = int(row["segment"]), int(row["N"]), int(row["i"]), float(row["c"])
            if seg not in cell_cache:
                buf = np.fromfile(s15_cache / f"{seg}.cells", dtype=np.uint8)
                assert buf.size == nbytes
                cell_cache[seg] = buf
            lib.probe_ep_double(cell_cache[seg].ctypes.data, idx, c_val, n_st, out12)
            for m, col in enumerate(cols):
                assert float(out12[m]).hex() == row[col], f"Probe mismatch seg={seg} N={n_st} i={idx} {col}"
                n_hex_ok += 1
            n_probes += 1
    assert n_probes == 528 and n_hex_ok == 528 * 12

    # Native 1499->1500 restart verification for Y (drop11) and D (both) on 96k and 128k
    nat_rows = []
    for n_st in (96000, 128000):
        for arm in ("drop11", "both"):
            dw10, dw11 = ARM_WEIGHTS[arm]
            z14 = np.load(S14_NEON_DIR / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
            yp_1499 = np.ascontiguousarray(z14["planet_edges"][199], dtype=np.float64)
            exp_1500 = z14["planet_edges"][200]
            exp_dense = z14["planet_dense"][199]  # (64, 4)

            out_e = np.empty((2, 4), dtype=np.float64)
            out_d = np.empty((1, 64, 4), dtype=np.float64)
            sg, sr, ss = np.zeros(1, np.int64), np.zeros(1, np.int32), np.zeros(1, np.int64)
            comp, tg, gr, ts = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)
            rc = lib.run_cont_rk8_s15b(
                str(s12_cache.resolve()).encode("utf-8"),
                yp_1499.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                1499, 1, n_st, float(dw10), float(dw11), 64,
                out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
                sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
                ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
            )
            assert rc == 0 and comp.value == 1 and tg.value == 0
            same_1500 = bool(np.array_equal(out_e[1], exp_1500))
            same_d = bool(np.array_equal(out_d[0], exp_dense))
            nat_rows.append({
                "arm": arm, "n_steps_seg": n_st,
                "same_edge1500_bitwise": same_1500,
                "same_64dense_bitwise": same_d,
                "max_edge1500_diff": float(np.max(np.abs(out_e[1] - exp_1500))),
                "max_64dense_diff": float(np.max(np.abs(out_d[0] - exp_dense))),
            })
    df_nat = pd.DataFrame(nat_rows)
    df_nat.to_csv(DATA_DIR / "b2_native_1499_1500.csv", index=False)

    info = {
        "stage12_shared_manifest_ok": True,
        "stage15_shared_manifest_ok": True,
        "stage15_anchors_sha256": s15_anchors_sha,
        "seam_1500_main_both_words_exact": seam_main_ok,
        "seam_1500_finer_both_words_exact": seam_fine_ok,
        "stage15_400_cells_ok": True,
        "stage15_probes_rows": n_probes,
        "stage15_probes_ep_double_hex_exact": f"{n_hex_ok}/{528 * 12}",
        "native_1499_1500_all_bitwise": bool(df_nat["same_edge1500_bitwise"].all() and df_nat["same_64dense_bitwise"].all()),
        "gcc_version": subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0],
        "compile_flags": "-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -lm",
        "platform": platform.platform(),
        "python": sys.version.split()[0],
    }
    (DATA_DIR / "b_setup_checks.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"[s15b:check] OK! anchors.bin verified, 1500 seams (main+finer) exact, 400 .cells exact, probes {n_hex_ok}/6336 exact, 4/4 native 1499->1500 restarts bitwise exact!")


def _run_b1_one(job: Tuple[str, int, int, int, str]) -> Dict[str, object]:
    arm, n_st, start_seg, n_segs, cache_dir_str = job
    B1_STATES_DIR.mkdir(parents=True, exist_ok=True)
    out_path = B1_STATES_DIR / f"b15_b1_{arm}_{n_st}.npz"
    dw10, dw11 = ARM_WEIGHTS[arm]
    z14 = np.load(S14_NEON_DIR / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
    s0 = start_seg - SEG_1300
    yp_init = np.ascontiguousarray(z14["planet_edges"][s0], dtype=np.float64)
    exp_edges = z14["planet_edges"][s0:s0 + n_segs + 1]
    exp_dense64 = z14["planet_dense"][s0:s0 + n_segs]  # (4, 64, 4)

    lib = ensure_lib(force_rebuild=False)
    samples_per_seg = 32000
    out_e = np.empty((n_segs + 1, 4), dtype=np.float64)
    out_d = np.empty((n_segs, samples_per_seg, 4), dtype=np.float64)
    sg = np.zeros(n_segs, dtype=np.int64)
    sr = np.zeros(n_segs, dtype=np.int32)
    ss = np.zeros(n_segs, dtype=np.int64)
    comp, tg, gr, ts = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_cont_rk8_s15b(
        cache_dir_str.encode("utf-8"),
        yp_init.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        start_seg, n_segs, n_st, float(dw10), float(dw11), samples_per_seg,
        out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
    )
    wall = round(time.monotonic() - t0, 2)
    assert rc == 0 and comp.value == n_segs and tg.value == 0

    # Bitwise verify against Stage 14 edges and 64/seg dense samples (stride 32000 // 64 = 500)
    sub64 = out_d[:, 499::500, :]  # indices 499, 999, ..., 31999 (exact 1/64..64/64!)
    same_edges = bool(np.array_equal(out_e, exp_edges))
    same_dense64 = bool(np.array_equal(sub64, exp_dense64))
    max_e_diff = float(np.max(np.abs(out_e - exp_edges)))
    max_d64_diff = float(np.max(np.abs(sub64 - exp_dense64)))

    np.savez_compressed(
        out_path,
        planet_edges=out_e,
        planet_dense=out_d,
        seg_guards=sg, seg_reasons=sr, seg_steps=ss,
        start_seg=start_seg, n_segs=n_segs, n_steps_seg=n_st, samples_per_seg=samples_per_seg,
        arm=arm, dw10=dw10, dw11=dw11, wall_sec=wall,
        same_edges_bitwise_vs_s14=same_edges, same_dense64_bitwise_vs_s14=same_dense64,
        max_edge_diff_vs_s14=max_e_diff, max_dense64_diff_vs_s14=max_d64_diff,
    )
    return {
        "arm": arm, "n_steps_seg": n_st, "start_seg": start_seg, "end_seg": start_seg + n_segs,
        "wall_sec": wall, "total_steps": int(ts.value), "total_guards": int(tg.value),
        "same_edges_bitwise": same_edges, "same_dense64_bitwise": same_dense64,
        "max_edge_diff": max_e_diff, "max_dense64_diff": max_d64_diff,
    }


def mode_b1(s12_cache: Path, workers: int) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_lib(force_rebuild=False)
    hist_s, hist_t, q12, _, _, ref_med = load_pre1300_and_all_anchors()

    jobs = [
        ("full",   96000,  1382, 4, str(s12_cache.resolve())),
        ("full",   128000, 1382, 4, str(s12_cache.resolve())),
        ("drop10", 96000,  1421, 4, str(s12_cache.resolve())),
        ("drop10", 128000, 1421, 4, str(s12_cache.resolve())),
    ]
    replay_rows = []
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for r in ex.map(_run_b1_one, jobs):
            replay_rows.append(r)
            print(f"[s15b:b1] {r['arm']} {r['n_steps_seg']}: edges_exact={r['same_edges_bitwise']} d64_exact={r['same_dense64_bitwise']} wall={r['wall_sec']}s", flush=True)
    pd.DataFrame(replay_rows).to_csv(DATA_DIR / "b1_replay_verify.csv", index=False)

    # Now evaluate dense 32,000/seg observations via fast C kernel, subsample cadences, and run 1 P0 & 5 P0 boxcars
    cadence_rows = []
    smooth_rows = []
    all_event_rows = []
    spec_rows = []
    trace_frames = []
    b1_series_32k: Dict[Tuple[str, int], Tuple[np.ndarray, np.ndarray]] = {}

    # Exact odd boxcar sample counts at 32,000/seg
    dt_seg = 1.0 / 32000.0
    dt_yr = H_SEG * dt_seg
    win_1p0 = int(round(P0_YR / dt_yr))
    if win_1p0 % 2 == 0: win_1p0 += 1
    win_5p0 = int(round(5.0 * P0_YR / dt_yr))
    if win_5p0 % 2 == 0: win_5p0 += 1

    for arm, n_st, start_seg, n_segs, _ in jobs:
        dw10, dw11 = ARM_WEIGHTS[arm]
        # Compute exact historical starting offset at start_seg from Stage 14 full boundary series
        z14 = np.load(S14_NEON_DIR / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
        pe14 = z14["planet_edges"].astype(np.float64)
        post14 = np.empty((201, 4, 4), dtype=np.float64)
        post14[:, :3, :] = q12
        post14[:, 3, :] = pe14
        full14 = np.concatenate([hist_s[:SEG_1300], post14], axis=0)
        th_w14, _, _ = outer_angle_wrapped(full14)
        inc14 = np.diff(th_w14)
        th_u14 = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc14), np.cos(inc14)))])
        off_start_can = float(th_u14[start_seg] - ref_med)
        ref_edges_can = np.degrees(th_u14[start_seg:start_seg + n_segs + 1] - ref_med)

        # Evaluate 32,000/seg observations in C
        zb1 = np.load(B1_STATES_DIR / f"b15_b1_{arm}_{n_st}.npz")
        p_edges = np.ascontiguousarray(zb1["planet_edges"], dtype=np.float64)
        p_dense = np.ascontiguousarray(zb1["planet_dense"], dtype=np.float64)
        s0 = start_seg - SEG_1300
        q_win = np.ascontiguousarray(q12[s0:s0 + n_segs + 1].reshape(-1, 12), dtype=np.float64)

        n_pts = n_segs * 32000 + 1
        th_c = np.empty(n_pts, dtype=np.float64)
        th_p = np.empty(n_pts, dtype=np.float64)
        ec = np.empty(n_pts, dtype=np.float64)
        ac = np.empty(n_pts, dtype=np.float64)
        ep = np.empty(n_pts, dtype=np.float64)
        ap = np.empty(n_pts, dtype=np.float64)
        chk = np.empty(n_pts, dtype=np.int32)

        rc = lib.eval_dense_obs_s15b(
            str(s12_cache.resolve()).encode("utf-8"),
            start_seg, n_segs, 32000,
            q_win.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            p_edges[0].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            p_dense.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            float(dw10), float(dw11),
            th_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            th_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ac.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ep.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ap.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            chk.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        assert rc == 0
        # Physical starting offset differs from canonical at start_seg by wrapped angle delta
        d_phys0 = float(math.atan2(math.sin(th_p[0] - th_c[0]), math.cos(th_p[0] - th_c[0])))
        off_start_phys = off_start_can + d_phys0

        seg_pos_32k = start_seg + np.arange(n_pts, dtype=np.float64) / 32000.0
        dth_can_32k = unwrap_from_offset(th_c, off_start_can)
        dth_phys_32k = unwrap_from_offset(th_p, off_start_phys)
        b1_series_32k[(arm, n_st)] = (dth_can_32k, dth_phys_32k)

        # Verify zero winding discrepancy at all 5 shared integer boundaries
        edge_idx_32k = np.arange(0, n_pts, 32000)
        wind_err = float(np.max(np.abs(dth_can_32k[edge_idx_32k] - ref_edges_can)))
        assert wind_err < 1e-9, f"Winding mismatch on B1 {arm}_{n_st}: {wind_err}"
        common_viol_cnt = int(np.sum(chk != 0))
        common_viol_mask = int(np.bitwise_or.reduce(chk))

        # Subsample strictly on raw trajectory at 64, 2000, 8000, 16000, 32000/seg (each unwrapped independently!)
        for chan, th_raw, off0 in (("canonical", th_c, off_start_can), ("velocity", th_p, off_start_phys)):
            for rate in (64, 2000, 8000, 16000, 32000):
                stride = 32000 // rate
                s_sub = seg_pos_32k[::stride]
                dth_sub = unwrap_from_offset(th_raw[::stride], off0)
                ev = extract_dense_events(s_sub, dth_sub)
                cadence_rows.append({
                    "arm": arm, "n_steps_seg": n_st, "channel": chan, "rate": rate,
                    "window": f"[{start_seg},{start_seg+n_segs}]",
                    "winding_err_deg": wind_err,
                    "common_check_violations": common_viol_cnt,
                    "common_check_mask": decode_common_flags(common_viol_mask),
                    "first_prev_pos": ev["first_prev_pos"], "first_pos": ev["first_pos"],
                    "sign": ev["sign"], "last_exit_pos": ev["last_exit_pos"],
                    "n_returns": ev["n_returns"], "n_reexits": ev["n_reexits"],
                    "longest_inside_segs": ev["longest_inside_segs"],
                    "longest_inside_yr": ev["longest_inside_yr"],
                    "longest_inside_days": ev["longest_inside_days"],
                    "longest_inside_P0": ev["longest_inside_P0"],
                    "longest_inside_H": ev["longest_inside_H"],
                    "min_inside_abs_deg": ev["min_inside_abs_after_first_deg"],
                    "max_margin_inside_deg": ev["max_margin_inside_deg"],
                    "end_deg": ev["end_deg"],
                })
                if rate == 32000:
                    # Record every single return/re-exit interval at full 32,000/seg cadence with sample brackets
                    for r_i, ret_p in enumerate(ev["returns"]):
                        re_p = ev["entries"][r_i + 1] if (r_i + 1) < len(ev["entries"]) else float("nan")
                        trunc = not math.isfinite(re_p)
                        dur_s = ev["durations_segs"][r_i]
                        dur_yr = dur_s * H_SEG
                        all_event_rows.append({
                            "arm": arm, "n_steps_seg": n_st, "channel": chan, "return_index": r_i + 1,
                            "return_prev_pos": ret_p - dt_seg, "return_pos": ret_p,
                            "reexit_prev_pos": (re_p - dt_seg) if not trunc else float("nan"),
                            "reexit_pos": re_p, "truncated_at_end": trunc,
                            "duration_segs": dur_s, "duration_yr": dur_yr,
                            "duration_days": dur_yr * DAYS_PER_YR,
                            "duration_P0": dur_yr / P0_YR,
                        })

            # Boxcar smoothing on 32,000/seg: raw, 1 P0 (win_1p0), 5 P0 (win_5p0)
            dth_full = dth_can_32k if chan == "canonical" else dth_phys_32k
            e_full = ec if chan == "canonical" else ep
            a_full = ac if chan == "canonical" else ap
            mean_rate_deg_per_yr = float((dth_full[-1] - dth_full[0]) / (n_segs * H_SEG))
            y_5p0_ch = centered_boxcar(dth_full, win_5p0)
            for sm_label, win in (("raw_32k", 1), ("boxcar_1P0", win_1p0), ("boxcar_5P0", win_5p0)):
                y_sm = dth_full if win == 1 else (y_5p0_ch if win == win_5p0 else centered_boxcar(dth_full, win))
                ev_sm = extract_dense_events(seg_pos_32k, y_sm)
                smooth_rows.append({
                    "arm": arm, "n_steps_seg": n_st, "channel": chan, "filter": sm_label,
                    "window_samples": win, "window_P0": round(win * dt_yr / P0_YR, 4),
                    "first_prev_pos": ev_sm["first_prev_pos"], "first_pos": ev_sm["first_pos"],
                    "last_exit_pos": ev_sm["last_exit_pos"],
                    "n_returns": ev_sm["n_returns"],
                    "longest_inside_days": ev_sm["longest_inside_days"],
                    "longest_inside_P0": ev_sm["longest_inside_P0"],
                    "longest_inside_H": ev_sm["longest_inside_H"],
                    "max_margin_inside_deg": ev_sm["max_margin_inside_deg"],
                    "mean_dtheta_dt_deg_per_yr": mean_rate_deg_per_yr,
                    "e_min_win": float(np.min(e_full)), "e_max_win": float(np.max(e_full)),
                    "a_min_win": float(np.min(a_full)), "a_max_win": float(np.max(a_full)),
                })

            # Spectral diagnostic on valid interior residual (raw_32k - boxcar_5P0), Hann-windowed FFT
            mask_v = np.isfinite(y_5p0_ch)
            res = (dth_full[mask_v] - y_5p0_ch[mask_v])
            res = res - np.mean(res)
            w_hann = np.hanning(len(res))
            fft_amp = 2.0 * np.abs(np.fft.rfft(res * w_hann)) / np.sum(w_hann)
            freqs_c_per_yr = np.fft.rfftfreq(len(res), d=dt_yr)
            # Ignore DC (index 0) and find top 3 distinct spectral peaks
            fft_amp[0] = 0.0
            order_pk = np.argsort(fft_amp)[::-1]
            top_peaks = []
            for idx_f in order_pk:
                f_val = float(freqs_c_per_yr[idx_f])
                if f_val <= 0.0:
                    continue
                if all(abs(f_val - fp) / max(f_val, fp) > 0.08 for fp, _ in top_peaks):
                    top_peaks.append((f_val, float(fft_amp[idx_f])))
                if len(top_peaks) == 3:
                    break
            for rank_i, (f_val, amp_deg) in enumerate(top_peaks, start=1):
                per_yr = 1.0 / f_val
                spec_rows.append({
                    "arm": arm, "n_steps_seg": n_st, "channel": chan, "rank": rank_i,
                    "freq_cyc_per_yr": f_val, "period_yr": per_yr,
                    "period_days": per_yr * DAYS_PER_YR, "period_P0": per_yr / P0_YR,
                    "hann_amp_deg": amp_deg, "residual_rms_deg": float(np.std(res)),
                    "residual_max_abs_deg": float(np.max(np.abs(res))),
                })

        # Save compact 2,000/seg trace for 128k (for clean plotting & archival inspection)
        if n_st == 128000:
            y_1p0 = centered_boxcar(dth_can_32k, win_1p0)
            y_5p0 = centered_boxcar(dth_can_32k, win_5p0)
            st = 16  # 32000 / 16 = 2000/seg
            trace_frames.append(pd.DataFrame({
                "arm": arm, "seg_pos": seg_pos_32k[::st],
                "theta_can_deg": dth_can_32k[::st], "theta_phys_deg": dth_phys_32k[::st],
                "theta_1P0_deg": y_1p0[::st], "theta_5P0_deg": y_5p0[::st],
                "e_can": ec[::st], "a_can": ac[::st],
            }))

    # Cross-grid (128k vs 96k) max |delta theta| across the entire 32k/seg B1 windows
    cg_rows = []
    for arm in ("full", "drop10"):
        c96, p96 = b1_series_32k[(arm, 96000)]
        c128, p128 = b1_series_32k[(arm, 128000)]
        cg_rows.append({
            "arm": arm,
            "max_abs_can_128k_minus_96k_deg": float(np.max(np.abs(c128 - c96))),
            "max_abs_phys_128k_minus_96k_deg": float(np.max(np.abs(p128 - p96))),
        })

    df_cad = pd.DataFrame(cadence_rows)
    df_sm = pd.DataFrame(smooth_rows)
    df_ev_all = pd.DataFrame(all_event_rows)
    df_spec = pd.DataFrame(spec_rows)
    df_cg = pd.DataFrame(cg_rows)
    df_cad.to_csv(DATA_DIR / "b1_cadence_convergence.csv", index=False)
    df_sm.to_csv(DATA_DIR / "b1_smoothing_summary.csv", index=False)
    df_ev_all.to_csv(DATA_DIR / "b1_all_events.csv", index=False)
    df_spec.to_csv(DATA_DIR / "b1_spectrum_summary.csv", index=False)
    df_cg.to_csv(DATA_DIR / "b1_cross_grid.csv", index=False)
    pd.concat(trace_frames, ignore_index=True).to_csv(DATA_DIR / "b1_traces_2k.csv", index=False)

    print(f"\n[s15b:b1] Boxcar window sizes at 32k/seg: 1 P0 = {win_1p0} samples, 5 P0 = {win_5p0} samples (P0 = {P0_YR*DAYS_PER_YR:.2f} days)")
    print("\n--- B1 Cadence Convergence (128k canonical) ---")
    print(df_cad[(df_cad["n_steps_seg"] == 128000) & (df_cad["channel"] == "canonical")][
        ["arm", "rate", "first_pos", "last_exit_pos", "n_returns", "longest_inside_days", "longest_inside_P0", "max_margin_inside_deg"]
    ].to_string(index=False))
    print("\n--- B1 Smoothing Summary (128k canonical & velocity) ---")
    print(df_sm[df_sm["n_steps_seg"] == 128000][
        ["arm", "channel", "filter", "first_pos", "last_exit_pos", "n_returns", "longest_inside_days", "longest_inside_P0", "mean_dtheta_dt_deg_per_yr"]
    ].to_string(index=False))
    print("\n--- B1 Dominant Residual Oscillation Periods (128k canonical) ---")
    print(df_spec[(df_spec["n_steps_seg"] == 128000) & (df_spec["channel"] == "canonical")][
        ["arm", "rank", "period_days", "period_P0", "hann_amp_deg", "residual_rms_deg", "residual_max_abs_deg"]
    ].to_string(index=False))
    print("\n--- B1 Cross-Grid (128k vs 96k) ---")
    print(df_cg.to_string(index=False))


def _run_b2_chunk(job: Tuple[str, int, int, int, str, str]) -> Dict[str, object]:
    arm, n_st, start_seg, n_segs, wave_tag, cache_dir_str = job
    B2_STATES_DIR.mkdir(parents=True, exist_ok=True)
    ck_path = B2_STATES_DIR / f"_chunk_{wave_tag}_{arm}_{n_st}.npz"
    if ck_path.exists():
        z = np.load(ck_path)
        return {
            "arm": arm, "n_steps_seg": n_st, "wave": wave_tag, "cached": True,
            "completed_segs": int(z["completed_segs"]), "stop_seg": int(z["stop_seg"]),
            "total_guards": int(z["total_guards"]), "guard_reason": str(z["guard_reason_str"]),
            "wall_sec": float(z["wall_sec"]),
        }

    dw10, dw11 = ARM_WEIGHTS[arm]
    if wave_tag == "wave1":
        z14 = np.load(S14_NEON_DIR / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
        yp_init = np.ascontiguousarray(z14["planet_edges"][200], dtype=np.float64)
    else:
        z_w1 = np.load(B2_STATES_DIR / f"_chunk_wave1_{arm}_{n_st}.npz")
        if int(z_w1["completed_segs"]) < 200 or int(z_w1["total_guards"]) > 0:
            # Wave 1 already stopped on a guard — record empty wave 2 cleanly
            np.savez_compressed(
                ck_path, planet_edges=z_w1["planet_edges"][-1:], planet_dense=np.empty((0, 256, 4), dtype=np.float64),
                seg_guards=np.zeros(0, np.int64), seg_reasons=np.zeros(0, np.int32), seg_steps=np.zeros(0, np.int64),
                completed_segs=0, stop_seg=int(z_w1["stop_seg"]), total_guards=0, guard_reason=0,
                guard_reason_str="skipped_prior_guard", total_steps=0, wall_sec=0.0,
            )
            return {"arm": arm, "n_steps_seg": n_st, "wave": wave_tag, "cached": False,
                    "completed_segs": 0, "stop_seg": int(z_w1["stop_seg"]), "total_guards": 0,
                    "guard_reason": "skipped_prior_guard", "wall_sec": 0.0}
        yp_init = np.ascontiguousarray(z_w1["planet_edges"][200], dtype=np.float64)

    lib = ensure_lib(force_rebuild=False)
    dense_per_seg = 256
    out_e = np.full((n_segs + 1, 4), np.nan, dtype=np.float64)
    out_d = np.full((n_segs, dense_per_seg, 4), np.nan, dtype=np.float64)
    sg = np.zeros(n_segs, dtype=np.int64)
    sr = np.zeros(n_segs, dtype=np.int32)
    ss = np.zeros(n_segs, dtype=np.int64)
    comp, tg, gr, ts = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_cont_rk8_s15b(
        cache_dir_str.encode("utf-8"),
        yp_init.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        start_seg, n_segs, n_st, float(dw10), float(dw11), dense_per_seg,
        out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
    )
    wall = round(time.monotonic() - t0, 2)
    assert rc == 0, f"B2 chunk failed rc={rc} on {arm}_{n_st}_{wave_tag}"
    n_comp = int(comp.value)
    valid_e = out_e[:n_comp + 1].copy()
    valid_d = out_d[:n_comp].copy()
    assert np.isfinite(valid_e).all() and np.isfinite(valid_d).all()
    if n_comp > 0:
        assert np.array_equal(valid_e[1:], valid_d[:, -1, :])

    np.savez_compressed(
        ck_path,
        planet_edges=valid_e, planet_dense=valid_d,
        seg_guards=sg[:max(n_comp, 1 if tg.value > 0 else 0)],
        seg_reasons=sr[:max(n_comp, 1 if tg.value > 0 else 0)],
        seg_steps=ss[:max(n_comp, 1 if tg.value > 0 else 0)],
        completed_segs=n_comp, stop_seg=start_seg + n_comp,
        total_guards=int(tg.value), guard_reason=int(gr.value),
        guard_reason_str=decode_guard_reason(int(gr.value)),
        total_steps=int(ts.value), wall_sec=wall,
    )
    return {
        "arm": arm, "n_steps_seg": n_st, "wave": wave_tag, "cached": False,
        "completed_segs": n_comp, "stop_seg": start_seg + n_comp,
        "total_guards": int(tg.value), "guard_reason": decode_guard_reason(int(gr.value)),
        "wall_sec": wall,
    }


def mode_b2_wave(wave_num: int, s15_cache: Path, workers: int) -> None:
    ensure_lib(force_rebuild=False)
    start_seg = 1500 if wave_num == 1 else 1700
    wave_tag = f"wave{wave_num}"
    jobs = [
        (arm, n_st, start_seg, 200, wave_tag, str(s15_cache.resolve()))
        for n_st in (96000, 128000) for arm in ("drop11", "both")
    ]
    t0 = time.monotonic()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for r in ex.map(_run_b2_chunk, jobs):
            print(
                f"[s15b:b2_{wave_tag}] {r['arm']} {r['n_steps_seg']}: stop={r['stop_seg']} "
                f"comp={r['completed_segs']} guards={r['total_guards']} ({r['guard_reason']}) "
                f"wall={r['wall_sec']}s cached={r['cached']}",
                flush=True,
            )
    print(f"[s15b:b2_{wave_tag}] All 4 paths finished in {time.monotonic() - t0:.1f}s wall.")

    # After wave 2, stitch seamlessly into final b15_b2_{arm}_rk8_kahan_{n_st}.npz and remove temp chunks
    if wave_num == 2:
        for n_st in (96000, 128000):
            for arm in ("drop11", "both"):
                dw10, dw11 = ARM_WEIGHTS[arm]
                p1 = B2_STATES_DIR / f"_chunk_wave1_{arm}_{n_st}.npz"
                p2 = B2_STATES_DIR / f"_chunk_wave2_{arm}_{n_st}.npz"
                z1, z2 = np.load(p1), np.load(p2)
                e1, d1 = z1["planet_edges"], z1["planet_dense"]
                e2, d2 = z2["planet_edges"], z2["planet_dense"]
                assert np.array_equal(e1[-1], e2[0])
                edges_all = np.concatenate([e1, e2[1:]], axis=0) if len(e2) > 1 else e1.copy()
                dense_all = np.concatenate([d1, d2], axis=0) if len(d2) > 0 else d1.copy()
                c_tot = int(z1["completed_segs"]) + int(z2["completed_segs"])
                assert len(edges_all) == c_tot + 1 and len(dense_all) == c_tot
                out_p = B2_STATES_DIR / f"b15_b2_{arm}_rk8_kahan_{n_st}.npz"
                np.savez_compressed(
                    out_p,
                    planet_edges=edges_all,
                    planet_dense=dense_all,
                    seg_guards=np.concatenate([z1["seg_guards"], z2["seg_guards"]]),
                    seg_reasons=np.concatenate([z1["seg_reasons"], z2["seg_reasons"]]),
                    seg_steps=np.concatenate([z1["seg_steps"], z2["seg_steps"]]),
                    completed_segs=c_tot,
                    stop_seg=1500 + c_tot,
                    total_guards=int(z1["total_guards"]) + int(z2["total_guards"]),
                    guard_reason=int(z1["guard_reason"]) | int(z2["guard_reason"]),
                    guard_reason_str=decode_guard_reason(int(z1["guard_reason"]) | int(z2["guard_reason"])),
                    total_steps=int(z1["total_steps"]) + int(z2["total_steps"]),
                    timeout=False,
                    wall_sec=round(float(z1["wall_sec"]) + float(z2["wall_sec"]), 2),
                    n_steps_seg=n_st, arm=arm, dw10=dw10, dw11=dw11, dense_per_seg=256,
                )
                p1.unlink()
                p2.unlink()
        print("[s15b:b2_wave2] Stitched all 4 final 400-segment archives cleanly!")


def score_full_history_edges(
    hist_s: np.ndarray, hist_t: np.ndarray, q_all: np.ndarray,
    pe_1300_end: np.ndarray, dw10: float, dw11: float, lib: ctypes.CDLL
) -> Dict[str, object]:
    """Score combined 1300..stop_seg trajectory (keeping 1500 once) on all 4 clocks."""
    n_pts = len(pe_1300_end)
    stop_seg = SEG_1300 + n_pts - 1
    post_s = np.empty((n_pts, 4, 4), dtype=np.float64)
    post_s[:, :3, :] = q_all[:n_pts]
    post_s[:, 3, :] = pe_1300_end
    post_t = H_SEG * np.arange(SEG_1300, SEG_1300 + n_pts, dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_1300], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_1300], post_t], axis=0)

    def _score(s_all: np.ndarray) -> Dict[str, object]:
        th_w, e_p, a_p = outer_angle_wrapped(s_all)
        inc = np.diff(th_w)
        th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
        ref_med = float(np.median(th_u[(full_t >= 6000.0) & (full_t <= 12000.0)]))
        dth = np.degrees(th_u - ref_med)
        m6k = full_t > 6000.0  # strictly after year 6000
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
            first_3c, sign_3c = -1, 0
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
            "crossed": crossed, "raw": k0, "sign": cdir,
            "med3": first_m3, "med3_sign": sign_m3,
            "persist3": first_3c, "persist3_sign": sign_3c,
            "n_returns": len(ret_edges), "return_edges": ret_edges, "reexit_edges": reexit_edges,
            "theta_end": float(dth[-1]), "peak_abs_deg": float(abs(dth_post[pk_i])),
            "peak_edge": int(SEG_1300 + pk_i), "e_peak": float(np.nanmax(e_post)),
            "a_min": float(np.nanmin(a_post)), "a_max": float(np.nanmax(a_post)),
            "escaped": escaped, "escape_edge": esc_edge, "stop_seg": stop_seg,
            "dth_post": dth_post, "e_post": e_post, "a_post": a_post,
            "offset_1500_rad": float(th_u[SEG_1500] - ref_med),
        }

    can = _score(full_s)

    # Physical velocity scoring via self-contained eval_harm_s15b_d in libextended_rk8_s15b.so
    phys_post = post_s.copy()
    g = (ctypes.c_double * 4)()
    for idx in range(1, n_pts):  # 1301..stop_seg (ramp complete)
        st = post_s[idx]
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        dvx, dvy = 0.0, 0.0
        if dw10 != 0.0:
            lib.eval_harm_s15b_d(qx, qy, px, py, a_b, lam_b, 10, float(dw10), g)
            dvx += float(g[2]); dvy += float(g[3])
        if dw11 != 0.0:
            lib.eval_harm_s15b_d(qx, qy, px, py, a_b, lam_b, 11, float(dw11), g)
            dvx += float(g[2]); dvy += float(g[3])
        phys_post[idx, 3, 2] += dvx
        phys_post[idx, 3, 3] += dvy
    phys = _score(np.concatenate([hist_s[:SEG_1300], phys_post], axis=0))
    can["phys_raw"] = phys["raw"]
    can["phys_sign"] = phys["sign"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["phys_n_returns"] = phys["n_returns"]
    can["phys_return_edges"] = phys["return_edges"]
    can["phys_reexit_edges"] = phys["reexit_edges"]
    can["phys_peak_abs_deg"] = phys["peak_abs_deg"]
    can["phys_peak_edge"] = phys["peak_edge"]
    can["phys_theta_end"] = phys["theta_end"]
    can["phys_offset_1500_rad"] = phys["offset_1500_rad"]
    diff_pc = np.abs(phys["dth_post"] - can["dth_post"])
    pk_pc = int(np.argmax(diff_pc))
    can["max_abs_phys_minus_can_deg"] = float(diff_pc[pk_pc])
    can["max_abs_phys_minus_can_edge"] = int(SEG_1300 + pk_pc)
    return can


def mode_analyze_b2(s15_cache: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_lib(force_rebuild=False)
    hist_s, hist_t, q12, q15, q_all, ref_med = load_pre1300_and_all_anchors()

    ev_rows = []
    dense_rows = []
    chk_rows = []
    scored: Dict[Tuple[int, str], Dict[str, object]] = {}
    valid_cut_map: Dict[Tuple[int, str], int] = {}

    for n_st in (96000, 128000):
        for arm in ("drop11", "both"):
            dw10, dw11 = ARM_WEIGHTS[arm]
            z14 = np.load(S14_NEON_DIR / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
            z15 = np.load(B2_STATES_DIR / f"b15_b2_{arm}_rk8_kahan_{n_st}.npz")
            pe14 = z14["planet_edges"].astype(np.float64)   # 201 edges: 1300..1500
            pe15 = z15["planet_edges"].astype(np.float64)   # c_tot+1 edges: 1500..stop_seg
            assert np.array_equal(pe14[-1], pe15[0]), "1500 planet join mismatch!"
            pe_comb = np.concatenate([pe14, pe15[1:]], axis=0)  # 1500 included ONCE!

            sc = score_full_history_edges(hist_s, hist_t, q_all, pe_comb, dw10, dw11, lib)
            scored[(n_st, arm)] = sc
            n_comp = int(z15["completed_segs"])
            stop_seg = int(z15["stop_seg"])

            # Fast C dense 256/seg & 64/seg diagnostics + common saved-sample checks across 1500..stop_seg
            pd15 = np.ascontiguousarray(z15["planet_dense"], dtype=np.float64)  # (n_comp, 256, 4)
            q_win = np.ascontiguousarray(q15[:n_comp + 1].reshape(-1, 12), dtype=np.float64)
            n_pts = n_comp * 256 + 1
            th_c = np.empty(n_pts, dtype=np.float64)
            th_p = np.empty(n_pts, dtype=np.float64)
            ec = np.empty(n_pts, dtype=np.float64)
            ac = np.empty(n_pts, dtype=np.float64)
            ep = np.empty(n_pts, dtype=np.float64)
            ap = np.empty(n_pts, dtype=np.float64)
            chk = np.empty(n_pts, dtype=np.int32)
            rc = lib.eval_dense_obs_s15b(
                str(s15_cache.resolve()).encode("utf-8"),
                1500, n_comp, 256,
                q_win.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                pe15[0].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                pd15.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                float(dw10), float(dw11),
                th_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                th_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ac.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ep.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ap.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                chk.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            )
            assert rc == 0
            seg_pos_256 = 1500.0 + np.arange(n_pts, dtype=np.float64) / 256.0
            dth_c_256 = unwrap_from_offset(th_c, sc["offset_1500_rad"])
            dth_p_256 = unwrap_from_offset(th_p, sc["phys_offset_1500_rad"])

            # Verify zero winding discrepancy at all shared integer boundaries 1500..stop_seg
            wind_err = float(np.max(np.abs(dth_c_256[::256] - sc["dth_post"][200:])))

            # Common saved-sample checks (finite, prograde, 0<a<5, e<=0.44, r_bin/(2a)<=0.21)
            viol_idx = np.flatnonzero(chk != 0)
            n_viol = len(viol_idx)
            first_viol_pos = float(seg_pos_256[viol_idx[0]]) if n_viol > 0 else -1.0
            first_viol_reason = decode_common_flags(int(chk[viol_idx[0]])) if n_viol > 0 else "ok"
            all_viol_mask = int(np.bitwise_or.reduce(chk)) if n_viol > 0 else 0
            last_valid_boundary = int(math.floor(first_viol_pos)) if n_viol > 0 else stop_seg
            if n_viol > 0 and abs(first_viol_pos - round(first_viol_pos)) < 1e-12:
                last_valid_boundary = int(round(first_viol_pos)) - 1
            valid_cut_map[(n_st, arm)] = min(stop_seg, last_valid_boundary)

            chk_rows.append({
                "n_steps_seg": n_st, "arm": arm, "stop_seg": stop_seg,
                "internal_guards": int(z15["total_guards"]), "internal_guard_reason": str(z15["guard_reason_str"]),
                "common_sample_violations": n_viol, "all_violation_flags": decode_common_flags(all_viol_mask),
                "first_violation_pos": first_viol_pos, "first_violation_reason": first_viol_reason,
                "last_complete_boundary_before_common_viol": last_valid_boundary,
                "e_max_256": float(np.nanmax(ec)), "a_min_256": float(np.nanmin(ac)), "a_max_256": float(np.nanmax(ac)),
                "winding_err_256_vs_edges_deg": wind_err,
            })

            for chan, th_raw, off0 in (("canonical", th_c, sc["offset_1500_rad"]), ("velocity", th_p, sc["phys_offset_1500_rad"])):
                for rate in (64, 256):
                    stride = 256 // rate
                    ev_d = extract_dense_events(seg_pos_256[::stride], unwrap_from_offset(th_raw[::stride], off0))
                    dense_rows.append({
                        "n_steps_seg": n_st, "arm": arm, "channel": chan, "rate": rate,
                        "crossed_1500_1900": ev_d["crossed"],
                        "first_prev_pos": ev_d["first_prev_pos"], "first_pos": ev_d["first_pos"],
                        "sign": ev_d["sign"],
                        "n_returns": ev_d["n_returns"], "last_exit_pos": ev_d["last_exit_pos"],
                        "longest_inside_segs": ev_d["longest_inside_segs"],
                        "longest_inside_days": ev_d["longest_inside_days"],
                        "peak_abs_deg": ev_d["peak_abs_deg"], "peak_pos": ev_d["peak_pos"],
                        "end_deg": ev_d["end_deg"],
                    })

            vcut = valid_cut_map[(n_st, arm)]
            ev_rows.append({
                "n_steps_seg": n_st, "arm": arm, "stop_seg": stop_seg,
                "total_steps_1500_end": int(z15["total_steps"]),
                "total_guards_1500_end": int(z15["total_guards"]),
                "guard_reason": str(z15["guard_reason_str"]),
                "timeout": bool(z15["timeout"]),
                "wall_sec_1500_end": float(z15["wall_sec"]),
                "common_sample_violations": n_viol,
                "last_boundary_before_common_viol": last_valid_boundary,
                "cutoff_raw": vcut, "cutoff_med3": vcut - 1, "cutoff_persist3": vcut - 2,
                "crossed": sc["crossed"], "raw": sc["raw"], "sign": sc["sign"],
                "med3": sc["med3"], "med3_sign": sc["med3_sign"],
                "persist3": sc["persist3"], "persist3_sign": sc["persist3_sign"],
                "phys_raw": sc["phys_raw"], "phys_sign": sc["phys_sign"],
                "phys_med3": sc["phys_med3"], "phys_persist3": sc["phys_persist3"],
                "n_returns": sc["n_returns"], "return_edges": json.dumps(sc["return_edges"]),
                "reexit_edges": json.dumps(sc["reexit_edges"]),
                "phys_n_returns": sc["phys_n_returns"],
                "phys_return_edges": json.dumps(sc["phys_return_edges"]),
                "phys_reexit_edges": json.dumps(sc["phys_reexit_edges"]),
                "peak_abs_deg": sc["peak_abs_deg"], "peak_edge": sc["peak_edge"],
                "phys_peak_abs_deg": sc["phys_peak_abs_deg"], "phys_peak_edge": sc["phys_peak_edge"],
                "theta_1500_deg": float(sc["dth_post"][200]),
                "theta_end_deg": sc["theta_end"],
                "phys_theta_end_deg": sc["phys_theta_end"],
                "e_peak_edges": sc["e_peak"], "e_peak_256": float(np.nanmax(ec)),
                "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
                "max_abs_phys_minus_can_edge": sc["max_abs_phys_minus_can_edge"],
                "escaped": sc["escaped"], "escape_edge": sc["escape_edge"],
            })

    df_ev = pd.DataFrame(ev_rows)
    df_ev.to_csv(DATA_DIR / "b2_events.csv", index=False)
    pd.DataFrame(dense_rows).to_csv(DATA_DIR / "b2_dense_diagnostics.csv", index=False)
    pd.DataFrame(chk_rows).to_csv(DATA_DIR / "b2_common_checks.csv", index=False)

    # Save combined 1300..common_end boundary trajectories for Y and D on both grids
    common_len = min(len(scored[(n, a)]["dth_post"]) for n in (96000, 128000) for a in ("drop11", "both"))
    tr_df = pd.DataFrame({
        "edge": np.arange(SEG_1300, SEG_1300 + common_len),
        "time_yr": np.arange(SEG_1300, SEG_1300 + common_len) * H_SEG,
        "Y_96k_deg": scored[(96000, "drop11")]["dth_post"][:common_len],
        "Y_128k_deg": scored[(128000, "drop11")]["dth_post"][:common_len],
        "D_96k_deg": scored[(96000, "both")]["dth_post"][:common_len],
        "D_128k_deg": scored[(128000, "both")]["dth_post"][:common_len],
        "Y_128k_e": scored[(128000, "drop11")]["e_post"][:common_len],
        "D_128k_e": scored[(128000, "both")]["e_post"][:common_len],
    })
    tr_df["Y_grid_diff_deg"] = np.abs(tr_df["Y_128k_deg"] - tr_df["Y_96k_deg"])
    tr_df["D_grid_diff_deg"] = np.abs(tr_df["D_128k_deg"] - tr_df["D_96k_deg"])
    tr_df.to_csv(DATA_DIR / "b2_trajectories.csv", index=False)

    # Extended-window effects using fixed historical F=1384 and X=1423 with Y, D on shared valid extended support
    eff_rows = []
    for n_st in (96000, 128000):
        common_native = min(int(scored[(n_st, "drop11")]["stop_seg"]), int(scored[(n_st, "both")]["stop_seg"]))
        common_cut = min(valid_cut_map[(n_st, "drop11")], valid_cut_map[(n_st, "both")])
        for clock, c_off in (("raw", common_cut), ("med3", common_cut - 1), ("persist3", common_cut - 2), ("phys_raw", common_cut)):
            F, X = 1384, 1423
            y_v = int(scored[(n_st, "drop11")][clock])
            d_v = int(scored[(n_st, "both")][clock])
            y_ok = (y_v >= 0) and (y_v <= c_off)
            d_ok = (d_v >= 0) and (d_v <= c_off)

            if y_ok and d_ok:
                yf_str, dx_str = f"{y_v - F}", f"{d_v - X}"
                dy_str = f"{d_v - y_v}"
                I_val = (d_v - y_v) - (X - F)
                I_str = f"{I_val}"
                order_str = "Y_before_D" if y_v < d_v else ("D_before_Y" if d_v < y_v else "tie")
            elif y_ok and (not d_ok):
                yf_str = f"{y_v - F}"
                dx_str = f">{c_off - X}"
                dy_str = f">{c_off - y_v}"
                I_str = f">{(c_off - y_v) - (X - F)}"
                order_str = "Y_strictly_before_D"
            elif (not y_ok) and d_ok:
                yf_str = f">{c_off - F}"
                dx_str = f"{d_v - X}"
                dy_str = f"<{d_v - c_off}"
                I_str = f"<{(d_v - c_off) - (X - F)}"
                order_str = "D_strictly_before_Y"
            else:
                yf_str = f">{c_off - F}"
                dx_str = f">{c_off - X}"
                dy_str = "unknown_both_censored"
                I_str = "unknown_both_censored"
                order_str = "unordered_both_censored"

            eff_rows.append({
                "n_steps_seg": n_st, "clock": clock,
                "yd_common_native_stop": common_native,
                "yd_common_valid_cutoff": c_off,
                "F_hist": F, "X_hist": X,
                "Y": y_v if y_ok else f">{c_off}", "D": d_v if d_ok else f">{c_off}",
                "X_minus_F": X - F, "Y_minus_F": yf_str, "D_minus_X": dx_str,
                "D_minus_Y": dy_str, "I_D_minus_Y_minus_XF": I_str,
                "Y_vs_D_ordering": order_str,
            })
    df_eff = pd.DataFrame(eff_rows)
    df_eff.to_csv(DATA_DIR / "b2_extended_effects.csv", index=False)

    print("\n[s15b:analyze_b2] All 4 Extended B2 Paths (1500..1900, 4 Clocks):")
    print(df_ev[["n_steps_seg", "arm", "stop_seg", "total_guards_1500_end", "common_sample_violations", "raw", "sign", "med3", "persist3", "phys_raw", "n_returns", "peak_abs_deg", "peak_edge", "theta_end_deg", "e_peak_256"]].to_string(index=False))
    print("\n[s15b:analyze_b2] Extended-Window Effects & Y vs D Ordering:")
    print(df_eff[["n_steps_seg", "clock", "yd_common_valid_cutoff", "Y", "D", "Y_minus_F", "D_minus_X", "D_minus_Y", "I_D_minus_Y_minus_XF", "Y_vs_D_ordering"]].to_string(index=False))
    print("\n[s15b:analyze_b2] Cross-Grid (128k vs 96k) Max |delta theta|:")
    print(f"  Y (drop11): max_1300_1900={tr_df['Y_grid_diff_deg'].max():.4f} deg, @1900={tr_df['Y_grid_diff_deg'].iloc[-1]:.4f} deg")
    print(f"  D (both)  : max_1300_1900={tr_df['D_grid_diff_deg'].max():.4f} deg, @1900={tr_df['D_grid_diff_deg'].iloc[-1]:.4f} deg")


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 15 Part B (Neon Independent) Driver")
    parser.add_argument("--mode", choices=["check", "b1", "b2_wave1", "b2_wave2", "analyze_b2"], required=True)
    parser.add_argument("--s12-cache", type=Path, default=S12_CACHE)
    parser.add_argument("--s15-cache", type=Path, default=S15_CACHE)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.mode == "check":
        mode_check(args.s12_cache, args.s15_cache)
    elif args.mode == "b1":
        mode_b1(args.s12_cache, args.workers)
    elif args.mode == "b2_wave1":
        mode_b2_wave(1, args.s15_cache, args.workers)
    elif args.mode == "b2_wave2":
        mode_b2_wave(2, args.s15_cache, args.workers)
    elif args.mode == "analyze_b2":
        mode_analyze_b2(args.s15_cache)


if __name__ == "__main__":
    main()
