#!/usr/bin/env python3
"""
Round 05 Stage 16 Part B (Neon Independent) — 16-Path Crossed Continuations at Edge 1500
(2 arms x 4 edge-1500 starts x 2 future grids), Full Native Control Replay, & 2x2 Attribution.

Modes:
  check       : Verify stage-16/shared MANIFEST & verify.py & 256-byte states.bin SHA-256 & bitwise
                match vs Stage 14 endpoints and Stage 15 starts; verify stage-12/15 manifests,
                anchors.bin SHA-256, 1500 seams (main+finer, high+low words), 400 .cells, original
                336 + new 528 ep_double probes; pilot native restarts on 1499->1500 & 1500->1501.
  wave_y96    : Run 4x Y starts (C96, C128, N96, N128) at future 96k (1500->1900, 400 segs).
  wave_y128   : Run 4x Y starts at future 128k (1500->1900, 400 segs).
  wave_d96    : Run 4x D starts at future 96k (1500->1900, 400 segs).
  wave_d128_1 : Run 4x D starts at future 128k chunk 1 (1500->1700, 200 segs).
  wave_d128_2 : Run 4x D starts at future 128k chunk 2 (1700->1900, 200 segs) & stitch cleanly.
  analyze     : Verify 4/4 native control replays bitwise vs Stage 15; score all 16 paths on 4 clocks,
                64 & 256/seg dense diagnostics & common checks; compute complete 2x2 factorial
                attribution (b-a, d-c, c-a, d-b, I=d-c-b+a, d-a) and origin-program swaps (C vs N)
                with canonical, velocity, normalized state distances, and 100-segment breakdowns.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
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
STATES_DIR = DATA_DIR / "b_states"

S12_SHARED = REPO_ROOT / "round-05" / "stage-12" / "shared"
S15_SHARED = REPO_ROOT / "round-05" / "stage-15" / "shared"
S16_SHARED = REPO_ROOT / "round-05" / "stage-16" / "shared"
S14_NEON = REPO_ROOT / "round-05" / "stage-14" / "neon"
S14_CODEX = REPO_ROOT / "round-05" / "stage-14" / "codex"
S15_NEON = REPO_ROOT / "round-05" / "stage-15" / "neon"
S15_CODEX = REPO_ROOT / "round-05" / "stage-15" / "codex"
S7_PRE = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

C_SRC = STAGE16_DIR / "src" / "rk8_s16b.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s16_b"
)
SCRATCH_SO = SCRATCH_DIR / "librk8_s16b.so"
S12_CACHE = Path("/tmp/s12_ephem_cache")
S15_CACHE = Path("/tmp/s15_ephem_cache")

EXPECTED_STATES_BIN_SHA256 = "ac14051cbe3fda276e565ea73d90d8c40ac5aee27b6c01542023f6784c3e3324"
EXPECTED_S15_ANCHORS_SHA256 = "fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0"

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
SEG_1230 = 1230
SEG_1300 = 1300
SEG_1500 = 1500

# Normalization scales for phase-space distance (reference planet circular orbit a0 = 0.3 AU)
R_SCALE_AU = 0.3
V_SCALE_AU_YR = math.sqrt(G_ASTRO / R_SCALE_AU)  # ~11.471589 AU/yr

ARM_META = {
    "Y": ("drop11", 0, 0.0, -1.0),
    "D": ("both",   1, -1.0, -1.0),
}
SEEDS_ORDER = [
    ("C96",  "C", 96000,  0),
    ("C128", "C", 128000, 1),
    ("N96",  "N", 96000,  2),
    ("N128", "N", 128000, 3),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def decode_guard_reason(mask: int) -> str:
    if mask == 0: return "none"
    parts = []
    if mask & 1: parts.append("nonfinite")
    if mask & 2: parts.append("inv_a_le_0.2")
    if mask & 4: parts.append("u_ge_0.25")
    return "+".join(parts)


def decode_common_flags(mask: int) -> str:
    if mask == 0: return "ok"
    parts = []
    if mask & 1: parts.append("nonfinite")
    if mask & 2: parts.append("retrograde")
    if mask & 4: parts.append("a_out_of_0_5")
    if mask & 8: parts.append("e_gt_0.44")
    if mask & 16: parts.append("rbin_over_2a_gt_0.21")
    return "+".join(parts)


def ensure_lib(force_rebuild: bool = False) -> ctypes.CDLL:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    if force_rebuild or not SCRATCH_SO.exists():
        cmd = [
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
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
    lib.eval_harm_s16b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_harm_s16b_d.restype = ctypes.c_double
    lib.run_cont_rk8_s16b.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_cont_rk8_s16b.restype = ctypes.c_int
    lib.eval_dense_obs_s16b.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    lib.eval_dense_obs_s16b.restype = ctypes.c_int
    return lib


def load_states_bin() -> np.ndarray:
    raw = (S16_SHARED / "states.bin").read_bytes()
    assert len(raw) == 256
    assert hashlib.sha256(raw).hexdigest() == EXPECTED_STATES_BIN_SHA256
    return np.frombuffer(raw, dtype="<f8").reshape(2, 4, 4).copy()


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


def load_pre1300_and_anchors() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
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
    q12 = a12[::65, :, :, 0].copy()
    q15 = a15[::65, :, :, 0].copy()
    q_all = np.concatenate([q12, q15[1:]], axis=0)

    th_w, _, _ = outer_angle_wrapped(hist_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    ref_med = float(np.median(th_u[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    return hist_s, hist_t, q12, q15, q_all, ref_med


def load_s14_edges(producer: str, arm_name: str, src_steps: int) -> np.ndarray:
    if producer == "N":
        return np.load(S14_NEON / "data" / "b_states" / f"b14_{arm_name}_rk8_kahan_{src_steps}.npz")["planet_edges"].astype(np.float64)
    else:
        return np.load(S14_CODEX / "data" / f"{arm_name}_{src_steps}.npz")["state"][:, :, 0].astype(np.float64)


def unwrap_from_offset(th_w: np.ndarray, start_offset_rad: float) -> np.ndarray:
    inc = np.diff(th_w)
    th_u = np.concatenate([[start_offset_rad], start_offset_rad + np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    return np.degrees(th_u)


def mode_check(s12_cache: Path, s15_cache: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Verify stage-16/shared MANIFEST & verify.py & states.bin
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S16_SHARED, check=True)
    subprocess.run([sys.executable, "verify.py"], cwd=S16_SHARED, check=True)
    states = load_states_bin()
    for arm_code, (arm_name, a_idx, _, _) in ARM_META.items():
        for seed_lbl, prod, src_n, s_idx in SEEDS_ORDER:
            st_bin = states[a_idx, s_idx]
            pe14 = load_s14_edges(prod, arm_name, src_n)
            if prod == "N":
                pe15 = np.load(S15_NEON / "data" / "b2_states" / f"b15_b2_{arm_name}_rk8_kahan_{src_n}.npz")["planet_edges"]
            else:
                pe15 = np.load(S15_CODEX / "data" / f"{arm_name}_{src_n}.npz")["state"]
            assert st_bin.tobytes() == pe14[-1].tobytes() == pe15[0].tobytes(), f"Handoff mismatch {arm_code}-{seed_lbl}"

    # 2. Verify stage-12/15 manifests, anchors.bin SHA-256, 1500 seams (both words, main+finer), 400 .cells
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S12_SHARED, check=True)
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S15_SHARED, check=True)
    assert sha256_file(S15_SHARED / "anchors.bin") == EXPECTED_S15_ANCHORS_SHA256
    a12 = np.fromfile(S12_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f12 = np.fromfile(S12_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f15 = np.fromfile(S15_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert np.array_equal(a12[-1], a15[0]) and np.array_equal(f12[-1], f15[0])
    subprocess.run(["sha256sum", "-c", "--quiet", str(S15_SHARED / "cells.sha256")], cwd=s15_cache, check=True)

    # 3. Compile fresh & verify ALL 336 original probes + ALL 528 new probes
    lib = ensure_lib(force_rebuild=True)
    nbytes = lib.get_cells_nbytes()
    cols = [f"{k}{b}" for b in range(3) for k in ("x", "y", "vx", "vy")]
    out12 = (ctypes.c_double * 12)()
    probe_counts = {}
    for tag, root_dir, cache_d, exp_rows in (("s12_orig", S12_SHARED, s12_cache, 336), ("s15_ext", S15_SHARED, s15_cache, 528)):
        ccache: Dict[int, np.ndarray] = {}
        n_r, n_ok = 0, 0
        with open(root_dir / "probes.csv", newline="") as fp:
            for row in csv.DictReader(fp):
                seg, n_st, idx, c_v = int(row["segment"]), int(row["N"]), int(row["i"]), float(row["c"])
                if seg not in ccache:
                    buf = np.fromfile(cache_d / f"{seg}.cells", dtype=np.uint8)
                    assert buf.size == nbytes
                    ccache[seg] = buf
                lib.probe_ep_double(ccache[seg].ctypes.data, idx, c_v, n_st, out12)
                for m, col in enumerate(cols):
                    assert float(out12[m]).hex() == row[col]
                    n_ok += 1
                n_r += 1
        assert n_r == exp_rows and n_ok == exp_rows * 12
        probe_counts[tag] = f"{n_ok}/{exp_rows * 12}"

    # 4. Pilot native restarts: 1499->1500 AND first continuation leg 1500->1501 (4 Neon native controls)
    pilot_rows = []
    for arm_code, (arm_name, a_idx, dw10, dw11) in ARM_META.items():
        for n_st, s_idx in ((96000, 2), (128000, 3)):
            z14 = np.load(S14_NEON / "data" / "b_states" / f"b14_{arm_name}_rk8_kahan_{n_st}.npz")
            z15 = np.load(S15_NEON / "data" / "b2_states" / f"b15_b2_{arm_name}_rk8_kahan_{n_st}.npz")
            for leg_tag, seg_start, cache_d, yp0, exp_e1, exp_d, dense_m in (
                ("1499_to_1500", 1499, s12_cache, z14["planet_edges"][199], z14["planet_edges"][200], z14["planet_dense"][199], 64),
                ("1500_to_1501", 1500, s15_cache, states[a_idx, s_idx], z15["planet_edges"][1], z15["planet_dense"][0], 256),
            ):
                yp_in = np.ascontiguousarray(yp0, dtype=np.float64)
                oe = np.empty((2, 4), dtype=np.float64)
                od = np.empty((1, dense_m, 4), dtype=np.float64)
                sg, sr, ss = np.zeros(1, np.int64), np.zeros(1, np.int32), np.zeros(1, np.int64)
                comp, tg, gr, ts = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)
                rc = lib.run_cont_rk8_s16b(
                    str(cache_d.resolve()).encode("utf-8"),
                    yp_in.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    seg_start, 1, n_st, float(dw10), float(dw11), dense_m,
                    oe.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    od.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
                    sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                    ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
                    ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
                )
                assert rc == 0 and comp.value == 1 and tg.value == 0
                same_e = bool(np.array_equal(oe[1], exp_e1))
                same_d = bool(np.array_equal(od[0], exp_d))
                assert same_e and same_d
                pilot_rows.append({
                    "arm": arm_code, "n_steps_seg": n_st, "leg": leg_tag, "dense_rate": dense_m,
                    "edge_bitwise_exact": same_e, "dense_bitwise_exact": same_d,
                    "max_edge_diff": float(np.max(np.abs(oe[1] - exp_e1))),
                    "max_dense_diff": float(np.max(np.abs(od[0] - exp_d))),
                })
    pd.DataFrame(pilot_rows).to_csv(DATA_DIR / "b_pilot_restarts.csv", index=False)

    info = {
        "stage16_shared_manifest_ok": True,
        "stage16_states_bin_sha256": EXPECTED_STATES_BIN_SHA256,
        "stage16_8rows_bitwise_vs_s14_and_s15": True,
        "stage12_15_manifests_ok": True,
        "stage15_anchors_sha256": EXPECTED_S15_ANCHORS_SHA256,
        "seam_1500_main_and_finer_both_words_exact": True,
        "stage15_400_cells_ok": True,
        "probes_exact": probe_counts,
        "pilot_1499_1500_and_1500_1501_all_bitwise": True,
        "norm_r_scale_au": R_SCALE_AU,
        "norm_v_scale_au_per_yr": V_SCALE_AU_YR,
        "gcc": subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0],
        "compile_flags": "-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror -shared -fPIC -lm",
        "platform": platform.platform(),
        "python": sys.version.split()[0],
    }
    (DATA_DIR / "b_setup_checks.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"[s16b:check] ALL CHECKS PASSED! states.bin 8/8 exact, probes s12={probe_counts['s12_orig']} & s15={probe_counts['s15_ext']}, pilot 8/8 bitwise exact!", flush=True)


def _run_one_job(job: Tuple[str, str, int, int, int, str, str]) -> Dict[str, object]:
    arm_code, seed_lbl, fut_steps, start_seg, n_segs, out_tag, cache_dir_str = job
    STATES_DIR.mkdir(parents=True, exist_ok=True)
    out_path = STATES_DIR / f"{out_tag}.npz"
    if out_path.exists():
        z = np.load(out_path)
        return {
            "arm": arm_code, "seed": seed_lbl, "fut_steps": fut_steps, "tag": out_tag, "cached": True,
            "completed_segs": int(z["completed_segs"]), "stop_seg": int(z["stop_seg"]),
            "total_guards": int(z["total_guards"]), "guard_reason": str(z["guard_reason_str"]),
            "wall_sec": float(z["wall_sec"]),
        }

    arm_name, a_idx, dw10, dw11 = ARM_META[arm_code]
    s_idx = next(idx for lbl, _, _, idx in SEEDS_ORDER if lbl == seed_lbl)
    if start_seg == 1500:
        states = load_states_bin()
        yp_init = np.ascontiguousarray(states[a_idx, s_idx], dtype=np.float64)
    else:
        w1_path = STATES_DIR / f"_chunk_w1_{arm_code}_{seed_lbl}_fut{fut_steps}.npz"
        zw1 = np.load(w1_path)
        if int(zw1["completed_segs"]) < 200 or int(zw1["total_guards"]) > 0:
            np.savez_compressed(
                out_path, planet_edges=zw1["planet_edges"][-1:], planet_dense=np.empty((0, 256, 4), dtype=np.float64),
                seg_guards=np.zeros(0, np.int64), seg_reasons=np.zeros(0, np.int32), seg_steps=np.zeros(0, np.int64),
                completed_segs=0, stop_seg=int(zw1["stop_seg"]), total_guards=0, guard_reason=0,
                guard_reason_str="skipped_prior_guard", total_steps=0, timeout=False, wall_sec=0.0,
                arm=arm_code, arm_name=arm_name, seed=seed_lbl, fut_steps=fut_steps, dw10=dw10, dw11=dw11, dense_per_seg=256,
            )
            return {"arm": arm_code, "seed": seed_lbl, "fut_steps": fut_steps, "tag": out_tag, "cached": False,
                    "completed_segs": 0, "stop_seg": int(zw1["stop_seg"]), "total_guards": 0,
                    "guard_reason": "skipped_prior_guard", "wall_sec": 0.0}
        yp_init = np.ascontiguousarray(zw1["planet_edges"][200], dtype=np.float64)

    lib = ensure_lib(force_rebuild=False)
    dense_m = 256
    oe = np.full((n_segs + 1, 4), np.nan, dtype=np.float64)
    od = np.full((n_segs, dense_m, 4), np.nan, dtype=np.float64)
    sg = np.zeros(n_segs, dtype=np.int64)
    sr = np.zeros(n_segs, dtype=np.int32)
    ss = np.zeros(n_segs, dtype=np.int64)
    comp, tg, gr, ts = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_cont_rk8_s16b(
        cache_dir_str.encode("utf-8"),
        yp_init.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        start_seg, n_segs, fut_steps, float(dw10), float(dw11), dense_m,
        oe.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        od.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
    )
    wall = round(time.monotonic() - t0, 2)
    assert rc == 0, f"RK8 failed rc={rc} on {out_tag}"
    nc = int(comp.value)
    valid_e = oe[:nc + 1].copy()
    valid_d = od[:nc].copy()
    assert np.isfinite(valid_e).all() and np.isfinite(valid_d).all()
    if nc > 0:
        assert np.array_equal(valid_e[1:], valid_d[:, -1, :])

    np.savez_compressed(
        out_path,
        planet_edges=valid_e, planet_dense=valid_d,
        seg_guards=sg[:max(nc, 1 if tg.value > 0 else 0)],
        seg_reasons=sr[:max(nc, 1 if tg.value > 0 else 0)],
        seg_steps=ss[:max(nc, 1 if tg.value > 0 else 0)],
        completed_segs=nc, stop_seg=start_seg + nc,
        total_guards=int(tg.value), guard_reason=int(gr.value),
        guard_reason_str=decode_guard_reason(int(gr.value)),
        total_steps=int(ts.value), timeout=False, wall_sec=wall,
        arm=arm_code, arm_name=arm_name, seed=seed_lbl, fut_steps=fut_steps,
        dw10=dw10, dw11=dw11, dense_per_seg=dense_m,
    )
    return {
        "arm": arm_code, "seed": seed_lbl, "fut_steps": fut_steps, "tag": out_tag, "cached": False,
        "completed_segs": nc, "stop_seg": start_seg + nc,
        "total_guards": int(tg.value), "guard_reason": decode_guard_reason(int(gr.value)),
        "wall_sec": wall,
    }


def run_wave(mode: str, s15_cache: Path, workers: int) -> None:
    ensure_lib(force_rebuild=False)
    cache_str = str(s15_cache.resolve())
    if mode == "wave_y96":
        jobs = [("Y", lbl, 96000, 1500, 400, f"b16_Y_{lbl}_fut96000", cache_str) for lbl, _, _, _ in SEEDS_ORDER]
    elif mode == "wave_y128":
        jobs = [("Y", lbl, 128000, 1500, 400, f"b16_Y_{lbl}_fut128000", cache_str) for lbl, _, _, _ in SEEDS_ORDER]
    elif mode == "wave_d96":
        jobs = [("D", lbl, 96000, 1500, 400, f"b16_D_{lbl}_fut96000", cache_str) for lbl, _, _, _ in SEEDS_ORDER]
    elif mode == "wave_d128_1":
        jobs = [("D", lbl, 128000, 1500, 200, f"_chunk_w1_D_{lbl}_fut128000", cache_str) for lbl, _, _, _ in SEEDS_ORDER]
    elif mode == "wave_d128_2":
        jobs = [("D", lbl, 128000, 1700, 200, f"_chunk_w2_D_{lbl}_fut128000", cache_str) for lbl, _, _, _ in SEEDS_ORDER]
    else:
        raise ValueError(mode)

    t0 = time.monotonic()
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        for r in ex.map(_run_one_job, jobs):
            print(
                f"[s16b:{mode}] {r['arm']}-{r['seed']} fut{r['fut_steps']}: stop={r['stop_seg']} "
                f"comp={r['completed_segs']} guards={r['total_guards']} ({r['guard_reason']}) "
                f"wall={r['wall_sec']}s cached={r['cached']}",
                flush=True,
            )
    print(f"[s16b:{mode}] Finished 4 paths in {time.monotonic() - t0:.1f}s wall.", flush=True)

    if mode == "wave_d128_2":
        arm_name, _, dw10, dw11 = ARM_META["D"]
        for lbl, _, _, _ in SEEDS_ORDER:
            p1 = STATES_DIR / f"_chunk_w1_D_{lbl}_fut128000.npz"
            p2 = STATES_DIR / f"_chunk_w2_D_{lbl}_fut128000.npz"
            z1, z2 = np.load(p1), np.load(p2)
            e1, d1 = z1["planet_edges"], z1["planet_dense"]
            e2, d2 = z2["planet_edges"], z2["planet_dense"]
            assert np.array_equal(e1[-1], e2[0])
            edges_all = np.concatenate([e1, e2[1:]], axis=0) if len(e2) > 1 else e1.copy()
            dense_all = np.concatenate([d1, d2], axis=0) if len(d2) > 0 else d1.copy()
            c_tot = int(z1["completed_segs"]) + int(z2["completed_segs"])
            assert len(edges_all) == c_tot + 1 and len(dense_all) == c_tot
            out_p = STATES_DIR / f"b16_D_{lbl}_fut128000.npz"
            np.savez_compressed(
                out_p,
                planet_edges=edges_all, planet_dense=dense_all,
                seg_guards=np.concatenate([z1["seg_guards"], z2["seg_guards"]]),
                seg_reasons=np.concatenate([z1["seg_reasons"], z2["seg_reasons"]]),
                seg_steps=np.concatenate([z1["seg_steps"], z2["seg_steps"]]),
                completed_segs=c_tot, stop_seg=1500 + c_tot,
                total_guards=int(z1["total_guards"]) + int(z2["total_guards"]),
                guard_reason=int(z1["guard_reason"]) | int(z2["guard_reason"]),
                guard_reason_str=decode_guard_reason(int(z1["guard_reason"]) | int(z2["guard_reason"])),
                total_steps=int(z1["total_steps"]) + int(z2["total_steps"]),
                timeout=False, wall_sec=round(float(z1["wall_sec"]) + float(z2["wall_sec"]), 2),
                arm="D", arm_name=arm_name, seed=lbl, fut_steps=128000,
                dw10=dw10, dw11=dw11, dense_per_seg=256,
            )
            p1.unlink(); p2.unlink()
        print("[s16b:wave_d128_2] Stitched all 4 D-128k 400-segment archives cleanly!", flush=True)


def score_full_edges(
    hist_s: np.ndarray, hist_t: np.ndarray, q_all: np.ndarray,
    pe_1300_end: np.ndarray, dw10: float, dw11: float, lib: ctypes.CDLL
) -> Dict[str, object]:
    n_pts = len(pe_1300_end)
    stop_seg = SEG_1300 + n_pts - 1
    post_s = np.empty((n_pts, 4, 4), dtype=np.float64)
    post_s[:, :3, :] = q_all[:n_pts]
    post_s[:, 3, :] = pe_1300_end
    post_t = H_SEG * np.arange(SEG_1300, SEG_1300 + n_pts, dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_1300], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_1300], post_t], axis=0)

    def _sc(s_all: np.ndarray) -> Dict[str, object]:
        th_w, e_p, a_p = outer_angle_wrapped(s_all)
        inc = np.diff(th_w)
        th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
        ref_med = float(np.median(th_u[(full_t >= 6000.0) & (full_t <= 12000.0)]))
        dth = np.degrees(th_u - ref_med)
        m6k = full_t > 6000.0
        above = m6k & (np.abs(dth) > 180.0)
        hits = np.flatnonzero(above)
        crossed = len(hits) > 0

        med3 = np.full_like(dth, np.nan)
        for j in range(1, len(dth) - 1):
            med3[j] = float(np.median(dth[j - 1:j + 2]))
        hm3 = np.flatnonzero(m6k & np.isfinite(med3) & (np.abs(med3) > 180.0))
        first_m3 = int(hm3[0]) if len(hm3) > 0 else -1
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
            ret = [int(idx) for idx in range(k0 + 1, len(above)) if (not above[idx]) and above[idx - 1]]
            reex = [int(idx) for idx in range(k0 + 1, len(above)) if above[idx] and (not above[idx - 1])]
        else:
            k0, cdir, first_3c, sign_3c, ret, reex = -1, 0, -1, 0, [], []

        dth_1500 = dth[SEG_1500:]
        e_1500 = e_p[SEG_1500:]
        a_1500 = a_p[SEG_1500:]
        pk_i = int(np.argmax(np.abs(dth_1500)))
        esc_mask = (~np.isfinite(a_1500)) | (a_1500 <= 0.0) | (a_1500 > 5.0) | (e_1500 >= 1.0)
        escaped = bool(np.any(esc_mask))
        return {
            "crossed": crossed, "raw": k0, "sign": cdir,
            "med3": first_m3, "med3_sign": sign_m3,
            "persist3": first_3c, "persist3_sign": sign_3c,
            "n_returns": len(ret), "return_edges": ret, "reexit_edges": reex,
            "peak_abs_1500_end": float(abs(dth_1500[pk_i])), "peak_edge_1500_end": int(SEG_1500 + pk_i),
            "theta_1500": float(dth[SEG_1500]), "theta_end": float(dth[-1]),
            "e_peak_1500_end": float(np.nanmax(e_1500)),
            "a_min_1500_end": float(np.nanmin(a_1500)), "a_max_1500_end": float(np.nanmax(a_1500)),
            "escaped": escaped, "stop_seg": stop_seg,
            "dth_1500": dth_1500, "offset_1500_rad": float(th_u[SEG_1500] - ref_med),
        }

    can = _sc(full_s)
    phys_post = post_s.copy()
    g = (ctypes.c_double * 4)()
    for idx in range(1, n_pts):
        st = post_s[idx]
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b, lam_b = math.hypot(dbx, dby), math.atan2(dby, dbx)
        dvx, dvy = 0.0, 0.0
        if dw10 != 0.0:
            lib.eval_harm_s16b_d(qx, qy, px, py, a_b, lam_b, 10, float(dw10), g)
            dvx += float(g[2]); dvy += float(g[3])
        if dw11 != 0.0:
            lib.eval_harm_s16b_d(qx, qy, px, py, a_b, lam_b, 11, float(dw11), g)
            dvx += float(g[2]); dvy += float(g[3])
        phys_post[idx, 3, 2] += dvx
        phys_post[idx, 3, 3] += dvy
    phys = _sc(np.concatenate([hist_s[:SEG_1300], phys_post], axis=0))
    can["phys_raw"] = phys["raw"]
    can["phys_sign"] = phys["sign"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["phys_n_returns"] = phys["n_returns"]
    can["phys_peak_abs_1500_end"] = phys["peak_abs_1500_end"]
    can["phys_peak_edge_1500_end"] = phys["peak_edge_1500_end"]
    can["phys_theta_1500"] = phys["theta_1500"]
    can["phys_theta_end"] = phys["theta_end"]
    can["phys_dth_1500"] = phys["dth_1500"]
    can["phys_offset_1500_rad"] = phys["offset_1500_rad"]
    return can


def summarize_diff_series(s_grid: np.ndarray, diff_signed: np.ndarray, is_angle: bool = True) -> Dict[str, object]:
    ad = np.abs(diff_signed)
    pk_i = int(np.argmax(ad))
    out: Dict[str, object] = {
        "init_val": float(ad[0]), "init_signed": float(diff_signed[0]),
        "end_val": float(ad[-1]), "end_signed": float(diff_signed[-1]),
        "peak_val": float(ad[pk_i]), "peak_signed": float(diff_signed[pk_i]),
        "peak_at": float(s_grid[pk_i]),
        "rms_val": float(np.sqrt(np.mean(ad ** 2))),
    }
    if is_angle:
        for thr in (1, 5, 10, 30, 90):
            hits = np.flatnonzero(ad > float(thr))
            out[f"over_{thr}"] = float(s_grid[hits[0]]) if len(hits) > 0 else -1.0
    return out


def norm_state_dist(st_a: np.ndarray, st_b: np.ndarray) -> np.ndarray:
    """Normalized 4D inertial state distance using (a0=0.3 AU, v0=sqrt(mu/a0))."""
    d = st_a - st_b
    dr2 = (d[..., 0] ** 2 + d[..., 1] ** 2) / (R_SCALE_AU ** 2)
    dv2 = (d[..., 2] ** 2 + d[..., 3] ** 2) / (V_SCALE_AU_YR ** 2)
    return np.sqrt(dr2 + dv2)


def mode_analyze(s15_cache: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_lib(force_rebuild=False)
    hist_s, hist_t, q12, q15, q_all, ref_med = load_pre1300_and_anchors()

    # 1. Verify full 400-segment bitwise replay of all 4 native controls vs Stage 15
    ctrl_rows = []
    for arm_code, (arm_name, _, _, _) in ARM_META.items():
        for n_st in (96000, 128000):
            seed_lbl = f"N{n_st // 1000}"
            z15 = np.load(S15_NEON / "data" / "b2_states" / f"b15_b2_{arm_name}_rk8_kahan_{n_st}.npz")
            z16 = np.load(STATES_DIR / f"b16_{arm_code}_{seed_lbl}_fut{n_st}.npz")
            same_e = bool(np.array_equal(z16["planet_edges"], z15["planet_edges"]))
            same_d = bool(np.array_equal(z16["planet_dense"], z15["planet_dense"]))
            same_g = (int(z16["total_guards"]) == int(z15["total_guards"]))
            assert same_e and same_d and same_g, f"Native control mismatch on {arm_code}-{seed_lbl}!"
            ctrl_rows.append({
                "arm": arm_code, "seed": seed_lbl, "fut_steps": n_st,
                "edges_401_bitwise_exact": same_e, "dense_400x256_bitwise_exact": same_d,
                "guards_exact": same_g, "max_edge_diff": float(np.max(np.abs(z16["planet_edges"] - z15["planet_edges"]))),
                "max_dense_diff": float(np.max(np.abs(z16["planet_dense"] - z15["planet_dense"]))),
            })
    pd.DataFrame(ctrl_rows).to_csv(DATA_DIR / "b_control_replay_verify.csv", index=False)
    print("[s16b:analyze] 4/4 full-replayed native controls BITWISE EXACT vs Stage 15 (401 edges + 400x256 dense)!", flush=True)

    # 2. Score all 16 paths (edges 4 clocks + 64 & 256/seg dense + common checks)
    ev_rows, dense_rows, chk_rows = [], [], []
    angles_edge: Dict[Tuple[str, str, int, str], np.ndarray] = {}
    angles_256: Dict[Tuple[str, str, int, str], np.ndarray] = {}
    states_edge: Dict[Tuple[str, str, int], np.ndarray] = {}
    states_256: Dict[Tuple[str, str, int], np.ndarray] = {}
    valid_cut: Dict[Tuple[str, str, int], int] = {}

    for arm_code, (arm_name, _, dw10, dw11) in ARM_META.items():
        for seed_lbl, prod, src_n, _ in SEEDS_ORDER:
            pe14 = load_s14_edges(prod, arm_name, src_n)
            for fut_n in (96000, 128000):
                z16 = np.load(STATES_DIR / f"b16_{arm_code}_{seed_lbl}_fut{fut_n}.npz")
                pe16 = z16["planet_edges"].astype(np.float64)
                pd16 = np.ascontiguousarray(z16["planet_dense"], dtype=np.float64)
                assert np.array_equal(pe14[-1], pe16[0]), f"1500 splice mismatch {arm_code}-{seed_lbl}-fut{fut_n}"
                pe_comb = np.concatenate([pe14, pe16[1:]], axis=0)  # 1500 included ONCE!

                sc = score_full_edges(hist_s, hist_t, q_all, pe_comb, dw10, dw11, lib)
                nc = int(z16["completed_segs"])
                stop_seg = int(z16["stop_seg"])
                n_pts = nc * 256 + 1
                q_win = np.ascontiguousarray(q15[:nc + 1].reshape(-1, 12), dtype=np.float64)
                th_c = np.empty(n_pts, dtype=np.float64)
                th_p = np.empty(n_pts, dtype=np.float64)
                ec = np.empty(n_pts, dtype=np.float64)
                ac = np.empty(n_pts, dtype=np.float64)
                ep = np.empty(n_pts, dtype=np.float64)
                ap = np.empty(n_pts, dtype=np.float64)
                chk = np.empty(n_pts, dtype=np.int32)
                rc = lib.eval_dense_obs_s16b(
                    str(s15_cache.resolve()).encode("utf-8"),
                    1500, nc, 256,
                    q_win.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    pe16[0].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    pd16.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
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
                seg256 = 1500.0 + np.arange(n_pts, dtype=np.float64) / 256.0
                dth_c256 = unwrap_from_offset(th_c, sc["offset_1500_rad"])
                dth_p256 = unwrap_from_offset(th_p, sc["phys_offset_1500_rad"])
                wind_c = float(np.max(np.abs(dth_c256[::256] - sc["dth_1500"])))
                wind_p = float(np.max(np.abs(dth_p256[::256] - sc["phys_dth_1500"])))
                assert wind_c < 1e-9 and wind_p < 1e-9

                p_full256 = np.empty((n_pts, 4), dtype=np.float64)
                p_full256[0] = pe16[0]
                p_full256[1:] = pd16.reshape(-1, 4)

                angles_edge[(arm_code, seed_lbl, fut_n, "canonical")] = sc["dth_1500"]
                angles_edge[(arm_code, seed_lbl, fut_n, "velocity")] = sc["phys_dth_1500"]
                angles_256[(arm_code, seed_lbl, fut_n, "canonical")] = dth_c256
                angles_256[(arm_code, seed_lbl, fut_n, "velocity")] = dth_p256
                states_edge[(arm_code, seed_lbl, fut_n)] = pe16
                states_256[(arm_code, seed_lbl, fut_n)] = p_full256

                viol_idx = np.flatnonzero(chk != 0)
                n_viol = len(viol_idx)
                first_v_pos = float(seg256[viol_idx[0]]) if n_viol > 0 else -1.0
                last_valid = int(math.floor(first_v_pos)) if n_viol > 0 else stop_seg
                if n_viol > 0 and abs(first_v_pos - round(first_v_pos)) < 1e-12:
                    last_valid = int(round(first_v_pos)) - 1
                vcut = min(stop_seg, last_valid)
                valid_cut[(arm_code, seed_lbl, fut_n)] = vcut

                chk_rows.append({
                    "arm": arm_code, "seed": seed_lbl, "producer": prod, "src_steps": src_n, "fut_steps": fut_n,
                    "is_native_control": (prod == "N" and src_n == fut_n),
                    "stop_seg": stop_seg, "internal_guards": int(z16["total_guards"]),
                    "internal_guard_reason": str(z16["guard_reason_str"]), "timeout": bool(z16["timeout"]),
                    "escaped": sc["escaped"], "common_violations": n_viol,
                    "first_viol_pos": first_v_pos,
                    "first_viol_reason": decode_common_flags(int(chk[viol_idx[0]])) if n_viol > 0 else "ok",
                    "valid_cutoff_edge": vcut,
                    "e_max_256": float(np.nanmax(ec)), "a_min_256": float(np.nanmin(ac)), "a_max_256": float(np.nanmax(ac)),
                    "winding_err_can_deg": wind_c, "winding_err_vel_deg": wind_p,
                })

                for obs, th_raw, off0 in (("canonical", th_c, sc["offset_1500_rad"]), ("velocity", th_p, sc["phys_offset_1500_rad"])):
                    for rate in (64, 256):
                        st = 256 // rate
                        s_sub = seg256[::st]
                        y_sub = unwrap_from_offset(th_raw[::st], off0)
                        ab = np.abs(y_sub) > 180.0
                        hits = np.flatnonzero(ab)
                        pk_i = int(np.argmax(np.abs(y_sub)))
                        n_ret = int(sum(1 for k in range(int(hits[0]) + 1, len(ab)) if (not ab[k]) and ab[k - 1])) if len(hits) else 0
                        dense_rows.append({
                            "arm": arm_code, "seed": seed_lbl, "fut_steps": fut_n, "obs": obs, "rate": rate,
                            "crossed_1500_1900": len(hits) > 0,
                            "first_pos": float(s_sub[hits[0]]) if len(hits) else -1.0,
                            "sign": (1 if y_sub[hits[0]] > 0 else -1) if len(hits) else 0,
                            "n_returns": n_ret,
                            "peak_abs_deg": float(abs(y_sub[pk_i])), "peak_at": float(s_sub[pk_i]),
                            "end_deg": float(y_sub[-1]),
                        })

                ev_rows.append({
                    "arm": arm_code, "seed": seed_lbl, "producer": prod, "src_steps": src_n, "fut_steps": fut_n,
                    "is_native_control": (prod == "N" and src_n == fut_n),
                    "stop_seg": stop_seg, "valid_cutoff_raw": vcut, "valid_cutoff_med3": vcut - 1, "valid_cutoff_persist3": vcut - 2,
                    "total_steps": int(z16["total_steps"]), "wall_sec": float(z16["wall_sec"]),
                    "guards": int(z16["total_guards"]), "common_violations": n_viol, "escaped": sc["escaped"],
                    "crossed": sc["crossed"], "raw": sc["raw"], "sign": sc["sign"],
                    "med3": sc["med3"], "persist3": sc["persist3"], "phys_raw": sc["phys_raw"],
                    "n_returns": sc["n_returns"], "phys_n_returns": sc["phys_n_returns"],
                    "edge_peak_abs_1500_end": sc["peak_abs_1500_end"], "edge_peak_at": sc["peak_edge_1500_end"],
                    "phys_edge_peak_abs_1500_end": sc["phys_peak_abs_1500_end"], "phys_edge_peak_at": sc["phys_peak_edge_1500_end"],
                    "theta_1500": sc["theta_1500"], "theta_1900": sc["theta_end"],
                    "phys_theta_1500": sc["phys_theta_1500"], "phys_theta_1900": sc["phys_theta_end"],
                    "e_peak_edges": sc["e_peak_1500_end"], "e_peak_256": float(np.nanmax(ec)),
                    "a_min_256": float(np.nanmin(ac)), "a_max_256": float(np.nanmax(ac)),
                })

    df_ev = pd.DataFrame(ev_rows)
    df_ev.to_csv(DATA_DIR / "b_events.csv", index=False)
    pd.DataFrame(dense_rows).to_csv(DATA_DIR / "b_dense_diagnostics.csv", index=False)
    pd.DataFrame(chk_rows).to_csv(DATA_DIR / "b_common_checks.csv", index=False)

    # Save compact edge trajectories (1500..1900) for all 16 paths
    common_edges = min(len(angles_edge[(a, s, f, "canonical")]) for a in ("Y", "D") for s, _, _, _ in SEEDS_ORDER for f in (96000, 128000))
    tr_dict = {"edge": np.arange(1500, 1500 + common_edges), "time_yr": np.arange(1500, 1500 + common_edges) * H_SEG}
    for arm_code in ("Y", "D"):
        for seed_lbl, _, _, _ in SEEDS_ORDER:
            for fut_n in (96000, 128000):
                tr_dict[f"{arm_code}_{seed_lbl}_fut{fut_n//1000}k_can"] = angles_edge[(arm_code, seed_lbl, fut_n, "canonical")][:common_edges]
    pd.DataFrame(tr_dict).to_csv(DATA_DIR / "b_edge_trajectories.csv", index=False)

    # 3. Complete 2x2 Factorial Attribution Matrix (pointwise BEFORE taking peaks!)
    # Fix (arm, origin_code, cont_code=N):
    #   a = (hist 96, fut 96), b = (hist 96, fut 128), c = (hist 128, fut 96), d = (hist 128, fut 128)
    attr_rows = []
    win100_rows = []
    decomp_rows = []
    edges_grid = np.arange(1500, 1500 + common_edges, dtype=np.float64)
    common_256 = (common_edges - 1) * 256 + 1
    seg256_grid = 1500.0 + np.arange(common_256, dtype=np.float64) / 256.0

    for arm_code in ("Y", "D"):
        for orig in ("C", "N"):
            s96, s128 = f"{orig}96", f"{orig}128"
            for rate_lbl, s_g, amap, smap, n_lim in (
                ("1_edge", edges_grid, angles_edge, states_edge, common_edges),
                ("256_dense", seg256_grid, angles_256, states_256, common_256),
            ):
                for obs in ("canonical", "velocity"):
                    a = amap[(arm_code, s96,  96000,  obs)][:n_lim]
                    b = amap[(arm_code, s96,  128000, obs)][:n_lim]
                    c = amap[(arm_code, s128, 96000,  obs)][:n_lim]
                    d = amap[(arm_code, s128, 128000, obs)][:n_lim]
                    contrasts = [
                        ("b-a", "future_grid_at_hist96", b - a),
                        ("d-c", "future_grid_at_hist128", d - c),
                        ("c-a", "hist_start_at_fut96", c - a),
                        ("d-b", "hist_start_at_fut128", d - b),
                        ("I=d-c-b+a", "interaction", d - c - b + a),
                        ("d-a", "diagonal_total", d - a),
                    ]
                    for cname, role, diff_arr in contrasts:
                        st_s = summarize_diff_series(s_g, diff_arr, is_angle=True)
                        attr_rows.append({
                            "arm": arm_code, "origin": orig, "cont_code": "N", "rate": rate_lbl, "obs": obs,
                            "contrast": cname, "role": role, **st_s,
                        })
                        for w0 in (1500, 1600, 1700, 1800):
                            w1 = w0 + 100
                            mw = (s_g >= w0) & (s_g <= w1)
                            ws = summarize_diff_series(s_g[mw], diff_arr[mw], is_angle=True)
                            win100_rows.append({
                                "arm": arm_code, "origin": orig, "rate": rate_lbl, "obs": obs,
                                "contrast": cname, "window": f"{w0}-{w1}", **ws,
                            })
                    # Decomposition paths of diagonal d-a:
                    # Path 1: d-a = (b-a) + (d-b); Path 2: d-a = (c-a) + (d-c)
                    ba, db, ca, dc_arr, da = b - a, d - b, c - a, d - c, d - a
                    p1_max_sum = float(np.max(np.abs(ba)) + np.max(np.abs(db)))
                    p2_max_sum = float(np.max(np.abs(ca)) + np.max(np.abs(dc_arr)))
                    da_pk = float(np.max(np.abs(da)))
                    pk_da_i = int(np.argmax(np.abs(da)))
                    # Check at peak of |d-a| and at endpoint 1900 whether components reinforce (same sign) or cancel (opposite sign)
                    decomp_rows.append({
                        "arm": arm_code, "origin": orig, "rate": rate_lbl, "obs": obs,
                        "peak_abs_da": da_pk, "peak_da_at": float(s_g[pk_da_i]),
                        "path1_ba_at_da_pk": float(ba[pk_da_i]), "path1_db_at_da_pk": float(db[pk_da_i]),
                        "path1_same_sign_at_pk": bool(ba[pk_da_i] * db[pk_da_i] > 0.0),
                        "path2_ca_at_da_pk": float(ca[pk_da_i]), "path2_dc_at_da_pk": float(dc_arr[pk_da_i]),
                        "path2_same_sign_at_pk": bool(ca[pk_da_i] * dc_arr[pk_da_i] > 0.0),
                        "path1_ba_at_1900": float(ba[-1]), "path1_db_at_1900": float(db[-1]), "da_at_1900": float(da[-1]),
                        "path1_same_sign_at_1900": bool(ba[-1] * db[-1] > 0.0),
                        "path2_ca_at_1900": float(ca[-1]), "path2_dc_at_1900": float(dc_arr[-1]),
                        "path2_same_sign_at_1900": bool(ca[-1] * dc_arr[-1] > 0.0),
                        "peak_ratio_da_over_sum_p1": da_pk / p1_max_sum if p1_max_sum > 0 else float("nan"),
                        "peak_ratio_da_over_sum_p2": da_pk / p2_max_sum if p2_max_sum > 0 else float("nan"),
                        "peak_I_abs": float(np.max(np.abs(d - c - b + a))),
                        "diff_of_separate_peaks_dc_minus_ba": float(np.max(np.abs(dc_arr)) - np.max(np.abs(ba))),
                    })

                # Normalized 4D state distance for all 5 pairs (b-a, d-c, c-a, d-b, d-a)
                sa = smap[(arm_code, s96,  96000)][:n_lim]
                sb = smap[(arm_code, s96,  128000)][:n_lim]
                sc_s = smap[(arm_code, s128, 96000)][:n_lim]
                sd = smap[(arm_code, s128, 128000)][:n_lim]
                for cname, role, dist_arr in (
                    ("b-a", "future_grid_at_hist96", norm_state_dist(sb, sa)),
                    ("d-c", "future_grid_at_hist128", norm_state_dist(sd, sc_s)),
                    ("c-a", "hist_start_at_fut96", norm_state_dist(sc_s, sa)),
                    ("d-b", "hist_start_at_fut128", norm_state_dist(sd, sb)),
                    ("d-a", "diagonal_total", norm_state_dist(sd, sa)),
                ):
                    st_d = summarize_diff_series(s_g, dist_arr, is_angle=False)
                    attr_rows.append({
                        "arm": arm_code, "origin": orig, "cont_code": "N", "rate": rate_lbl, "obs": "norm_state_dist",
                        "contrast": cname, "role": role, **st_d,
                    })

    # 4. Origin-program swaps (C vs N at fixed arm, historical steps, and future steps)
    swap_rows = []
    for arm_code in ("Y", "D"):
        for src_n in (96000, 128000):
            sC, sN = f"C{src_n // 1000}", f"N{src_n // 1000}"
            for fut_n in (96000, 128000):
                for rate_lbl, s_g, amap, smap, n_lim in (
                    ("1_edge", edges_grid, angles_edge, states_edge, common_edges),
                    ("256_dense", seg256_grid, angles_256, states_256, common_256),
                ):
                    for obs in ("canonical", "velocity"):
                        diff_cn = amap[(arm_code, sN, fut_n, obs)][:n_lim] - amap[(arm_code, sC, fut_n, obs)][:n_lim]
                        st_s = summarize_diff_series(s_g, diff_cn, is_angle=True)
                        swap_rows.append({
                            "arm": arm_code, "hist_steps": src_n, "fut_steps": fut_n, "cont_code": "N",
                            "rate": rate_lbl, "obs": obs, "pair": f"{sN}-{sC}", **st_s,
                        })
                    dn_cn = norm_state_dist(smap[(arm_code, sN, fut_n)][:n_lim], smap[(arm_code, sC, fut_n)][:n_lim])
                    st_dn = summarize_diff_series(s_g, dn_cn, is_angle=False)
                    swap_rows.append({
                        "arm": arm_code, "hist_steps": src_n, "fut_steps": fut_n, "cont_code": "N",
                        "rate": rate_lbl, "obs": "norm_state_dist", "pair": f"{sN}-{sC}", **st_dn,
                    })

    df_attr = pd.DataFrame(attr_rows)
    df_attr.to_csv(DATA_DIR / "b_attribution_summary.csv", index=False)
    pd.DataFrame(win100_rows).to_csv(DATA_DIR / "b_attribution_windows100.csv", index=False)
    pd.DataFrame(decomp_rows).to_csv(DATA_DIR / "b_decomposition_paths.csv", index=False)
    df_sw = pd.DataFrame(swap_rows)
    df_sw.to_csv(DATA_DIR / "b_origin_swaps.csv", index=False)

    print("\n=== [s16b:analyze] 16 Crossed Paths Summary ===")
    print(df_ev[["arm", "seed", "fut_steps", "stop_seg", "guards", "common_violations", "crossed", "edge_peak_abs_1500_end", "theta_1900", "e_peak_256"]].to_string(index=False))
    print("\n=== [s16b:analyze] 2x2 Factorial Attribution (1_edge, canonical) ===")
    print(df_attr[(df_attr["rate"] == "1_edge") & (df_attr["obs"] == "canonical")][
        ["arm", "origin", "contrast", "init_val", "end_val", "peak_val", "peak_at", "rms_val", "over_1", "over_10", "over_30"]
    ].to_string(index=False))
    print("\n=== [s16b:analyze] Origin-Program Swaps (N - C, 1_edge, canonical) ===")
    print(df_sw[(df_sw["rate"] == "1_edge") & (df_sw["obs"] == "canonical")][
        ["arm", "hist_steps", "fut_steps", "init_val", "end_val", "peak_val", "peak_at", "rms_val", "over_1", "over_10", "over_30"]
    ].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 16 Part B (Neon Independent) 16-Path Crossed Continuation Driver")
    parser.add_argument(
        "--mode",
        choices=["check", "wave_y96", "wave_y128", "wave_d96", "wave_d128_1", "wave_d128_2", "analyze"],
        required=True,
    )
    parser.add_argument("--s12-cache", type=Path, default=S12_CACHE)
    parser.add_argument("--s15-cache", type=Path, default=S15_CACHE)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.mode == "check":
        mode_check(args.s12_cache, args.s15_cache)
    elif args.mode.startswith("wave_"):
        run_wave(args.mode, args.s15_cache, args.workers)
    elif args.mode == "analyze":
        mode_analyze(args.s15_cache)


if __name__ == "__main__":
    main()
