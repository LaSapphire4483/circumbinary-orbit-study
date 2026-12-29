#!/usr/bin/env python3
"""
Round 05 Stage 18 Part B (Neon Independent) — Controlled Semimajor-Axis Slope & Tangential-Direction
Experiments at Edge 1720 (224 new Phase B trajectories + 40 explicitly reused Phase A trajectories
= 264 total paths, 591,360,000 steps; Arm Y only).

Modes:
  wave_96k  : Run 112 new Phase B paths at 96k/seg (20 segs each, 215,040,000 steps).
  wave_128k : Run 112 new Phase B paths at 128k/seg (20 segs each, 286,720,000 steps).
  analyze   : Verify all 264 paths (explicitly flagging the 40 reused Phase A paths by id),
              run C-level common checks across all 264 x 5,121 samples, check baseline historical
              +-180 deg uncrossed status, compute all observables (R, G, r/p components, a_p,
              shortest & unwrapped lambda_p, e vector, canonical & velocity angles, 256/seg window RMS,
              21-edge inclusive & 20-edge right RMS), test Q1 (linear superposition & sign flip),
              Q2 (C128/N96 slope-swap ordering reversal & within-center ratios), Q3 (tangential
              direction independence turn/direct & turn0/flat, exact pure Kepler control on all
              132 states / 64 pairs, and comparison with Stage 17 Neon 4-axis M).
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import ctypes
from decimal import Decimal as Dec, localcontext
import json
import math
import platform
import struct
import subprocess
import sys
import time
from datetime import datetime, timezone, timedelta
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
S18_SHARED = REPO_ROOT / "round-05" / "stage-18" / "shared"
S18_NEON = REPO_ROOT / "round-05" / "stage-18" / "neon"
DATA_DIR = S18_NEON / "data"
STATES_DIR = DATA_DIR / "states"

S17_NEON = REPO_ROOT / "round-05" / "stage-17" / "neon"
S17_SHARED = REPO_ROOT / "round-05" / "stage-17" / "shared"
S15_SHARED = REPO_ROOT / "round-05" / "stage-15" / "shared"

C_SRC = S18_NEON / "src" / "rk8_s18.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s18"
)
SCRATCH_SO = SCRATCH_DIR / "librk8_s18.so"
S15_CACHE = Path("/tmp/s15_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
R_SCALE = 0.3
V_SCALE = 2.0 * math.pi / math.sqrt(R_SCALE)
SCALE_VEC = np.array([R_SCALE, R_SCALE, V_SCALE, V_SCALE], dtype=np.float64)
DW10_Y = 0.0
DW11_Y = -1.0
DENSE_PER_SEG = 256
ALL_DIRS = ["direct", "flat", "flip", "swap", "swaprev", "normal", "turn0", "turn"]
CENTER_META = [(0, "C128", "C"), (1, "C128", "N"), (2, "N96", "C"), (3, "N96", "N")]


def perth_now_iso() -> str:
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def decode_guard_reason(mask: int) -> str:
    if mask == 0:
        return "none"
    parts = []
    if mask & 1: parts.append("nonfinite")
    if mask & 2: parts.append("inv_a_le_0.2")
    if mask & 4: parts.append("u_ge_0.25")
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
    lib.run_cont_rk8_s18.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_cont_rk8_s18.restype = ctypes.c_int
    lib.eval_dense_obs_s18.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    lib.eval_dense_obs_s18.restype = ctypes.c_int
    return lib


def read_state_bin(offset: int) -> np.ndarray:
    raw = (S18_SHARED / "states.bin").read_bytes()
    return np.array(struct.unpack_from("<4d", raw, int(offset)), dtype=np.float64)


def _worker_rk8(job: Dict) -> Dict:
    jid = job["id"]
    n = int(job["n"])
    yp0 = np.ascontiguousarray(read_state_bin(int(job["offset"])), dtype=np.float64)
    lib = ensure_lib(force_rebuild=False)
    n_segs = 20
    out_e = np.zeros((n_segs + 1, 4), dtype=np.float64)
    out_d = np.zeros((n_segs, DENSE_PER_SEG, 4), dtype=np.float64)
    sg = np.zeros(n_segs, dtype=np.int64)
    sr = np.zeros(n_segs, dtype=np.int32)
    ss = np.zeros(n_segs, dtype=np.int64)
    comp = ctypes.c_int32(0)
    tg = ctypes.c_int64(0)
    gr = ctypes.c_int32(0)
    ts = ctypes.c_int64(0)

    t0 = time.perf_counter()
    rc = lib.run_cont_rk8_s18(
        str(S15_CACHE).encode("utf-8"),
        yp0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        1720, n_segs, n, DW10_Y, DW11_Y, DENSE_PER_SEG,
        out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"rk8_s18 failed rc={rc} on {jid}")

    STATES_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        STATES_DIR / f"{jid}.npz",
        job_id=jid, phase=job["phase"], center=np.int64(int(job["center"])),
        seed=job["seed"], source=job["source"], direction=job["direction"],
        power=np.int64(int(job["power"])), sign=np.int64(int(job["sign"])),
        offset=np.int64(int(job["offset"])), steps_per_seg=np.int64(n),
        start_seg=np.int64(1720), stop_seg=np.int64(1740),
        planet_edges=out_e, planet_dense=out_d,
        seg_guards=sg, seg_reasons=sr, seg_steps=ss,
        completed_segs=np.int64(comp.value),
        total_guards=np.int64(tg.value),
        guard_reason=np.int64(gr.value),
        guard_reason_str=decode_guard_reason(int(gr.value)),
        total_steps=np.int64(ts.value),
        timeout=np.bool_(False), wall_sec=np.float64(dt),
    )
    return {
        "job_id": jid, "phase": job["phase"], "direction": job["direction"], "n": n,
        "completed_segs": int(comp.value), "total_guards": int(tg.value),
        "guard_reason": decode_guard_reason(int(gr.value)),
        "total_steps": int(ts.value), "wall_sec": dt,
    }


def run_wave(wave: str, max_workers: int = 4) -> None:
    plan = list(csv.DictReader(open(S18_SHARED / "plan.csv")))
    grid = 96000 if wave == "wave_96k" else 128000
    jobs = [j for j in plan if j["phase"] == "B" and int(j["n"]) == grid]
    assert len(jobs) == 112
    ensure_lib(force_rebuild=False)
    t0 = time.perf_counter()
    rows = []
    with cf.ProcessPoolExecutor(max_workers=max_workers) as ex:
        for idx, res in enumerate(ex.map(_worker_rk8, jobs), 1):
            rows.append(res)
            if idx % 16 == 0 or idx == len(jobs):
                print(f"[{wave}] {idx}/{len(jobs)} done ({res['job_id']}: guards={res['total_guards']}, {res['wall_sec']:.2f}s)", flush=True)
    wall = time.perf_counter() - t0
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(DATA_DIR / f"b_runlog_{wave}.csv", index=False)
    print(f"Wave {wave} finished ({len(rows)} jobs) in {wall:.2f} s")


def exact_a_decimal(x: np.ndarray, star1720: np.ndarray) -> float:
    with localcontext() as ctx:
        ctx.prec = 64
        p, q, w, z = [Dec(float(v)) - (Dec(float(a)) + Dec(float(b))) / 2 for v, a, b in zip(x, *star1720)]
        pi = Dec("3.1415926535897932384626433832795028841971693993751058209749445923")
        return float(Dec(1) / (2 / (p * p + q * q).sqrt() - (w * w + z * z) / (4 * pi * pi)))


def shortest_angle_deg(a_rad: np.ndarray, b_rad: np.ndarray) -> np.ndarray:
    d = a_rad - b_rad
    return np.degrees(np.arctan2(np.sin(d), np.cos(d)))


def elems_at_edges(q_bg: np.ndarray, yp: np.ndarray) -> Dict[str, np.ndarray]:
    bc = 0.5 * (q_bg[:, 0, :] + q_bg[:, 1, :])
    rp = yp[:, :2] - bc[:, :2]
    vp = yp[:, 2:] - bc[:, 2:]
    r = np.hypot(rp[:, 0], rp[:, 1])
    v2 = vp[:, 0] ** 2 + vp[:, 1] ** 2
    inv_a = 2.0 / r - v2 / G_ASTRO
    a_p = 1.0 / inv_a
    h_p = rp[:, 0] * vp[:, 1] - rp[:, 1] * vp[:, 0]
    ex = (vp[:, 1] * h_p) / G_ASTRO - rp[:, 0] / r
    ey = -(vp[:, 0] * h_p) / G_ASTRO - rp[:, 1] / r
    e_p = np.hypot(ex, ey)
    eta = np.sqrt(np.maximum(1.0 - ex ** 2 - ey ** 2, 0.0))
    beta = 1.0 / (1.0 + eta)
    Se = (rp[:, 0] * vp[:, 0] + rp[:, 1] * vp[:, 1]) / np.sqrt(G_ASTRO * a_p)
    lam_p = np.arctan2(
        rp[:, 1] * inv_a + ey + beta * Se * ex,
        rp[:, 0] * inv_a + ex - beta * Se * ey,
    ) - Se
    return {"a": a_p, "ex": ex, "ey": ey, "e": e_p, "lam_p": lam_p}


def kepler_propagate_2body(q0: np.ndarray, p0: np.ndarray, dt: float, mu: float = G_ASTRO) -> Tuple[np.ndarray, np.ndarray]:
    r0 = math.hypot(q0[0], q0[1])
    v02 = p0[0] * p0[0] + p0[1] * p0[1]
    inv_a = 2.0 / r0 - v02 / mu
    a = 1.0 / inv_a
    n = math.sqrt(mu * inv_a * inv_a * inv_a)
    u0 = (q0[0] * p0[0] + q0[1] * p0[1]) / math.sqrt(mu * a)
    c0 = 1.0 - r0 * inv_a
    dM = n * dt
    dM_mod = math.atan2(math.sin(dM), math.cos(dM))
    if dM_mod < 0.0:
        dM_mod += 2.0 * math.pi
    dE = dM_mod
    for _ in range(30):
        sE = math.sin(dE)
        cE = math.cos(dE)
        F = dE - c0 * sE + u0 * (1.0 - cE) - dM_mod
        Fp = 1.0 - c0 * cE + u0 * sE
        step = F / Fp
        dE -= step
        if abs(step) < 1e-15:
            break
    sE = math.sin(dE)
    cE = math.cos(dE)
    r = a * (1.0 - c0 * cE + u0 * sE)
    f = 1.0 - (a / r0) * (1.0 - cE)
    g = (dM_mod - (dE - sE)) / n
    fdot = -math.sqrt(mu * a) * sE / (r * r0)
    gdot = 1.0 - (a / r) * (1.0 - cE)
    return f * q0 + g * p0, fdot * q0 + gdot * p0


def classify_ratio(val: float) -> str:
    if not math.isfinite(val):
        return "unresolved"
    if val >= 2.0:
        return "ge_2x"
    if val <= 0.5:
        return "le_0p5x_reversed"
    if 0.8 <= val <= 1.25:
        return "close_0p8_1p25"
    return "intermediate"


def mode_analyze() -> None:
    lib = ensure_lib(force_rebuild=False)
    plan = list(csv.DictReader(open(S18_SHARED / "plan.csv")))
    centers_df = pd.read_csv(S18_SHARED / "centers.csv")
    pairs_df = pd.read_csv(S18_SHARED / "pairs.csv")
    assert len(plan) == 264 and len(pairs_df) == 64

    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    q15_20 = a15[220 * 65 : 241 * 65 : 65, :, :, 0].copy()  # 1720..1740 (21, 3, 4)
    q_sub_flat = np.ascontiguousarray(q15_20.reshape(-1, 12), dtype=np.float64)
    star1720 = q15_20[0, :2, :]
    bc1720 = star1720.mean(axis=0)

    # 1. Verify all 264 trajectories exist, record provenance (40 reused from A + 224 new in B), run C common checks
    n_pts = 20 * DENSE_PER_SEG + 1
    chk_rows = []
    edge_obs_cache: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}  # id -> (th_can_edge_rad, th_phys_edge_rad)
    state_cache: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}

    for j in plan:
        jid = j["id"]
        p = STATES_DIR / f"{jid}.npz"
        assert p.exists(), f"Missing trajectory {jid}"
        d = np.load(p, allow_pickle=False)
        edges = d["planet_edges"].astype(np.float64)
        dense = d["planet_dense"].astype(np.float64)
        comp = int(d["completed_segs"])
        tg = int(d["total_guards"])
        assert comp == 20 and tg == 0 and not bool(d["timeout"])
        state_cache[jid] = (edges, dense)

        th_c = np.zeros(n_pts); th_p = np.zeros(n_pts)
        e_c = np.zeros(n_pts); a_c = np.zeros(n_pts)
        e_p = np.zeros(n_pts); a_p = np.zeros(n_pts)
        flags = np.zeros(n_pts, dtype=np.int32)
        rc = lib.eval_dense_obs_s18(
            str(S15_CACHE).encode("utf-8"), 1720, 20, DENSE_PER_SEG,
            q_sub_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(edges[0]).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(dense).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            DW10_Y, DW11_Y,
            th_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            th_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            e_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            e_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            flags.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        assert rc == 0
        e_idx = np.arange(0, n_pts, DENSE_PER_SEG)
        edge_obs_cache[jid] = (th_c[e_idx].copy(), th_p[e_idx].copy())
        chk_rows.append({
            "job_id": jid, "phase": j["phase"],
            "reused_from_phase_A": bool(j["phase"] == "A"),
            "center": int(j["center"]), "seed": j["seed"], "source": j["source"],
            "direction": j["direction"], "power": int(j["power"]), "sign": int(j["sign"]),
            "n": int(j["n"]), "completed_segs": comp, "total_guards": tg,
            "n_samples": n_pts, "n_common_violations": int(np.sum(flags != 0)),
            "min_a_can": float(np.min(a_c)), "max_a_can": float(np.max(a_c)),
            "max_e_can": float(np.max(e_c)), "max_e_phys": float(np.max(e_p)),
        })
    df_chk = pd.DataFrame(chk_rows)
    df_chk.to_csv(DATA_DIR / "b_common_checks_264paths.csv", index=False)
    assert int(df_chk["n_common_violations"].sum()) == 0

    # 2. Load Stage 17 Neon 4-axis M(1740) for Q3 comparison
    s17_M_map: Dict[Tuple[str, str, int, int], np.ndarray] = {}
    for _, seed, src in CENTER_META:
        for n in (96000, 128000):
            for power in (8, 7):
                eps_str = f"1e-0{power}"
                M = np.zeros((4, 4), dtype=np.float64)
                for ax_i, ax in enumerate(["x", "y", "px", "py"]):
                    ep17 = np.load(S17_NEON / "data" / "b2_states" / f"{seed}_1720_{src}_{ax}_{eps_str}_p_{n}.npz", allow_pickle=False)["planet_edges"]
                    em17 = np.load(S17_NEON / "data" / "b2_states" / f"{seed}_1720_{src}_{ax}_{eps_str}_m_{n}.npz", allow_pickle=False)["planet_edges"]
                    dz_in = float((ep17[0, ax_i] - em17[0, ax_i]) / SCALE_VEC[ax_i])
                    M[:, ax_i] = ((ep17[-1] - em17[-1]) / SCALE_VEC) / dz_in
                s17_M_map[(seed, src, n, power)] = M

    # 3. Initial pair checks + main B pair metrics (128 cells: 4 centers x 8 dirs x 2 grids x 2 powers)
    starts17 = np.frombuffer((S17_SHARED / "starts.bin").read_bytes(), dtype="<f8").reshape(8, 4)[:4]
    delta_map = {
        "C128": (starts17[0] - starts17[1]) / SCALE_VEC,
        "N96": (starts17[2] - starts17[3]) / SCALE_VEC,
    }

    init_check_rows = []
    pair_1740_rows = []
    pair_edge_rows = []
    R_vec_map: Dict[Tuple[int, str, int, int], np.ndarray] = {}
    G_1740_map: Dict[Tuple[int, str, int, int], float] = {}
    G_rms256_map: Dict[Tuple[int, str, int, int], float] = {}
    unit_dir_map: Dict[Tuple[int, str], np.ndarray] = {}

    for _, pr in pairs_df.iterrows():
        c_idx = int(pr["center"])
        seed, src = pr["seed"], pr["source"]
        direction = pr["direction"]
        power = int(pr["power"])
        eps = 10.0 ** (-power)
        u_target = np.array([float.fromhex(pr[f"v_{k}"]) for k in ("x", "y", "px", "py")], dtype=np.float64)
        unit_dir_map[(c_idx, direction)] = u_target

        # Independent initial check on states.bin
        ym0 = read_state_bin(int(pr["minus"]))
        yp0 = read_state_bin(int(pr["plus"]))
        dz0 = (yp0 - ym0) / SCALE_VEC
        h = float(np.linalg.norm(dz0))
        ang_err = float(np.linalg.norm(dz0 / h - u_target))
        da_exact = exact_a_decimal(yp0, star1720) - exact_a_decimal(ym0, star1720)
        targ_da = float(pr["target_da_per_step"]) * h
        init_check_rows.append({
            "center": c_idx, "seed": seed, "source": src, "direction": direction, "power": power,
            "h_actual": h, "angle_error_norm": ang_err,
            "target_da_per_step": float(pr["target_da_per_step"]),
            "actual_da_exact": da_exact,
            "target_da_linear": targ_da,
            "abs_da_residual": abs(da_exact - targ_da),
            "actual_da_per_step": da_exact / h,
            "abs_slope_residual": abs(da_exact / h - float(pr["target_da_per_step"])),
        })

        for n in (96000, 128000):
            base_e, base_d = state_cache[f"{seed}_{src}_base_0_0_{n}"]
            em, dm_ = state_cache[f"{seed}_{src}_{direction}_{power}_-1_{n}"]
            ep, dp_ = state_cache[f"{seed}_{src}_{direction}_{power}_1_{n}"]
            assert np.array_equal(em[0], ym0) and np.array_equal(ep[0], yp0)

            th_cm, th_pm = edge_obs_cache[f"{seed}_{src}_{direction}_{power}_-1_{n}"]
            th_cp, th_pp = edge_obs_cache[f"{seed}_{src}_{direction}_{power}_1_{n}"]
            elem_m = elems_at_edges(q15_20, em)
            elem_p = elems_at_edges(q15_20, ep)

            # Edge-by-edge R(t), G(t)
            dz_e = (ep - em) / SCALE_VEC
            R_e = dz_e / h
            G_e = np.linalg.norm(R_e, axis=1)
            Gr_e = np.hypot(R_e[:, 0], R_e[:, 1])
            Gp_e = np.hypot(R_e[:, 2], R_e[:, 3])
            sig_e = np.linalg.norm(dz_e, axis=1)
            mid_e = np.linalg.norm((0.5 * (ep + em) - base_e) / SCALE_VEC, axis=1) / (0.5 * sig_e)

            # 256/seg right-endpoint window RMS (5120 points, left boundary omitted)
            R_d = ((dp_ - dm_).reshape(-1, 4) / SCALE_VEC) / h
            G_rms_256 = float(np.sqrt(np.mean(np.sum(R_d ** 2, axis=1))))
            Gr_rms_256 = float(np.sqrt(np.mean(R_d[:, 0] ** 2 + R_d[:, 1] ** 2)))
            Gp_rms_256 = float(np.sqrt(np.mean(R_d[:, 2] ** 2 + R_d[:, 3] ** 2)))
            G_rms_edge_incl21 = float(np.sqrt(np.mean(G_e ** 2)))
            G_rms_edge_right20 = float(np.sqrt(np.mean(G_e[1:] ** 2)))

            for s in range(21):
                pair_edge_rows.append({
                    "center": c_idx, "seed": seed, "source": src, "direction": direction,
                    "n": n, "power": power, "edge": 1720 + s,
                    "G": float(G_e[s]), "G_r": float(Gr_e[s]), "G_p": float(Gp_e[s]),
                    "mid_ratio": float(mid_e[s]), "signal": float(sig_e[s]),
                })

            # 1740 observables (signed diffs & normalized rates)
            R_end = R_e[-1]
            G_end = float(G_e[-1])
            R_vec_map[(c_idx, direction, n, power)] = R_end.copy()
            G_1740_map[(c_idx, direction, n, power)] = G_end
            G_rms256_map[(c_idx, direction, n, power)] = G_rms_256

            d_phys_end = ep[-1] - em[-1]
            dr_au = float(math.hypot(d_phys_end[0], d_phys_end[1]))
            dp_auyr = float(math.hypot(d_phys_end[2], d_phys_end[3]))
            da_1740 = float(elem_p["a"][-1] - elem_m["a"][-1])
            de_vec_1740 = float(math.hypot(elem_p["ex"][-1] - elem_m["ex"][-1], elem_p["ey"][-1] - elem_m["ey"][-1]))
            dlam_short_1740 = float(shortest_angle_deg(elem_p["lam_p"][-1:], elem_m["lam_p"][-1:])[0])
            dth_can_1740 = float(shortest_angle_deg(th_cp[-1:], th_cm[-1:])[0])
            dth_phys_1740 = float(shortest_angle_deg(th_pp[-1:], th_pm[-1:])[0])

            # Stage 17 4-axis M prediction comparison
            M17 = s17_M_map[(seed, src, n, power)]
            R_M = M17 @ u_target
            G_M = float(np.linalg.norm(R_M))
            rel_M_vs_obs = float(np.linalg.norm(R_M - R_end) / G_end)

            # Direct-only actual Delta reconstruction residual E
            E_actual = float("nan")
            if direction == "direct":
                delta = delta_map[seed]
                d_norm = float(np.linalg.norm(delta))
                Delta_n = (state_cache[f"{seed}_C_base_0_0_{n}"][0][-1] - state_cache[f"{seed}_N_base_0_0_{n}"][0][-1]) / SCALE_VEC
                E_actual = float(np.linalg.norm(d_norm * R_end - Delta_n) / np.linalg.norm(Delta_n))

            pair_1740_rows.append({
                "center": c_idx, "seed": seed, "source": src, "direction": direction,
                "n": n, "power": power, "eps": eps, "reused_from_phase_A": bool(direction == "direct"),
                "h_actual": h, "Rx": float(R_end[0]), "Ry": float(R_end[1]),
                "Rpx": float(R_end[2]), "Rpy": float(R_end[3]),
                "G_1740": G_end, "G_r_1740": float(Gr_e[-1]), "G_p_1740": float(Gp_e[-1]),
                "G_rms_256": G_rms_256, "Gr_rms_256": Gr_rms_256, "Gp_rms_256": Gp_rms_256,
                "G_rms_edge_incl21": G_rms_edge_incl21, "G_rms_edge_right20": G_rms_edge_right20,
                "mid_1740": float(mid_e[-1]), "signal_1740": float(sig_e[-1]),
                "dr_1740_au": dr_au, "dp_1740_auyr": dp_auyr,
                "da_1740_au": da_1740, "de_vec_1740": de_vec_1740,
                "dlam_short_1740_deg": dlam_short_1740,
                "dth_can_1740_deg": dth_can_1740, "dth_phys_1740_deg": dth_phys_1740,
                "E_actual_direct": E_actual,
                "s17_M_pred_G": G_M, "s17_M_over_obs_G": G_M / G_end,
                "s17_M_rel_vec_err": rel_M_vs_obs,
            })

    pd.DataFrame(init_check_rows).to_csv(DATA_DIR / "b_initial_pair_checks.csv", index=False)
    df_p1740 = pd.DataFrame(pair_1740_rows)
    df_pedge = pd.DataFrame(pair_edge_rows)

    # 4. Quality gates per (center, direction) — reporting size, grid, and 4-cell spreads separately
    gate_rows = []
    gate_pass_map: Dict[Tuple[int, str], bool] = {}
    for c_idx, seed, src in CENTER_META:
        for direction in ALL_DIRS:
            sub = df_p1740[(df_p1740["center"] == c_idx) & (df_p1740["direction"] == direction)]
            sp4 = float(sub["G_1740"].max() / sub["G_1740"].min())
            sp_sz = max(float(sub[sub["n"] == n]["G_1740"].max() / sub[sub["n"] == n]["G_1740"].min()) for n in (96000, 128000))
            sp_gr = max(float(sub[sub["power"] == p]["G_1740"].max() / sub[sub["power"] == p]["G_1740"].min()) for p in (8, 7))
            sp4_w = float(sub["G_rms_256"].max() / sub["G_rms_256"].min())
            max_mid = float(sub["mid_1740"].max())
            min_sig = float(sub["signal_1740"].min())
            p_mid = max_mid <= 0.10
            p_sig = min_sig > 1e-12
            p_sz = sp_sz <= 1.10
            p_gr = sp_gr <= 1.10
            p_4 = sp4 <= 1.10
            p_E = True
            max_E = float("nan")
            if direction == "direct":
                max_E = float(sub["E_actual_direct"].max())
                p_E = max_E <= 0.20
            all_ok = p_mid and p_sig and p_sz and p_gr and p_4 and p_E
            gate_pass_map[(c_idx, direction)] = all_ok
            gate_rows.append({
                "center": c_idx, "seed": seed, "source": src, "direction": direction,
                "G_1740_min": float(sub["G_1740"].min()), "G_1740_max": float(sub["G_1740"].max()),
                "G_rms256_min": float(sub["G_rms_256"].min()), "G_rms256_max": float(sub["G_rms_256"].max()),
                "spread_size_1740": sp_sz, "spread_grid_1740": sp_gr, "spread_4cell_1740": sp4,
                "spread_4cell_rms256": sp4_w,
                "max_mid_1740": max_mid, "min_signal_1740": min_sig, "max_E_direct": max_E,
                "pass_mid": bool(p_mid), "pass_sig": bool(p_sig), "pass_size": bool(p_sz),
                "pass_grid": bool(p_gr), "pass_4cell": bool(p_4), "pass_E": bool(p_E),
                "all_gates_pass": bool(all_ok),
            })
    df_gates = pd.DataFrame(gate_rows)
    df_p1740.to_csv(DATA_DIR / "b_pairs_1740.csv", index=False)
    df_pedge.to_csv(DATA_DIR / "b_pairs_edges.csv", index=False)
    df_gates.to_csv(DATA_DIR / "b_quality_gates.csv", index=False)

    # 5. Question 1: Linear superposition R_pred = sqrt(1-b^2) R_tan + b R_normal + sign-flip effects
    q1_rows = []
    for _, crow in centers_df.iterrows():
        c_idx = int(crow["center"])
        seed, src = crow["seed"], crow["source"]
        alpha = float(crow["alpha"])
        beta = float(crow["swap_alpha"])
        combos = [
            ("direct", "flat", +alpha),
            ("flip", "flat", -alpha),
            ("swap", "flat", +beta),
            ("swaprev", "flat", -beta),
            ("turn", "turn0", +alpha),
        ]
        for n in (96000, 128000):
            for power in (8, 7):
                Rn = R_vec_map[(c_idx, "normal", n, power)]
                for tgt_dir, tan_dir, b in combos:
                    Rt = R_vec_map[(c_idx, tan_dir, n, power)]
                    R_obs = R_vec_map[(c_idx, tgt_dir, n, power)]
                    c_tan = math.sqrt(1.0 - b * b)
                    term_t = c_tan * Rt
                    term_n = b * Rn
                    R_pred = term_t + term_n
                    nt = float(np.linalg.norm(term_t))
                    nn = float(np.linalg.norm(term_n))
                    n_pred = float(np.linalg.norm(R_pred))
                    n_obs = float(np.linalg.norm(R_obs))
                    cos_ang = float(np.clip(np.dot(term_t, term_n) / (nt * nn), -1.0, 1.0)) if (nt > 0 and nn > 0) else float("nan")
                    ang_deg = math.degrees(math.acos(cos_ang)) if math.isfinite(cos_ang) else float("nan")
                    cancel = (nt + nn) / n_pred if n_pred > 0 else float("nan")
                    rel_res = float(np.linalg.norm(R_pred - R_obs) / n_obs)
                    q1_rows.append({
                        "center": c_idx, "seed": seed, "source": src, "n": n, "power": power,
                        "target_dir": tgt_dir, "tan_dir": tan_dir, "b_coeff": b,
                        "norm_tan_term": nt, "norm_norm_term": nn,
                        "angle_tan_norm_deg": ang_deg, "cancellation_factor": cancel,
                        "G_pred": n_pred, "G_obs": n_obs,
                        "rel_vec_residual": rel_res,
                        "accept_linear_0p20": bool(rel_res <= 0.20),
                        "all_inputs_pass_gates": bool(gate_pass_map[(c_idx, tgt_dir)] and gate_pass_map[(c_idx, tan_dir)] and gate_pass_map[(c_idx, "normal")]),
                    })
    df_q1 = pd.DataFrame(q1_rows)
    df_q1.to_csv(DATA_DIR / "b_q1_superposition.csv", index=False)

    # 6. Question 2: C128 / N96 gain ratios across all 8 directions + within-center ratios (Q2 & Q3)
    q2_cross_rows = []
    for src, c_c128, c_n96 in [("C", 0, 2), ("N", 1, 3)]:
        for direction in ALL_DIRS:
            for n in (96000, 128000):
                for power in (8, 7):
                    g1 = G_1740_map[(c_c128, direction, n, power)]
                    g2 = G_1740_map[(c_n96, direction, n, power)]
                    w1 = G_rms256_map[(c_c128, direction, n, power)]
                    w2 = G_rms256_map[(c_n96, direction, n, power)]
                    ok = gate_pass_map[(c_c128, direction)] and gate_pass_map[(c_n96, direction)]
                    q2_cross_rows.append({
                        "source": src, "direction": direction, "n": n, "power": power,
                        "G_C128_1740": g1, "G_N96_1740": g2, "ratio_1740": g1 / g2,
                        "class_1740": classify_ratio(g1 / g2) if ok else "unresolved",
                        "G_C128_rms256": w1, "G_N96_rms256": w2, "ratio_rms256": w1 / w2,
                        "both_pass_gates": bool(ok),
                    })
    df_q2_cross = pd.DataFrame(q2_cross_rows)
    df_q2_cross.to_csv(DATA_DIR / "b_q2_c128_over_n96.csv", index=False)

    within_rows = []
    ratio_specs = [
        ("direct_over_flat", "direct", "flat"),
        ("swap_over_direct", "swap", "direct"),
        ("flip_over_direct", "flip", "direct"),
        ("swaprev_over_swap", "swaprev", "swap"),
        ("swap_over_flat", "swap", "flat"),
        ("normal_over_flat", "normal", "flat"),
        ("turn_over_direct", "turn", "direct"),
        ("turn0_over_flat", "turn0", "flat"),
    ]
    for c_idx, seed, src in CENTER_META:
        for n in (96000, 128000):
            for power in (8, 7):
                for rname, d_num, d_den in ratio_specs:
                    g_num = G_1740_map[(c_idx, d_num, n, power)]
                    g_den = G_1740_map[(c_idx, d_den, n, power)]
                    w_num = G_rms256_map[(c_idx, d_num, n, power)]
                    w_den = G_rms256_map[(c_idx, d_den, n, power)]
                    ok = gate_pass_map[(c_idx, d_num)] and gate_pass_map[(c_idx, d_den)]
                    within_rows.append({
                        "center": c_idx, "seed": seed, "source": src, "n": n, "power": power,
                        "ratio_name": rname, "num_dir": d_num, "den_dir": d_den,
                        "G_num_1740": g_num, "G_den_1740": g_den, "ratio_1740": g_num / g_den,
                        "class_1740": classify_ratio(g_num / g_den) if ok else "unresolved",
                        "G_num_rms256": w_num, "G_den_rms256": w_den, "ratio_rms256": w_num / w_den,
                        "both_pass_gates": bool(ok),
                    })
    df_within = pd.DataFrame(within_rows)
    df_within.to_csv(DATA_DIR / "b_within_center_ratios.csv", index=False)

    # 7. Exact Analytical Pure 2-Body Keplerian Control on all 132 states / 64 pairs
    kep_rows = []
    kep_G_map: Dict[Tuple[int, str, int], float] = {}
    kep_R_map: Dict[Tuple[int, str, int], np.ndarray] = {}
    base_kep_end: Dict[int, np.ndarray] = {}
    for c_idx in range(4):
        y0 = starts17[c_idx]
        q0, p0 = y0[:2] - bc1720[:2], y0[2:] - bc1720[2:]
        q20, p20 = kepler_propagate_2body(q0, p0, 20.0 * H_SEG)
        base_kep_end[c_idx] = np.concatenate([q20, p20])

    for _, pr in pairs_df.iterrows():
        c_idx = int(pr["center"])
        seed, src = pr["seed"], pr["source"]
        direction = pr["direction"]
        power = int(pr["power"])
        ym0 = read_state_bin(int(pr["minus"]))
        yp0 = read_state_bin(int(pr["plus"]))
        h = float(np.linalg.norm((yp0 - ym0) / SCALE_VEC))
        qm20, pm20 = kepler_propagate_2body(ym0[:2] - bc1720[:2], ym0[2:] - bc1720[2:], 20.0 * H_SEG)
        qp20, pp20 = kepler_propagate_2body(yp0[:2] - bc1720[:2], yp0[2:] - bc1720[2:], 20.0 * H_SEG)
        zm = np.concatenate([qm20, pm20]) / SCALE_VEC
        zp = np.concatenate([qp20, pp20]) / SCALE_VEC
        z0 = base_kep_end[c_idx] / SCALE_VEC
        dz = zp - zm
        sig = float(np.linalg.norm(dz))
        R_k = dz / h
        G_k = float(np.linalg.norm(R_k))
        mid_k = float(np.linalg.norm(0.5 * (zp + zm) - z0) / (0.5 * sig))
        kep_G_map[(c_idx, direction, power)] = G_k
        kep_R_map[(c_idx, direction, power)] = R_k
        kep_rows.append({
            "center": c_idx, "seed": seed, "source": src, "direction": direction, "power": power,
            "G_kepler_1740": G_k, "mid_kepler_1740": mid_k,
            "G_fullY_128k_1740": G_1740_map[(c_idx, direction, 128000, power)],
            "ratio_fullY_over_kepler": G_1740_map[(c_idx, direction, 128000, power)] / G_k,
        })
    df_kep = pd.DataFrame(kep_rows)
    df_kep.to_csv(DATA_DIR / "b_kepler_control_1740.csv", index=False)

    # Kepler Q2 & Q3 ratios summary
    kep_ratio_rows = []
    for power in (8, 7):
        for src, c1, c2 in [("C", 0, 2), ("N", 1, 3)]:
            for d_nm in ("direct", "flat", "swap", "normal"):
                kep_ratio_rows.append({
                    "metric": f"C128_over_N96_{d_nm}", "scope": f"source_{src}", "power": power,
                    "kepler_ratio": kep_G_map[(c1, d_nm, power)] / kep_G_map[(c2, d_nm, power)],
                    "fullY_128k_ratio": G_1740_map[(c1, d_nm, 128000, power)] / G_1740_map[(c2, d_nm, 128000, power)],
                })
        for c_idx, seed, src in CENTER_META:
            for rname, dn, dd in [("turn_over_direct", "turn", "direct"), ("turn0_over_flat", "turn0", "flat")]:
                kep_ratio_rows.append({
                    "metric": rname, "scope": f"{seed}_{src}", "power": power,
                    "kepler_ratio": kep_G_map[(c_idx, dn, power)] / kep_G_map[(c_idx, dd, power)],
                    "fullY_128k_ratio": G_1740_map[(c_idx, dn, 128000, power)] / G_1740_map[(c_idx, dd, 128000, power)],
                })
    pd.DataFrame(kep_ratio_rows).to_csv(DATA_DIR / "b_kepler_vs_fullY_ratios.csv", index=False)

    summary = {
        "timestamp_perth": perth_now_iso(),
        "total_paths_analyzed": len(plan),
        "reused_phase_A_paths": int(df_chk["reused_from_phase_A"].sum()),
        "new_phase_B_paths": int((~df_chk["reused_from_phase_A"]).sum()),
        "total_guards": int(df_chk["total_guards"].sum()),
        "total_common_violations": int(df_chk["n_common_violations"].sum()),
        "n_center_dir_gates_passed_of_32": int(df_gates["all_gates_pass"].sum()),
        "q1_linear_accepted_of_80": int(df_q1["accept_linear_0p20"].sum()),
        "q1_max_rel_vec_residual": float(df_q1["rel_vec_residual"].max()),
        "q2_swap_c128_over_n96_range": [
            float(df_q2_cross[df_q2_cross["direction"] == "swap"]["ratio_1740"].min()),
            float(df_q2_cross[df_q2_cross["direction"] == "swap"]["ratio_1740"].max()),
        ],
        "q2_direct_c128_over_n96_range": [
            float(df_q2_cross[df_q2_cross["direction"] == "direct"]["ratio_1740"].min()),
            float(df_q2_cross[df_q2_cross["direction"] == "direct"]["ratio_1740"].max()),
        ],
        "q2_flat_c128_over_n96_range": [
            float(df_q2_cross[df_q2_cross["direction"] == "flat"]["ratio_1740"].min()),
            float(df_q2_cross[df_q2_cross["direction"] == "flat"]["ratio_1740"].max()),
        ],
        "q3_turn_over_direct_range": [
            float(df_within[df_within["ratio_name"] == "turn_over_direct"]["ratio_1740"].min()),
            float(df_within[df_within["ratio_name"] == "turn_over_direct"]["ratio_1740"].max()),
        ],
        "q3_turn0_over_flat_range": [
            float(df_within[df_within["ratio_name"] == "turn0_over_flat"]["ratio_1740"].min()),
            float(df_within[df_within["ratio_name"] == "turn0_over_flat"]["ratio_1740"].max()),
        ],
    }
    (DATA_DIR / "b_analysis_summary.json").write_text(json.dumps(summary, indent=2))
    print("Stage 18 Part B analysis complete.")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["wave_96k", "wave_128k", "analyze"])
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if args.mode == "analyze":
        mode_analyze()
    else:
        run_wave(args.mode, max_workers=args.workers)


if __name__ == "__main__":
    main()
