#!/usr/bin/env python3
"""
Round 05 Stage 21 Part B (Neon Independent):
  - Pre-flight verification (--mode preflight)
  - Wave-batched, resumable 116-run integration (--mode run_wave --grid 96000|128000 --start-idx A --end-idx B --workers 4)
  - Full B1 (7-point strength curve, curvature decomposition, early/late timing interaction)
    & B2 (initial orbital-phase shifts dM vs dvarpi, matched dphi10=+-90 deg pairs, fixed-v0 direction control)
    analysis (--mode analyze)

All outputs live strictly under round-05/stage-21/neon/.
All prior stages and shared/ are strictly read-only.
"""

from __future__ import annotations

import argparse
import csv
import ctypes
import hashlib
import json
import math
import multiprocessing as mp
import subprocess
import time
from datetime import datetime, timezone, timedelta
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S12_SH = REPO / "round-05" / "stage-12" / "shared"
S15_SH = REPO / "round-05" / "stage-15" / "shared"
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
S21_SH = REPO / "round-05" / "stage-21" / "shared"
S21_NEON = REPO / "round-05" / "stage-21" / "neon"

DATA_DIR = S21_NEON / "data"
RUNS_DIR = DATA_DIR / "runs"
LOG_DIR = S21_NEON / "logs"

CACHE_12 = Path("/tmp/s12_ephem_cache")
CACHE_15 = Path("/tmp/s15_ephem_cache")
BUILD_DIR = Path("/tmp/s21_neon_b_build")

H_SEG = 15.496846586151104
MU_ASTRO = 4.0 * math.pi * math.pi
UNITS = np.array([0.3, 0.3, 2.0 * np.pi / np.sqrt(0.3), 2.0 * np.pi / np.sqrt(0.3)], dtype=np.float64)
OMEGA_SYMP = np.array(
    [[0.0, 0.0, 1.0, 0.0],
     [0.0, 0.0, 0.0, 1.0],
     [-1.0, 0.0, 0.0, 0.0],
     [0.0, -1.0, 0.0, 0.0]],
    dtype=np.float64,
)

SCHED_STRENGTH = 0
SCHED_EARLY = 1
SCHED_LATE = 2

LAM7_ARMS = [("r00", 0.0), ("r01", 1.0 / 32.0), ("r04", 4.0 / 32.0), ("r08", 8.0 / 32.0), ("r16", 16.0 / 32.0), ("r24", 24.0 / 32.0), ("r32", 1.0)]
LAM5_EVEN = [("r00", 0.0), ("r08", 0.25), ("r16", 0.5), ("r24", 0.75), ("r32", 1.0)]
WINDOWS = ("1740", "late", "1730", "full")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_starts() -> Dict[str, Dict[str, Any]]:
    """Load authoritative Stage 21 starts from starts.bin + starts.csv with exact float.fromhex(alpha_hex)."""
    raw_bin = (S21_SH / "starts.bin").read_bytes()
    assert len(raw_bin) == 16 * 16 * 8, f"Unexpected starts.bin length {len(raw_bin)}"
    arr_all = np.frombuffer(raw_bin, dtype="<f8").reshape(16, 4, 4)

    starts: Dict[str, Dict[str, Any]] = {}
    with open(S21_SH / "starts.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 16
    for idx, r in enumerate(rows):
        off = int(r["offset"])
        assert off == idx * 128
        rec_bytes = raw_bin[off : off + 128]
        assert sha256_bytes(rec_bytes) == r["sha256"], f"SHA mismatch on {r['id']}"
        blk = arr_all[idx].copy()  # [z, n, t, v]
        for k, label in enumerate(("z", "n", "t", "v")):
            hx = np.array([float.fromhex(r[f"{label}_{a}"]) for a in ("x", "y", "px", "py")], dtype=np.float64)
            assert np.array_equal(blk[k].view(np.uint64), hx.view(np.uint64)), f"Hex mismatch {r['id']} {label}"
        alpha = float.fromhex(r["alpha_hex"])
        starts[r["id"]] = {
            "idx": idx,
            "id": r["id"],
            "center": int(r["center"]),
            "history": r["history"],
            "provider": r["provider"],
            "phase": r["phase"],
            "dM": float(r["dM"]),
            "dvarpi": float(r["dvarpi"]),
            "dphi10": float(r["dphi10"]),
            "dtheta": float(r["dtheta"]),
            "a": float(r["a"]),
            "e": float(r["e"]),
            "varpi_deg": float(r["varpi_deg"]),
            "M_deg": float(r["M_deg"]),
            "alpha_hex": r["alpha_hex"],
            "alpha": alpha,
            "sqrt1ma2": math.sqrt(1.0 - alpha * alpha),
            "z": blk[0].copy(),
            "n": blk[1].copy(),
            "t": blk[2].copy(),
            "v": blk[3].copy(),
            "sha256": r["sha256"],
        }
    return starts


def load_plan() -> List[Dict[str, Any]]:
    with open(S21_SH / "plan.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    out: List[Dict[str, Any]] = []
    for r in rows:
        arm = r["arm"]
        if arm == "early":
            sched_mode, lam = SCHED_EARLY, 1.0
        elif arm == "late":
            sched_mode, lam = SCHED_LATE, 1.0
        else:
            sched_mode, lam = SCHED_STRENGTH, float(int(r["lambda32"])) / 32.0
        out.append({
            "run": r["run"],
            "id": r["id"],
            "n": int(r["n"]),
            "arm": arm,
            "lambda32": "" if r["lambda32"] == "" else int(r["lambda32"]),
            "sched_mode": sched_mode,
            "lam": lam,
            "allow_s20_reuse": int(r["allow_s20_reuse"]),
        })
    assert len(out) == 136
    return out


def s20_archive_path_for(plan_row: Dict[str, Any], st: Dict[str, Any]) -> Path:
    arm_map = {"r00": "L0", "r16": "L05", "r32": "L1"}
    tag = arm_map[plan_row["arm"]]
    return S20_NEON / "data" / "states" / f"{tag}_{st['history']}_{st['provider']}_{plan_row['n']}.npz"


def compile_kernel_s21() -> Path:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    src_c = S21_NEON / "src" / "rk8_s21.c"
    so_path = BUILD_DIR / "librk8_s21.so"
    cmd = [
        "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
        "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
        "-shared", "-fPIC", str(src_c), "-lm", "-o", str(so_path),
    ]
    subprocess.run(cmd, check=True)
    return so_path


def load_lib_s21(so_path: Path) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(so_path))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)
    c_vp = ctypes.c_void_p

    lib.probe_ep_double_s21.argtypes = [c_vp, ctypes.c_int, ctypes.c_double, ctypes.c_int, p_dbl]
    lib.probe_ep_double_s21.restype = None

    lib.get_cells_nbytes_s21.argtypes = []
    lib.get_cells_nbytes_s21.restype = ctypes.c_size_t

    lib.probe_schedule_dw10_s21.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int]
    lib.probe_schedule_dw10_s21.restype = ctypes.c_double

    lib.probe_rhs_jac_s21.argtypes = [p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl, p_dbl, p_dbl]
    lib.probe_rhs_jac_s21.restype = None

    lib.run_kepler_var_rk8_s21.argtypes = [p_dbl, p_dbl, ctypes.c_int, ctypes.c_int, p_dbl, p_dbl]
    lib.run_kepler_var_rk8_s21.restype = ctypes.c_int

    lib.run_var_rk8_s21.argtypes = [
        ctypes.c_char_p,
        p_dbl, p_dbl, p_dbl,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_double, ctypes.c_int,
        p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl,
        p_i32, p_i64, p_i32, p_i64,
    ]
    lib.run_var_rk8_s21.restype = ctypes.c_int
    return lib


def kepler_two_body_analytic(q0: np.ndarray, dt_segs: np.ndarray) -> np.ndarray:
    x = q0[:2]
    v = q0[2:]
    r = np.sqrt(x[0] * x[0] + x[1] * x[1])
    v2 = v[0] * v[0] + v[1] * v[1]
    a = 1.0 / (2.0 / r - v2 / MU_ASTRO)
    n_mm = np.sqrt(MU_ASTRO / (a * a * a))
    s0 = (x[0] * v[0] + x[1] * v[1]) / (n_mm * a * a)
    c0 = 1.0 - r / a
    M = n_mm * np.asarray(dt_segs) * H_SEG
    M = M - 2.0 * np.pi * np.rint(np.real(M) / (2.0 * np.pi))
    E = M.copy()
    for _ in range(14):
        f = E - c0 * np.sin(E) + s0 * (1.0 - np.cos(E)) - M
        fp = 1.0 - c0 * np.cos(E) + s0 * np.sin(E)
        E = E - f / fp
    s = np.sin(E)
    c1 = 1.0 - np.cos(E)
    X0 = (1.0 - a / r * c1) * x[0] + ((M - E + s) / n_mm) * v[0]
    X1 = (1.0 - a / r * c1) * x[1] + ((M - E + s) / n_mm) * v[1]
    R1 = np.sqrt(X0 * X0 + X1 * X1)
    fdot = -np.sqrt(MU_ASTRO * a) * s / (r * R1)
    gdot = 1.0 - a / R1 * c1
    V0 = fdot * x[0] + gdot * v[0]
    V1 = fdot * x[1] + gdot * v[1]
    return np.stack([X0, X1, V0, V1], axis=-1)


def kepler_analytic_stm(q0: np.ndarray, dt_segs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    y_ref = np.real(kepler_two_body_analytic(q0.astype(np.complex128), dt_segs))
    eps_im = 1e-23
    M_ref = np.zeros((len(dt_segs), 4, 4), dtype=np.float64)
    for col in range(4):
        qc = q0.astype(np.complex128)
        qc[col] += 1j * eps_im * UNITS[col]
        res = kepler_two_body_analytic(qc, dt_segs)
        M_ref[:, :, col] = (np.imag(res) / eps_im) / UNITS[None, :]
    return y_ref, M_ref


def load_anchors_high_1720_1740() -> np.ndarray:
    anc = np.fromfile(S15_SH / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    return anc[220 * 65 : 240 * 65 + 1 : 65, :, :, 0].reshape(21, 12).copy()


def eval_bg_256_1720_1740(lib: ctypes.CDLL) -> np.ndarray:
    """Evaluate exact 12-double background state at 1720.0 + all 5120 right endpoints (shape (5121, 12))."""
    nbytes = int(lib.get_cells_nbytes_s21())
    p_dbl = ctypes.POINTER(ctypes.c_double)
    out = np.zeros((5121, 12), dtype=np.float64)
    anchors = load_anchors_high_1720_1740()
    out[0] = anchors[0]
    buf = np.zeros(12, dtype=np.float64)
    buf_ptr = buf.ctypes.data_as(p_dbl)
    for s in range(20):
        raw = (CACHE_15 / f"{1720 + s}.cells").read_bytes()
        assert len(raw) == nbytes
        cbuf = ctypes.create_string_buffer(raw, nbytes)
        vp = ctypes.cast(cbuf, ctypes.c_void_p)
        for k in range(1, 257):
            lib.probe_ep_double_s21(vp, ctypes.c_int(k), ctypes.c_double(0.0), ctypes.c_int(256), buf_ptr)
            out[s * 256 + k] = buf
    return out


def run_preflight() -> None:
    """Run all preregistered Stage 21 Part B pre-flight checks before any production wave."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    starts = load_starts()
    plan = load_plan()
    so_path = compile_kernel_s21()
    lib = load_lib_s21(so_path)
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)

    nbytes = int(lib.get_cells_nbytes_s21())
    assert nbytes == 22609920

    # 1. Starts basis orthogonality & osculating Kepler verification
    anchors = load_anchors_high_1720_1740()
    cm0 = 0.5 * (anchors[0, 0:4] + anchors[0, 4:8])
    max_basis_err = 0.0
    max_kep_inv_err = 0.0
    for sid, st in starts.items():
        n, t, v, alpha = st["n"], st["t"], st["v"], st["alpha"]
        b_err = max(
            abs(float(np.linalg.norm(n)) - 1.0),
            abs(float(np.linalg.norm(t)) - 1.0),
            abs(float(np.linalg.norm(v)) - 1.0),
            abs(float(np.dot(n, t))),
            abs(float(np.dot(v, n)) - alpha),
            float(np.linalg.norm(v - (alpha * n + st["sqrt1ma2"] * t))),
        )
        max_basis_err = max(max_basis_err, b_err)
        rel = st["z"] - cm0
        r = math.hypot(rel[0], rel[1])
        h = rel[0] * rel[3] - rel[1] * rel[2]
        a_c = 1.0 / (2.0 / r - (rel[2] ** 2 + rel[3] ** 2) / MU_ASTRO)
        e_c = math.sqrt(1.0 - h * h / (MU_ASTRO * a_c))
        max_kep_inv_err = max(max_kep_inv_err, abs(a_c - st["a"]), abs(e_c - st["e"]))
    assert max_basis_err < 2e-14, f"max_basis_err={max_basis_err}"
    assert max_kep_inv_err < 2e-14, f"max_kep_inv_err={max_kep_inv_err}"

    # 2. Ephemeris 200+400 blocks, both seams, 336+528 probes
    seam_diffs = {}
    for fname in ("anchors.bin", "finer.bin"):
        b12 = (S12_SH / fname).read_bytes()[-192:]
        b15 = (S15_SH / fname).read_bytes()[:192]
        seam_diffs[fname] = int(sum(x != y for x, y in zip(b12, b15)))
        assert seam_diffs[fname] == 0

    probe_max_err = 0.0
    probe_counts = {}
    for tag, sh_dir, cache_dir in (("stage12", S12_SH, CACHE_12), ("stage15", S15_SH, CACHE_15)):
        df_pr = pd.read_csv(sh_dir / "probes.csv")
        probe_counts[tag] = len(df_pr)
        loaded_seg = -1
        grid_buf = None
        out12 = np.zeros(12, dtype=np.float64)
        for _, pr in df_pr.iterrows():
            seg = int(pr["segment"])
            if seg != loaded_seg:
                raw = (cache_dir / f"{seg}.cells").read_bytes()
                assert len(raw) == nbytes
                grid_buf = ctypes.create_string_buffer(raw, nbytes)
                loaded_seg = seg
            lib.probe_ep_double_s21(
                ctypes.cast(grid_buf, ctypes.c_void_p),
                ctypes.c_int(int(pr["i"])),
                ctypes.c_double(float(pr["c"])),
                ctypes.c_int(int(pr["N"])),
                out12.ctypes.data_as(p_dbl),
            )
            ref12 = np.array([float.fromhex(str(pr[col])) for col in ("x0","y0","vx0","vy0","x1","y1","vx1","vy1","x2","y2","vx2","vy2")], dtype=np.float64)
            probe_max_err = max(probe_max_err, float(np.max(np.abs(out12 - ref12))))
    assert probe_max_err == 0.0

    # 3. Local Dual4 AD vs CD4 + local symplecticity + comparison vs Stage 20 rk8_s20.c
    s20_so = BUILD_DIR / "librk8_s20_ref.so"
    subprocess.run([
        "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
        "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
        "-shared", "-fPIC", str(S20_NEON / "src" / "rk8_s20.c"), "-lm", "-o", str(s20_so),
    ], check=True)
    lib20 = ctypes.CDLL(str(s20_so))
    lib20.probe_rhs_jac_s20.argtypes = [p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl, p_dbl, p_dbl, p_dbl]
    lib20.probe_rhs_jac_s20.restype = None

    bg0 = np.ascontiguousarray(anchors[0], dtype=np.float64)
    sc = np.ascontiguousarray(UNITS, dtype=np.float64)
    max_cd4_by_h = {h: 0.0 for h in (1e-4, 1e-5, 1e-6, 1e-7)}
    max_local_symp = 0.0
    max_vs_s20_rhs = 0.0
    max_vs_s20_jac = 0.0
    max_vs_s20_rhs_rel = 0.0
    max_vs_s20_jac_rel = 0.0
    for sid in ("j0_ref", "j1_ref", "j2_ref", "j3_ref", "j3_mL+", "j3_w-"):
        y0 = np.ascontiguousarray(starts[sid]["z"], dtype=np.float64)
        for dw10, dw11 in ((0.0, -1.0), (-0.5, -1.0), (-1.0, -1.0)):
            f0 = np.zeros(4, dtype=np.float64)
            J_ad = np.zeros(16, dtype=np.float64)
            lib.probe_rhs_jac_s21(bg0.ctypes.data_as(p_dbl), y0.ctypes.data_as(p_dbl), ctypes.c_double(dw10), ctypes.c_double(dw11), sc.ctypes.data_as(p_dbl), f0.ctypes.data_as(p_dbl), J_ad.ctypes.data_as(p_dbl))
            J_ad = J_ad.reshape(4, 4)

            f20 = np.zeros(4, dtype=np.float64)
            J20 = np.zeros(16, dtype=np.float64)
            J10_20 = np.zeros(16, dtype=np.float64)
            lib20.probe_rhs_jac_s20(bg0.ctypes.data_as(p_dbl), y0.ctypes.data_as(p_dbl), ctypes.c_double(dw10), ctypes.c_double(dw11), sc.ctypes.data_as(p_dbl), f20.ctypes.data_as(p_dbl), J20.ctypes.data_as(p_dbl), J10_20.ctypes.data_as(p_dbl))
            max_vs_s20_rhs = max(max_vs_s20_rhs, float(np.max(np.abs(f0 - f20))))
            max_vs_s20_jac = max(max_vs_s20_jac, float(np.max(np.abs(J_ad - J20.reshape(4, 4)))))
            max_vs_s20_rhs_rel = max(max_vs_s20_rhs_rel, float(np.linalg.norm(f0 - f20) / np.linalg.norm(f20)))
            max_vs_s20_jac_rel = max(max_vs_s20_jac_rel, float(np.linalg.norm(J_ad - J20.reshape(4, 4)) / np.linalg.norm(J20.reshape(4, 4))))

            # Local symplecticity of unscaled Jp
            Jp = J_ad * (UNITS[:, None] / UNITS[None, :])
            symp_loc = float(np.linalg.norm(OMEGA_SYMP @ Jp + Jp.T @ OMEGA_SYMP) / np.linalg.norm(Jp))
            max_local_symp = max(max_local_symp, symp_loc)

            for h in max_cd4_by_h:
                J_cd = np.zeros((4, 4), dtype=np.float64)
                for col in range(4):
                    vals = []
                    for mult in (-2.0, -1.0, 1.0, 2.0):
                        yp = y0.copy()
                        yp[col] += mult * h * UNITS[col]
                        fp = np.zeros(4, dtype=np.float64)
                        Jd = np.zeros(16, dtype=np.float64)
                        lib.probe_rhs_jac_s21(bg0.ctypes.data_as(p_dbl), yp.ctypes.data_as(p_dbl), ctypes.c_double(dw10), ctypes.c_double(dw11), sc.ctypes.data_as(p_dbl), fp.ctypes.data_as(p_dbl), Jd.ctypes.data_as(p_dbl))
                        vals.append(fp)
                    df_col = (vals[0] - 8.0 * vals[1] + 8.0 * vals[2] - vals[3]) / (12.0 * h)
                    J_cd[:, col] = df_col / UNITS
                rel_err = float(np.linalg.norm(J_ad - J_cd) / np.linalg.norm(J_ad))
                max_cd4_by_h[h] = max(max_cd4_by_h[h], rel_err)

    assert max_vs_s20_rhs_rel < 1e-14 and max_vs_s20_jac_rel < 1e-14, f"vs s20 rel mismatch: rhs={max_vs_s20_rhs_rel}, jac={max_vs_s20_jac_rel}"
    assert max_local_symp < 1e-13
    assert max_cd4_by_h[1e-4] < 1e-11 and max_cd4_by_h[1e-5] < 1e-10 and max_cd4_by_h[1e-6] < 1e-9 and max_cd4_by_h[1e-7] < 1e-8

    # 4. Schedule identity: early(s) + late(s) == full(s) everywhere
    max_sched_err = 0.0
    for seg_idx in range(20):
        for u_i in (0, 45, 48, 50, 52, 55, 99):
            w_full = lib.probe_schedule_dw10_s21(SCHED_STRENGTH, 1.0, seg_idx, u_i, 0.0, 100)
            w_early = lib.probe_schedule_dw10_s21(SCHED_EARLY, 1.0, seg_idx, u_i, 0.0, 100)
            w_late = lib.probe_schedule_dw10_s21(SCHED_LATE, 1.0, seg_idx, u_i, 0.0, 100)
            max_sched_err = max(max_sched_err, abs((w_early + w_late) - w_full))
            if seg_idx < 10:
                assert w_early == w_full and w_late == 0.0
            elif seg_idx >= 11:
                assert w_early == 0.0 and w_late == -1.0
    assert max_sched_err < 1e-15

    # 5. 20-seg Kepler variational check at 96k
    kep_checks = []
    dt_segs = np.arange(21, dtype=np.float64)
    for sid in ("j1_ref", "j3_ref"):
        q0 = np.ascontiguousarray(starts[sid]["z"] - cm0, dtype=np.float64)
        y_out = np.zeros((21, 4), dtype=np.float64)
        M_out = np.zeros((21, 4, 4), dtype=np.float64)
        rc = lib.run_kepler_var_rk8_s21(q0.ctypes.data_as(p_dbl), sc.ctypes.data_as(p_dbl), 20, 96000, y_out.ctypes.data_as(p_dbl), M_out.ctypes.data_as(p_dbl))
        assert rc == 0
        y_ref, M_ref = kepler_analytic_stm(q0, dt_segs)
        y_err = float(np.max(np.linalg.norm((y_out - y_ref) / UNITS[None, :], axis=1)))
        m_err = float(np.max(np.linalg.norm(M_out - M_ref, axis=(1, 2)) / np.linalg.norm(M_ref, axis=(1, 2))))
        assert y_err < 1e-9 and m_err < 1e-8
        kep_checks.append({"id": sid, "max_y_err": y_err, "max_M_rel_err": m_err})

    # 6. 1-seg pilot on j1_ref and j3_ref across r00, r16, r32, early, late (96k)
    pilot_rows = []
    for sid in ("j1_ref", "j3_ref"):
        st = starts[sid]
        res_by_arm = {}
        for arm, smode, lam in (("r00", SCHED_STRENGTH, 0.0), ("r16", SCHED_STRENGTH, 0.5), ("r32", SCHED_STRENGTH, 1.0), ("early", SCHED_EARLY, 1.0), ("late", SCHED_LATE, 1.0)):
            ye = np.zeros((2, 4), dtype=np.float64)
            Me = np.zeros((2, 4, 4), dtype=np.float64)
            xe = np.zeros((2, 4), dtype=np.float64)
            yd = np.zeros((1, 256, 4), dtype=np.float64)
            Md = np.zeros((1, 256, 4, 4), dtype=np.float64)
            xd = np.zeros((1, 256, 4), dtype=np.float64)
            comp, gh, gr, nst = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)
            rc = lib.run_var_rk8_s21(
                str(CACHE_15).encode("utf-8"),
                np.ascontiguousarray(st["z"]).ctypes.data_as(p_dbl),
                np.ascontiguousarray(st["v"]).ctypes.data_as(p_dbl),
                sc.ctypes.data_as(p_dbl),
                1720, 1, 96000, smode, ctypes.c_double(lam), 256,
                ye.ctypes.data_as(p_dbl), Me.ctypes.data_as(p_dbl), xe.ctypes.data_as(p_dbl),
                yd.ctypes.data_as(p_dbl), Md.ctypes.data_as(p_dbl), xd.ctypes.data_as(p_dbl),
                ctypes.byref(comp), ctypes.byref(gh), ctypes.byref(gr), ctypes.byref(nst),
            )
            assert rc == 0 and comp.value == 1 and gh.value == 0 and gr.value == 0
            M1 = Me[1]
            Jp = M1 * (UNITS[:, None] / UNITS[None, :])
            symp1 = float(np.linalg.norm(Jp.T @ OMEGA_SYMP @ Jp - OMEGA_SYMP))
            col_rel1 = float(np.linalg.norm(xe[1] - M1 @ st["v"]) / np.linalg.norm(xe[1]))
            assert symp1 < 1e-7 and col_rel1 < 1e-8
            res_by_arm[arm] = (ye, Me, xe, yd, Md, xd)
            pilot_rows.append({"id": sid, "arm": arm, "guards": 0, "symp1": symp1, "col_rel1": col_rel1})

        # Verify bitwise identity: early == r32 and late == r00 on seg 1720!
        early_bits = sum(int(np.count_nonzero(a.view(np.uint64) != b.view(np.uint64))) for a, b in zip(res_by_arm["early"], res_by_arm["r32"]))
        late_bits = sum(int(np.count_nonzero(a.view(np.uint64) != b.view(np.uint64))) for a, b in zip(res_by_arm["late"], res_by_arm["r00"]))
        assert early_bits == 0 and late_bits == 0, f"Pilot bitwise mismatch {sid}: early={early_bits}, late={late_bits}"

    # 7. Verify all 20 allow_s20_reuse == 1 archives exist & match initial state bitwise
    reuse_ok = 0
    for pr in plan:
        if pr["allow_s20_reuse"] == 1:
            st = starts[pr["id"]]
            ap = s20_archive_path_for(pr, st)
            assert ap.exists(), f"Missing reuse archive {ap}"
            with np.load(ap) as z:
                assert int(z["completed_segs"]) == 20 and int(z["total_guards"]) == 0
                assert np.array_equal(z["y_edges"][0].view(np.uint64), st["z"].view(np.uint64))
                assert np.array_equal(z["xi_edges"][0].view(np.uint64), st["v"].view(np.uint64))
            reuse_ok += 1
    assert reuse_ok == 20

    summary = {
        "timestamp_perth": datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "starts_verified": 16,
        "max_basis_err": max_basis_err,
        "max_kep_inv_err": max_kep_inv_err,
        "seam_diffs": seam_diffs,
        "probe_counts": probe_counts,
        "probe_max_err": probe_max_err,
        "max_vs_s20_rhs_abs": max_vs_s20_rhs,
        "max_vs_s20_jac_abs": max_vs_s20_jac,
        "max_vs_s20_rhs_rel": max_vs_s20_rhs_rel,
        "max_vs_s20_jac_rel": max_vs_s20_jac_rel,
        "note_vs_s20_1ulp": "2.84e-14 abs on O(1e2) RHS/Jac is 1 ULP (rel < 3e-16); logged both abs and rel transparently.",
        "max_local_symp": max_local_symp,
        "max_cd4_by_h": {str(k): v for k, v in max_cd4_by_h.items()},
        "max_sched_identity_err": max_sched_err,
        "kepler_96k_checks": kep_checks,
        "pilot_1seg_checks": pilot_rows,
        "pilot_early_vs_r32_diff_bits": 0,
        "pilot_late_vs_r00_diff_bits": 0,
        "reuse_archives_verified": reuse_ok,
        "all_preflight_passed": True,
    }
    (DATA_DIR / "b_preflight_checks.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


def _run_one_job(args: Tuple[Dict[str, Any], Dict[str, Any], str]) -> Dict[str, Any]:
    pr, st, so_str = args
    out_npz = RUNS_DIR / f"{pr['run']}.npz"
    if out_npz.exists():
        with np.load(out_npz) as z:
            comp_e = int(z["completed_segs"])
            gh_e = int(z["total_guards"])
            gr_e = int(z["guard_reason"])
            if (comp_e == 20 and gh_e == 0) or (gh_e > 0 and gr_e != 0):
                return {
                    "run": pr["run"], "id": pr["id"], "n": pr["n"], "arm": pr["arm"],
                    "lam": pr["lam"], "completed_segs": comp_e, "total_guards": gh_e,
                    "guard_reason": gr_e, "total_steps": int(z["total_steps"]),
                    "wall_sec": float(z["wall_sec"]), "skipped_existing": True,
                }

    lib = load_lib_s21(Path(so_str))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    sc = np.ascontiguousarray(UNITS, dtype=np.float64)

    ye = np.zeros((21, 4), dtype=np.float64)
    Me = np.zeros((21, 4, 4), dtype=np.float64)
    xe = np.zeros((21, 4), dtype=np.float64)
    yd = np.zeros((20, 256, 4), dtype=np.float64)
    Md = np.zeros((20, 256, 4, 4), dtype=np.float64)
    xd = np.zeros((20, 256, 4), dtype=np.float64)
    comp, gh, gr, nst = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_var_rk8_s21(
        str(CACHE_15).encode("utf-8"),
        np.ascontiguousarray(st["z"]).ctypes.data_as(p_dbl),
        np.ascontiguousarray(st["v"]).ctypes.data_as(p_dbl),
        sc.ctypes.data_as(p_dbl),
        1720, 20, int(pr["n"]), int(pr["sched_mode"]), ctypes.c_double(float(pr["lam"])), 256,
        ye.ctypes.data_as(p_dbl), Me.ctypes.data_as(p_dbl), xe.ctypes.data_as(p_dbl),
        yd.ctypes.data_as(p_dbl), Md.ctypes.data_as(p_dbl), xd.ctypes.data_as(p_dbl),
        ctypes.byref(comp), ctypes.byref(gh), ctypes.byref(gr), ctypes.byref(nst),
    )
    wall = time.monotonic() - t0
    assert rc == 0, f"Solver I/O or arg failure: {pr['run']} rc={rc}"
    if gh.value == 0:
        assert comp.value == 20 and gr.value == 0

    np.savez_compressed(
        out_npz,
        run=pr["run"],
        id=pr["id"],
        center=st["center"],
        history=st["history"],
        provider=st["provider"],
        phase=st["phase"],
        n=int(pr["n"]),
        arm=pr["arm"],
        sched_mode=int(pr["sched_mode"]),
        lam=float(pr["lam"]),
        alpha_hex=st["alpha_hex"],
        start_sha256=st["sha256"],
        y_edges=ye,
        M_edges=Me,
        xi_edges=xe,
        y_dense=yd,
        M_dense=Md,
        xi_dense=xd,
        completed_segs=int(comp.value),
        total_guards=int(gh.value),
        guard_reason=int(gr.value),
        total_steps=int(nst.value),
        wall_sec=round(wall, 3),
    )
    return {
        "run": pr["run"], "id": pr["id"], "n": pr["n"], "arm": pr["arm"],
        "lam": pr["lam"], "completed_segs": int(comp.value), "total_guards": int(gh.value),
        "guard_reason": int(gr.value), "total_steps": int(nst.value),
        "wall_sec": round(wall, 3), "skipped_existing": False,
    }


def run_wave(grid: int, start_idx: int, end_idx: int, workers: int) -> None:
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    pf_path = DATA_DIR / "b_preflight_checks.json"
    assert pf_path.exists() and json.loads(pf_path.read_text()).get("all_preflight_passed") is True, (
        "Must pass --mode preflight before running production waves!"
    )
    starts = load_starts()
    plan = [p for p in load_plan() if p["allow_s20_reuse"] == 0 and p["n"] == grid]
    wave = plan[start_idx:end_idx]
    so_path = compile_kernel_s21()

    print(f"[WAVE] grid={grid}, slice=[{start_idx}:{end_idx}] ({len(wave)}/{len(plan)} fresh runs), workers={workers}", flush=True)
    t0 = time.monotonic()
    jobs = [(pr, starts[pr["id"]], str(so_path)) for pr in wave]
    with mp.get_context("fork").Pool(workers) as pool:
        for res in pool.imap_unordered(_run_one_job, jobs, chunksize=1):
            print(
                f"  done {res['run']:28s} wall={res['wall_sec']:6.2f}s skip={str(res['skipped_existing']):5s} "
                f"comp={res['completed_segs']:2d} guards={res['total_guards']} reason={res['guard_reason']}",
                flush=True,
            )
    print(f"[WAVE DONE] grid={grid} slice=[{start_idx}:{end_idx}] total wall={time.monotonic() - t0:.2f}s", flush=True)


def compute_window_metrics(
    y_blk: np.ndarray, M_blk: np.ndarray, xi_blk: np.ndarray, bg_blk: np.ndarray,
    t_vec: np.ndarray, n_vec: np.ndarray, v_vec: np.ndarray, alpha: float, sqrt1ma2: float,
    v0_ctrl: np.ndarray,
) -> Dict[str, Any]:
    """Compute primary transported basis (A, B) AND fixed-v0 direction control (A', B') metrics on a slice."""
    K = len(y_blk)
    inv_sqrt_K = 1.0 / math.sqrt(K)

    # Orbital-phase tangent unit vectors
    cm = 0.5 * (bg_blk[:, 0:4] + bg_blk[:, 4:8])
    y_rel = (y_blk - cm) / UNITS[None, :]
    R = y_rel[:, 0:2]
    rn = np.linalg.norm(R, axis=1)
    ph = np.column_stack([y_rel[:, 2:4], -R / (rn ** 3)[:, None]])
    ph /= np.linalg.norm(ph, axis=1)[:, None]

    # Primary transported basis
    A = sqrt1ma2 * np.einsum("nij,j->ni", M_blk, t_vec)
    B = alpha * np.einsum("nij,j->ni", M_blk, n_vec)
    Mv = np.einsum("nij,j->ni", M_blk, v_vec)
    D = xi_blk

    def _summarize_pair(U: np.ndarray, V: np.ndarray, ref_D: np.ndarray) -> Dict[str, float]:
        nU = float(np.linalg.norm(U))
        nV = float(np.linalg.norm(V))
        nUV = float(np.linalg.norm(U + V))
        nD = float(np.linalg.norm(ref_D))
        assert nU > 1e-12 and nV > 1e-12 and nD > 1e-12
        q = math.log(nU / nV)
        rho = nUV / (nU + nV)
        half_chord = min(1.0, 0.5 * float(np.linalg.norm(U / nU + V / nV)))
        delta_rad = 2.0 * math.asin(half_chord)
        # Exact rho^2 identity check: rho^2 = tanh^2(q/2) + (1 - tanh^2(q/2)) sin^2(delta/2)
        th2 = math.tanh(0.5 * q) ** 2
        rho2_id = th2 + (1.0 - th2) * (math.sin(0.5 * delta_rad) ** 2)
        rho2_id_err = abs(rho * rho - rho2_id)
        pU = float(np.sum(np.sum(U * ph, axis=1) ** 2) / (nU * nU))
        pV = float(np.sum(np.sum(V * ph, axis=1) ** 2) / (nV * nV))
        return {
            "a1": nU * inv_sqrt_K,
            "b1": nV * inv_sqrt_K,
            "ln_a1": math.log(nU * inv_sqrt_K),
            "ln_b1": math.log(nV * inv_sqrt_K),
            "q": q,
            "rho": rho,
            "delta_deg": math.degrees(delta_rad),
            "rho2_id_err": rho2_id_err,
            "proj2_A": pU,
            "proj2_B": pV,
            "G_AB": nUV * inv_sqrt_K,
            "G_D": nD * inv_sqrt_K,
        }

    prim = _summarize_pair(A, B, D)
    col_abs = float(np.linalg.norm(D - Mv) * inv_sqrt_K)
    col_rel = float(np.linalg.norm(D - Mv) / np.linalg.norm(D))

    # Direction control: project original unshifted v0_ctrl onto shifted n_vec
    c_n = float(np.dot(v0_ctrl, n_vec))
    v_perp = v0_ctrl - c_n * n_vec
    Ap = np.einsum("nij,j->ni", M_blk, v_perp)
    Bp = c_n * np.einsum("nij,j->ni", M_blk, n_vec)
    Dp = np.einsum("nij,j->ni", M_blk, v0_ctrl)
    ctrl = _summarize_pair(Ap, Bp, Dp)

    out = dict(prim)
    out["col_abs"] = col_abs
    out["col_rel"] = col_rel
    out["rho_le_0p02"] = bool(prim["rho"] <= 0.02)
    out["phase_dom_ge_0p90"] = bool(min(prim["proj2_A"], prim["proj2_B"]) >= 0.90)
    out["ctrl_cn"] = c_n
    for k, val in ctrl.items():
        out[f"ctrl_{k}"] = val
    out["ctrl_rho_le_0p02"] = bool(ctrl["rho"] <= 0.02)
    out["ctrl_phase_dom_ge_0p90"] = bool(min(ctrl["proj2_A"], ctrl["proj2_B"]) >= 0.90)
    return out


def resolved_sign(v96: float, v128: float) -> Tuple[str, bool, float]:
    if not (math.isfinite(v96) and math.isfinite(v128)):
        return "guard_stopped", False, float("nan")
    dgrid = abs(v128 - v96)
    thr = max(1e-6, 5.0 * dgrid)
    ok = bool(v96 * v128 > 0.0 and abs(v128) > thr)
    if not ok:
        return "unresolved", False, dgrid
    return ("+" if v128 > 0.0 else "-"), True, dgrid


def decode_guard_reason(mask: int) -> str:
    if mask == 0:
        return "none"
    labels = []
    for bit, name in ((1, "nonfinite"), (2, "prograde_h<=0"), (4, "semi_major_a>=5"), (8, "ecc>0.44"), (16, "bin_ratio>0.21")):
        if mask & bit:
            labels.append(name)
    return "|".join(labels)


def run_analyze() -> None:
    """Execute complete Part B1 + B2 analysis across all 136 planned runs (with clean guard-stop tracking)."""
    starts = load_starts()
    plan = load_plan()
    so_path = compile_kernel_s21()
    lib = load_lib_s21(so_path)
    bg5121 = eval_bg_256_1720_1740(lib)

    loaded: Dict[str, Dict[str, Any]] = {}
    reuse_rows = []
    qual_rows = []
    replay_rows = []
    guard_rows = []

    for pr in plan:
        st = starts[pr["id"]]
        if pr["allow_s20_reuse"] == 1:
            path = s20_archive_path_for(pr, st)
            src_kind = "s20_reuse"
        else:
            path = RUNS_DIR / f"{pr['run']}.npz"
            src_kind = "s21_fresh"
        assert path.exists(), f"Missing required run file: {path}"
        fsha = sha256_file(path)
        with np.load(path) as z:
            ye = z["y_edges"].copy()
            Me = z["M_edges"].copy()
            xe = z["xi_edges"].copy()
            yd = z["y_dense"].copy()
            Md = z["M_dense"].copy()
            xd = z["xi_dense"].copy()
            comp = int(z["completed_segs"])
            gh = int(z["total_guards"])
            gr = int(z["guard_reason"])
            nst = int(z["total_steps"])
            wall = float(z["wall_sec"])

        if gh == 0:
            assert comp == 20 and gr == 0
        else:
            assert comp < 20 and gr != 0
        assert np.array_equal(ye[0].view(np.uint64), st["z"].view(np.uint64))
        assert np.array_equal(xe[0].view(np.uint64), st["v"].view(np.uint64))

        if src_kind == "s20_reuse":
            reuse_rows.append({
                "run": pr["run"], "id": pr["id"], "n": pr["n"], "arm": pr["arm"],
                "s20_file": str(path.relative_to(REPO)), "s20_sha256": fsha,
                "init_z_diff_bits": 0, "init_v_diff_bits": 0, "guards": gh,
            })

        # Quality summary over completed edges 0..comp
        symp_list = []
        cond_list = []
        col_rel_list = []
        col_abs_list = []
        for k in range(comp + 1):
            Jp = Me[k] * (UNITS[:, None] / UNITS[None, :])
            symp_list.append(float(np.linalg.norm(Jp.T @ OMEGA_SYMP @ Jp - OMEGA_SYMP)))
            sv = np.linalg.svd(Me[k], compute_uv=False)
            cond_list.append(float(sv[0] / sv[-1]))
            mv = Me[k] @ st["v"]
            col_abs_list.append(float(np.linalg.norm(xe[k] - mv)))
            col_rel_list.append(float(np.linalg.norm(xe[k] - mv) / np.linalg.norm(xe[k])))

        # Record orbital diagnostics for guard-stopped runs
        if gh > 0:
            n_dense_valid = comp * 256
            y_val = np.vstack([ye[0:1], yd[:comp].reshape(n_dense_valid, 4)])
            bg_val = bg5121[: n_dense_valid + 1]
            cm_v = 0.5 * (bg_val[:, 0:4] + bg_val[:, 4:8])
            rel_v = y_val - cm_v
            r_v = np.hypot(rel_v[:, 0], rel_v[:, 1])
            h_v = rel_v[:, 0] * rel_v[:, 3] - rel_v[:, 1] * rel_v[:, 2]
            inv_a_v = 2.0 / r_v - (rel_v[:, 2] ** 2 + rel_v[:, 3] ** 2) / MU_ASTRO
            a_v = 1.0 / inv_a_v
            ex_v = rel_v[:, 3] * h_v / MU_ASTRO - rel_v[:, 0] / r_v
            ey_v = -rel_v[:, 2] * h_v / MU_ASTRO - rel_v[:, 1] / r_v
            e_v = np.hypot(ex_v, ey_v)
            r12_v = np.hypot(bg_val[:, 4] - bg_val[:, 0], bg_val[:, 5] - bg_val[:, 1])
            br_v = 0.5 * r12_v * inv_a_v
            guard_rows.append({
                "run": pr["run"], "id": pr["id"], "center": st["center"], "history": st["history"],
                "provider": st["provider"], "phase": st["phase"], "n": pr["n"], "arm": pr["arm"],
                "lam": pr["lam"], "completed_segs": comp, "total_steps": nst,
                "stop_epoch": 1720.0 + float(nst) / float(pr["n"]),
                "guard_reason_mask": gr, "guard_label": decode_guard_reason(gr),
                "max_e_completed": float(np.max(e_v)),
                "min_a_completed": float(np.min(a_v)),
                "max_a_completed": float(np.max(a_v)),
                "max_bin_ratio_completed": float(np.max(br_v)),
                "min_h_completed": float(np.min(h_v)),
            })

        qual_rows.append({
            "run": pr["run"], "id": pr["id"], "center": st["center"], "history": st["history"],
            "provider": st["provider"], "phase": st["phase"], "n": pr["n"], "arm": pr["arm"],
            "lam": pr["lam"], "source_kind": src_kind, "file_sha256": fsha,
            "completed_segs": comp, "total_guards": gh, "guard_reason": gr,
            "guard_label": decode_guard_reason(gr),
            "total_steps": nst, "wall_sec": wall,
            "symp_max": max(symp_list), "symp_1740": symp_list[20] if comp == 20 else float("nan"),
            "cond_max": max(cond_list), "col_abs_max": max(col_abs_list), "col_rel_max": max(col_rel_list),
        })

        loaded[pr["run"]] = {
            "pr": pr, "st": st, "ye": ye, "Me": Me, "xe": xe, "yd": yd, "Md": Md, "xd": xd,
            "comp": comp, "gh": gh, "gr": gr,
        }

        # Mandatory Stage 20 half-strength replay comparison for j=1,3 ref r16
        if pr["id"] in ("j1_ref", "j3_ref") and pr["arm"] == "r16":
            s20_p = s20_archive_path_for(pr, st)
            with np.load(s20_p) as z20:
                dy_e = float(np.max(np.abs(ye - z20["y_edges"])))
                dM_e = float(np.max(np.abs(Me - z20["M_edges"])))
                dx_e = float(np.max(np.abs(xe - z20["xi_edges"])))
                dx_d_rel = float(np.linalg.norm(xd - z20["xi_dense"]) / np.linalg.norm(z20["xi_dense"]))
                A_new = st["sqrt1ma2"] * (Me[20] @ st["t"])
                B_new = st["alpha"] * (Me[20] @ st["n"])
                A_old = st["sqrt1ma2"] * (z20["M_edges"][20] @ st["t"])
                B_old = st["alpha"] * (z20["M_edges"][20] @ st["n"])
                q_new = math.log(float(np.linalg.norm(A_new) / np.linalg.norm(B_new)))
                q_old = math.log(float(np.linalg.norm(A_old) / np.linalg.norm(B_old)))
                replay_rows.append({
                    "run": pr["run"], "id": pr["id"], "n": pr["n"],
                    "s20_file": str(s20_p.relative_to(REPO)), "s20_sha256": sha256_file(s20_p),
                    "max_abs_y_edges": dy_e, "max_abs_M_edges": dM_e, "max_abs_xi_edges": dx_e,
                    "rel_xi_dense": dx_d_rel, "q_1740_new": q_new, "q_1740_s20": q_old,
                    "abs_dq_1740": abs(q_new - q_old),
                })

    pd.DataFrame(reuse_rows).to_csv(DATA_DIR / "b_reuse_manifest.csv", index=False)
    pd.DataFrame(qual_rows).to_csv(DATA_DIR / "b_variational_quality.csv", index=False)
    pd.DataFrame(replay_rows).to_csv(DATA_DIR / "b_mandatory_s20_replay_cmp.csv", index=False)
    pd.DataFrame(guard_rows).to_csv(DATA_DIR / "b_guard_events.csv", index=False)

    # Compute window metrics for all 136 runs x 4 windows + cross-grid 96k vs 128k gate
    metric_rows = []
    edge_rows = []
    win_req_seg = {"1740": 20, "late": 20, "1730": 10, "full": 20}
    slices = {
        "1740": slice(5120, 5121),
        "late": slice(15 * 256 + 1, 5121),
        "1730": slice(10 * 256, 10 * 256 + 1),
        "full": slice(1, 5121),
    }

    for pr in plan:
        d = loaded[pr["run"]]
        st = d["st"]
        comp = d["comp"]
        v0_ctrl = starts[f"j{st['center']}_ref"]["v"]

        y_all = np.vstack([d["ye"][0:1], d["yd"].reshape(5120, 4)])
        M_all = np.vstack([d["Me"][0:1], d["Md"].reshape(5120, 4, 4)])
        x_all = np.vstack([d["xe"][0:1], d["xd"].reshape(5120, 4)])

        for wname, sl in slices.items():
            if comp >= win_req_seg[wname] and d["gh"] == 0:
                m = compute_window_metrics(
                    y_all[sl], M_all[sl], x_all[sl], bg5121[sl],
                    st["t"], st["n"], st["v"], st["alpha"], st["sqrt1ma2"], v0_ctrl,
                )
                status = "completed"
            else:
                m = {
                    "a1": float("nan"), "b1": float("nan"), "ln_a1": float("nan"), "ln_b1": float("nan"),
                    "q": float("nan"), "rho": float("nan"), "delta_deg": float("nan"), "rho2_id_err": float("nan"),
                    "proj2_A": float("nan"), "proj2_B": float("nan"), "G_AB": float("nan"), "G_D": float("nan"),
                    "col_abs": float("nan"), "col_rel": float("nan"),
                    "rho_le_0p02": False, "phase_dom_ge_0p90": False,
                    "ctrl_cn": float(np.dot(v0_ctrl, st["n"])),
                    "ctrl_a1": float("nan"), "ctrl_b1": float("nan"), "ctrl_ln_a1": float("nan"), "ctrl_ln_b1": float("nan"),
                    "ctrl_q": float("nan"), "ctrl_rho": float("nan"), "ctrl_delta_deg": float("nan"), "ctrl_rho2_id_err": float("nan"),
                    "ctrl_proj2_A": float("nan"), "ctrl_proj2_B": float("nan"), "ctrl_G_AB": float("nan"), "ctrl_G_D": float("nan"),
                    "ctrl_rho_le_0p02": False, "ctrl_phase_dom_ge_0p90": False,
                }
                status = f"guard_stopped_seg{1720 + comp}"
            metric_rows.append({
                "run": pr["run"], "id": pr["id"], "center": st["center"], "history": st["history"],
                "provider": st["provider"], "phase": st["phase"], "dM": st["dM"], "dvarpi": st["dvarpi"],
                "dphi10": st["dphi10"], "dtheta": st["dtheta"], "n": pr["n"], "arm": pr["arm"],
                "lam": pr["lam"], "window": wname, "status": status, "completed_segs": comp, **m,
            })

        if st["phase"] == "ref":
            for seg_k in range(comp + 1):
                sl = slice(seg_k * 256, seg_k * 256 + 1)
                m = compute_window_metrics(
                    y_all[sl], M_all[sl], x_all[sl], bg5121[sl],
                    st["t"], st["n"], st["v"], st["alpha"], st["sqrt1ma2"], v0_ctrl,
                )
                edge_rows.append({
                    "run": pr["run"], "id": pr["id"], "center": st["center"], "history": st["history"],
                    "provider": st["provider"], "n": pr["n"], "arm": pr["arm"], "lam": pr["lam"],
                    "epoch": 1720 + seg_k, "q": m["q"], "a1": m["a1"], "b1": m["b1"], "rho": m["rho"], "G_D": m["G_D"],
                })

    mdf = pd.DataFrame(metric_rows)

    grid_rel_map: Dict[Tuple[str, str, str], Tuple[float, float, bool]] = {}
    for (sid, arm, wname), grp in mdf.groupby(["id", "arm", "window"]):
        r96 = grp[grp["n"] == 96000].iloc[0]
        r128 = grp[grp["n"] == 128000].iloc[0]
        if r96["status"] != "completed" or r128["status"] != "completed":
            grid_rel_map[(sid, arm, wname)] = (float("nan"), float("nan"), False)
            continue
        d96 = loaded[r96["run"]]
        d128 = loaded[r128["run"]]
        sl = slices[wname]
        x96 = np.vstack([d96["xe"][0:1], d96["xd"].reshape(5120, 4)])[sl]
        x128 = np.vstack([d128["xe"][0:1], d128["xd"].reshape(5120, 4)])[sl]
        d_abs = float(np.linalg.norm(x96 - x128) / math.sqrt(len(x128)))
        d_rel = float(np.linalg.norm(x96 - x128) / np.linalg.norm(x128))
        cls_match = bool(r96["rho_le_0p02"] == r128["rho_le_0p02"] and r96["phase_dom_ge_0p90"] == r128["phase_dom_ge_0p90"])
        grid_rel_map[(sid, arm, wname)] = (d_abs, d_rel, cls_match)

    mdf["grid_D_abs"] = [grid_rel_map[(r["id"], r["arm"], r["window"])][0] for _, r in mdf.iterrows()]
    mdf["grid_D_rel"] = [grid_rel_map[(r["id"], r["arm"], r["window"])][1] for _, r in mdf.iterrows()]
    mdf["grid_class_match"] = [grid_rel_map[(r["id"], r["arm"], r["window"])][2] for _, r in mdf.iterrows()]
    mdf["qualified_common"] = (
        (mdf["status"] == "completed")
        & (mdf["a1"] > 1e-12) & (mdf["b1"] > 1e-12) & (mdf["G_D"] > 1e-12)
        & (mdf["col_rel"] <= 0.01) & (mdf["grid_D_rel"] <= 0.10) & mdf["grid_class_match"]
    )
    mdf.to_csv(DATA_DIR / "b_metrics_all.csv", index=False)
    pd.DataFrame(edge_rows).to_csv(DATA_DIR / "b_edges_all.csv", index=False)

    # ======================================================================
    # B1-1: 7-point strength slopes, slope reversals, and ALL rho=0.02 brackets
    # ======================================================================
    slope_rows = []
    bracket_rows = []
    for sid in ("j0_ref", "j1_ref", "j2_ref", "j3_ref"):
        st = starts[sid]
        for wname in WINDOWS:
            sub96 = mdf[(mdf["id"] == sid) & (mdf["window"] == wname) & (mdf["n"] == 96000) & (mdf["arm"].isin([a for a, _ in LAM7_ARMS]))].set_index("arm")
            sub128 = mdf[(mdf["id"] == sid) & (mdf["window"] == wname) & (mdf["n"] == 128000) & (mdf["arm"].isin([a for a, _ in LAM7_ARMS]))].set_index("arm")
            # Adjacent slopes
            prev_slopes = {}
            for k in range(len(LAM7_ARMS) - 1):
                aL, lamL = LAM7_ARMS[k]
                aR, lamR = LAM7_ARMS[k + 1]
                dlam = lamR - lamL
                row_s: Dict[str, Any] = {
                    "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                    "window": wname, "interval": f"{aL}-{aR}", "lam_L": lamL, "lam_R": lamR, "dlam": dlam,
                }
                for col in ("q", "ln_a1", "ln_b1", "rho", "G_D"):
                    s96 = (float(sub96.loc[aR, col]) - float(sub96.loc[aL, col])) / dlam
                    s128 = (float(sub128.loc[aR, col]) - float(sub128.loc[aL, col])) / dlam
                    sgn, res_ok, dg = resolved_sign(s96, s128)
                    row_s[f"slope_{col}_128k"] = s128
                    row_s[f"slope_{col}_dgrid"] = dg
                    row_s[f"slope_{col}_sign"] = sgn
                    row_s[f"slope_{col}_rev_prev"] = bool(k > 0 and prev_slopes[col] * s128 < 0.0)
                    prev_slopes[col] = s128
                slope_rows.append(row_s)

            # rho = 0.02 exact equalities & sign-change brackets
            for n_steps, sub in ((96000, sub96), (128000, sub128)):
                rhos = [(a, lam, float(sub.loc[a, "rho"])) for a, lam in LAM7_ARMS]
                found = False
                for a, lam, rv in rhos:
                    if rv == 0.02:
                        found = True
                        bracket_rows.append({
                            "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                            "window": wname, "n": n_steps, "kind": "exact_sample_eq",
                            "arm_L": a, "arm_R": a, "lam_L": lam, "lam_R": lam, "rho_L": rv, "rho_R": rv,
                        })
                for k in range(len(rhos) - 1):
                    aL, lamL, rL = rhos[k]
                    aR, lamR, rR = rhos[k + 1]
                    if (rL - 0.02) * (rR - 0.02) < 0.0:
                        found = True
                        bracket_rows.append({
                            "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                            "window": wname, "n": n_steps, "kind": "strict_bracket",
                            "arm_L": aL, "arm_R": aR, "lam_L": lamL, "lam_R": lamR, "rho_L": rL, "rho_R": rR,
                        })
                if not found:
                    bracket_rows.append({
                        "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                        "window": wname, "n": n_steps, "kind": "no_crossing",
                        "arm_L": "", "arm_R": "", "lam_L": float("nan"), "lam_R": float("nan"),
                        "rho_L": rhos[0][2], "rho_R": rhos[-1][2],
                    })

    pd.DataFrame(slope_rows).to_csv(DATA_DIR / "b1_strength_slopes.csv", index=False)
    pd.DataFrame(bracket_rows).to_csv(DATA_DIR / "b1_rho002_brackets.csv", index=False)

    # ======================================================================
    # B1-2: Curvature decomposition on {0, 1/4, 1/2, 3/4, 1} & endpoint-line residuals
    # ======================================================================
    curv_rows = []
    resid_rows = []
    for sid in ("j0_ref", "j1_ref", "j2_ref", "j3_ref"):
        st = starts[sid]
        for wname in WINDOWS:
            s96 = mdf[(mdf["id"] == sid) & (mdf["window"] == wname) & (mdf["n"] == 96000)].set_index("arm")
            s128 = mdf[(mdf["id"] == sid) & (mdf["window"] == wname) & (mdf["n"] == 128000)].set_index("arm")

            def _curv_calc(sub: pd.DataFrame) -> Dict[str, float]:
                out_c: Dict[str, float] = {}
                for col in ("q", "ln_a1", "ln_b1", "rho"):
                    vals = [float(sub.loc[a, col]) for a, _ in LAM5_EVEN]
                    out_c[f"d2_{col}_025"] = vals[2] - 2.0 * vals[1] + vals[0]
                    out_c[f"d2_{col}_050"] = vals[3] - 2.0 * vals[2] + vals[1]
                    out_c[f"d2_{col}_075"] = vals[4] - 2.0 * vals[3] + vals[2]
                    out_c[f"C_{col}"] = vals[2] - 0.5 * (vals[0] + vals[4])
                # Exact length vs log-transform curvature for a1 and b1
                for ch in ("a1", "b1"):
                    u0, u05, u1 = float(sub.loc["r00", ch]), float(sub.loc["r16", ch]), float(sub.loc["r32", ch])
                    c_len = math.log(2.0 * u05 / (u0 + u1))
                    c_log = math.log((u0 + u1) / (2.0 * math.sqrt(u0 * u1)))
                    out_c[f"C_len_{ch}"] = c_len
                    out_c[f"C_log_{ch}"] = c_log
                    out_c[f"C_ln_{ch}_id_err"] = abs((c_len + c_log) - out_c[f"C_ln_{ch}"])
                out_c["dC_len"] = out_c["C_len_a1"] - out_c["C_len_b1"]
                out_c["dC_log"] = out_c["C_log_a1"] - out_c["C_log_b1"]
                out_c["C_q_id_err"] = abs((out_c["C_ln_a1"] - out_c["C_ln_b1"]) - out_c["C_q"])
                out_c["dC_len_share_of_Cq"] = out_c["dC_len"] / out_c["C_q"] if abs(out_c["C_q"]) > 1e-12 else float("nan")
                return out_c

            c96 = _curv_calc(s96)
            c128 = _curv_calc(s128)
            row_c: Dict[str, Any] = {
                "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                "window": wname, **c128,
            }
            for key in ("d2_q_025", "d2_q_050", "d2_q_075", "C_q", "C_ln_a1", "C_ln_b1", "dC_len", "dC_log", "C_rho"):
                sgn, ok, dg = resolved_sign(c96[key], c128[key])
                row_c[f"{key}_dgrid"] = dg
                row_c[f"{key}_sign"] = sgn
            curv_rows.append(row_c)

            # Endpoint-line residuals at all 5 interior lambda values
            for arm, lam in LAM7_ARMS[1:-1]:
                rrow: Dict[str, Any] = {
                    "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                    "window": wname, "arm": arm, "lam": lam,
                }
                for col in ("q", "ln_a1", "ln_b1", "rho"):
                    r96_v = float(s96.loc[arm, col]) - ((1.0 - lam) * float(s96.loc["r00", col]) + lam * float(s96.loc["r32", col]))
                    r128_v = float(s128.loc[arm, col]) - ((1.0 - lam) * float(s128.loc["r00", col]) + lam * float(s128.loc["r32", col]))
                    sgn, ok, dg = resolved_sign(r96_v, r128_v)
                    rrow[f"resid_{col}_128k"] = r128_v
                    rrow[f"resid_{col}_dgrid"] = dg
                    rrow[f"resid_{col}_sign"] = sgn
                dq_tot = float(s128.loc["r32", "q"]) - float(s128.loc["r00", "q"])
                rrow["frac_progress_q"] = (float(s128.loc[arm, "q"]) - float(s128.loc["r00", "q"])) / dq_tot if abs(dq_tot) > 1e-12 else float("nan")
                resid_rows.append(rrow)

    pd.DataFrame(curv_rows).to_csv(DATA_DIR / "b1_curvature_decomp.csv", index=False)
    pd.DataFrame(resid_rows).to_csv(DATA_DIR / "b1_endpoint_residuals.csv", index=False)

    # ======================================================================
    # B1-3: Early/Late timing first-10-segment check & 2x2 interaction
    # ======================================================================
    first10_rows = []
    for sid in ("j1_ref", "j3_ref"):
        for n_steps in (96000, 128000):
            d_ret = loaded[f"{sid}_{n_steps}_r00"]
            d_ful = loaded[f"{sid}_{n_steps}_r32"]
            d_ear = loaded[f"{sid}_{n_steps}_early"]
            d_lat = loaded[f"{sid}_{n_steps}_late"]
            for pair_name, a, b in (("early_vs_full", d_ear, d_ful), ("late_vs_retained", d_lat, d_ret)):
                e_y = float(np.max(np.abs(a["ye"][:11] - b["ye"][:11])))
                e_M = float(np.max(np.abs(a["Me"][:11] - b["Me"][:11])))
                e_x = float(np.max(np.abs(a["xe"][:11] - b["xe"][:11])))
                d_x_rel = float(np.linalg.norm(a["xd"][:10] - b["xd"][:10]) / np.linalg.norm(b["xd"][:10]))
                first10_rows.append({
                    "id": sid, "n": n_steps, "comparison": pair_name,
                    "max_abs_y_0_10": e_y, "max_abs_M_0_10": e_M, "max_abs_xi_0_10": e_x, "rel_xi_dense_0_9": d_x_rel,
                })
    pd.DataFrame(first10_rows).to_csv(DATA_DIR / "b1_timing_first10_check.csv", index=False)

    inter_rows = []
    for sid in ("j1_ref", "j3_ref"):
        st = starts[sid]
        for wname in WINDOWS:
            s96 = mdf[(mdf["id"] == sid) & (mdf["window"] == wname) & (mdf["n"] == 96000)].set_index("arm")
            s128 = mdf[(mdf["id"] == sid) & (mdf["window"] == wname) & (mdf["n"] == 128000)].set_index("arm")
            for col in ("q", "ln_a1", "ln_b1", "rho", "G_D"):
                def _tstats(sub: pd.DataFrame) -> Dict[str, float]:
                    v0 = float(sub.loc["r00", col])
                    ve = float(sub.loc["early", col])
                    vl = float(sub.loc["late", col])
                    vf = float(sub.loc["r32", col])
                    return {
                        "retained": v0, "early": ve, "late": vl, "full": vf,
                        "E_early": ve - v0, "E_late": vl - v0, "E_full": vf - v0,
                        "full_minus_early": vf - ve, "full_minus_late": vf - vl,
                        "interaction_I": vf - ve - vl + v0,
                    }
                t96 = _tstats(s96)
                t128 = _tstats(s128)
                row_i: Dict[str, Any] = {
                    "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                    "window": wname, "metric": col, **t128,
                }
                for k in ("E_early", "E_late", "E_full", "full_minus_early", "full_minus_late", "interaction_I"):
                    sgn, ok, dg = resolved_sign(t96[k], t128[k])
                    row_i[f"{k}_dgrid"] = dg
                    row_i[f"{k}_sign"] = sgn
                inter_rows.append(row_i)
    pd.DataFrame(inter_rows).to_csv(DATA_DIR / "b1_timing_interaction.csv", index=False)

    # ======================================================================
    # B2: Phase shifts (dM, dvarpi), matched dphi10=+-90 pairs, & direction control
    # ======================================================================
    b2_ids = [sid for sid in starts if starts[sid]["center"] in (1, 3)]
    b2_df = mdf[(mdf["id"].isin(b2_ids)) & (mdf["arm"].isin(("r00", "r16", "r32")))].copy()
    b2_df.to_csv(DATA_DIR / "b2_phase_primary_and_control.csv", index=False)

    b2_sum_rows = []
    for sid in b2_ids:
        st = starts[sid]
        ref_id = f"j{st['center']}_ref"
        for wname in WINDOWS:
            s96 = b2_df[(b2_df["id"] == sid) & (b2_df["window"] == wname) & (b2_df["n"] == 96000)].set_index("arm")
            s128 = b2_df[(b2_df["id"] == sid) & (b2_df["window"] == wname) & (b2_df["n"] == 128000)].set_index("arm")
            r96 = b2_df[(b2_df["id"] == ref_id) & (b2_df["window"] == wname) & (b2_df["n"] == 96000)].set_index("arm")
            r128 = b2_df[(b2_df["id"] == ref_id) & (b2_df["window"] == wname) & (b2_df["n"] == 128000)].set_index("arm")

            def _pblock(sub: pd.DataFrame, pref: str = "") -> Dict[str, float]:
                q0, q05, q1 = float(sub.loc["r00", f"{pref}q"]), float(sub.loc["r16", f"{pref}q"]), float(sub.loc["r32", f"{pref}q"])
                rho0, rho05, rho1 = float(sub.loc["r00", f"{pref}rho"]), float(sub.loc["r16", f"{pref}rho"]), float(sub.loc["r32", f"{pref}rho"])
                dq = q1 - q0
                cq = q05 - 0.5 * (q0 + q1)
                return {
                    f"{pref}q0": q0, f"{pref}q05": q05, f"{pref}q1": q1,
                    f"{pref}dq": dq, f"{pref}Cq": cq,
                    f"{pref}progress_05": (q05 - q0) / dq if abs(dq) > 1e-12 else float("nan"),
                    f"{pref}rho0": rho0, f"{pref}rho05": rho05, f"{pref}rho1": rho1,
                    f"{pref}drho": rho1 - rho0,
                    f"{pref}min_proj2": min(float(sub[f"{pref}proj2_A"].min()), float(sub[f"{pref}proj2_B"].min())),
                }

            p96, p128 = _pblock(s96, ""), _pblock(s128, "")
            c96, c128 = _pblock(s96, "ctrl_"), _pblock(s128, "ctrl_")
            rp96, rp128 = _pblock(r96, ""), _pblock(r128, "")
            rc96, rc128 = _pblock(r96, "ctrl_"), _pblock(r128, "ctrl_")

            row_b: Dict[str, Any] = {
                "id": sid, "center": st["center"], "history": st["history"], "provider": st["provider"],
                "phase": st["phase"], "dM": st["dM"], "dvarpi": st["dvarpi"], "dphi10": st["dphi10"], "dtheta": st["dtheta"],
                "window": wname, "ctrl_cn": float(s128.loc["r00", "ctrl_cn"]),
                **p128, **c128,
                "dq_minus_ref": p128["dq"] - rp128["dq"],
                "Cq_minus_ref": p128["Cq"] - rp128["Cq"],
                "ctrl_dq_minus_ref": c128["ctrl_dq"] - rc128["ctrl_dq"],
                "ctrl_Cq_minus_ref": c128["ctrl_Cq"] - rc128["ctrl_Cq"],
                "rho1_minus_ref": p128["rho1"] - rp128["rho1"],
            }
            for k, v96_k, v128_k in (
                ("dq", p96["dq"], p128["dq"]),
                ("Cq", p96["Cq"], p128["Cq"]),
                ("ctrl_dq", c96["ctrl_dq"], c128["ctrl_dq"]),
                ("ctrl_Cq", c96["ctrl_Cq"], c128["ctrl_Cq"]),
                ("dq_minus_ref", p96["dq"] - rp96["dq"], p128["dq"] - rp128["dq"]),
                ("Cq_minus_ref", p96["Cq"] - rp96["Cq"], p128["Cq"] - rp128["Cq"]),
            ):
                sgn, ok, dg = resolved_sign(v96_k, v128_k)
                row_b[f"{k}_dgrid"] = dg
                row_b[f"{k}_sign"] = sgn
            b2_sum_rows.append(row_b)

    b2_sum_df = pd.DataFrame(b2_sum_rows)
    b2_sum_df.to_csv(DATA_DIR / "b2_phase_shifts_and_curvature.csv", index=False)

    # Matched dphi10 = +-90 deg pairs: (mL-, w-) and (mL+, w+)
    pair_rows = []
    for c in (1, 3):
        hist = "C128" if c == 1 else "N96"
        for dphi_tag, m_phase, w_phase in (("-90", "mL-", "w-"), ("+90", "mL+", "w+")):
            id_m, id_w = f"j{c}_{m_phase}", f"j{c}_{w_phase}"
            for wname in WINDOWS:
                m128 = b2_sum_df[(b2_sum_df["id"] == id_m) & (b2_sum_df["window"] == wname)].iloc[0]
                w128 = b2_sum_df[(b2_sum_df["id"] == id_w) & (b2_sum_df["window"] == wname)].iloc[0]
                # Recompute 96k diffs for exact resolved-sign test
                sm96 = b2_df[(b2_df["id"] == id_m) & (b2_df["window"] == wname) & (b2_df["n"] == 96000)].set_index("arm")
                sw96 = b2_df[(b2_df["id"] == id_w) & (b2_df["window"] == wname) & (b2_df["n"] == 96000)].set_index("arm")
                dq_m96 = float(sm96.loc["r32", "q"]) - float(sm96.loc["r00", "q"])
                dq_w96 = float(sw96.loc["r32", "q"]) - float(sw96.loc["r00", "q"])
                cq_m96 = float(sm96.loc["r16", "q"]) - 0.5 * (float(sm96.loc["r00", "q"]) + float(sm96.loc["r32", "q"]))
                cq_w96 = float(sw96.loc["r16", "q"]) - 0.5 * (float(sw96.loc["r00", "q"]) + float(sw96.loc["r32", "q"]))
                r1_m96, r1_w96 = float(sm96.loc["r32", "rho"]), float(sw96.loc["r32", "rho"])

                cdq_m96 = float(sm96.loc["r32", "ctrl_q"]) - float(sm96.loc["r00", "ctrl_q"])
                cdq_w96 = float(sw96.loc["r32", "ctrl_q"]) - float(sw96.loc["r00", "ctrl_q"])

                diff_dq_128 = float(m128["dq"]) - float(w128["dq"])
                diff_cq_128 = float(m128["Cq"]) - float(w128["Cq"])
                diff_r1_128 = float(m128["rho1"]) - float(w128["rho1"])
                diff_cdq_128 = float(m128["ctrl_dq"]) - float(w128["ctrl_dq"])

                s_dq, _, dg_dq = resolved_sign(dq_m96 - dq_w96, diff_dq_128)
                s_cq, _, dg_cq = resolved_sign(cq_m96 - cq_w96, diff_cq_128)
                s_r1, _, dg_r1 = resolved_sign(r1_m96 - r1_w96, diff_r1_128)
                s_cdq, _, dg_cdq = resolved_sign(cdq_m96 - cdq_w96, diff_cdq_128)

                pair_rows.append({
                    "center": c, "history": hist, "provider": "N", "dphi10_deg": dphi_tag,
                    "window": wname, "id_mL": id_m, "id_w": id_w,
                    "dq_mL": float(m128["dq"]), "dq_w": float(w128["dq"]), "dq_mL_minus_w": diff_dq_128, "dq_diff_dgrid": dg_dq, "dq_diff_sign": s_dq,
                    "Cq_mL": float(m128["Cq"]), "Cq_w": float(w128["Cq"]), "Cq_mL_minus_w": diff_cq_128, "Cq_diff_dgrid": dg_cq, "Cq_diff_sign": s_cq,
                    "rho1_mL": float(m128["rho1"]), "rho1_w": float(w128["rho1"]), "rho1_mL_minus_w": diff_r1_128, "rho1_diff_dgrid": dg_r1, "rho1_diff_sign": s_r1,
                    "ctrl_dq_mL": float(m128["ctrl_dq"]), "ctrl_dq_w": float(w128["ctrl_dq"]), "ctrl_dq_mL_minus_w": diff_cdq_128, "ctrl_dq_diff_dgrid": dg_cdq, "ctrl_dq_diff_sign": s_cdq,
                })
    pd.DataFrame(pair_rows).to_csv(DATA_DIR / "b2_matched_phi10_pairs.csv", index=False)

    # Top-level summary JSON
    comp_mdf = mdf[mdf["status"] == "completed"]
    summary = {
        "timestamp_perth": datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "total_runs_analyzed": len(plan),
        "completed_runs": int(sum(1 for r in qual_rows if r["completed_segs"] == 20 and r["total_guards"] == 0)),
        "guard_stopped_runs": int(len(guard_rows)),
        "guard_stopped_list": [f"{r['run']} (seg {1720+r['completed_segs']}, {r['guard_label']})" for r in guard_rows],
        "reused_s20_runs": len(reuse_rows),
        "fresh_s21_runs": len(plan) - len(reuse_rows),
        "all_completed_qualified_common": bool(comp_mdf["qualified_common"].all()),
        "max_col_rel_completed": float(comp_mdf["col_rel"].max()),
        "max_grid_D_rel_completed": float(comp_mdf["grid_D_rel"].max()),
        "max_rho2_id_err_primary": float(comp_mdf["rho2_id_err"].max()),
        "max_rho2_id_err_ctrl": float(comp_mdf["ctrl_rho2_id_err"].max()),
        "max_symp_1740_completed": float(max(r["symp_1740"] for r in qual_rows if math.isfinite(r["symp_1740"]))),
        "max_mandatory_replay_abs_dq": float(max(r["abs_dq_1740"] for r in replay_rows)),
        "max_first10_rel_xi": float(max(r["rel_xi_dense_0_9"] for r in first10_rows)),
        "max_Cq_identity_err": float(max(r["C_q_id_err"] for r in curv_rows)),
        "max_Cln_identity_err": float(max(max(r["C_ln_a1_id_err"], r["C_ln_b1_id_err"]) for r in curv_rows)),
    }
    (DATA_DIR / "b_analysis_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", required=True, choices=("preflight", "run_wave", "analyze"))
    parser.add_argument("--grid", type=int, default=96000)
    parser.add_argument("--start-idx", type=int, default=0)
    parser.add_argument("--end-idx", type=int, default=60)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    if args.mode == "preflight":
        run_preflight()
    elif args.mode == "run_wave":
        run_wave(args.grid, args.start_idx, args.end_idx, args.workers)
    elif args.mode == "analyze":
        run_analyze()


if __name__ == "__main__":
    main()
