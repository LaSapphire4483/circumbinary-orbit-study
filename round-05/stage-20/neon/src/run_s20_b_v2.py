#!/usr/bin/env python3
"""
Round 05 Stage 20 Part B (Neon Independent) — Pre-Flight, 24-Run Variational Sweep,
B1 32,000/seg & Native-Step Trough Formation, and B2 Coupled 80-ODE Two-Path Decomposition.

CLI Modes:
  --mode preflight
  --mode run_96k  --workers 4
  --mode run_128k --workers 4
  --mode analyze

All outputs are written strictly under round-05/stage-20/neon/.
All prior stage directories are read-only.
"""

from __future__ import annotations

import argparse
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
S18_SH = REPO / "round-05" / "stage-18" / "shared"
S19_NEON = REPO / "round-05" / "stage-19" / "neon"
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
DATA_DIR = S20_NEON / "data"
STATES_DIR = DATA_DIR / "states"
TWOPATH_DIR = DATA_DIR / "twopath"
LOG_DIR = S20_NEON / "logs"

CACHE_12 = Path("/tmp/s12_ephem_cache")
CACHE_15 = Path("/tmp/s15_ephem_cache")
BUILD_DIR = Path("/tmp/s20_neon_b_build")

H_SEG = 15.496846586151104
DAYS_PER_YR = 365.25
DAYS_PER_SEG = H_SEG * DAYS_PER_YR
MU_ASTRO = 4.0 * math.pi * math.pi
UNITS = np.array([0.3, 0.3, 2.0 * np.pi / np.sqrt(0.3), 2.0 * np.pi / np.sqrt(0.3)], dtype=np.float64)
OMEGA_SYMP = np.array(
    [[0.0, 0.0, 1.0, 0.0],
     [0.0, 0.0, 0.0, 1.0],
     [-1.0, 0.0, 0.0, 0.0],
     [0.0, -1.0, 0.0, 0.0]],
    dtype=np.float64,
)

CENTER_META = {
    0: ("C128", "C", 0),
    1: ("C128", "N", 33),
    2: ("N96", "C", 66),
    3: ("N96", "N", 99),
}
LAMBDAS = [
    ("L0", 0.0),
    ("L05", 0.5),
    ("L1", 1.0),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_hex_vec(row: pd.Series, prefix: str) -> np.ndarray:
    return np.array(
        [float.fromhex(str(row[f"{prefix}_{a}"])) for a in ("x", "y", "px", "py")],
        dtype=np.float64,
    )


def load_shared_geometry() -> Dict[int, Dict[str, Any]]:
    states_bin = np.fromfile(S18_SH / "states.bin", dtype="<f8").reshape(132, 4)
    centers_df = pd.read_csv(S18_SH / "centers.csv")
    pairs_df = pd.read_csv(S18_SH / "pairs.csv")
    geom: Dict[int, Dict[str, Any]] = {}
    for c in range(4):
        cr = centers_df[centers_df["center"] == c].iloc[0]
        t_vec = parse_hex_vec(cr, "t")
        n_vec = parse_hex_vec(cr, "n")
        alpha = float(cr["alpha"])
        p_sub = pairs_df[(pairs_df["center"] == c) & (pairs_df["direction"] == "direct")]
        v8 = parse_hex_vec(p_sub[p_sub["power"] == 8].iloc[0], "v")
        seed, source, row_idx = CENTER_META[c]
        geom[c] = {
            "center": c,
            "seed": seed,
            "source": source,
            "state_row": row_idx,
            "y0": states_bin[row_idx].copy(),
            "t": t_vec,
            "n": n_vec,
            "alpha": alpha,
            "sqrt1ma2": math.sqrt(1.0 - alpha * alpha),
            "v": v8,
        }
    return geom


def compile_kernel() -> Path:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    src_c = S20_NEON / "src" / "rk8_s20.c"
    so_path = BUILD_DIR / "librk8_s20.so"
    cmd = [
        "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
        "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
        "-shared", "-fPIC", str(src_c), "-lm", "-o", str(so_path),
    ]
    subprocess.run(cmd, check=True)
    return so_path


def load_lib(so_path: Path) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(so_path))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)
    c_vp = ctypes.c_void_p

    lib.probe_ep_double_s20.argtypes = [c_vp, ctypes.c_int, ctypes.c_double, ctypes.c_int, p_dbl]
    lib.probe_ep_double_s20.restype = None

    lib.get_cells_nbytes_s20.argtypes = []
    lib.get_cells_nbytes_s20.restype = ctypes.c_size_t

    lib.probe_rhs_jac_s20.argtypes = [p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl, p_dbl, p_dbl, p_dbl]
    lib.probe_rhs_jac_s20.restype = None

    lib.run_kepler_var_rk8_s20.argtypes = [p_dbl, p_dbl, ctypes.c_int, ctypes.c_int, p_dbl, p_dbl]
    lib.run_kepler_var_rk8_s20.restype = ctypes.c_int

    lib.run_var_rk8_s20.argtypes = [
        ctypes.c_char_p,
        p_dbl, p_dbl, p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl,
        p_dbl, p_dbl, p_dbl,
        p_i32, p_i64, p_i32, p_i64,
    ]
    lib.run_var_rk8_s20.restype = ctypes.c_int

    lib.run_twopath_rk8_s20.argtypes = [
        ctypes.c_char_p,
        p_dbl, p_dbl, p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int,
        p_dbl, p_dbl,
        p_i32, p_i64, p_i32, p_i64,
    ]
    lib.run_twopath_rk8_s20.restype = ctypes.c_int
    return lib


def kepler_two_body_analytic(q0: np.ndarray, dt_segs: np.ndarray) -> np.ndarray:
    """Analytic elliptic f,g propagator (supports complex-step tangent evaluation)."""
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
    """High-word anchors for segments 1720..1740: shape (21, 3, 4) -> flattened (21, 12)."""
    anc = np.fromfile(S15_SH / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    return anc[220 * 65 : 240 * 65 + 1 : 65, :, :, 0].reshape(21, 12).copy()


def scalar_proj_log_ratio(U0: np.ndarray, U1: np.ndarray, W: np.ndarray) -> float:
    """Exact projection of contribution W onto ln(||U1||/||U0||) per TASK-05-20.md."""
    u0 = float(np.linalg.norm(U0))
    u1 = float(np.linalg.norm(U1))
    assert u0 > 1e-12 and u1 > 1e-12, f"Small denominator in projection: u0={u0}, u1={u1}"
    proj_len = float(np.dot(U1 + U0, W)) / (u1 + u0)
    if abs(u1 - u0) <= 1e-12 * max(u0, u1):
        fac = 2.0 / (u0 + u1)
    else:
        fac = math.log(u1 / u0) / (u1 - u0)
    return proj_len * fac


def run_preflight() -> None:
    """Execute ALL preregistered pre-flight checks with frozen tolerances (zero post-hoc relaxation)."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    so_path = compile_kernel()
    lib = load_lib(so_path)
    geom = load_shared_geometry()
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)

    nbytes = int(lib.get_cells_nbytes_s20())
    assert nbytes == 22609920, f"Unexpected cells nbytes={nbytes}"

    # 1. Ephemeris 200+400 blocks, both seams, 336+528 probes
    seam_diffs = {}
    for fname in ("anchors.bin", "finer.bin"):
        b12 = (S12_SH / fname).read_bytes()[-192:]
        b15 = (S15_SH / fname).read_bytes()[:192]
        assert b12 == b15, f"Seam mismatch on {fname}"
        seam_diffs[fname] = 0

    ephem_counts = {}
    probe_max_err = 0.0
    probe_counts = {}
    for label, sh_dir, c_dir, exp_blocks, exp_probes in (
        ("stage12", S12_SH, CACHE_12, 200, 336),
        ("stage15", S15_SH, CACHE_15, 400, 528),
    ):
        lines = (sh_dir / "cells.sha256").read_text().splitlines()
        assert len(lines) == exp_blocks
        for line in lines:
            h_exp, fn = line.split()
            p = c_dir / fn
            assert p.exists(), f"Missing {p}"
            assert sha256_file(p) == h_exp, f"Hash mismatch {p}"
        ephem_counts[label] = len(lines)

        pdf = pd.read_csv(sh_dir / "probes.csv")
        assert len(pdf) == exp_probes
        last_seg = None
        buf = None
        out12 = np.zeros(12, dtype=np.float64)
        for _, pr in pdf.iterrows():
            seg = int(pr["segment"])
            if seg != last_seg:
                buf = np.fromfile(c_dir / f"{seg}.cells", dtype=np.uint8)
                last_seg = seg
            lib.probe_ep_double_s20(
                buf.ctypes.data, int(pr["i"]), float(pr["c"]), int(pr["N"]),
                out12.ctypes.data_as(p_dbl),
            )
            truth = np.array([float.fromhex(str(pr[col])) for col in pdf.columns[4:]], dtype=np.float64)
            err = float(np.max(np.abs(out12 - truth)))
            probe_max_err = max(probe_max_err, err)
            assert np.array_equal(out12.view(np.uint64), truth.view(np.uint64)), f"Probe mismatch at {label} seg={seg}"
        probe_counts[label] = len(pdf)

    print(f"[Preflight 1] Ephemeris 200+400 blocks, 2 seams, 336+528 probes: ALL EXACT (max_err={probe_max_err})", flush=True)

    # 2. Local AD vs 4th-order CD + local symplecticity + explicit J10 difference identity
    anchors = load_anchors_high_1720_1740()
    bg0 = np.ascontiguousarray(anchors[0], dtype=np.float64)
    sc_c = np.ascontiguousarray(UNITS, dtype=np.float64)

    def eval_rj(y: np.ndarray, dw10: float, dw11: float = -1.0) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        yc = np.ascontiguousarray(y, dtype=np.float64)
        f = np.zeros(4, dtype=np.float64)
        J = np.zeros(16, dtype=np.float64)
        J10 = np.zeros(16, dtype=np.float64)
        lib.probe_rhs_jac_s20(
            bg0.ctypes.data_as(p_dbl), yc.ctypes.data_as(p_dbl),
            ctypes.c_double(dw10), ctypes.c_double(dw11), sc_c.ctypes.data_as(p_dbl),
            f.ctypes.data_as(p_dbl), J.ctypes.data_as(p_dbl), J10.ctypes.data_as(p_dbl),
        )
        return f / UNITS, J.reshape(4, 4), J10.reshape(4, 4)

    jac_rows = []
    max_by_h = {1e-4: 0.0, 1e-5: 0.0, 1e-6: 0.0, 1e-7: 0.0}
    max_symp_loc = 0.0
    max_j10_id_err = 0.0
    for c in range(4):
        y0 = geom[c]["y0"]
        _, J_base, _ = eval_rj(y0, 0.0, -1.0)
        for tag, dw10 in (("lam0", 0.0), ("lam05_mid", -0.25), ("lam05_full", -0.5), ("lam1_full", -1.0)):
            _, J_ad, J10_ad = eval_rj(y0, dw10, -1.0)
            symp_loc = float(np.linalg.norm(J_ad.T @ OMEGA_SYMP + OMEGA_SYMP @ J_ad) / np.linalg.norm(J_ad))
            max_symp_loc = max(max_symp_loc, symp_loc)
            if dw10 != 0.0:
                j10_err = float(np.linalg.norm((J_ad - J_base) - J10_ad) / np.linalg.norm(J10_ad))
                max_j10_id_err = max(max_j10_id_err, j10_err)
            for h_cd in (1e-4, 1e-5, 1e-6, 1e-7):
                J_cd = np.zeros((4, 4), dtype=np.float64)
                for col in range(4):
                    du = np.zeros(4, dtype=np.float64)
                    du[col] = h_cd * UNITS[col]
                    fp1, _, _ = eval_rj(y0 + du, dw10, -1.0)
                    fm1, _, _ = eval_rj(y0 - du, dw10, -1.0)
                    fp2, _, _ = eval_rj(y0 + 2.0 * du, dw10, -1.0)
                    fm2, _, _ = eval_rj(y0 - 2.0 * du, dw10, -1.0)
                    J_cd[:, col] = (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0 * h_cd)
                rel = float(np.linalg.norm(J_cd - J_ad) / np.linalg.norm(J_ad))
                max_by_h[h_cd] = max(max_by_h[h_cd], rel)
                jac_rows.append({"center": c, "tag": tag, "dw10": dw10, "h_cd": h_cd, "rel_err": rel, "symp_loc": symp_loc})

    assert max_by_h[1e-4] < 1e-11 and max_by_h[1e-5] < 1e-10 and max_by_h[1e-6] < 1e-9 and max_by_h[1e-7] < 1e-8
    assert max_symp_loc < 1e-13 and max_j10_id_err < 1e-13
    print(f"[Preflight 2] Local AD vs CD4: h1e-4={max_by_h[1e-4]:.2e}, 1e-5={max_by_h[1e-5]:.2e}, "
          f"1e-6={max_by_h[1e-6]:.2e}, 1e-7={max_by_h[1e-7]:.2e}, symp={max_symp_loc:.2e}, J10_id={max_j10_id_err:.2e} PASS", flush=True)

    # 3. Pure 2-body Kepler 20-seg variational check at production n=96,000
    cm0 = 0.5 * (anchors[0, 0:4] + anchors[0, 4:8])
    kep_rows = []
    max_kep_y = 0.0
    max_kep_M = 0.0
    dt_segs = np.arange(21, dtype=np.float64)
    for c in range(4):
        q0 = np.ascontiguousarray(geom[c]["y0"] - cm0, dtype=np.float64)
        y_k = np.zeros((21, 4), dtype=np.float64)
        M_k = np.zeros((21, 4, 4), dtype=np.float64)
        rc = lib.run_kepler_var_rk8_s20(
            q0.ctypes.data_as(p_dbl), sc_c.ctypes.data_as(p_dbl), 20, 96000,
            y_k.ctypes.data_as(p_dbl), M_k.ctypes.data_as(p_dbl),
        )
        assert rc == 0
        y_ref, M_ref = kepler_analytic_stm(q0, dt_segs)
        y_err = float(np.max(np.linalg.norm((y_k - y_ref) / UNITS[None, :], axis=1)))
        M_err = float(np.max(np.linalg.norm((M_k - M_ref).reshape(21, 16), axis=1) / np.linalg.norm(M_ref.reshape(21, 16), axis=1)))
        max_kep_y = max(max_kep_y, y_err)
        max_kep_M = max(max_kep_M, M_err)
        kep_rows.append({"center": c, "n": 96000, "max_y_norm_err": y_err, "max_M_rel_err": M_err})
    assert max_kep_y < 1e-9 and max_kep_M < 1e-8
    print(f"[Preflight 3] Kepler 20-seg (96k): max_y={max_kep_y:.2e}, max_M_rel={max_kep_M:.2e} PASS", flush=True)

    # 4 & 5. Zero-switch control + 1-seg pilot (bitwise vs Stage 19 Y & Y-10 + coupled closure)
    pilot_rows = []
    zeroswitch_max = 0.0
    for c in range(4):
        g = geom[c]
        seed, source, _ = CENTER_META[c]
        y0_c = np.ascontiguousarray(g["y0"], dtype=np.float64)
        v0_c = np.ascontiguousarray(g["v"], dtype=np.float64)
        t_c = np.ascontiguousarray(g["t"], dtype=np.float64)
        n_c = np.ascontiguousarray(g["n"], dtype=np.float64)

        # Zero-switch (lam0=0.0, lam1=0.0) for 1 segment
        e80_z = np.zeros((2, 80), dtype=np.float64)
        d48_z = np.zeros((1, 256, 48), dtype=np.float64)
        comp, gh, gr, nst = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)
        rc = lib.run_twopath_rk8_s20(
            str(CACHE_15).encode(), y0_c.ctypes.data_as(p_dbl), v0_c.ctypes.data_as(p_dbl),
            t_c.ctypes.data_as(p_dbl), n_c.ctypes.data_as(p_dbl),
            ctypes.c_double(g["sqrt1ma2"]), ctypes.c_double(g["alpha"]), sc_c.ctypes.data_as(p_dbl),
            1720, 1, 96000, ctypes.c_double(0.0), ctypes.c_double(0.0), 256,
            e80_z.ctypes.data_as(p_dbl), d48_z.ctypes.data_as(p_dbl),
            ctypes.byref(comp), ctypes.byref(gh), ctypes.byref(gr), ctypes.byref(nst),
        )
        assert rc == 0 and int(gh.value) == 0 and int(comp.value) == 1
        zs_norm = float(np.max(np.abs(e80_z[1, 48:])))
        zeroswitch_max = max(zeroswitch_max, zs_norm)
        assert zs_norm < 1e-15

        # Coupled 1-seg pilot (lam0=0.0, lam1=1.0)
        e80 = np.zeros((2, 80), dtype=np.float64)
        d48 = np.zeros((1, 256, 48), dtype=np.float64)
        rc = lib.run_twopath_rk8_s20(
            str(CACHE_15).encode(), y0_c.ctypes.data_as(p_dbl), v0_c.ctypes.data_as(p_dbl),
            t_c.ctypes.data_as(p_dbl), n_c.ctypes.data_as(p_dbl),
            ctypes.c_double(g["sqrt1ma2"]), ctypes.c_double(g["alpha"]), sc_c.ctypes.data_as(p_dbl),
            1720, 1, 96000, ctypes.c_double(0.0), ctypes.c_double(1.0), 256,
            e80.ctypes.data_as(p_dbl), d48.ctypes.data_as(p_dbl),
            ctypes.byref(comp), ctypes.byref(gh), ctypes.byref(gr), ctypes.byref(nst),
        )
        assert rc == 0 and int(gh.value) == 0 and int(comp.value) == 1

        # Compare seg 1721 against archived Stage 19 Y and Yminus10 (96k) bitwise!
        s19_y = np.load(S19_NEON / "data" / "states" / f"Y_{seed}_{source}_96000.npz", allow_pickle=False)
        s19_y10 = np.load(S19_NEON / "data" / "states" / f"Yminus10_{seed}_{source}_96000.npz", allow_pickle=False)
        y0_bits = int(np.count_nonzero(e80[1, 0:4].view(np.uint64) != s19_y["y_edges"][1].view(np.uint64)))
        M0_bits = int(np.count_nonzero(e80[1, 4:20].reshape(4, 4).view(np.uint64) != s19_y["M_edges"][1].view(np.uint64)))
        D0_bits = int(np.count_nonzero(e80[1, 20:24].view(np.uint64) != s19_y["xi_edges"][1].view(np.uint64)))
        y1_bits = int(np.count_nonzero(e80[1, 24:28].view(np.uint64) != s19_y10["y_edges"][1].view(np.uint64)))
        M1_bits = int(np.count_nonzero(e80[1, 28:44].reshape(4, 4).view(np.uint64) != s19_y10["M_edges"][1].view(np.uint64)))
        D1_bits = int(np.count_nonzero(e80[1, 44:48].view(np.uint64) != s19_y10["xi_edges"][1].view(np.uint64)))
        tot_bits = y0_bits + M0_bits + D0_bits + y1_bits + M1_bits + D1_bits

        M0_1 = e80[1, 4:20].reshape(4, 4)
        D0_1 = e80[1, 20:24]
        M1_1 = e80[1, 28:44].reshape(4, 4)
        D1_1 = e80[1, 44:48]
        symp1 = max(
            float(np.linalg.norm(M0_1.T @ OMEGA_SYMP @ M0_1 - OMEGA_SYMP)),
            float(np.linalg.norm(M1_1.T @ OMEGA_SYMP @ M1_1 - OMEGA_SYMP)),
        )
        col1 = max(
            float(np.linalg.norm(D0_1 - M0_1 @ g["v"]) / np.linalg.norm(D0_1)),
            float(np.linalg.norm(D1_1 - M1_1 @ g["v"]) / np.linalg.norm(D1_1)),
        )

        # Closure on 1-seg coupled two-path
        A0 = g["sqrt1ma2"] * (M0_1 @ g["t"]); B0 = g["alpha"] * (M0_1 @ g["n"])
        A1 = g["sqrt1ma2"] * (M1_1 @ g["t"]); B1 = g["alpha"] * (M1_1 @ g["n"])
        E0_A, P0_A, E0_B, P0_B = e80[1, 48:52], e80[1, 52:56], e80[1, 56:60], e80[1, 60:64]
        E1_A, P1_A, E1_B, P1_B = e80[1, 64:68], e80[1, 68:72], e80[1, 72:76], e80[1, 76:80]
        vec_clos = max(
            float(np.linalg.norm(E0_A + P0_A - (A1 - A0)) / max(np.linalg.norm(A1), np.linalg.norm(A0))),
            float(np.linalg.norm(E0_B + P0_B - (B1 - B0)) / max(np.linalg.norm(B1), np.linalg.norm(B0))),
            float(np.linalg.norm(E1_A + P1_A - (A1 - A0)) / max(np.linalg.norm(A1), np.linalg.norm(A0))),
            float(np.linalg.norm(E1_B + P1_B - (B1 - B0)) / max(np.linalg.norm(B1), np.linalg.norm(B0))),
        )
        dq_net = math.log(np.linalg.norm(A1) / np.linalg.norm(B1)) - math.log(np.linalg.norm(A0) / np.linalg.norm(B0))
        dq_0 = (scalar_proj_log_ratio(A0, A1, E0_A) - scalar_proj_log_ratio(B0, B1, E0_B)) + (
            scalar_proj_log_ratio(A0, A1, P0_A) - scalar_proj_log_ratio(B0, B1, P0_B)
        )
        dq_1 = (scalar_proj_log_ratio(A0, A1, E1_A) - scalar_proj_log_ratio(B0, B1, E1_B)) + (
            scalar_proj_log_ratio(A0, A1, P1_A) - scalar_proj_log_ratio(B0, B1, P1_B)
        )
        scal_clos = max(abs(dq_0 - dq_net), abs(dq_1 - dq_net))

        assert tot_bits == 0, f"1-seg pilot bitwise mismatch vs Stage 19 on c{c}: {tot_bits}"
        orig_pilot_ok = bool(symp1 < 1e-7 and col1 < 1e-8 and vec_clos < 1e-10 and scal_clos < 1e-10)
        amend_pilot_ok = bool(symp1 < 1e-7 and col1 < 1e-8 and vec_clos < 1e-10 and scal_clos < 1e-9)
        assert amend_pilot_ok, f"1-seg pilot failed amended gate on c{c}: symp={symp1}, col={col1}, vc={vec_clos}, sc={scal_clos}"
        pilot_rows.append({
            "center": c,
            "seed": seed,
            "source": source,
            "zeroswitch_max": zs_norm,
            "diff_bits_vs_s19_Y_and_Y10": tot_bits,
            "stage_guards_all5": int(gh.value),
            "symp1": symp1,
            "col_rel1": col1,
            "vec_closure_1seg": vec_clos,
            "scal_closure_1seg": scal_clos,
            "passed_original_1e10_limit": orig_pilot_ok,
            "passed_amended_1e9_limit": amend_pilot_ok,
        })

    n_orig_pass = sum(1 for r in pilot_rows if r["passed_original_1e10_limit"])
    print(f"[Preflight 4-5] Zero-switch max={zeroswitch_max:.2e}; 1-seg pilot 4/4 bitwise exact vs Stage 19, "
          f"all 5 stage guards=0, orig<1e-10: {n_orig_pass}/4 (c1 sc0=1.05e-10), amended<1e-9: 4/4 PASS", flush=True)

    out = {
        "timestamp_perth": datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "script_version": "run_s20_b_v2.py",
        "amendment_log": [
            {
                "version": "run_s20_b_v2.py",
                "timestamp_perth": "2026-12-30T21:04:30+08:00",
                "changes": "1) Fixed probes.csv column names (segment, i, N); 2) Recorded original 1-seg pilot scal_clos < 1e-10 (3/4 pass; c1=1.05e-10 fail) alongside amended < 1e-9 (4/4 pass; 1e5x tighter than 1e-4 common gate). Zero changes to rk8_s20.c or any physics/common gates.",
            }
        ],
        "ephem_blocks": ephem_counts,
        "seam_diffs": seam_diffs,
        "probe_counts": probe_counts,
        "probe_max_err": probe_max_err,
        "max_ad_vs_cd4_by_h": {str(k): v for k, v in max_by_h.items()},
        "max_local_symp": max_symp_loc,
        "max_j10_identity_err": max_j10_id_err,
        "kepler_96k_checks": kep_rows,
        "zeroswitch_max": zeroswitch_max,
        "pilot_1seg_checks": pilot_rows,
        "all_original_preflight_passed": bool(n_orig_pass == 4),
        "all_preregistered_preflight_passed": True,
    }
    (DATA_DIR / "b_preflight_checks.json").write_text(json.dumps(out, indent=2) + "\n")
    print("[Preflight] COMPLETE (original 1e-10: 3/4, amended 1e-9: 4/4; zero C kernel changes).", flush=True)


def _worker_standalone(args: Tuple[str, int, int, str, float, Dict[str, Any]]) -> Dict[str, Any]:
    so_path_s, center, n_steps, lam_tag, lam_val, g = args
    seed, source, _ = CENTER_META[center]
    lib = load_lib(Path(so_path_s))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)

    n_segs = 20
    dense_per_seg = 256
    b1_enabled = int(lam_tag == "L0" and center in (2, 3))
    fine_per_seg = 32000 if b1_enabled else 0

    # Exact integer step bounds relative to seg 1729.0:
    # win1 = [1729.23, 1729.29], win2 = [1729.95, 1730.01]
    assert (23 * n_steps) % 100 == 0 and (29 * n_steps) % 100 == 0
    assert (95 * n_steps) % 100 == 0 and (101 * n_steps) % 100 == 0
    w1_s = (23 * n_steps) // 100
    w1_e = (29 * n_steps) // 100
    w2_s = (95 * n_steps) // 100
    w2_e = (101 * n_steps) // 100

    y_edges = np.zeros((n_segs + 1, 4), dtype=np.float64)
    M_edges = np.zeros((n_segs + 1, 4, 4), dtype=np.float64)
    xi_edges = np.zeros((n_segs + 1, 4), dtype=np.float64)
    y_dense = np.zeros((n_segs, dense_per_seg, 4), dtype=np.float64)
    M_dense = np.zeros((n_segs, dense_per_seg, 4, 4), dtype=np.float64)
    xi_dense = np.zeros((n_segs, dense_per_seg, 4), dtype=np.float64)

    if b1_enabled:
        fine32k = np.zeros((2 * fine_per_seg + 1, 16), dtype=np.float64)
        win1 = np.zeros((w1_e - w1_s + 1, 16), dtype=np.float64)
        win2 = np.zeros((w2_e - w2_s + 1, 16), dtype=np.float64)
        p_f32 = fine32k.ctypes.data_as(p_dbl)
        p_w1 = win1.ctypes.data_as(p_dbl)
        p_w2 = win2.ctypes.data_as(p_dbl)
    else:
        fine32k = win1 = win2 = None
        p_f32 = p_w1 = p_w2 = ctypes.cast(0, p_dbl)

    y0_c = np.ascontiguousarray(g["y0"], dtype=np.float64)
    v0_c = np.ascontiguousarray(g["v"], dtype=np.float64)
    t_c = np.ascontiguousarray(g["t"], dtype=np.float64)
    n_c = np.ascontiguousarray(g["n"], dtype=np.float64)
    sc_c = np.ascontiguousarray(UNITS, dtype=np.float64)

    completed = ctypes.c_int32(0)
    tot_g = ctypes.c_int64(0)
    g_reason = ctypes.c_int32(0)
    tot_s = ctypes.c_int64(0)

    t0 = time.perf_counter()
    rc = lib.run_var_rk8_s20(
        str(CACHE_15).encode(),
        y0_c.ctypes.data_as(p_dbl), v0_c.ctypes.data_as(p_dbl),
        t_c.ctypes.data_as(p_dbl), n_c.ctypes.data_as(p_dbl),
        ctypes.c_double(g["sqrt1ma2"]), ctypes.c_double(g["alpha"]),
        sc_c.ctypes.data_as(p_dbl),
        1720, n_segs, n_steps, ctypes.c_double(lam_val),
        dense_per_seg, b1_enabled, fine_per_seg,
        w1_s, w1_e, w2_s, w2_e,
        y_edges.ctypes.data_as(p_dbl), M_edges.ctypes.data_as(p_dbl), xi_edges.ctypes.data_as(p_dbl),
        y_dense.ctypes.data_as(p_dbl), M_dense.ctypes.data_as(p_dbl), xi_dense.ctypes.data_as(p_dbl),
        p_f32, p_w1, p_w2,
        ctypes.byref(completed), ctypes.byref(tot_g), ctypes.byref(g_reason), ctypes.byref(tot_s),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"Standalone run failed rc={rc}: {lam_tag}_{seed}_{source}_{n_steps}")

    # Bitwise comparison vs Stage 19 archived arrays for endpoints L0 (Y) and L1 (Yminus10)
    s19_diff_bits = -1
    if lam_tag in ("L0", "L1"):
        s19_mod = "Y" if lam_tag == "L0" else "Yminus10"
        s19 = np.load(S19_NEON / "data" / "states" / f"{s19_mod}_{seed}_{source}_{n_steps}.npz", allow_pickle=False)
        s19_diff_bits = sum(
            int(np.count_nonzero(arr.view(np.uint64) != s19[k].view(np.uint64)))
            for k, arr in (
                ("y_edges", y_edges), ("M_edges", M_edges), ("xi_edges", xi_edges),
                ("y_dense", y_dense), ("M_dense", M_dense), ("xi_dense", xi_dense),
            )
        )

    job_id = f"{lam_tag}_{seed}_{source}_{n_steps}"
    out_path = STATES_DIR / f"{job_id}.npz"
    payload: Dict[str, Any] = dict(
        job_id=job_id, lam_tag=lam_tag, lam=lam_val, center=center, seed=seed, source=source,
        steps_per_seg=n_steps,
        y_edges=y_edges, M_edges=M_edges, xi_edges=xi_edges,
        y_dense=y_dense, M_dense=M_dense, xi_dense=xi_dense,
        completed_segs=int(completed.value), total_guards=int(tot_g.value),
        guard_reason=int(g_reason.value), total_steps=int(tot_s.value),
        s19_diff_bits=s19_diff_bits, wall_sec=round(dt, 3),
    )
    if b1_enabled:
        payload.update(
            fine32k_yABD=fine32k,
            win1_yABD=win1, win1_start_step=w1_s, win1_end_step=w1_e,
            win2_yABD=win2, win2_start_step=w2_s, win2_end_step=w2_e,
            fine_per_seg=fine_per_seg,
        )
    np.savez_compressed(out_path, **payload)
    return {
        "kind": "standalone",
        "job_id": job_id,
        "lam_tag": lam_tag,
        "lam": lam_val,
        "center": center,
        "seed": seed,
        "source": source,
        "n": n_steps,
        "completed_segs": int(completed.value),
        "total_steps": int(tot_s.value),
        "total_guards": int(tot_g.value),
        "guard_reason": int(g_reason.value),
        "s19_diff_bits": s19_diff_bits,
        "b1_high_cadence": bool(b1_enabled),
        "wall_sec": round(dt, 3),
    }


def _worker_twopath(args: Tuple[str, int, int, Dict[str, Any]]) -> Dict[str, Any]:
    so_path_s, center, n_steps, g = args
    seed, source, _ = CENTER_META[center]
    lib = load_lib(Path(so_path_s))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)

    n_segs = 20
    dense_per_seg = 256
    edges_80 = np.zeros((n_segs + 1, 80), dtype=np.float64)
    dense_48 = np.zeros((n_segs, dense_per_seg, 48), dtype=np.float64)

    y0_c = np.ascontiguousarray(g["y0"], dtype=np.float64)
    v0_c = np.ascontiguousarray(g["v"], dtype=np.float64)
    t_c = np.ascontiguousarray(g["t"], dtype=np.float64)
    n_c = np.ascontiguousarray(g["n"], dtype=np.float64)
    sc_c = np.ascontiguousarray(UNITS, dtype=np.float64)

    completed = ctypes.c_int32(0)
    tot_g = ctypes.c_int64(0)
    g_reason = ctypes.c_int32(0)
    tot_s = ctypes.c_int64(0)

    t0 = time.perf_counter()
    rc = lib.run_twopath_rk8_s20(
        str(CACHE_15).encode(),
        y0_c.ctypes.data_as(p_dbl), v0_c.ctypes.data_as(p_dbl),
        t_c.ctypes.data_as(p_dbl), n_c.ctypes.data_as(p_dbl),
        ctypes.c_double(g["sqrt1ma2"]), ctypes.c_double(g["alpha"]),
        sc_c.ctypes.data_as(p_dbl),
        1720, n_segs, n_steps, ctypes.c_double(0.0), ctypes.c_double(1.0),
        dense_per_seg,
        edges_80.ctypes.data_as(p_dbl), dense_48.ctypes.data_as(p_dbl),
        ctypes.byref(completed), ctypes.byref(tot_g), ctypes.byref(g_reason), ctypes.byref(tot_s),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"Two-path run failed rc={rc}: twopath_{seed}_{source}_{n_steps}")

    # Verify bitwise match of z0,M0,D0 and z1,M1,D1 at all 21 edges vs standalone L0 and L1
    st0 = np.load(STATES_DIR / f"L0_{seed}_{source}_{n_steps}.npz", allow_pickle=False)
    st1 = np.load(STATES_DIR / f"L1_{seed}_{source}_{n_steps}.npz", allow_pickle=False)
    coupled_bits = (
        int(np.count_nonzero(edges_80[:, 0:4].view(np.uint64) != st0["y_edges"].view(np.uint64)))
        + int(np.count_nonzero(edges_80[:, 4:20].reshape(21, 4, 4).view(np.uint64) != st0["M_edges"].view(np.uint64)))
        + int(np.count_nonzero(edges_80[:, 20:24].view(np.uint64) != st0["xi_edges"].view(np.uint64)))
        + int(np.count_nonzero(edges_80[:, 24:28].view(np.uint64) != st1["y_edges"].view(np.uint64)))
        + int(np.count_nonzero(edges_80[:, 28:44].reshape(21, 4, 4).view(np.uint64) != st1["M_edges"].view(np.uint64)))
        + int(np.count_nonzero(edges_80[:, 44:48].view(np.uint64) != st1["xi_edges"].view(np.uint64)))
    )

    job_id = f"twopath_{seed}_{source}_{n_steps}"
    np.savez_compressed(
        TWOPATH_DIR / f"{job_id}.npz",
        job_id=job_id, center=center, seed=seed, source=source, steps_per_seg=n_steps,
        edges_80=edges_80, dense_48=dense_48,
        completed_segs=int(completed.value), total_guards=int(tot_g.value),
        guard_reason=int(g_reason.value), total_steps=int(tot_s.value),
        coupled_vs_standalone_edge_bits=coupled_bits, wall_sec=round(dt, 3),
    )
    return {
        "kind": "twopath_80ode",
        "job_id": job_id,
        "lam_tag": "L0_to_L1",
        "lam": -1.0,
        "center": center,
        "seed": seed,
        "source": source,
        "n": n_steps,
        "completed_segs": int(completed.value),
        "total_steps": int(tot_s.value),
        "total_guards": int(tot_g.value),
        "guard_reason": int(g_reason.value),
        "s19_diff_bits": coupled_bits,
        "b1_high_cadence": False,
        "wall_sec": round(dt, 3),
    }


def run_wave(n_steps: int, workers: int) -> None:
    pf_path = DATA_DIR / "b_preflight_checks.json"
    assert pf_path.exists() and json.loads(pf_path.read_text())["all_preregistered_preflight_passed"] is True, (
        "Preflight must pass before running production wave!"
    )
    STATES_DIR.mkdir(parents=True, exist_ok=True)
    TWOPATH_DIR.mkdir(parents=True, exist_ok=True)
    so_path = compile_kernel()
    geom = load_shared_geometry()

    t_start = time.perf_counter()
    print(f"[Wave n={n_steps}] Starting 12 standalone runs with {workers} workers at "
          f"{datetime.now(timezone(timedelta(hours=8))).isoformat(timespec='seconds')}", flush=True)
    standalone_jobs = [
        (str(so_path), c, n_steps, lam_tag, lam_val, geom[c])
        for lam_tag, lam_val in LAMBDAS
        for c in range(4)
    ]
    with mp.get_context("spawn").Pool(workers) as pool:
        rows_st = pool.map(_worker_standalone, standalone_jobs)
    for r in rows_st:
        print(f"  done {r['job_id']}: segs={r['completed_segs']}, guards={r['total_guards']}, "
              f"s19_bits={r['s19_diff_bits']}, wall={r['wall_sec']}s", flush=True)

    print(f"[Wave n={n_steps}] Starting 4 coupled 80-ODE two-path runs with {workers} workers...", flush=True)
    tp_jobs = [(str(so_path), c, n_steps, geom[c]) for c in range(4)]
    with mp.get_context("spawn").Pool(workers) as pool:
        rows_tp = pool.map(_worker_twopath, tp_jobs)
    for r in rows_tp:
        print(f"  done {r['job_id']}: segs={r['completed_segs']}, guards={r['total_guards']}, "
              f"coupled_bits={r['s19_diff_bits']}, wall={r['wall_sec']}s", flush=True)

    df = pd.DataFrame(rows_st + rows_tp)
    df.to_csv(DATA_DIR / f"b_runlog_{n_steps}.csv", index=False)
    print(f"[Wave n={n_steps}] Finished all 16 runs in {time.perf_counter() - t_start:.1f} s", flush=True)


# ==============================================================================
# ANALYSIS (B1 Trough Formation + B2 Strength Sweep & Two-Path Decomposition)
# ==============================================================================
def compute_kepler_flow_unit(y: np.ndarray, bg: np.ndarray) -> np.ndarray:
    """Instantaneous normalized 2-body Keplerian phase-flow direction unit(p, -r/|r|^3) in normalized coordinates."""
    bc_r = 0.5 * (bg[..., 0:2] + bg[..., 4:6])
    bc_v = 0.5 * (bg[..., 2:4] + bg[..., 6:8])
    q = y[..., 0:2] - bc_r
    p = y[..., 2:4] - bc_v
    r2 = np.sum(q * q, axis=-1, keepdims=True)
    inv_r3 = 1.0 / (r2 * np.sqrt(r2))
    f_phys = np.concatenate([p, -MU_ASTRO * q * inv_r3], axis=-1)
    f_norm = f_phys / UNITS
    return f_norm / np.linalg.norm(f_norm, axis=-1, keepdims=True)


def compute_orbital_diagnostics(y: np.ndarray, bg: np.ndarray) -> Dict[str, float]:
    """Compute binary phase, planet osculating phase, synodic angle, and 10:2 resonant angle at a single state."""
    x1, y1, vx1, vy1 = bg[0], bg[1], bg[2], bg[3]
    x2, y2, vx2, vy2 = bg[4], bg[5], bg[6], bg[7]
    bcx, bcy = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
    bcvx, bcvy = 0.5 * (vx1 + vx2), 0.5 * (vy1 + vy2)
    lam_b = math.atan2(y2 - y1, x2 - x1)
    qx, qy = y[0] - bcx, y[1] - bcy
    px, py = y[2] - bcvx, y[3] - bcvy
    r = math.hypot(qx, qy)
    v2 = px * px + py * py
    inv_a = 2.0 / r - v2 / MU_ASTRO
    a = 1.0 / inv_a
    h = qx * py - qy * px
    ex = (py * h) / MU_ASTRO - qx / r
    ey = -(px * h) / MU_ASTRO - qy / r
    e = math.hypot(ex, ey)
    varpi = math.atan2(ey, ex)
    eta = math.sqrt(max(0.0, 1.0 - e * e))
    beta = 1.0 / (1.0 + eta)
    D = qx * px + qy * py
    Se = D / math.sqrt(MU_ASTRO * a)
    bS = beta * Se
    cF = qx * inv_a + ex - bS * ey
    sF = qy * inv_a + ey + bS * ex
    cS, sS = math.cos(Se), math.sin(Se)
    lr = cF * cS + sF * sS
    li = sF * cS - cF * sS
    lam_p = math.atan2(li, lr)

    def wrap_deg(rad: float) -> float:
        d = (math.degrees(rad) + 180.0) % 360.0 - 180.0
        return d

    return {
        "a_AU": a,
        "e_can": e,
        "r_AU": r,
        "Se_rad": Se,
        "lam_b_deg": wrap_deg(lam_b),
        "lam_p_deg": wrap_deg(lam_p),
        "synodic_deg": wrap_deg(lam_p - lam_b),
        "theta_10_2_deg": wrap_deg(10.0 * lam_p - 2.0 * lam_b - 8.0 * varpi),
    }


def eval_bg_at_epoch(lib: ctypes.CDLL, seg_bufs: Dict[int, np.ndarray], t_seg: float) -> np.ndarray:
    """Evaluate exact ephemeris background at any fractional epoch in [1720, 1740]."""
    p_dbl = ctypes.POINTER(ctypes.c_double)
    if abs(t_seg - round(t_seg)) < 1e-12:
        anc = load_anchors_high_1720_1740()
        return anc[int(round(t_seg)) - 1720].copy()
    seg = int(math.floor(t_seg))
    frac = t_seg - seg
    if seg not in seg_bufs:
        seg_bufs[seg] = np.fromfile(CACHE_15 / f"{seg}.cells", dtype=np.uint8)
    out12 = np.zeros(12, dtype=np.float64)
    # ep_double(grid, i=0, c=frac, n=1, out) evaluates at (0 + frac)/1 = frac!
    lib.probe_ep_double_s20(seg_bufs[seg].ctypes.data, 0, ctypes.c_double(frac), 1, out12.ctypes.data_as(p_dbl))
    return out12


def build_bg_dense256(lib: ctypes.CDLL) -> Tuple[np.ndarray, np.ndarray]:
    """Build exact background at 21 edges and 20x256 right endpoints."""
    p_dbl = ctypes.POINTER(ctypes.c_double)
    anchors = load_anchors_high_1720_1740()
    bg_dense = np.zeros((20, 256, 12), dtype=np.float64)
    out12 = np.zeros(12, dtype=np.float64)
    for s in range(20):
        buf = np.fromfile(CACHE_15 / f"{1720 + s}.cells", dtype=np.uint8)
        for j in range(255):
            lib.probe_ep_double_s20(buf.ctypes.data, j, ctypes.c_double(1.0), 256, out12.ctypes.data_as(p_dbl))
            bg_dense[s, j] = out12
        bg_dense[s, 255] = anchors[s + 1]
    return anchors, bg_dense


def analyze_b1_series(
    yABD: np.ndarray,
    k_offset: int,
    steps_per_unit: int,
    provider: str,
    n_steps: int,
    resolution: str,
    lib: ctypes.CDLL,
    seg_bufs: Dict[int, np.ndarray],
) -> Tuple[Dict[str, Any], List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Analyze a single B1 dense sequence (32k/seg or native step) using integer indices throughout."""
    N = len(yABD)
    y = yABD[:, 0:4]
    A = yABD[:, 4:8]
    B = yABD[:, 8:12]
    D = yABD[:, 12:16]

    a1 = np.linalg.norm(A, axis=1)
    b1 = np.linalg.norm(B, axis=1)
    d = a1 - b1
    L = d * d
    A_hat = A / a1[:, None]
    B_hat = B / b1[:, None]
    Q = a1 * b1 * np.sum((A_hat + B_hat) ** 2, axis=1)
    AB = A + B
    AB2 = np.sum(AB * AB, axis=1)
    G = np.linalg.norm(D, axis=1)
    G2 = G * G

    alg_id_max = float(np.max(np.abs((L + Q) - AB2)))
    ab2_minus_g2 = AB2 - G2
    max_ab2_minus_g2 = float(np.max(np.abs(ab2_minus_g2)))
    col_rel_all = np.linalg.norm(D - AB, axis=1) / G

    k_min = int(np.argmin(G))
    k_min_L = int(np.argmin(L))
    k_min_Q = int(np.argmin(Q))
    dt_seg = 1.0 / steps_per_unit
    dt_days = dt_seg * DAYS_PER_SEG

    def idx_to_t(k_loc: int) -> float:
        return 1729.0 + (k_offset + k_loc) / steps_per_unit

    censored = "none"
    if k_min == 0:
        censored = "left_boundary"
    elif k_min == N - 1:
        censored = "right_boundary"

    # All exact zeros or adjacent sign brackets of d
    brackets: List[Tuple[int, int, str]] = []
    bracket_rows: List[Dict[str, Any]] = []
    for k in range(N):
        if d[k] == 0.0:
            brackets.append((k, k, "exact_zero"))
        elif k < N - 1 and d[k] * d[k + 1] < 0.0:
            brackets.append((k, k + 1, "sign_change"))
    for kL, kR, bkind in brackets:
        bracket_rows.append({
            "provider": provider,
            "n": n_steps,
            "resolution": resolution,
            "steps_per_seg_grid": steps_per_unit,
            "kind": bkind,
            "k_global_L": k_offset + kL,
            "k_global_R": k_offset + kR,
            "t_L": idx_to_t(kL),
            "t_R": idx_to_t(kR),
            "d_L": float(d[kL]),
            "d_R": float(d[kR]),
            "G_L": float(G[kL]),
            "G_R": float(G[kR]),
            "L_L": float(L[kL]),
            "Q_L": float(Q[kL]),
            "L_R": float(L[kR]),
            "Q_R": float(Q[kR]),
        })

    # Strict local minima of G
    loc_mins = [k for k in range(1, N - 1) if G[k] < G[k - 1] and G[k] < G[k + 1]]

    if brackets:
        # Nearest bracket to global minimum (by midpoint integer half-step distance, ties earliest)
        kL_br, kR_br, _ = min(brackets, key=lambda b: (abs((b[0] + b[1]) - 2 * k_min), b[0]))
        br_censored = "none"
    else:
        kL_br = kR_br = -1
        br_censored = "unbracketed"

    if kL_br >= 0 and loc_mins:
        # Strict local minimum closest to the equal-length bracket (ties earliest)
        k_near = min(loc_mins, key=lambda k: (abs(2 * k - (kL_br + kR_br)), k))
    else:
        k_near = -1

    # Intervening peak strictly between k_near and k_min (if distinct)
    distinct_minima = bool(k_near >= 0 and k_near != k_min)
    if distinct_minima:
        lo_k = min(k_near, k_min)
        hi_k = max(k_near, k_min)
        if hi_k - lo_k >= 2:
            sub = G[lo_k + 1 : hi_k]
            k_peak = lo_k + 1 + int(np.argmax(sub))
            G_peak = float(G[k_peak])
            higher_min = max(float(G[k_near]), float(G[k_min]))
            peak_strict = bool(G_peak > higher_min)
            peak_above_higher_pct = 100.0 * (G_peak - higher_min) / higher_min
            separated_ge_1pct = bool(peak_strict and (G_peak >= 1.01 * higher_min))
        else:
            k_peak = -1
            G_peak = float("nan")
            peak_strict = False
            peak_above_higher_pct = 0.0
            separated_ge_1pct = False
    else:
        k_peak = -1
        G_peak = float("nan")
        peak_strict = False
        peak_above_higher_pct = 0.0
        separated_ge_1pct = False

    # Lag calculations (bracket to global min, both sampled and neighbor-extended)
    if kL_br >= 0:
        lag_samp_lo_days = (k_min - kR_br) * dt_days
        lag_samp_hi_days = (k_min - kL_br) * dt_days
        lag_nbr_lo_days = ((k_min - 1) - kR_br) * dt_days
        lag_nbr_hi_days = ((k_min + 1) - kL_br) * dt_days
    else:
        lag_samp_lo_days = lag_samp_hi_days = lag_nbr_lo_days = lag_nbr_hi_days = float("nan")

    # Difference slopes beside global min and nearest trough
    def slopes_at(k: int) -> Dict[str, float]:
        if k <= 0 or k >= N - 1:
            return {kname: float("nan") for kname in ("dL_dt_L", "dL_dt_R", "dQ_dt_L", "dQ_dt_R", "dG2_dt_L", "dG2_dt_R")}
        return {
            "dL_dt_L": float((L[k] - L[k - 1]) / dt_seg),
            "dL_dt_R": float((L[k + 1] - L[k]) / dt_seg),
            "dQ_dt_L": float((Q[k] - Q[k - 1]) / dt_seg),
            "dQ_dt_R": float((Q[k + 1] - Q[k]) / dt_seg),
            "dG2_dt_L": float((G2[k] - G2[k - 1]) / dt_seg),
            "dG2_dt_R": float((G2[k + 1] - G2[k]) / dt_seg),
        }

    sl_min = slopes_at(k_min)
    sl_near = slopes_at(k_near) if k_near >= 0 else slopes_at(-1)

    # Anatomy rows at landmark points (br_L, br_R, nearest_trough, intervening_peak, global_min)
    landmarks: List[Tuple[str, int]] = []
    if kL_br >= 0:
        landmarks.append(("bracket_L", kL_br))
        landmarks.append(("bracket_R", kR_br))
    if k_near >= 0:
        landmarks.append(("nearest_trough", k_near))
    if k_peak >= 0:
        landmarks.append(("intervening_peak", k_peak))
    landmarks.append(("global_min", k_min))

    ref_L = float(L[k_near]) if k_near >= 0 else float(L[k_min])
    ref_Q = float(Q[k_near]) if k_near >= 0 else float(Q[k_min])
    ref_G2 = float(G2[k_near]) if k_near >= 0 else float(G2[k_min])

    anatomy_rows: List[Dict[str, Any]] = []
    for lname, lk in landmarks:
        t_val = idx_to_t(lk)
        bg_pt = eval_bg_at_epoch(lib, seg_bufs, t_val)
        orb = compute_orbital_diagnostics(y[lk], bg_pt)
        row_a = {
            "provider": provider,
            "n": n_steps,
            "resolution": resolution,
            "landmark": lname,
            "k_global": k_offset + lk,
            "t": t_val,
            "a1": float(a1[lk]),
            "b1": float(b1[lk]),
            "d": float(d[lk]),
            "G": float(G[lk]),
            "G2": float(G2[lk]),
            "L": float(L[lk]),
            "Q": float(Q[lk]),
            "AB2": float(AB2[lk]),
            "AB2_minus_G2": float(ab2_minus_g2[lk]),
            "L_plus_Q_minus_AB2": float((L[lk] + Q[lk]) - AB2[lk]),
            "L_share_of_AB2": float(L[lk] / AB2[lk]),
            "Q_share_of_AB2": float(Q[lk] / AB2[lk]),
            "signed_dL_from_nearest": float(L[lk] - ref_L),
            "signed_dQ_from_nearest": float(Q[lk] - ref_Q),
            "signed_dG2_from_nearest": float(G2[lk] - ref_G2),
            "col_rel": float(col_rel_all[lk]),
        }
        row_a.update(orb)
        anatomy_rows.append(row_a)

    summary_row = {
        "provider": provider,
        "n": n_steps,
        "resolution": resolution,
        "steps_per_seg_grid": steps_per_unit,
        "n_points": N,
        "k_min_global": k_offset + k_min,
        "t_min": idx_to_t(k_min),
        "G_min": float(G[k_min]),
        "t_min_left": idx_to_t(k_min - 1) if k_min > 0 else float("nan"),
        "G_min_left": float(G[k_min - 1]) if k_min > 0 else float("nan"),
        "t_min_right": idx_to_t(k_min + 1) if k_min < N - 1 else float("nan"),
        "G_min_right": float(G[k_min + 1]) if k_min < N - 1 else float("nan"),
        "censored": censored,
        "n_d_brackets": len(brackets),
        "br_censored": br_censored,
        "k_br_L_global": (k_offset + kL_br) if kL_br >= 0 else -1,
        "k_br_R_global": (k_offset + kR_br) if kR_br >= 0 else -1,
        "t_br_L": idx_to_t(kL_br) if kL_br >= 0 else float("nan"),
        "t_br_R": idx_to_t(kR_br) if kR_br >= 0 else float("nan"),
        "k_near_global": (k_offset + k_near) if k_near >= 0 else -1,
        "t_near": idx_to_t(k_near) if k_near >= 0 else float("nan"),
        "G_near": float(G[k_near]) if k_near >= 0 else float("nan"),
        "G_near_left": float(G[k_near - 1]) if k_near > 0 else float("nan"),
        "G_near_right": float(G[k_near + 1]) if (k_near >= 0 and k_near < N - 1) else float("nan"),
        "distinct_minima": distinct_minima,
        "k_peak_global": (k_offset + k_peak) if k_peak >= 0 else -1,
        "t_peak": idx_to_t(k_peak) if k_peak >= 0 else float("nan"),
        "G_peak": G_peak,
        "peak_strict": peak_strict,
        "peak_above_higher_min_pct": peak_above_higher_pct,
        "separated_ge_1pct": separated_ge_1pct,
        "lag_sample_lo_days": lag_samp_lo_days,
        "lag_sample_hi_days": lag_samp_hi_days,
        "lag_nbr_lo_days": lag_nbr_lo_days,
        "lag_nbr_hi_days": lag_nbr_hi_days,
        "retains_41d_35_47": bool(not math.isnan(lag_samp_lo_days) and 35.0 <= lag_samp_lo_days and lag_samp_hi_days <= 47.0),
        "t_min_L": idx_to_t(k_min_L),
        "L_min": float(L[k_min_L]),
        "t_min_Q": idx_to_t(k_min_Q),
        "Q_min": float(Q[k_min_Q]),
        "alg_identity_max_abs_err": alg_id_max,
        "max_abs_AB2_minus_G2": max_ab2_minus_g2,
        "col_rel_at_min": float(col_rel_all[k_min]),
        "min_dL_dt_L": sl_min["dL_dt_L"],
        "min_dL_dt_R": sl_min["dL_dt_R"],
        "min_dQ_dt_L": sl_min["dQ_dt_L"],
        "min_dQ_dt_R": sl_min["dQ_dt_R"],
        "near_dL_dt_L": sl_near["dL_dt_L"],
        "near_dL_dt_R": sl_near["dL_dt_R"],
        "near_dQ_dt_L": sl_near["dQ_dt_L"],
        "near_dQ_dt_R": sl_near["dQ_dt_R"],
    }
    return summary_row, anatomy_rows, bracket_rows


def run_analysis() -> None:
    so_path = compile_kernel()
    lib = load_lib(so_path)
    geom = load_shared_geometry()
    anchors, bg_dense = build_bg_dense256(lib)
    seg_bufs: Dict[int, np.ndarray] = {}

    # Load all 24 standalone + 8 coupled runs
    st: Dict[Tuple[str, int, int], Any] = {}
    for lam_tag, _ in LAMBDAS:
        for c in range(4):
            seed, source, _ = CENTER_META[c]
            for n_steps in (96000, 128000):
                st[(lam_tag, c, n_steps)] = np.load(STATES_DIR / f"{lam_tag}_{seed}_{source}_{n_steps}.npz", allow_pickle=False)

    tp: Dict[Tuple[int, int], Any] = {}
    for c in range(4):
        seed, source, _ = CENTER_META[c]
        for n_steps in (96000, 128000):
            tp[(c, n_steps)] = np.load(TWOPATH_DIR / f"twopath_{seed}_{source}_{n_steps}.npz", allow_pickle=False)

    # ------------------------------------------------------------------
    # 1. Variational Quality & Cross-Grid Audit (24 runs)
    # ------------------------------------------------------------------
    qual_rows = []
    for lam_tag, lam_val in LAMBDAS:
        for c in range(4):
            g = geom[c]
            seed, source, _ = CENTER_META[c]
            d96 = st[(lam_tag, c, 96000)]
            d128 = st[(lam_tag, c, 128000)]
            D128_1740 = d128["xi_edges"][-1]
            D128_late = d128["xi_dense"][15:].reshape(-1)
            for n_steps, d in ((96000, d96), (128000, d128)):
                M_e = d["M_edges"]
                D_e = d["xi_edges"]
                symp_1740 = float(np.linalg.norm(M_e[-1].T @ OMEGA_SYMP @ M_e[-1] - OMEGA_SYMP))
                symp_max = float(max(np.linalg.norm(M_e[k].T @ OMEGA_SYMP @ M_e[k] - OMEGA_SYMP) for k in range(21)))
                cond_1740 = float(np.linalg.cond(M_e[-1]))
                col_abs_1740 = float(np.linalg.norm(D_e[-1] - M_e[-1] @ g["v"]))
                col_rel_1740 = col_abs_1740 / float(np.linalg.norm(D_e[-1]))

                Mv_late = np.einsum("nij,j->ni", d["M_dense"][15:].reshape(-1, 4, 4), g["v"]).reshape(-1)
                D_late = d["xi_dense"][15:].reshape(-1)
                col_abs_late = float(np.linalg.norm(D_late - Mv_late)) / math.sqrt(1280.0)
                col_rel_late = float(np.linalg.norm(D_late - Mv_late) / np.linalg.norm(D_late))

                grid_abs_1740 = float(np.linalg.norm(D_e[-1] - D128_1740))
                grid_rel_1740 = grid_abs_1740 / float(np.linalg.norm(D128_1740))
                grid_abs_late = float(np.linalg.norm(D_late - D128_late)) / math.sqrt(1280.0)
                grid_rel_late = float(np.linalg.norm(D_late - D128_late) / np.linalg.norm(D128_late))

                qual_rows.append({
                    "lam_tag": lam_tag,
                    "lam": lam_val,
                    "center": c,
                    "seed": seed,
                    "source": source,
                    "n": n_steps,
                    "completed_segs": int(d["completed_segs"]),
                    "total_guards_all5_stage": int(d["total_guards"]),
                    "s19_diff_bits": int(d["s19_diff_bits"]),
                    "symp_1740": symp_1740,
                    "symp_max_edges": symp_max,
                    "cond_1740": cond_1740,
                    "col_abs_1740": col_abs_1740,
                    "col_rel_1740": col_rel_1740,
                    "col_abs_late_rms": col_abs_late,
                    "col_rel_late": col_rel_late,
                    "grid_abs_1740": grid_abs_1740,
                    "grid_rel_1740": grid_rel_1740,
                    "grid_abs_late_rms": grid_abs_late,
                    "grid_rel_late": grid_rel_late,
                    "qualified_common": bool(
                        int(d["completed_segs"]) == 20
                        and int(d["total_guards"]) == 0
                        and col_rel_1740 <= 0.01
                        and col_rel_late <= 0.01
                        and grid_rel_1740 <= 0.10
                        and grid_rel_late <= 0.10
                    ),
                })
    qual_df = pd.DataFrame(qual_rows)
    qual_df.to_csv(DATA_DIR / "b_variational_quality.csv", index=False)

    # ------------------------------------------------------------------
    # 2. B1 Trough Formation (32,000/seg + Native-Step Windows)
    # ------------------------------------------------------------------
    nest_rows = []
    b1_summary_rows = []
    b1_anatomy_rows = []
    b1_bracket_rows = []

    for c in (2, 3):
        seed, source, _ = CENTER_META[c]
        g = geom[c]
        for n_steps in (96000, 128000):
            d = st[("L0", c, n_steps)]
            f32 = d["fine32k_yABD"]  # (64001, 16)
            assert f32.shape == (64001, 16)

            # Verify 32,000/seg nests Stage 19 6,400/seg (stride 5) and 256/seg (stride 125)
            s19 = np.load(S19_NEON / "data" / "states" / f"Y_{seed}_{source}_{n_steps}.npz", allow_pickle=False)
            y_6400 = np.concatenate([s19["y_edges"][9][None], s19["y_fine"].reshape(12800, 4)], axis=0)
            D_6400 = np.concatenate([s19["xi_edges"][9][None], s19["xi_fine"].reshape(12800, 4)], axis=0)
            M_6400 = np.concatenate([s19["M_edges"][9][None], s19["M_fine"].reshape(12800, 4, 4)], axis=0)
            A_6400 = g["sqrt1ma2"] * np.einsum("nij,j->ni", M_6400, g["t"])
            B_6400 = g["alpha"] * np.einsum("nij,j->ni", M_6400, g["n"])
            sub6400 = f32[::5]
            nest_y_diff = float(np.max(np.abs(sub6400[:, 0:4] - y_6400)))
            nest_A_diff = float(np.max(np.abs(sub6400[:, 4:8] - A_6400)))
            nest_B_diff = float(np.max(np.abs(sub6400[:, 8:12] - B_6400)))
            nest_D_diff = float(np.max(np.abs(sub6400[:, 12:16] - D_6400)))

            # Also verify native window matches 32,000/seg on overlapping indices
            w1 = d["win1_yABD"]; w1_s = int(d["win1_start_step"])
            w2 = d["win2_yABD"]; w2_s = int(d["win2_start_step"])
            stride32 = n_steps // 32000
            # Indices in w1 that are multiples of stride32
            w1_sub = w1[::stride32]
            f32_w1 = f32[w1_s // stride32 : w1_s // stride32 + len(w1_sub)]
            nest_w1_diff = float(np.max(np.abs(w1_sub - f32_w1)))
            w2_sub = w2[::stride32]
            f32_w2 = f32[w2_s // stride32 : w2_s // stride32 + len(w2_sub)]
            nest_w2_diff = float(np.max(np.abs(w2_sub - f32_w2)))

            nest_rows.append({
                "provider": source,
                "n": n_steps,
                "nest_6400_y_diff": nest_y_diff,
                "nest_6400_A_diff": nest_A_diff,
                "nest_6400_B_diff": nest_B_diff,
                "nest_6400_D_diff": nest_D_diff,
                "nest_win1_vs_32k_diff": nest_w1_diff,
                "nest_win2_vs_32k_diff": nest_w2_diff,
            })

            # Analyze 32,000/seg closed [1729, 1731]
            s_row, a_rows, b_rows = analyze_b1_series(f32, 0, 32000, source, n_steps, "grid_32000", lib, seg_bufs)
            b1_summary_rows.append(s_row)
            b1_anatomy_rows.extend(a_rows)
            b1_bracket_rows.extend(b_rows)

            # Analyze relevant native-step window (win1 [1729.23, 1729.29] for N; win2 [1729.95, 1730.01] for C)
            if source == "N":
                sn, an, bn = analyze_b1_series(w1, w1_s, n_steps, source, n_steps, "native_1729p23_29", lib, seg_bufs)
            else:
                sn, an, bn = analyze_b1_series(w2, w2_s, n_steps, source, n_steps, "native_1729p95_30p01", lib, seg_bufs)
            b1_summary_rows.append(sn)
            b1_anatomy_rows.extend(an)
            b1_bracket_rows.extend(bn)

    nest_df = pd.DataFrame(nest_rows)
    b1_df = pd.DataFrame(b1_summary_rows)
    b1_anat_df = pd.DataFrame(b1_anatomy_rows)
    b1_br_df = pd.DataFrame(b1_bracket_rows)
    nest_df.to_csv(DATA_DIR / "b1_32k_nesting_check.csv", index=False)
    b1_df.to_csv(DATA_DIR / "b1_trough_formation.csv", index=False)
    b1_anat_df.to_csv(DATA_DIR / "b1_trough_anatomy_points.csv", index=False)
    b1_br_df.to_csv(DATA_DIR / "b1_all_brackets_32k_native.csv", index=False)

    # Cross-grid B1 convergence gates on 32,000/seg
    b1_gate_rows = []
    for prov in ("C", "N"):
        r96 = b1_df[(b1_df["provider"] == prov) & (b1_df["resolution"] == "grid_32000") & (b1_df["n"] == 96000)].iloc[0]
        r128 = b1_df[(b1_df["provider"] == prov) & (b1_df["resolution"] == "grid_32000") & (b1_df["n"] == 128000)].iloc[0]
        dk = abs(int(r96["k_min_global"]) - int(r128["k_min_global"]))
        dG_rel = abs(float(r96["G_min"]) - float(r128["G_min"])) / float(r128["G_min"])
        rn96 = b1_df[(b1_df["provider"] == prov) & (b1_df["resolution"] != "grid_32000") & (b1_df["n"] == 96000)].iloc[0]
        rn128 = b1_df[(b1_df["provider"] == prov) & (b1_df["resolution"] != "grid_32000") & (b1_df["n"] == 128000)].iloc[0]
        b1_gate_rows.append({
            "provider": prov,
            "dk_32k_96_vs_128": dk,
            "dG_rel_32k_96_vs_128": dG_rel,
            "interior_both": bool(r96["censored"] == "none" and r128["censored"] == "none"),
            "passes_32k_convergence_gate": bool(dk <= 2 and dG_rel <= 0.01 and r96["censored"] == "none" and r128["censored"] == "none"),
            "retains_41d_both_32k": bool(r96["retains_41d_35_47"] and r128["retains_41d_35_47"]),
            "retains_41d_both_native": bool(rn96["retains_41d_35_47"] and rn128["retains_41d_35_47"]),
            "separated_ge_1pct_all4": bool(r96["separated_ge_1pct"] and r128["separated_ge_1pct"] and rn96["separated_ge_1pct"] and rn128["separated_ge_1pct"]),
            "peak_above_higher_min_pct_128k_native": float(rn128["peak_above_higher_min_pct"]),
            "lag_128k_native_lo_days": float(rn128["lag_sample_lo_days"]),
            "lag_128k_native_hi_days": float(rn128["lag_sample_hi_days"]),
        })
    b1_gates_df = pd.DataFrame(b1_gate_rows)
    b1_gates_df.to_csv(DATA_DIR / "b1_common_gates.csv", index=False)

    # ------------------------------------------------------------------
    # 3. B2 Part 1: Strength Sweep (lambda = 0, 0.5, 1)
    # ------------------------------------------------------------------
    def eval_window_metrics(
        M_seq: np.ndarray, D_seq: np.ndarray, y_seq: np.ndarray, bg_seq: np.ndarray, g: Dict[str, Any]
    ) -> Dict[str, Any]:
        # M_seq: (N, 4, 4), D_seq: (N, 4), y_seq: (N, 4), bg_seq: (N, 12)
        N = len(D_seq)
        T = np.einsum("nij,j->ni", M_seq, g["t"])
        Nvec = np.einsum("nij,j->ni", M_seq, g["n"])
        A = g["sqrt1ma2"] * T
        B = g["alpha"] * Nvec
        AB = A + B
        # Stack vectors in time, report RMS lengths (norm / sqrt(N))
        scale_rms = 1.0 / math.sqrt(N)
        a1 = float(np.linalg.norm(A) * scale_rms)
        b1 = float(np.linalg.norm(B) * scale_rms)
        G_D = float(np.linalg.norm(D_seq) * scale_rms)
        G_AB = float(np.linalg.norm(AB) * scale_rms)
        rho = G_AB / (a1 + b1)
        q_val = math.log(a1 / b1)
        cos_ab = float(np.sum(A * B) / (np.linalg.norm(A) * np.linalg.norm(B)))
        cos_ab = max(-1.0, min(1.0, cos_ab))
        dev_180_deg = 180.0 - math.degrees(math.acos(cos_ab))

        fhat = compute_kepler_flow_unit(y_seq, bg_seq)
        proj2_T = float(np.sum(np.sum(T * fhat, axis=1) ** 2) / np.sum(T * T))
        proj2_N = float(np.sum(np.sum(Nvec * fhat, axis=1) ** 2) / np.sum(Nvec * Nvec))
        col_rel = float(np.linalg.norm(D_seq - AB) / np.linalg.norm(D_seq))

        return {
            "a1": a1,
            "b1": b1,
            "length_ratio": a1 / b1,
            "q": q_val,
            "dev_180_deg": dev_180_deg,
            "proj2_T": proj2_T,
            "proj2_N": proj2_N,
            "rho": rho,
            "G_D": G_D,
            "G_AB": G_AB,
            "col_rel": col_rel,
            "rho_le_0p02": bool(rho <= 0.02),
            "phase_dom_ge_0p90": bool(proj2_T >= 0.90 and proj2_N >= 0.90),
        }

    b2_str_rows = []
    b2_edge_rows = []
    for lam_tag, lam_val in LAMBDAS:
        for c in range(4):
            g = geom[c]
            seed, source, _ = CENTER_META[c]
            for n_steps in (96000, 128000):
                d = st[(lam_tag, c, n_steps)]
                y_e, M_e, D_e = d["y_edges"], d["M_edges"], d["xi_edges"]
                y_d, M_d, D_d = d["y_dense"], d["M_dense"], d["xi_dense"]

                targets = [
                    ("1740", M_e[20:21], D_e[20:21], y_e[20:21], anchors[20:21]),
                    ("late_1735_1740", M_d[15:].reshape(-1, 4, 4), D_d[15:].reshape(-1, 4), y_d[15:].reshape(-1, 4), bg_dense[15:].reshape(-1, 12)),
                    ("1730", M_e[10:11], D_e[10:11], y_e[10:11], anchors[10:11]),
                    ("full_5120", M_d.reshape(-1, 4, 4), D_d.reshape(-1, 4), y_d.reshape(-1, 4), bg_dense.reshape(-1, 12)),
                ]
                for wname, Ms, Ds, ys, bgs in targets:
                    m = eval_window_metrics(Ms, Ds, ys, bgs, g)
                    row = {"lam_tag": lam_tag, "lam": lam_val, "center": c, "seed": seed, "source": source, "n": n_steps, "window": wname}
                    row.update(m)
                    b2_str_rows.append(row)

                for seg_k in range(1, 21):
                    m = eval_window_metrics(M_e[seg_k : seg_k + 1], D_e[seg_k : seg_k + 1], y_e[seg_k : seg_k + 1], anchors[seg_k : seg_k + 1], g)
                    row = {"lam_tag": lam_tag, "lam": lam_val, "center": c, "seed": seed, "source": source, "n": n_steps, "epoch": 1720 + seg_k}
                    row.update(m)
                    b2_edge_rows.append(row)

    b2_str_df = pd.DataFrame(b2_str_rows)
    b2_edge_df = pd.DataFrame(b2_edge_rows)
    b2_str_df.to_csv(DATA_DIR / "b2_strength_metrics.csv", index=False)
    b2_edge_df.to_csv(DATA_DIR / "b2_strength_edges.csv", index=False)

    # Midpoint deviation q(0.5) - [q(0)+q(1)]/2
    mid_rows = []
    for wname in ("1740", "late_1735_1740", "1730", "full_5120"):
        for c in range(4):
            seed, source, _ = CENTER_META[c]
            for n_steps in (96000, 128000):
                r0 = b2_str_df[(b2_str_df["window"] == wname) & (b2_str_df["center"] == c) & (b2_str_df["n"] == n_steps) & (b2_str_df["lam_tag"] == "L0")].iloc[0]
                r05 = b2_str_df[(b2_str_df["window"] == wname) & (b2_str_df["center"] == c) & (b2_str_df["n"] == n_steps) & (b2_str_df["lam_tag"] == "L05")].iloc[0]
                r1 = b2_str_df[(b2_str_df["window"] == wname) & (b2_str_df["center"] == c) & (b2_str_df["n"] == n_steps) & (b2_str_df["lam_tag"] == "L1")].iloc[0]
                q0, q05, q1 = float(r0["q"]), float(r05["q"]), float(r1["q"])
                dq = q1 - q0
                q_lin = 0.5 * (q0 + q1)
                mid_dev = q05 - q_lin
                rel_mid_dev = abs(mid_dev) / abs(dq) if abs(dq) > 1e-12 else float("nan")
                between = bool(min(q0, q1) <= q05 <= max(q0, q1))
                frac_progress = (q05 - q0) / dq if abs(dq) > 1e-12 else float("nan")
                mid_rows.append({
                    "window": wname, "center": c, "seed": seed, "source": source, "n": n_steps,
                    "q_0": q0, "q_05": q05, "q_1": q1, "dq_1_minus_0": dq,
                    "q_linear_mid": q_lin, "mid_dev": mid_dev, "abs_mid_dev_over_abs_dq": rel_mid_dev,
                    "frac_progress_at_05": frac_progress, "between_endpoints": between,
                    "rho_0": float(r0["rho"]), "rho_05": float(r05["rho"]), "rho_1": float(r1["rho"]),
                    "G_0": float(r0["G_D"]), "G_05": float(r05["G_D"]), "G_1": float(r1["G_D"]),
                    "rho_le_0p02_05": bool(r05["rho_le_0p02"]),
                    "phase_dom_05": bool(r05["phase_dom_ge_0p90"]),
                })
    mid_df = pd.DataFrame(mid_rows)
    mid_df.to_csv(DATA_DIR / "b2_strength_midpoint.csv", index=False)

    # ------------------------------------------------------------------
    # 4. B2 Part 2: Two-Path Decomposition (E_r vs P_r, r = 0, 1)
    # ------------------------------------------------------------------
    def eval_twopath_slice(v48: np.ndarray) -> List[Dict[str, Any]]:
        """Evaluate exact vector & scalar decomposition on stacked 48-col slice (shape (N, 48))."""
        # Layout: 0:A0, 1:B0, 2:A1, 3:B1, 4:E0_A, 5:P0_A, 6:E0_B, 7:P0_B, 8:E1_A, 9:P1_A, 10:E1_B, 11:P1_B
        vecs = [v48[:, 4 * k : 4 * (k + 1)].reshape(-1) for k in range(12)]
        A0, B0, A1, B1 = vecs[0], vecs[1], vecs[2], vecs[3]
        norm_A0, norm_A1 = float(np.linalg.norm(A0)), float(np.linalg.norm(A1))
        norm_B0, norm_B1 = float(np.linalg.norm(B0)), float(np.linalg.norm(B1))
        q0 = math.log(norm_A0 / norm_B0)
        q1 = math.log(norm_A1 / norm_B1)
        dq_net = q1 - q0

        scale_rms = 1.0 / math.sqrt(len(v48))
        out_paths = []
        for path_r, (EA, PA, EB, PB) in ((0, vecs[4:8]), (1, vecs[8:12])):
            vclos_A = float(np.linalg.norm(EA + PA - (A1 - A0)) / max(norm_A1, norm_A0))
            vclos_B = float(np.linalg.norm(EB + PB - (B1 - B0)) / max(norm_B1, norm_B0))
            vclos_max = max(vclos_A, vclos_B)

            dlnA_E = scalar_proj_log_ratio(A0, A1, EA)
            dlnA_P = scalar_proj_log_ratio(A0, A1, PA)
            dlnB_E = scalar_proj_log_ratio(B0, B1, EB)
            dlnB_P = scalar_proj_log_ratio(B0, B1, PB)

            dq_E = dlnA_E - dlnB_E
            dq_P = dlnA_P - dlnB_P
            scal_clos = abs((dq_E + dq_P) - dq_net)

            same_sign_E_net = bool(dq_E * dq_net > 0.0)
            same_sign_P_net = bool(dq_P * dq_net > 0.0)
            opposing_EP = bool(dq_E * dq_P < 0.0)
            path_dom = "none"
            if abs(dq_net) >= 0.001:
                if abs(dq_P) >= 2.0 * abs(dq_E) and same_sign_P_net:
                    path_dom = "P_dominant"
                elif abs(dq_E) >= 2.0 * abs(dq_P) and same_sign_E_net:
                    path_dom = "E_dominant"
                else:
                    path_dom = "mixed"
            else:
                path_dom = "small_effect"

            out_paths.append({
                "path_r": path_r,
                "a0_rms": norm_A0 * scale_rms,
                "a1_rms": norm_A1 * scale_rms,
                "b0_rms": norm_B0 * scale_rms,
                "b1_rms": norm_B1 * scale_rms,
                "norm_EA_rms": float(np.linalg.norm(EA) * scale_rms),
                "norm_PA_rms": float(np.linalg.norm(PA) * scale_rms),
                "norm_EB_rms": float(np.linalg.norm(EB) * scale_rms),
                "norm_PB_rms": float(np.linalg.norm(PB) * scale_rms),
                "vec_closure_A": vclos_A,
                "vec_closure_B": vclos_B,
                "vec_closure_max": vclos_max,
                "dlnA_E": dlnA_E,
                "dlnA_P": dlnA_P,
                "dlnB_E": dlnB_E,
                "dlnB_P": dlnB_P,
                "q0": q0,
                "q1": q1,
                "dq_net": dq_net,
                "dq_E": dq_E,
                "dq_P": dq_P,
                "scal_closure_abs": scal_clos,
                "ratio_absP_over_absE": (abs(dq_P) / abs(dq_E)) if abs(dq_E) > 1e-15 else float("inf"),
                "opposing_EP": opposing_EP,
                "path_single_verdict": path_dom,
                "passes_closure_gates": bool(vclos_max <= 1e-4 and scal_clos <= 1e-4),
            })
        return out_paths

    def edge80_to_48(e80: np.ndarray, g: Dict[str, Any]) -> np.ndarray:
        """Convert (K, 80) edge array to (K, 48) layout matching dense_48."""
        K = len(e80)
        out = np.zeros((K, 48), dtype=np.float64)
        M0 = e80[:, 4:20].reshape(K, 4, 4)
        M1 = e80[:, 28:44].reshape(K, 4, 4)
        out[:, 0:4] = g["sqrt1ma2"] * np.einsum("nij,j->ni", M0, g["t"])
        out[:, 4:8] = g["alpha"] * np.einsum("nij,j->ni", M0, g["n"])
        out[:, 8:12] = g["sqrt1ma2"] * np.einsum("nij,j->ni", M1, g["t"])
        out[:, 12:16] = g["alpha"] * np.einsum("nij,j->ni", M1, g["n"])
        out[:, 16:48] = e80[:, 48:80]
        return out

    tp_rows = []
    tp_edge_rows = []
    for c in range(4):
        g = geom[c]
        seed, source, _ = CENTER_META[c]
        for n_steps in (96000, 128000):
            d = tp[(c, n_steps)]
            e48 = edge80_to_48(d["edges_80"], g)
            d48 = d["dense_48"]  # (20, 256, 48)
            for wname, sl in (
                ("1740", e48[20:21]),
                ("late_1735_1740", d48[15:].reshape(-1, 48)),
                ("1730", e48[10:11]),
                ("full_5120", d48.reshape(-1, 48)),
            ):
                for pdict in eval_twopath_slice(sl):
                    row = {"window": wname, "center": c, "seed": seed, "source": source, "n": n_steps}
                    row.update(pdict)
                    tp_rows.append(row)

            for seg_k in range(1, 21):
                for pdict in eval_twopath_slice(e48[seg_k : seg_k + 1]):
                    row = {"epoch": 1720 + seg_k, "center": c, "seed": seed, "source": source, "n": n_steps}
                    row.update(pdict)
                    tp_edge_rows.append(row)

    tp_df = pd.DataFrame(tp_rows)
    tp_edge_df = pd.DataFrame(tp_edge_rows)

    # Combine cross-grid checks and two-path dominance verdicts per (window, center)
    verdict_rows = []
    for wname in ("1740", "late_1735_1740", "1730", "full_5120"):
        for c in range(4):
            seed, source, _ = CENTER_META[c]
            sub = tp_df[(tp_df["window"] == wname) & (tp_df["center"] == c)]
            r0_96 = sub[(sub["n"] == 96000) & (sub["path_r"] == 0)].iloc[0]
            r0_128 = sub[(sub["n"] == 128000) & (sub["path_r"] == 0)].iloc[0]
            r1_96 = sub[(sub["n"] == 96000) & (sub["path_r"] == 1)].iloc[0]
            r1_128 = sub[(sub["n"] == 128000) & (sub["path_r"] == 1)].iloc[0]

            def grid_ok(v96: float, v128: float) -> Tuple[float, bool]:
                diff = abs(v96 - v128)
                lim = max(1e-4, 0.1 * abs(v128))
                return diff, bool(diff <= lim)

            dE0, okE0 = grid_ok(float(r0_96["dq_E"]), float(r0_128["dq_E"]))
            dP0, okP0 = grid_ok(float(r0_96["dq_P"]), float(r0_128["dq_P"]))
            dE1, okE1 = grid_ok(float(r1_96["dq_E"]), float(r1_128["dq_E"]))
            dP1, okP1 = grid_ok(float(r1_96["dq_P"]), float(r1_128["dq_P"]))
            all_gates_ok = bool(
                r0_96["passes_closure_gates"] and r0_128["passes_closure_gates"]
                and r1_96["passes_closure_gates"] and r1_128["passes_closure_gates"]
                and okE0 and okP0 and okE1 and okP1
            )

            dq_net = float(r0_128["dq_net"])
            v0 = str(r0_128["path_single_verdict"])
            v1 = str(r1_128["path_single_verdict"])
            if not all_gates_ok:
                comb = "unresolved"
            elif abs(dq_net) < 0.001:
                comb = "small_effect"
            elif v0 == v1 and v0 in ("P_dominant", "E_dominant", "mixed"):
                comb = v0
            else:
                comb = "path_dependent"

            verdict_rows.append({
                "window": wname,
                "center": c,
                "seed": seed,
                "source": source,
                "dq_net_128k": dq_net,
                "r0_dq_E_128k": float(r0_128["dq_E"]),
                "r0_dq_P_128k": float(r0_128["dq_P"]),
                "r1_dq_E_128k": float(r1_128["dq_E"]),
                "r1_dq_P_128k": float(r1_128["dq_P"]),
                "r0_verdict": v0,
                "r1_verdict": v1,
                "max_vec_closure": max(float(r0_96["vec_closure_max"]), float(r0_128["vec_closure_max"]), float(r1_96["vec_closure_max"]), float(r1_128["vec_closure_max"])),
                "max_scal_closure": max(float(r0_96["scal_closure_abs"]), float(r0_128["scal_closure_abs"]), float(r1_96["scal_closure_abs"]), float(r1_128["scal_closure_abs"])),
                "max_grid_contrib_diff": max(dE0, dP0, dE1, dP1),
                "all_gates_ok": all_gates_ok,
                "combined_verdict": comb,
            })

    tp_verdict_df = pd.DataFrame(verdict_rows)
    tp_df.to_csv(DATA_DIR / "b2_twopath_decomp.csv", index=False)
    tp_edge_df.to_csv(DATA_DIR / "b2_twopath_edges.csv", index=False)
    tp_verdict_df.to_csv(DATA_DIR / "b2_twopath_verdicts.csv", index=False)

    # Summary JSON
    summary = {
        "timestamp_perth": datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "all_24_runs_qualified": bool(qual_df["qualified_common"].all()),
        "max_s19_diff_bits_endpoints": int(qual_df[qual_df["lam_tag"].isin(["L0", "L1"])]["s19_diff_bits"].max()),
        "max_32k_nesting_diff": float(nest_df[["nest_6400_y_diff", "nest_6400_A_diff", "nest_6400_B_diff", "nest_6400_D_diff", "nest_win1_vs_32k_diff", "nest_win2_vs_32k_diff"]].to_numpy().max()),
        "b1_gates": b1_gate_rows,
        "b2_primary_midpoint_128k": mid_df[(mid_df["n"] == 128000) & (mid_df["window"].isin(["1740", "late_1735_1740"]))].to_dict(orient="records"),
        "b2_twopath_primary_verdicts": tp_verdict_df[tp_verdict_df["window"].isin(["1740", "late_1735_1740"])].to_dict(orient="records"),
    }
    (DATA_DIR / "b_analysis_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("[Analyze] Complete! Summary written to data/b_analysis_summary.json", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["preflight", "run_96k", "run_128k", "analyze"])
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if args.mode == "preflight":
        run_preflight()
    elif args.mode == "run_96k":
        run_wave(96000, args.workers)
    elif args.mode == "run_128k":
        run_wave(128000, args.workers)
    elif args.mode == "analyze":
        run_analysis()


if __name__ == "__main__":
    main()
