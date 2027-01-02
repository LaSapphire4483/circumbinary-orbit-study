#!/usr/bin/env python3
"""
Round 05 Stage 22 Part B (Neon Independent):
  - Pre-flight verification (--mode preflight)
  - Resumable wave runner for all 72 fresh 36-ODE (y, M, D_T, D_W, D_J, D_F) runs
    (--mode run_wave --start-idx A --end-idx B --workers 4)
  - Old-start bitwise reference verification against Stage 21 / Stage 20 archives
    (--mode verify_old_refs)

All outputs live strictly under round-05/stage-22/neon/.
All prior stages and shared/ are strictly read-only.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import ctypes
import hashlib
import json
import math
import subprocess
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S12_SH = REPO / "round-05" / "stage-12" / "shared"
S15_SH = REPO / "round-05" / "stage-15" / "shared"
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
S21_NEON = REPO / "round-05" / "stage-21" / "neon"
S22_SH = REPO / "round-05" / "stage-22" / "shared"
S22_NEON = REPO / "round-05" / "stage-22" / "neon"

DATA_DIR = S22_NEON / "data"
RUNS_DIR = DATA_DIR / "runs"
LOG_DIR = S22_NEON / "logs"

CACHE_12 = Path("/tmp/s12_ephem_cache")
CACHE_15 = Path("/tmp/s15_ephem_cache")
BUILD_DIR = Path("/tmp/s22_neon_build")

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
DIR_NAMES = ("T", "W", "J", "F")


def perth_now() -> str:
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_s22_starts() -> Dict[str, Dict[str, Any]]:
    raw_bin = (S22_SH / "starts.bin").read_bytes()
    assert len(raw_bin) == 18 * 256
    arr_all = np.frombuffer(raw_bin, dtype="<f8").reshape(18, 8, 4)

    with open(S22_SH / "starts.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 18

    starts: Dict[str, Dict[str, Any]] = {}
    for idx, r in enumerate(rows):
        off = int(r["offset"])
        assert off == idx * 256
        rec = raw_bin[off : off + 256]
        assert sha256_bytes(rec) == r["sha256"], f"SHA mismatch {r['id']}"
        blk = arr_all[idx].copy()  # [z, n, t, u, T, W, J, F]
        for k, label in enumerate(("z", "n", "t", "u", "T", "W", "J", "F")):
            hx = np.array([float.fromhex(r[f"{label}_{c}"]) for c in ("x", "y", "px", "py")], dtype=np.float64)
            assert np.array_equal(blk[k].view(np.uint64), hx.view(np.uint64)), f"Hex mismatch {r['id']} {label}"
        alpha = float.fromhex(r["alpha_hex"])
        beta = float.fromhex(r["beta_hex"])
        starts[r["id"]] = {
            "idx": idx,
            "id": r["id"],
            "center": int(r["center"]),
            "history": r["history"],
            "provider": r["provider"],
            "tick": int(r["tick"]),
            "dM_deg": float(r["dM_deg"]),
            "old_id": r["old_id"],
            "a": float(r["a"]),
            "e": float(r["e"]),
            "varpi_deg": float(r["varpi_deg"]),
            "M_deg": float(r["M_deg"]),
            "alpha_hex": r["alpha_hex"],
            "beta_hex": r["beta_hex"],
            "alpha": alpha,
            "beta": beta,
            "z": blk[0].copy(),
            "n": blk[1].copy(),
            "t": blk[2].copy(),
            "u": blk[3].copy(),
            "D4": blk[4:8].copy(),  # shape (4, 4): rows T, W, J, F
            "sha256": r["sha256"],
        }
    return starts


def load_s22_plan() -> List[Dict[str, Any]]:
    with open(S22_SH / "plan.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 72
    return [
        {
            "run": r["run"],
            "id": r["id"],
            "n": int(r["n"]),
            "arm": r["arm"],
            "remove": int(r["remove"]),
            "reference": r["reference"],
        }
        for r in rows
    ]


def compile_kernel_s22() -> Path:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    so = BUILD_DIR / "librk8_s22.so"
    subprocess.run([
        "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
        "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
        "-shared", "-fPIC", str(S22_NEON / "src" / "rk8_s22.c"), "-lm", "-o", str(so),
    ], check=True)
    return so


def load_lib_s22(so_path: Path) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(so_path))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)
    c_vp = ctypes.c_void_p

    lib.probe_ep_double_s22.argtypes = [c_vp, ctypes.c_int, ctypes.c_double, ctypes.c_int, p_dbl]
    lib.probe_ep_double_s22.restype = None
    lib.get_cells_nbytes_s22.argtypes = []
    lib.get_cells_nbytes_s22.restype = ctypes.c_size_t
    lib.probe_schedule_dw10_s22.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int]
    lib.probe_schedule_dw10_s22.restype = ctypes.c_double
    lib.probe_rhs_jac_s22.argtypes = [p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl, p_dbl, p_dbl]
    lib.probe_rhs_jac_s22.restype = None
    lib.run_kepler_var_rk8_s22.argtypes = [p_dbl, p_dbl, ctypes.c_int, ctypes.c_int, p_dbl, p_dbl]
    lib.run_kepler_var_rk8_s22.restype = ctypes.c_int
    lib.run_var4_rk8_s22.argtypes = [
        ctypes.c_char_p,
        p_dbl, p_dbl, p_dbl,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int,
        p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl,
        p_i32, p_i64, p_i32, p_i32, p_i32, p_i32, p_i64,
    ]
    lib.run_var4_rk8_s22.restype = ctypes.c_int
    return lib


def load_anchors_high_1720_1740() -> np.ndarray:
    anc = np.fromfile(S15_SH / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    return anc[220 * 65 : 240 * 65 + 1 : 65, :, :, 0].reshape(21, 12).copy()


def kepler_two_body_analytic(q0: np.ndarray, dt_segs: np.ndarray) -> np.ndarray:
    x, v = q0[:2], q0[2:]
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


def run_preflight() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()

    starts = load_s22_starts()
    plan = load_s22_plan()
    so_path = compile_kernel_s22()
    lib = load_lib_s22(so_path)
    p_dbl = ctypes.POINTER(ctypes.c_double)

    nbytes = int(lib.get_cells_nbytes_s22())
    assert nbytes == 22609920

    # 1. Verify all 18 starts: orbital elements, orthogonality, unit norms, direction recomposition
    anchors = load_anchors_high_1720_1740()
    cm0 = 0.5 * (anchors[0, 0:4] + anchors[0, 4:8])
    max_ortho_err = 0.0
    max_recomp_err = 0.0
    max_elem_err = 0.0
    for sid, st in starts.items():
        n, t, u = st["n"], st["t"], st["u"]
        a_w, b_w = st["alpha"], st["beta"]
        D4 = st["D4"]
        v0 = starts[f"j{st['center']}_z0"]["D4"][0]
        o_err = max(
            abs(float(np.linalg.norm(n)) - 1.0),
            abs(float(np.linalg.norm(t)) - 1.0),
            abs(float(np.linalg.norm(u)) - 1.0),
            abs(float(np.dot(n, t))),
            abs(float(np.dot(n, u))),
            abs(float(np.dot(v0, n)) - b_w),
            max(abs(float(np.linalg.norm(D4[k])) - 1.0) for k in range(4)),
        )
        max_ortho_err = max(max_ortho_err, o_err)
        recomps = [
            math.sqrt(1.0 - a_w * a_w) * t + a_w * n,
            math.sqrt(1.0 - b_w * b_w) * t + b_w * n,
            math.sqrt(1.0 - a_w * a_w) * u + a_w * n,
            math.sqrt(1.0 - b_w * b_w) * u + b_w * n,
        ]
        for k in range(4):
            max_recomp_err = max(max_recomp_err, float(np.linalg.norm(D4[k] - recomps[k])))
        # Check F == v0 exact bitwise
        assert np.array_equal(D4[3].view(np.uint64), v0.view(np.uint64)), f"F != v0 on {sid}"

        rel = st["z"] - cm0
        r = math.hypot(rel[0], rel[1])
        h = rel[0] * rel[3] - rel[1] * rel[2]
        a_c = 1.0 / (2.0 / r - (rel[2] ** 2 + rel[3] ** 2) / MU_ASTRO)
        ex = (rel[3] * h) / MU_ASTRO - rel[0] / r
        ey = -(rel[2] * h) / MU_ASTRO - rel[1] / r
        e_c = math.hypot(ex, ey)
        varpi_c = math.degrees(math.atan2(ey, ex))
        se = (rel[0] * rel[2] + rel[1] * rel[3]) / math.sqrt(a_c * MU_ASTRO)
        M_c = math.degrees(math.atan2(se, 1.0 - r / a_c) - se)
        max_elem_err = max(max_elem_err, abs(a_c - st["a"]), abs(e_c - st["e"]), abs(varpi_c - st["varpi_deg"]) * 1e-4, abs(M_c - st["M_deg"]) * 1e-4)
    assert max_ortho_err < 2e-14 and max_recomp_err < 2e-14 and max_elem_err < 1e-13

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
            lib.probe_ep_double_s22(
                ctypes.cast(grid_buf, ctypes.c_void_p),
                ctypes.c_int(int(pr["i"])),
                ctypes.c_double(float(pr["c"])),
                ctypes.c_int(int(pr["N"])),
                out12.ctypes.data_as(p_dbl),
            )
            ref12 = np.array([float.fromhex(str(pr[col])) for col in ("x0","y0","vx0","vy0","x1","y1","vx1","vy1","x2","y2","vx2","vy2")], dtype=np.float64)
            probe_max_err = max(probe_max_err, float(np.max(np.abs(out12 - ref12))))
    assert probe_max_err == 0.0

    # 3. Local Dual4 AD vs CD4 (h = 1e-4..1e-7) + local symplecticity (normalized & raw logged)
    bg0 = np.ascontiguousarray(anchors[0], dtype=np.float64)
    sc = np.ascontiguousarray(UNITS, dtype=np.float64)
    max_cd4_by_h = {h: 0.0 for h in (1e-4, 1e-5, 1e-6, 1e-7)}
    max_local_symp_rel = 0.0
    max_local_symp_abs = 0.0
    for sid in ("j1_m4", "j1_z0", "j1_p4", "j3_m4", "j3_z0", "j3_p4"):
        y0 = np.ascontiguousarray(starts[sid]["z"], dtype=np.float64)
        for dw10 in (0.0, -0.5, -1.0):
            f0 = np.zeros(4, dtype=np.float64)
            J_ad = np.zeros(16, dtype=np.float64)
            lib.probe_rhs_jac_s22(bg0.ctypes.data_as(p_dbl), y0.ctypes.data_as(p_dbl), ctypes.c_double(dw10), ctypes.c_double(-1.0), sc.ctypes.data_as(p_dbl), f0.ctypes.data_as(p_dbl), J_ad.ctypes.data_as(p_dbl))
            J_ad = J_ad.reshape(4, 4)
            Jp = J_ad * (UNITS[:, None] / UNITS[None, :])
            sa = float(np.linalg.norm(OMEGA_SYMP @ Jp + Jp.T @ OMEGA_SYMP))
            sr = sa / float(np.linalg.norm(Jp))
            max_local_symp_abs = max(max_local_symp_abs, sa)
            max_local_symp_rel = max(max_local_symp_rel, sr)

            for h in max_cd4_by_h:
                J_cd = np.zeros((4, 4), dtype=np.float64)
                for col in range(4):
                    vals = []
                    for mult in (-2.0, -1.0, 1.0, 2.0):
                        yp = y0.copy()
                        yp[col] += mult * h * UNITS[col]
                        fp = np.zeros(4, dtype=np.float64)
                        Jd = np.zeros(16, dtype=np.float64)
                        lib.probe_rhs_jac_s22(bg0.ctypes.data_as(p_dbl), yp.ctypes.data_as(p_dbl), ctypes.c_double(dw10), ctypes.c_double(-1.0), sc.ctypes.data_as(p_dbl), fp.ctypes.data_as(p_dbl), Jd.ctypes.data_as(p_dbl))
                        vals.append(fp)
                    df_col = (vals[0] - 8.0 * vals[1] + 8.0 * vals[2] - vals[3]) / (12.0 * h)
                    J_cd[:, col] = df_col / UNITS
                max_cd4_by_h[h] = max(max_cd4_by_h[h], float(np.linalg.norm(J_ad - J_cd) / np.linalg.norm(J_ad)))

    assert max_local_symp_rel < 1e-13
    assert max_cd4_by_h[1e-4] < 1e-11 and max_cd4_by_h[1e-5] < 1e-10 and max_cd4_by_h[1e-6] < 1e-9 and max_cd4_by_h[1e-7] < 1e-8

    # 4. Zero-switch & ramp schedule check
    for seg_idx in range(20):
        for u_i in (0, 45, 50, 55, 99):
            assert lib.probe_schedule_dw10_s22(0, seg_idx, u_i, 0.0, 100) == 0.0
    assert lib.probe_schedule_dw10_s22(1, 0, 45, 0.0, 100) == 0.0
    assert abs(lib.probe_schedule_dw10_s22(1, 0, 50, 0.0, 100) - (-0.5)) < 1e-15
    assert lib.probe_schedule_dw10_s22(1, 0, 55, 0.0, 100) == -1.0
    assert lib.probe_schedule_dw10_s22(1, 1, 0, 0.0, 100) == -1.0

    # 5. 20-segment pure Kepler variational check at 96k
    kep_checks = []
    dt_segs = np.arange(21, dtype=np.float64)
    for sid in ("j1_z0", "j3_z0"):
        q0 = np.ascontiguousarray(starts[sid]["z"] - cm0, dtype=np.float64)
        y_out = np.zeros((21, 4), dtype=np.float64)
        M_out = np.zeros((21, 4, 4), dtype=np.float64)
        rc = lib.run_kepler_var_rk8_s22(q0.ctypes.data_as(p_dbl), sc.ctypes.data_as(p_dbl), 20, 96000, y_out.ctypes.data_as(p_dbl), M_out.ctypes.data_as(p_dbl))
        assert rc == 0
        y_ref, M_ref = kepler_analytic_stm(q0, dt_segs)
        y_err = float(np.max(np.linalg.norm((y_out - y_ref) / UNITS[None, :], axis=1)))
        m_err = float(np.max(np.linalg.norm(M_out - M_ref, axis=(1, 2)) / np.linalg.norm(M_ref, axis=(1, 2))))
        assert y_err < 1e-9 and m_err < 1e-8
        kep_checks.append({"id": sid, "max_y_err": y_err, "max_M_rel_err": m_err})

    # 6. 1-seg 4-column pilot on j1_m4 and j3_m4 (r00, r32 at 96k): check col_rel, symp, cond, and 0-bit match on y,M,D_T vs Stage 21
    pilot_rows = []
    for sid, old_sid in (("j1_m4", "j1_mS-"), ("j3_m4", "j3_mS-")):
        st = starts[sid]
        for arm, rem in (("r00", 0), ("r32", 1)):
            ye = np.zeros((2, 4), dtype=np.float64)
            Me = np.zeros((2, 4, 4), dtype=np.float64)
            De = np.zeros((2, 4, 4), dtype=np.float64)
            yd = np.zeros((1, 256, 4), dtype=np.float64)
            Md = np.zeros((1, 256, 4, 4), dtype=np.float64)
            Dd = np.zeros((1, 256, 4, 4), dtype=np.float64)
            aud = np.zeros((1, 5), dtype=np.float64)
            comp, gh, gr = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0)
            fs, fst, fsg, nst = ctypes.c_int32(-1), ctypes.c_int32(-1), ctypes.c_int32(-1), ctypes.c_int64(0)
            rc = lib.run_var4_rk8_s22(
                str(CACHE_15).encode("utf-8"),
                np.ascontiguousarray(st["z"]).ctypes.data_as(p_dbl),
                np.ascontiguousarray(st["D4"]).ctypes.data_as(p_dbl),
                sc.ctypes.data_as(p_dbl),
                1720, 1, 96000, rem, 256,
                ye.ctypes.data_as(p_dbl), Me.ctypes.data_as(p_dbl), De.ctypes.data_as(p_dbl),
                yd.ctypes.data_as(p_dbl), Md.ctypes.data_as(p_dbl), Dd.ctypes.data_as(p_dbl),
                aud.ctypes.data_as(p_dbl),
                ctypes.byref(comp), ctypes.byref(gh), ctypes.byref(gr),
                ctypes.byref(fs), ctypes.byref(fst), ctypes.byref(fsg), ctypes.byref(nst),
            )
            assert rc == 0 and comp.value == 1 and gh.value == 0 and gr.value == 0
            M1 = Me[1]
            Jp = M1 * (UNITS[:, None] / UNITS[None, :])
            symp1 = float(np.linalg.norm(Jp.T @ OMEGA_SYMP @ Jp - OMEGA_SYMP))
            cond1 = float(np.linalg.cond(M1))
            max_col_rel = max(float(np.linalg.norm(De[1, c] - M1 @ st["D4"][c]) / np.linalg.norm(De[1, c])) for c in range(4))
            assert symp1 < 1e-7 and max_col_rel < 1e-8
            # Verify 0-bit match of y, M, D_T against Stage 21 archive seg 0!
            with np.load(S21_NEON / "data" / "runs" / f"{old_sid}_96000_{arm}.npz") as z21:
                b_y = int(np.count_nonzero(yd[0].view(np.uint64) != z21["y_dense"][0].view(np.uint64)))
                b_M = int(np.count_nonzero(Md[0].view(np.uint64) != z21["M_dense"][0].view(np.uint64)))
                b_T = int(np.count_nonzero(Dd[0, :, 0, :].view(np.uint64) != z21["xi_dense"][0].view(np.uint64)))
            assert b_y == 0 and b_M == 0 and b_T == 0, f"Pilot S21 bitwise diff {sid} {arm}: {b_y},{b_M},{b_T}"
            pilot_rows.append({
                "id": sid, "arm": arm, "symp1": symp1, "cond1": cond1,
                "max_col_rel_4dirs": max_col_rel, "s21_diff_bits_y_M_DT": b_y + b_M + b_T,
            })

    summary = {
        "timestamp_perth": perth_now(),
        "wall_sec": round(time.monotonic() - t0, 3),
        "starts_verified": 18,
        "plan_rows": len(plan),
        "max_ortho_err": max_ortho_err,
        "max_recomp_err": max_recomp_err,
        "max_elem_err": max_elem_err,
        "seam_diffs": seam_diffs,
        "probe_counts": probe_counts,
        "probe_max_err": probe_max_err,
        "max_local_symp_rel": max_local_symp_rel,
        "max_local_symp_abs": max_local_symp_abs,
        "max_cd4_by_h": {str(k): v for k, v in max_cd4_by_h.items()},
        "kepler_20seg_96k": kep_checks,
        "pilot_1seg_96k": pilot_rows,
        "all_preflight_passed": True,
    }
    (DATA_DIR / "b_preflight_checks.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    (LOG_DIR / "part_B_preflight.log").write_text(f"[{perth_now()}] Pre-flight PASSED in {summary['wall_sec']} s\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


def run_single_job(args: Tuple[str, Dict[str, Any], Dict[str, Any]]) -> Dict[str, Any]:
    so_path_str, pr, st = args
    run_id = pr["run"]
    out_path = RUNS_DIR / f"{run_id}.npz"
    if out_path.exists():
        with np.load(out_path) as z:
            return {
                "run": run_id, "id": pr["id"], "n": pr["n"], "arm": pr["arm"], "remove": pr["remove"],
                "reference": pr["reference"], "completed_segs": int(z["completed_segs"]),
                "total_guards": int(z["total_guards"]), "guard_reason": int(z["guard_reason"]),
                "fail_seg": int(z["fail_seg"]), "fail_step": int(z["fail_step"]), "fail_stage": int(z["fail_stage"]),
                "total_steps": int(z["total_steps"]), "wall_sec": float(z["wall_sec"]),
                "resumed_existing": 1, "npz_sha256": sha256_file(out_path),
            }

    lib = load_lib_s22(Path(so_path_str))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    sc = np.ascontiguousarray(UNITS, dtype=np.float64)

    n_segs = 20
    n_steps = pr["n"]
    rem = pr["remove"]
    ye = np.zeros((n_segs + 1, 4), dtype=np.float64)
    Me = np.zeros((n_segs + 1, 4, 4), dtype=np.float64)
    De = np.zeros((n_segs + 1, 4, 4), dtype=np.float64)
    yd = np.zeros((n_segs, 256, 4), dtype=np.float64)
    Md = np.zeros((n_segs, 256, 4, 4), dtype=np.float64)
    Dd = np.zeros((n_segs, 256, 4, 4), dtype=np.float64)
    aud = np.zeros((n_segs, 5), dtype=np.float64)
    comp, gh, gr = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0)
    fs, fst, fsg, nst = ctypes.c_int32(-1), ctypes.c_int32(-1), ctypes.c_int32(-1), ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_var4_rk8_s22(
        str(CACHE_15).encode("utf-8"),
        np.ascontiguousarray(st["z"], dtype=np.float64).ctypes.data_as(p_dbl),
        np.ascontiguousarray(st["D4"], dtype=np.float64).ctypes.data_as(p_dbl),
        sc.ctypes.data_as(p_dbl),
        1720, n_segs, n_steps, rem, 256,
        ye.ctypes.data_as(p_dbl), Me.ctypes.data_as(p_dbl), De.ctypes.data_as(p_dbl),
        yd.ctypes.data_as(p_dbl), Md.ctypes.data_as(p_dbl), Dd.ctypes.data_as(p_dbl),
        aud.ctypes.data_as(p_dbl),
        ctypes.byref(comp), ctypes.byref(gh), ctypes.byref(gr),
        ctypes.byref(fs), ctypes.byref(fst), ctypes.byref(fsg), ctypes.byref(nst),
    )
    wall = time.monotonic() - t0
    assert rc == 0, f"C kernel error {rc} on {run_id}"
    c_val = int(comp.value)

    np.savez_compressed(
        out_path,
        run=run_id,
        id=pr["id"],
        center=st["center"],
        history=st["history"],
        provider=st["provider"],
        tick=st["tick"],
        dM_deg=st["dM_deg"],
        n=n_steps,
        arm=pr["arm"],
        remove=rem,
        reference=pr["reference"],
        alpha_hex=st["alpha_hex"],
        beta_hex=st["beta_hex"],
        start_sha256=st["sha256"],
        y_edges=ye[: c_val + 1],
        M_edges=Me[: c_val + 1],
        D_edges=De[: c_val + 1],
        y_dense=yd[:c_val],
        M_dense=Md[:c_val],
        D_dense=Dd[:c_val],
        seg_audit=aud[: min(n_segs, c_val + (1 if int(gh.value) > 0 else 0))],
        completed_segs=c_val,
        total_guards=int(gh.value),
        guard_reason=int(gr.value),
        fail_seg=int(fs.value),
        fail_step=int(fst.value),
        fail_stage=int(fsg.value),
        total_steps=int(nst.value),
        wall_sec=wall,
    )
    return {
        "run": run_id, "id": pr["id"], "n": n_steps, "arm": pr["arm"], "remove": rem,
        "reference": pr["reference"], "completed_segs": c_val,
        "total_guards": int(gh.value), "guard_reason": int(gr.value),
        "fail_seg": int(fs.value), "fail_step": int(fst.value), "fail_stage": int(fsg.value),
        "total_steps": int(nst.value), "wall_sec": round(wall, 3),
        "resumed_existing": 0, "npz_sha256": sha256_file(out_path),
    }


def run_wave(start_idx: int, end_idx: int, workers: int) -> None:
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    starts = load_s22_starts()
    plan = load_s22_plan()
    so_path = compile_kernel_s22()

    sub = plan[start_idx:end_idx]
    jobs = [(str(so_path), pr, starts[pr["id"]]) for pr in sub]
    t0 = time.monotonic()
    log_path = LOG_DIR / "part_B_runs.log"
    with open(log_path, "a", encoding="utf-8") as lf:
        lf.write(f"[{perth_now()}] Wave [{start_idx}:{end_idx}] start ({len(jobs)} jobs, workers={workers})\n")
        lf.flush()
        with cf.ProcessPoolExecutor(max_workers=workers) as pool:
            for idx, res in enumerate(pool.map(run_single_job, jobs), start_idx):
                msg = f"[{perth_now()}] #{idx+1:02d}/72 {res['run']} comp={res['completed_segs']} guards={res['total_guards']} steps={res['total_steps']} wall={res['wall_sec']}s"
                print(msg, flush=True)
                lf.write(msg + "\n")
                lf.flush()
        lf.write(f"[{perth_now()}] Wave [{start_idx}:{end_idx}] done in {time.monotonic()-t0:.2f}s\n")


def verify_old_refs() -> None:
    """Build consolidated runlog, guard log, and 24-row old-start bitwise comparison audit."""
    starts = load_s22_starts()
    plan = load_s22_plan()
    runlog_rows = []
    guard_rows = []
    ref_rows = []

    for pr in plan:
        p = RUNS_DIR / f"{pr['run']}.npz"
        assert p.exists(), f"Missing run archive {p}"
        with np.load(p) as z:
            comp = int(z["completed_segs"])
            gh = int(z["total_guards"])
            gr = int(z["guard_reason"])
            fs = int(z["fail_seg"])
            fst = int(z["fail_step"])
            fsg = int(z["fail_stage"])
            nst = int(z["total_steps"])
            wall = float(z["wall_sec"])
            y_d = z["y_dense"]
            M_d = z["M_dense"]
            D_d = z["D_dense"]
            aud = z["seg_audit"]

        runlog_rows.append({
            "run": pr["run"], "id": pr["id"], "n": pr["n"], "arm": pr["arm"], "remove": pr["remove"],
            "reference": pr["reference"], "completed_segs": comp, "total_guards": gh, "guard_reason": gr,
            "fail_seg": fs, "fail_step": fst, "fail_stage": fsg, "total_steps": nst,
            "peak_e": math.sqrt(float(aud[:, 0].max())), "peak_bin_ratio": float(aud[:, 1].max()),
            "min_a": float(aud[:, 2].min()), "max_a": float(aud[:, 3].max()),
            "wall_sec": round(wall, 3), "npz_sha256": sha256_file(p),
        })
        if gh > 0 or comp < 20:
            guard_rows.append({
                "run": pr["run"], "id": pr["id"], "n": pr["n"], "arm": pr["arm"],
                "completed_segs": comp, "guard_reason": gr, "fail_seg": fs,
                "fail_step": fst, "fail_stage": fsg, "total_steps": nst,
            })

        if pr["reference"]:
            st = starts[pr["id"]]
            ref_name = pr["reference"]
            if st["tick"] == 0:
                tag20 = "L0" if pr["arm"] == "r00" else "L1"
                old_p = S20_NEON / "data" / "states" / f"{tag20}_{st['history']}_N_{pr['n']}.npz"
                old_kind = "stage20_rk8_s20"
            else:
                old_p = S21_NEON / "data" / "runs" / f"{ref_name}.npz"
                old_kind = "stage21_rk8_s21"
            with np.load(old_p) as zo:
                y_o = zo["y_dense"][:comp]
                M_o = zo["M_dense"][:comp]
                D_o = zo["xi_dense"][:comp]
            by = int(np.count_nonzero(y_d.view(np.uint64) != y_o.view(np.uint64)))
            bM = int(np.count_nonzero(M_d.view(np.uint64) != M_o.view(np.uint64)))
            bT = int(np.count_nonzero(D_d[:, :, 0, :].view(np.uint64) != D_o.view(np.uint64)))
            dy = float(np.max(np.abs(y_d - y_o)))
            dM = float(np.max(np.abs(M_d - M_o)))
            dT_rel = float(np.linalg.norm((D_d[:, :, 0, :] - D_o).ravel()) / np.linalg.norm(D_o.ravel()))
            ref_rows.append({
                "run": pr["run"], "reference": ref_name, "old_source_kind": old_kind,
                "old_file": str(old_p.relative_to(REPO)), "old_file_sha256": sha256_file(old_p),
                "endianness": "little-endian float64 (<f8)",
                "y_diff_bits": by, "M_diff_bits": bM, "DT_diff_bits": bT,
                "bitwise_identical_y_M_DT": int(by == 0 and bM == 0 and bT == 0),
                "max_abs_dy": dy, "max_abs_dM": dM, "rel_dDT": dT_rel,
            })

    pd.DataFrame(runlog_rows).to_csv(DATA_DIR / "b_runlog.csv", index=False)
    pd.DataFrame(guard_rows).to_csv(DATA_DIR / "b_guard_events.csv", index=False)
    df_ref = pd.DataFrame(ref_rows)
    df_ref.to_csv(DATA_DIR / "b_old_start_bitwise_refs.csv", index=False)
    print(f"Verified 72 runs: guards={len(guard_rows)}, old_refs={len(df_ref)}, bitwise_s21_matches={int(df_ref[df_ref['old_source_kind']=='stage21_rk8_s21']['bitwise_identical_y_M_DT'].sum())}/16")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["preflight", "run_wave", "verify_old_refs"])
    ap.add_argument("--start-idx", type=int, default=0)
    ap.add_argument("--end-idx", type=int, default=72)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if args.mode == "preflight":
        run_preflight()
    elif args.mode == "run_wave":
        run_wave(args.start_idx, args.end_idx, args.workers)
    elif args.mode == "verify_old_refs":
        verify_old_refs()


if __name__ == "__main__":
    main()
