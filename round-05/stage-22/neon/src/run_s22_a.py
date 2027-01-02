#!/usr/bin/env python3
"""
Round 05 Stage 22 Part A (Neon Independent):
  - A1: Independent raw-archive rescore of BOTH Codex & Neon Stage 21 raw arrays
        (and verified historical reuse archives) for T (transported) and F (fixed v0).
  - A2: Deep verification of N96 . N (j3_mS-, dM = -0.01 deg) counterexample,
        4-direction weight/tangent decomposition (T, W, J, F) on stored M, and
        6-run unmodified native replay via Stage 21 rk8_s21.c.
  - A3: Complete technical audits (Stage 20 prose N96 a1 & rho bounds, j1_w- guard &
        grid spread, Stage 21 seal cache audit, cross-version vs same-version 10-seg
        controls, endpoint high-word audit, 18-probe original vs amended preflight).

All outputs live strictly under round-05/stage-22/neon/.
All prior stages and shared/ are strictly read-only.
"""

from __future__ import annotations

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
S15_SH = REPO / "round-05" / "stage-15" / "shared"
S19_CDX = REPO / "round-05" / "stage-19" / "codex" / "raw"
S20_CDX = REPO / "round-05" / "stage-20" / "codex" / "raw"
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
S21_SH = REPO / "round-05" / "stage-21" / "shared"
S21_CDX = REPO / "round-05" / "stage-21" / "codex"
S21_NEON = REPO / "round-05" / "stage-21" / "neon"
S22_NEON = REPO / "round-05" / "stage-22" / "neon"

DATA_DIR = S22_NEON / "data"
LOG_DIR = S22_NEON / "logs"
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

WINDOWS: Dict[str, slice] = {str(k): slice((k - 1720) * 256, (k - 1720) * 256 + 1) for k in range(1720, 1741)}
WINDOWS["late"] = slice(3841, 5121)
WINDOWS["full"] = slice(1, 5121)
PRIMARY_WINDOWS = ("1740", "late")
SUMMARY_WINDOWS = ("1740", "late", "1730", "full")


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


def compile_orig_s21() -> Path:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    so = BUILD_DIR / "librk8_s21_orig.so"
    if not so.exists():
        subprocess.run([
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
            "-shared", "-fPIC", str(S21_NEON / "src" / "rk8_s21.c"), "-lm", "-o", str(so),
        ], check=True)
    return so


def compile_orig_s20() -> Path:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    so = BUILD_DIR / "librk8_s20_orig.so"
    if not so.exists():
        subprocess.run([
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
            "-shared", "-fPIC", str(S20_NEON / "src" / "rk8_s20.c"), "-lm", "-o", str(so),
        ], check=True)
    return so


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
    lib.probe_rhs_jac_s21.argtypes = [p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl, p_dbl, p_dbl]
    lib.probe_rhs_jac_s21.restype = None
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


def load_s21_starts() -> Dict[str, Dict[str, Any]]:
    raw_bin = (S21_SH / "starts.bin").read_bytes()
    assert len(raw_bin) == 16 * 128
    arr_all = np.frombuffer(raw_bin, dtype="<f8").reshape(16, 4, 4)
    starts: Dict[str, Dict[str, Any]] = {}
    with open(S21_SH / "starts.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 16
    for idx, r in enumerate(rows):
        off = int(r["offset"])
        rec = raw_bin[off : off + 128]
        assert sha256_bytes(rec) == r["sha256"]
        blk = arr_all[idx].copy()
        alpha = float.fromhex(r["alpha_hex"])
        starts[r["id"]] = {
            "id": r["id"],
            "center": int(r["center"]),
            "history": r["history"],
            "provider": r["provider"],
            "phase": r["phase"],
            "dM": float(r["dM"]),
            "dvarpi": float(r["dvarpi"]),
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


def load_s21_plan() -> List[Dict[str, Any]]:
    with open(S21_SH / "plan.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 136
    return [
        {
            "run": r["run"],
            "id": r["id"],
            "n": int(r["n"]),
            "arm": r["arm"],
            "lambda32": "" if r["lambda32"] == "" else int(r["lambda32"]),
            "allow_s20_reuse": int(r["allow_s20_reuse"]),
        }
        for r in rows
    ]


def load_anchors_high_1720_1740() -> np.ndarray:
    anc = np.fromfile(S15_SH / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    return anc[220 * 65 : 240 * 65 + 1 : 65, :, :, 0].reshape(21, 12).copy()


def eval_bg_both_conventions(lib: ctypes.CDLL) -> Tuple[np.ndarray, np.ndarray]:
    """Return (bg_anchor_high, bg_ep256), each shape (5121, 12)."""
    nbytes = int(lib.get_cells_nbytes_s21())
    p_dbl = ctypes.POINTER(ctypes.c_double)
    anchors = load_anchors_high_1720_1740()
    bg_anc = np.zeros((5121, 12), dtype=np.float64)
    bg_ep = np.zeros((5121, 12), dtype=np.float64)
    bg_anc[0] = anchors[0]
    bg_ep[0] = anchors[0]
    buf = np.zeros(12, dtype=np.float64)
    buf_ptr = buf.ctypes.data_as(p_dbl)
    for s in range(20):
        raw = (CACHE_15 / f"{1720 + s}.cells").read_bytes()
        assert len(raw) == nbytes
        cbuf = ctypes.create_string_buffer(raw, nbytes)
        vp = ctypes.cast(cbuf, ctypes.c_void_p)
        for k in range(1, 257):
            lib.probe_ep_double_s21(vp, ctypes.c_int(k), ctypes.c_double(0.0), ctypes.c_int(256), buf_ptr)
            bg_ep[s * 256 + k] = buf
            if k == 256:
                bg_anc[s * 256 + k] = anchors[s + 1]
            else:
                bg_anc[s * 256 + k] = buf
    return bg_anc, bg_ep


def load_raw_run(
    team: str, pr: Dict[str, Any], st: Dict[str, Any]
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, int, Dict[str, Any]]:
    """Load raw (y, M, D, completed_segs, meta) directly from archived .npz."""
    arm = pr["arm"]
    n = pr["n"]
    center = st["center"]
    reuse = pr["allow_s20_reuse"]

    if team == "Codex":
        if reuse == 1:
            if arm == "r16":
                path = S20_CDX / f"pair_{center}_{n}.npz"
                with np.load(path) as z:
                    samp = z["half"].reshape(20, 256, 6, 4)
                    start6 = z["initial"][48:72].reshape(6, 4)
                    comp = int(z["complete"]) - 1720
                    rc = int(z["rc"])
                    steps = int(z["stats"][:, 12].sum())
            else:
                pref = "Y" if arm == "r00" else "Yminus10"
                path = S19_CDX / f"{pref}_{center}_{n}.npz"
                with np.load(path) as z:
                    samp = z["samples"]
                    start6 = z["initial"]
                    comp = int(z["stopped"]) - 1720
                    rc = 0
                    steps = int(z["stats"][:, 4].sum())
        else:
            path = S21_CDX / "raw" / f"{pr['run']}.npz"
            with np.load(path) as z:
                samp = z["samples"]
                start6 = z["start"]
                comp = int(z["complete"]) - 1720
                rc = int(z["code"])
                steps = int(z["audit"][:, 4].sum())
        raw = np.concatenate([start6[None], samp.reshape(-1, 6, 4)], axis=0)
        y = raw[:, 0].copy()
        M = (raw[:, 1:5] / UNITS).transpose(0, 2, 1).copy()
        D = (raw[:, 5] / UNITS).copy()
        assert np.allclose(M[0], np.eye(4), atol=0.0, rtol=0.0)
        assert np.allclose(y[0], st["z"], atol=0.0, rtol=0.0)
        assert np.allclose(D[0], st["v"], atol=1e-15, rtol=0.0)
        meta = {"source": str(path.relative_to(REPO)), "rc": rc, "steps": steps, "completed_segs": comp}
        return y, M, D, comp, meta
    else:
        if reuse == 1:
            arm_map = {"r00": "L0", "r16": "L05", "r32": "L1"}
            path = S20_NEON / "data" / "states" / f"{arm_map[arm]}_{st['history']}_{st['provider']}_{n}.npz"
        else:
            path = S21_NEON / "data" / "runs" / f"{pr['run']}.npz"
        with np.load(path) as z:
            comp = int(z["completed_segs"])
            y = np.concatenate([z["y_edges"][0:1], z["y_dense"][:comp].reshape(-1, 4)], axis=0)
            M = np.concatenate([z["M_edges"][0:1], z["M_dense"][:comp].reshape(-1, 4, 4)], axis=0)
            D = np.concatenate([z["xi_edges"][0:1], z["xi_dense"][:comp].reshape(-1, 4)], axis=0)
            gr = int(z["guard_reason"]) if "guard_reason" in z else int(z["total_guards"])
            steps = int(z["total_steps"]) if "total_steps" in z else comp * n
        assert np.allclose(M[0], np.eye(4), atol=0.0, rtol=0.0)
        assert np.array_equal(y[0].view(np.uint64), st["z"].view(np.uint64))
        assert np.array_equal(D[0].view(np.uint64), st["v"].view(np.uint64))
        meta = {"source": str(path.relative_to(REPO)), "rc": gr, "steps": steps, "completed_segs": comp}
        return y, M, D, comp, meta


def kepler_tangent_series(y: np.ndarray, bg_cm: np.ndarray) -> np.ndarray:
    x = (y - bg_cm[: len(y)]) / UNITS[None, :]
    r = np.hypot(x[:, 0], x[:, 1])
    tang = np.concatenate([x[:, 2:4], -x[:, 0:2] / (r[:, None] ** 3)], axis=1)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    return tang


def eval_window_metrics(
    A: np.ndarray,
    B: np.ndarray,
    D_used: np.ndarray,
    Mv_vec: np.ndarray,
    D_ref128: np.ndarray,
    tang: np.ndarray,
    sl: slice,
) -> Dict[str, Any]:
    A1 = A[sl]
    B1 = B[sl]
    C1 = D_used[sl]
    MV1 = Mv_vec[sl]
    Z1 = D_ref128[sl]
    T1 = tang[sl]
    npts = len(A1)
    la_tot = float(np.linalg.norm(A1.ravel()))
    lb_tot = float(np.linalg.norm(B1.ravel()))
    ld_tot = float(np.linalg.norm(C1.ravel()))
    lz_tot = float(np.linalg.norm(Z1.ravel()))
    if min(la_tot, lb_tot, ld_tot, lz_tot) <= 1e-12:
        return {"valid": False, "why": "small_denom"}
    la_rms = la_tot / math.sqrt(npts)
    lb_rms = lb_tot / math.sqrt(npts)
    G_rms = ld_tot / math.sqrt(npts)
    q = math.log(la_tot / lb_tot)
    ab_tot = float(np.linalg.norm((A1 + B1).ravel()))
    rho = ab_tot / (la_tot + lb_tot)
    uA = A1 / la_tot
    uB = B1 / lb_tot
    half_chord = min(1.0, 0.5 * float(np.linalg.norm((uA + uB).ravel())))
    delta_deg = math.degrees(2.0 * math.asin(half_chord))
    phaseA = float(np.sum(np.sum(T1 * A1, axis=1) ** 2)) / (la_tot * la_tot)
    phaseB = float(np.sum(np.sum(T1 * B1, axis=1) ** 2)) / (lb_tot * lb_tot)
    col_rel = float(np.linalg.norm((MV1 - C1).ravel())) / ld_tot
    sum_err = float(np.linalg.norm(((A1 + B1) - C1).ravel())) / ld_tot
    grid_rel = float(np.linalg.norm((C1 - Z1).ravel())) / lz_tot
    near = rho <= 0.02
    phase_ok = min(phaseA, phaseB) >= 0.90
    valid = (col_rel <= 0.01) and (grid_rel <= 0.10)
    return {
        "valid": valid,
        "why": "" if valid else ("col_fail" if col_rel > 0.01 else "grid_fail"),
        "la": la_rms,
        "lb": lb_rms,
        "G": G_rms,
        "q": q,
        "rho": rho,
        "delta_deg": delta_deg,
        "phaseA": phaseA,
        "phaseB": phaseB,
        "col_rel": col_rel,
        "sum_err": sum_err,
        "grid_D_rel": grid_rel,
        "near_2pct": near,
        "phase_ok": phase_ok,
    }


def resolved_sign(x96: float, x128: float, ok: bool) -> Tuple[bool, int]:
    if not ok or not (math.isfinite(x96) and math.isfinite(x128)):
        return False, 0
    if x96 * x128 > 0.0 and abs(x128) > max(1e-6, 5.0 * abs(x128 - x96)):
        return True, 1 if x128 > 0.0 else -1
    return False, 0


def native_replay_worker(args: Tuple[str, np.ndarray, np.ndarray, int, int, float, int]) -> Dict[str, Any]:
    """Run unmodified Stage 21 rk8_s21.c and compare bitwise against archived Neon .npz."""
    so_path_str, z0, v0, n_steps, sched_mode, lam, n_segs = args
    lib = load_lib_s21(Path(so_path_str))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    sc = np.ascontiguousarray(UNITS, dtype=np.float64)
    ye = np.zeros((n_segs + 1, 4), dtype=np.float64)
    Me = np.zeros((n_segs + 1, 4, 4), dtype=np.float64)
    xe = np.zeros((n_segs + 1, 4), dtype=np.float64)
    yd = np.zeros((n_segs, 256, 4), dtype=np.float64)
    Md = np.zeros((n_segs, 256, 4, 4), dtype=np.float64)
    xd = np.zeros((n_segs, 256, 4), dtype=np.float64)
    comp, gh, gr, nst = ctypes.c_int32(0), ctypes.c_int64(0), ctypes.c_int32(0), ctypes.c_int64(0)
    t0 = time.monotonic()
    rc = lib.run_var_rk8_s21(
        str(CACHE_15).encode("utf-8"),
        np.ascontiguousarray(z0, dtype=np.float64).ctypes.data_as(p_dbl),
        np.ascontiguousarray(v0, dtype=np.float64).ctypes.data_as(p_dbl),
        sc.ctypes.data_as(p_dbl),
        1720, n_segs, n_steps, sched_mode, ctypes.c_double(lam), 256,
        ye.ctypes.data_as(p_dbl), Me.ctypes.data_as(p_dbl), xe.ctypes.data_as(p_dbl),
        yd.ctypes.data_as(p_dbl), Md.ctypes.data_as(p_dbl), xd.ctypes.data_as(p_dbl),
        ctypes.byref(comp), ctypes.byref(gh), ctypes.byref(gr), ctypes.byref(nst),
    )
    wall = time.monotonic() - t0
    return {
        "rc": rc, "completed_segs": int(comp.value), "guards": int(gh.value),
        "guard_reason": int(gr.value), "steps": int(nst.value), "wall_sec": wall,
        "y_edges": ye, "M_edges": Me, "xi_edges": xe,
        "y_dense": yd, "M_dense": Md, "xi_dense": xd,
    }


def main() -> None:
    t_start = time.monotonic()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log_lines: List[str] = [f"[{perth_now()}] Stage 22 Part A start"]

    so21 = compile_orig_s21()
    so20 = compile_orig_s20()
    lib21 = load_lib_s21(so21)

    starts = load_s21_starts()
    plan = load_s21_plan()
    plan_by_key = {(p["id"], p["arm"], p["n"]): p for p in plan}

    bg_anc, bg_ep = eval_bg_both_conventions(lib21)
    cm_anc = 0.5 * (bg_anc[:, 0:4] + bg_anc[:, 4:8])
    cm_ep = 0.5 * (bg_ep[:, 0:4] + bg_ep[:, 4:8])

    # =========================================================================
    # A1: Independent raw-archive rescore for ALL 16 starts x {r00,r16,r32} x {96k,128k}
    # =========================================================================
    log_lines.append(f"[{perth_now()}] A1: rescoring Codex & Neon Stage 21 raw archives")
    a1_rows: List[Dict[str, Any]] = []
    # Keep loaded arrays for j3_mS-, j1_w-, and projection endpoint audit
    j3ms_cache: Dict[Tuple[str, str, int], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    j1wm_cache: Dict[Tuple[str, str, int], Tuple[np.ndarray, np.ndarray, np.ndarray, int, Dict[str, Any]]] = {}
    proj_ep_diffs: List[Dict[str, Any]] = []

    for team in ("Codex", "Neon"):
        for sid, st in starts.items():
            v0 = starts[f"j{st['center']}_ref"]["v"]
            n_vec = st["n"]
            t_vec = st["t"]
            v_vec = st["v"]
            alpha = st["alpha"]
            s_alpha = st["sqrt1ma2"]
            beta = float(np.dot(v0, n_vec))
            u_raw = v0 - beta * n_vec
            u_vec = u_raw / float(np.linalg.norm(u_raw))
            s_beta = math.sqrt(1.0 - beta * beta)

            for arm in ("r00", "r16", "r32"):
                pr96 = plan_by_key[(sid, arm, 96000)]
                pr128 = plan_by_key[(sid, arm, 128000)]
                y96, M96, D96, c96, meta96 = load_raw_run(team, pr96, st)
                y128, M128, D128, c128, meta128 = load_raw_run(team, pr128, st)
                lim = min(len(y96), len(y128))

                tang96 = kepler_tangent_series(y96, cm_anc)
                tang128 = kepler_tangent_series(y128, cm_anc)

                if sid == "j3_mS-":
                    j3ms_cache[(team, arm, 96000)] = (y96, M96, D96, tang96)
                    j3ms_cache[(team, arm, 128000)] = (y128, M128, D128, tang128)
                if sid == "j1_w-":
                    j1wm_cache[(team, arm, 96000)] = (y96, M96, D96, c96, meta96)
                    j1wm_cache[(team, arm, 128000)] = (y128, M128, D128, c128, meta128)

                # Endpoint high-word projection audit on Neon runs
                if team == "Neon":
                    tang128_ep = kepler_tangent_series(y128, cm_ep)
                    AT_128 = s_alpha * (M128 @ t_vec)
                    BT_128 = alpha * (M128 @ n_vec)
                    for wname in SUMMARY_WINDOWS:
                        sl = WINDOWS[wname]
                        if sl.stop > len(y128):
                            continue
                        A1 = AT_128[sl]
                        B1 = BT_128[sl]
                        la2 = float(np.sum(A1 * A1))
                        lb2 = float(np.sum(B1 * B1))
                        if min(la2, lb2) <= 1e-24:
                            continue
                        pA_anc = float(np.sum(np.sum(tang128[sl] * A1, axis=1) ** 2)) / la2
                        pB_anc = float(np.sum(np.sum(tang128[sl] * B1, axis=1) ** 2)) / lb2
                        pA_ep = float(np.sum(np.sum(tang128_ep[sl] * A1, axis=1) ** 2)) / la2
                        pB_ep = float(np.sum(np.sum(tang128_ep[sl] * B1, axis=1) ** 2)) / lb2
                        proj_ep_diffs.append({
                            "id": sid, "arm": arm, "n": 128000, "window": wname,
                            "d_phaseA": abs(pA_anc - pA_ep), "d_phaseB": abs(pB_anc - pB_ep),
                            "class_changed": int((min(pA_anc, pB_anc) >= 0.90) != (min(pA_ep, pB_ep) >= 0.90)),
                        })

                for dlabel in ("T", "F"):
                    if dlabel == "T":
                        A96 = s_alpha * (M96 @ t_vec)
                        B96 = alpha * (M96 @ n_vec)
                        Mv96 = M96 @ v_vec
                        Du96 = D96
                        A128 = s_alpha * (M128 @ t_vec)
                        B128 = alpha * (M128 @ n_vec)
                        Mv128 = M128 @ v_vec
                        Du128 = D128
                        ev_layer = "archived_rescore_direct_col"
                        h_val = alpha
                    else:
                        A96 = s_beta * (M96 @ u_vec)
                        B96 = beta * (M96 @ n_vec)
                        Mv96 = M96 @ v0
                        Du96 = Mv96
                        A128 = s_beta * (M128 @ u_vec)
                        B128 = beta * (M128 @ n_vec)
                        Mv128 = M128 @ v0
                        Du128 = Mv128
                        ev_layer = "archived_rescore_matrix_reconstruct"
                        h_val = beta

                    for wname, sl in WINDOWS.items():
                        if sl.stop > lim:
                            continue
                        m96 = eval_window_metrics(A96, B96, Du96, Mv96, Du128, tang96, sl)
                        m128 = eval_window_metrics(A128, B128, Du128, Mv128, Du128, tang128, sl)
                        pair_ok = (
                            m96.get("valid", False)
                            and m128.get("valid", False)
                            and (m96.get("near_2pct") == m128.get("near_2pct"))
                            and (m96.get("phase_ok") == m128.get("phase_ok"))
                        )
                        for n_grid, md, c_seg in ((96000, m96, c96), (128000, m128, c128)):
                            row = {
                                "team": team,
                                "id": sid,
                                "center": st["center"],
                                "history": st["history"],
                                "provider": st["provider"],
                                "phase": st["phase"],
                                "is_nonzero_offset": int(st["phase"] != "ref"),
                                "arm": arm,
                                "n": n_grid,
                                "direction": dlabel,
                                "evidence_layer": ev_layer,
                                "window": wname,
                                "completed_segs": c_seg,
                                "common_end_seg": 1720 + (lim - 1) // 256,
                                "weight_h": h_val,
                                "pair_grid_D_rel": m96.get("grid_D_rel", float("nan")),
                                "pair_qualified": int(pair_ok),
                            }
                            row.update(md)
                            a1_rows.append(row)

    df_a1 = pd.DataFrame(a1_rows)
    df_a1.to_csv(DATA_DIR / "a1_rescore_all.csv", index=False)

    # Build A1 contrasts (Delta = r32 - r00, and F - T) & 2% crossings inventory
    contrast_rows: List[Dict[str, Any]] = []
    crossing_rows: List[Dict[str, Any]] = []
    a1_idx = df_a1.set_index(["team", "id", "arm", "n", "direction", "window"])

    for team in ("Codex", "Neon"):
        for sid, st in starts.items():
            for wname in SUMMARY_WINDOWS:
                for dlabel in ("T", "F"):
                    keys_ok = all((team, sid, arm, n, dlabel, wname) in a1_idx.index for arm in ("r00", "r16", "r32") for n in (96000, 128000))
                    if not keys_ok:
                        contrast_rows.append({
                            "team": team, "id": sid, "history": st["history"], "phase": st["phase"],
                            "window": wname, "direction": dlabel, "qualified": 0, "reason": "censored_or_guard_stopped",
                        })
                        continue
                    r0_96 = a1_idx.loc[(team, sid, "r00", 96000, dlabel, wname)]
                    r0_128 = a1_idx.loc[(team, sid, "r00", 128000, dlabel, wname)]
                    r1_96 = a1_idx.loc[(team, sid, "r32", 96000, dlabel, wname)]
                    r1_128 = a1_idx.loc[(team, sid, "r32", 128000, dlabel, wname)]
                    rh_128 = a1_idx.loc[(team, sid, "r16", 128000, dlabel, wname)]
                    rh_96 = a1_idx.loc[(team, sid, "r16", 96000, dlabel, wname)]
                    ok_all = bool(r0_128["pair_qualified"] and rh_128["pair_qualified"] and r1_128["pair_qualified"])
                    dq96 = float(r1_96["q"] - r0_96["q"])
                    dq128 = float(r1_128["q"] - r0_128["q"])
                    drho96 = float(r1_96["rho"] - r0_96["rho"])
                    drho128 = float(r1_128["rho"] - r0_128["rho"])
                    dG96 = float(r1_96["G"] - r0_96["G"])
                    dG128 = float(r1_128["G"] - r0_128["G"])
                    ng96 = (float(r1_96["G"]) - float(r0_96["G"])) / (float(r1_96["G"]) + float(r0_96["G"]))
                    ng128 = (float(r1_128["G"]) - float(r0_128["G"])) / (float(r1_128["G"]) + float(r0_128["G"]))
                    res_dq, s_dq = resolved_sign(dq96, dq128, ok_all)
                    res_dr, s_dr = resolved_sign(drho96, drho128, ok_all)
                    res_ng, s_ng = resolved_sign(ng96, ng128, ok_all)
                    contrast_rows.append({
                        "team": team, "id": sid, "history": st["history"], "phase": st["phase"],
                        "window": wname, "direction": dlabel, "qualified": int(ok_all), "reason": "" if ok_all else "gate_fail",
                        "q_r00_128": float(r0_128["q"]), "q_r16_128": float(rh_128["q"]), "q_r32_128": float(r1_128["q"]),
                        "rho_r00_128": float(r0_128["rho"]), "rho_r16_128": float(rh_128["rho"]), "rho_r32_128": float(r1_128["rho"]),
                        "G_r00_128": float(r0_128["G"]), "G_r16_128": float(rh_128["G"]), "G_r32_128": float(r1_128["G"]),
                        "dq_96": dq96, "dq_128": dq128, "dq_sign": s_dq, "dq_resolved": int(res_dq),
                        "drho_96": drho96, "drho_128": drho128, "drho_sign": s_dr, "drho_resolved": int(res_dr),
                        "dG_96": dG96, "dG_128": dG128, "normG_96": ng96, "normG_128": ng128,
                        "normG_sign": s_ng, "normG_resolved": int(res_ng),
                    })

        # 36 nonzero (id, arm) combinations per primary window
        for wname in PRIMARY_WINDOWS:
            for sid, st in starts.items():
                if st["phase"] == "ref":
                    continue
                for arm in ("r00", "r16", "r32"):
                    has_T = (team, sid, arm, 128000, "T", wname) in a1_idx.index
                    has_F = (team, sid, arm, 128000, "F", wname) in a1_idx.index
                    if not (has_T and has_F):
                        crossing_rows.append({
                            "team": team, "window": wname, "id": sid, "history": st["history"],
                            "phase": st["phase"], "arm": arm, "eligible": 0,
                            "why_ineligible": "guard_stopped_r00", "crossed_2pct": 0,
                        })
                        continue
                    t128 = a1_idx.loc[(team, sid, arm, 128000, "T", wname)]
                    f128 = a1_idx.loc[(team, sid, arm, 128000, "F", wname)]
                    t96 = a1_idx.loc[(team, sid, arm, 96000, "T", wname)]
                    f96 = a1_idx.loc[(team, sid, arm, 96000, "F", wname)]
                    elig = bool(t128["pair_qualified"] and f128["pair_qualified"])
                    crossed = int(elig and (bool(t128["near_2pct"]) != bool(f128["near_2pct"])))
                    crossing_rows.append({
                        "team": team, "window": wname, "id": sid, "history": st["history"],
                        "phase": st["phase"], "arm": arm, "eligible": int(elig),
                        "why_ineligible": "" if elig else f"T:{t96['why']}/{t128['why']};F:{f96['why']}/{f128['why']}",
                        "rho_T_128": float(t128["rho"]), "rho_F_128": float(f128["rho"]),
                        "near_T": int(bool(t128["near_2pct"])), "near_F": int(bool(f128["near_2pct"])),
                        "crossed_2pct": crossed,
                        "transition": f"{'in' if t128['near_2pct'] else 'out'}->{'in' if f128['near_2pct'] else 'out'}" if elig else "ineligible",
                    })

    df_con = pd.DataFrame(contrast_rows)
    df_con.to_csv(DATA_DIR / "a1_direction_contrasts.csv", index=False)
    df_cross = pd.DataFrame(crossing_rows)
    df_cross.to_csv(DATA_DIR / "a1_2pct_crossings.csv", index=False)

    # =========================================================================
    # A2: Deep verification of N96 . N, dM = -0.01 deg (j3_mS-) + 4-dir decomposition
    #     + 6-run unmodified native replay with Stage 21 rk8_s21.c
    # =========================================================================
    log_lines.append(f"[{perth_now()}] A2: analyzing j3_mS- 4-direction decomposition on stored M")
    st_j3m = starts["j3_mS-"]
    v0_j3 = starts["j3_ref"]["v"]
    n_j3m = st_j3m["n"]
    t_j3m = st_j3m["t"]
    alpha_j3 = st_j3m["alpha"]
    s_alpha_j3 = st_j3m["sqrt1ma2"]
    beta_j3m = float(np.dot(v0_j3, n_j3m))
    u_j3m_raw = v0_j3 - beta_j3m * n_j3m
    u_j3m = u_j3m_raw / float(np.linalg.norm(u_j3m_raw))
    s_beta_j3m = math.sqrt(1.0 - beta_j3m * beta_j3m)
    weight_rel_inc = (beta_j3m - alpha_j3) / alpha_j3
    q_shift_analytic = 0.5 * math.log((1.0 - beta_j3m * beta_j3m) / (1.0 - alpha_j3 * alpha_j3)) - math.log(beta_j3m / alpha_j3)

    v_dirs_j3m = {
        "T": (t_j3m, alpha_j3, s_alpha_j3, st_j3m["v"]),
        "W": (t_j3m, beta_j3m, s_beta_j3m, s_beta_j3m * t_j3m + beta_j3m * n_j3m),
        "J": (u_j3m, alpha_j3, s_alpha_j3, s_alpha_j3 * u_j3m + alpha_j3 * n_j3m),
        "F": (u_j3m, beta_j3m, s_beta_j3m, v0_j3),
    }
    a2_4dir_rows: List[Dict[str, Any]] = []
    for team in ("Codex", "Neon"):
        for arm in ("r00", "r16", "r32"):
            y96, M96, D96, tang96 = j3ms_cache[(team, arm, 96000)]
            y128, M128, D128, tang128 = j3ms_cache[(team, arm, 128000)]
            for dname, (d_tan, h_w, s_hw, v_dir) in v_dirs_j3m.items():
                A96 = s_hw * (M96 @ d_tan)
                B96 = h_w * (M96 @ n_j3m)
                Mv96 = M96 @ v_dir
                Du96 = D96 if dname == "T" else Mv96
                A128 = s_hw * (M128 @ d_tan)
                B128 = h_w * (M128 @ n_j3m)
                Mv128 = M128 @ v_dir
                Du128 = D128 if dname == "T" else Mv128
                ev_layer = "archived_rescore_direct_col" if dname == "T" else "archived_rescore_matrix_reconstruct"
                for wname, sl in WINDOWS.items():
                    m96 = eval_window_metrics(A96, B96, Du96, Mv96, Du128, tang96, sl)
                    m128 = eval_window_metrics(A128, B128, Du128, Mv128, Du128, tang128, sl)
                    for n_grid, md in ((96000, m96), (128000, m128)):
                        rec = {
                            "team": team, "id": "j3_mS-", "arm": arm, "n": n_grid,
                            "direction": dname, "evidence_layer": ev_layer, "window": wname,
                            "weight_h": h_w,
                        }
                        rec.update(md)
                        a2_4dir_rows.append(rec)

    df_a2 = pd.DataFrame(a2_4dir_rows)
    df_a2.to_csv(DATA_DIR / "a2_j3ms_minus_4dir.csv", index=False)

    # Summarize A2 contrasts & q-shift identity residual
    a2_idx = df_a2.set_index(["team", "arm", "n", "direction", "window"])
    a2_con_rows: List[Dict[str, Any]] = []
    max_q_shift_err = 0.0
    for team in ("Codex", "Neon"):
        for wname in SUMMARY_WINDOWS:
            for dname in ("T", "W", "J", "F"):
                r0_96 = a2_idx.loc[(team, "r00", 96000, dname, wname)]
                r0_128 = a2_idx.loc[(team, "r00", 128000, dname, wname)]
                rh_128 = a2_idx.loc[(team, "r16", 128000, dname, wname)]
                r1_96 = a2_idx.loc[(team, "r32", 96000, dname, wname)]
                r1_128 = a2_idx.loc[(team, "r32", 128000, dname, wname)]
                dq96, dq128 = float(r1_96["q"] - r0_96["q"]), float(r1_128["q"] - r0_128["q"])
                dr96, dr128 = float(r1_96["rho"] - r0_96["rho"]), float(r1_128["rho"] - r0_128["rho"])
                dG96, dG128 = float(r1_96["G"] - r0_96["G"]), float(r1_128["G"] - r0_128["G"])
                ng96 = dG96 / (float(r1_96["G"]) + float(r0_96["G"]))
                ng128 = dG128 / (float(r1_128["G"]) + float(r0_128["G"]))
                if dname == "W":
                    for arm in ("r00", "r16", "r32"):
                        for ng in (96000, 128000):
                            obs_shift = float(a2_idx.loc[(team, arm, ng, "W", wname)]["q"] - a2_idx.loc[(team, arm, ng, "T", wname)]["q"])
                            max_q_shift_err = max(max_q_shift_err, abs(obs_shift - q_shift_analytic))
                a2_con_rows.append({
                    "team": team, "window": wname, "direction": dname,
                    "q_r00": float(r0_128["q"]), "q_r16": float(rh_128["q"]), "q_r32": float(r1_128["q"]),
                    "rho_r00_pct": 100.0 * float(r0_128["rho"]), "rho_r16_pct": 100.0 * float(rh_128["rho"]), "rho_r32_pct": 100.0 * float(r1_128["rho"]),
                    "G_r00": float(r0_128["G"]), "G_r16": float(rh_128["G"]), "G_r32": float(r1_128["G"]),
                    "dq_128": dq128, "dq_sign": resolved_sign(dq96, dq128, True)[1],
                    "drho_128": dr128, "drho_sign": resolved_sign(dr96, dr128, True)[1],
                    "dG_128": dG128, "normG_128": ng128, "normG_sign": resolved_sign(ng96, ng128, True)[1],
                    "q_shift_vs_T_r00": float(r0_128["q"] - a2_idx.loc[(team, "r00", 128000, "T", wname)]["q"]),
                })
    df_a2_con = pd.DataFrame(a2_con_rows)
    df_a2_con.to_csv(DATA_DIR / "a2_j3ms_minus_contrasts.csv", index=False)

    # A2 Native Replay: 6 runs of j3_mS- via unmodified Stage 21 rk8_s21.c
    log_lines.append(f"[{perth_now()}] A2: running 6 unmodified native replays of j3_mS- via Stage 21 rk8_s21.c")
    replay_jobs = []
    replay_meta = []
    for arm, lam in (("r00", 0.0), ("r16", 0.5), ("r32", 1.0)):
        for n_steps in (96000, 128000):
            replay_jobs.append((str(so21), st_j3m["z"], st_j3m["v"], n_steps, 0, lam, 20))
            replay_meta.append((arm, lam, n_steps))

    native_rows: List[Dict[str, Any]] = []
    with cf.ProcessPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(native_replay_worker, replay_jobs))

    for (arm, lam, n_steps), res in zip(replay_meta, results):
        arch_path = S21_NEON / "data" / "runs" / f"j3_mS-_{n_steps}_{arm}.npz"
        with np.load(arch_path) as z:
            bits = {}
            max_abs = 0.0
            for arr_name in ("y_edges", "M_edges", "xi_edges", "y_dense", "M_dense", "xi_dense"):
                a_new = res[arr_name]
                a_old = z[arr_name]
                bits[arr_name] = int(np.count_nonzero(a_new.view(np.uint64) != a_old.view(np.uint64)))
                max_abs = max(max_abs, float(np.max(np.abs(a_new - a_old))))
        tot_bits = sum(bits.values())
        native_rows.append({
            "run": f"j3_mS-_{n_steps}_{arm}",
            "evidence_layer": "native_replay",
            "arm": arm, "lam": lam, "n": n_steps,
            "rc": res["rc"], "completed_segs": res["completed_segs"], "guards": res["guards"],
            "steps": res["steps"], "wall_sec": round(res["wall_sec"], 3),
            "y_edges_diff_bits": bits["y_edges"], "M_edges_diff_bits": bits["M_edges"], "xi_edges_diff_bits": bits["xi_edges"],
            "y_dense_diff_bits": bits["y_dense"], "M_dense_diff_bits": bits["M_dense"], "xi_dense_diff_bits": bits["xi_dense"],
            "total_diff_bits": tot_bits, "max_abs_diff": max_abs,
            "archive_sha256": sha256_file(arch_path),
        })
        assert res["rc"] == 0 and res["completed_segs"] == 20 and res["guards"] == 0 and tot_bits == 0, f"Native replay mismatch {arm} {n_steps}: {tot_bits}"
    df_nat = pd.DataFrame(native_rows)
    df_nat.to_csv(DATA_DIR / "a2_native_replay_j3ms_minus.csv", index=False)
    log_lines.append(f"[{perth_now()}] A2: all 6/6 native replays passed with 0 diff bits")

    # =========================================================================
    # A3: All technical audits
    # =========================================================================
    log_lines.append(f"[{perth_now()}] A3: running technical audits")

    # A3-1: Stage 20 N96 1740 a1 lengths and C128 rho bounds directly from raw Neon S20 .npz
    s20_prose_rows: List[Dict[str, Any]] = []
    for sid in ("j2_ref", "j3_ref"):
        st = starts[sid]
        for arm, tag in (("r00", "L0"), ("r16", "L05"), ("r32", "L1")):
            p = S20_NEON / "data" / "states" / f"{tag}_{st['history']}_{st['provider']}_128000.npz"
            with np.load(p) as z:
                M_1740 = z["M_edges"][20]
            a1 = float(np.linalg.norm(st["sqrt1ma2"] * (M_1740 @ st["t"])))
            b1 = float(np.linalg.norm(st["alpha"] * (M_1740 @ st["n"])))
            s20_prose_rows.append({
                "check": "N96_1740_a1", "id": sid, "history": st["history"], "provider": st["provider"],
                "arm": tag, "exact_value": a1, "rounded_3dp": f"{a1:.3f}", "b1_exact": b1,
            })
    for sid in ("j0_ref", "j1_ref"):
        st = starts[sid]
        for arm, tag in (("r00", "L0"), ("r16", "L05"), ("r32", "L1")):
            for n_steps in (96000, 128000):
                p = S20_NEON / "data" / "states" / f"{tag}_{st['history']}_{st['provider']}_{n_steps}.npz"
                with np.load(p) as z:
                    M_all = np.concatenate([z["M_edges"][0:1], z["M_dense"].reshape(-1, 4, 4)], axis=0)
                A = st["sqrt1ma2"] * (M_all @ st["t"])
                B = st["alpha"] * (M_all @ st["n"])
                for wname in PRIMARY_WINDOWS:
                    sl = WINDOWS[wname]
                    A1, B1 = A[sl], B[sl]
                    la = float(np.linalg.norm(A1.ravel()))
                    lb = float(np.linalg.norm(B1.ravel()))
                    rho = float(np.linalg.norm((A1 + B1).ravel())) / (la + lb)
                    s20_prose_rows.append({
                        "check": f"C128_rho_{wname}_{n_steps}", "id": sid, "history": st["history"],
                        "provider": st["provider"], "arm": tag, "exact_value": rho, "rounded_3dp": f"{rho:.5f}", "b1_exact": np.nan,
                    })
    df_s20_prose = pd.DataFrame(s20_prose_rows)
    df_s20_prose.to_csv(DATA_DIR / "a3_s20_prose_n96_and_bounds.csv", index=False)

    # A3-2: j1_w- guard trigger times, failed steps, last common complete boundary, first >10% spread
    j1wm_rows: List[Dict[str, Any]] = []
    for team in ("Codex", "Neon"):
        for arm in ("r00", "r16", "r32"):
            y96, M96, D96, c96, meta96 = j1wm_cache[(team, arm, 96000)]
            y128, M128, D128, c128, meta128 = j1wm_cache[(team, arm, 128000)]
            lim = min(len(D96), len(D128))
            common_seg = 1720 + (lim - 1) // 256
            rel_series = np.linalg.norm(D96[:lim] - D128[:lim], axis=1) / np.maximum(np.linalg.norm(D128[:lim], axis=1), 1e-300)
            exceed = np.where(rel_series > 0.10)[0]
            first_gt10_t = float(1720.0 + exceed[0] / 256.0) if len(exceed) > 0 else float("nan")
            grid_rel_1740 = float(rel_series[-1]) if lim == 5121 else float("nan")
            grid_rel_common = float(rel_series[-1])
            for n_steps, comp, meta in ((96000, c96, meta96), (128000, c128, meta128)):
                if comp < 20:
                    # Neon counts the failed attempted step in total_steps; Codex audit[:,4] counts completed steps
                    if team == "Neon":
                        failed_step_in_seg = meta["steps"] - comp * n_steps
                        trigger_t_approx = 1720.0 + comp + (failed_step_in_seg - 0.5) / n_steps
                    else:
                        failed_step_in_seg = meta["steps"] - comp * n_steps + 1
                        trigger_t_approx = 1720.0 + comp + (meta["steps"] - comp * n_steps) / n_steps
                else:
                    failed_step_in_seg = 0
                    trigger_t_approx = float("nan")
                j1wm_rows.append({
                    "team": team, "id": "j1_w-", "arm": arm, "n": n_steps,
                    "completed_segs": comp, "last_complete_seg": 1720 + comp,
                    "common_complete_seg": common_seg, "rc_or_guard_reason": meta["rc"],
                    "recorded_steps": meta["steps"], "failed_step_in_seg": failed_step_in_seg,
                    "trigger_time_seg_approx": trigger_t_approx,
                    "first_grid_D_rel_gt_0p10_time": first_gt10_t,
                    "grid_D_rel_at_common_end": grid_rel_common,
                    "grid_D_rel_at_1740": grid_rel_1740,
                })
    df_j1wm = pd.DataFrame(j1wm_rows)
    df_j1wm.to_csv(DATA_DIR / "a3_j1wm_guard_and_spread.csv", index=False)

    # A3-3: Interim seal cache audit vs final seal & git tracking
    tracked = set(subprocess.check_output(["git", "ls-files"], cwd=REPO, text=True).splitlines())
    seal_rows: List[Dict[str, Any]] = []
    for sname in ("seal_A_prereg.txt", "seal_A_final.txt", "seal_B_prereg.txt", "seal_final.txt"):
        sp = S21_NEON / sname
        lines = [ln.strip() for ln in sp.read_text().splitlines() if ln.strip()]
        n_decl = len(lines)
        n_disk_ok = 0
        n_git_tracked = 0
        absent_git: List[str] = []
        for ln in lines:
            h_decl, relp = ln.split(None, 1)
            fp = REPO / relp
            if fp.exists() and sha256_file(fp) == h_decl:
                n_disk_ok += 1
            if relp in tracked:
                n_git_tracked += 1
            else:
                absent_git.append(relp)
        seal_rows.append({
            "seal_file": f"round-05/stage-21/neon/{sname}",
            "declared": n_decl,
            "verified_on_disk": n_disk_ok,
            "tracked_in_git": n_git_tracked,
            "missing_from_git_count": len(absent_git),
            "missing_from_git": ";".join(absent_git),
        })
    df_seals = pd.DataFrame(seal_rows)
    df_seals.to_csv(DATA_DIR / "a3_seal_cache_audit.csv", index=False)

    # A3-4: Cross-version last-bit differences (4 r16 + 8 first-10 prefixes) + 8 same-version rk8_s21.c 10-seg controls
    log_lines.append(f"[{perth_now()}] A3: running 8 same-version rk8_s21.c 10-seg prefix controls")
    ver_rows: List[Dict[str, Any]] = []
    # Cross-version 4 mandatory r16
    for sid in ("j1_ref", "j3_ref"):
        st = starts[sid]
        for n_steps in (96000, 128000):
            p21 = S21_NEON / "data" / "runs" / f"{sid}_{n_steps}_r16.npz"
            p20 = S20_NEON / "data" / "states" / f"L05_{st['history']}_{st['provider']}_{n_steps}.npz"
            with np.load(p21) as z21, np.load(p20) as z20:
                dy = float(np.max(np.abs(z21["y_dense"] - z20["y_dense"])))
                dM = float(np.max(np.abs(z21["M_dense"] - z20["M_dense"])))
                dD = float(np.max(np.abs(z21["xi_dense"] - z20["xi_dense"])))
                Drel = float(np.linalg.norm((z21["xi_dense"] - z20["xi_dense"]).ravel()) / np.linalg.norm(z20["xi_dense"].ravel()))
                bits = int(np.count_nonzero(z21["xi_dense"].view(np.uint64) != z20["xi_dense"].view(np.uint64)))
            ver_rows.append({
                "comparison_type": "cross_version_s21_vs_s20_r16", "id": sid, "n": n_steps,
                "arm": "r16", "ref_arm": "L05_s20", "n_segs": 20,
                "max_dy": dy, "max_dM": dM, "max_dD": dD, "D_rel": Drel, "xi_diff_bits": bits,
            })
        # Cross-version 8 first-10-seg prefixes (early vs L1_s20, late vs L0_s20)
        for arm, tag20 in (("early", "L1"), ("late", "L0")):
            for n_steps in (96000, 128000):
                p21 = S21_NEON / "data" / "runs" / f"{sid}_{n_steps}_{arm}.npz"
                p20 = S20_NEON / "data" / "states" / f"{tag20}_{st['history']}_{st['provider']}_{n_steps}.npz"
                with np.load(p21) as z21, np.load(p20) as z20:
                    y21, y20 = z21["y_dense"][:10], z20["y_dense"][:10]
                    M21, M20 = z21["M_dense"][:10], z20["M_dense"][:10]
                    D21, D20 = z21["xi_dense"][:10], z20["xi_dense"][:10]
                    dy = float(np.max(np.abs(y21 - y20)))
                    dM = float(np.max(np.abs(M21 - M20)))
                    dD = float(np.max(np.abs(D21 - D20)))
                    Drel = float(np.linalg.norm((D21 - D20).ravel()) / np.linalg.norm(D20.ravel()))
                    bits = int(np.count_nonzero(D21.view(np.uint64) != D20.view(np.uint64)))
                ver_rows.append({
                    "comparison_type": "cross_version_s21_vs_s20_prefix10", "id": sid, "n": n_steps,
                    "arm": arm, "ref_arm": f"{tag20}_s20", "n_segs": 10,
                    "max_dy": dy, "max_dM": dM, "max_dD": dD, "D_rel": Drel, "xi_diff_bits": bits,
                })

    # Same-version 8 first-10-seg controls using unmodified rk8_s21.c (r32 vs early, r00 vs late)
    sv_jobs = []
    sv_meta = []
    for sid in ("j1_ref", "j3_ref"):
        st = starts[sid]
        for arm, lam_ctrl, ref_arm in (("early", 1.0, "r32_s21"), ("late", 0.0, "r00_s21")):
            for n_steps in (96000, 128000):
                sv_jobs.append((str(so21), st["z"], st["v"], n_steps, 0, lam_ctrl, 10))
                sv_meta.append((sid, n_steps, arm, ref_arm))

    with cf.ProcessPoolExecutor(max_workers=4) as pool:
        sv_results = list(pool.map(native_replay_worker, sv_jobs))

    for (sid, n_steps, arm, ref_arm), res in zip(sv_meta, sv_results):
        p21 = S21_NEON / "data" / "runs" / f"{sid}_{n_steps}_{arm}.npz"
        with np.load(p21) as z21:
            y21, M21, D21 = z21["y_dense"][:10], z21["M_dense"][:10], z21["xi_dense"][:10]
            dy = float(np.max(np.abs(res["y_dense"] - y21)))
            dM = float(np.max(np.abs(res["M_dense"] - M21)))
            dD = float(np.max(np.abs(res["xi_dense"] - D21)))
            Drel = float(np.linalg.norm((res["xi_dense"] - D21).ravel()) / np.linalg.norm(D21.ravel()))
            bits = (
                int(np.count_nonzero(res["y_dense"].view(np.uint64) != y21.view(np.uint64)))
                + int(np.count_nonzero(res["M_dense"].view(np.uint64) != M21.view(np.uint64)))
                + int(np.count_nonzero(res["xi_dense"].view(np.uint64) != D21.view(np.uint64)))
            )
        assert res["rc"] == 0 and res["completed_segs"] == 10 and bits == 0, f"Same-version prefix mismatch {sid} {arm} {n_steps}: {bits}"
        ver_rows.append({
            "comparison_type": "same_version_s21_vs_s21_prefix10", "id": sid, "n": n_steps,
            "arm": arm, "ref_arm": ref_arm, "n_segs": 10,
            "max_dy": dy, "max_dM": dM, "max_dD": dD, "D_rel": Drel, "xi_diff_bits": bits,
        })
    df_ver = pd.DataFrame(ver_rows)
    df_ver.to_csv(DATA_DIR / "a3_cross_and_same_version_audit.csv", index=False)

    # A3-5: Endpoint high-word audit (ep_double(256/256) vs anchors.bin high words)
    ep_rows: List[Dict[str, Any]] = []
    for s in range(20):
        idx = (s + 1) * 256
        diff12 = np.abs(bg_ep[idx] - bg_anc[idx])
        cm_diff4 = np.abs(cm_ep[idx] - cm_anc[idx])
        ep_rows.append({
            "boundary_seg": 1721 + s,
            "max_body_pos_diff": float(max(diff12[0], diff12[1], diff12[4], diff12[5], diff12[8], diff12[9])),
            "max_body_vel_diff": float(max(diff12[2], diff12[3], diff12[6], diff12[7], diff12[10], diff12[11])),
            "max_bary_pos_diff": float(max(cm_diff4[0], cm_diff4[1])),
            "max_bary_vel_diff": float(max(cm_diff4[2], cm_diff4[3])),
        })
    df_ep = pd.DataFrame(ep_rows)
    df_ep.to_csv(DATA_DIR / "a3_endpoint_highword_audit.csv", index=False)
    df_proj_ep = pd.DataFrame(proj_ep_diffs)
    df_proj_ep.to_csv(DATA_DIR / "a3_endpoint_projection_diff.csv", index=False)

    # A3-6: Stage 21 preflight 18 probes — original absolute gates vs amended relative gates
    lib20 = ctypes.CDLL(str(so20))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    lib20.probe_rhs_jac_s20.argtypes = [p_dbl, p_dbl, ctypes.c_double, ctypes.c_double, p_dbl, p_dbl, p_dbl, p_dbl]
    lib20.probe_rhs_jac_s20.restype = None

    anchors = load_anchors_high_1720_1740()
    bg0 = np.ascontiguousarray(anchors[0], dtype=np.float64)
    sc = np.ascontiguousarray(UNITS, dtype=np.float64)
    probe_rows: List[Dict[str, Any]] = []
    for sid in ("j0_ref", "j1_ref", "j2_ref", "j3_ref", "j3_mL+", "j3_w-"):
        y0 = np.ascontiguousarray(starts[sid]["z"], dtype=np.float64)
        for lam, dw10 in ((0.0, 0.0), (0.5, -0.5), (1.0, -1.0)):
            f21 = np.zeros(4, dtype=np.float64)
            J21 = np.zeros(16, dtype=np.float64)
            lib21.probe_rhs_jac_s21(bg0.ctypes.data_as(p_dbl), y0.ctypes.data_as(p_dbl), ctypes.c_double(dw10), ctypes.c_double(-1.0), sc.ctypes.data_as(p_dbl), f21.ctypes.data_as(p_dbl), J21.ctypes.data_as(p_dbl))
            J21 = J21.reshape(4, 4)

            f20 = np.zeros(4, dtype=np.float64)
            J20 = np.zeros(16, dtype=np.float64)
            J10_20 = np.zeros(16, dtype=np.float64)
            lib20.probe_rhs_jac_s20(bg0.ctypes.data_as(p_dbl), y0.ctypes.data_as(p_dbl), ctypes.c_double(dw10), ctypes.c_double(-1.0), sc.ctypes.data_as(p_dbl), f20.ctypes.data_as(p_dbl), J20.ctypes.data_as(p_dbl), J10_20.ctypes.data_as(p_dbl))
            J20 = J20.reshape(4, 4)

            rhs_abs = float(np.max(np.abs(f21 - f20)))
            jac_abs = float(np.max(np.abs(J21 - J20)))
            rhs_rel = float(np.linalg.norm(f21 - f20) / np.linalg.norm(f20))
            jac_rel = float(np.linalg.norm(J21 - J20) / np.linalg.norm(J20))
            Jp = J21 * (UNITS[:, None] / UNITS[None, :])
            sym_abs = float(np.linalg.norm(OMEGA_SYMP @ Jp + Jp.T @ OMEGA_SYMP))
            sym_rel = sym_abs / float(np.linalg.norm(Jp))
            probe_rows.append({
                "id": sid, "lam": lam,
                "rhs_abs": rhs_abs, "jac_abs": jac_abs, "sym_abs": sym_abs,
                "orig_rhs_pass_1e14": int(rhs_abs < 1e-14),
                "orig_jac_pass_1e14": int(jac_abs < 1e-14),
                "orig_sym_pass_1e13": int(sym_abs < 1e-13),
                "rhs_rel": rhs_rel, "jac_rel": jac_rel, "sym_rel": sym_rel,
                "amend_rhs_pass_1e14": int(rhs_rel < 1e-14),
                "amend_jac_pass_1e14": int(jac_rel < 1e-14),
                "amend_sym_pass_1e13": int(sym_rel < 1e-13),
            })
    df_pr = pd.DataFrame(probe_rows)
    df_pr.to_csv(DATA_DIR / "a3_preflight_original_vs_amended.csv", index=False)

    # Summary JSON
    c_summary = {}
    for team in ("Codex", "Neon"):
        for wname in PRIMARY_WINDOWS:
            sub = df_cross[(df_cross["team"] == team) & (df_cross["window"] == wname)]
            c_summary[f"{team}_{wname}"] = {
                "total_nonzero_combos": int(len(sub)),
                "eligible": int(sub["eligible"].sum()),
                "crossed_2pct": int(sub["crossed_2pct"].sum()),
                "crossed_list": [f"{r['id']}_{r['arm']}({r['transition']})" for _, r in sub[sub["crossed_2pct"] == 1].iterrows()],
            }

    summary = {
        "timestamp_perth": perth_now(),
        "wall_sec": round(time.monotonic() - t_start, 3),
        "A1_2pct_crossings": c_summary,
        "A2_j3ms_minus": {
            "alpha": alpha_j3,
            "alpha_hex": alpha_j3.hex(),
            "beta": beta_j3m,
            "beta_hex": beta_j3m.hex(),
            "weight_rel_increase_pct": 100.0 * weight_rel_inc,
            "q_shift_analytic": q_shift_analytic,
            "max_q_shift_identity_err": max_q_shift_err,
            "native_replay_count": len(native_rows),
            "native_replay_total_diff_bits": int(df_nat["total_diff_bits"].sum()),
            "late_Neon_128k": {
                d: {
                    "rho_r00_pct": float(df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == d)]["rho_r00_pct"].iloc[0]),
                    "rho_r16_pct": float(df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == d)]["rho_r16_pct"].iloc[0]),
                    "rho_r32_pct": float(df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == d)]["rho_r32_pct"].iloc[0]),
                    "dq": float(df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == d)]["dq_128"].iloc[0]),
                    "drho": float(df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == d)]["drho_128"].iloc[0]),
                    "dG": float(df_a2_con[(df_a2_con["team"] == "Neon") & (df_a2_con["window"] == "late") & (df_a2_con["direction"] == d)]["dG_128"].iloc[0]),
                }
                for d in ("T", "W", "J", "F")
            },
        },
        "A3_audits": {
            "endpoint_max_body_pos_diff": float(df_ep["max_body_pos_diff"].max()),
            "endpoint_max_body_vel_diff": float(df_ep["max_body_vel_diff"].max()),
            "endpoint_max_bary_pos_diff": float(df_ep["max_bary_pos_diff"].max()),
            "endpoint_max_bary_vel_diff": float(df_ep["max_bary_vel_diff"].max()),
            "endpoint_max_proj_diff": float(max(df_proj_ep["d_phaseA"].max(), df_proj_ep["d_phaseB"].max())),
            "endpoint_proj_class_changes": int(df_proj_ep["class_changed"].sum()),
            "preflight_orig_fail_counts": {
                "rhs_gt_1e14": int((df_pr["orig_rhs_pass_1e14"] == 0).sum()),
                "jac_gt_1e14": int((df_pr["orig_jac_pass_1e14"] == 0).sum()),
                "sym_gt_1e13": int((df_pr["orig_sym_pass_1e13"] == 0).sum()),
            },
            "preflight_max_abs": {
                "rhs": float(df_pr["rhs_abs"].max()),
                "jac": float(df_pr["jac_abs"].max()),
                "sym": float(df_pr["sym_abs"].max()),
            },
            "preflight_max_rel": {
                "rhs": float(df_pr["rhs_rel"].max()),
                "jac": float(df_pr["jac_rel"].max()),
                "sym": float(df_pr["sym_rel"].max()),
            },
            "same_version_prefix10_total_diff_bits": int(df_ver[df_ver["comparison_type"] == "same_version_s21_vs_s21_prefix10"]["xi_diff_bits"].sum()),
        },
    }
    (DATA_DIR / "a_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log_lines.append(f"[{perth_now()}] Stage 22 Part A completed cleanly in {summary['wall_sec']} s")
    (LOG_DIR / "part_A.log").write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
