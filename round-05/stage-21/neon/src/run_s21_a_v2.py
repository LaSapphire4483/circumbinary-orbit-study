#!/usr/bin/env python3
"""
Round 05 Stage 21 Part A (Neon Independent):
  A1 (archived_rescore): Independent raw-array reconstruction of E/P signed projections,
      sign reversals (4 categories), projected vs vector cancellation vs rho, and 2x dominance
      across both Codex and Neon Stage 20 archives (4 centers x 2 grids x 2 impls x 2 paths,
      4 windows + all 21 segment boundaries).
  A2 (native_replay): Bitwise native replay of C128·C (center 0) and N96·N (center 3)
      at 96k and 128k using unmodified stage-20/neon/src/rk8_s20.c (4 coupled 80-ODE runs).
  A3: Independent verification of Stage 20 numerical errata (3 G_min, 2 rho, N96 1740 a1 trend),
      orbital-phase distance-to-barycentre extrema offsets & 246-pair extrema statistics,
      Stage 19 7-version dual SHA-256 table, Stage 20 preflight JSON flags, and alpha parsing bits.

All writes are strictly under round-05/stage-21/neon/.
All prior stages and shared/ are strictly read-only.
"""

from __future__ import annotations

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
S15_SH = REPO / "round-05" / "stage-15" / "shared"
S18_SH = REPO / "round-05" / "stage-18" / "shared"
S19_CODEX = REPO / "round-05" / "stage-19" / "codex"
S20_CODEX = REPO / "round-05" / "stage-20" / "codex"
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
S20_XREV = REPO / "round-05" / "stage-20" / "cross-review"
S21_SH = REPO / "round-05" / "stage-21" / "shared"
S21_NEON = REPO / "round-05" / "stage-21" / "neon"

DATA_DIR = S21_NEON / "data"
CORR_DIR = S21_NEON / "corrections"
LOG_DIR = S21_NEON / "logs"

CACHE_15 = Path("/tmp/s15_ephem_cache")
BUILD_DIR = Path("/tmp/s21_neon_a_build")

H_SEG = 15.496846586151104
DAYS_PER_YR = 365.25
DAYS_PER_SEG = H_SEG * DAYS_PER_YR
UNITS = np.array([0.3, 0.3, 2.0 * np.pi / np.sqrt(0.3), 2.0 * np.pi / np.sqrt(0.3)], dtype=np.float64)

CENTER_META = {
    0: ("C128", "C", 0),
    1: ("C128", "N", 33),
    2: ("N96", "C", 66),
    3: ("N96", "N", 99),
}
CODEX_NATIVE_WINDOWS = [(230, 290), (950, 1010)]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_hex_vec(row: Dict[str, str], prefix: str) -> np.ndarray:
    return np.array(
        [float.fromhex(str(row[f"{prefix}_{a}"])) for a in ("x", "y", "px", "py")],
        dtype=np.float64,
    )


def load_shared_geometry_exact() -> Dict[int, Dict[str, Any]]:
    """Load Stage 18 shared geometry with exact Python decimal round-trip alpha."""
    states_bin = np.fromfile(S18_SH / "states.bin", dtype="<f8").reshape(132, 4)
    with open(S18_SH / "centers.csv", newline="") as f:
        centers = {int(r["center"]): r for r in csv.DictReader(f)}
    with open(S18_SH / "pairs.csv", newline="") as f:
        pairs = list(csv.DictReader(f))
    df_pd_default = pd.read_csv(S18_SH / "centers.csv")
    df_pd_rt = pd.read_csv(S18_SH / "centers.csv", float_precision="round_trip")

    geom: Dict[int, Dict[str, Any]] = {}
    for c in range(4):
        cr = centers[c]
        t_vec = parse_hex_vec(cr, "t")
        n_vec = parse_hex_vec(cr, "n")
        alpha_rt = float(cr["alpha"])
        alpha_pd_def = float(df_pd_default[df_pd_default["center"] == c].iloc[0]["alpha"])
        alpha_pd_rt = float(df_pd_rt[df_pd_rt["center"] == c].iloc[0]["alpha"])
        assert alpha_rt == alpha_pd_rt, f"round_trip mismatch on center {c}"
        p_row = next(r for r in pairs if int(r["center"]) == c and r["direction"] == "direct" and int(r["power"]) == 8)
        v_vec = parse_hex_vec(p_row, "v")
        seed, source, row_idx = CENTER_META[c]
        geom[c] = {
            "center": c,
            "seed": seed,
            "source": source,
            "state_row": row_idx,
            "y0": states_bin[row_idx].copy(),
            "t": t_vec,
            "n": n_vec,
            "alpha_rt": alpha_rt,
            "alpha_pd_def": alpha_pd_def,
            "sqrt1ma2_rt": math.sqrt(1.0 - alpha_rt * alpha_rt),
            "sqrt1ma2_pd_def": math.sqrt(1.0 - alpha_pd_def * alpha_pd_def),
            "v": v_vec,
        }
    return geom


def compile_unmodified_s20_kernel() -> Path:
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


def load_s20_lib(so_path: Path) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(so_path))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)
    c_vp = ctypes.c_void_p

    lib.probe_ep_double_s20.argtypes = [c_vp, ctypes.c_int, ctypes.c_double, ctypes.c_int, p_dbl]
    lib.probe_ep_double_s20.restype = None

    lib.get_cells_nbytes_s20.argtypes = []
    lib.get_cells_nbytes_s20.restype = ctypes.c_size_t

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


def scalar_proj_log_ratio(U0: np.ndarray, U1: np.ndarray, W: np.ndarray) -> float:
    u0 = float(np.linalg.norm(U0))
    u1 = float(np.linalg.norm(U1))
    assert u0 > 1e-12 and u1 > 1e-12
    proj_len = float(np.dot(U1 + U0, W)) / (u1 + u0)
    if abs(u1 - u0) <= 1e-12 * max(u0, u1):
        fac = 2.0 / (u0 + u1)
    else:
        fac = math.log(u1 / u0) / (u1 - u0)
    return proj_len * fac


def eval_twopath_metrics(
    A0: np.ndarray, B0: np.ndarray, A1: np.ndarray, B1: np.ndarray,
    EA: np.ndarray, PA: np.ndarray, EB: np.ndarray, PB: np.ndarray,
) -> Dict[str, Any]:
    """Compute exact projected E/P contributions, vector cancellation, and response residual rho."""
    a0 = float(np.linalg.norm(A0))
    a1 = float(np.linalg.norm(A1))
    b0 = float(np.linalg.norm(B0))
    b1 = float(np.linalg.norm(B1))
    q0 = math.log(a0 / b0)
    q1 = math.log(a1 / b1)
    dq_net = q1 - q0

    rho0 = float(np.linalg.norm(A0 + B0)) / (a0 + b0)
    rho1 = float(np.linalg.norm(A1 + B1)) / (a1 + b1)

    dA = A1 - A0
    dB = B1 - B0
    nEA, nPA = float(np.linalg.norm(EA)), float(np.linalg.norm(PA))
    nEB, nPB = float(np.linalg.norm(EB)), float(np.linalg.norm(PB))
    ndA, ndB = float(np.linalg.norm(dA)), float(np.linalg.norm(dB))

    vclos_A = float(np.linalg.norm(EA + PA - dA)) / max(a0, a1)
    vclos_B = float(np.linalg.norm(EB + PB - dB)) / max(b0, b1)
    vclos_max = max(vclos_A, vclos_B)

    vec_cancel_A = (1.0 - ndA / (nEA + nPA)) if (nEA + nPA) > 0.0 else float("nan")
    vec_cancel_B = (1.0 - ndB / (nEB + nPB)) if (nEB + nPB) > 0.0 else float("nan")

    dlnA_E = scalar_proj_log_ratio(A0, A1, EA)
    dlnA_P = scalar_proj_log_ratio(A0, A1, PA)
    dlnB_E = scalar_proj_log_ratio(B0, B1, EB)
    dlnB_P = scalar_proj_log_ratio(B0, B1, PB)

    dq_E = dlnA_E - dlnB_E
    dq_P = dlnA_P - dlnB_P
    scal_clos = abs((dq_E + dq_P) - dq_net)

    denom_ep = abs(dq_E) + abs(dq_P)
    if denom_ep > 0.0:
        proj_remaining = abs(dq_E + dq_P) / denom_ep
        proj_cancel = 1.0 - proj_remaining
    else:
        proj_remaining = float("nan")
        proj_cancel = float("nan")

    if abs(dq_net) < 0.001:
        dom = "small"
    elif abs(dq_E) >= 2.0 * abs(dq_P) and dq_E * dq_net > 0.0:
        dom = "E"
    elif abs(dq_P) >= 2.0 * abs(dq_E) and dq_P * dq_net > 0.0:
        dom = "P"
    else:
        dom = "mixed"

    return {
        "q0": q0,
        "q1": q1,
        "dq_net": dq_net,
        "rho0": rho0,
        "rho1": rho1,
        "dq_E": dq_E,
        "dq_P": dq_P,
        "dlnA_E": dlnA_E,
        "dlnA_P": dlnA_P,
        "dlnB_E": dlnB_E,
        "dlnB_P": dlnB_P,
        "vec_closure_max": vclos_max,
        "scal_closure_abs": scal_clos,
        "proj_remaining": proj_remaining,
        "proj_cancel_pct": 100.0 * proj_cancel if math.isfinite(proj_cancel) else float("nan"),
        "vec_cancel_A_pct": 100.0 * vec_cancel_A if math.isfinite(vec_cancel_A) else float("nan"),
        "vec_cancel_B_pct": 100.0 * vec_cancel_B if math.isfinite(vec_cancel_B) else float("nan"),
        "within_path_opposite": bool(dq_E * dq_P < 0.0),
        "dom_2x": dom,
    }


def load_codex_twopath_series(c: int, n_steps: int, g: Dict[str, Any]) -> Tuple[np.ndarray, np.ndarray]:
    """Return (AB_5121, S_5121) directly from Codex Stage 19/20 raw .npz using exact round-trip alpha."""
    p20 = S20_CODEX / "raw" / f"pair_{c}_{n_steps}.npz"
    p19_0 = S19_CODEX / "raw" / f"Y_{c}_{n_steps}.npz"
    p19_1 = S19_CODEX / "raw" / f"Yminus10_{c}_{n_steps}.npz"
    with np.load(p20) as z20:
        assert int(z20["rc"]) == 0 and int(z20["complete"]) == 1740 and bool(z20["exact"].all())
        split_5120 = z20["split"].reshape(5120, 2, 2, 2, 4) / UNITS[None, None, None, None, :]
        S = np.concatenate([np.zeros((1, 2, 2, 2, 4), dtype=np.float64), split_5120], axis=0)

    init_blk = np.zeros((1, 6, 4), dtype=np.float64)
    init_blk[0, 0] = g["y0"]
    init_blk[0, 1:5] = np.diag(UNITS)
    init_blk[0, 5] = g["v"] * UNITS

    AB = np.zeros((5121, 2, 2, 4), dtype=np.float64)  # (idx, mode(0/1), ch(A=0/B=1), dim4)
    alpha = g["alpha_rt"]
    s1ma2 = g["sqrt1ma2_rt"]
    for k, p19 in ((0, p19_0), (1, p19_1)):
        with np.load(p19) as z19:
            arr = np.vstack([init_blk, z19["samples"].reshape(5120, 6, 4)])
        M = (arr[:, 1:5, :] / UNITS[None, None, :]).transpose(0, 2, 1)
        AB[:, k, 0, :] = s1ma2 * (M @ g["t"])
        AB[:, k, 1, :] = alpha * (M @ g["n"])
    return AB, S


def load_neon_twopath_series(c: int, n_steps: int, g: Dict[str, Any]) -> Tuple[np.ndarray, np.ndarray]:
    """Return (AB_5121, S_5121) directly from Neon Stage 20 raw twopath .npz."""
    seed, source, _ = CENTER_META[c]
    p20 = S20_NEON / "data" / "twopath" / f"twopath_{seed}_{source}_{n_steps}.npz"
    with np.load(p20) as z:
        assert int(z["completed_segs"]) == 20 and int(z["total_guards"]) == 0
        e80 = z["edges_80"]  # (21, 80)
        d48 = z["dense_48"].reshape(5120, 12, 4)

    # Index 0 from e80[0]
    init48 = np.zeros((1, 12, 4), dtype=np.float64)
    M0 = e80[0, 4:20].reshape(4, 4)
    M1 = e80[0, 28:44].reshape(4, 4)
    # Note: Neon's rk8_s20.c used alpha_pd_def internally in Stage 20; verify M0=I so AB at 0 matches!
    alpha_n = g["alpha_pd_def"]
    s1ma2_n = g["sqrt1ma2_pd_def"]
    init48[0, 0] = s1ma2_n * (M0 @ g["t"])
    init48[0, 1] = alpha_n * (M0 @ g["n"])
    init48[0, 2] = s1ma2_n * (M1 @ g["t"])
    init48[0, 3] = alpha_n * (M1 @ g["n"])
    init48[0, 4:12] = e80[0, 48:80].reshape(8, 4)

    all12 = np.concatenate([init48, d48], axis=0)  # (5121, 12, 4)
    AB = np.zeros((5121, 2, 2, 4), dtype=np.float64)
    AB[:, 0, 0, :] = all12[:, 0, :]
    AB[:, 0, 1, :] = all12[:, 1, :]
    AB[:, 1, 0, :] = all12[:, 2, :]
    AB[:, 1, 1, :] = all12[:, 3, :]

    S = np.zeros((5121, 2, 2, 2, 4), dtype=np.float64)
    # r=0: E0_A=4, P0_A=5, E0_B=6, P0_B=7; r=1: E1_A=8, P1_A=9, E1_B=10, P1_B=11
    S[:, 0, 0, 0, :] = all12[:, 4, :]
    S[:, 0, 0, 1, :] = all12[:, 5, :]
    S[:, 0, 1, 0, :] = all12[:, 6, :]
    S[:, 0, 1, 1, :] = all12[:, 7, :]
    S[:, 1, 0, 0, :] = all12[:, 8, :]
    S[:, 1, 0, 1, :] = all12[:, 9, :]
    S[:, 1, 1, 0, :] = all12[:, 10, :]
    S[:, 1, 1, 1, :] = all12[:, 11, :]
    return AB, S


def run_a1_twopath_rescore(geom: Dict[int, Dict[str, Any]]) -> Dict[str, Any]:
    """A1: Full raw-array rescore across Codex & Neon Stage 20 archives."""
    win_slices = {
        "1730": slice(10 * 256, 10 * 256 + 1),
        "1740": slice(20 * 256, 20 * 256 + 1),
        "late": slice(15 * 256 + 1, 20 * 256 + 1),
        "full": slice(1, 20 * 256 + 1),
    }
    edge_slices = {f"edge_{1720 + k}": slice(k * 256, k * 256 + 1) for k in range(21)}
    all_slices = {**win_slices, **edge_slices}

    rows: List[Dict[str, Any]] = []
    for impl in ("Codex", "Neon"):
        for c in range(4):
            g = geom[c]
            seed, source, _ = CENTER_META[c]
            for n_steps in (96000, 128000):
                AB, S = (
                    load_codex_twopath_series(c, n_steps, g)
                    if impl == "Codex"
                    else load_neon_twopath_series(c, n_steps, g)
                )
                for wname, sl in all_slices.items():
                    A0 = AB[sl, 0, 0, :].reshape(-1)
                    B0 = AB[sl, 0, 1, :].reshape(-1)
                    A1 = AB[sl, 1, 0, :].reshape(-1)
                    B1 = AB[sl, 1, 1, :].reshape(-1)
                    for r in (0, 1):
                        EA = S[sl, r, 0, 0, :].reshape(-1)
                        PA = S[sl, r, 0, 1, :].reshape(-1)
                        EB = S[sl, r, 1, 0, :].reshape(-1)
                        PB = S[sl, r, 1, 1, :].reshape(-1)
                        m = eval_twopath_metrics(A0, B0, A1, B1, EA, PA, EB, PB)
                        rows.append({
                            "evidence_layer": "archived_rescore",
                            "impl": impl,
                            "center": c,
                            "seed": seed,
                            "source": source,
                            "n": n_steps,
                            "window_group": "primary4" if wname in win_slices else "boundary21",
                            "window": wname,
                            "r": r,
                            **m,
                        })

    df = pd.DataFrame(rows)
    df.to_csv(DATA_DIR / "a1_twopath_rescore_all.csv", index=False)

    # Pair r=0 and r=1 + attach 96k/128k grid differences & resolved sign flags
    pair_rows: List[Dict[str, Any]] = []
    for (impl, c, wgroup, wname), grp in df.groupby(["impl", "center", "window_group", "window"], sort=False):
        seed, source, _ = CENTER_META[int(c)]
        g96_0 = grp[(grp["n"] == 96000) & (grp["r"] == 0)].iloc[0]
        g96_1 = grp[(grp["n"] == 96000) & (grp["r"] == 1)].iloc[0]
        g128_0 = grp[(grp["n"] == 128000) & (grp["r"] == 0)].iloc[0]
        g128_1 = grp[(grp["n"] == 128000) & (grp["r"] == 1)].iloc[0]

        def sign_status(v96: float, v128: float, clos128: float) -> Tuple[str, bool]:
            if v96 == 0.0 and v128 == 0.0:
                return "zero", True
            dgrid = abs(v128 - v96)
            thr = max(1e-12, 5.0 * dgrid, 5.0 * clos128)
            resolved = bool(v96 * v128 > 0.0 and abs(v128) > thr)
            if not resolved:
                return "uncertain", False
            return ("+" if v128 > 0.0 else "-"), True

        sE0, okE0 = sign_status(float(g96_0["dq_E"]), float(g128_0["dq_E"]), float(g128_0["scal_closure_abs"]))
        sP0, okP0 = sign_status(float(g96_0["dq_P"]), float(g128_0["dq_P"]), float(g128_0["scal_closure_abs"]))
        sE1, okE1 = sign_status(float(g96_1["dq_E"]), float(g128_1["dq_E"]), float(g128_1["scal_closure_abs"]))
        sP1, okP1 = sign_status(float(g96_1["dq_P"]), float(g128_1["dq_P"]), float(g128_1["scal_closure_abs"]))

        all_signs_resolved = okE0 and okP0 and okE1 and okP1
        is_exact_zero = (sE0 == "zero" and sP0 == "zero" and sE1 == "zero" and sP1 == "zero")

        e_flip = (not is_exact_zero) and all_signs_resolved and (sE0 != sE1)
        p_flip = (not is_exact_zero) and all_signs_resolved and (sP0 != sP1)
        both_flip = e_flip and p_flip
        opp_r0 = bool(g128_0["within_path_opposite"])
        opp_r1 = bool(g128_1["within_path_opposite"])

        pair_rows.append({
            "evidence_layer": "archived_rescore",
            "impl": impl,
            "center": int(c),
            "seed": seed,
            "source": source,
            "window_group": wgroup,
            "window": wname,
            "dq_net_128k": float(g128_0["dq_net"]),
            "E_r0_128k": float(g128_0["dq_E"]),
            "P_r0_128k": float(g128_0["dq_P"]),
            "E_r1_128k": float(g128_1["dq_E"]),
            "P_r1_128k": float(g128_1["dq_P"]),
            "dgrid_E_r0": abs(float(g128_0["dq_E"]) - float(g96_0["dq_E"])),
            "dgrid_P_r0": abs(float(g128_0["dq_P"]) - float(g96_0["dq_P"])),
            "dgrid_E_r1": abs(float(g128_1["dq_E"]) - float(g96_1["dq_E"])),
            "dgrid_P_r1": abs(float(g128_1["dq_P"]) - float(g96_1["dq_P"])),
            "sign_E_r0": sE0,
            "sign_P_r0": sP0,
            "sign_E_r1": sE1,
            "sign_P_r1": sP1,
            "all_signs_resolved": all_signs_resolved,
            "within_opp_r0": opp_r0,
            "within_opp_r1": opp_r1,
            "E_flips_across_paths": e_flip,
            "P_flips_across_paths": p_flip,
            "both_flip_across_paths": both_flip,
            "proj_cancel_r0_pct": float(g128_0["proj_cancel_pct"]),
            "proj_cancel_r1_pct": float(g128_1["proj_cancel_pct"]),
            "vec_cancel_A_r0_pct": float(g128_0["vec_cancel_A_pct"]),
            "vec_cancel_B_r0_pct": float(g128_0["vec_cancel_B_pct"]),
            "vec_cancel_A_r1_pct": float(g128_1["vec_cancel_A_pct"]),
            "vec_cancel_B_r1_pct": float(g128_1["vec_cancel_B_pct"]),
            "rho0_128k": float(g128_0["rho0"]),
            "rho1_128k": float(g128_0["rho1"]),
            "dom_r0": str(g128_0["dom_2x"]),
            "dom_r1": str(g128_1["dom_2x"]),
            "max_vec_clos_128k": max(float(g128_0["vec_closure_max"]), float(g128_1["vec_closure_max"])),
            "max_scal_clos_128k": max(float(g128_0["scal_closure_abs"]), float(g128_1["scal_closure_abs"])),
        })

    pdf = pd.DataFrame(pair_rows)
    pdf.to_csv(DATA_DIR / "a1_twopath_sign_reversal_summary.csv", index=False)

    # Cross-check against archived Codex paths.csv and Neon b2_twopath_decomp.csv
    codex_paths = pd.read_csv(S20_CODEX / "paths.csv")
    neon_tp = pd.read_csv(S20_NEON / "data" / "b2_twopath_decomp.csv")
    wmap_c = {"1730": "1730", "1740": "1740", "late": "late", "full": "all"}
    wmap_n = {"1730": "1730", "1740": "1740", "late": "late_1735_1740", "full": "full_5120"}
    max_diff_codex_E, max_diff_codex_P = 0.0, 0.0
    max_diff_neon_E, max_diff_neon_P = 0.0, 0.0
    for _, r in df[df["window_group"] == "primary4"].iterrows():
        if r["impl"] == "Codex":
            sub = codex_paths[
                (codex_paths["center"] == r["center"])
                & (codex_paths["n"] == r["n"])
                & (codex_paths["window"] == wmap_c[r["window"]])
                & (codex_paths["r"] == r["r"])
            ].iloc[0]
            max_diff_codex_E = max(max_diff_codex_E, abs(float(r["dq_E"]) - float(sub["E"])))
            max_diff_codex_P = max(max_diff_codex_P, abs(float(r["dq_P"]) - float(sub["P"])))
        else:
            sub = neon_tp[
                (neon_tp["center"] == r["center"])
                & (neon_tp["n"] == r["n"])
                & (neon_tp["window"] == wmap_n[r["window"]])
                & (neon_tp["path_r"] == r["r"])
            ].iloc[0]
            max_diff_neon_E = max(max_diff_neon_E, abs(float(r["dq_E"]) - float(sub["dq_E"])))
            max_diff_neon_P = max(max_diff_neon_P, abs(float(r["dq_P"]) - float(sub["dq_P"])))

    # Counterexamples lists
    p4_codex = pdf[(pdf["impl"] == "Codex") & (pdf["window_group"] == "primary4")]
    p4_neon = pdf[(pdf["impl"] == "Neon") & (pdf["window_group"] == "primary4")]
    b21_codex = pdf[(pdf["impl"] == "Codex") & (pdf["window_group"] == "boundary21")]
    b21_neon = pdf[(pdf["impl"] == "Neon") & (pdf["window_group"] == "boundary21")]

    # All cells with projected cancellation < 99.9% on 128k
    low_cancel = df[(df["n"] == 128000) & (df["proj_cancel_pct"] < 99.9)].sort_values("proj_cancel_pct")
    low_cancel.to_csv(DATA_DIR / "a1_cancellation_counterexamples_lt99p9.csv", index=False)

    # Specifically check C128·C 1740 r=1
    c0_1740_r1_c = df[(df["impl"] == "Codex") & (df["center"] == 0) & (df["n"] == 128000) & (df["window"] == "1740") & (df["r"] == 1)].iloc[0]
    c0_1740_r1_n = df[(df["impl"] == "Neon") & (df["center"] == 0) & (df["n"] == 128000) & (df["window"] == "1740") & (df["r"] == 1)].iloc[0]

    return {
        "primary4_both_flip_codex": int(p4_codex["both_flip_across_paths"].sum()),
        "primary4_both_flip_neon": int(p4_neon["both_flip_across_paths"].sum()),
        "primary4_total": int(len(p4_codex)),
        "primary4_nonflip_codex": p4_codex[~p4_codex["both_flip_across_paths"]][["center", "seed", "source", "window", "sign_E_r0", "sign_E_r1"]].to_dict("records"),
        "primary4_nonflip_neon": p4_neon[~p4_neon["both_flip_across_paths"]][["center", "seed", "source", "window", "sign_E_r0", "sign_E_r1"]].to_dict("records"),
        "boundary21_nonzero_both_flip_codex": int(b21_codex["both_flip_across_paths"].sum()),
        "boundary21_nonzero_both_flip_neon": int(b21_neon["both_flip_across_paths"].sum()),
        "boundary21_nonzero_total": int(len(b21_codex[b21_codex["window"] != "edge_1720"])),
        "c128_c_1740_r1_proj_cancel_pct_codex": float(c0_1740_r1_c["proj_cancel_pct"]),
        "c128_c_1740_r1_proj_cancel_pct_neon": float(c0_1740_r1_n["proj_cancel_pct"]),
        "c128_c_1740_r1_vec_cancel_A_pct_neon": float(c0_1740_r1_n["vec_cancel_A_pct"]),
        "c128_c_1740_r1_vec_cancel_B_pct_neon": float(c0_1740_r1_n["vec_cancel_B_pct"]),
        "c128_c_1740_r1_rho1_neon": float(c0_1740_r1_n["rho1"]),
        "primary4_lt99p9_count_codex": int(len(low_cancel[(low_cancel["impl"] == "Codex") & (low_cancel["window_group"] == "primary4")])),
        "primary4_lt99p9_count_neon": int(len(low_cancel[(low_cancel["impl"] == "Neon") & (low_cancel["window_group"] == "primary4")])),
        "boundary21_lt99p9_count_codex": int(len(low_cancel[(low_cancel["impl"] == "Codex") & (low_cancel["window_group"] == "boundary21")])),
        "boundary21_lt99p9_count_neon": int(len(low_cancel[(low_cancel["impl"] == "Neon") & (low_cancel["window_group"] == "boundary21")])),
        "max_diff_vs_codex_paths_E": max_diff_codex_E,
        "max_diff_vs_codex_paths_P": max_diff_codex_P,
        "max_diff_vs_neon_decomp_E": max_diff_neon_E,
        "max_diff_vs_neon_decomp_P": max_diff_neon_P,
    }


def _replay_one_twopath(args: Tuple[int, int, str, Dict[str, Any]]) -> Dict[str, Any]:
    c, n_steps, so_str, g = args
    seed, source, _ = CENTER_META[c]
    lib = load_s20_lib(Path(so_str))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)

    y0 = np.ascontiguousarray(g["y0"], dtype=np.float64)
    xi0 = np.ascontiguousarray(g["v"], dtype=np.float64)
    t_vec = np.ascontiguousarray(g["t"], dtype=np.float64)
    n_vec = np.ascontiguousarray(g["n"], dtype=np.float64)
    # Stage 20 Neon driver used default pandas alpha; pass exact Stage 20 parameter for bitwise replay!
    alpha = float(g["alpha_pd_def"])
    s1ma2 = float(g["sqrt1ma2_pd_def"])
    sc = np.ascontiguousarray(UNITS, dtype=np.float64)

    out_edges_80 = np.zeros((21, 80), dtype=np.float64)
    out_dense_48 = np.zeros((20, 256, 48), dtype=np.float64)
    comp = ctypes.c_int32(0)
    guards = ctypes.c_int64(0)
    reason = ctypes.c_int32(0)
    nsteps_done = ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_twopath_rk8_s20(
        str(CACHE_15).encode("utf-8"),
        y0.ctypes.data_as(p_dbl),
        xi0.ctypes.data_as(p_dbl),
        t_vec.ctypes.data_as(p_dbl),
        n_vec.ctypes.data_as(p_dbl),
        ctypes.c_double(s1ma2),
        ctypes.c_double(alpha),
        sc.ctypes.data_as(p_dbl),
        ctypes.c_int(1720),
        ctypes.c_int(20),
        ctypes.c_int(n_steps),
        ctypes.c_double(0.0),
        ctypes.c_double(1.0),
        ctypes.c_int(256),
        out_edges_80.ctypes.data_as(p_dbl),
        out_dense_48.ctypes.data_as(p_dbl),
        ctypes.byref(comp),
        ctypes.byref(guards),
        ctypes.byref(reason),
        ctypes.byref(nsteps_done),
    )
    wall = time.monotonic() - t0

    arch_path = S20_NEON / "data" / "twopath" / f"twopath_{seed}_{source}_{n_steps}.npz"
    with np.load(arch_path) as z:
        arch_edges = z["edges_80"]
        arch_dense = z["dense_48"]

    ebits = int(np.count_nonzero(out_edges_80.view(np.uint64) != arch_edges.view(np.uint64)))
    dbits = int(np.count_nonzero(out_dense_48.view(np.uint64) != arch_dense.view(np.uint64)))
    emax = float(np.max(np.abs(out_edges_80 - arch_edges)))
    dmax = float(np.max(np.abs(out_dense_48 - arch_dense)))

    return {
        "evidence_layer": "native_replay",
        "center": c,
        "seed": seed,
        "source": source,
        "n": n_steps,
        "rc": int(rc),
        "completed_segs": int(comp.value),
        "total_guards": int(guards.value),
        "guard_reason": int(reason.value),
        "total_steps": int(nsteps_done.value),
        "edges_80_diff_bits": ebits,
        "dense_48_diff_bits": dbits,
        "edges_80_max_abs_diff": emax,
        "dense_48_max_abs_diff": dmax,
        "wall_sec": round(wall, 3),
        "archived_npz_sha256": sha256_file(arch_path),
    }


def run_a2_native_replay(geom: Dict[int, Dict[str, Any]], so_path: Path) -> List[Dict[str, Any]]:
    """A2: Native replay of C128·C (center 0) & N96·N (center 3) at 96k and 128k using unmodified rk8_s20.c."""
    jobs = [(c, n, str(so_path), geom[c]) for c in (0, 3) for n in (96000, 128000)]
    with mp.get_context("fork").Pool(4) as pool:
        results = pool.map(_replay_one_twopath, jobs)
    results.sort(key=lambda r: (r["center"], r["n"]))
    pd.DataFrame(results).to_csv(DATA_DIR / "a2_native_twopath_replay.csv", index=False)
    return results


def eval_barycentre_series(lib: ctypes.CDLL, seg_indices: np.ndarray, rate: int) -> np.ndarray:
    """Evaluate binary barycentre (x_cm, y_cm) at integer offsets relative to seg 1729 (0..2*rate)."""
    nbytes = int(lib.get_cells_nbytes_s20())
    p_dbl = ctypes.POINTER(ctypes.c_double)
    grids = {}
    for s in (1729, 1730):
        raw = (CACHE_15 / f"{s}.cells").read_bytes()
        assert len(raw) == nbytes
        grids[s] = ctypes.create_string_buffer(raw, nbytes)

    out_cm = np.zeros((len(seg_indices), 2), dtype=np.float64)
    buf = np.zeros(12, dtype=np.float64)
    buf_ptr = buf.ctypes.data_as(p_dbl)
    for k_pos, idx in enumerate(seg_indices):
        idx_i = int(idx)
        if idx_i == 2 * rate:
            s = 1730
            step_i = rate
        elif idx_i >= rate:
            s = 1730
            step_i = idx_i - rate
        else:
            s = 1729
            step_i = idx_i
        lib.probe_ep_double_s20(ctypes.cast(grids[s], ctypes.c_void_p), ctypes.c_int(step_i), ctypes.c_double(0.0), ctypes.c_int(rate), buf_ptr)
        out_cm[k_pos, 0] = 0.5 * (buf[0] + buf[4])
        out_cm[k_pos, 1] = 0.5 * (buf[1] + buf[5])
    return out_cm


def run_a3_orbital_phase_and_errata(geom: Dict[int, Dict[str, Any]], so_path: Path) -> Dict[str, Any]:
    """A3: Re-verify Stage 20 numerical errata, orbital-phase offsets, 7-version SHAs, preflight JSON, alpha bits."""
    lib = load_s20_lib(so_path)

    # 1. Stage 20 numeric errata & N96 1740 a1 trend
    b1_df = pd.read_csv(S20_NEON / "data" / "b1_trough_formation.csv")
    b2_df = pd.read_csv(S20_NEON / "data" / "b2_strength_metrics.csv")
    n96c_gmin = b1_df[b1_df["provider"] == "C"][["provider", "n", "resolution", "t_min", "G_min"]].copy()
    n96c_gmin["printed_s20"] = "0.0002607"
    n96c_gmin["correct_7dp"] = n96c_gmin["G_min"].map(lambda v: f"{v:.7f}")
    n96c_gmin.to_csv(DATA_DIR / "a3_s20_gmin_verify.csv", index=False)

    rho_rows = []
    for w, lam_tag, printed in (("1740", "L05", "0.01609"), ("late_1735_1740", "L1", "0.01778")):
        row = b2_df[(b2_df["window"] == w) & (b2_df["center"] == 0) & (b2_df["n"] == 128000) & (b2_df["lam_tag"] == lam_tag)].iloc[0]
        raw_v = float(row["rho"])
        rho_rows.append({
            "window": w, "center": 0, "seed": "C128", "source": "C", "lam_tag": lam_tag,
            "raw_rho": raw_v, "printed_s20": printed, "correct_5dp": f"{raw_v:.5f}",
            "err_in_last_digit_s20": abs(float(printed) - raw_v) * 1e5,
            "err_in_last_digit_fixed": abs(float(f"{raw_v:.5f}") - raw_v) * 1e5,
        })
    pd.DataFrame(rho_rows).to_csv(DATA_DIR / "a3_s20_rho_verify.csv", index=False)

    amp_trend_rows = []
    for w in ("1740", "late_1735_1740"):
        for c in range(4):
            sub = b2_df[(b2_df["window"] == w) & (b2_df["center"] == c) & (b2_df["n"] == 128000)].sort_values("lam")
            a_vals = sub["a1"].to_numpy()
            b_vals = sub["b1"].to_numpy()
            seed, source, _ = CENTER_META[c]
            amp_trend_rows.append({
                "window": w, "center": c, "seed": seed, "source": source,
                "a1_0": float(a_vals[0]), "a1_05": float(a_vals[1]), "a1_1": float(a_vals[2]),
                "a1_dips_at_05": bool(a_vals[1] < a_vals[0] and a_vals[1] < a_vals[2]),
                "a1_monotone_inc": bool(a_vals[0] < a_vals[1] < a_vals[2]),
                "b1_0": float(b_vals[0]), "b1_05": float(b_vals[1]), "b1_1": float(b_vals[2]),
                "b1_dips_at_05": bool(b_vals[1] < b_vals[0] and b_vals[1] < b_vals[2]),
                "b1_monotone_inc": bool(b_vals[0] < b_vals[1] < b_vals[2]),
            })
    amp_df = pd.DataFrame(amp_trend_rows)
    amp_df.to_csv(DATA_DIR / "a3_s20_amplitude_monotonicity.csv", index=False)

    # 2. Orbital-phase distance-to-barycentre extrema on Codex 32k & native arrays (archived_rescore)
    phase_rows = []
    pair_stats_rows = []
    for c in (2, 3):
        seed, source, _ = CENTER_META[c]
        for n_steps in (96000, 128000):
            with np.load(S20_CODEX / "raw" / f"pair_{c}_{n_steps}.npz") as z:
                common = z["common"]  # (64001, 17)
                native = z["native"]

            # 32,000/seg full [1729, 1731]
            idx32 = np.arange(64001, dtype=np.int64)
            cm32 = eval_barycentre_series(lib, idx32, 32000)
            rel32 = common[:, 0:2] - cm32
            r32 = np.hypot(rel32[:, 0], rel32[:, 1])
            ang32 = np.unwrap(np.arctan2(rel32[:, 1], rel32[:, 0]))
            G32 = np.linalg.norm(common[:, 12:16], axis=1)
            a32 = np.linalg.norm(common[:, 4:8], axis=1)
            b32 = np.linalg.norm(common[:, 8:12], axis=1)
            d32 = a32 - b32

            peri32 = np.flatnonzero((r32[1:-1] < r32[:-2]) & (r32[1:-1] < r32[2:])) + 1
            apo32 = np.flatnonzero((r32[1:-1] > r32[:-2]) & (r32[1:-1] > r32[2:])) + 1
            gmin32 = np.flatnonzero((G32[1:-1] < G32[:-2]) & (G32[1:-1] < G32[2:])) + 1
            gmax32 = np.flatnonzero((G32[1:-1] > G32[:-2]) & (G32[1:-1] > G32[2:])) + 1

            # Count how many G-valleys are closer to apoapsis vs periapsis (and G-peaks closer to periapsis)
            val_near_apo = sum(
                int(np.min(np.abs(apo32 - k)) < np.min(np.abs(peri32 - k)))
                for k in gmin32
            )
            pk_near_peri = sum(
                int(np.min(np.abs(peri32 - k)) < np.min(np.abs(apo32 - k)))
                for k in gmax32
            )
            pair_stats_rows.append({
                "evidence_layer": "archived_rescore",
                "center": c, "seed": seed, "source": source, "n": n_steps, "rate": 32000,
                "n_G_valleys": int(len(gmin32)),
                "valleys_closer_to_apo": int(val_near_apo),
                "n_G_peaks": int(len(gmax32)),
                "peaks_closer_to_peri": int(pk_near_peri),
                "n_apo": int(len(apo32)), "n_peri": int(len(peri32)),
            })

            # Native windows
            idx_nat = np.hstack([np.arange(lo * n_steps // 1000, hi * n_steps // 1000 + 1) for lo, hi in CODEX_NATIVE_WINDOWS])
            cm_nat = eval_barycentre_series(lib, idx_nat, n_steps)
            rel_nat = native[:, 0:2] - cm_nat
            r_nat = np.hypot(rel_nat[:, 0], rel_nat[:, 1])
            ang_nat = np.unwrap(np.arctan2(rel_nat[:, 1], rel_nat[:, 0]))
            G_nat = np.linalg.norm(native[:, 12:16], axis=1)
            a_nat = np.linalg.norm(native[:, 4:8], axis=1)
            b_nat = np.linalg.norm(native[:, 8:12], axis=1)
            d_nat = a_nat - b_nat

            for rate_tag, rate_val, idx_arr, r_arr, ang_arr, G_arr, d_arr in (
                ("common_32k", 32000, idx32, r32, ang32, G32, d32),
                (f"native_{n_steps}", n_steps, idx_nat, r_nat, ang_nat, G_nat, d_nat),
            ):
                dt_days = DAYS_PER_SEG / rate_val
                cont = np.diff(idx_arr) == 1
                loc_min = np.flatnonzero(cont[:-1] & cont[1:] & (G_arr[1:-1] < G_arr[:-2]) & (G_arr[1:-1] < G_arr[2:])) + 1
                peri_k = np.flatnonzero(cont[:-1] & cont[1:] & (r_arr[1:-1] < r_arr[:-2]) & (r_arr[1:-1] < r_arr[2:])) + 1
                apo_k = np.flatnonzero(cont[:-1] & cont[1:] & (r_arr[1:-1] > r_arr[:-2]) & (r_arr[1:-1] > r_arr[2:])) + 1
                br_list = [(i, i + 1) for i in np.flatnonzero(cont & (d_arr[1:] * d_arr[:-1] < 0))]
                m_pos = int(np.argmin(G_arr))
                br_L, br_R = min(br_list, key=lambda b: max(idx_arr[b[0]] - idx_arr[m_pos], 0, idx_arr[m_pos] - idx_arr[b[1]]))
                near_pos = int(min(loc_min, key=lambda k: max(idx_arr[br_L] - idx_arr[k], 0, idx_arr[k] - idx_arr[br_R])))
                lo_p, hi_p = sorted((near_pos, m_pos))
                pk_pos = lo_p + int(np.argmax(G_arr[lo_p : hi_p + 1]))

                for role, pos in (("left", br_L), ("right", br_R), ("near", near_pos), ("peak", pk_pos), ("main", m_pos)):
                    i_val = int(idx_arr[pos])
                    # nearest periapsis and apoapsis
                    p_near = int(peri_k[np.argmin(np.abs(idx_arr[peri_k] - i_val))])
                    a_near = int(apo_k[np.argmin(np.abs(idx_arr[apo_k] - i_val))])
                    phase_rows.append({
                        "evidence_layer": "archived_rescore",
                        "center": c, "seed": seed, "source": source, "n": n_steps,
                        "rate_tag": rate_tag, "rate": rate_val, "role": role,
                        "i": i_val, "t": 1729.0 + i_val / rate_val,
                        "r_AU": float(r_arr[pos]), "G": float(G_arr[pos]),
                        "sweep_from_near_deg": float(math.degrees(ang_arr[pos] - ang_arr[near_pos])),
                        "days_from_near": float((i_val - int(idx_arr[near_pos])) * dt_days),
                        "peri_i": int(idx_arr[p_near]),
                        "days_from_peri": float((i_val - int(idx_arr[p_near])) * dt_days),
                        "apo_i": int(idx_arr[a_near]),
                        "days_from_apo": float((i_val - int(idx_arr[a_near])) * dt_days),
                    })

    ph_df = pd.DataFrame(phase_rows)
    ph_df.to_csv(DATA_DIR / "a3_orbital_phase_verify.csv", index=False)
    ps_df = pd.DataFrame(pair_stats_rows)
    ps_df.to_csv(DATA_DIR / "a3_orbital_phase_246pairs.csv", index=False)

    # Compare vs cross-review posthoc_phase.csv (Codex rows)
    xrev_ph = pd.read_csv(S20_XREV / "posthoc_phase.csv")
    xrev_c = xrev_ph[xrev_ph["team"] == "C"]
    max_r_diff = 0.0
    max_apo_day_diff = 0.0
    max_peri_day_diff = 0.0
    for _, r in ph_df.iterrows():
        m = xrev_c[
            (xrev_c["center"] == r["center"])
            & (xrev_c["n"] == r["n"])
            & (xrev_c["rate"] == r["rate"])
            & (xrev_c["role"] == r["role"])
        ]
        if len(m) == 1:
            row_x = m.iloc[0]
            max_r_diff = max(max_r_diff, abs(float(r["r_AU"]) - float(row_x["r"])))
            # Note posthoc_phase.csv uses (apo_i - feature_i)*dt = -days_from_apo
            max_apo_day_diff = max(max_apo_day_diff, abs(float(r["days_from_apo"]) + float(row_x["apo_days_from_feature"])))
            max_peri_day_diff = max(max_peri_day_diff, abs(float(r["days_from_peri"]) + float(row_x["peri_days_from_feature"])))

    # 3. Stage 19 7-version dual SHA-256 table via git show
    old_tl = pd.read_csv(S20_NEON / "corrections" / "preflight_timeline_7versions.csv")
    xrev_ah = pd.read_csv(S20_XREV / "A_history.csv")
    fixed_tl_rows = []
    for _, row in old_tl.iterrows():
        rev = str(row["commit"])
        script_bytes = subprocess.check_output(["git", "show", f"{rev}:round-05/stage-19/neon/src/run_s19_b.py"], cwd=REPO)
        seal_bytes = subprocess.check_output(["git", "show", f"{rev}:round-05/stage-19/neon/seal_B_prereg.txt"], cwd=REPO)
        script_sha = sha256_bytes(script_bytes)
        seal_sha = sha256_bytes(seal_bytes)
        xh = xrev_ah[xrev_ah["rev"] == rev].iloc[0]
        assert script_sha == str(xh["wrapper"]) and seal_sha == str(xh["seal"])
        fixed_tl_rows.append({
            "version": int(row["version"]),
            "commit": rev,
            "utc": str(row["utc"]),
            "perth": str(row["perth"]),
            "run_s19_b_py_sha256": script_sha,
            "seal_B_prereg_txt_sha256": seal_sha,
            "s20_mislabelled_col_matched_seal": bool(str(row["run_s19_b_sha256"]) == seal_sha),
            "kepler_n": int(row["kepler_n"]),
            "assertions": str(row["assertions"]),
        })
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(fixed_tl_rows).to_csv(CORR_DIR / "preflight_timeline_7versions_fixed.csv", index=False)

    # 4. Stage 20 preflight JSON flag repair
    pf_raw = json.loads((S20_NEON / "data" / "b_preflight_checks.json").read_text())
    pf_fixed = dict(pf_raw)
    pf_fixed.pop("all_preregistered_preflight_passed", None)
    pf_fixed["all_original_preflight_passed"] = False
    pf_fixed["original_pilot_pass_count"] = "3/4 (C128·N scal_closure_1seg = 1.04858e-10 > 1e-10)"
    pf_fixed["all_amended_preflight_passed"] = True
    pf_fixed["amended_pilot_pass_count"] = "4/4 (under amended pilot scal_closure_1seg < 1e-9)"
    pf_fixed["correction_note"] = (
        "Stage 21 Part A repair of stage-20/neon/data/b_preflight_checks.json: removed contradictory "
        "all_preregistered_preflight_passed=true key; original frozen threshold (<1e-10) failed 1/4 "
        "(C128·N = 1.049e-10) while amended threshold (<1e-9) passed 4/4."
    )
    (CORR_DIR / "b_preflight_checks_fixed.json").write_text(json.dumps(pf_fixed, indent=2) + "\n")

    # 5. Alpha parsing bit check vs stage-18/shared/centers.csv and stage-21/shared/starts.csv
    s21_starts = pd.read_csv(S21_SH / "starts.csv")
    alpha_rows = []
    for c in range(4):
        g = geom[c]
        a_rt = g["alpha_rt"]
        a_pd = g["alpha_pd_def"]
        u_rt = int(np.float64(a_rt).view(np.uint64))
        u_pd = int(np.float64(a_pd).view(np.uint64))
        s21_ref = s21_starts[(s21_starts["center"] == c) & (s21_starts["phase"] == "ref")].iloc[0]
        a_s21 = float.fromhex(str(s21_ref["alpha_hex"]))
        alpha_rows.append({
            "center": c,
            "seed": g["seed"],
            "source": g["source"],
            "alpha_roundtrip_hex": a_rt.hex(),
            "alpha_pandas_default_hex": a_pd.hex(),
            "ulp_diff_default_vs_roundtrip": int(u_rt - u_pd),
            "abs_diff_default_vs_roundtrip": abs(a_rt - a_pd),
            "s21_starts_alpha_hex": str(s21_ref["alpha_hex"]),
            "s21_matches_roundtrip_exact": bool(a_s21 == a_rt),
        })
    pd.DataFrame(alpha_rows).to_csv(DATA_DIR / "a3_alpha_parsing_audit.csv", index=False)

    # Extract key N96·N 128k native offsets for summary
    n3_nat = ph_df[(ph_df["center"] == 3) & (ph_df["n"] == 128000) & (ph_df["rate"] == 128000)].set_index("role")
    n3_32k_stats = ps_df[(ps_df["center"] == 3) & (ps_df["n"] == 128000)].iloc[0]
    n2_96k_nat_c = ph_df[(ph_df["center"] == 2) & (ph_df["n"] == 96000) & (ph_df["rate"] == 96000)].set_index("role")
    n2_96k_nat_n = b1_df[(b1_df["provider"] == "C") & (b1_df["n"] == 96000) & (b1_df["resolution"] == "native_1729p95_30p01")].iloc[0]

    return {
        "gmin_n96_c_verified_7dp": n96c_gmin["correct_7dp"].tolist(),
        "rho_c128_c_verified_5dp": [r["correct_5dp"] for r in rho_rows],
        "n96_1740_a1_monotone_inc": amp_df[(amp_df["window"] == "1740") & (amp_df["seed"] == "N96")]["a1_monotone_inc"].tolist(),
        "n96_n_128k_native_near_days_after_apo": float(n3_nat.loc["near", "days_from_apo"]),
        "n96_n_128k_native_peak_days_from_peri": float(n3_nat.loc["peak", "days_from_peri"]),
        "n96_n_128k_native_main_days_from_apo": float(n3_nat.loc["main", "days_from_apo"]),
        "n96_n_128k_native_sweep_deg": float(n3_nat.loc["main", "sweep_from_near_deg"]),
        "n96_n_128k_32k_valleys_near_apo": f"{int(n3_32k_stats['valleys_closer_to_apo'])}/{int(n3_32k_stats['n_G_valleys'])}",
        "n96_n_128k_32k_peaks_near_peri": f"{int(n3_32k_stats['peaks_closer_to_peri'])}/{int(n3_32k_stats['n_G_peaks'])}",
        "n96_c_96k_native_bracket_codex_i": [int(n2_96k_nat_c.loc["left", "i"]), int(n2_96k_nat_c.loc["right", "i"])],
        "n96_c_96k_native_bracket_neon_i": [int(n2_96k_nat_n["k_br_L_global"]), int(n2_96k_nat_n["k_br_R_global"])],
        "max_r_diff_vs_posthoc_phase": max_r_diff,
        "max_apo_day_diff_vs_posthoc_phase": max_apo_day_diff,
        "max_peri_day_diff_vs_posthoc_phase": max_peri_day_diff,
        "seven_version_all_verified_vs_A_history": True,
        "alpha_ulp_diffs": {int(r["center"]): int(r["ulp_diff_default_vs_roundtrip"]) for r in alpha_rows},
        "s21_all_alpha_exact_roundtrip": all(r["s21_matches_roundtrip_exact"] for r in alpha_rows),
    }


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    t0 = time.monotonic()
    geom = load_shared_geometry_exact()
    so_path = compile_unmodified_s20_kernel()

    print("[A1] Running independent raw-array rescore across Codex & Neon Stage 20 archives...", flush=True)
    a1_sum = run_a1_twopath_rescore(geom)
    print(json.dumps(a1_sum, indent=2), flush=True)

    import sys
    if "--reuse-a2" in sys.argv and (DATA_DIR / "a2_native_twopath_replay.csv").exists():
        print("[A2] Reusing verified native replay CSV from run_s21_a.py...", flush=True)
        a2_res = pd.read_csv(DATA_DIR / "a2_native_twopath_replay.csv").to_dict("records")
    else:
        print("[A2] Running unmodified Stage 20 native replay (C128·C & N96·N, 96k & 128k)...", flush=True)
        a2_res = run_a2_native_replay(geom, so_path)
    print(json.dumps(a2_res, indent=2), flush=True)

    print("[A3] Running Stage 20 errata, orbital-phase extrema, 7-version SHA, preflight JSON & alpha bit audits...", flush=True)
    a3_sum = run_a3_orbital_phase_and_errata(geom, so_path)
    print(json.dumps(a3_sum, indent=2), flush=True)

    summary = {
        "timestamp_perth": datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds"),
        "wall_sec": round(time.monotonic() - t0, 2),
        "A1_twopath_rescore": a1_sum,
        "A2_native_replay": a2_res,
        "A3_errata_and_phase": a3_sum,
    }
    (DATA_DIR / "a_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[DONE] Stage 21 Part A completed in {summary['wall_sec']:.2f} s.", flush=True)


if __name__ == "__main__":
    main()
