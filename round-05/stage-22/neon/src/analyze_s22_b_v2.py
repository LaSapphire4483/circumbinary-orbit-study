#!/usr/bin/env python3
"""
Round 05 Stage 22 Part B (Neon Independent) — Complete Analysis Engine:
  - 4-direction observables (T, W, J, F) using anchor high words at all 21 segment
    boundaries and ep_double at interior 1..255/256 samples.
  - Direct-column D vs matrix-reconstructed Mv verification & sign consistency gates.
  - 2x2 factorial decomposition (weight effects W-T, F-J; tangent effects J-T, F-W;
    interaction F-J-W+T), sign asymmetries, 2% entries/exits, strongest counterexamples.
  - B1 analytic + independent grid + bracketed brentq root solver on 0.5 <= s <= 1.5
    for equal rho, equal G, rho_0 = 2%, rho_1 = 2% on both t and u.
  - B2 frozen forecast evaluation strictly separating 6 held-out phases/history from
    3 known controls, compared against the unchanged reference-direction baseline.
"""

from __future__ import annotations

import csv
import ctypes
import hashlib
import json
import math
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[4]
S15_SH = REPO / "round-05" / "stage-15" / "shared"
S22_SH = REPO / "round-05" / "stage-22" / "shared"
S22_NEON = REPO / "round-05" / "stage-22" / "neon"

DATA_DIR = S22_NEON / "data"
RUNS_DIR = DATA_DIR / "runs"
LOG_DIR = S22_NEON / "logs"
CACHE_15 = Path("/tmp/s15_ephem_cache")
BUILD_DIR = Path("/tmp/s22_neon_build")

UNITS = np.array([0.3, 0.3, 2.0 * np.pi / np.sqrt(0.3), 2.0 * np.pi / np.sqrt(0.3)], dtype=np.float64)
OMEGA_SYMP = np.array(
    [[0.0, 0.0, 1.0, 0.0],
     [0.0, 0.0, 0.0, 1.0],
     [-1.0, 0.0, 0.0, 0.0],
     [0.0, -1.0, 0.0, 0.0]],
    dtype=np.float64,
)
DIR_NAMES = ("T", "W", "J", "F")
WINDOWS: Dict[str, slice] = {str(k): slice((k - 1720) * 256, (k - 1720) * 256 + 1) for k in range(1720, 1741)}
WINDOWS["late"] = slice(3841, 5121)
WINDOWS["full"] = slice(1, 5121)
SUMMARY_WINDOWS = ("1740", "late", "1730", "full")
PRIMARY_WINDOWS = ("1740", "late")


def perth_now() -> str:
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_s22_starts() -> Dict[str, Dict[str, Any]]:
    raw_bin = (S22_SH / "starts.bin").read_bytes()
    arr_all = np.frombuffer(raw_bin, dtype="<f8").reshape(18, 8, 4)
    with open(S22_SH / "starts.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    out: Dict[str, Dict[str, Any]] = {}
    for idx, r in enumerate(rows):
        blk = arr_all[idx].copy()
        alpha = float.fromhex(r["alpha_hex"])
        beta = float.fromhex(r["beta_hex"])
        out[r["id"]] = {
            "id": r["id"], "center": int(r["center"]), "history": r["history"],
            "provider": r["provider"], "tick": int(r["tick"]), "dM_deg": float(r["dM_deg"]),
            "old_id": r["old_id"], "is_held_out": int(int(r["tick"]) not in (-4, 0, 4)),
            "alpha": alpha, "beta": beta, "alpha_hex": r["alpha_hex"], "beta_hex": r["beta_hex"],
            "x_alpha": alpha / math.sqrt(1.0 - alpha * alpha),
            "x_beta": beta / math.sqrt(1.0 - beta * beta),
            "s_beta": (beta / math.sqrt(1.0 - beta * beta)) / (alpha / math.sqrt(1.0 - alpha * alpha)),
            "z": blk[0].copy(), "n": blk[1].copy(), "t": blk[2].copy(), "u": blk[3].copy(),
            "D4": blk[4:8].copy(),
        }
    return out


def eval_bg_anchor_high() -> np.ndarray:
    """Evaluate background (5121, 12) with anchor high words at ALL 21 segment boundaries and ep_double at interior points."""
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    so = BUILD_DIR / "librk8_s22.so"
    if not so.exists():
        import subprocess
        subprocess.run([
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
            "-shared", "-fPIC", str(S22_NEON / "src" / "rk8_s22.c"), "-lm", "-o", str(so),
        ], check=True)
    lib = ctypes.CDLL(str(so))
    p_dbl = ctypes.POINTER(ctypes.c_double)
    lib.probe_ep_double_s22.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_int, p_dbl]
    lib.probe_ep_double_s22.restype = None
    lib.get_cells_nbytes_s22.argtypes = []
    lib.get_cells_nbytes_s22.restype = ctypes.c_size_t

    anc = np.fromfile(S15_SH / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    anchors = anc[220 * 65 : 240 * 65 + 1 : 65, :, :, 0].reshape(21, 12).copy()

    nbytes = int(lib.get_cells_nbytes_s22())
    bg = np.zeros((5121, 12), dtype=np.float64)
    bg[0] = anchors[0]
    buf = np.zeros(12, dtype=np.float64)
    buf_ptr = buf.ctypes.data_as(p_dbl)
    for s in range(20):
        raw = (CACHE_15 / f"{1720 + s}.cells").read_bytes()
        assert len(raw) == nbytes
        cbuf = ctypes.create_string_buffer(raw, nbytes)
        vp = ctypes.cast(cbuf, ctypes.c_void_p)
        for k in range(1, 256):
            lib.probe_ep_double_s22(vp, ctypes.c_int(k), ctypes.c_double(0.0), ctypes.c_int(256), buf_ptr)
            bg[s * 256 + k] = buf
        bg[s * 256 + 256] = anchors[s + 1]
    return bg


def kepler_tangent_series(y: np.ndarray, cm: np.ndarray) -> np.ndarray:
    x = (y - cm[: len(y)]) / UNITS[None, :]
    r = np.hypot(x[:, 0], x[:, 1])
    tang = np.concatenate([x[:, 2:4], -x[:, 0:2] / (r[:, None] ** 3)], axis=1)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    return tang


def gate_sign(x96: float, x128: float, ok: bool) -> Tuple[bool, int]:
    if not ok or not (math.isfinite(x96) and math.isfinite(x128)):
        return False, 0
    if x96 * x128 > 0.0 and abs(x128) > max(1e-6, 5.0 * abs(x128 - x96)):
        return True, 1 if x128 > 0.0 else -1
    return False, 0


def dual_gate_sign(d96: float, d128: float, m96: float, m128: float, ok: bool) -> Tuple[bool, int, str]:
    """Require both-grid resolution AND agreement between direct column D and matrix M reconstruction."""
    ok_d, s_d = gate_sign(d96, d128, ok)
    ok_m, s_m = gate_sign(m96, m128, ok)
    if not ok:
        return False, 0, "ineligible"
    if ok_d and ok_m and s_d == s_m:
        return True, s_d, "resolved"
    if s_d != s_m and (ok_d or ok_m):
        return False, 0, "direct_vs_matrix_oppose"
    return False, 0, "unresolved"


def load_run_full(run_id: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray, int, int]:
    p = RUNS_DIR / f"{run_id}.npz"
    with np.load(p) as z:
        comp = int(z["completed_segs"])
        gh = int(z["total_guards"])
        y = np.concatenate([z["y_edges"][0:1], z["y_dense"][:comp].reshape(-1, 4)], axis=0)
        M = np.concatenate([z["M_edges"][0:1], z["M_dense"][:comp].reshape(-1, 4, 4)], axis=0)
        D = np.concatenate([z["D_edges"][0:1], z["D_dense"][:comp].reshape(-1, 4, 4)], axis=0)
    return y, M, D, comp, gh


# =============================================================================
# B1 Analytic & Independent Numeric Weight-Root Solver on 0.5 <= s <= 1.5
# =============================================================================
def weight_scalars(M_win: np.ndarray, d_vec: np.ndarray, n_vec: np.ndarray) -> Tuple[float, float, float, float, int]:
    U = (M_win @ d_vec).ravel()
    V = (M_win @ n_vec).ravel()
    a = float(np.linalg.norm(U))
    b = float(np.linalg.norm(V))
    p = float(np.dot(U, V))
    c = max(-1.0, min(1.0, p / (a * b)))
    return a, b, p, c, len(M_win)


def rho_of_x(a: float, b: float, p: float, x: float) -> float:
    return math.sqrt(max(0.0, a * a + 2.0 * p * x + b * b * x * x)) / (a + b * x)


def G_of_x(a: float, b: float, p: float, npts: int, x: float) -> float:
    return math.sqrt(max(0.0, a * a + 2.0 * p * x + b * b * x * x) / (npts * (1.0 + x * x)))


def solve_quad_on_interval(A: float, B: float, C: float, x_lo: float, x_hi: float) -> Tuple[str, List[float]]:
    """Solve A x^2 + B x + C = 0 on [x_lo, x_hi], returning (status, sorted_roots)."""
    scale = max(abs(A) * x_hi * x_hi, abs(B) * x_hi, abs(C), 1e-300)
    if max(abs(A) * x_hi * x_hi, abs(B) * x_hi, abs(C)) <= 1e-14 * scale:
        return "degenerate", []
    if abs(A) * x_hi * x_hi <= 1e-13 * scale:
        if abs(B) * x_hi <= 1e-13 * scale:
            return "absent", []
        xr = -C / B
        if x_lo - 1e-12 * x_hi <= xr <= x_hi + 1e-12 * x_hi:
            xr_c = min(max(xr, x_lo), x_hi)
            if abs(xr_c - x_lo) <= 1e-11 * x_hi or abs(xr_c - x_hi) <= 1e-11 * x_hi:
                return "endpoint", [xr_c]
            return "simple", [xr_c]
        return "absent", []
    disc = B * B - 4.0 * A * C
    if disc < -1e-12 * (B * B + abs(4.0 * A * C)):
        return "absent", []
    if abs(disc) <= 1e-12 * (B * B + abs(4.0 * A * C)):
        xr = -B / (2.0 * A)
        if x_lo - 1e-12 * x_hi <= xr <= x_hi + 1e-12 * x_hi:
            return "multiple", [min(max(xr, x_lo), x_hi)]
        return "absent", []
    sq = math.sqrt(max(0.0, disc))
    # Numerically stable quadratic roots
    q = -0.5 * (B + math.copysign(sq, B)) if B != 0.0 else -0.5 * sq
    r1 = q / A if q != 0.0 else 0.0
    r2 = C / q if q != 0.0 else 0.0
    roots = []
    for xr in sorted([r1, r2]):
        if x_lo - 1e-12 * x_hi <= xr <= x_hi + 1e-12 * x_hi:
            roots.append(min(max(xr, x_lo), x_hi))
    if not roots:
        return "absent", []
    if len(roots) == 2 and abs(roots[1] - roots[0]) <= 1e-10 * x_hi:
        return "multiple", [0.5 * (roots[0] + roots[1])]
    if any(abs(r - x_lo) <= 1e-11 * x_hi or abs(r - x_hi) <= 1e-11 * x_hi for r in roots):
        return "endpoint", roots
    return "simple", roots


def solve_equal_rho_analytic(
    sc0: Tuple[float, float, float, float, int],
    sc1: Tuple[float, float, float, float, int],
    x_lo: float, x_hi: float,
) -> Tuple[str, List[float]]:
    a0, b0, _, c0, _ = sc0
    a1, b1, _, c1, _ = sc1
    K0 = math.sqrt(max(0.0, a0 * b0 * (1.0 - c0)))
    K1 = math.sqrt(max(0.0, a1 * b1 * (1.0 - c1)))
    if K0 == 0.0 and K1 == 0.0:
        return "degenerate", []
    lhs = K0 * b1 - K1 * b0
    rhs = K1 * a0 - K0 * a1
    scale = max(abs(K0 * b1) * x_hi, abs(K1 * b0) * x_hi, abs(K1 * a0), abs(K0 * a1), 1e-300)
    if abs(lhs) * x_hi <= 1e-13 * scale:
        if abs(rhs) <= 1e-13 * scale:
            return "degenerate", []
        return "absent", []
    xr = rhs / lhs
    if x_lo - 1e-12 * x_hi <= xr <= x_hi + 1e-12 * x_hi:
        xr_c = min(max(xr, x_lo), x_hi)
        if abs(xr_c - x_lo) <= 1e-11 * x_hi or abs(xr_c - x_hi) <= 1e-11 * x_hi:
            return "endpoint", [xr_c]
        return "simple", [xr_c]
    return "absent", []


def independent_grid_bracket_roots(func, s_lo: float = 0.5, s_hi: float = 1.5, n_grid: int = 2001) -> List[float]:
    s_vals = np.linspace(s_lo, s_hi, n_grid)
    f_vals = np.array([func(float(s)) for s in s_vals], dtype=np.float64)
    found: List[float] = []
    for k in range(n_grid - 1):
        fL, fR = float(f_vals[k]), float(f_vals[k + 1])
        if fL == 0.0:
            found.append(float(s_vals[k]))
        elif fL * fR < 0.0:
            root = float(brentq(func, float(s_vals[k]), float(s_vals[k + 1]), xtol=1e-14, rtol=1e-14))
            found.append(root)
    if float(f_vals[-1]) == 0.0:
        found.append(float(s_vals[-1]))
    # Deduplicate close roots
    uniq: List[float] = []
    for r in sorted(found):
        if not uniq or abs(r - uniq[-1]) > 1e-9:
            uniq.append(r)
    return uniq


def solve_and_verify_b1_equation(
    eq_name: str,
    sc0_96, sc1_96, sc0_128, sc1_128,
    x_alpha: float,
    s_beta: float,
    ok_pair: bool,
) -> Dict[str, Any]:
    x_lo, x_hi = 0.5 * x_alpha, 1.5 * x_alpha

    def eval_fn(sc0, sc1, s: float) -> float:
        x = s * x_alpha
        a0, b0, p0, _, n0 = sc0
        a1, b1, p1, _, n1 = sc1
        if eq_name == "equal_rho":
            return rho_of_x(a1, b1, p1, x) - rho_of_x(a0, b0, p0, x)
        elif eq_name == "equal_G":
            g0 = G_of_x(a0, b0, p0, n0, x)
            g1 = G_of_x(a1, b1, p1, n1, x)
            return (g1 - g0) / (g1 + g0)
        elif eq_name == "rho0_2pct":
            return rho_of_x(a0, b0, p0, x) - 0.02
        elif eq_name == "rho1_2pct":
            return rho_of_x(a1, b1, p1, x) - 0.02
        raise ValueError(eq_name)

    def solve_one(sc0, sc1) -> Tuple[str, List[float]]:
        a0, b0, p0, _, _ = sc0
        a1, b1, p1, _, _ = sc1
        if eq_name == "equal_rho":
            st_r, xs = solve_equal_rho_analytic(sc0, sc1, x_lo, x_hi)
        elif eq_name == "equal_G":
            st_r, xs = solve_quad_on_interval(b1 * b1 - b0 * b0, 2.0 * (p1 - p0), a1 * a1 - a0 * a0, x_lo, x_hi)
        elif eq_name == "rho0_2pct":
            r2 = 0.02 * 0.02
            st_r, xs = solve_quad_on_interval(b0 * b0 * (1.0 - r2), 2.0 * (p0 - r2 * a0 * b0), a0 * a0 * (1.0 - r2), x_lo, x_hi)
        elif eq_name == "rho1_2pct":
            r2 = 0.02 * 0.02
            st_r, xs = solve_quad_on_interval(b1 * b1 * (1.0 - r2), 2.0 * (p1 - r2 * a1 * b1), a1 * a1 * (1.0 - r2), x_lo, x_hi)
        else:
            raise ValueError(eq_name)
        return st_r, [x / x_alpha for x in xs]

    st96, s96 = solve_one(sc0_96, sc1_96)
    st128, s128 = solve_one(sc0_128, sc1_128)
    f96 = lambda s: eval_fn(sc0_96, sc1_96, s)
    f128 = lambda s: eval_fn(sc0_128, sc1_128, s)
    num_roots_128 = independent_grid_bracket_roots(f128)

    # Check direct substitution residual & grid agreement
    max_sub_res = 0.0
    for sr in s128:
        res_v = abs(f128(sr))
        if eq_name in ("rho0_2pct", "rho1_2pct"):
            res_v = res_v / 0.02
        max_sub_res = max(max_sub_res, res_v)

    max_num_diff = 0.0
    if len(s128) == len(num_roots_128) and len(s128) > 0:
        max_num_diff = max(abs(a - b) for a, b in zip(s128, num_roots_128))

    # Classify overall status across both grids
    if not ok_pair:
        status = "unresolved"
    elif st128 == "degenerate" or st96 == "degenerate":
        status = "degenerate"
    elif len(s128) == 0 and len(s96) == 0:
        status = "absent"
    elif st128 == "multiple" or st96 == "multiple":
        status = "multiple"
    elif st128 == "endpoint" or st96 == "endpoint":
        status = "endpoint"
    elif len(s128) != len(s96):
        status = "unresolved"
    else:
        s_drift = max(abs(a - b) for a, b in zip(s128, s96))
        # Check adjacent interval midpoints
        pts = [0.5] + s128 + [1.5]
        mid_ok = True
        mid_signs = []
        for k in range(len(pts) - 1):
            sm = 0.5 * (pts[k] + pts[k + 1])
            ok_m, sg_m = gate_sign(f96(sm), f128(sm), True)
            mid_signs.append(sg_m)
            if not ok_m:
                mid_ok = False
        if s_drift <= 0.001 and max_sub_res < 1e-8 and mid_ok and len(s128) == len(num_roots_128) and max_num_diff < 1e-7:
            status = "simple_interior"
        else:
            status = "unresolved"

    # Determine s_beta location relative to roots
    if len(s128) == 0:
        side = "no_root_in_0p5_1p5"
    elif len(s128) == 1:
        side = "left_of_root" if s_beta < s128[0] else ("right_of_root" if s_beta > s128[0] else "at_root")
    else:
        if s_beta < s128[0]:
            side = "left_of_r1"
        elif s_beta < s128[1]:
            side = "between_r1_r2"
        else:
            side = "right_of_r2"

    f_at_1_96, f_at_1_128 = f96(1.0), f128(1.0)
    f_at_b_96, f_at_b_128 = f96(s_beta), f128(s_beta)
    _, sg_at_1 = gate_sign(f_at_1_96, f_at_1_128, ok_pair)
    _, sg_at_b = gate_sign(f_at_b_96, f_at_b_128, ok_pair)

    return {
        "equation": eq_name,
        "status": status,
        "n_roots_96": len(s96),
        "n_roots_128": len(s128),
        "n_roots_num128": len(num_roots_128),
        "s_root1_96": s96[0] if len(s96) >= 1 else float("nan"),
        "s_root1_128": s128[0] if len(s128) >= 1 else float("nan"),
        "s_root2_96": s96[1] if len(s96) >= 2 else float("nan"),
        "s_root2_128": s128[1] if len(s128) >= 2 else float("nan"),
        "max_grid_s_drift": max(abs(a - b) for a, b in zip(s128, s96)) if (len(s128) == len(s96) and len(s128) > 0) else float("nan"),
        "max_sub_residual": max_sub_res,
        "max_analytic_vs_brentq": max_num_diff,
        "s_beta": s_beta,
        "s_beta_side": side,
        "val_at_s1_128": f_at_1_128,
        "sign_at_s1": sg_at_1,
        "val_at_sbeta_128": f_at_b_128,
        "sign_at_sbeta": sg_at_b,
        "sign_flipped_s1_to_sbeta": int(sg_at_1 != 0 and sg_at_b != 0 and sg_at_1 != sg_at_b),
    }


def main() -> None:
    t0 = time.monotonic()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    # Verify frozen B2 forecast digest first!
    fc_sha_lines = (DATA_DIR / "b2_frozen_forecast.sha256").read_text(encoding="utf-8").splitlines()
    for ln in fc_sha_lines:
        h_decl, relp = ln.split(None, 1)
        assert sha256_file(REPO / relp) == h_decl, f"Frozen B2 forecast tampered: {relp}"

    starts = load_s22_starts()
    bg_obs = eval_bg_anchor_high()
    cm_obs = 0.5 * (bg_obs[:, 0:4] + bg_obs[:, 4:8])

    obs_rows: List[Dict[str, Any]] = []
    qual_rows: List[Dict[str, Any]] = []
    # Cache M & D for B1 and B2
    cache_M: Dict[Tuple[str, str, int], np.ndarray] = {}
    cache_ok: Dict[Tuple[str, str, str], bool] = {}

    for sid, st in starts.items():
        n_vec, t_vec, u_vec = st["n"], st["t"], st["u"]
        alpha, beta = st["alpha"], st["beta"]
        D4_init = st["D4"]
        dir_specs = [
            ("T", 0, t_vec, alpha, D4_init[0]),
            ("W", 1, t_vec, beta,  D4_init[1]),
            ("J", 2, u_vec, alpha, D4_init[2]),
            ("F", 3, u_vec, beta,  D4_init[3]),
        ]

        for arm in ("r00", "r32"):
            y96, M96, D96, c96, gh96 = load_run_full(f"{sid}_96000_{arm}")
            y128, M128, D128, c128, gh128 = load_run_full(f"{sid}_128000_{arm}")
            cache_M[(sid, arm, 96000)] = M96
            cache_M[(sid, arm, 128000)] = M128
            lim = min(len(y96), len(y128))
            common_seg = 1720 + (lim - 1) // 256
            tang96 = kepler_tangent_series(y96, cm_obs)
            tang128 = kepler_tangent_series(y128, cm_obs)

            for n_steps, M_arr, D_arr, comp, gh in ((96000, M96, D96, c96, gh96), (128000, M128, D128, c128, gh128)):
                M_end = M_arr[-1]
                Jp = M_end * (UNITS[:, None] / UNITS[None, :])
                symp_end = float(np.linalg.norm(Jp.T @ OMEGA_SYMP @ Jp - OMEGA_SYMP))
                cond_end = float(np.linalg.cond(M_end))
                col_maxs = []
                for c_idx in range(4):
                    Mv_c = M_arr @ D4_init[c_idx]
                    Dc = D_arr[:, c_idx, :]
                    col_maxs.append(float(np.max(np.linalg.norm(Mv_c - Dc, axis=1) / np.maximum(np.linalg.norm(Dc, axis=1), 1e-300))))
                qual_rows.append({
                    "run": f"{sid}_{n_steps}_{arm}", "id": sid, "history": st["history"], "tick": st["tick"],
                    "arm": arm, "n": n_steps, "completed_segs": comp, "common_end_seg": common_seg,
                    "guards": gh, "symp_end": symp_end, "cond_end": cond_end,
                    "max_col_rel_T": col_maxs[0], "max_col_rel_W": col_maxs[1],
                    "max_col_rel_J": col_maxs[2], "max_col_rel_F": col_maxs[3],
                })

            for dname, c_idx, d_tan, h_w, v_init in dir_specs:
                s_h = math.sqrt(1.0 - h_w * h_w)
                A96, B96 = s_h * (M96 @ d_tan), h_w * (M96 @ n_vec)
                Mv96, D96_c = M96 @ v_init, D96[:, c_idx, :]
                A128, B128 = s_h * (M128 @ d_tan), h_w * (M128 @ n_vec)
                Mv128, D128_c = M128 @ v_init, D128[:, c_idx, :]

                for wname, sl in WINDOWS.items():
                    if sl.stop > lim:
                        continue
                    res_pair = {}
                    for n_steps, A_s, B_s, Mv_s, D_s, T_s in (
                        (96000, A96[sl], B96[sl], Mv96[sl], D96_c[sl], tang96[sl]),
                        (128000, A128[sl], B128[sl], Mv128[sl], D128_c[sl], tang128[sl]),
                    ):
                        npts = len(A_s)
                        la = float(np.linalg.norm(A_s.ravel()))
                        lb = float(np.linalg.norm(B_s.ravel()))
                        ld = float(np.linalg.norm(D_s.ravel()))
                        lmv = float(np.linalg.norm(Mv_s.ravel()))
                        lab = float(np.linalg.norm((A_s + B_s).ravel()))
                        z128 = float(np.linalg.norm(D128_c[sl].ravel()))
                        if min(la, lb, ld, lmv, z128) <= 1e-12:
                            res_pair[n_steps] = {"valid": False, "why": "small_denom"}
                            continue
                        col_rel = float(np.linalg.norm((Mv_s - D_s).ravel())) / ld
                        sum_err = float(np.linalg.norm(((A_s + B_s) - D_s).ravel())) / ld
                        grid_rel = float(np.linalg.norm((D_s - D128_c[sl]).ravel())) / z128
                        q = math.log(la / lb)
                        rho_D = ld / (la + lb)
                        rho_M = lab / (la + lb)
                        G_D = ld / math.sqrt(npts)
                        G_M = lmv / math.sqrt(npts)
                        uA, uB = A_s / la, B_s / lb
                        delta_deg = math.degrees(2.0 * math.asin(min(1.0, 0.5 * float(np.linalg.norm((uA + uB).ravel())))))
                        phaseA = float(np.sum(np.sum(T_s * A_s, axis=1) ** 2)) / (la * la)
                        phaseB = float(np.sum(np.sum(T_s * B_s, axis=1) ** 2)) / (lb * lb)
                        near_D = rho_D <= 0.02
                        near_M = rho_M <= 0.02
                        phase_ok = min(phaseA, phaseB) >= 0.90
                        valid = (col_rel <= 0.01) and (grid_rel <= 0.10) and (near_D == near_M)
                        res_pair[n_steps] = {
                            "valid": valid, "why": "" if valid else "gate_fail",
                            "la": la / math.sqrt(npts), "lb": lb / math.sqrt(npts),
                            "q": q, "rho_D": rho_D, "rho_M": rho_M, "G_D": G_D, "G_M": G_M,
                            "delta_deg": delta_deg, "phaseA": phaseA, "phaseB": phaseB,
                            "col_rel": col_rel, "sum_err": sum_err, "grid_D_rel": grid_rel,
                            "near_2pct": near_D, "near_M": near_M, "phase_ok": phase_ok,
                        }
                    m96, m128 = res_pair[96000], res_pair[128000]
                    pair_ok = (
                        m96.get("valid", False) and m128.get("valid", False)
                        and (m96.get("near_2pct") == m128.get("near_2pct"))
                        and (m96.get("phase_ok") == m128.get("phase_ok"))
                    )
                    if dname == "T":
                        cache_ok[(sid, arm, wname)] = pair_ok
                    for n_steps, md in ((96000, m96), (128000, m128)):
                        row = {
                            "id": sid, "center": st["center"], "history": st["history"],
                            "tick": st["tick"], "dM_deg": st["dM_deg"], "is_held_out": st["is_held_out"],
                            "arm": arm, "n": n_steps, "direction": dname, "window": wname,
                            "pair_grid_D_rel": m96.get("grid_D_rel", float("nan")),
                            "pair_qualified": int(pair_ok),
                        }
                        row.update(md)
                        obs_rows.append(row)

    df_qual = pd.DataFrame(qual_rows)
    df_qual.to_csv(DATA_DIR / "b_quality.csv", index=False)
    df_obs = pd.DataFrame(obs_rows)
    df_obs.to_csv(DATA_DIR / "b_obs_all.csv", index=False)

    # =========================================================================
    # Contrasts (Delta = r32 - r00) for T, W, J, F + 2x2 Factorial Decomposition
    # =========================================================================
    obs_idx = df_obs.set_index(["id", "arm", "n", "direction", "window"])
    con_rows: List[Dict[str, Any]] = []
    fac_rows: List[Dict[str, Any]] = []

    for sid, st in starts.items():
        for wname in WINDOWS.keys():
            if wname == "1720":
                continue
            by_dir: Dict[str, Dict[str, Any]] = {}
            for dname in DIR_NAMES:
                keys_ok = all((sid, arm, n, dname, wname) in obs_idx.index for arm in ("r00", "r32") for n in (96000, 128000))
                if not keys_ok:
                    continue
                r0_96 = obs_idx.loc[(sid, "r00", 96000, dname, wname)]
                r0_128 = obs_idx.loc[(sid, "r00", 128000, dname, wname)]
                r1_96 = obs_idx.loc[(sid, "r32", 96000, dname, wname)]
                r1_128 = obs_idx.loc[(sid, "r32", 128000, dname, wname)]
                ok = bool(r0_128["pair_qualified"] and r1_128["pair_qualified"])

                dq96, dq128 = float(r1_96["q"] - r0_96["q"]), float(r1_128["q"] - r0_128["q"])
                drD96, drD128 = float(r1_96["rho_D"] - r0_96["rho_D"]), float(r1_128["rho_D"] - r0_128["rho_D"])
                drM96, drM128 = float(r1_96["rho_M"] - r0_96["rho_M"]), float(r1_128["rho_M"] - r0_128["rho_M"])
                dGD96, dGD128 = float(r1_96["G_D"] - r0_96["G_D"]), float(r1_128["G_D"] - r0_128["G_D"])
                ngD96 = dGD96 / (float(r1_96["G_D"]) + float(r0_96["G_D"]))
                ngD128 = dGD128 / (float(r1_128["G_D"]) + float(r0_128["G_D"]))
                ngM96 = (float(r1_96["G_M"]) - float(r0_96["G_M"])) / (float(r1_96["G_M"]) + float(r0_96["G_M"]))
                ngM128 = (float(r1_128["G_M"]) - float(r0_128["G_M"])) / (float(r1_128["G_M"]) + float(r0_128["G_M"]))

                res_dq, s_dq = gate_sign(dq96, dq128, ok)
                res_dr, s_dr, dr_stat = dual_gate_sign(drD96, drD128, drM96, drM128, ok)
                res_ng, s_ng, ng_stat = dual_gate_sign(ngD96, ngD128, ngM96, ngM128, ok)
                r0_res, r0_sg, _ = dual_gate_sign(float(r0_96["rho_D"]) - 0.02, float(r0_128["rho_D"]) - 0.02, float(r0_96["rho_M"]) - 0.02, float(r0_128["rho_M"]) - 0.02, ok)
                r1_res, r1_sg, _ = dual_gate_sign(float(r1_96["rho_D"]) - 0.02, float(r1_128["rho_D"]) - 0.02, float(r1_96["rho_M"]) - 0.02, float(r1_128["rho_M"]) - 0.02, ok)

                rec = {
                    "id": sid, "history": st["history"], "tick": st["tick"], "dM_deg": st["dM_deg"],
                    "is_held_out": st["is_held_out"], "window": wname, "direction": dname,
                    "qualified": int(ok), "s_beta": st["s_beta"],
                    "q0_128": float(r0_128["q"]), "q1_128": float(r1_128["q"]),
                    "rho0_D_128": float(r0_128["rho_D"]), "rho1_D_128": float(r1_128["rho_D"]),
                    "G0_D_128": float(r0_128["G_D"]), "G1_D_128": float(r1_128["G_D"]),
                    "dq_96": dq96, "dq_128": dq128, "dq_resolved": int(res_dq), "dq_sign": s_dq,
                    "drho_96": drD96, "drho_128": drD128, "drho_resolved": int(res_dr), "drho_sign": s_dr, "drho_status": dr_stat,
                    "dG_96": dGD96, "dG_128": dGD128,
                    "normG_96": ngD96, "normG_128": ngD128, "normG_resolved": int(res_ng), "normG_sign": s_ng, "normG_status": ng_stat,
                    "near0_resolved": int(r0_res), "near0_in": int(bool(r0_128["near_2pct"])),
                    "near1_resolved": int(r1_res), "near1_in": int(bool(r1_128["near_2pct"])),
                    "band_transition": f"{'in' if r0_128['near_2pct'] else 'out'}->{'in' if r1_128['near_2pct'] else 'out'}",
                    "max_col_rel": max(float(r0_128["col_rel"]), float(r1_128["col_rel"]), float(r0_96["col_rel"]), float(r1_96["col_rel"])),
                    "max_grid_D_rel": max(float(r0_96["grid_D_rel"]), float(r1_96["grid_D_rel"])),
                }
                con_rows.append(rec)
                by_dir[dname] = rec

            if wname in SUMMARY_WINDOWS and len(by_dir) == 4:
                for metric in ("dq", "drho", "dG", "normG"):
                    v96 = {d: by_dir[d][f"{metric}_96"] for d in DIR_NAMES}
                    v128 = {d: by_dir[d][f"{metric}_128"] for d in DIR_NAMES}
                    ok4 = all(by_dir[d]["qualified"] == 1 for d in DIR_NAMES)
                    wt_96, wt_128 = v96["W"] - v96["T"], v128["W"] - v128["T"]
                    fj_96, fj_128 = v96["F"] - v96["J"], v128["F"] - v128["J"]
                    jt_96, jt_128 = v96["J"] - v96["T"], v128["J"] - v128["T"]
                    fw_96, fw_128 = v96["F"] - v96["W"], v128["F"] - v128["W"]
                    inter_96 = v96["F"] - v96["J"] - v96["W"] + v96["T"]
                    inter_128 = v128["F"] - v128["J"] - v128["W"] + v128["T"]
                    ft_96, ft_128 = v96["F"] - v96["T"], v128["F"] - v128["T"]
                    fac_rows.append({
                        "id": sid, "history": st["history"], "tick": st["tick"], "dM_deg": st["dM_deg"],
                        "is_held_out": st["is_held_out"], "window": wname, "metric": metric, "qualified": int(ok4),
                        "T_128": v128["T"], "W_128": v128["W"], "J_128": v128["J"], "F_128": v128["F"],
                        "weight_W_minus_T_128": wt_128, "weight_W_minus_T_sign": gate_sign(wt_96, wt_128, ok4)[1],
                        "weight_F_minus_J_128": fj_128, "weight_F_minus_J_sign": gate_sign(fj_96, fj_128, ok4)[1],
                        "tangent_J_minus_T_128": jt_128, "tangent_J_minus_T_sign": gate_sign(jt_96, jt_128, ok4)[1],
                        "tangent_F_minus_W_128": fw_128, "tangent_F_minus_W_sign": gate_sign(fw_96, fw_128, ok4)[1],
                        "interaction_FJWT_128": inter_128, "interaction_FJWT_sign": gate_sign(inter_96, inter_128, ok4)[1],
                        "total_F_minus_T_128": ft_128,
                        "sign_flip_T_to_F": int(by_dir["T"].get(f"{metric}_sign", 0) != 0 and by_dir["F"].get(f"{metric}_sign", 0) != 0 and by_dir["T"].get(f"{metric}_sign", 0) != by_dir["F"].get(f"{metric}_sign", 0)),
                    })

    df_con = pd.DataFrame(con_rows)
    df_con.to_csv(DATA_DIR / "b_contrasts_4dir.csv", index=False)
    df_fac = pd.DataFrame(fac_rows)
    df_fac.to_csv(DATA_DIR / "b_factorial_decomp.csv", index=False)

    # Positive vs negative tick asymmetries
    asym_rows: List[Dict[str, Any]] = []
    con_idx = df_con.set_index(["id", "window", "direction"])
    for c_id, hist in ((1, "C128"), (3, "N96")):
        for k in (1, 2, 3, 4):
            sid_m = f"j{c_id}_m{k}"
            sid_p = f"j{c_id}_p{k}"
            for wname in PRIMARY_WINDOWS:
                for dname in DIR_NAMES:
                    rm = con_idx.loc[(sid_m, wname, dname)]
                    rp = con_idx.loc[(sid_p, wname, dname)]
                    asym_rows.append({
                        "history": hist, "abs_tick": k, "abs_dM_deg": k / 400.0,
                        "window": wname, "direction": dname,
                        "dq_neg": float(rm["dq_128"]), "dq_pos": float(rp["dq_128"]),
                        "dq_sum_asym": float(rp["dq_128"] + rm["dq_128"]),
                        "drho_neg": float(rm["drho_128"]), "drho_pos": float(rp["drho_128"]),
                        "normG_neg": float(rm["normG_128"]), "normG_pos": float(rp["normG_128"]),
                        "drho_sign_neg": int(rm["drho_sign"]), "drho_sign_pos": int(rp["drho_sign"]),
                        "normG_sign_neg": int(rm["normG_sign"]), "normG_sign_pos": int(rp["normG_sign"]),
                    })
    pd.DataFrame(asym_rows).to_csv(DATA_DIR / "b_asymmetries.csv", index=False)

    # =========================================================================
    # B1: Weight Dependence Root Analysis on 0.5 <= s <= 1.5
    # =========================================================================
    b1_rows: List[Dict[str, Any]] = []
    for sid, st in starts.items():
        n_vec, t_vec, u_vec = st["n"], st["t"], st["u"]
        x_alpha = st["x_alpha"]
        s_beta = st["s_beta"]
        M0_96, M1_96 = cache_M[(sid, "r00", 96000)], cache_M[(sid, "r32", 96000)]
        M0_128, M1_128 = cache_M[(sid, "r00", 128000)], cache_M[(sid, "r32", 128000)]

        for wname in SUMMARY_WINDOWS:
            sl = WINDOWS[wname]
            ok_pair = bool(cache_ok.get((sid, "r00", wname), False) and cache_ok.get((sid, "r32", wname), False))
            for tan_name, d_vec in (("t", t_vec), ("u", u_vec)):
                sc0_96 = weight_scalars(M0_96[sl], d_vec, n_vec)
                sc1_96 = weight_scalars(M1_96[sl], d_vec, n_vec)
                sc0_128 = weight_scalars(M0_128[sl], d_vec, n_vec)
                sc1_128 = weight_scalars(M1_128[sl], d_vec, n_vec)
                for eq_name in ("equal_rho", "equal_G", "rho0_2pct", "rho1_2pct"):
                    res = solve_and_verify_b1_equation(eq_name, sc0_96, sc1_96, sc0_128, sc1_128, x_alpha, s_beta, ok_pair)
                    row = {
                        "id": sid, "history": st["history"], "tick": st["tick"], "dM_deg": st["dM_deg"],
                        "is_held_out": st["is_held_out"], "window": wname, "tangent": tan_name,
                        "qualified_pair": int(ok_pair),
                    }
                    row.update(res)
                    b1_rows.append(row)

    df_b1 = pd.DataFrame(b1_rows)
    df_b1.to_csv(DATA_DIR / "b1_weight_roots.csv", index=False)

    # Save dense B1 curves for plotting key starts (j1_z0, j1_m4, j1_p4, j3_z0, j3_m4, j3_m3, j3_m2, j3_p4)
    curve_rows = []
    s_plot = np.linspace(0.5, 1.5, 201)
    for sid in ("j1_z0", "j1_p4", "j3_z0", "j3_m4", "j3_m3", "j3_m2", "j3_p4"):
        st = starts[sid]
        n_vec, t_vec, u_vec = st["n"], st["t"], st["u"]
        xa = st["x_alpha"]
        for wname in PRIMARY_WINDOWS:
            sl = WINDOWS[wname]
            sc0 = weight_scalars(cache_M[(sid, "r00", 128000)][sl], t_vec, n_vec)
            sc1 = weight_scalars(cache_M[(sid, "r32", 128000)][sl], t_vec, n_vec)
            sc0u = weight_scalars(cache_M[(sid, "r00", 128000)][sl], u_vec, n_vec)
            sc1u = weight_scalars(cache_M[(sid, "r32", 128000)][sl], u_vec, n_vec)
            for sv in s_plot:
                x = float(sv) * xa
                for tn, s0, s1 in (("t", sc0, sc1), ("u", sc0u, sc1u)):
                    r0 = rho_of_x(s0[0], s0[1], s0[2], x)
                    r1 = rho_of_x(s1[0], s1[1], s1[2], x)
                    g0 = G_of_x(s0[0], s0[1], s0[2], s0[4], x)
                    g1 = G_of_x(s1[0], s1[1], s1[2], s1[4], x)
                    curve_rows.append({
                        "id": sid, "window": wname, "tangent": tn, "s": float(sv),
                        "rho0": r0, "rho1": r1, "drho": r1 - r0,
                        "G0": g0, "G1": g1, "normG": (g1 - g0) / (g1 + g0),
                    })
    pd.DataFrame(curve_rows).to_csv(DATA_DIR / "b1_weight_curves_grid.csv", index=False)

    # =========================================================================
    # B2: Frozen Forecast Evaluation vs Measured F Direct Column
    # =========================================================================
    df_fc = pd.read_csv(DATA_DIR / "b2_frozen_forecast.csv")
    eval_rows: List[Dict[str, Any]] = []
    for _, fr in df_fc.iterrows():
        sid = str(fr["id"])
        wname = str(fr["window"])
        obs_F = con_idx.loc[(sid, wname, "F")]
        qual = int(obs_F["qualified"])

        for metric, pred_col, pred_sg_col, base_sg_col, obs_col, obs_sg_col, obs_res_col in (
            ("drho", "pred_drho_128", "pred_drho_sign", "baseline_drho_sign", "drho_128", "drho_sign", "drho_resolved"),
            ("normG", "pred_normG_128", "pred_normG_sign", "baseline_normG_sign", "normG_128", "normG_sign", "normG_resolved"),
        ):
            p_val = float(fr[pred_col])
            p_sg = int(fr[pred_sg_col])
            b_sg = int(fr[base_sg_col])
            o_val = float(obs_F[obs_col])
            o_sg = int(obs_F[obs_sg_col])
            o_res = int(obs_F[obs_res_col])

            def score_one(pred_s: int) -> str:
                if not qual:
                    return "censored"
                if pred_s == 0 or o_res == 0 or o_sg == 0:
                    return "unresolved"
                return "hit" if pred_s == o_sg else "reversal"

            eval_rows.append({
                "id": sid, "history": str(fr["history"]), "tick": int(fr["tick"]), "dM_deg": float(fr["dM_deg"]),
                "is_held_out": int(fr["is_held_out"]), "window": wname, "is_primary": int(fr["is_primary"]),
                "metric": metric, "s_beta": float(fr["s_beta"]),
                "pred_val_128": p_val, "pred_sign": p_sg,
                "baseline_sign": b_sg,
                "obs_F_val_128": o_val, "obs_F_sign": o_sg, "obs_F_resolved": o_res,
                "abs_err": abs(o_val - p_val),
                "signed_err": o_val - p_val,
                "forecast_outcome": score_one(p_sg),
                "baseline_outcome": score_one(b_sg),
            })

    df_eval = pd.DataFrame(eval_rows)
    df_eval.to_csv(DATA_DIR / "b2_forecast_eval.csv", index=False)

    # Aggregate B2 scorecards strictly separating held_out (6/hist) vs known controls (3/hist)
    score_rows = []
    for cohort_name, ho_flag in (("held_out_6", 1), ("known_controls_3", 0)):
        for hist in ("C128", "N96"):
            for wname in SUMMARY_WINDOWS:
                for metric in ("drho", "normG"):
                    sub = df_eval[
                        (df_eval["is_held_out"] == ho_flag)
                        & (df_eval["history"] == hist)
                        & (df_eval["window"] == wname)
                        & (df_eval["metric"] == metric)
                    ]
                    score_rows.append({
                        "cohort": cohort_name, "history": hist, "window": wname,
                        "is_primary": int(wname in PRIMARY_WINDOWS), "metric": metric,
                        "n_cases": int(len(sub)),
                        "forecast_hits": int((sub["forecast_outcome"] == "hit").sum()),
                        "forecast_reversals": int((sub["forecast_outcome"] == "reversal").sum()),
                        "forecast_unresolved": int((sub["forecast_outcome"] == "unresolved").sum()),
                        "forecast_censored": int((sub["forecast_outcome"] == "censored").sum()),
                        "baseline_hits": int((sub["baseline_outcome"] == "hit").sum()),
                        "baseline_reversals": int((sub["baseline_outcome"] == "reversal").sum()),
                        "baseline_unresolved": int((sub["baseline_outcome"] == "unresolved").sum()),
                        "mae": float(sub["abs_err"].mean()),
                        "max_abs_err": float(sub["abs_err"].max()),
                    })
    df_scores = pd.DataFrame(score_rows)
    df_scores.to_csv(DATA_DIR / "b2_forecast_scores.csv", index=False)

    # Consolidated summary JSON
    max_col_rel_all = float(df_obs["col_rel"].max())
    max_grid_rel_all = float(df_obs["pair_grid_D_rel"].max())
    all_72_qual = int((df_obs["pair_qualified"] == 1).all())

    b_summary = {
        "timestamp_perth": perth_now(),
        "wall_sec": round(time.monotonic() - t0, 3),
        "total_runs": 72,
        "all_obs_qualified": bool(all_72_qual),
        "max_col_rel_4dirs": max_col_rel_all,
        "max_grid_D_rel_4dirs": max_grid_rel_all,
        "b1_root_status_counts_primary": df_b1[df_b1["window"].isin(PRIMARY_WINDOWS)]["status"].value_counts().to_dict(),
        "b1_max_sub_residual": float(df_b1["max_sub_residual"].max()),
        "b1_max_analytic_vs_brentq": float(df_b1["max_analytic_vs_brentq"].max()),
        "b2_held_out_primary_scores": df_scores[(df_scores["cohort"] == "held_out_6") & (df_scores["is_primary"] == 1)].to_dict(orient="records"),
    }
    (DATA_DIR / "b_summary.json").write_text(json.dumps(b_summary, indent=2) + "\n", encoding="utf-8")
    (LOG_DIR / "part_B_analysis.log").write_text(f"[{perth_now()}] Part B analysis completed in {b_summary['wall_sec']} s\n", encoding="utf-8")
    print(json.dumps(b_summary, indent=2))


if __name__ == "__main__":
    main()
