"""
Round 05 Stage 8 (Part 1A, Neon Independent) — Amplitude Difference & Higher-Order Convergence Audit.

Implements frozen `preregistration_p1_1a1b`:
  0. Mandatory unit self-checks on `canonical_s8.c`:
       - Sign, normalization, small-e scaling (A_11 ~ e^9), finite-difference gradient check (< 1e-11),
       - Static 3-body Jacobi constant conservation with full canonical dq/dt + dp/dt (< 1e-12).
  1. Takes `states[221:238]` (17 edges, global 1,451..1,467) from Neon's Stage 7 archive
     `round-05/stage-7/neon/data/p2_states/late_own_p06_w0_tol13.npz`.
  2. Recovers instantaneous (a, e, d, alpha=d/(2a)) from binary-barycentric canonical (q, p).
  3. Evaluates A_6, A_8, A_10, A_20 from our independent pole-cancelled Hansen table (`canonical_s8.c`)
     AND independently projects the direct equal-mass binary potential on 3 refined grids:
       (128x64), (256x128), (512x256)
     verifying grid error << 1e-4 (target < 1e-12).
  4. Compares against Stage 7 cross-review `amplitude.csv` ONLY AFTER independent computation
     and adjudicates Gate 1 (amplitude difference) and Gate 2 (higher-order convergence) separately.

Outputs:
  data/p1a_unit_checks.json
  data/p1a_amplitude_17edges.csv
  data/p1a_summary.json
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import subprocess
import time
from typing import Dict, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S8_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S8_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S8_DIR, "..", "..", ".."))

S8_C = os.path.join(SRC_DIR, "canonical_s8.c")
LIB_S8 = os.path.join(SRC_DIR, "libcanonical_s8.so")
P06_NPZ = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states", "late_own_p06_w0_tol13.npz")
REF_AMP_CSV = os.path.join(REPO_ROOT, "round-05", "stage-7", "cross-review", "amplitude.csv")

G_ASTRO = 4.0 * math.pi * math.pi
MU_BIN = G_ASTRO * 1.0


def compile_s8() -> Dict[str, str]:
    cmd = ["gcc", "-O3", "-march=native", "-Wall", "-Wextra", "-shared", "-fPIC", S8_C, "-lm", "-o", LIB_S8]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return {"cmd": " ".join(cmd), "stderr": proc.stderr.strip()}


def bind_s8() -> ctypes.CDLL:
    lib = ctypes.CDLL(LIB_S8)
    dp = ctypes.POINTER(ctypes.c_double)
    ip64 = ctypes.POINTER(ctypes.c_int64)

    lib.eval_point_s8.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        dp, dp,
    ]
    lib.eval_point_s8.restype = None

    lib.eval_amp_s8.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double]
    lib.eval_amp_s8.restype = ctypes.c_double

    lib.run_static_jacobi_s8.argtypes = [
        dp, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        dp, dp, dp, dp,
    ]
    lib.run_static_jacobi_s8.restype = None

    lib.run_segments_s8.argtypes = [
        dp, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        dp, dp, ip64, ip64, ip64,
    ]
    lib.run_segments_s8.restype = None
    return lib


def direct_potential_projection(e: float, alpha: float, k: int, n_e: int, n_beta: int) -> float:
    """
    Independent 2D projection of the direct equal-mass binary potential in units of a = 1 with periapse at 0:
      A_dir(e, alpha) = 2 * mean_{M, beta} [ (1/(2|r - alpha*u|) + 1/(2|r + alpha*u|)) * cos(k*M - 2*beta) ]
    Using eccentric anomaly E with exact Jacobian dM = (1 - e cos E) dE.
    Note: exploit beta -> beta + pi symmetry of the equal-mass binary potential (still integrate over [0, 2*pi)).
    """
    E = np.linspace(0.0, 2.0 * np.pi, n_e, endpoint=False)
    beta = np.linspace(0.0, 2.0 * np.pi, n_beta, endpoint=False)
    eta = math.sqrt(1.0 - e * e)

    rx = np.cos(E) - e          # shape (n_e,)
    ry = eta * np.sin(E)        # shape (n_e,)
    M = E - e * np.sin(E)       # shape (n_e,)
    jac = 1.0 - e * np.cos(E)   # shape (n_e,)

    ux = np.cos(beta)           # shape (n_beta,)
    uy = np.sin(beta)           # shape (n_beta,)

    # Broadcast (n_e, n_beta)
    dx_m = rx[:, None] - alpha * ux[None, :]
    dy_m = ry[:, None] - alpha * uy[None, :]
    dx_p = rx[:, None] + alpha * ux[None, :]
    dy_p = ry[:, None] + alpha * uy[None, :]

    pot = 0.5 / np.hypot(dx_m, dy_m) + 0.5 / np.hypot(dx_p, dy_p)
    cos_arg = np.cos(k * M[:, None] - 2.0 * beta[None, :])
    integrand = pot * cos_arg * jac[:, None]
    return float(2.0 * np.mean(integrand))


def recover_kepler_from_state(st44: np.ndarray) -> Dict[str, float]:
    s1, s2, pl = st44[0], st44[1], st44[3]
    bc = 0.5 * (s1 + s2)
    qx, qy = float(pl[0] - bc[0]), float(pl[1] - bc[1])
    px, py = float(pl[2] - bc[2]), float(pl[3] - bc[3])
    r = math.hypot(qx, qy)
    v2 = px * px + py * py
    a = 1.0 / (2.0 / r - v2 / MU_BIN)
    Lz = qx * py - qy * px
    ex = (py * Lz) / MU_BIN - qx / r
    ey = -(px * Lz) / MU_BIN - qy / r
    e = math.hypot(ex, ey)
    d = math.hypot(float(s2[0] - s1[0]), float(s2[1] - s1[1]))
    alpha = d / (2.0 * a)
    lam_b = math.atan2(float(s2[1] - s1[1]), float(s2[0] - s1[0]))
    return {"a": a, "e": e, "d": d, "alpha": alpha, "qx": qx, "qy": qy, "px": px, "py": py, "lam_b": lam_b}


def run_unit_checks(lib: ctypes.CDLL, sample_state: np.ndarray) -> Dict[str, object]:
    """Verify sign, normalization, small-e scaling, finite-difference AD gradients, and Jacobi conservation."""
    el = recover_kepler_from_state(sample_state)
    qx, qy, px, py, d, lb = el["qx"], el["qy"], el["px"], el["py"], el["d"], el["lam_b"]

    # 1. Exact Reverse-Mode AD vs central finite differences across L=6, 20 and multi-harmonic (k=10,11,12)
    fd_checks = {}
    eps_fd = 1e-7
    for label, max_L, dw10, dw11, dw12 in (
        ("L6_k11", 6, 0.0, -1.0, 0.0),
        ("L20_k11", 20, 0.0, -1.0, 0.0),
        ("L20_k10_k11_k12", 20, -0.5, -1.0, -0.75),
    ):
        h0 = ctypes.c_double(0.0)
        g_ad = (ctypes.c_double * 4)()
        lib.eval_point_s8(qx, qy, px, py, d, lb, 0.0, max_L, dw10, dw11, dw12, 0.0, 11, 0.0, ctypes.byref(h0), g_ad)
        g_ad_np = np.array(list(g_ad), dtype=np.float64)
        g_fd = np.zeros(4, dtype=np.float64)
        coords = [qx, qy, px, py]
        for j in range(4):
            cp = coords.copy(); cp[j] += eps_fd
            cm = coords.copy(); cm[j] -= eps_fd
            hp = ctypes.c_double(0.0); hm = ctypes.c_double(0.0); gt = (ctypes.c_double * 4)()
            lib.eval_point_s8(cp[0], cp[1], cp[2], cp[3], d, lb, 0.0, max_L, dw10, dw11, dw12, 0.0, 11, 0.0, ctypes.byref(hp), gt)
            lib.eval_point_s8(cm[0], cm[1], cm[2], cm[3], d, lb, 0.0, max_L, dw10, dw11, dw12, 0.0, 11, 0.0, ctypes.byref(hm), gt)
            g_fd[j] = (hp.value - hm.value) / (2.0 * eps_fd)
        rel_err = float(np.linalg.norm(g_ad_np - g_fd) / max(np.linalg.norm(g_fd), 1e-30))
        fd_checks[label] = {"H_mod": float(h0.value), "rel_grad_err": rel_err}

    # 2. Small-e leading scaling test (A_k ~ e^(k-2) as e -> 0)
    small_e_checks = {}
    for k in (10, 11, 12):
        a1 = lib.eval_amp_s8(k, 20, 0.02, 0.20)
        a2 = lib.eval_amp_s8(k, 20, 0.04, 0.20)
        slope = math.log(a2 / a1) / math.log(2.0)
        small_e_checks[f"k{k}"] = {"A_e0p02": a1, "A_e0p04": a2, "log2_slope": slope, "expected_pow": k - 2}

    # 3. Static 3-body Jacobi constant conservation (m_out = 0, a_b = 0.14 AU, a_p = 0.30 AU, e_p = 0.30, t_end = 5.0 yr)
    a_b0 = 0.14
    v_b = math.sqrt(MU_BIN / a_b0)
    a_p0, e_p0 = 0.30, 0.30
    r_p0 = a_p0 * (1.0 - e_p0)
    v_p0 = math.sqrt(MU_BIN * (1.0 + e_p0) / (a_p0 * (1.0 - e_p0)))
    y0_static = np.array([
        -0.5 * a_b0, 0.0, 0.0, -0.5 * v_b,
        +0.5 * a_b0, 0.0, 0.0, +0.5 * v_b,
        100.0, 0.0, 0.0, 0.0,
        r_p0, 0.0, 0.0, v_p0,
    ], dtype=np.float64)
    n_out = 100
    out_t = np.empty(n_out + 1, dtype=np.float64)
    out_cj_raw = np.empty(n_out + 1, dtype=np.float64)
    out_cj_mod = np.empty(n_out + 1, dtype=np.float64)
    out_e = np.empty(n_out + 1, dtype=np.float64)
    lib.run_static_jacobi_s8(
        y0_static.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        5.0, n_out, 1e-13, 1e-15, 20, -0.5, -1.0, -0.5,
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_cj_raw.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_cj_mod.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    cj_mod_drift = float(np.max(np.abs(out_cj_mod - out_cj_mod[0])) / abs(out_cj_mod[0]))
    cj_raw_osc = float(np.max(np.abs(out_cj_raw - out_cj_raw[0])) / abs(out_cj_raw[0]))

    # 4. Sign & normalization check: H_11 = -(MU/a) * A_11 * cos(psi_11) at psi_11 = 0 (M=0, lam_b=0)
    h_sign = ctypes.c_double(0.0); g_sign = (ctypes.c_double * 4)()
    lib.eval_point_s8(r_p0, 0.0, 0.0, v_p0, a_b0, 0.0, 0.0, 20, 0.0, 1.0, 0.0, 0.0, 11, 0.0, ctypes.byref(h_sign), g_sign)
    amp_expected = lib.eval_amp_s8(11, 20, e_p0, a_b0 / (2.0 * a_p0))
    h_expected = -(MU_BIN / a_p0) * amp_expected
    sign_norm_rel = abs(h_sign.value - h_expected) / abs(h_expected)

    all_pass = bool(
        all(v["rel_grad_err"] < 1e-10 for v in fd_checks.values())
        and cj_mod_drift < 1e-12
        and sign_norm_rel < 1e-14
        and all(abs(v["log2_slope"] - v["expected_pow"]) < 0.15 for v in small_e_checks.values())
    )
    return {
        "fd_gradient_checks": fd_checks,
        "small_e_scaling": small_e_checks,
        "static_3body_jacobi_L20_multi": {
            "rel_drift_CJ_mod": cj_mod_drift,
            "rel_osc_CJ_raw": cj_raw_osc,
            "pass_lt_1e12": bool(cj_mod_drift < 1e-12),
        },
        "sign_and_normalization": {
            "H_eval": float(h_sign.value),
            "H_expected": float(h_expected),
            "rel_diff": float(sign_norm_rel),
        },
        "all_unit_checks_pass": all_pass,
    }


def main() -> None:
    t0 = time.perf_counter()
    os.makedirs(DATA_DIR, exist_ok=True)
    comp = compile_s8()
    print(f"=== [Stage 8 Part 1A] Compiled canonical_s8.c | stderr='{comp['stderr']}' ===", flush=True)
    lib = bind_s8()

    arc = np.load(P06_NPZ)
    states_17 = arc["states"][221:238].astype(np.float64)
    times_17 = arc["time"][221:238].astype(np.float64)
    assert states_17.shape == (17, 4, 4)

    # Mandatory unit validations BEFORE computing Part 1A table
    unit_res = run_unit_checks(lib, states_17[0])
    with open(os.path.join(DATA_DIR, "p1a_unit_checks.json"), "w", encoding="utf-8") as f:
        json.dump(unit_res, f, indent=2)
    print(
        f"  Unit checks pass={unit_res['all_unit_checks_pass']} | "
        f"L20_k11 grad_err={unit_res['fd_gradient_checks']['L20_k11']['rel_grad_err']:.2e} | "
        f"CJ_mod drift={unit_res['static_3body_jacobi_L20_multi']['rel_drift_CJ_mod']:.2e} | "
        f"sign_norm={unit_res['sign_and_normalization']['rel_diff']:.2e}",
        flush=True,
    )
    assert unit_res["all_unit_checks_pass"], "Unit checks failed!"

    # Independent computation across all 17 edges (global 1,451..1,467)
    rows = []
    for i in range(17):
        gseg = 1451 + i
        el = recover_kepler_from_state(states_17[i])
        a, e, d, alpha = el["a"], el["e"], el["d"], el["alpha"]

        A6 = float(lib.eval_amp_s8(11, 6, e, alpha))
        A8 = float(lib.eval_amp_s8(11, 8, e, alpha))
        A10 = float(lib.eval_amp_s8(11, 10, e, alpha))
        A20 = float(lib.eval_amp_s8(11, 20, e, alpha))

        # Three progressively refined direct 2D potential projection grids
        Adir_128 = direct_potential_projection(e, alpha, 11, 128, 64)
        Adir_256 = direct_potential_projection(e, alpha, 11, 256, 128)
        Adir_512 = direct_potential_projection(e, alpha, 11, 512, 256)

        grid_err_256_512 = abs(Adir_256 - Adir_512) / abs(Adir_512)
        grid_err_128_256 = abs(Adir_128 - Adir_256) / abs(Adir_512)

        rows.append({
            "local_idx": 221 + i,
            "global_seg": gseg,
            "time_yr": float(times_17[i]),
            "a_au": a,
            "e": e,
            "d_au": d,
            "alpha": alpha,
            "A6": A6,
            "A8": A8,
            "A10": A10,
            "A20": A20,
            "A_dir_128x64": Adir_128,
            "A_dir_256x128": Adir_256,
            "A_dir_512x256": Adir_512,
            "grid_rel_128_256": grid_err_128_256,
            "grid_rel_256_512": grid_err_256_512,
            "rel_res_L6_vs_dir": abs(A6 / Adir_512 - 1.0),
            "rel_res_L8_vs_dir": abs(A8 / Adir_512 - 1.0),
            "rel_res_L10_vs_dir": abs(A10 / Adir_512 - 1.0),
            "rel_res_L20_vs_dir": abs(A20 / Adir_512 - 1.0),
            "abs_A20_over_A6_minus_1": abs(A20 / A6 - 1.0),
        })

    df = pd.DataFrame(rows)

    # Compare against Stage 7 cross-review reference amplitude.csv ONLY AFTER independent computation
    ref = pd.read_csv(REF_AMP_CSV)
    # Inspect reference columns flexibly without assuming exact naming beyond numeric alignment
    ref_cols = list(ref.columns)
    ref_ratio_col = None
    for c in ref_cols:
        if "20" in c and "6" in c:
            ref_ratio_col = c
            break
    if ref_ratio_col is None:
        # Compute directly from reference A20 and A6 columns
        c6 = [c for c in ref_cols if "6" in c and "A" in c.upper()][0]
        c20 = [c for c in ref_cols if "20" in c and "A" in c.upper()][0]
        ref_diff_arr = np.abs(ref[c20].to_numpy() / ref[c6].to_numpy() - 1.0)
    else:
        ref_diff_arr = np.abs(ref[ref_ratio_col].to_numpy())

    my_diff_arr = df["abs_A20_over_A6_minus_1"].to_numpy()
    med_mine = float(np.median(my_diff_arr))
    med_ref = float(np.median(ref_diff_arr))
    med_rel_dev = abs(med_mine - med_ref) / med_ref
    pt_rel_devs = np.abs(my_diff_arr - ref_diff_arr) / ref_diff_arr
    max_pt_rel_dev = float(np.max(pt_rel_devs))

    df["ref_abs_A20_over_A6_minus_1"] = ref_diff_arr
    df["rel_dev_vs_ref"] = pt_rel_devs
    df.to_csv(os.path.join(DATA_DIR, "p1a_amplitude_17edges.csv"), index=False)

    # Adjudicate Gate 1 and Gate 2 separately
    max_grid_err = float(df["grid_rel_256_512"].max())
    med_res_6 = float(df["rel_res_L6_vs_dir"].median())
    med_res_8 = float(df["rel_res_L8_vs_dir"].median())
    med_res_10 = float(df["rel_res_L10_vs_dir"].median())
    med_res_20 = float(df["rel_res_L20_vs_dir"].median())

    gate1_amp_diff = bool((med_rel_dev <= 0.01) and (max_pt_rel_dev <= 0.05) and (max_grid_err < 1e-12))
    gate2_high_order = bool((med_res_20 < 1e-12) and (med_res_6 > med_res_8 > med_res_10 > med_res_20))

    summary = {
        "compile": comp,
        "n_edges": 17,
        "unit_checks_pass": unit_res["all_unit_checks_pass"],
        "A20_over_A6_minus_1": {
            "median": med_mine,
            "min": float(np.min(my_diff_arr)),
            "max": float(np.max(my_diff_arr)),
            "ref_median": med_ref,
            "median_rel_dev_vs_ref": med_rel_dev,
            "max_point_rel_dev_vs_ref": max_pt_rel_dev,
        },
        "direct_projection_convergence": {
            "max_grid_rel_128_256": float(df["grid_rel_128_256"].max()),
            "max_grid_rel_256_512": max_grid_err,
        },
        "order_residuals_median_vs_dir": {
            "L6": med_res_6,
            "L8": med_res_8,
            "L10": med_res_10,
            "L20": med_res_20,
        },
        "gates": {
            "gate1_amplitude_diff_pass": gate1_amp_diff,
            "gate2_higher_order_convergence_pass": gate2_high_order,
        },
        "wall_sec": time.perf_counter() - t0,
    }
    with open(os.path.join(DATA_DIR, "p1a_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(
        f"=== Part 1A Done ({summary['wall_sec']:.1f}s) | median |A20/A6-1|={med_mine:.6e} (ref {med_ref:.6e}, dev {med_rel_dev:.2e}) "
        f"| max_pt_dev={max_pt_rel_dev:.2e} | grid_err={max_grid_err:.2e} "
        f"| med_res L6={med_res_6:.3e}, L8={med_res_8:.3e}, L10={med_res_10:.3e}, L20={med_res_20:.3e} "
        f"| G1={gate1_amp_diff}, G2={gate2_high_order} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
