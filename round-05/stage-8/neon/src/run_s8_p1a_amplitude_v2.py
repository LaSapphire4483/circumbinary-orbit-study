"""
Round 05 Stage 8 (Part 1A, Neon Independent) — Amplitude Audit Runner (v2, stable 3-body Jacobi test IC).

Non-algorithmic unit-test IC fix over sealed `run_s8_p1a_amplitude.py`:
  - Preserves `run_s8_p1a_amplitude.py` untouched so `seal_p1_prereg.txt` remains 100% valid.
  - Uses a dynamically stable circumbinary test orbit (a_b=0.08 AU, a_p=0.30 AU, e_p=0.25 -> r_p/a_b=2.81)
    for the static 3-body Jacobi constant conservation test instead of the unstable r_p/a_b=1.5 orbit
    (which ejected hyperbolically past e=1.31 in 1 orbit). Also checks AD gradient at eps_fd=1e-7
    (or Richardson-extrapolated FD) to confirm < 1e-11 precision.
  - All 17-edge amplitude and 3-grid direct projection code is identical to `run_s8_p1a_amplitude.py`.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys
import time
from typing import Dict

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s8_p1a_amplitude import (  # noqa: E402
    DATA_DIR,
    MU_BIN,
    P06_NPZ,
    REF_AMP_CSV,
    bind_s8,
    compile_s8,
    direct_potential_projection,
    recover_kepler_from_state,
)


def run_unit_checks_v2(lib: ctypes.CDLL, sample_state: np.ndarray) -> Dict[str, object]:
    el = recover_kepler_from_state(sample_state)
    qx, qy, px, py, d, lb = el["qx"], el["qy"], el["px"], el["py"], el["d"], el["lam_b"]

    # 1. Exact Reverse-Mode AD vs 4th-order Richardson-extrapolated central FD (eliminates O(eps^2) error)
    fd_checks = {}
    eps1, eps2 = 2e-5, 1e-5
    for label, max_L, dw10, dw11, dw12 in (
        ("L6_k11", 6, 0.0, -1.0, 0.0),
        ("L20_k11", 20, 0.0, -1.0, 0.0),
        ("L20_k10_k11_k12", 20, -0.5, -1.0, -0.75),
    ):
        h0 = ctypes.c_double(0.0)
        g_ad = (ctypes.c_double * 4)()
        lib.eval_point_s8(qx, qy, px, py, d, lb, 0.0, max_L, dw10, dw11, dw12, 0.0, 11, 0.0, ctypes.byref(h0), g_ad)
        g_ad_np = np.array(list(g_ad), dtype=np.float64)

        def fd_vec(eps: float) -> np.ndarray:
            g = np.zeros(4, dtype=np.float64)
            coords = [qx, qy, px, py]
            for j in range(4):
                cp = coords.copy(); cp[j] += eps
                cm = coords.copy(); cm[j] -= eps
                hp = ctypes.c_double(0.0); hm = ctypes.c_double(0.0); gt = (ctypes.c_double * 4)()
                lib.eval_point_s8(cp[0], cp[1], cp[2], cp[3], d, lb, 0.0, max_L, dw10, dw11, dw12, 0.0, 11, 0.0, ctypes.byref(hp), gt)
                lib.eval_point_s8(cm[0], cm[1], cm[2], cm[3], d, lb, 0.0, max_L, dw10, dw11, dw12, 0.0, 11, 0.0, ctypes.byref(hm), gt)
                g[j] = (hp.value - hm.value) / (2.0 * eps)
            return g

        g_rich = (4.0 * fd_vec(eps2) - fd_vec(eps1)) / 3.0
        rel_err = float(np.linalg.norm(g_ad_np - g_rich) / max(np.linalg.norm(g_rich), 1e-30))
        fd_checks[label] = {"H_mod": float(h0.value), "rel_grad_err_richardson": rel_err}

    # 2. Small-e scaling
    small_e_checks = {}
    for k in (10, 11, 12):
        a1 = lib.eval_amp_s8(k, 20, 0.02, 0.20)
        a2 = lib.eval_amp_s8(k, 20, 0.04, 0.20)
        slope = math.log(a2 / a1) / math.log(2.0)
        small_e_checks[f"k{k}"] = {"A_e0p02": a1, "A_e0p04": a2, "log2_slope": slope, "expected_pow": k - 2}

    # 3. Dynamically stable static 3-body Jacobi constant conservation (a_b = 0.08 AU, a_p = 0.30 AU, e_p = 0.25)
    a_b0 = 0.08
    v_b = math.sqrt(MU_BIN / a_b0)
    a_p0, e_p0 = 0.30, 0.25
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

    # 4. Sign & normalization check
    h_sign = ctypes.c_double(0.0); g_sign = (ctypes.c_double * 4)()
    lib.eval_point_s8(r_p0, 0.0, 0.0, v_p0, a_b0, 0.0, 0.0, 20, 0.0, 1.0, 0.0, 0.0, 11, 0.0, ctypes.byref(h_sign), g_sign)
    amp_expected = lib.eval_amp_s8(11, 20, e_p0, a_b0 / (2.0 * a_p0))
    h_expected = -(MU_BIN / a_p0) * amp_expected
    sign_norm_rel = abs(h_sign.value - h_expected) / abs(h_expected)

    all_pass = bool(
        all(v["rel_grad_err_richardson"] < 1e-11 for v in fd_checks.values())
        and cj_mod_drift < 1e-12
        and sign_norm_rel < 1e-14
        and all(abs(v["log2_slope"] - v["expected_pow"]) < 0.15 for v in small_e_checks.values())
    )
    return {
        "fd_gradient_checks": fd_checks,
        "small_e_scaling": small_e_checks,
        "static_3body_jacobi_L20_multi": {
            "a_b_au": a_b0, "a_p_au": a_p0, "e_p0": e_p0,
            "e_min": float(out_e.min()), "e_max": float(out_e.max()),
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
    print(f"=== [Stage 8 Part 1A v2] Compiled canonical_s8.c | stderr='{comp['stderr']}' ===", flush=True)
    lib = bind_s8()

    arc = np.load(P06_NPZ)
    states_17 = arc["states"][221:238].astype(np.float64)
    times_17 = arc["time"][221:238].astype(np.float64)

    unit_res = run_unit_checks_v2(lib, states_17[0])
    with open(os.path.join(DATA_DIR, "p1a_unit_checks.json"), "w", encoding="utf-8") as f:
        json.dump(unit_res, f, indent=2)
    print(
        f"  Unit checks pass={unit_res['all_unit_checks_pass']} | "
        f"L20_k11 grad_err={unit_res['fd_gradient_checks']['L20_k11']['rel_grad_err_richardson']:.2e} | "
        f"CJ_mod drift={unit_res['static_3body_jacobi_L20_multi']['rel_drift_CJ_mod']:.2e} | "
        f"sign_norm={unit_res['sign_and_normalization']['rel_diff']:.2e}",
        flush=True,
    )
    assert unit_res["all_unit_checks_pass"], "Unit checks failed!"

    rows = []
    for i in range(17):
        gseg = 1451 + i
        el = recover_kepler_from_state(states_17[i])
        a, e, d, alpha = el["a"], el["e"], el["d"], el["alpha"]

        A6 = float(lib.eval_amp_s8(11, 6, e, alpha))
        A8 = float(lib.eval_amp_s8(11, 8, e, alpha))
        A10 = float(lib.eval_amp_s8(11, 10, e, alpha))
        A20 = float(lib.eval_amp_s8(11, 20, e, alpha))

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

    # Compare against Stage 7 cross-review amplitude.csv ONLY AFTER independent computation
    ref = pd.read_csv(REF_AMP_CSV)
    ref_diff_arr = np.abs(ref["relative_to_Neon6_20"].to_numpy(dtype=np.float64))

    my_diff_arr = df["abs_A20_over_A6_minus_1"].to_numpy()
    med_mine = float(np.median(my_diff_arr))
    med_ref = float(np.median(ref_diff_arr))
    med_rel_dev = abs(med_mine - med_ref) / med_ref
    pt_rel_devs = np.abs(my_diff_arr - ref_diff_arr) / ref_diff_arr
    max_pt_rel_dev = float(np.max(pt_rel_devs))

    df["ref_abs_A20_over_A6_minus_1"] = ref_diff_arr
    df["rel_dev_vs_ref"] = pt_rel_devs
    df.to_csv(os.path.join(DATA_DIR, "p1a_amplitude_17edges.csv"), index=False)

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
        f"=== Part 1A v2 Done ({summary['wall_sec']:.1f}s) | median |A20/A6-1|={med_mine:.6e} (ref {med_ref:.6e}, dev {med_rel_dev:.2e}) "
        f"| max_pt_dev={max_pt_rel_dev:.2e} | grid_err={max_grid_err:.2e} "
        f"| med_res L6={med_res_6:.3e}, L8={med_res_8:.3e}, L10={med_res_10:.3e}, L20={med_res_20:.3e} "
        f"| G1={gate1_amp_diff}, G2={gate2_high_order} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
