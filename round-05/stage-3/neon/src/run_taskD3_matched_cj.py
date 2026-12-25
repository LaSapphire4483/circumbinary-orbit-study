"""
Round 05 Stage 3 (Neon Independent) — Task D.3 Addendum (Bugfix for quadratic root sign):
  In run_taskD_11to2.py (sealed), vy_from_cj used the '+' root (n_b*x + sqrt(disc) ~ 111 AU/yr,
  unbound), causing 24/24 disruptions. For a circumbinary planet orbiting slower than the inner
  binary (v_y ~ 13 AU/yr < n_b*x ~ 62 AU/yr), the physical root of
    v_y^2 - 2*n_b*x*v_y + (v_x^2 + C_J - 2*Phi) = 0
  is the '-' root: v_y = n_b*x - sqrt((n_b*x)^2 + 2*Phi - v_x^2 - C_J).
  This standalone script leaves sealed run_taskD_11to2.py untouched and runs the exact
  matched-C_J static 4-phase control across all 3 radii at e=0.175, 0.20.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S3_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S3_DATA = os.path.join(S3_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S3_DIR, "..", "..", ".."))
S2_SRC = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "src")
S2_DATA = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data")

if S2_SRC not in sys.path:
    sys.path.insert(0, S2_SRC)

from common_r5s2 import G_ASTRO, _measure_short_period_mean_state  # noqa: E402
from run_i2_mechanism import (  # noqa: E402
    A_P_I2,
    W_BIN_I2_QUAD,
    analyze_window_observables,
    integrate_cr3bp_fixed_ab,
)


def _solve_exact_cj_minus_root(job: Tuple) -> Dict[str, object]:
    rad_label, a_b, e_target, lam_b0, cj_ref, x_seed, vx_seed = job
    m1 = m2 = 0.5
    n_b = math.sqrt(G_ASTRO * 1.0 / (a_b**3))
    x1 = -0.5 * a_b * math.cos(math.radians(lam_b0))
    y1 = -0.5 * a_b * math.sin(math.radians(lam_b0))
    x2 = +0.5 * a_b * math.cos(math.radians(lam_b0))
    y2 = +0.5 * a_b * math.sin(math.radians(lam_b0))

    def vy_from_cj(x: float, vx: float) -> float:
        r1 = math.hypot(x - x1, -y1)
        r2 = math.hypot(x - x2, -y2)
        phi2 = 2.0 * G_ASTRO * (m1 / r1 + m2 / r2)
        disc = (n_b * x) ** 2 + phi2 - vx * vx - cj_ref
        if disc <= 0.0:
            return float("nan")
        # Physical circumbinary planet root: v_y < n_b * x
        return n_b * x - math.sqrt(disc)

    u = np.array([x_seed, vx_seed], dtype=float)
    eps_u = np.array([1e-4 * A_P_I2, 1e-4 * 13.0])

    def eval_2d(uv: np.ndarray) -> Tuple[np.ndarray, float, bool]:
        vy = vy_from_cj(float(uv[0]), float(uv[1]))
        if (not math.isfinite(vy)) or vy <= 0.0:
            return np.array([1.0, 1.0]), float("nan"), True
        st = _measure_short_period_mean_state(
            a_b=a_b,
            r0=np.array([uv[0], 0.0, 0.0]),
            v0=np.array([uv[1], vy, 0.0]),
            lambda_b0_deg=lam_b0,
            n_bin_orbits=50,
            whfast_dt=1.25e-4,
        )
        return np.array([st["ex_free"] - e_target, st["ey_free"]]), vy, False

    res, vy, bad = eval_2d(u)
    conv = False
    for _ in range(8):
        if (not bad) and math.hypot(res[0], res[1]) < 5e-5:
            conv = True
            break
        J = np.zeros((2, 2))
        ok_j = True
        for j in range(2):
            du = np.zeros(2)
            du[j] = eps_u[j]
            rp, _, bp = eval_2d(u + du)
            if bp:
                ok_j = False
                break
            J[:, j] = (rp - res) / eps_u[j]
        if not ok_j:
            break
        try:
            step = -np.linalg.solve(J, res)
        except np.linalg.LinAlgError:
            break
        alpha = 1.0
        cur_n = math.hypot(res[0], res[1])
        imp = False
        for _ls in range(6):
            cand = u + alpha * step
            cr, cvy, cb = eval_2d(cand)
            if (not cb) and math.hypot(cr[0], cr[1]) < cur_n:
                u, res, vy, bad = cand, cr, cvy, cb
                imp = True
                break
            alpha *= 0.5
        if not imp:
            break

    if (not bad) and math.hypot(res[0], res[1]) < 5e-5:
        conv = True

    tr = integrate_cr3bp_fixed_ab(
        a_b=a_b,
        x0=float(u[0]),
        y0=0.0,
        vx0=float(u[1]),
        vy0=float(vy),
        lambda_b0_deg=lam_b0,
        t_span=288.0,
        dt_samp=0.04,
        integrator="ias15",
        ias15_eps=1e-9,
    )
    obs = analyze_window_observables(tr, a_b, 288.0, W_BIN_I2_QUAD) if not tr["disrupted"] else {"valid": False}
    return {
        "radius_label": rad_label,
        "a_b": a_b,
        "e_target": e_target,
        "lambda_b0_deg": lam_b0,
        "C_J_target": cj_ref,
        "C_J_actual": float(obs.get("C_J_0", float("nan"))),
        "abs_dC_J": abs(float(obs.get("C_J_0", float("nan"))) - cj_ref),
        "converged_2d": bool(conv),
        "res_e_short50": float(math.hypot(res[0], res[1])) if not bad else float("nan"),
        "a_g_288yr": float(obs.get("a_g", float("nan"))),
        "R_g_288yr": float(obs.get("R_g", float("nan"))),
        "e_free_288yr": float(obs.get("e_free_derot", float("nan"))),
        "w_fft_hann": float(obs.get("w_fft_hann", float("nan"))),
        "psi_span_deg": float(obs.get("psi_span_deg", float("nan"))),
        "psi_net_cycles": float(obs.get("psi_net_cycles", float("nan"))),
        "disrupted": bool(tr["disrupted"]),
    }


def main() -> None:
    t0 = time.perf_counter()
    df3b = pd.read_csv(os.path.join(S2_DATA, "i2_part3_psi_phase_sweep.csv"))
    jobs = []
    for (ev, rlab), g in df3b.groupby(["e_target", "radius_label"]):
        g0 = g[np.isclose(g["lambda_b0_deg"], 0.0)].iloc[0]
        cj_ref = float(g0["C_J_0"])
        a_b = float(g0["a_b"])
        for _, row in g.iterrows():
            jobs.append((str(rlab), a_b, float(ev), float(row["lambda_b0_deg"]), cj_ref, float(row["x0"]), float(row["vx0"])))

    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_solve_exact_cj_minus_root, j) for j in jobs]):
            rows.append(fut.result())
    df_cj = pd.DataFrame(rows).sort_values(["e_target", "a_b", "lambda_b0_deg"]).reset_index(drop=True)
    df_cj.to_csv(os.path.join(S3_DATA, "taskD_d3_matched_cj_4phase.csv"), index=False)

    print("=== [Task D.3 Corrected] Matched-Jacobi-Constant (exact C_J) Static 4-Phase Control ===")
    for (ev, rlab), g in df_cj.groupby(["e_target", "radius_label"]):
        ok = g[~g["disrupted"] & np.isfinite(g["w_fft_hann"])]
        print(
            f"  e={ev:.3f} {rlab:16s}: max|ΔC_J|={ok['abs_dC_J'].max():.2e}, "
            f"conv={int(ok['converged_2d'].sum())}/4, "
            f"Δa_g={ok['a_g_288yr'].max()-ok['a_g_288yr'].min():.5f}, "
            f"Δe_free={ok['e_free_288yr'].max()-ok['e_free_288yr'].min():.5f}, "
            f"Δw_fft={ok['w_fft_hann'].max()-ok['w_fft_hann'].min():.5f} rad/yr, "
            f"psi_span=[{ok['psi_span_deg'].min():.0f}, {ok['psi_span_deg'].max():.0f}] deg",
            flush=True,
        )
    wall = time.perf_counter() - t0
    with open(os.path.join(S3_DATA, "taskD_d3_meta.json"), "w") as f:
        json.dump({"wall_sec": wall, "note": "Corrected circumbinary minus-root for vy_from_cj; sealed run_taskD_11to2.py preserved unchanged."}, f, indent=2)
    print(f"Done in {wall:.1f}s.")


if __name__ == "__main__":
    main()
