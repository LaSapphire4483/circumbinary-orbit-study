"""
Round 04 Follow-Up 1: Independent Analytical Derivation, 2D Jacobian Linear Stability,
Branch Coalescence Audit, and Fine Threshold Scan of the Damped Evection Resonance.

Outputs:
  - round-04/data/damping_stability_r4.csv
  - round-04/data/damping_fine_scan_r4.csv
  - round-04/data/followup1_meta.json
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from common_r4 import (
    G_ASTRO,
    PREREG_COMMIT,
    PREREG_VERSION,
    R4_DATA_DIR,
    SEED_R4_DAMP,
    classify_evection_r4,
    evection_reference_scales,
    integrate_evection_ensemble,
    setup_sweep_window,
    tau_e_from_damping_D,
    wilson_ci,
)


def compute_fixed_points_and_jacobian(
    ab: float,
    ap: float,
    aout: float,
    m_out: float,
    D_val: float,
    m1: float = 0.5,
    m2: float = 0.5,
) -> Dict[str, object]:
    """
    Independently derive and solve BOTH nontrivial fixed-point branches e_+(ab, D)
    and e_-(ab, D) of the 2D damped evection system:
      dX/dt = -(w_circ(e) - A_ev(e)) Y - gamma X
      dY/dt = +(w_circ(e) + A_ev(e)) X - gamma Y
    where w_circ(e) = w_bin/(1-e^2)^2 + 0.75*w_zlk*sqrt(1-e^2) - n_out,
          A_ev(e)   = (15/4)*w_zlk*sqrt(1-e^2) = A0*sqrt(1-e^2),
          gamma     = 2 * A0 * D   (since w_lib_ref = 7.5*w_zlk = 2*A0).

    Fixed-point condition (e > 0):
      e^2 * [w_circ(e)^2 + gamma^2 - A_ev(e)^2] = 0
      => w_circ(e) = +sqrt(A_ev(e)^2 - gamma^2)  (Branch +, cos(theta) < 0, stable node/focus)
      => w_circ(e) = -sqrt(A_ev(e)^2 - gamma^2)  (Branch -, cos(theta) > 0, unstable saddle)
    Note: Exact sign of cos(theta) from d(theta)/dt = 2*(w_circ + A_ev*cos(theta)) = 0:
      cos(theta) = -w_circ / A_ev,  sin(theta) = +gamma / A_ev.
    """
    m_b = m1 + m2
    eta_b = (m1 * m2) / (m_b * m_b)
    n_p = math.sqrt(G_ASTRO * m_b / (ap**3))
    n_out = math.sqrt(G_ASTRO * (m_b + m_out) / (aout**3))
    w_bin = 0.75 * n_p * eta_b * ((ab / ap) ** 2)
    w_zlk = n_p * (m_out / m_b) * ((ap / aout) ** 3)
    A0 = 3.75 * w_zlk
    w_lib_ref = 2.0 * A0
    gamma = D_val * w_lib_ref  # = 2 * A0 * D

    def rhs(X: float, Y: float) -> Tuple[float, float]:
        e2 = X * X + Y * Y
        om = 1.0 - e2
        sq = math.sqrt(om)
        wc = w_bin / (om * om) + 0.75 * w_zlk * sq - n_out
        Ae = A0 * sq
        return (-(wc - Ae) * Y - gamma * X, +(wc + Ae) * X - gamma * Y)

    def jacobian_analytic_and_numeric(X: float, Y: float) -> Dict[str, float]:
        e2 = X * X + Y * Y
        om = 1.0 - e2
        sq = math.sqrt(om)
        wc = w_bin / (om * om) + 0.75 * w_zlk * sq - n_out
        Ae = A0 * sq
        # d(wc)/d(e2) = 2*w_bin/(1-e2)^3 - (3/8)*w_zlk/sqrt(1-e2)
        dwc_de2 = 2.0 * w_bin / (om**3) - 0.375 * w_zlk / sq
        # d(Ae)/d(e2) = -0.5*A0/sqrt(1-e2)
        dAe_de2 = -0.5 * A0 / sq
        # Exact analytical Jacobian of (dX/dt, dY/dt) wrt (X, Y)
        J11 = -gamma - 2.0 * X * Y * (dwc_de2 - dAe_de2)
        J12 = -(wc - Ae) - 2.0 * Y * Y * (dwc_de2 - dAe_de2)
        J21 = +(wc + Ae) + 2.0 * X * X * (dwc_de2 + dAe_de2)
        J22 = -gamma + 2.0 * X * Y * (dwc_de2 + dAe_de2)
        J_ana = np.array([[J11, J12], [J21, J22]], dtype=float)

        # Verify against central finite differences
        h = 1e-7
        fpx = rhs(X + h, Y); fmx = rhs(X - h, Y)
        fpy = rhs(X, Y + h); fmy = rhs(X, Y - h)
        J_num = np.array([
            [(fpx[0] - fmx[0]) / (2 * h), (fpy[0] - fmy[0]) / (2 * h)],
            [(fpx[1] - fmx[1]) / (2 * h), (fpy[1] - fmy[1]) / (2 * h)],
        ], dtype=float)
        j_err = float(np.max(np.abs(J_ana - J_num)))
        tr = float(J11 + J22)
        det = float(J11 * J22 - J12 * J21)
        eigvals = np.linalg.eigvals(J_ana)
        max_re = float(np.max(np.real(eigvals)))
        # Exact theoretical trace = -2*gamma + 4*X*Y*dAe_de2? Wait! Check!
        # J11 + J22 = -2*gamma - 2*X*Y*(dwc - dAe) + 2*X*Y*(dwc + dAe) = -2*gamma + 4*X*Y*dAe_de2!
        # WAIT A SECOND!! Look at 4*X*Y*dAe_de2!!
        # Since 2*X*Y = e^2 * sin(theta) and at fixed point sin(theta) = gamma / Ae > 0,
        # and dAe_de2 = -0.5*A0/sqrt(1-e^2) = -0.5*Ae/(1-e^2) < 0:
        # 4*X*Y*dAe_de2 = 2*e^2*(gamma/Ae)*(-0.5*Ae/(1-e^2)) = -gamma * e^2 / (1-e^2) < 0!!
        # SO Tr(J) = -2*gamma - gamma*e^2/(1-e^2) = -gamma * (2 - e^2) / (1 - e^2) < -2*gamma < 0!!
        # EVEN MORE STRONGLY NEGATIVE THAN -2*gamma!! (Because A_ev(e) = A0*sqrt(1-e^2) decreases with e!)
        tr_exact_formula = -gamma * (2.0 - e2) / (1.0 - e2)
        return {
            "tr": tr, "tr_formula": tr_exact_formula, "tr_formula_err": abs(tr - tr_exact_formula),
            "det": det, "max_re_eig": max_re, "j_fd_err": j_err,
            "d_wc_de2": dwc_de2, "d_Ae_de2": dAe_de2,
        }

    # Origin (0,0) linear stability: J(0,0) = [[-gamma, -(w0-A0)], [w0+A0, -gamma]]
    w0 = w_bin + 0.75 * w_zlk - n_out
    tr_0 = -2.0 * gamma
    det_0 = gamma * gamma + w0 * w0 - A0 * A0
    disc_0 = A0 * A0 - w0 * w0
    max_re_0 = -gamma + (math.sqrt(disc_0) if disc_0 > 0 else 0.0)
    origin_unstable = bool(det_0 < 0.0)  # iff w0^2 + gamma^2 < A0^2

    # Solve nontrivial branches on e2 in (0, e2_ceil), where e2_ceil = 1 - (2*D)^2
    e2_ceil = 1.0 - 4.0 * D_val * D_val
    out = {
        "a_b": ab, "D": D_val, "gamma": gamma, "A0": A0,
        "eta": 2.0 * w0 / w_lib_ref,
        "e_ceil_D": math.sqrt(max(0.0, e2_ceil)),
        "origin_tr": tr_0, "origin_det": det_0, "origin_max_re": max_re_0,
        "origin_unstable": origin_unstable,
    }

    def solve_branch(sign: float) -> Optional[Dict[str, float]]:
        if e2_ceil <= 1e-12:
            return None
        # Find roots of g(e2) = w_circ(e2) - sign * sqrt(A_ev(e2)^2 - gamma^2) = 0 on [0, e2_ceil]
        # Note: for sign=+1 (upper stable branch), g(e2) can have 0, 1, or 2 roots!
        # Wait: near the fold (saddle-node), BOTH roots have sign=+1? Let's scan finely on e2 in [0, e2_ceil]!
        grid = np.linspace(1e-10, max(2e-10, e2_ceil - 1e-10), 4000)
        om = 1.0 - grid
        sq = np.sqrt(om)
        wc = w_bin / (om * om) + 0.75 * w_zlk * sq - n_out
        rad = np.maximum(0.0, (A0 * sq) ** 2 - gamma * gamma)
        g = wc - sign * np.sqrt(rad)
        roots = []
        for k in range(len(grid) - 1):
            if g[k] * g[k + 1] <= 0.0:
                lo, hi = float(grid[k]), float(grid[k + 1])
                glo = float(g[k])
                for _ in range(55):
                    mid = 0.5 * (lo + hi)
                    om_m = 1.0 - mid; sq_m = math.sqrt(om_m)
                    gm = (w_bin / (om_m * om_m) + 0.75 * w_zlk * sq_m - n_out) - sign * math.sqrt(max(0.0, (A0 * sq_m) ** 2 - gamma * gamma))
                    if glo * gm <= 0.0:
                        hi = mid
                    else:
                        lo = mid; glo = gm
                roots.append(0.5 * (lo + hi))
        if not roots:
            return None
        # Return all roots evaluated with Jacobian
        res_list = []
        for e2 in roots:
            e = math.sqrt(e2)
            sq_e = math.sqrt(1.0 - e2)
            Ae = A0 * sq_e
            wc_e = w_bin / ((1.0 - e2) ** 2) + 0.75 * w_zlk * sq_e - n_out
            sin_th = min(1.0, max(-1.0, gamma / Ae))
            cos_th = min(1.0, max(-1.0, -wc_e / Ae))
            th = math.atan2(sin_th, cos_th) % (2.0 * math.pi)
            th1 = 0.5 * th
            X, Y = e * math.cos(th1), e * math.sin(th1)
            jac = jacobian_analytic_and_numeric(X, Y)
            res_list.append({"e": e, "theta_deg": math.degrees(th), "sign_wc": sign, **jac})
        return res_list

    all_fps = []
    for sgn in (+1.0, -1.0):
        rlist = solve_branch(sgn)
        if rlist:
            all_fps.extend(rlist)

    # Sort fixed points into stable (max_re < 0, det > 0) and unstable saddle (det < 0)
    stable = [fp for fp in all_fps if fp["det"] > 0 and fp["max_re_eig"] < 0]
    saddles = [fp for fp in all_fps if fp["det"] < 0]

    out["n_nontrivial_fps"] = len(all_fps)
    out["n_stable_fps"] = len(stable)
    out["n_saddle_fps"] = len(saddles)
    for prefix, lst in [("stab", stable), ("sadd", saddles)]:
        if lst:
            fp = lst[0]
            out[f"{prefix}_e"] = fp["e"]
            out[f"{prefix}_theta_deg"] = fp["theta_deg"]
            out[f"{prefix}_tr"] = fp["tr"]
            out[f"{prefix}_tr_formula_err"] = fp["tr_formula_err"]
            out[f"{prefix}_det"] = fp["det"]
            out[f"{prefix}_max_re"] = fp["max_re_eig"]
            out[f"{prefix}_j_fd_err"] = fp["j_fd_err"]
        else:
            for k in ("e", "theta_deg", "tr", "tr_formula_err", "det", "max_re", "j_fd_err"):
                out[f"{prefix}_{k}"] = float("nan")
    return out


def _scan_worker(args: Tuple) -> Dict[str, object]:
    A_val, mode, D_val, seed_off = args
    sc = evection_reference_scales(0.50, 15.0, a_b_res=0.10)
    win = setup_sweep_window(sc, A_val, eta_start=4.0, eta_end_target=-12.0, min_post_lib_cycles=15.0)
    e0 = 1.10 * sc["e_scale"]
    tau_e = tau_e_from_damping_D(D_val, sc)
    tau_e_late = tau_e
    rng = np.random.default_rng(SEED_R4_DAMP + seed_off)
    phases = rng.uniform(0.0, 360.0, 128)
    ens = integrate_evection_ensemble(
        win["a_b0"], sc["a_p_res"], 15.0, 0.50, e0, phases,
        win["t_end"], win["tau_ab"], tau_e=tau_e, damp_mode=mode,
        t_sw=win["t_sw"], w_sw=win["w_sw"],
        n_out=600, steps_per_lib=100.0, T_lib_ref=sc["T_lib_ref"],
    )

    # Evaluate across all 3 preregistered e_floor values: 1e-4, 1e-3, 5e-3
    res: Dict[str, object] = {
        "A": A_val, "damp_mode": mode, "D": D_val,
        "e_ceil_D": math.sqrt(max(0.0, 1.0 - 4.0 * D_val * D_val)),
        "a_b_end": win["a_b_end"], "eta_end": win["eta_end_actual"],
    }
    # Check static equilibrium existence at sweep end a_b_end
    fp_end = compute_fixed_points_and_jacobian(win["a_b_end"], sc["a_p_res"], 15.0, 0.50, D_val)
    res["static_eq_exists_at_end"] = bool(fp_end["n_stable_fps"] > 0)
    res["static_e_eq_end"] = fp_end["stab_e"]
    res["static_det_end"] = fp_end["stab_det"]

    for ef, tag in [(1e-4, "ef1e4"), (1e-3, "ef1e3"), (5e-3, "ef5e3")]:
        n_sust = n_temp = n_pass = n_dis = n_ind = n_ever = n_deq = 0
        e_fins = []
        for j in range(len(phases)):
            cl = classify_evection_r4(
                ens["t_yr"], ens["X"][:, j], ens["Y"][:, j], ens["a_b"], sc,
                win["t_in"], win["t_res"], tau_e_late=tau_e_late,
                disrupted_flag=bool(ens["disrupted"][j]), e_floor=ef,
            )
            oc = cl["outcome"]
            if oc == "sustained_capture": n_sust += 1
            elif oc == "temporary_capture": n_temp += 1
            elif oc == "passage": n_pass += 1
            elif oc == "disruption": n_dis += 1
            else: n_ind += 1
            if cl["ever_captured"]: n_ever += 1
            if cl["damped_equilibrium"]: n_deq += 1
            e_fins.append(cl["e_final"])
        p_s, lo_s, hi_s = wilson_ci(n_sust, len(phases))
        res[f"P_sust_{tag}"] = p_s
        res[f"P_sust_lo_{tag}"] = lo_s
        res[f"P_sust_hi_{tag}"] = hi_s
        res[f"n_temp_{tag}"] = n_temp
        res[f"n_ever_{tag}"] = n_ever
        res[f"n_deq_{tag}"] = n_deq
        if tag == "ef1e3":
            res["e_final_mean"] = float(np.mean(e_fins))
            res["e_final_max"] = float(np.max(e_fins))
    return res


def main() -> None:
    t0 = time.perf_counter()
    print("=== [Follow-Up 1.1] Analytical bifurcation, branch coalescence & 2D Jacobian stability ===", flush=True)
    sc = evection_reference_scales(0.50, 15.0, a_b_res=0.10)
    ap = sc["a_p_res"]

    # Map fixed-point branches and exact Jacobian across (D, a_b) around the fold!
    stab_rows = []
    # 1. Sweep a_b at D = 0.0, 0.25, 0.35, 0.40, 0.45, 0.49, 0.505
    ab_grid = np.linspace(0.105, 0.070, 71)
    for D_val in [0.0, 0.25, 0.35, 0.40, 0.45, 0.49, 0.495, 0.505]:
        for ab in ab_grid:
            stab_rows.append(compute_fixed_points_and_jacobian(float(ab), ap, 15.0, 0.50, D_val))

    df_stab = pd.DataFrame(stab_rows)
    df_stab.to_csv(os.path.join(R4_DATA_DIR, "damping_stability_r4.csv"), index=False)

    # Verify exact saddle-node coalescence (e_stab -> e_sadd, det -> 0, Tr < 0) at each D < 0.5
    print("  Jacobian verification across D (star_0.50, a_b in [0.070, 0.105]):", flush=True)
    for D_val in [0.25, 0.35, 0.40, 0.45, 0.49, 0.495, 0.505]:
        sub = df_stab[df_stab["D"] == D_val]
        both = sub[(sub["n_stable_fps"] > 0) & (sub["n_saddle_fps"] > 0)]
        has_stab = sub[sub["n_stable_fps"] > 0]
        max_fd_err = float(np.nanmax(np.concatenate([sub["stab_j_fd_err"].dropna().to_numpy(), sub["sadd_j_fd_err"].dropna().to_numpy()]))) if len(has_stab) > 0 else 0.0
        max_tr_err = float(np.nanmax(sub["stab_tr_formula_err"].dropna().to_numpy())) if len(has_stab) > 0 else 0.0
        if len(has_stab) > 0:
            # Find closest point to fold (smallest a_b where stable exists)
            fold_row = has_stab.sort_values("a_b").iloc[0]
            print(
                f"    D={D_val:.3f}: e_ceil={fold_row['e_ceil_D']:.4f}, fold at a_b={fold_row['a_b']:.4f} "
                f"(eta={fold_row['eta']:+.2f}), e_stab={fold_row['stab_e']:.4f}, e_sadd={fold_row['sadd_e']:.4f}, "
                f"det_stab={fold_row['stab_det']:.3e}, Tr_stab={fold_row['stab_tr']:.3e}, "
                f"max_J_err={max_fd_err:.2e}, Tr_formula_err={max_tr_err:.2e}",
                flush=True,
            )
        else:
            print(f"    D={D_val:.3f}: ZERO nontrivial fixed points anywhere; origin_unstable_count={int(sub['origin_unstable'].sum())}", flush=True)

    print("\n=== [Follow-Up 1.2] Fine numerical threshold scan across D in [0.25, 0.55] and A in {4, 15, 100} ===", flush=True)
    D_list = [0.25, 0.30, 0.35, 0.40, 0.44, 0.47, 0.49, 0.495, 0.505, 0.52, 0.55]
    tasks = []
    off = 0
    for A_val in [4.0, 15.0, 100.0]:
        for mode in ("in_res_only", "continuous"):
            for D_val in D_list:
                tasks.append((A_val, mode, D_val, off))
                off += 1
    scan_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_scan_worker, t) for t in tasks]):
            scan_rows.append(fut.result())
    df_scan = pd.DataFrame(scan_rows).sort_values(["damp_mode", "A", "D"]).reset_index(drop=True)
    df_scan.to_csv(os.path.join(R4_DATA_DIR, "damping_fine_scan_r4.csv"), index=False)

    print(df_scan[df_scan["damp_mode"] == "in_res_only"][["A", "D", "static_eq_exists_at_end", "static_e_eq_end", "P_sust_ef1e4", "P_sust_ef1e3", "P_sust_ef5e3", "n_temp_ef1e3", "e_final_mean"]].to_string(index=False), flush=True)

    wall = time.perf_counter() - t0
    with open(os.path.join(R4_DATA_DIR, "followup1_meta.json"), "w") as f:
        json.dump({"stage": "FollowUp1_damping_limit", "prereg_version": PREREG_VERSION, "prereg_commit": PREREG_COMMIT, "wall_sec": wall}, f, indent=2)
    print(f"\nFollow-Up 1 completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
