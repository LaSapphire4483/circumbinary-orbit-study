"""
Round 05 Stage 1 — Stage B (Neon Independent):
  Minimal Discriminating Experiment separating H1 (2D non-separable w_4b(a_b, e)),
  H2 (1D upper-e clamp/knots), and H3 (guiding-center drift R_g(t) & outer coupling)
  across I2 (4.3 AU) and controls (3.5 AU, 5.2 AU).

Preregistration: v1.0-r5-neon-prereg (commit c137fef2f29f29d488b78839060aef3a16024b3e)
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rebound
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R4_SRC = os.path.join(REPO_ROOT, "round-04", "src")
R3_SRC = os.path.join(REPO_ROOT, "round-03", "src")
for p in (R4_SRC, R3_SRC):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_r4 import (  # noqa: E402
    G_ASTRO,
    _bary_state,
    _osculating_elements_rel,
    _rebind_whfast,
    classify_evection_r4,
    evection_reference_scales,
    exact_mcnemar_pvalue,
    setup_sweep_window,
    solve_mean_matched_planet_state,
    wilson_ci,
)

PREREG_R5_VERSION = "v1.0-r5-neon-prereg"
PREREG_R5_COMMIT = "c137fef2f29f29d488b78839060aef3a16024b3e"

R5_DIR = os.path.join(REPO_ROOT, "round-05", "neon")
R5_DATA = os.path.join(R5_DIR, "data")
R5_TS = os.path.join(R5_DATA, "timeseries")


def _measure_surface_point(args: Tuple) -> Dict[str, object]:
    slabel, a_out, a_p_target, a_b, e_val, w_bin_approx, has_outer = args
    dt_cal = 1.25e-4 if a_p_target < 0.32 else 2.5e-4
    r0, v0, st = solve_mean_matched_planet_state(
        a_b0=a_b, target_a_g=a_p_target, target_e_free=e_val, target_varpi_rad=0.0,
        lambda_b0_deg=0.0, M_p0_deg=0.0, whfast_dt=dt_cal,
    )
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b, e=0.0, f=0.0)
    sim.move_to_com()
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    if has_outer:
        sim.add(m=0.03, primary=sim.com(), a=a_out, e=0.0, M=0.0)
    sim.move_to_com()
    _rebind_whfast(sim, dt_cal)

    T_prec = 2.0 * math.pi / max(w_bin_approx, 0.05)
    t_span = max(200.0, 26.0 * T_prec)
    n_pts = 1800
    tg = np.linspace(0.0, t_span, n_pts + 1)
    ex = np.empty(n_pts + 1)
    ey = np.empty(n_pts + 1)
    disrupted = False
    for k, tk in enumerate(tg):
        if k > 0:
            sim.integrate(float(tk), exact_finish_time=0)
        p0, p1, pp = sim.particles[0], sim.particles[1], sim.particles[2]
        m_c, r_c, v_c = _bary_state([p0, p1])
        orb = _osculating_elements_rel(
            np.array([pp.x, pp.y, 0.0]) - r_c,
            np.array([pp.vx, pp.vy, 0.0]) - v_c,
            G_ASTRO * m_c,
        )
        ep, ap = float(orb["e"]), float(orb["a"])
        if (not math.isfinite(ep)) or ep >= 0.90 or ap <= 0.0:
            disrupted = True
            break
        ex[k] = ep * math.cos(float(orb["varpi"]))
        ey[k] = ep * math.sin(float(orb["varpi"]))

    w_4b = float("nan")
    if (not disrupted) and st["residual_e_vec"] < 0.02:
        z = ex + 1j * ey
        dt_s = float(tg[1] - tg[0])
        n_fft = 65536
        freqs = np.fft.fftfreq(n_fft, d=dt_s) * 2.0 * math.pi
        spec = np.abs(np.fft.fft((z - np.mean(z)) * np.hanning(len(z)), n=n_fft))
        mask = (freqs > 0.25 * w_bin_approx) & (freqs < 2.2 * w_bin_approx)
        ip = int(np.where(mask)[0][int(np.argmax(spec[mask]))])
        if 0 < ip < n_fft - 1:
            y0, y1, y2 = spec[ip - 1], spec[ip], spec[ip + 1]
            denom = y0 - 2.0 * y1 + y2
            w_4b = float(freqs[ip] + (0.5 * (y0 - y2) / denom if abs(denom) > 0 else 0.0) * (freqs[1] - freqs[0]))
        else:
            w_4b = float(freqs[ip])

    return {
        "system_label": slabel, "a_out": a_out, "a_p_res": a_p_target,
        "a_b": a_b, "ap_over_ab": a_p_target / a_b, "e_free": e_val,
        "q_over_ab": (a_p_target * (1.0 - e_val)) / a_b,
        "has_outer": bool(has_outer), "w_4b": w_4b,
        "res_e": float(st["residual_e_vec"]), "disrupted": bool(disrupted),
    }


def build_2d_surfaces() -> pd.DataFrame:
    out_csv = os.path.join(R5_DATA, "stageB_2d_precession_surface.csv")
    if os.path.exists(out_csv):
        print(f"  Loading existing 2D surface from {out_csv}", flush=True)
        return pd.read_csv(out_csv)

    print("=== [Stage B.1] Measuring 2D non-separable precession surfaces w_4b(a_b, e) ===", flush=True)
    df_cal = pd.read_csv(os.path.join(REPO_ROOT, "round-04", "data", "b3_detuning_audit.csv")).set_index("system_label")

    tasks = []
    # I2 (4.3 AU): dense 6 x 13 grid spanning full sweep [0.0955, 0.1005] and e up to 0.28
    c_i2 = df_cal.loc["I2_aout4p3_A6_e050"]
    ab_i2 = [0.0955, 0.09667, 0.0977, 0.0987, 0.099606, 0.1005]
    e_i2 = [0.005, 0.015, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.225, 0.25, 0.28]
    for ab in ab_i2:
        for ev in e_i2:
            tasks.append(("I2_aout4p3_A6_e050", 4.3, float(c_i2["a_p_res"]), ab, ev, float(c_i2["w_bin_res_quad"]), False))
    # Perturber-ON spot checks at I2 endpoints to quantify H3 finite-a_p/a_out shift
    for ab in (0.09667, 0.099606):
        for ev in (0.05, 0.15, 0.20):
            tasks.append(("I2_aout4p3_A6_e050", 4.3, float(c_i2["a_p_res"]), ab, ev, float(c_i2["w_bin_res_quad"]), True))

    # 3.5 AU control: 4 x 11 grid spanning [0.0965, 0.1025]
    c_35 = df_cal.loc["B3_heavy_A6_e050"]
    ab_35 = [0.0965, 0.0985, 0.1005, 0.1025]
    e_35 = [0.005, 0.015, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.225]
    for ab in ab_35:
        for ev in e_35:
            tasks.append(("B3_heavy_A6_e050", 3.5, float(c_35["a_p_res"]), ab, ev, float(c_35["w_bin_res_quad"]), False))

    # 5.2 AU control: 4 x 12 grid spanning [0.0960, 0.1000]
    c_52 = df_cal.loc["I1_aout5p2_A6_e050"]
    ab_52 = [0.0960, 0.0975, 0.099058, 0.1000]
    e_52 = [0.005, 0.015, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.23, 0.26]
    for ab in ab_52:
        for ev in e_52:
            tasks.append(("I1_aout5p2_A6_e050", 5.2, float(c_52["a_p_res"]), ab, ev, float(c_52["w_bin_res_quad"]), False))

    t0 = time.perf_counter()
    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_measure_surface_point, t) for t in tasks]):
            rows.append(fut.result())
    df_surf = pd.DataFrame(rows).sort_values(["a_out", "has_outer", "a_b", "e_free"]).reset_index(drop=True)
    df_surf.to_csv(out_csv, index=False)
    print(f"  Measured {len(df_surf)} 2D surface points in {time.perf_counter()-t0:.1f}s", flush=True)

    # Print I2 turnover evolution across a_b!
    print("\n  === I2 (4.3 AU) Non-Separability Diagnostic: w_4b(a_b, e) / w_4b(a_b, 0.005) ===", flush=True)
    sub_i2 = df_surf[(df_surf["system_label"] == "I2_aout4p3_A6_e050") & (~df_surf["has_outer"])]
    for ab, g in sub_i2.groupby("a_b"):
        g = g.sort_values("e_free")
        w0 = float(g["w_4b"].iloc[0])
        ok = g[np.isfinite(g["w_4b"])]
        imax = int(np.argmax(ok["w_4b"].to_numpy()))
        e_pk = float(ok["e_free"].iloc[imax])
        w_pk_pct = 100.0 * (float(ok["w_4b"].iloc[imax]) / w0 - 1.0)
        e20 = ok[ok["e_free"] == 0.20]
        w20_pct = 100.0 * (float(e20["w_4b"].iloc[0]) / w0 - 1.0) if len(e20) > 0 else float("nan")
        e225 = ok[ok["e_free"] == 0.225]
        w225_pct = 100.0 * (float(e225["w_4b"].iloc[0]) / w0 - 1.0) if len(e225) > 0 else float("nan")
        print(
            f"    a_b={ab:.5f} (ap/ab={float(g['ap_over_ab'].iloc[0]):.4f}): "
            f"w0={w0:.5f}, peak at e={e_pk:.3f} ({w_pk_pct:+.2f}%), "
            f"dw(e=0.20)={w20_pct:+.2f}%, dw(e=0.225)={w225_pct:+.2f}%",
            flush=True,
        )
    return df_surf


def make_2d_interpolator(df_surf: pd.DataFrame, slabel: str) -> Tuple[RegularGridInterpolator, np.ndarray, np.ndarray]:
    """Build smooth 2D interpolator on (a_b, e^2) filling any unstable high-e corner cleanly."""
    sub = df_surf[(df_surf["system_label"] == slabel) & (~df_surf["has_outer"])].copy()
    ab_vals = np.sort(sub["a_b"].unique())
    e_vals = np.sort(sub["e_free"].unique())
    grid = np.full((len(ab_vals), len(e_vals)), np.nan, dtype=float)
    for i, ab in enumerate(ab_vals):
        g = sub[sub["a_b"] == ab].sort_values("e_free")
        w_row = g["w_4b"].to_numpy(dtype=float, copy=True)
        # Extrapolate any NaN high-e corner monotonically downward from last 2 valid points
        valid_idx = np.where(np.isfinite(w_row))[0]
        if len(valid_idx) >= 2:
            # Interpolate any internal NaNs linearly in e^2 first
            first, last = valid_idx[0], valid_idx[-1]
            if np.any(~np.isfinite(w_row[first:last + 1])):
                w_row[first:last + 1] = np.interp(
                    e_vals[first:last + 1] ** 2,
                    e_vals[valid_idx] ** 2,
                    w_row[valid_idx],
                )
            slope = (w_row[last] - w_row[last - 1]) / (e_vals[last] ** 2 - e_vals[last - 1] ** 2)
            for j in range(last + 1, len(e_vals)):
                w_row[j] = max(0.05 * w_row[0], w_row[last] + slope * (e_vals[j] ** 2 - e_vals[last] ** 2))
        grid[i, :] = w_row

    # Add e=0 column via quadratic extrapolation from first 2 knots
    e2_0 = np.concatenate([[0.0], e_vals**2])
    w0_col = grid[:, 0] - (grid[:, 1] - grid[:, 0]) * (e_vals[0] ** 2) / (e_vals[1] ** 2 - e_vals[0] ** 2)
    grid_full = np.column_stack([w0_col, grid])
    # Return lightweight fast 2D bilinear evaluator tuple (ab_vals, e2_0, grid_full)
    interp2d = RegularGridInterpolator((ab_vals, e2_0), grid_full, method="linear", bounds_error=False, fill_value=None)
    return interp2d, ab_vals, e2_0


def integrate_model_ode(
    model_name: str,
    slabel: str,
    a_out: float,
    cal_row: pd.Series,
    theta0_deg: float,
    interp_1d_r4: PchipInterpolator,
    e2_max_r4: float,
    interp_1d_ext: PchipInterpolator,
    e2_max_ext: float,
    interp_2d: RegularGridInterpolator,
    ab_bounds: Tuple[float, float],
    e2_max_2d: float,
    rg_drift_slope_pct: float = 0.0,
    outer_w_offset: float = 0.0,
    n_out: int = 500,
) -> Dict[str, np.ndarray]:
    sc = evection_reference_scales(0.03, a_out, a_b_res=0.10)
    win = setup_sweep_window(sc, 6.0, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)

    ab_res = float(cal_row["ab_res_4b_mean"])
    alpha_w = float(cal_row["dlnw_dlnab_4b"])
    a_b0_cal = float(cal_row["a_b0_4b_cal"])
    tau_ab_cal = float(cal_row["tau_ab_4b_cal"])
    n_out_freq = sc["n_out"]
    w_zlk = sc["w_zlk_res"]
    t_end = win["t_end"]

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        X, Y = float(y[0]), float(y[1])
        e2 = X * X + Y * Y
        if e2 >= 0.90:
            return np.array([0.0, 0.0])
        ab = a_b0_cal * math.exp(t / tau_ab_cal)
        sq = math.sqrt(max(1.0 - e2, 1e-6))

        if model_name == "M0_emp1D_r4":
            w_bin = float(interp_1d_r4(min(e2, e2_max_r4))) * ((ab / ab_res) ** alpha_w)
        elif model_name == "M1_emp1D_unclamped":
            w_bin = float(interp_1d_ext(min(e2, e2_max_ext))) * ((ab / ab_res) ** alpha_w)
        elif model_name in ("M2_emp2D_nonsep", "M3_emp2D_plus_Rg"):
            ab_cl = min(max(ab, ab_bounds[0]), ab_bounds[1])
            e2_cl = min(e2, e2_max_2d)
            w_bin = float(interp_2d([[ab_cl, e2_cl]])[0])
            if model_name == "M3_emp2D_plus_Rg":
                # Scale precession by measured linear guiding-center drift (1 + frac)^(-7/2) + outer offset
                frac = (rg_drift_slope_pct / 100.0) * (t / t_end)
                w_bin = w_bin * ((1.0 + frac) ** (-3.5)) + outer_w_offset
        else:
            raise ValueError(model_name)

        w_circ = w_bin + 0.75 * w_zlk * sq - n_out_freq
        A_ev = 3.75 * w_zlk * sq
        return np.array([-(w_circ - A_ev) * Y, +(w_circ + A_ev) * X])

    def ev_dis(t: float, y: np.ndarray) -> float:
        return 0.90 - math.hypot(y[0], y[1])

    ev_dis.terminal = True
    ev_dis.direction = -1

    th1_0 = 0.5 * math.radians(theta0_deg)
    e0 = float(cal_row["e0"])
    y0 = np.array([e0 * math.cos(th1_0), e0 * math.sin(th1_0)])
    t_eval = np.linspace(0.0, t_end, n_out + 1)
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="DOP853", t_eval=t_eval,
                    events=[ev_dis], rtol=1e-11, atol=1e-13)
    ab_arr = a_b0_cal * np.exp(sol.t / tau_ab_cal)
    ab_eff = 0.10 * ((ab_arr / ab_res) ** (alpha_w / 2.0))
    return {
        "t_yr": sol.t, "X": sol.y[0], "Y": sol.y[1],
        "e": np.hypot(sol.y[0], sol.y[1]), "a_b": ab_arr, "a_b_eff": ab_eff,
        "disrupted": bool(len(sol.t_events[0]) > 0),
    }


def main() -> None:
    t0 = time.perf_counter()
    df_surf = build_2d_surfaces()
    df_cal = pd.read_csv(os.path.join(REPO_ROOT, "round-04", "data", "b3_detuning_audit.csv")).set_index("system_label")
    df_nl_r4 = pd.read_csv(os.path.join(REPO_ROOT, "round-04", "data", "b3_nonlinearity_curve.csv"))
    df_man = pd.read_csv(os.path.join(R5_DATA, "r4_16phase_manifest.csv"))

    # Measure perturber-ON vs perturber-OFF residual at I2
    sub_on = df_surf[(df_surf["system_label"] == "I2_aout4p3_A6_e050") & (df_surf["has_outer"])]
    sub_off = df_surf[(df_surf["system_label"] == "I2_aout4p3_A6_e050") & (~df_surf["has_outer"])]
    sc_i2 = evection_reference_scales(0.03, 4.3, a_b_res=0.10)
    on_diffs = []
    for _, r in sub_on.iterrows():
        m = sub_off[(np.isclose(sub_off["a_b"], r["a_b"])) & (np.isclose(sub_off["e_free"], r["e_free"]))]
        if len(m) > 0 and math.isfinite(r["w_4b"]) and math.isfinite(m["w_4b"].iloc[0]):
            w_zlk_pred = 0.75 * sc_i2["w_zlk_res"] * math.sqrt(1.0 - r["e_free"] ** 2)
            diff_extra = (r["w_4b"] - m["w_4b"].iloc[0]) - w_zlk_pred
            on_diffs.append(diff_extra)
            print(f"  Perturber-ON check a_b={r['a_b']:.5f} e={r['e_free']:.2f}: dw_meas={r['w_4b']-m['w_4b'].iloc[0]:+.6f}, 0.75*w_zlk*sq={w_zlk_pred:+.6f}, extra={diff_extra:+.6f}", flush=True)
    outer_extra_mean = float(np.mean(on_diffs)) if on_diffs else 0.0

    # Read actual guiding-center drift from Stage A pilots if available
    rg_drifts = {"B3_heavy_A6_e050": 0.0, "I2_aout4p3_A6_e050": 0.0, "I1_aout5p2_A6_e050": 0.0}
    pA_path = os.path.join(R5_DATA, "stageA_pilot_convergence.csv")
    if os.path.exists(pA_path):
        df_pA = pd.read_csv(pA_path)
        for sl in rg_drifts:
            subA = df_pA[(df_pA["system_label"] == sl) & (df_pA["variant"].isin(["ias15_eps1e9", "r4_exact"]))]
            if len(subA) > 0:
                rg_drifts[sl] = float(subA["delta_ag_pct"].mean())
        print("  Measured guiding-center drifts from Stage A (%):", rg_drifts, flush=True)

    print("\n=== [Stage B.2] Running 5-model discriminating ablation on all 16 phases (I2, 3.5 AU, 5.2 AU) ===", flush=True)
    all_rows = []
    for slabel, a_out in [("B3_heavy_A6_e050", 3.5), ("I2_aout4p3_A6_e050", 4.3), ("I1_aout5p2_A6_e050", 5.2)]:
        crow = df_cal.loc[slabel]
        sc = evection_reference_scales(0.03, a_out, a_b_res=0.10)
        win = setup_sweep_window(sc, 6.0, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)

        # Build M0 (R4 1D PCHIP) interpolator
        sub_r4 = df_nl_r4[(df_nl_r4["system_label"] == slabel) & (~df_nl_r4["disrupted"]) & np.isfinite(df_nl_r4["w_4b"])].sort_values("e_free")
        ep_r4, wp_r4 = sub_r4["e_free"].to_numpy(dtype=float), sub_r4["w_4b"].to_numpy(dtype=float)
        pq = np.polyfit(ep_r4[:3] ** 2, wp_r4[:3], 1)
        e2_r4 = np.concatenate([[0.0], ep_r4**2]); w_r4 = np.concatenate([[pq[1]], wp_r4])
        interp_1d_r4 = PchipInterpolator(e2_r4, w_r4, extrapolate=True)

        # Build M1 (unclamped/extended 1D at closest ab_res slice from new 2D grid)
        sub_s = df_surf[(df_surf["system_label"] == slabel) & (~df_surf["has_outer"])]
        ab_vals = np.sort(sub_s["a_b"].unique())
        ab_nearest = float(ab_vals[int(np.argmin(np.abs(ab_vals - float(crow["ab_res_4b_mean"]))))])
        g1 = sub_s[(sub_s["a_b"] == ab_nearest) & np.isfinite(sub_s["w_4b"])].sort_values("e_free")
        ep_ext, wp_ext = g1["e_free"].to_numpy(dtype=float), g1["w_4b"].to_numpy(dtype=float)
        pq2 = np.polyfit(ep_ext[:3] ** 2, wp_ext[:3], 1)
        e2_ext = np.concatenate([[0.0], ep_ext**2]); w_ext = np.concatenate([[pq2[1]], wp_ext])
        interp_1d_ext = PchipInterpolator(e2_ext, w_ext, extrapolate=True)

        # Build M2 (true 2D non-separable w_4b(a_b, e))
        interp_2d, ab_grid, e2_grid = make_2d_interpolator(df_surf, slabel)

        man_sub = df_man[df_man["system_label"] == slabel].sort_values("phase_idx")
        for _, mrow in man_sub.iterrows():
            pidx = int(mrow["phase_idx"])
            th0 = float(mrow["theta0_deg"])
            for mname in ("M0_emp1D_r4", "M1_emp1D_unclamped", "M2_emp2D_nonsep", "M3_emp2D_plus_Rg"):
                sol = integrate_model_ode(
                    mname, slabel, a_out, crow, th0,
                    interp_1d_r4, float(e2_r4[-1]),
                    interp_1d_ext, float(e2_ext[-1]),
                    interp_2d, (float(ab_grid[0]), float(ab_grid[-1])), float(e2_grid[-1]),
                    rg_drift_slope_pct=rg_drifts[slabel],
                    outer_w_offset=outer_extra_mean if slabel == "I2_aout4p3_A6_e050" else 0.0,
                    n_out=500,
                )
                cl = classify_evection_r4(
                    sol["t_yr"], sol["X"], sol["Y"], sol["a_b_eff"], sc,
                    win["t_in"], win["t_res"], disrupted_flag=sol["disrupted"],
                )
                if slabel == "I2_aout4p3_A6_e050" and pidx in (0, 7, 15):
                    np.savez_compressed(
                        os.path.join(R5_TS, f"disc_{slabel}_{mname}_p{pidx}.npz"),
                        t_yr=sol["t_yr"], X=sol["X"], Y=sol["Y"], e=sol["e"], a_b=sol["a_b"],
                    )
                all_rows.append({
                    "system_label": slabel, "a_out": a_out, "phase_idx": pidx,
                    "theta0_deg": th0, "model": mname,
                    "outcome": cl["outcome"],
                    "ever_captured": cl["ever_captured"],
                    "sustained_capture": cl["sustained_capture"],
                    "temporary_capture": cl["temporary_capture"],
                    "disrupted": cl["outcome"] == "disruption",
                    "indeterminate": cl["outcome"] == "indeterminate",
                    "e_growth": cl["e_max"] - float(crow["e0"]),
                    "e_max": cl["e_max"], "e_final": cl["e_final"],
                    "A_theta_late_deg": cl["A_theta_late_deg"],
                })

            # Append archived M4_4body_direct row for unified paired table
            oc4 = str(mrow["r4_4body_outcome"])
            all_rows.append({
                "system_label": slabel, "a_out": a_out, "phase_idx": pidx,
                "theta0_deg": th0, "model": "M4_4body_direct",
                "outcome": oc4,
                "ever_captured": oc4 in ("sustained_capture", "temporary_capture"),
                "sustained_capture": oc4 == "sustained_capture",
                "temporary_capture": oc4 == "temporary_capture",
                "disrupted": oc4 == "disruption",
                "indeterminate": oc4 == "indeterminate",
                "e_growth": float("nan"), "e_max": float("nan"),
                "e_final": float(mrow["r4_4body_efin"]), "A_theta_late_deg": float("nan"),
            })

    df_disc = pd.DataFrame(all_rows).sort_values(["a_out", "model", "phase_idx"]).reset_index(drop=True)
    df_disc.to_csv(os.path.join(R5_DATA, "stageB_discriminating_16phase.csv"), index=False)

    # Summarize with exact Wilson CIs and McNemar against M4_4body_direct
    sum_rows = []
    for (slabel, a_out, mname), g in df_disc.groupby(["system_label", "a_out", "model"], sort=False):
        N = len(g)
        n_sust = int(g["sustained_capture"].sum())
        n_temp = int(g["temporary_capture"].sum())
        n_pass = int((g["outcome"] == "passage").sum())
        n_dis = int(g["disrupted"].sum())
        n_ind = int(g["indeterminate"].sum())
        n_ever = int(g["ever_captured"].sum())
        ps, lo, hi = wilson_ci(n_sust, N)
        m4 = df_disc[(df_disc["system_label"] == slabel) & (df_disc["model"] == "M4_4body_direct")].set_index("phase_idx")
        gg = g.set_index("phase_idx")
        c_m = gg.loc[m4.index, "sustained_capture"].astype(bool)
        c_4 = m4["sustained_capture"].astype(bool)
        p_mcn = exact_mcnemar_pvalue(int((c_4 & ~c_m).sum()), int((~c_4 & c_m).sum())) if mname != "M4_4body_direct" else float("nan")
        sum_rows.append({
            "system_label": slabel, "a_out": a_out, "model": mname, "N": N,
            "n_sust": n_sust, "n_temp": n_temp, "n_pass": n_pass, "n_dis": n_dis, "n_indet": n_ind,
            "n_ever": n_ever, "P_sust": ps, "P_sust_lo": lo, "P_sust_hi": hi,
            "e_final_mean": float(g["e_final"].mean()), "mcnemar_vs_4b_p": p_mcn,
        })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(os.path.join(R5_DATA, "stageB_discriminating_summary.csv"), index=False)
    print("\n=== Stage B Discriminating Summary (16 Phases Each) ===", flush=True)
    print(df_sum[["a_out", "model", "n_sust", "n_temp", "n_pass", "n_dis", "n_ever", "P_sust", "e_final_mean", "mcnemar_vs_4b_p"]].to_string(index=False), flush=True)

    wall = time.perf_counter() - t0
    with open(os.path.join(R5_DATA, "stageB_meta.json"), "w") as f:
        json.dump({
            "stage": "StageB_discriminating", "prereg_version": PREREG_R5_VERSION,
            "prereg_commit": PREREG_R5_COMMIT, "wall_sec": wall,
            "outer_extra_w_i2": outer_extra_mean, "rg_drifts_pct": rg_drifts,
        }, f, indent=2)
    print(f"\nStage B completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
