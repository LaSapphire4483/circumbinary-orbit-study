"""
Round 04 Phase P2: Detuning & Calibration Audit, 4-Body Nonlinearity Curve w_4b(e),
and Fast-Phase Sensitivity Sweep (osculating_direct vs mean_matched).

Outputs:
  - round-04/data/b3_detuning_audit.csv
  - round-04/data/b3_nonlinearity_curve.csv
  - round-04/data/b3_fast_phase_check.csv
  - round-04/data/p2_meta.json
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rebound

from common_r4 import (
    G_ASTRO,
    PREREG_COMMIT,
    PREREG_VERSION,
    R4_DATA_DIR,
    SEED_R4_FAST,
    _bary_state,
    _measure_short_period_mean_state,
    _osculating_elements_rel,
    _rebind_whfast,
    build_4body_sim_osculating,
    classify_evection_r4,
    compute_r3_hex_shift,
    evection_reference_scales,
    recover_r3_initial_angles,
    run_evection_4body_r4,
    setup_sweep_window,
    solve_mean_matched_planet_state,
)


def measure_w4b_mean_matched(
    a_b: float,
    a_p_target: float,
    e_free: float,
    w_bin_approx: float,
    whfast_dt: float = 1.25e-4,
    has_outer: bool = False,
    m_out: float = 0.03,
    a_out: float = 3.5,
) -> Dict[str, float]:
    r0, v0, st = solve_mean_matched_planet_state(
        a_b0=a_b, target_a_g=a_p_target, target_e_free=e_free, target_varpi_rad=0.0,
        lambda_b0_deg=0.0, M_p0_deg=0.0, whfast_dt=whfast_dt,
    )
    sim = rebound.Simulation()
    sim.G = G_ASTRO
    sim.add(m=0.5)
    sim.add(m=0.5, a=a_b, e=0.0, f=0.0)
    sim.move_to_com()
    sim.add(m=0.0, x=float(r0[0]), y=float(r0[1]), z=0.0, vx=float(v0[0]), vy=float(v0[1]), vz=0.0)
    if has_outer:
        sim.add(m=m_out, primary=sim.com(), a=a_out, e=0.0, M=0.0)
    sim.move_to_com()
    _rebind_whfast(sim, whfast_dt)

    T_prec = 2.0 * math.pi / max(w_bin_approx, 0.05)
    t_span = max(220.0, 28.0 * T_prec)
    n_pts = 2000
    tg = np.linspace(0.0, t_span, n_pts + 1)
    ex = np.empty(n_pts + 1)
    ey = np.empty(n_pts + 1)
    a_osc = np.empty(n_pts + 1)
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
        ep = float(orb["e"])
        ap = float(orb["a"])
        if (not math.isfinite(ep)) or ep >= 0.90 or ap <= 0.0:
            disrupted = True
            ex[k:] = np.nan
            ey[k:] = np.nan
            a_osc[k:] = np.nan
            break
        ex[k] = ep * math.cos(float(orb["varpi"]))
        ey[k] = ep * math.sin(float(orb["varpi"]))
        a_osc[k] = ap

    if disrupted:
        return {
            "w_4b": float("nan"), "a_osc_mean": float("nan"),
            "n_mean": st["n_mean"], "res_e": st["residual_e_vec"], "disrupted": True,
        }

    z = ex + 1j * ey
    dt_s = float(tg[1] - tg[0])
    n_fft = 65536
    freqs = np.fft.fftfreq(n_fft, d=dt_s) * 2.0 * math.pi
    spec = np.abs(np.fft.fft((z - np.mean(z)) * np.hanning(len(z)), n=n_fft))
    mask = (freqs > 0.3 * w_bin_approx) & (freqs < 2.2 * w_bin_approx)
    ip = int(np.where(mask)[0][int(np.argmax(spec[mask]))])
    if 0 < ip < n_fft - 1:
        y0, y1, y2 = spec[ip - 1], spec[ip], spec[ip + 1]
        denom = y0 - 2.0 * y1 + y2
        w_4b = float(freqs[ip] + (0.5 * (y0 - y2) / denom if abs(denom) > 0 else 0.0) * (freqs[1] - freqs[0]))
    else:
        w_4b = float(freqs[ip])
    return {
        "w_4b": w_4b, "a_osc_mean": float(np.mean(a_osc)),
        "n_mean": st["n_mean"], "res_e": st["residual_e_vec"], "disrupted": False,
    }


def calibrate_system(label: str, m_out: float, a_out: float, A_val: float, e0_norm: float = 0.50) -> Dict[str, object]:
    sc = evection_reference_scales(m_out, a_out, a_b_res=0.10)
    ap = sc["a_p_res"]
    e0 = e0_norm * sc["e_scale"]
    n_out = sc["n_out"]
    w_zlk = sc["w_zlk_res"]
    dt_cal = 1.25e-4 if ap < 0.32 else 2.5e-4

    # R3 osculating FFT shift
    ab_sh_r3, rat_r3 = compute_r3_hex_shift(m_out, a_out, a_b_res=0.10)

    # Exact 4-body mean-matched resonance center w_4b(ab) + 0.75*w_zlk = n_out
    ab1, ab2 = 0.097, 0.103
    f1 = measure_w4b_mean_matched(ab1, ap, e0, sc["w_bin_res"], dt_cal)["w_4b"] + 0.75 * w_zlk - n_out
    f2 = measure_w4b_mean_matched(ab2, ap, e0, sc["w_bin_res"], dt_cal)["w_4b"] + 0.75 * w_zlk - n_out
    for _ in range(3):
        ab3 = ab2 - f2 * (ab2 - ab1) / (f2 - f1)
        f3 = measure_w4b_mean_matched(ab3, ap, e0, sc["w_bin_res"], dt_cal)["w_4b"] + 0.75 * w_zlk - n_out
        ab1, f1, ab2, f2 = ab2, f2, ab3, f3
    ab_res_4b = ab2
    w_res = measure_w4b_mean_matched(ab_res_4b, ap, e0, sc["w_bin_res"], dt_cal)["w_4b"]
    w_hi = measure_w4b_mean_matched(ab_res_4b * 1.005, ap, e0, sc["w_bin_res"], dt_cal)["w_4b"]
    w_lo = measure_w4b_mean_matched(ab_res_4b * 0.995, ap, e0, sc["w_bin_res"], dt_cal)["w_4b"]
    alpha_w = math.log(w_hi / w_lo) / math.log(1.005 / 0.995)

    # Also measure static hexadecapole + dotriacontapole analytical resonance center
    def w_static_ho(ab: float) -> float:
        x = (ab / ap) ** 2
        om = 1.0 - e0 * e0
        return sc["n_p"] * ((3.0 / 16.0) * x / (om**2) + (45.0 / 512.0) * (x**2) * (1.0 + 0.75 * e0 * e0) / (om**4) + (525.0 / 16384.0) * (x**3) * (1.0 + 2.5 * e0 * e0) / (om**6))

    lo, hi = 0.085, 0.115
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if w_static_ho(mid) + 0.75 * w_zlk < n_out:
            lo = mid
        else:
            hi = mid
    ab_res_ho = 0.5 * (lo + hi)

    # Measure R3 calibration detuning offset in units of resonance width eta!
    w_at_r3_ab = measure_w4b_mean_matched(0.10 * ab_sh_r3, ap, e0, sc["w_bin_res"], dt_cal)["w_4b"]
    eta_r3_bias_mean = 2.0 * (w_at_r3_ab + 0.75 * w_zlk - n_out) / sc["w_lib_ref"]

    win = setup_sweep_window(sc, A_val, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
    a_b0_cal = ab_res_4b * ((win["a_b0"] / 0.10) ** (2.0 / alpha_w))
    tau_ab_cal = win["tau_ab"] * (alpha_w / 2.0)

    return {
        "system_label": label, "m_out": m_out, "a_out": a_out, "A": A_val, "e0_norm": e0_norm,
        "a_p_res": ap, "e0": e0, "e_scale": sc["e_scale"],
        "w_bin_res_quad": sc["w_bin_res"], "w_lib_ref": sc["w_lib_ref"], "T_lib_ref": sc["T_lib_ref"],
        "rel_res_halfwidth_pct": 100.0 * (0.5 * sc["w_lib_ref"] / sc["w_bin_res"]),
        "ab_res_quad": 0.10,
        "ab_res_static_ho": ab_res_ho,
        "ab_res_r3_osc_fft": 0.10 * ab_sh_r3,
        "ab_hex_scale_r3": ab_sh_r3,
        "ab_res_4b_mean": ab_res_4b,
        "ap_over_ab_res_4b": ap / ab_res_4b,
        "w_4b_at_ab_res": w_res,
        "dlnw_dlnab_4b": alpha_w,
        "eta_bias_if_r3_ab_on_mean_orbit": eta_r3_bias_mean,
        "a_b0_ode": win["a_b0"], "tau_ab_ode": win["tau_ab"],
        "a_b0_4b_cal": a_b0_cal, "tau_ab_4b_cal": tau_ab_cal,
        "t_in": win["t_in"], "t_res": win["t_res"], "t_end": win["t_end"],
    }


def _nonlin_worker(args: Tuple) -> Dict[str, object]:
    label, m_out, a_out, ab_res, e_val = args
    sc = evection_reference_scales(m_out, a_out, a_b_res=0.10)
    ap = sc["a_p_res"]
    dt_cal = 1.25e-4 if ap < 0.32 else 2.5e-4
    res = measure_w4b_mean_matched(ab_res, ap, e_val, sc["w_bin_res"], dt_cal)
    x = (ab_res / ap) ** 2
    om = 1.0 - e_val * e_val
    w_quad = sc["n_p"] * (3.0 / 16.0) * x / (om**2)
    w_ho = sc["n_p"] * (
        (3.0 / 16.0) * x / (om**2)
        + (45.0 / 512.0) * (x**2) * (1.0 + 0.75 * e_val**2) / (om**4)
        + (525.0 / 16384.0) * (x**3) * (1.0 + 2.5 * e_val**2 + 0.625 * e_val**4) / (om**6)
    )
    return {
        "system_label": label, "m_out": m_out, "a_out": a_out,
        "a_p_res": ap, "a_b_res_4b": ab_res, "ap_over_ab": ap / ab_res,
        "e_free": e_val, "w_4b": res["w_4b"], "w_quad": w_quad, "w_static_ho": w_ho,
        "a_osc_mean": res["a_osc_mean"], "n_mean": res["n_mean"],
        "res_e": res["res_e"], "disrupted": res["disrupted"],
    }


def _fast_phase_worker(job: Dict[str, object]) -> Dict[str, object]:
    sc = evection_reference_scales(0.03, 3.5, a_b_res=0.10)
    win = setup_sweep_window(sc, 6.0, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
    init_mode = str(job["init_mode"])
    ab_res_4b = float(job["ab_res_4b"])
    alpha_w = float(job["alpha_w"])
    a_b0_cal = float(job["a_b0_cal"])
    tau_ab_cal = float(job["tau_ab_cal"])
    ab_sh_r3 = float(job["ab_sh_r3"])

    if init_mode == "osculating_direct":
        # Use R3 shifted a_b0 & tau_ab (with converged dt=1.25e-4) to isolate osculating fast-phase scatter
        a_b0_run = win["a_b0"] * ab_sh_r3
        tau_run = win["tau_ab"]
        # Measure actual mean elements at t=0 of this osculating start (perturber off)
        sim0 = build_4body_sim_osculating(
            a_b0_run, sc["a_p_res"], 3.5, 0.03, float(job["e0"]),
            float(job["theta0_deg"]), float(job["lambda_out0_deg"]),
            float(job["lambda_b0_deg"]), float(job["M_p0_deg"]),
        )
        p0, p1, pp = sim0.particles[0], sim0.particles[1], sim0.particles[2]
        _, r_c, v_c = _bary_state([p0, p1])
        st0 = _measure_short_period_mean_state(
            a_b0_run, np.array([pp.x, pp.y, 0.0]) - r_c, np.array([pp.vx, pp.vy, 0.0]) - v_c,
            float(job["lambda_b0_deg"]), whfast_dt=1.25e-4,
        )
        ab_eff_fn = lambda ab_arr: ab_arr / ab_sh_r3
    else:
        a_b0_run = a_b0_cal
        tau_run = tau_ab_cal
        st0 = None
        ab_eff_fn = lambda ab_arr: 0.10 * ((ab_arr / ab_res_4b) ** (alpha_w / 2.0))

    sol = run_evection_4body_r4(
        a_b0=a_b0_run, a_p0=sc["a_p_res"], a_out0=3.5, m_out=0.03,
        e_p0=float(job["e0"]), theta0_deg=float(job["theta0_deg"]),
        t_end=win["t_end"], tau_ab=tau_run,
        lambda_out0_deg=float(job["lambda_out0_deg"]),
        lambda_b0_deg=float(job["lambda_b0_deg"]),
        M_p0_deg=float(job["M_p0_deg"]),
        init_mode=init_mode, integrator="whfast", whfast_dt=1.25e-4,
        n_out=500, kick_dt_yr=max(10.0, win["t_end"] / 1200.0),
    )
    if st0 is None:
        st0 = sol["init_diag"]

    ab_eff = ab_eff_fn(sol["a_b"])
    cl = classify_evection_r4(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, sc,
        win["t_in"], win["t_res"], disrupted_flag=bool(sol["disrupted"]),
    )
    # Initial mean theta0 = 2*(varpi_free - lambda_out0)
    th0_mean_deg = math.degrees((2.0 * (st0["varpi_free"] - math.radians(float(job["lambda_out0_deg"])))) % (2.0 * math.pi))
    dth0_init = abs(math.degrees(math.atan2(
        math.sin(math.radians(th0_mean_deg - float(job["theta0_deg"]))),
        math.cos(math.radians(th0_mean_deg - float(job["theta0_deg"]))),
    )))
    return {
        "phase_idx": int(job["phase_idx"]),
        "fast_idx": int(job["fast_idx"]),
        "init_mode": init_mode,
        "theta0_target_deg": float(job["theta0_deg"]),
        "lambda_out0_deg": float(job["lambda_out0_deg"]),
        "lambda_b0_deg": float(job["lambda_b0_deg"]),
        "M_p0_deg": float(job["M_p0_deg"]),
        "init_a_g": float(st0["a_g"]),
        "init_a_g_err_pct": 100.0 * (float(st0["a_g"]) - sc["a_p_res"]) / sc["a_p_res"],
        "init_e_free": float(st0["e_free"]),
        "init_theta0_mean_deg": th0_mean_deg,
        "init_theta0_err_deg": dth0_init,
        "outcome": cl["outcome"],
        "ever_captured": cl["ever_captured"],
        "sustained_capture": cl["sustained_capture"],
        "temporary_capture": cl["temporary_capture"],
        "captured_before_disruption": cl["captured_before_disruption"],
        "e_in": cl["e_in"], "e_max": cl["e_max"], "e_final": cl["e_final"],
        "r_min_star_au": sol["r_min_star"],
        "A_theta_late_deg": cl["A_theta_late_deg"],
        "wall_sec": sol["wall_sec"],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== [P2.1] Exact 4-body calibration & detuning audit across 4 systems ===", flush=True)
    sys_specs = [
        ("B3_heavy_A6_e050", 0.03, 3.5, 6.0, 0.50),
        ("I2_aout4p3_A6_e050", 0.03, 4.3, 6.0, 0.50),
        ("I1_aout5p2_A6_e050", 0.03, 5.2, 6.0, 0.50),
        ("B3_star_A10_e050", 0.50, 15.0, 10.0, 0.50),
    ]
    cal_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(calibrate_system, *sp) for sp in sys_specs]
        for fut in as_completed(futs):
            r = fut.result()
            cal_rows.append(r)
            print(
                f"  {r['system_label']:20s}: a_b_res_4b={r['ab_res_4b_mean']:.6f} (R3={r['ab_res_r3_osc_fft']:.6f}), "
                f"ap/ab={r['ap_over_ab_res_4b']:.4f}, dlnw/dlnab={r['dlnw_dlnab_4b']:.4f}, "
                f"eta_bias_R3={r['eta_bias_if_r3_ab_on_mean_orbit']:+.2f}",
                flush=True,
            )
    df_cal = pd.DataFrame(cal_rows).sort_values("ap_over_ab_res_4b").reset_index(drop=True)
    df_cal.to_csv(os.path.join(R4_DATA_DIR, "b3_detuning_audit.csv"), index=False)

    print("\n=== [P2.2] Measuring exact 4-body nonlinearity curves w_4b(e) ===", flush=True)
    e_grid = [0.005, 0.015, 0.025269, 0.04, 0.055, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20]
    nl_tasks = []
    for _, row in df_cal.iterrows():
        for ev in e_grid:
            nl_tasks.append((row["system_label"], float(row["m_out"]), float(row["a_out"]), float(row["ab_res_4b_mean"]), ev))
    nl_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_nonlin_worker, t) for t in nl_tasks]):
            nl_rows.append(fut.result())
    df_nl = pd.DataFrame(nl_rows).sort_values(["ap_over_ab", "e_free"]).reset_index(drop=True)
    df_nl.to_csv(os.path.join(R4_DATA_DIR, "b3_nonlinearity_curve.csv"), index=False)
    print(f"  Saved {len(df_nl)} nonlinearity rows to b3_nonlinearity_curve.csv ({time.perf_counter()-t0:.1f}s elapsed)", flush=True)

    print("\n=== [P2.3] Fast-phase sensitivity check (2 slow phases x 8 fast phases x 2 init modes = 32 runs) ===", flush=True)
    heavy_cal = df_cal[df_cal["system_label"] == "B3_heavy_A6_e050"].iloc[0]
    rec = [r for r in recover_r3_initial_angles(("B3_heavy_A6_e050",)) if r["phase_idx"] in (0, 1)]
    rng = np.random.default_rng(SEED_R4_FAST)
    fp_jobs: List[Dict[str, object]] = []
    for r in rec:
        for f_idx in range(8):
            lb0 = float(rng.uniform(0.0, 360.0))
            mp0 = float(rng.uniform(0.0, 360.0))
            for mode in ("osculating_direct", "mean_matched"):
                fp_jobs.append({
                    "phase_idx": r["phase_idx"], "fast_idx": f_idx, "init_mode": mode,
                    "theta0_deg": r["theta0_deg"], "lambda_out0_deg": r["lambda_out0_deg"],
                    "e0": r["e0"], "lambda_b0_deg": lb0, "M_p0_deg": mp0,
                    "ab_res_4b": float(heavy_cal["ab_res_4b_mean"]),
                    "alpha_w": float(heavy_cal["dlnw_dlnab_4b"]),
                    "a_b0_cal": float(heavy_cal["a_b0_4b_cal"]),
                    "tau_ab_cal": float(heavy_cal["tau_ab_4b_cal"]),
                    "ab_sh_r3": float(heavy_cal["ab_hex_scale_r3"]),
                })

    fp_csv = os.path.join(R4_DATA_DIR, "b3_fast_phase_check.csv")
    fp_rows = []
    t_fp = time.perf_counter()
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_fast_phase_worker, j) for j in fp_jobs]
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            fp_rows.append(res)
            if idx % 8 == 0 or idx == len(fp_jobs):
                pd.DataFrame(fp_rows).sort_values(["phase_idx", "init_mode", "fast_idx"]).to_csv(fp_csv, index=False)
                print(f"  Fast-phase progress: {idx}/{len(fp_jobs)} ({time.perf_counter()-t_fp:.1f}s)", flush=True)

    df_fp = pd.DataFrame(fp_rows).sort_values(["phase_idx", "init_mode", "fast_idx"]).reset_index(drop=True)
    df_fp.to_csv(fp_csv, index=False)
    for mode in ("osculating_direct", "mean_matched"):
        sub = df_fp[df_fp["init_mode"] == mode]
        print(
            f"  Mode {mode:18s}: a_g_err_pct=[{sub['init_a_g_err_pct'].min():+.2f}%, {sub['init_a_g_err_pct'].max():+.2f}%], "
            f"e_free=[{sub['init_e_free'].min():.4f}, {sub['init_e_free'].max():.4f}], "
            f"th0_err_max={sub['init_theta0_err_deg'].max():.1f} deg, "
            f"outcomes={sub['outcome'].value_counts().to_dict()}",
            flush=True,
        )

    wall = time.perf_counter() - t0
    with open(os.path.join(R4_DATA_DIR, "p2_meta.json"), "w") as f:
        json.dump({"stage": "P2_detuning_nonlinearity_fastphase", "prereg_version": PREREG_VERSION, "prereg_commit": PREREG_COMMIT, "wall_sec": wall}, f, indent=2)
    print(f"\nPhase P2 completed in {wall:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
