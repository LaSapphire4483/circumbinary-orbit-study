"""
Round 03 Pre-Production Validation Suite (V-R3-1 through V-R3-5) + Timing Pilot.
Saves results to round-03/data/validation_r3_results.csv and round-03/data/timing_pilot_r3.csv.
"""

from __future__ import annotations

import math
import os
import time
from typing import Dict, List

import numpy as np
import pandas as pd

from evection_r3 import (
    SEED_R3,
    classify_evection_trajectory,
    evection_reference_scales,
    integrate_evection_ensemble,
    integrate_evection_single,
    setup_sweep_window,
    solve_damped_equilibrium,
    tau_e_from_damping_D,
)
from model_r3 import M_EARTH, run_evection_4body, run_four_system, run_megno_point

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)


def measure_libration_period(t: np.ndarray, X: np.ndarray, Y: np.ndarray) -> float:
    """Measure small-amplitude libration period from theta = 2*atan2(Y, X) oscillation around pi."""
    th = np.arctan2(np.sin(2.0 * np.arctan2(Y, X)), np.cos(2.0 * np.arctan2(Y, X)))
    # Shift so pi -> 0
    dth = np.arctan2(np.sin(th - math.pi), np.cos(th - math.pi))
    dth = dth - np.mean(dth)
    # Find upward zero crossings
    crossings = []
    for i in range(len(dth) - 1):
        if dth[i] <= 0.0 and dth[i + 1] > 0.0:
            frac = -dth[i] / max(dth[i + 1] - dth[i], 1e-15)
            crossings.append(t[i] + frac * (t[i + 1] - t[i]))
    if len(crossings) < 2:
        return float("nan")
    return float(np.median(np.diff(crossings)))


def run_v_r3_1() -> List[Dict[str, object]]:
    """V-R3-1a: Libration period 15/4 vs 15/8 vs full 4-body N-body; V-R3-1b: vectorized RK4 vs DOP853."""
    print("[V-R3-1] Checking exact A_ev=15/4 vs legacy 15/8 vs full 4-body libration period & RK4 vs DOP853...", flush=True)
    scales = evection_reference_scales(0.50, 15.0, a_b_res=0.10)
    ap_test = scales["a_p_res"]
    # Static deep-resonance 4-body island (accounting for +4.29% hexadecapole shift at a_b/a_p=0.20)
    ab_test = 0.0955
    e0_test = 0.145
    t_test = 8000.0

    sol_4body = run_evection_4body(
        ab_test, ap_test, 15.0, 0.50, e0_test, 185.0, t_test, tau_ab=0.0,
        whfast_dt=5e-4, n_out=800, kick_dt_yr=200.0,
    )
    # Smooth over outer-star synodic period (47.5 yr ~ 5 samples) to isolate secular libration period
    th4 = np.arctan2(np.sin(np.radians(sol_4body["theta0_deg"]) - math.pi),
                     np.cos(np.radians(sol_4body["theta0_deg"]) - math.pi))
    dth_s = np.convolve(th4 - np.mean(th4), np.ones(9) / 9.0, mode="valid")
    t_s = sol_4body["t_yr"][4:-4]
    cr = [t_s[i] + (-dth_s[i] / (dth_s[i + 1] - dth_s[i])) * (t_s[i + 1] - t_s[i])
          for i in range(len(dth_s) - 1) if dth_s[i] <= 0.0 and dth_s[i + 1] > 0.0]
    T_4body = float(np.median(np.diff(cr)))
    e_mean = float(np.mean(sol_4body["e"]))

    # Compare against exact (15/4) and legacy (15/8) analytical libration periods at same e_mean & 4-body free w_bin
    w_b = scales["w_bin_res"] * ((ab_test / 0.10) ** 2) * 1.04289
    w_z = scales["w_zlk_res"]
    om_exact = math.sqrt(2.0 * (4.0 * w_b * e_mean / ((1.0 - e_mean**2) ** 3)) * (3.75 * w_z * e_mean * math.sqrt(1.0 - e_mean**2)))
    om_legacy = math.sqrt(2.0 * (4.0 * w_b * e_mean / ((1.0 - e_mean**2) ** 3)) * (1.875 * w_z * e_mean * math.sqrt(1.0 - e_mean**2)))
    T_exact = 2.0 * math.pi / om_exact
    T_legacy = 2.0 * math.pi / om_legacy
    rel_err_exact = abs(T_exact - T_4body) / T_4body
    rel_err_legacy = abs(T_legacy - T_4body) / T_4body
    pass_1a = bool(math.isfinite(rel_err_exact) and rel_err_exact < 0.05)

    # V-R3-1b: Vectorized RK4 vs DOP853 on a dynamic sweep across 8 phases
    win = setup_sweep_window(scales, A_param=15.0)
    phases = np.linspace(0.0, 315.0, 8)
    e0 = 0.5 * scales["e_scale"]
    ens = integrate_evection_ensemble(
        win["a_b0"], ap_test, 15.0, 0.50, e0, phases, win["t_end"], win["tau_ab"],
        n_out=400, steps_per_lib=120.0, T_lib_ref=scales["T_lib_ref"],
    )
    max_xy_err = 0.0
    for idx, ph in enumerate(phases):
        ref = integrate_evection_single(
            win["a_b0"], ap_test, 15.0, 0.50, e0, float(ph), win["t_end"], win["tau_ab"],
            n_out=400, rtol=1e-12, atol=1e-14, method="DOP853",
        )
        err_x = float(np.max(np.abs(ens["X"][:, idx] - ref["X"])))
        err_y = float(np.max(np.abs(ens["Y"][:, idx] - ref["Y"])))
        max_xy_err = max(max_xy_err, err_x, err_y)
    pass_1b = bool(max_xy_err < 1e-5)

    print(f"  T_lib: exact(15/4)={T_exact:.2f} yr, 4body={T_4body:.2f} yr (err={rel_err_exact*100:.2f}%), legacy(15/8)={T_legacy:.2f} yr (err={rel_err_legacy*100:.2f}%)", flush=True)
    print(f"  Vectorized RK4 vs DOP853 max |dX,dY| = {max_xy_err:.3e}", flush=True)

    return [
        {
            "check_id": "V-R3-1a",
            "description": "Exact A_ev=15/4 vs 4-body N-body libration period (and legacy 15/8 audit)",
            "metric_value": rel_err_exact,
            "threshold": 0.05,
            "passed": pass_1a,
            "notes": f"T_exact={T_exact:.2f}yr, T_4body={T_4body:.2f}yr, T_legacy={T_legacy:.2f}yr (legacy_err={rel_err_legacy*100:.1f}%)",
        },
        {
            "check_id": "V-R3-1b",
            "description": "Vectorized RK4 ensemble vs DOP853 (1e-12/1e-14) max state error",
            "metric_value": max_xy_err,
            "threshold": 1e-5,
            "passed": pass_1b,
            "notes": "8 phases at star_0.50 A=15 e0=0.5*e_scale",
        },
    ]


def run_v_r3_2() -> Dict[str, object]:
    """V-R3-2: Synthetic trajectory unit tests for all 5 outcomes + slow-circulation trap + damped eq."""
    print("[V-R3-2] Running unified classifier synthetic unit tests...", flush=True)
    scales = evection_reference_scales(0.50, 15.0, a_b_res=0.10)
    T_lib = scales["T_lib_ref"]
    t = np.linspace(0.0, 25.0 * T_lib, 1500)
    a_b = np.linspace(0.105, 0.090, len(t))
    t_in, t_res = 2.0 * T_lib, 3.0 * T_lib

    tests = []

    # 1. Sustained capture: e grows to 0.30, theta librates around pi with amplitude 30 deg
    e1 = 0.05 + 0.25 * (t / t[-1])
    th1_1 = 0.5 * (math.pi + math.radians(30.0) * np.sin(2.0 * math.pi * t / T_lib))
    r1 = classify_evection_trajectory(t, e1 * np.cos(th1_1), e1 * np.sin(th1_1), a_b, scales, t_in, t_res)
    tests.append(("sustained_capture", r1["outcome"], r1["outcome"] == "sustained_capture"))

    # 2. Temporary capture: locks for 6*T_lib after t_in then circulates
    th2 = np.where((t >= t_in) & (t <= t_in + 6.0 * T_lib),
                   math.pi + math.radians(25.0) * np.sin(2.0 * math.pi * t / (0.8 * T_lib)),
                   math.pi + 2.0 * math.pi * 1.5 * (t - t_in) / T_lib)
    e2 = np.full_like(t, 0.12)
    r2 = classify_evection_trajectory(t, e2 * np.cos(0.5 * th2), e2 * np.sin(0.5 * th2), a_b, scales, t_in, t_res)
    tests.append(("temporary_capture", r2["outcome"], r2["outcome"] == "temporary_capture"))

    # 3. Passage (slow circulation trap: monotonic slow drift -> must NOT be capture)
    th3 = 2.0 * math.pi * (0.25 * t / T_lib)
    e3 = np.full_like(t, 0.05)
    r3 = classify_evection_trajectory(t, e3 * np.cos(0.5 * th3), e3 * np.sin(0.5 * th3), a_b, scales, t_in, t_res)
    tests.append(("passage_slow_circ", r3["outcome"], r3["outcome"] == "passage"))

    # 4. Disruption after capture
    e4 = np.minimum(0.95, 0.05 + 0.92 * (t / t[-1]))
    th4 = math.pi + math.radians(20.0) * np.sin(2.0 * math.pi * t / (0.7 * T_lib))
    r4 = classify_evection_trajectory(t, e4 * np.cos(0.5 * th4), e4 * np.sin(0.5 * th4), a_b, scales, t_in, t_res)
    tests.append(("disruption_after_cap", f"{r4['outcome']}|prior={r4['captured_before_disruption']}",
                  r4["outcome"] == "disruption" and r4["captured_before_disruption"] is True))

    # 5. Indeterminate (too short post-crossing span < 8 T_lib_ref)
    t_short = np.linspace(0.0, 6.0 * T_lib, 400)
    ab_short = np.linspace(0.105, 0.095, len(t_short))
    e5 = np.full_like(t_short, 0.10)
    th5 = math.pi + math.radians(15.0) * np.sin(2.0 * math.pi * t_short / T_lib)
    r5 = classify_evection_trajectory(t_short, e5 * np.cos(0.5 * th5), e5 * np.sin(0.5 * th5), ab_short, scales, 1.0 * T_lib, 2.0 * T_lib)
    tests.append(("indeterminate_short", r5["outcome"], r5["outcome"] == "indeterminate"))

    # 6. Damped equilibrium lock
    tau_e = tau_e_from_damping_D(0.20, scales)
    eq = solve_damped_equilibrium(0.090, scales["a_p_res"], 15.0, 0.50, 1.0 / tau_e)
    assert eq is not None
    e_eq, th_eq = eq
    e6 = np.full_like(t, e_eq)
    th6 = np.full_like(t, th_eq) + math.radians(2.0) * np.sin(2.0 * math.pi * t / T_lib)
    r6 = classify_evection_trajectory(t, e6 * np.cos(0.5 * th6), e6 * np.sin(0.5 * th6), a_b, scales, t_in, t_res, tau_e_late=tau_e)
    tests.append(("damped_eq_lock", f"{r6['outcome']}|deq={r6['damped_equilibrium']}",
                  r6["outcome"] == "sustained_capture" and r6["damped_equilibrium"] is True))

    n_ok = sum(1 for _, _, ok in tests if ok)
    acc = n_ok / len(tests)
    print(f"  Classifier unit tests: {n_ok}/{len(tests)} passed ({tests})", flush=True)
    return {
        "check_id": "V-R3-2",
        "description": "Synthetic trajectory unit tests (5 outcomes + slow-circ trap + damped eq)",
        "metric_value": acc,
        "threshold": 1.0,
        "passed": bool(n_ok == len(tests)),
        "notes": "; ".join(f"{name}={got}" for name, got, _ in tests),
    }


def run_v_r3_3() -> List[Dict[str, object]]:
    """V-R3-3: Split-step eccentricity damping accuracy (isolated single star) + 4-body step-halving convergence."""
    print("[V-R3-3] Checking split-step eccentricity damping & 4-body step-halving convergence...", flush=True)
    e0 = 0.20
    tau_e = 5000.0
    t_end = 5000.0
    sol_d = run_evection_4body(
        a_b0=0.0, a_p0=1.0, a_out0=100.0, m_out=0.0,
        e_p0=e0, theta0_deg=0.0, t_end=t_end, tau_ab=0.0,
        tau_e=tau_e, damp_mode="continuous", whfast_dt=1e-3, n_out=200, kick_dt_yr=2.0,
    )
    e_exp = e0 * math.exp(-t_end / tau_e)
    rel_e_err = abs(float(sol_d["e"][-1]) - e_exp) / e_exp
    da_err = float(np.max(np.abs(sol_d["a_p"] - 1.0)))
    pass_3a = bool(rel_e_err < 1e-5 and da_err < 1e-5)

    # Step-halving convergence on a smooth captured 4-body libration (non-separatrix, 5 kyr)
    scales = evection_reference_scales(0.50, 15.0, a_b_res=0.10)
    r_dt1 = run_evection_4body(
        0.0955, scales["a_p_res"], 15.0, 0.50, 0.145, 185.0, 5000.0, tau_ab=-1e6,
        whfast_dt=5e-4, n_out=200, kick_dt_yr=10.0,
    )
    r_dt2 = run_evection_4body(
        0.0955, scales["a_p_res"], 15.0, 0.50, 0.145, 185.0, 5000.0, tau_ab=-1e6,
        whfast_dt=2.5e-4, n_out=200, kick_dt_yr=10.0,
    )
    de_step = abs(float(np.max(r_dt1["e"])) - float(np.max(r_dt2["e"])))
    pass_3b = bool(de_step < 5e-4)

    print(f"  Damping check (isolated): e_final={sol_d['e'][-1]:.8f} vs exp={e_exp:.8f} (rel_err={rel_e_err:.3e}, max|da|={da_err:.3e})", flush=True)
    print(f"  4-body step-halving (5e-4 vs 2.5e-4): |de_max| = {de_step:.3e}", flush=True)
    return [
        {
            "check_id": "V-R3-3a",
            "description": "Split-step eccentricity damping accuracy vs analytical exp(-t/tau_e)",
            "metric_value": rel_e_err,
            "threshold": 1e-5,
            "passed": pass_3a,
            "notes": f"e_final={sol_d['e'][-1]:.8f}, e_exp={e_exp:.8f}, max|da|={da_err:.3e}",
        },
        {
            "check_id": "V-R3-3b",
            "description": "4-body evection WHFast step-halving convergence (5e-4 vs 2.5e-4)",
            "metric_value": de_step,
            "threshold": 5e-4,
            "passed": pass_3b,
            "notes": f"e_max(5e-4)={np.max(r_dt1['e']):.6f}, e_max(2.5e-4)={np.max(r_dt2['e']):.6f}",
        },
    ]


def run_v_r3_4() -> Dict[str, object]:
    """V-R3-4: REBOUND MEGNO benchmark (quasi-periodic deep window vs chaotic escape)."""
    print("[V-R3-4] Running REBOUND MEGNO benchmark...", flush=True)
    m_qp = run_megno_point("binary", a_b=0.10, i_out_deg=65.0, t_end=20000.0, whfast_dt=1e-3, n_check=100)
    m_ch = run_megno_point("binary", a_b=0.49, i_out_deg=65.0, t_end=5000.0, whfast_dt=1e-3, n_check=100)
    ok_qp = 1.8 <= m_qp["megno"] <= 2.2
    ok_ch = m_ch["chaotic_megno"] and (m_ch["escaped"] or m_ch["megno"] > 10.0)
    print(f"  MEGNO deep window (a_b=0.10): <Y>={m_qp['megno']:.4f}; escape edge (a_b=0.49): <Y>={m_ch['megno']:.4f}, esc={m_ch['escaped']}", flush=True)
    return {
        "check_id": "V-R3-4",
        "description": "MEGNO benchmark: quasi-periodic deep window (<Y>~2) vs chaotic escape (<Y>>>10)",
        "metric_value": float(m_qp["megno"]),
        "threshold": 2.2,
        "passed": bool(ok_qp and ok_ch),
        "notes": f"a_b=0.10 <Y>={m_qp['megno']:.4f}; a_b=0.49 <Y>={m_ch['megno']:.2f}, esc={m_ch['escaped']}",
    }


def run_v_r3_5() -> Dict[str, object]:
    """V-R3-5: Direction A perturber-off free precession calibration (S1 & S3) using nonsingular FFT + conservation."""
    print("[V-R3-5] Checking Direction A perturber-off free precession match & conservation...", flush=True)
    b_s1 = run_four_system("B", a_b=0.10, m_p=1.0 * M_EARTH, has_outer=False, t_end=10000.0, n_out=500, whfast_dt=5e-4)
    c_s1 = run_four_system("C", a_c=0.50, m_c=0.005813, m_p=1.0 * M_EARTH, has_outer=False, t_end=10000.0, n_out=500)
    b_s3 = run_four_system("B", a_b=0.035, m_p=1.0 * M_EARTH, has_outer=False, t_end=20000.0, n_out=500, whfast_dt=5e-4)
    c_s3 = run_four_system("C", a_c=0.60, m_c=0.0003658, m_p=1.0 * M_EARTH, has_outer=False, t_end=20000.0, n_out=500)

    # Use nonsingular FFT dominant frequency dom_freq_p (immune to short-period synodic varpi jumps)
    mis_s1 = abs(c_s1["dom_freq_p"] - b_s1["dom_freq_p"]) / abs(b_s1["dom_freq_p"])
    mis_s3 = abs(c_s3["dom_freq_p"] - b_s3["dom_freq_p"]) / abs(b_s3["dom_freq_p"])
    max_dE = max(b_s1["max_dE_rel"], c_s1["max_dE_rel"], b_s3["max_dE_rel"], c_s3["max_dE_rel"])
    max_dL = max(b_s1["max_dL_rel"], c_s1["max_dL_rel"], b_s3["max_dL_rel"], c_s3["max_dL_rel"])
    passed = bool(mis_s1 < 0.06 and mis_s3 < 0.05 and max_dE < 1e-10 and max_dL < 1e-11)

    print(f"  S1 dom_freq: B={b_s1['dom_freq_p']:.6e}, C={c_s1['dom_freq_p']:.6e} (mismatch={mis_s1*100:.2f}%)", flush=True)
    print(f"  S3 dom_freq: B={b_s3['dom_freq_p']:.6e}, C={c_s3['dom_freq_p']:.6e} (mismatch={mis_s3*100:.2f}%)", flush=True)
    print(f"  Conservation: max_dE={max_dE:.3e}, max_dL={max_dL:.3e}", flush=True)
    return {
        "check_id": "V-R3-5",
        "description": "Direction A perturber-off free-precession match (nonsingular FFT) & conservation",
        "metric_value": max(mis_s1, mis_s3),
        "threshold": 0.06,
        "passed": passed,
        "notes": f"S1_mis={mis_s1*100:.2f}%, S3_mis={mis_s3*100:.2f}%, max_dE={max_dE:.2e}, max_dL={max_dL:.2e}",
    }


def run_timing_pilot() -> pd.DataFrame:
    """Measure wall-clock cost per task category to calibrate compute budget."""
    print("[Timing Pilot] Measuring unit wall-clock costs...", flush=True)
    rows = []

    # 1. Averaged 256-phase evection ensemble
    scales = evection_reference_scales(0.50, 15.0, a_b_res=0.10)
    win = setup_sweep_window(scales, A_param=15.0)
    rng = np.random.default_rng(SEED_R3)
    t0 = time.perf_counter()
    integrate_evection_ensemble(
        win["a_b0"], scales["a_p_res"], 15.0, 0.50, 0.5 * scales["e_scale"],
        rng.uniform(0.0, 360.0, 256), win["t_end"], win["tau_ab"],
        n_out=500, steps_per_lib=60.0, T_lib_ref=scales["T_lib_ref"],
    )
    dt_ode256 = time.perf_counter() - t0
    rows.append({"task": "averaged_ode_256phases", "unit_wall_sec": dt_ode256, "notes": "star_0.50 A=15 vectorized RK4"})

    # 2. Single 4-body evection sweep (star_0.50 A=10, ~45 kyr)
    win10 = setup_sweep_window(scales, A_param=10.0)
    r4b = run_evection_4body(
        win10["a_b0"], scales["a_p_res"], 15.0, 0.50, 0.5 * scales["e_scale"],
        45.0, win10["t_end"], win10["tau_ab"], whfast_dt=5e-4, n_out=400, kick_dt_yr=10.0,
    )
    rows.append({"task": "evection_4body_star_A10", "unit_wall_sec": r4b["wall_sec"], "notes": f"t_end={win10['t_end']:.0f}yr, dt=5e-4"})

    # 3. Direction A 60 kyr B, C, D runs
    for st in ("B", "C", "D"):
        ra = run_four_system(st, a_b=0.10, a_c=0.50, m_c=0.005813, m_p=1.0 * M_EARTH,
                             has_outer=True, t_end=60000.0, n_out=600, whfast_dt=5e-4)
        rows.append({"task": f"dirA_60kyr_sys{st}", "unit_wall_sec": ra["wall_sec"], "notes": f"e_p_max={ra['e_p_max']:.4f}"})

    # 4. MEGNO 60 kyr binary
    rm = run_megno_point("binary", a_b=0.10, i_out_deg=65.0, t_end=60000.0, whfast_dt=1e-3, n_check=200)
    rows.append({"task": "megno_60kyr_binary", "unit_wall_sec": rm["wall_sec"], "notes": f"<Y>={rm['megno']:.3f}"})

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA_DIR, "timing_pilot_r3.csv"), index=False)
    print(df.to_string(index=False), flush=True)
    return df


def main():
    val_rows = []
    val_rows.extend(run_v_r3_1())
    val_rows.append(run_v_r3_2())
    val_rows.extend(run_v_r3_3())
    val_rows.append(run_v_r3_4())
    val_rows.append(run_v_r3_5())

    df_val = pd.DataFrame(val_rows)
    df_val.to_csv(os.path.join(DATA_DIR, "validation_r3_results.csv"), index=False)
    print("\n=== Round 03 Validation Summary ===", flush=True)
    print(df_val[["check_id", "metric_value", "threshold", "passed", "notes"]].to_string(index=False), flush=True)
    n_pass = int(df_val["passed"].sum())
    print(f"PASSED {n_pass}/{len(df_val)} checks.", flush=True)

    if n_pass == len(df_val):
        run_timing_pilot()
    else:
        raise RuntimeError("Validation failed! Fix before running production experiments.")


if __name__ == "__main__":
    main()
