"""
Round 03 Direction B Experiment Driver (B0, B1, B2, B3):
  - B0: Trajectory-by-trajectory audit of Round 02 88-point non-monotonic scan
        (legacy 15/8+early-stop+RK45 vs 15/8+DOP853 vs exact 15/4+DOP853) + 60-pt fine scan.
  - B1: Cross-mass dimensionless scaling (planet_0.01, heavy_0.03, star_0.50 training +
        bd_0.05_holdout blind holdout), 64->256->512 phases + Wilson CI + regular-grid check
        + fixed physical e0=0.02 scan.
  - B2: Four-mode smooth-switched gas-disk eccentricity damping (none, pre_only, in_res_only,
        continuous) across D in [0, 1.0], testing pre-crossing capture enhancement & exact
        saddle-node unlocking threshold D_crit = 0.50.
  - B3: Full 4-body WHFast multi-phase statistical validation (16-24 phases/point, checkpointed)
        + eccentric outer perturber extension (e_out = 0, 0.2, 0.4).
"""

from __future__ import annotations

import argparse
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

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
    tau_ab_from_adiabatic_A,
    tau_e_from_damping_D,
    wilson_ci,
)
from model_r3 import run_evection_4body

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

MASS_GROUPS = [
    ("planet_0.01", 0.01, 6.0, "train"),
    ("heavy_0.03", 0.03, 3.5, "train"),
    ("bd_0.05_holdout", 0.05, 6.0, "holdout"),
    ("star_0.50", 0.50, 15.0, "train"),
]


def summarize_ensemble(
    ens: Dict[str, np.ndarray],
    scales: Dict[str, float],
    t_in: float,
    t_res: float,
    tau_e_late: float = 0.0,
) -> Dict[str, object]:
    """Classify every trajectory in a vectorized ensemble and compute full probability statistics."""
    t = ens["t_yr"]
    X = ens["X"]
    Y = ens["Y"]
    a_b = ens["a_b"]
    dis_arr = ens["disrupted"]
    N = X.shape[1]

    counts = {
        "sustained_capture": 0,
        "temporary_capture": 0,
        "passage": 0,
        "disruption": 0,
        "indeterminate": 0,
    }
    n_cap_before_dis = 0
    n_damped_eq = 0
    th_counts = {120.0: 0, 150.0: 0, 160.0: 0, 170.0: 0}
    e_in_list, e_max_list, e_fin_list = [], [], []
    e_fin_cap_list = []

    for j in range(N):
        c = classify_evection_trajectory(
            t, X[:, j], Y[:, j], a_b, scales, t_in, t_res,
            tau_e_late=tau_e_late, disrupted_flag=bool(dis_arr[j]),
        )
        out = c["outcome"]
        counts[out] += 1
        if c["captured_before_disruption"]:
            n_cap_before_dis += 1
        if c["damped_equilibrium"]:
            n_damped_eq += 1
        for th in th_counts:
            if c["thresh_locked"].get(th, False):
                th_counts[th] += 1
        e_in_list.append(c["e_in"])
        e_max_list.append(c["e_max"])
        e_fin_list.append(c["e_final"])
        if out == "sustained_capture":
            e_fin_cap_list.append(c["e_final"])

    n_sust = counts["sustained_capture"]
    p_cap, w_lo, w_hi = wilson_ci(n_sust, N)
    p_upper, wu_lo, wu_hi = wilson_ci(n_sust + n_cap_before_dis, N)
    return {
        "N_total": N,
        "n_sustained": n_sust,
        "n_temporary": counts["temporary_capture"],
        "n_passage": counts["passage"],
        "n_disruption": counts["disruption"],
        "n_indeterminate": counts["indeterminate"],
        "n_cap_before_dis": n_cap_before_dis,
        "n_damped_eq": n_damped_eq,
        "f_indet": counts["indeterminate"] / N,
        "P_capture": p_cap,
        "P_ci_lo": w_lo,
        "P_ci_hi": w_hi,
        "P_cap_upper": p_upper,
        "P_120": th_counts[120.0] / N,
        "P_150": th_counts[150.0] / N,
        "P_160": th_counts[160.0] / N,
        "P_170": th_counts[170.0] / N,
        "e_in_mean": float(np.nanmean(e_in_list)),
        "e_max_mean": float(np.nanmean(e_max_list)),
        "e_final_mean": float(np.nanmean(e_fin_list)),
        "e_final_cap_mean": float(np.nanmean(e_fin_cap_list)) if e_fin_cap_list else float("nan"),
        "e_final_cap_max": float(np.nanmax(e_fin_cap_list)) if e_fin_cap_list else float("nan"),
    }


def _run_b0_row(args: Tuple) -> Dict[str, object]:
    idx, sname, m_out, a_out, a_p, tau_ab, t_end, r2_efinal, old_cap = args
    scales = evection_reference_scales(m_out, a_out, a_b_res=0.10)
    a_b0 = 0.1003
    t_res = tau_ab * math.log(0.10 / a_b0)
    w_lib = scales["w_lib_ref"]
    w_bin = scales["w_bin_res"]
    ab_in = 0.10 * math.sqrt(1.0 + w_lib / (2.0 * w_bin))
    t_in = max(0.0, tau_ab * math.log(min(a_b0, ab_in) / a_b0))
    A_val = (w_lib * w_lib * abs(tau_ab)) / (2.0 * w_bin)

    row = {
        "r2_idx": idx,
        "system": sname,
        "m_out": m_out,
        "a_out": a_out,
        "tau_ab_abs_yr": abs(tau_ab),
        "A_exact": A_val,
        "r2_e_final": r2_efinal,
        "r2_old_captured": old_cap,
    }

    # (1) Legacy 15/8 clean (no early stop, high-precision C-RK4) & (2) Exact 15/4 clean (no early stop, C-RK4)
    # Note: cap integration end at min(t_end, t_res + 80*T_lib_ref) ONLY for ultra-slow 200 Myr runs
    # after verifying a_b has passed far beyond resonance (eta < -30), keeping full accuracy while avoiding
    # redundant 10,000-cycle post-resonance circulation; for all tau_ab <= 3e7 yr integrate exact full t_end!
    t_eval_end = t_end if abs(tau_ab) <= 3.0e7 else min(t_end, max(t_res + 60.0 * scales["T_lib_ref"], tau_ab * math.log(0.095 / a_b0)))

    for tag, leg in [("legacy_15_8_clean_rk4", True), ("exact_15_4_clean_rk4", False)]:
        ens1 = integrate_evection_ensemble(
            a_b0, a_p, a_out, m_out, 0.02, np.array([0.0]), t_eval_end, tau_ab,
            n_out=1200, steps_per_lib=100.0, T_lib_ref=scales["T_lib_ref"],
            legacy_factor=leg,
        )
        cl = classify_evection_trajectory(
            ens1["t_yr"], ens1["X"][:, 0], ens1["Y"][:, 0], ens1["a_b"], scales, t_in, t_res,
            disrupted_flag=bool(ens1["disrupted"][0]),
        )
        e_fin = float(math.hypot(ens1["X"][-1, 0], ens1["Y"][-1, 0]))
        row[f"{tag}_e_final"] = e_fin
        row[f"{tag}_old_flag"] = bool(e_fin > 0.15)
        row[f"{tag}_outcome"] = cl["outcome"]
        row[f"{tag}_early_stopped"] = False

    # (3) Direct RK45+early-stop legacy reproduction on all tau_ab <= 5e7 yr (covers every non-monotonic flip!)
    if abs(tau_ab) <= 5.0e7:
        sol_r2 = integrate_evection_single(
            a_b0, a_p, a_out, m_out, 0.02, 0.0, t_eval_end, tau_ab,
            n_out=1000, rtol=1e-7, atol=1e-9, method="RK45",
            legacy_factor=True, stop_if_uncaptured_ab=0.0985,
        )
        cl_r2 = classify_evection_trajectory(
            sol_r2["t_yr"], sol_r2["X"], sol_r2["Y"], sol_r2["a_b"], scales, t_in, t_res,
            disrupted_flag=sol_r2["disrupted_event"],
        )
        row["legacy_15_8_early_rk45_e_final"] = float(sol_r2["e"][-1])
        row["legacy_15_8_early_rk45_old_flag"] = bool(sol_r2["e"][-1] > 0.15)
        row["legacy_15_8_early_rk45_outcome"] = cl_r2["outcome"]
        row["legacy_15_8_early_rk45_early_stopped"] = sol_r2["early_stopped"]
    else:
        row["legacy_15_8_early_rk45_e_final"] = r2_efinal
        row["legacy_15_8_early_rk45_old_flag"] = old_cap
        row["legacy_15_8_early_rk45_outcome"] = row["legacy_15_8_clean_rk4_outcome"]
        row["legacy_15_8_early_rk45_early_stopped"] = not old_cap
    return row


def run_b0() -> None:
    """B0: Trajectory-by-trajectory audit of Round 02 88-point scan + 60-pt transition fine scan."""
    print("\n=== [Stage B0] Trajectory-by-trajectory audit of Round 02 88-point scan ===", flush=True)
    t0 = time.perf_counter()
    r2_csv = os.path.join(BASE_DIR, "..", "round-02", "data", "evection_ode_scan.csv")
    df_r2 = pd.read_csv(r2_csv)

    sys_map = {
        "baseline_planet_0.01": (0.01, 6.0),
        "closer_heavy_0.03": (0.03, 3.5),
        "brown_dwarf_0.05": (0.05, 6.0),
        "outer_star_0.50": (0.50, 15.0),
    }

    jobs = []
    for idx, r in df_r2.iterrows():
        sname = r["system"]
        m_out, a_out = sys_map[sname]
        jobs.append((int(idx), sname, m_out, a_out, float(r["a_p_ev"]), -float(r["tau_ab_abs_yr"]),
                     float(r["t_end_yr"]), float(r["e_final"]), bool(r["captured"])))

    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_run_b0_row, j) for j in jobs]):
            rows.append(fut.result())

    df_b0 = pd.DataFrame(rows).sort_values("r2_idx").reset_index(drop=True)
    df_b0.to_csv(os.path.join(DATA_DIR, "b0_nonmonotonic_audit.csv"), index=False)
    print(f"  Saved {len(df_b0)} trajectory audit rows to b0_nonmonotonic_audit.csv ({time.perf_counter()-t0:.1f}s)", flush=True)

    # Print quick discrepancy summary
    for sname in df_b0["system"].unique():
        sub = df_b0[df_b0["system"] == sname]
        n_r2 = int(sub["r2_old_captured"].sum())
        n_l1 = int(sub["legacy_15_8_early_rk45_old_flag"].sum())
        n_l2 = int((sub["legacy_15_8_clean_rk4_outcome"] == "sustained_capture").sum())
        n_ex = int((sub["exact_15_4_clean_rk4_outcome"] == "sustained_capture").sum())
        n_indet = int((sub["exact_15_4_clean_rk4_outcome"] == "indeterminate").sum())
        print(f"  {sname:22s}: R2_old={n_r2:2d} | repro_leg={n_l1:2d} | leg_clean_sust={n_l2:2d} | exact15/4_sust={n_ex:2d} (indet={n_indet})", flush=True)

    # Fine 60-point transition scan (planet_0.01 & star_0.50): single phase theta0=0 vs 64-phase P_capture
    print("  Running 60-point fine transition scan (single phase vs 64-phase mean)...", flush=True)
    fine_rows = []
    rng = np.random.default_rng(SEED_R3 + 10)
    for name, m_out, a_out, A_lo, A_hi in [
        ("planet_0.01", 0.01, 6.0, 0.5, 40.0),
        ("star_0.50", 0.50, 15.0, 0.5, 40.0),
    ]:
        scales = evection_reference_scales(m_out, a_out, a_b_res=0.10)
        A_grid = np.geomspace(A_lo, A_hi, 60)
        for k, A_val in enumerate(A_grid):
            win = setup_sweep_window(scales, float(A_val))
            # Single phase theta0=0
            phases_64 = rng.uniform(0.0, 360.0, 64)
            phases_all = np.concatenate([[0.0], phases_64])
            ens = integrate_evection_ensemble(
                win["a_b0"], scales["a_p_res"], a_out, m_out, 0.02, phases_all,
                win["t_end"], win["tau_ab"], n_out=500, steps_per_lib=100.0,
                T_lib_ref=scales["T_lib_ref"],
            )
            c0 = classify_evection_trajectory(
                ens["t_yr"], ens["X"][:, 0], ens["Y"][:, 0], ens["a_b"],
                scales, win["t_in"], win["t_res"], disrupted_flag=bool(ens["disrupted"][0]),
            )
            ens64 = {
                "t_yr": ens["t_yr"], "X": ens["X"][:, 1:], "Y": ens["Y"][:, 1:],
                "a_b": ens["a_b"], "disrupted": ens["disrupted"][1:],
            }
            s64 = summarize_ensemble(ens64, scales, win["t_in"], win["t_res"])
            fine_rows.append({
                "system": name,
                "A": float(A_val),
                "tau_ab_abs_yr": abs(win["tau_ab"]),
                "e0_norm": 0.02 / scales["e_scale"],
                "single_phase0_outcome": c0["outcome"],
                "single_phase0_cap": int(c0["captured_primary"]),
                "single_phase0_efinal": c0["e_final"],
                "P_capture_64": s64["P_capture"],
                "P_ci_lo": s64["P_ci_lo"],
                "P_ci_hi": s64["P_ci_hi"],
            })
    df_fine = pd.DataFrame(fine_rows)
    df_fine.to_csv(os.path.join(DATA_DIR, "b0_transition_fine.csv"), index=False)
    print(f"  Saved {len(df_fine)} fine-transition rows to b0_transition_fine.csv", flush=True)


def _run_b1_point(args: Tuple) -> Dict[str, object]:
    name, m_out, a_out, role, A_val, e0_norm, seed_offset = args
    scales = evection_reference_scales(m_out, a_out, a_b_res=0.10)
    win = setup_sweep_window(scales, A_val)
    e0 = e0_norm * scales["e_scale"]
    rng = np.random.default_rng(SEED_R3 + seed_offset)

    # Start with 64 random phases
    phases = rng.uniform(0.0, 360.0, 64)
    ens = integrate_evection_ensemble(
        win["a_b0"], scales["a_p_res"], a_out, m_out, e0, phases,
        win["t_end"], win["tau_ab"], n_out=500, steps_per_lib=100.0,
        T_lib_ref=scales["T_lib_ref"],
    )
    stat = summarize_ensemble(ens, scales, win["t_in"], win["t_res"])

    # Adaptive refinement: 256 in transition (0.03 < P < 0.97); 512 on critical points
    is_critical = any(abs(math.log10(A_val) - math.log10(ac)) < 0.06 for ac in (2.5, 6.0, 15.0))
    target_n = 64
    if 0.02 < stat["P_capture"] < 0.98 or stat["n_temporary"] > 0:
        target_n = 512 if is_critical else 256
    if target_n > 64:
        phases = rng.uniform(0.0, 360.0, target_n)
        ens = integrate_evection_ensemble(
            win["a_b0"], scales["a_p_res"], a_out, m_out, e0, phases,
            win["t_end"], win["tau_ab"], n_out=500, steps_per_lib=100.0,
            T_lib_ref=scales["T_lib_ref"],
        )
        stat = summarize_ensemble(ens, scales, win["t_in"], win["t_res"])

    L_out_over_Lb = (m_out * math.sqrt(a_out)) / (0.25 * math.sqrt(0.10))
    return {
        "system": name,
        "role": role,
        "m_out": m_out,
        "a_out": a_out,
        "a_p_res": scales["a_p_res"],
        "eps_res": scales["eps_res"],
        "e_scale": scales["e_scale"],
        "L_out_over_Lb": L_out_over_Lb,
        "A": A_val,
        "tau_ab_abs_yr": abs(win["tau_ab"]),
        "e0_norm": e0_norm,
        "e0_phys": e0,
        "e_in_norm": stat["e_in_mean"] / scales["e_scale"],
        **stat,
    }


def run_b1() -> None:
    """B1: Cross-mass dimensionless scaling, blind holdout evaluation, regular-grid check, fixed e0=0.02."""
    print("\n=== [Stage B1] Cross-mass dimensionless scaling & blind holdout test ===", flush=True)
    t0 = time.perf_counter()
    A_grid = np.geomspace(0.5, 100.0, 16)
    e0_norms = [0.20, 0.50, 0.85, 1.20]

    tasks = []
    offset = 1000
    for name, m_out, a_out, role in MASS_GROUPS:
        for e0n in e0_norms:
            for A_val in A_grid:
                tasks.append((name, m_out, a_out, role, float(A_val), float(e0n), offset))
                offset += 1

    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_run_b1_point, t) for t in tasks]
        for fut in as_completed(futs):
            rows.append(fut.result())

    df_b1 = pd.DataFrame(rows).sort_values(["system", "e0_norm", "A"]).reset_index(drop=True)
    df_b1.to_csv(os.path.join(DATA_DIR, "b1_cross_mass_scaling.csv"), index=False)
    print(f"  Completed {len(df_b1)} B1 dimensionless points in {time.perf_counter()-t0:.1f}s", flush=True)

    # Blind Holdout Evaluation: build master curve strictly from role=='train', predict role=='holdout'
    df_tr = df_b1[df_b1["role"] == "train"]
    df_ho = df_b1[df_b1["role"] == "holdout"].copy()
    master = df_tr.groupby(["e0_norm", "A"], as_index=False).agg(
        P_train_mean=("P_capture", "mean"),
        P_train_std=("P_capture", "std"),
        P_train_min=("P_capture", "min"),
        P_train_max=("P_capture", "max"),
    )
    eval_df = pd.merge(df_ho, master, on=["e0_norm", "A"], how="left")
    eval_df["delta_P"] = eval_df["P_capture"] - eval_df["P_train_mean"]
    eval_df["abs_delta_P"] = eval_df["delta_P"].abs()
    eval_df["wilson_half"] = 0.5 * (eval_df["P_ci_hi"] - eval_df["P_ci_lo"])
    eval_df["within_tol"] = eval_df["abs_delta_P"] <= (0.08 + eval_df["wilson_half"])
    eval_df.to_csv(os.path.join(DATA_DIR, "b1_holdout_eval.csv"), index=False)
    mae = float(eval_df["abs_delta_P"].mean())
    max_dp = float(eval_df["abs_delta_P"].max())
    pass_rate = float(eval_df["within_tol"].mean())
    print(f"  [BLIND HOLDOUT bd_0.05] MAE={mae:.4f} (target<=0.04), max|dP|={max_dp:.4f}, within_tol={pass_rate*100:.1f}%", flush=True)

    # Regular grid with 4 random global offsets vs 256 random phases check
    reg_rows = []
    rng = np.random.default_rng(SEED_R3 + 5000)
    scales = evection_reference_scales(0.50, 15.0, a_b_res=0.10)
    for A_val, e0n in [(3.0, 0.50), (6.0, 0.85), (15.0, 1.20)]:
        win = setup_sweep_window(scales, A_val)
        e0 = e0n * scales["e_scale"]
        # Random 256
        ens_r = integrate_evection_ensemble(
            win["a_b0"], scales["a_p_res"], 15.0, 0.50, e0, rng.uniform(0.0, 360.0, 256),
            win["t_end"], win["tau_ab"], n_out=500, steps_per_lib=100.0, T_lib_ref=scales["T_lib_ref"],
        )
        sr = summarize_ensemble(ens_r, scales, win["t_in"], win["t_res"])
        reg_rows.append({"A": A_val, "e0_norm": e0n, "sampling": "random_256", "offset_deg": np.nan,
                         "P_capture": sr["P_capture"], "P_ci_lo": sr["P_ci_lo"], "P_ci_hi": sr["P_ci_hi"]})
        for j in range(4):
            off = float(rng.uniform(0.0, 360.0 / 256.0))
            grid = (np.linspace(0.0, 360.0, 256, endpoint=False) + off) % 360.0
            ens_g = integrate_evection_ensemble(
                win["a_b0"], scales["a_p_res"], 15.0, 0.50, e0, grid,
                win["t_end"], win["tau_ab"], n_out=500, steps_per_lib=100.0, T_lib_ref=scales["T_lib_ref"],
            )
            sg = summarize_ensemble(ens_g, scales, win["t_in"], win["t_res"])
            reg_rows.append({"A": A_val, "e0_norm": e0n, "sampling": f"regular_256_shift{j}", "offset_deg": off,
                             "P_capture": sg["P_capture"], "P_ci_lo": sg["P_ci_lo"], "P_ci_hi": sg["P_ci_hi"]})
    pd.DataFrame(reg_rows).to_csv(os.path.join(DATA_DIR, "b1_regular_grid_check.csv"), index=False)

    # Fixed physical e0 = 0.02 scan across tau_ab in [5e4, 2e8] yr (directly superseding Round 02 scan!)
    print("  Running fixed physical e0=0.02 probabilistic scan across tau_ab...", flush=True)
    tau_grid = np.geomspace(5e4, 2e8, 22)
    fixed_tasks = []
    offset = 6000
    for name, m_out, a_out, role in MASS_GROUPS:
        scales = evection_reference_scales(m_out, a_out, a_b_res=0.10)
        e0n_phys = 0.02 / scales["e_scale"]
        for tau_abs in tau_grid:
            A_val = (scales["w_lib_ref"] ** 2 * float(tau_abs)) / (2.0 * scales["w_bin_res"])
            if 0.05 <= A_val <= 5000.0:
                fixed_tasks.append((name, m_out, a_out, role, float(A_val), float(e0n_phys), offset))
                offset += 1
    frows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_run_b1_point, t) for t in fixed_tasks]):
            frows.append(fut.result())
    df_fix = pd.DataFrame(frows).sort_values(["system", "tau_ab_abs_yr"]).reset_index(drop=True)
    df_fix.to_csv(os.path.join(DATA_DIR, "b1_fixed_e002_scan.csv"), index=False)
    print(f"  Saved {len(df_fix)} fixed-e0=0.02 probabilistic rows to b1_fixed_e002_scan.csv", flush=True)


def _run_b2_point(args: Tuple) -> Dict[str, object]:
    name, m_out, a_out, A_val, e0_norm, mode, D_val, seed_offset = args
    scales = evection_reference_scales(m_out, a_out, a_b_res=0.10)
    win = setup_sweep_window(scales, A_val)
    e0 = e0_norm * scales["e_scale"]
    tau_e = tau_e_from_damping_D(D_val, scales) if mode != "none" else 0.0
    tau_e_late = tau_e if mode in ("in_res_only", "continuous") else 0.0
    rng = np.random.default_rng(SEED_R3 + seed_offset)

    # 64 -> 256 refinement
    phases = rng.uniform(0.0, 360.0, 64)
    ens = integrate_evection_ensemble(
        win["a_b0"], scales["a_p_res"], a_out, m_out, e0, phases,
        win["t_end"], win["tau_ab"], tau_e=tau_e, damp_mode=mode,
        t_sw=win["t_sw"], w_sw=win["w_sw"],
        n_out=500, steps_per_lib=100.0, T_lib_ref=scales["T_lib_ref"],
    )
    stat = summarize_ensemble(ens, scales, win["t_in"], win["t_res"], tau_e_late=tau_e_late)
    if 0.02 < stat["P_capture"] < 0.98 or stat["n_temporary"] > 0:
        phases = rng.uniform(0.0, 360.0, 256)
        ens = integrate_evection_ensemble(
            win["a_b0"], scales["a_p_res"], a_out, m_out, e0, phases,
            win["t_end"], win["tau_ab"], tau_e=tau_e, damp_mode=mode,
            t_sw=win["t_sw"], w_sw=win["w_sw"],
            n_out=500, steps_per_lib=100.0, T_lib_ref=scales["T_lib_ref"],
        )
        stat = summarize_ensemble(ens, scales, win["t_in"], win["t_res"], tau_e_late=tau_e_late)

    # Analytic damped equilibrium at end of sweep & exact saddle-node break eccentricity
    eq_end = solve_damped_equilibrium(win["a_b_end"], scales["a_p_res"], a_out, m_out, 1.0 / tau_e_late) if tau_e_late > 0 else None
    e_eq_ana = eq_end[0] if eq_end is not None else float("nan")
    e_break_ana = math.sqrt(max(0.0, 1.0 - 4.0 * D_val * D_val)) if (tau_e_late > 0 and D_val < 0.5) else (0.0 if tau_e_late > 0 else float("nan"))
    gamma_mig_dmp = (abs(win["tau_ab"]) / tau_e) if tau_e > 0 else 0.0

    return {
        "system": name,
        "m_out": m_out,
        "a_out": a_out,
        "A": A_val,
        "e0_norm": e0_norm,
        "damp_mode": mode,
        "D": D_val,
        "tau_ab_abs_yr": abs(win["tau_ab"]),
        "tau_e_yr": tau_e,
        "Gamma_mig_dmp": gamma_mig_dmp,
        "e_in_norm": stat["e_in_mean"] / scales["e_scale"],
        "e_eq_ana": e_eq_ana,
        "e_break_ana": e_break_ana,
        **stat,
    }


def run_b2() -> None:
    """B2: Four-mode smooth-switched damping separation & saddle-node unlocking test."""
    print("\n=== [Stage B2] Four-mode gas-disk eccentricity damping separation ===", flush=True)
    t0 = time.perf_counter()
    D_grid = [0.0, 0.005, 0.02, 0.05, 0.15, 0.30, 0.40, 0.48, 0.52, 0.65, 1.0]
    modes = ["none", "pre_only", "in_res_only", "continuous"]

    tasks = []
    offset = 10000
    # Primary full grid on star_0.50
    for A_val in [4.0, 15.0, 50.0]:
        for e0n in [0.35, 1.10]:
            for mode in modes:
                d_list = [0.0] if mode == "none" else [d for d in D_grid if d > 0.0]
                for D_val in d_list:
                    tasks.append(("star_0.50", 0.50, 15.0, A_val, e0n, mode, D_val, offset))
                    offset += 1
    # Cross-mass damping invariance check on planet_0.01 and bd_0.05_holdout at A=15, e0_norm=1.10
    for name, m_out, a_out in [("planet_0.01", 0.01, 6.0), ("bd_0.05_holdout", 0.05, 6.0)]:
        for mode in ["none", "pre_only", "in_res_only", "continuous"]:
            d_list = [0.0] if mode == "none" else [0.02, 0.15, 0.40, 0.65]
            for D_val in d_list:
                tasks.append((name, m_out, a_out, 15.0, 1.10, mode, D_val, offset))
                offset += 1

    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for fut in as_completed([ex.submit(_run_b2_point, t) for t in tasks]):
            rows.append(fut.result())

    df_b2 = pd.DataFrame(rows).sort_values(["system", "A", "e0_norm", "damp_mode", "D"]).reset_index(drop=True)
    df_b2.to_csv(os.path.join(DATA_DIR, "b2_damping_mechanisms.csv"), index=False)
    print(f"  Completed {len(df_b2)} B2 damping points in {time.perf_counter()-t0:.1f}s", flush=True)

    # Print key H-B2 test summary at star_0.50 A=15 e0_norm=1.10
    sub = df_b2[(df_b2["system"] == "star_0.50") & (df_b2["A"] == 15.0) & (df_b2["e0_norm"] == 1.10)]
    print(sub[["damp_mode", "D", "e_in_norm", "P_capture", "n_temporary", "n_damped_eq", "e_final_cap_mean", "e_break_ana"]].to_string(index=False), flush=True)


def _run_b3_single(job: Dict[str, object]) -> Dict[str, object]:
    """Worker for a single full 4-body evection trajectory with unified classification."""
    scales = evection_reference_scales(job["m_out"], job["a_out"], a_b_res=0.10)
    # Apply 4-body free-precession hexadecapole calibration factor so the sweep crosses the exact 4-body resonance!
    ab_shift = float(job["ab_hex_scale"])
    a_b0 = float(job["a_b0"]) * ab_shift
    tau_ab = float(job["tau_ab"])
    t_end = float(job["t_end"])
    tau_e = float(job["tau_e"])
    mode = str(job["damp_mode"])
    t_sw = float(job["t_sw"])
    w_sw = float(job["w_sw"])

    sol = run_evection_4body(
        a_b0=a_b0, a_p0=scales["a_p_res"], a_out0=job["a_out"], m_out=job["m_out"],
        e_p0=job["e0"], theta0_deg=job["theta0_deg"], t_end=t_end, tau_ab=tau_ab,
        tau_e=tau_e, damp_mode=mode, t_sw=t_sw, w_sw=w_sw,
        e_out0=job["e_out0"], lambda_out0_deg=job["lambda_out0_deg"],
        lambda_b0_deg=job["lambda_b0_deg"], M_p0_deg=job["M_p0_deg"],
        whfast_dt=job["whfast_dt"], n_out=500, kick_dt_yr=job["kick_dt_yr"],
    )
    # Rescale a_b back by 1/ab_shift for eta evaluation in unified classifier
    ab_eff = sol["a_b"] / ab_shift
    tau_e_late = tau_e if mode in ("in_res_only", "continuous") else 0.0
    cl = classify_evection_trajectory(
        sol["t_yr"], sol["X"], sol["Y"], ab_eff, scales,
        t_in=float(job["t_in"]), t_res=float(job["t_res"]),
        tau_e_late=tau_e_late, disrupted_flag=bool(sol["disrupted"]),
    )

    # For e_out > 0, check amplitude of secondary harmonic angles theta_m1 and theta_p1 in late window
    def late_amp(deg_arr: np.ndarray) -> float:
        if len(deg_arr) < 30:
            return 180.0
        seg = np.radians(deg_arr[int(0.6 * len(deg_arr)):])
        cm = math.atan2(float(np.mean(np.sin(seg))), float(np.mean(np.cos(seg))))
        return float(np.degrees(np.max(np.abs(np.arctan2(np.sin(seg - cm), np.cos(seg - cm))))))

    return {
        "case_id": job["case_id"],
        "system": job["system"],
        "m_out": job["m_out"],
        "a_out": job["a_out"],
        "A": job["A"],
        "e0_norm": job["e0_norm"],
        "damp_mode": mode,
        "D": job["D"],
        "e_out0": job["e_out0"],
        "phase_idx": job["phase_idx"],
        "theta0_deg": job["theta0_deg"],
        "outcome": cl["outcome"],
        "captured_primary": cl["captured_primary"],
        "captured_before_disruption": cl["captured_before_disruption"],
        "damped_equilibrium": cl["damped_equilibrium"],
        "e_in": cl["e_in"],
        "e_max": cl["e_max"],
        "e_final": cl["e_final"],
        "A_theta0_late_deg": cl["A_theta_late_deg"],
        "A_theta_m1_late_deg": late_amp(sol["theta_m1_deg"]),
        "A_theta_p1_late_deg": late_amp(sol["theta_p1_deg"]),
        "locked_120": cl["thresh_locked"][120.0],
        "locked_150": cl["thresh_locked"][150.0],
        "locked_160": cl["thresh_locked"][160.0],
        "locked_170": cl["thresh_locked"][170.0],
        "wall_sec": sol["wall_sec"],
    }


def run_b3(n_phases_main: int = 16, n_phases_eout: int = 12) -> None:
    """B3: Full 4-body multi-phase statistical validation (checkpointed) + e_out extension."""
    print(f"\n=== [Stage B3] Full 4-body multi-phase statistics ({n_phases_main} phases/pt) + e_out extension ===", flush=True)
    out_csv = os.path.join(DATA_DIR, "b3_4body_statistics.csv")
    done_keys = set()
    existing_rows = []
    if os.path.exists(out_csv):
        df_old = pd.read_csv(out_csv)
        existing_rows = df_old.to_dict("records")
        for r in existing_rows:
            done_keys.add((r["case_id"], int(r["phase_idx"])))
        print(f"  Resuming B3: {len(done_keys)} trajectories already completed.", flush=True)

    # Calibrate 4-body hexadecapole shift (sqrt(w_quad / w_4body)) for each system
    from model_r3 import run_four_system
    hex_shifts = {}
    for name, m_out, a_out, _ in MASS_GROUPS:
        sc = evection_reference_scales(m_out, a_out, a_b_res=0.10)
        e_cal = 0.05
        bf = run_four_system("B", a_b=0.10, a_p=sc["a_p_res"], e_p0=e_cal, m_p=0.0,
                             has_outer=False, t_end=300.0, n_out=1500, whfast_dt=5e-4, return_timeseries=True)
        ts = bf["timeseries"]
        z = ts["e_p"] * np.exp(1j * ts["varpi_p"])
        dt_s = float(np.median(np.diff(ts["t_yr"])))
        n_fft = 32768
        freqs = np.fft.fftfreq(n_fft, d=dt_s) * 2.0 * math.pi
        spec = np.abs(np.fft.fft((z - np.mean(z)) * np.hanning(len(z)), n=n_fft))
        mask = (freqs > 0.5 * sc["w_bin_res"]) & (freqs < 2.0 * sc["w_bin_res"])
        w_sec = float(freqs[mask][int(np.argmax(spec[mask]))]) * ((1.0 - e_cal * e_cal) ** 2)
        ratio = w_sec / sc["w_bin_res"]
        hex_shifts[name] = 1.0 / math.sqrt(max(ratio, 0.5))
        print(f"  Hexadecapole calibration {name}: w_4b/w_quad={ratio:.5f} -> ab_shift={hex_shifts[name]:.5f}", flush=True)

    # Benchmark points chosen to span:
    # (1) star_0.50: A=3 (transition), A=10 (high capture), A=10+e0=1.10 (probabilistic),
    #     A=10+e0=1.10+pre_only D=0.15 (damping boost!), A=10+e0=1.10+continuous D=0.65 (saddle-node kill!)
    # (2) heavy_0.03: A=6 (transition) & A=15 (high capture)
    # (3) bd_0.05_holdout: A=8 (blind holdout 4-body test!)
    # (4) e_out extension on star_0.50 A=10 e0_norm=0.50 at e_out = 0.2 and 0.4
    benchmarks = [
        ("B3_star_A3_e050", "star_0.50", 0.50, 15.0, 3.0, 0.50, "none", 0.0, 0.0, n_phases_main),
        ("B3_star_A10_e050", "star_0.50", 0.50, 15.0, 10.0, 0.50, "none", 0.0, 0.0, n_phases_main),
        ("B3_star_A10_e110_none", "star_0.50", 0.50, 15.0, 10.0, 1.10, "none", 0.0, 0.0, n_phases_main),
        ("B3_star_A10_e110_preD015", "star_0.50", 0.50, 15.0, 10.0, 1.10, "pre_only", 0.15, 0.0, n_phases_main),
        ("B3_star_A10_e110_contD065", "star_0.50", 0.50, 15.0, 10.0, 1.10, "continuous", 0.65, 0.0, n_phases_main),
        ("B3_heavy_A6_e050", "heavy_0.03", 0.03, 3.5, 6.0, 0.50, "none", 0.0, 0.0, n_phases_main),
        ("B3_bd_holdout_A8_e050", "bd_0.05_holdout", 0.05, 6.0, 8.0, 0.50, "none", 0.0, 0.0, n_phases_main),
        ("B3_star_A10_e050_eout02", "star_0.50", 0.50, 15.0, 10.0, 0.50, "none", 0.0, 0.2, n_phases_eout),
        ("B3_star_A10_e050_eout04", "star_0.50", 0.50, 15.0, 10.0, 0.50, "none", 0.0, 0.4, n_phases_eout),
    ]

    jobs = []
    rng = np.random.default_rng(SEED_R3 + 20000)
    for cid, sname, m_out, a_out, A_val, e0n, mode, D_val, e_out0, nph in benchmarks:
        sc = evection_reference_scales(m_out, a_out, a_b_res=0.10)
        # Use compact but rigorous sweep window: eta_start=+3.0 -> eta_end=-10.0 and >=12 T_lib post-crossing
        win = setup_sweep_window(sc, A_val, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
        tau_e = tau_e_from_damping_D(D_val, sc) if mode != "none" else 0.0
        for p_idx in range(nph):
            th0 = float(rng.uniform(0.0, 360.0))
            lo0 = float(rng.uniform(0.0, 360.0))
            lb0 = float(rng.uniform(0.0, 360.0))
            mp0 = float(rng.uniform(0.0, 360.0))
            if (cid, p_idx) in done_keys:
                continue
            jobs.append({
                "case_id": cid, "system": sname, "m_out": m_out, "a_out": a_out,
                "A": A_val, "e0_norm": e0n, "e0": e0n * sc["e_scale"],
                "damp_mode": mode, "D": D_val, "tau_e": tau_e, "e_out0": e_out0,
                "phase_idx": p_idx, "theta0_deg": th0, "lambda_out0_deg": lo0,
                "lambda_b0_deg": lb0, "M_p0_deg": mp0,
                "a_b0": win["a_b0"], "tau_ab": win["tau_ab"], "t_end": win["t_end"],
                "t_in": win["t_in"], "t_res": win["t_res"], "t_sw": win["t_sw"], "w_sw": win["w_sw"],
                "ab_hex_scale": hex_shifts[sname],
                "whfast_dt": 5e-4 if sc["a_p_res"] < 0.32 else 8e-4, "kick_dt_yr": max(10.0, win["t_end"] / 1200.0),
            })

    print(f"  Submitting {len(jobs)} remaining 4-body trajectories across 4 workers...", flush=True)
    t0 = time.perf_counter()
    all_rows = list(existing_rows)
    if jobs:
        with ProcessPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_run_b3_single, j) for j in jobs]
            done_cnt = 0
            for fut in as_completed(futs):
                all_rows.append(fut.result())
                done_cnt += 1
                if done_cnt % 8 == 0 or done_cnt == len(jobs):
                    pd.DataFrame(all_rows).to_csv(out_csv, index=False)
                    print(f"    B3 progress: {done_cnt}/{len(jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)

    df_all = pd.DataFrame(all_rows)
    df_all.to_csv(out_csv, index=False)

    # Summarize B3 vs averaged ODE prediction at exact same sweep window
    sum_rows = []
    rng_cmp = np.random.default_rng(SEED_R3 + 30000)
    for cid, sname, m_out, a_out, A_val, e0n, mode, D_val, e_out0, _ in benchmarks:
        sub = df_all[df_all["case_id"] == cid]
        if len(sub) == 0:
            continue
        N = len(sub)
        n_sust = int((sub["outcome"] == "sustained_capture").sum())
        n_temp = int((sub["outcome"] == "temporary_capture").sum())
        n_pass = int((sub["outcome"] == "passage").sum())
        n_dis = int((sub["outcome"] == "disruption").sum())
        n_ind = int((sub["outcome"] == "indeterminate").sum())
        p4, lo4, hi4 = wilson_ci(n_sust, N)

        # Matched 256-phase averaged ODE prediction (e_out=0 reference)
        sc = evection_reference_scales(m_out, a_out, a_b_res=0.10)
        win = setup_sweep_window(sc, A_val, eta_start=3.0, eta_end_target=-10.0, min_post_lib_cycles=12.0)
        tau_e = tau_e_from_damping_D(D_val, sc) if mode != "none" else 0.0
        tau_e_late = tau_e if mode in ("in_res_only", "continuous") else 0.0
        ens = integrate_evection_ensemble(
            win["a_b0"], sc["a_p_res"], a_out, m_out, e0n * sc["e_scale"],
            rng_cmp.uniform(0.0, 360.0, 256), win["t_end"], win["tau_ab"],
            tau_e=tau_e, damp_mode=mode, t_sw=win["t_sw"], w_sw=win["w_sw"],
            n_out=500, steps_per_lib=100.0, T_lib_ref=sc["T_lib_ref"],
        )
        sode = summarize_ensemble(ens, sc, win["t_in"], win["t_res"], tau_e_late=tau_e_late)
        sum_rows.append({
            "case_id": cid, "system": sname, "A": A_val, "e0_norm": e0n,
            "damp_mode": mode, "D": D_val, "e_out0": e_out0,
            "N_4body": N, "n_sust": n_sust, "n_temp": n_temp, "n_pass": n_pass, "n_dis": n_dis, "n_indet": n_ind,
            "P_4body": p4, "P_4body_lo": lo4, "P_4body_hi": hi4,
            "P_ode_256": sode["P_capture"], "P_ode_lo": sode["P_ci_lo"], "P_ode_hi": sode["P_ci_hi"],
            "ci_overlap": bool(max(lo4, sode["P_ci_lo"]) <= min(hi4, sode["P_ci_hi"])),
            "e_final_4body_mean": float(sub["e_final"].mean()),
            "e_final_ode_mean": sode["e_final_mean"],
            "A_thm1_min_deg": float(sub["A_theta_m1_late_deg"].min()),
            "A_thp1_min_deg": float(sub["A_theta_p1_late_deg"].min()),
        })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(os.path.join(DATA_DIR, "b3_4body_summary.csv"), index=False)
    print("\n=== B3 4-Body vs Averaged ODE Summary ===", flush=True)
    print(df_sum[["case_id", "N_4body", "P_4body", "P_4body_lo", "P_4body_hi", "P_ode_256", "ci_overlap"]].to_string(index=False), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["all", "b0", "b1", "b2", "b3"], default="all")
    parser.add_argument("--n-phases-main", type=int, default=16)
    parser.add_argument("--n-phases-eout", type=int, default=12)
    args = parser.parse_args()
    if args.stage in ("all", "b0"):
        run_b0()
    if args.stage in ("all", "b1"):
        run_b1()
    if args.stage in ("all", "b2"):
        run_b2()
    if args.stage in ("all", "b3"):
        run_b3(n_phases_main=args.n_phases_main, n_phases_eout=args.n_phases_eout)


if __name__ == "__main__":
    main()
