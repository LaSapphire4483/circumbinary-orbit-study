"""
Round 05 Stage 3 (Neon Independent) — Task C: Single-Spike Sensitivity Test on V1 (4.0 AU).
Uses frozen Stage 2 v1_2d_surface.csv, 16 phases, and frozen M2 rules, modifying ONLY
the single knot at a_b = 0.09693725094615752 AU, e = 0.225 across 4 rules (64 ODE runs):
  1. baseline   : original measured w_4b
  2. linear_e2  : linear interpolation in e^2 using e=0.20 and e=0.25 at same a_b
  3. linear_ab  : linear interpolation in a_b using immediate neighbors at e=0.225
  4. flat_e020  : flat extension using e=0.20 value at same a_b
Tracks cell visits, flags the e=0.25 calibration residual, and compares row-by-row with
Codex's round-05/stage-2/cross-review/peak.csv AFTER independent computation.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S3_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S3_DATA = os.path.join(S3_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S3_DIR, "..", "..", ".."))
S2_SRC = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "src")
S2_DATA = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data")
CODEX_PEAK = os.path.join(REPO_ROOT, "round-05", "stage-2", "cross-review", "peak.csv")
os.makedirs(S3_DATA, exist_ok=True)

for _p in (S2_SRC,):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from common_r5s2 import (  # noqa: E402
    classify_evection_r4,
    compute_unwrapped_theta_deg,
    evection_reference_scales,
    integrate_model_ode_audited,
    make_2d_interpolator_audited,
)

TARGET_AB = 0.09693725094615752
TARGET_E = 0.225


def main() -> None:
    t0 = time.perf_counter()
    with open(os.path.join(S2_DATA, "v1_calibration.json")) as f:
        cal = json.load(f)
    df_s_orig = pd.read_csv(os.path.join(S2_DATA, "v1_2d_surface.csv"))
    df_init = pd.read_csv(os.path.join(S2_DATA, "v1_16phase_initial_states.csv")).sort_values("phase_idx")

    # Locate target knot and neighbors
    ab_vals = np.sort(df_s_orig["a_b"].unique())
    idx_ab = int(np.argmin(np.abs(ab_vals - TARGET_AB)))
    ab_exact = float(ab_vals[idx_ab])
    assert abs(ab_exact - TARGET_AB) < 1e-12, f"Expected {TARGET_AB}, got {ab_exact}"
    ab_lo = float(ab_vals[idx_ab - 1])
    ab_hi = float(ab_vals[idx_ab + 1])

    def get_row(ab: float, ev: float) -> pd.Series:
        m = np.isclose(df_s_orig["a_b"], ab, atol=1e-12) & np.isclose(df_s_orig["e_free"], ev, atol=1e-12)
        return df_s_orig[m].iloc[0]

    r_base = get_row(ab_exact, TARGET_E)
    r_e20 = get_row(ab_exact, 0.20)
    r_e25 = get_row(ab_exact, 0.25)
    r_ablo = get_row(ab_lo, TARGET_E)
    r_abhi = get_row(ab_hi, TARGET_E)

    w_base = float(r_base["w_4b"])
    w_e20 = float(r_e20["w_4b"])
    w_e25 = float(r_e25["w_4b"])
    w_ablo = float(r_ablo["w_4b"])
    w_abhi = float(r_abhi["w_4b"])

    # Exact linear interpolation formulas
    w_lin_e2 = w_e20 + (w_e25 - w_e20) * (TARGET_E**2 - 0.20**2) / (0.25**2 - 0.20**2)
    w_lin_ab = w_ablo + (w_abhi - w_ablo) * (ab_exact - ab_lo) / (ab_hi - ab_lo)
    w_flat = w_e20

    rules = [
        ("baseline", w_base),
        ("linear_e2", w_lin_e2),
        ("linear_ab", w_lin_ab),
        ("flat_e020", w_flat),
    ]

    e25_residual_flag = {
        "a_b": ab_exact,
        "e_free": 0.25,
        "w_4b": w_e25,
        "res_ag_rel": float(r_e25["res_ag_rel"]),
        "res_e": float(r_e25["res_e"]),
        "disrupted": bool(r_e25["disrupted"]),
        "note": "Non-negligible short-window calibration residual at e=0.25; linear_e2 is strictly a sensitivity substitution, not physical truth.",
    }
    print("=== [Task C] Target Knot & e=0.25 Residual Audit ===")
    print(f"  Target knot: a_b={ab_exact:.17f}, e={TARGET_E}")
    print(f"  e=0.25 knot: w={w_e25:.6f}, res_ag_rel={e25_residual_flag['res_ag_rel']:.3e}, res_e={e25_residual_flag['res_e']:.3e}")
    for rname, wval in rules:
        print(f"  Rule {rname:10s}: w_knot = {wval:.9f} rad/yr")

    # Dummy 1D interpolator (unused by M2_emp2D_nonsep)
    g_res = df_s_orig[np.isclose(df_s_orig["a_b"], cal["ab_res_4b_mean"]) & np.isfinite(df_s_orig["w_4b"])].sort_values("e_free")
    dummy_1d = PchipInterpolator(np.concatenate([[0.0], g_res["e_free"].to_numpy()**2]), np.concatenate([[g_res["w_4b"].iloc[0]], g_res["w_4b"].to_numpy()]), extrapolate=True)

    sc = evection_reference_scales(0.03, 4.0, a_b_res=0.10)
    rows = []

    for rname, w_sub in rules:
        df_mod = df_s_orig.copy()
        mask_k = np.isclose(df_mod["a_b"], ab_exact, atol=1e-12) & np.isclose(df_mod["e_free"], TARGET_E, atol=1e-12)
        assert int(mask_k.sum()) == 1
        df_mod.loc[mask_k, "w_4b"] = w_sub

        interp_2d, ab_grid, e2_grid, meas_max_e2, _ = make_2d_interpolator_audited(df_mod, "V1_aout4p0_A6_e050")

        # Identify indices of target knot in (ab_grid, e2_grid)
        ia_k = int(np.argmin(np.abs(ab_grid - ab_exact)))
        je_k = int(np.argmin(np.abs(e2_grid - TARGET_E**2)))

        for _, irow in df_init.iterrows():
            pidx = int(irow["phase_idx"])
            th0 = float(irow["theta0_deg"])
            sol = integrate_model_ode_audited(
                "M2_emp2D_nonsep",
                4.0,
                cal,
                th0,
                dummy_1d,
                0.04,
                dummy_1d,
                0.0625,
                interp_2d,
                ab_grid,
                float(e2_grid[-1]),
                meas_max_e2,
                n_out=500,
            )
            cl = classify_evection_r4(
                sol["t_yr"], sol["X"], sol["Y"], sol["a_b_eff"], sc,
                cal["t_in"], cal["t_res"], disrupted_flag=bool(sol["disrupted"]), smooth_window_pts=1,
            )
            cl_sm5 = classify_evection_r4(
                sol["t_yr"], sol["X"], sol["Y"], sol["a_b_eff"], sc,
                cal["t_in"], cal["t_res"], disrupted_flag=bool(sol["disrupted"]), smooth_window_pts=5,
            )
            # Cell-visit tracking along output trajectory:
            # A trajectory point (ab, e^2) uses the knot (ia_k, je_k) in bilinear interpolation iff
            # ab in [ab_grid[ia_k-1], ab_grid[ia_k+1]] AND e^2 in [e2_grid[je_k-1], e2_grid[je_k+1]]
            ab_arr = sol["a_b"]
            e2_arr = sol["e"] ** 2
            in_ab_support = (ab_arr >= ab_grid[ia_k - 1]) & (ab_arr <= ab_grid[ia_k + 1])
            in_e2_support = (e2_arr >= e2_grid[je_k - 1]) & (e2_arr <= e2_grid[je_k + 1])
            touches_knot_cell = in_ab_support & in_e2_support
            # Also count unique (ab_cell, e2_cell) pairs visited
            i_cells = np.clip(np.searchsorted(ab_grid, ab_arr, side="right") - 1, 0, len(ab_grid) - 2)
            j_cells = np.clip(np.searchsorted(e2_grid, e2_arr, side="right") - 1, 0, len(e2_grid) - 2)
            n_unique_cells = len(set(zip(i_cells.tolist(), j_cells.tolist())))

            rows.append({
                "rule": rname,
                "knot_w_rad_yr": w_sub,
                "phase_idx": pidx,
                "theta0_deg": th0,
                "outcome": cl["outcome"],
                "outcome_sm5": cl_sm5["outcome"],
                "sustained_capture": bool(cl["sustained_capture"]),
                "e_max": float(cl["e_max"]),
                "e_final": float(cl["e_final"]),
                "A_theta_late_deg": float(cl["A_theta_late_deg"]),
                "dtheta_unw_late_deg": float(cl["dtheta_unw_late_deg"]),
                "n_pts_in_knot_support": int(np.sum(touches_knot_cell)),
                "frac_pts_in_knot_support": float(np.mean(touches_knot_cell)),
                "entered_e_gt_0p20": bool(np.any(sol["e"] > 0.20)),
                "entered_e_gt_0p225": bool(np.any(sol["e"] > 0.225)),
                "n_unique_grid_cells": int(n_unique_cells),
                "wall_sec": float(sol["wall_sec"]),
            })

    df_out = pd.DataFrame(rows)
    df_out.to_csv(os.path.join(S3_DATA, "taskC_spike_64runs.csv"), index=False)

    sum_rows = []
    for rname, g in df_out.groupby("rule", sort=False):
        sum_rows.append({
            "rule": rname,
            "knot_w_rad_yr": float(g["knot_w_rad_yr"].iloc[0]),
            "n_sust": int(g["sustained_capture"].sum()),
            "e_max_mean": float(g["e_max"].mean()),
            "e_final_mean": float(g["e_final"].mean()),
            "A_theta_late_max_deg": float(g["A_theta_late_deg"].max()),
            "mean_pts_in_knot_support": float(g["n_pts_in_knot_support"].mean()),
            "n_entered_e_gt_0p20": int(g["entered_e_gt_0p20"].sum()),
            "n_entered_e_gt_0p225": int(g["entered_e_gt_0p225"].sum()),
        })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(os.path.join(S3_DATA, "taskC_spike_summary.csv"), index=False)
    print("\n=== [Task C] Independent 64-Run Summary ===")
    print(df_sum.to_string(index=False))

    # Compare row-by-row against Codex's peak.csv
    df_cx = pd.read_csv(CODEX_PEAK)
    print("\n=== [Task C] Comparing Against Codex peak.csv ===")
    print("  Codex peak.csv columns:", list(df_cx.columns))
    print("  Codex peak.csv unique rules/tags:", df_cx.iloc[:, 0].unique().tolist())

    # Match by knot value (exact to 1e-6) and phase_idx
    comp = {"codex_columns": list(df_cx.columns), "comparisons": [], "wall_sec": time.perf_counter() - t0, "e25_residual_flag": e25_residual_flag}
    # Detect rule column & phase column dynamically without assuming Codex naming
    phase_col = [c for c in df_cx.columns if "phase" in c.lower()][0]
    efin_col = [c for c in df_cx.columns if "e_fin" in c.lower() or c.lower() == "efinal"][0]
    out_col = [c for c in df_cx.columns if "outcome" in c.lower() or "label" in c.lower()][0]
    rule_col = df_cx.columns[0]

    # Map Codex rule names to ours by matching mean e_final
    cx_means = df_cx.groupby(rule_col)[efin_col].mean().to_dict()
    for rname, g in df_out.groupby("rule", sort=False):
        my_mean = float(g["e_final"].mean())
        best_cx = min(cx_means.keys(), key=lambda k: abs(cx_means[k] - my_mean))
        gcx = df_cx[df_cx[rule_col] == best_cx].sort_values(phase_col).reset_index(drop=True)
        gmy = g.sort_values("phase_idx").reset_index(drop=True)
        de = np.abs(gmy["e_final"].to_numpy() - gcx[efin_col].to_numpy())
        lbl_match = int(np.sum(gmy["outcome"].astype(str).to_numpy() == gcx[out_col].astype(str).to_numpy()))
        first_div = int(np.where(de > 1e-6)[0][0]) if np.any(de > 1e-6) else -1
        rec = {
            "neon_rule": rname,
            "matched_codex_rule": str(best_cx),
            "neon_n_sust": int(gmy["sustained_capture"].sum()),
            "codex_n_sust": int(np.sum(gcx[out_col].astype(str) == "sustained_capture")),
            "label_match_count": lbl_match,
            "neon_e_final_mean": my_mean,
            "codex_e_final_mean": float(gcx[efin_col].mean()),
            "max_abs_diff_e_final": float(np.max(de)),
            "first_phase_diff_gt_1e6": first_div,
        }
        comp["comparisons"].append(rec)
        print(
            f"  {rname:10s} vs Codex '{best_cx}': sust {rec['neon_n_sust']}/{rec['codex_n_sust']}, "
            f"labels {lbl_match}/16, max|Δe_fin|={rec['max_abs_diff_e_final']:.3e}",
            flush=True,
        )

    with open(os.path.join(S3_DATA, "taskC_vs_codex_peak.json"), "w") as f:
        json.dump(comp, f, indent=2)


if __name__ == "__main__":
    main()
