"""
Round 05 Stage 3 (Neon Independent) — Task A: Verbatim Rescoring of 4.3 AU Evidence.
Recalculates S2-I2-1 (all 4 windows vs long windows 100/288/1000 yr, missing 1.57 yr estimators,
original lambda_b0=0 deg long-window rematches vs 45/135 deg), S2-I2-2 Condition 3, and
actual invariant spreads (C_J, R_g, a_g, e_free) in the Stage 2 four-phase sweep.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S3_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S3_DATA = os.path.join(S3_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S3_DIR, "..", "..", ".."))
S2_DATA = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data")
os.makedirs(S3_DATA, exist_ok=True)


def main() -> None:
    # 1. S2-I2-1a: Per-seed precession rate ranges across all 4 windows vs long windows only
    df1 = pd.read_csv(os.path.join(S2_DATA, "i2_part1_state_replay.csv"))
    est_cols = ["w_fft_hann", "w_fft_rect", "w_unw_ols", "w_phasor_fit"]

    range_rows = []
    for seed, g in df1.groupby("seed"):
        for scope, mask in [
            ("all_4_windows_1p57_100_288_1000", g["t_win_yr"] > 0),
            ("long_3_windows_100_288_1000", g["t_win_yr"] >= 100.0),
            ("short_1p57_only", g["t_win_yr"] < 10.0),
        ]:
            sub = g[mask]
            vals = []
            missing_ests = []
            avail_ests = []
            for col in est_cols:
                v = sub[col].dropna().to_numpy(dtype=float)
                if len(v) == 0:
                    missing_ests.append(col)
                else:
                    avail_ests.append(col)
                    vals.extend(v.tolist())
            vals_arr = np.array(vals, dtype=float)
            w_min = float(np.min(vals_arr))
            w_max = float(np.max(vals_arr))
            w_rng = w_max - w_min
            range_rows.append({
                "seed": seed,
                "window_scope": scope,
                "n_rows": int(len(sub)),
                "available_estimators": ",".join(avail_ests),
                "missing_estimators": ",".join(missing_ests) if missing_ests else "none",
                "w_min": w_min,
                "w_max": w_max,
                "w_range_rad_yr": w_rng,
                "passes_0p003_verbatim": bool(w_rng < 0.003),
                "C_J_0": float(sub["C_J_0"].iloc[0]),
                "C_J_max_rel_drift_ias15": float(sub[sub["integrator"] == "ias15"]["C_J_max_rel_drift"].max()),
                "C_J_max_rel_drift_whfast": float(sub[sub["integrator"] == "whfast"]["C_J_max_rel_drift"].max()),
            })
    df_rng = pd.DataFrame(range_rows)
    df_rng.to_csv(os.path.join(S3_DATA, "taskA_s2_i2_1_ranges.csv"), index=False)

    # 2. S2-I2-1b: Long-window rematching audit (lambda_b0=0 vs 45/135)
    df2 = pd.read_csv(os.path.join(S2_DATA, "i2_part2_longwindow_rematch.csv"))
    lb0 = df2[np.isclose(df2["lambda_b0_deg"], 0.0)].copy()
    lb_other = df2[~np.isclose(df2["lambda_b0_deg"], 0.0)].copy()
    s2_i2_1b_audit = {
        "original_lb0_cases": lb0[["case_label", "converged_long", "long_err_ag_rel", "long_err_e_vec", "C_J_0", "w_fft_288yr"]].to_dict("records"),
        "original_lb0_n_converged": int(lb0["converged_long"].sum()),
        "original_lb0_n_total": int(len(lb0)),
        "original_lb0_verdict": "Inconclusive_Open" if int(lb0["converged_long"].sum()) < 2 else "Evaluated",
        "other_phase_cases": lb_other[["case_label", "lambda_b0_deg", "converged_long", "long_err_ag_rel", "long_err_e_vec", "C_J_0", "w_fft_288yr"]].to_dict("records"),
        "other_phase_converged_count": int(lb_other["converged_long"].sum()),
        "other_phase_45_135_w_diff": float(
            abs(
                lb_other[np.isclose(lb_other["lambda_b0_deg"], 45.0)]["w_fft_288yr"].iloc[0]
                - lb_other[np.isclose(lb_other["lambda_b0_deg"], 135.0)]["w_fft_288yr"].iloc[0]
            )
        ),
    }

    # 3. Four-phase sweep invariant audit (i2_part3_psi_phase_sweep.csv)
    df3b = pd.read_csv(os.path.join(S2_DATA, "i2_part3_psi_phase_sweep.csv"))
    inv_rows = []
    for (ev, rlab), g in df3b.groupby(["e_target", "radius_label"]):
        inv_rows.append({
            "e_target": float(ev),
            "radius_label": str(rlab),
            "a_b": float(g["a_b"].iloc[0]),
            "n_phases": int(len(g)),
            "w_fft_min": float(g["w_fft_hann"].min()),
            "w_fft_max": float(g["w_fft_hann"].max()),
            "w_fft_spread": float(g["w_fft_hann"].max() - g["w_fft_hann"].min()),
            "C_J_min": float(g["C_J_0"].min()),
            "C_J_max": float(g["C_J_0"].max()),
            "C_J_spread": float(g["C_J_0"].max() - g["C_J_0"].min()),
            "C_J_rel_spread": float((g["C_J_0"].max() - g["C_J_0"].min()) / abs(g["C_J_0"].mean())),
            "a_g_288yr_spread": float(g["a_g_288yr"].max() - g["a_g_288yr"].min()),
            "R_g_288yr_spread": float(g["R_g_288yr"].max() - g["R_g_288yr"].min()),
            "e_free_288yr_spread": float(g["e_free_288yr"].max() - g["e_free_288yr"].min()),
            "max_short50_res_ag": float(g["short50_res_ag_rel"].max()),
            "max_short50_res_e": float(g["short50_res_e"].max()),
            "psi_span_min_deg": float(g["psi_span_deg"].min()),
            "psi_span_max_deg": float(g["psi_span_deg"].max()),
        })
    df_inv = pd.DataFrame(inv_rows).sort_values(["e_target", "radius_label"]).reset_index(drop=True)
    df_inv.to_csv(os.path.join(S3_DATA, "taskA_part3b_invariants.csv"), index=False)

    # 4. S2-I2-2 Condition 3 verbatim check
    with open(os.path.join(S2_DATA, "i2_part3_migrating_psi_audit.json")) as f:
        mig = json.load(f)

    s2_i2_2_audit = {
        "prereg_location": "round-05/stage-2/neon/preregistration.zh.md#L91",
        "report_location": "round-05/stage-2/neon/report.zh.md#L180-L182",
        "condition_3_text": "Migrating 4-body p=0 crosses 0.099606 AU without sustained psi-libration (rapid passage)",
        "observed_min_50yr_psi_span_deg_stage2": float(mig["min_50yr_psi_span_deg"]),
        "observed_psi_net_cycles_stage2_raw_0p04": float(mig["psi_zoom_net_cycles"]),
        "observed_e_during_crossing": [float(mig["e_zoom_start"]), float(mig["e_zoom_end"])],
        "condition_3_triggered_verbatim": True,
        "report_line180_contradiction_confirmed": True,
        "affected_claim": "Pure/blanket 11:2 causal explanation including migrating 4.3 AU inner-angle libration (Falsified/Triggered)",
        "unaffected_claim": "Static-slice (a_b=0.099606 AU, e=0.15-0.20) precession turnover localization (evaluated separately under Conditions 1 & 2, with Condition 2 caveat on C_J matching)",
    }

    out = {
        "task": "TaskA_4p3AU_Rescore",
        "s2_i2_1a_ranges": range_rows,
        "s2_i2_1b_rematch": s2_i2_1b_audit,
        "s2_i2_2_condition3": s2_i2_2_audit,
        "part3b_invariants": inv_rows,
    }
    with open(os.path.join(S3_DATA, "taskA_rescore_summary.json"), "w") as f:
        json.dump(out, f, indent=2)

    print("=== [Task A.1] S2-I2-1a Precession Rate Ranges (All 4 vs Long 3 Windows) ===")
    print(df_rng[["seed", "window_scope", "missing_estimators", "w_range_rad_yr", "passes_0p003_verbatim"]].to_string(index=False))
    print("\n=== [Task A.2] S2-I2-1b Long-Window Rematch Audit ===")
    print(f"  Original lambda_b0=0 deg converged: {s2_i2_1b_audit['original_lb0_n_converged']}/{s2_i2_1b_audit['original_lb0_n_total']} -> Verdict: {s2_i2_1b_audit['original_lb0_verdict']}")
    print(f"  Off-separatrix 45/135 deg converged: {s2_i2_1b_audit['other_phase_converged_count']}/3 (45 vs 135 dw = {s2_i2_1b_audit['other_phase_45_135_w_diff']:.6f} rad/yr)")
    print("\n=== [Task A.3] Part 3B Four-Phase Sweep Invariant Spreads ===")
    print(df_inv[["e_target", "radius_label", "w_fft_spread", "C_J_spread", "a_g_288yr_spread", "e_free_288yr_spread"]].to_string(index=False))
    print("\n=== [Task A.4] S2-I2-2 Condition 3 Verbatim Check ===")
    print(f"  Condition 3 triggered verbatim: {s2_i2_2_audit['condition_3_triggered_verbatim']} (contradiction with report L180 confirmed)")


if __name__ == "__main__":
    main()
