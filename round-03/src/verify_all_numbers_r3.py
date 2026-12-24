"""
Round 03 Master Number & Preregistration Gate Verification Script.
Reads all CSVs in round-03/data/ and prints an auditable summary report
to round-03/data/summary_tables_r3.txt so both report.zh.md and report.en.md
share 100% identical, machine-verified numbers.
"""

from __future__ import annotations

import os
import pandas as pd
import numpy as np

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")


def _p(name: str) -> str:
    return os.path.join(DATA_DIR, name)


def main() -> None:
    lines = []
    def out(s: str = "") -> None:
        lines.append(s)
        print(s)

    out("=" * 78)
    out("ROUND 03 MASTER VERIFICATION & SUMMARY TABLES")
    out("=" * 78)

    if os.path.exists(_p("validation_r3_results.csv")):
        df = pd.read_csv(_p("validation_r3_results.csv"))
        out("\n[1] PRE-PRODUCTION VALIDATION GATES")
        out(f"Passed: {int(df['passed'].sum())}/{len(df)}")
        out(df[["check_id", "metric_value", "threshold", "passed", "notes"]].to_string(index=False))

    if os.path.exists(_p("b0_nonmonotonic_audit.csv")):
        b0 = pd.read_csv(_p("b0_nonmonotonic_audit.csv"))
        bf = pd.read_csv(_p("b0_transition_fine.csv"))
        out("\n[2] DIRECTION B0: NON-MONOTONIC AUDIT & FINE TRANSITION")
        out(f"Audit trajectories: {len(b0)}; Fine transition points: {len(bf)}")
        for s in bf["system"].unique():
            ss = bf[bf["system"] == s].sort_values("A")
            flips = int((ss["single_phase0_cap"].diff().abs() == 1).sum())
            out(f"  {s}: e0_norm={ss['e0_norm'].iloc[0]:.3f}, single_phase_flips={flips}/{len(ss)}, P_64=[{ss['P_capture_64'].min():.3f}, {ss['P_capture_64'].max():.3f}]")

    if os.path.exists(_p("b1_holdout_eval.csv")):
        b1 = pd.read_csv(_p("b1_cross_mass_scaling.csv"))
        ho = pd.read_csv(_p("b1_holdout_eval.csv"))
        fe = pd.read_csv(_p("b1_fixed_e002_scan.csv"))
        out("\n[3] DIRECTION B1: CROSS-MASS SCALING & BLIND HOLDOUT")
        out(f"Holdout MAE = {ho['abs_delta_P'].mean():.4f} (gate <= 0.04), max|dP| = {ho['abs_delta_P'].max():.4f}, within_tol = {int(ho['within_tol'].sum())}/{len(ho)} ({100*ho['within_tol'].mean():.1f}%)")
        for col in ("P_120", "P_150", "P_170"):
            d = (b1[col] - b1["P_160"]).abs()
            out(f"  Threshold sensitivity |{col}-P_160|: mean={d.mean():.5f}, max={d.max():.5f}")
        out("  Fixed e0=0.02 quantiles:")
        for s in fe["system"].unique():
            sub = fe[fe["system"] == s].sort_values("tau_ab_abs_yr")
            p50 = sub[sub["P_capture"] >= 0.5]
            p90 = sub[sub["P_capture"] >= 0.9]
            t50 = f"{p50['tau_ab_abs_yr'].iloc[0]/1e6:.3f} Myr (A={p50['A'].iloc[0]:.2f})" if len(p50) else "N/A"
            t90 = f"{p90['tau_ab_abs_yr'].iloc[0]/1e6:.3f} Myr (A={p90['A'].iloc[0]:.2f})" if len(p90) else "N/A"
            out(f"    {s:16s} (e0_norm={sub['e0_norm'].iloc[0]:.3f}): tau_50={t50}, tau_90={t90}")

    if os.path.exists(_p("b2_damping_mechanisms.csv")):
        b2 = pd.read_csv(_p("b2_damping_mechanisms.csv"))
        out("\n[4] DIRECTION B2: FOUR-MODE DAMPING SEPARATION")
        out(f"Total B2 points: {len(b2)}")
        sub = b2[(b2["system"] == "star_0.50") & (b2["A"] == 15.0) & (b2["e0_norm"] == 1.10)]
        out("  star_0.50 A=15, e0_norm=1.10:")
        out(sub.pivot_table(index="D", columns="damp_mode", values="P_capture").round(4).to_string())

    if os.path.exists(_p("b3_4body_summary.csv")):
        bs = pd.read_csv(_p("b3_4body_summary.csv"))
        out("\n[5] DIRECTION B3: FULL 4-BODY MULTI-PHASE VERIFICATION")
        out(bs[["case_id", "N_4body", "n_sust", "n_temp", "n_pass", "n_dis", "P_4body", "P_4body_lo", "P_4body_hi", "P_ode_256", "ci_overlap"]].to_string(index=False))

    if os.path.exists(_p("a1_four_system_matched.csv")):
        a1 = pd.read_csv(_p("a1_four_system_matched.csv"))
        out("\n[6] DIRECTION A1: MATCHED-PRECESSION FOUR-SYSTEM COMPARISON")
        for eout in (0.0, 0.3):
            out(f"  --- e_out={eout} ---")
            for reg in ("S1_strong", "S2_mid", "S3_weak_modL", "S4_edge_lowL"):
                for mp in (0.0, 1.0, 10.0):
                    sa = a1[(a1["regime"] == "ALL_A") & (a1["e_out0"] == eout) & (a1["mp_Me"] == mp)]
                    sub = a1[(a1["regime"] == reg) & (a1["e_out0"] == eout) & (a1["mp_Me"] == mp)]
                    if len(sa) and len(sub) >= 3:
                        ea = float(sa["e_p_max"].iloc[0])
                        eb = float(sub[sub["system_type"] == "B"]["e_p_max"].iloc[0])
                        ec = float(sub[sub["system_type"] == "C"]["e_p_max"].iloc[0])
                        ed = float(sub[sub["system_type"] == "D"]["e_p_max"].iloc[0])
                        ecc = float(sub[sub["system_type"] == "C"]["e_c_max"].iloc[0])
                        ecd = float(sub[sub["system_type"] == "D"]["e_c_max"].iloc[0])
                        ie = ed - eb - ec + ea
                        out(f"    {reg:12s} mp={mp:4.1f}Me: A={ea:.4f} B={eb:.4f} C={ec:.4f}(ec={ecc:.3f}) D={ed:.4f}(ec={ecd:.3f}) | C-B={ec-eb:+.4f} | I_e={ie:+.4f}")

    if os.path.exists(_p("a2_combined_instability_scan.csv")):
        a2 = pd.read_csv(_p("a2_combined_instability_scan.csv"))
        out("\n[7] DIRECTION A2: COMBINED-INSTABILITY SEARCH")
        out(f"Grid points: {len(a2)}, strict hits (EB,EC<0.05 & ED>0.20): {int(a2['strict_combined_hit'].sum())}, candidates (>0.12): {int(a2['candidate_hit'].sum())}")
        out(a2.head(12)[["a_b", "a_c", "mc_Mj", "e_out0", "E_B", "E_C", "E_D", "I_e", "D_escaped", "strict_combined_hit"]].to_string(index=False))

    if os.path.exists(_p("a2_candidates_verified.csv")):
        av = pd.read_csv(_p("a2_candidates_verified.csv"))
        out("\n[7b] DIRECTION A2 CANDIDATE VERIFICATION (PERTURBER-OFF CONTROLS)")
        out(av.groupby(["cand_id", "variant"])[["e_p_max", "e_c_max", "escaped"]].agg({"e_p_max": ["min", "max"], "e_c_max": "max", "escaped": "sum"}).to_string())

    if os.path.exists(_p("m1_inner_edge_300kyr.csv")):
        m1i = pd.read_csv(_p("m1_inner_edge_300kyr.csv"))
        out("\n[8] MODULE M1: 300 KYR INNER-EDGE & MEGNO")
        out(m1i[["run_id", "a_b", "e_p_max", "q_p_min", "near_circular_005", "near_circular_010", "remains_bound", "finite_time_survived", "max_dE_rel"]].to_string(index=False))
    if os.path.exists(_p("m1_megno_window_map.csv")):
        m1m = pd.read_csv(_p("m1_megno_window_map.csv"))
        out(m1m[["horizon", "group", "a_b", "e_max", "megno", "escaped", "near_circular_005", "chaotic_megno"]].to_string(index=False))

    if os.path.exists(_p("m2_laplace_icrit_shifts.csv")):
        m2 = pd.read_csv(_p("m2_laplace_icrit_shifts.csv"))
        out("\n[9] MODULE M2: DYNAMIC LAPLACE i_crit SHIFTS")
        for vn in m2["variant"].unique():
            sub = m2[m2["variant"] == vn].sort_values("i_out_deg")
            hits = sub[sub["e_max"] > 0.15]
            ic = float(hits["i_out_deg"].iloc[0]) if len(hits) else float("nan")
            out(f"  {vn:20s}: i_crit(e_max>0.15)={ic:.1f} deg | " + ", ".join([f"{int(r.i_out_deg)}:{r.e_max:.3f}" for r in sub.itertuples()]))

    if os.path.exists(_p("m3_continuous_eout.csv")):
        m3 = pd.read_csv(_p("m3_continuous_eout.csv"))
        out("\n[10] MODULE M3: CONTINUOUS e_out & ORBITAL FLIP AXES")
        out(m3[["host", "e_out0", "e_p_max", "eb_max", "i_p_ref_max_deg", "i_p_tot_max_deg", "i_p_mut_max_deg", "flipped_ref_z", "flipped_Ltot", "flipped_Lout", "escaped"]].to_string(index=False))

    out_path = _p("summary_tables_r3.txt")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
