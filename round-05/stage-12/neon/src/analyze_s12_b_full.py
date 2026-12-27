#!/usr/bin/env python3
"""
Round 05 Stage 12 Part B (Neon Independent) — Complete Analysis & Audit Builder

Reuses sealed run_s12_b.py scoring helpers without modifying run_s12_b.py.
Outputs:
  - data/b_common_ep_double_events.csv       (22 ep_double runs: Tiers 1-3)
  - data/b_segregated_ep_extended.csv        (3 ep_extended runs: Tier 4a, strictly segregated)
  - data/b_pairwise_comparisons.csv          (matched-input pairwise divergence across 1301, 1303, >1/10/90 deg)
  - data/b_perturbation_ftle.csv             (4 Tier 4b ULP perturbation runs + two-regime FTLE fit)
  - data/b_budget_stops.json                 (transparent record of budget-stopped q128 / 160k ep_extended)
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

import run_s12_b as rb

DATA_DIR = rb.DATA_DIR
B_STATES_DIR = rb.B_STATES_DIR
B_SEG_STATES_DIR = rb.B_SEG_STATES_DIR


def fit_ftle_yr(dr: np.ndarray, k_start: int, k_end: int) -> float:
    """Fit effective Lyapunov e-folding timescale T_L (yr) by OLS on ln(dr) over edge offsets [k_start, k_end]."""
    ks = np.arange(k_start, k_end + 1, dtype=np.float64)
    vals = np.maximum(dr[k_start:k_end + 1], 1e-30)
    t_yr = (ks - k_start) * rb.H_SEG
    slope, _ = np.polyfit(t_yr, np.log(vals), 1)
    return float(1.0 / slope) if slope > 1e-12 else float("inf")


def main() -> None:
    rb.compile_s12b()
    hist_s, hist_t, q64_edges, _ = rb.load_shared_edges_and_history()

    # Also load full anchors for qwide scoring check on ep_extended
    anchors = np.fromfile(rb.SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    qwide_edges_f64 = (anchors[::65, :, :, 0] + anchors[::65, :, :, 1]).astype(np.float64)
    qwide_vs_q64_max = float(np.max(np.abs(qwide_edges_f64 - q64_edges)))

    all_loaded: Dict[str, Dict[str, object]] = {}
    common_rows: List[Dict[str, object]] = []
    seg_ext_rows: List[Dict[str, object]] = []
    ftle_rows: List[Dict[str, object]] = []

    for dpath in sorted(list(B_STATES_DIR.glob("*.npz")) + list(B_SEG_STATES_DIR.glob("*.npz"))):
        z = np.load(dpath)
        tag = str(z["tag"])
        dw10 = float(z["dw10"])
        pe = z["planet_edges"].astype(np.float64)
        pf0 = z["planet_fine0"].astype(np.float64)
        sc = rb.score_planet_on_edges(hist_s, hist_t, q64_edges, pe, dw10)
        all_loaded[tag] = {"planet_edges": pe, "planet_fine0": pf0, "sc": sc, "meta": z}

        row = {
            "tag": tag,
            "group": str(z["group"]),
            "arm": str(z["arm"]),
            "solver": str(z["solver"]),
            "n_steps_seg": int(z["n_steps_seg"]),
            "use_kahan": int(z["use_kahan"]),
            "bg_label": str(z["bg_label"]),
            "dx0_AU": float(z["dx0_AU"]),
            "total_steps": int(z["total_steps"]),
            "extra_iters": int(z["extra_iters"]),
            "guard_hits": int(z["guard_hits"]),
            "wall_sec": float(z["wall_sec"]),
            "cutoff_seg": sc["cutoff_seg"],
            "raw": sc["raw"],
            "direction": sc["direction"],
            "med3": sc["med3"],
            "persist3": sc["persist3"],
            "phys_raw": sc["phys_raw"],
            "phys_med3": sc["phys_med3"],
            "phys_persist3": sc["phys_persist3"],
            "n_return_entries": sc["n_return_entries"],
            "return_edges": json.dumps(sc["return_edges"]),
            "n_return_total_edges": sc["n_return_total_edges"],
            "theta_1301_deg": sc["theta_1301"],
            "theta_1303_deg": sc["theta_1303"],
            "theta_1476_deg": sc["theta_1476"],
            "theta_1477_deg": sc["theta_1477"],
            "theta_1478_deg": sc["theta_1478"],
            "theta_end_deg": sc["theta_end"],
            "peak_abs_deg": sc["peak_abs_deg"],
            "peak_edge": sc["peak_edge"],
            "e_peak": sc["e_peak"],
            "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
            "escaped": sc["escaped"],
            "escape_edge": sc["escape_edge"],
        }
        grp = row["group"]
        if grp == "tier4a_ep_extended":
            seg_ext_rows.append(row)
        elif grp == "tier4b_ftle_pert":
            ftle_rows.append(row)
        else:
            common_rows.append(row)

    df_common = pd.DataFrame(common_rows).sort_values(["arm", "group", "solver", "n_steps_seg", "use_kahan"])
    df_common.to_csv(DATA_DIR / "b_common_ep_double_events.csv", index=False)

    df_seg = pd.DataFrame(seg_ext_rows).sort_values(["arm", "n_steps_seg"])
    df_seg.to_csv(DATA_DIR / "b_segregated_ep_extended.csv", index=False)

    # Comprehensive matched-input pairwise table
    pairs = []
    def add_pair(t1: str, t2: str, lbl: str) -> None:
        if t1 in all_loaded and t2 in all_loaded:
            pairs.append(rb.pair_metrics(t1, all_loaded[t1], t2, all_loaded[t2], lbl))

    # 1. Ordinary vs Kahan paired tests on ep_double
    for n_st in (96000, 128000):
        add_pair(f"b_base_rk8_d_ord_epdbl_{n_st}", f"b_base_rk8_d_kahan_epdbl_{n_st}", "ord_vs_kahan_base_rk8")
    for n_st in (96000, 128000, 160000, 192000):
        add_pair(f"b_w10_rk8_d_ord_epdbl_{n_st}", f"b_w10_rk8_d_kahan_epdbl_{n_st}", "ord_vs_kahan_w10_rk8")
    add_pair("b_base_gl6_d_ord_epdbl_128000", "b_base_gl6_d_kahan_epdbl_128000", "ord_vs_kahan_base_gl6")
    for n_st in (96000, 128000):
        add_pair(f"b_w10_gl6_d_ord_epdbl_{n_st}", f"b_w10_gl6_d_kahan_epdbl_{n_st}", "ord_vs_kahan_w10_gl6")

    # 2. Cross-solver comparisons (rk8_d vs gl6_d)
    add_pair("b_base_rk8_d_ord_epdbl_128000", "b_base_gl6_d_ord_epdbl_128000", "cross_solver_base_ord")
    add_pair("b_base_rk8_d_kahan_epdbl_128000", "b_base_gl6_d_kahan_epdbl_128000", "cross_solver_base_kahan")
    for n_st in (96000, 128000):
        add_pair(f"b_w10_rk8_d_ord_epdbl_{n_st}", f"b_w10_gl6_d_ord_epdbl_{n_st}", "cross_solver_w10_ord")
        add_pair(f"b_w10_rk8_d_kahan_epdbl_{n_st}", f"b_w10_gl6_d_kahan_epdbl_{n_st}", "cross_solver_w10_kahan")

    # 3. Every ep_double run vs 80-bit long double 128k reference on exact ep_double
    ref_w10_ld = "b_w10_rk8_ld_ld_epdbl_128000"
    for t in sorted(all_loaded.keys()):
        if t.startswith("b_w10_") and "_epdbl_" in t and t != ref_w10_ld:
            add_pair(t, ref_w10_ld, "vs_ld_128k_w10_epdbl_ref")
    ref_base_ld = "b_base_rk8_ld_ld_epdbl_128000"
    for t in sorted(all_loaded.keys()):
        if t.startswith("b_base_") and "_epdbl_" in t and t != ref_base_ld:
            add_pair(t, ref_base_ld, "vs_ld_128k_base_epdbl_ref")

    # 4. High-precision step-size convergence on ep_double & segregated ep_extended
    add_pair("b_w10_rk8_ld_ld_epdbl_96000", "b_w10_rk8_ld_ld_epdbl_128000", "highprec_step_conv_epdbl")
    add_pair("b_w10_rk8_ld_ld_epdbl_128000", "b_w10_rk8_ld_ld_epdbl_160000", "highprec_step_conv_epdbl")
    add_pair("b_base_rk8_ld_ld_epdbl_128000", "b_base_rk8_ld_ld_epext_128000", "segregated_epdbl_vs_epext_base")
    add_pair("b_w10_rk8_ld_ld_epdbl_96000", "b_w10_rk8_ld_ld_epext_96000", "segregated_epdbl_vs_epext_w10")
    add_pair("b_w10_rk8_ld_ld_epdbl_128000", "b_w10_rk8_ld_ld_epext_128000", "segregated_epdbl_vs_epext_w10")
    add_pair("b_w10_rk8_ld_ld_epext_96000", "b_w10_rk8_ld_ld_epext_128000", "segregated_epext_step_conv")

    df_pairs = pd.DataFrame(pairs)
    df_pairs.to_csv(DATA_DIR / "b_pairwise_comparisons.csv", index=False)

    # 5. FTLE ULP perturbation table (strictly matched against each run's own unperturbed baseline!)
    ftle_out = []
    for r in ftle_rows:
        t = r["tag"]
        ref_ftle = "b_w10_rk8_ld_ld_epext_96000" if r["bg_label"] == "ep_extended" else "b_w10_rk8_d_kahan_epdbl_128000"
        if ref_ftle not in all_loaded:
            continue
        pe0 = all_loaded[ref_ftle]["planet_edges"]
        dth0 = all_loaded[ref_ftle]["sc"]["dth_post"]
        pe = all_loaded[t]["planet_edges"]
        dth = all_loaded[t]["sc"]["dth_post"]
        dr = np.hypot(pe[:, 0] - pe0[:, 0], pe[:, 1] - pe0[:, 1])
        dd = np.abs(dth - dth0)
        r_out = dict(r)
        r_out["ref_tag"] = ref_ftle
        r_out["dx_p_1301_AU"] = float(dr[1])
        r_out["dx_p_1303_AU"] = float(dr[3])
        r_out["dx_p_1350_AU"] = float(dr[50])
        r_out["dx_p_1400_AU"] = float(dr[100])
        r_out["dx_p_1423_AU"] = float(dr[123])
        r_out["dtheta_1301_deg"] = float(dth[1] - dth0[1])
        r_out["dtheta_1303_deg"] = float(dth[3] - dth0[3])
        r_out["dtheta_1423_deg"] = float(dth[123] - dth0[123])
        r_out["first_over_1deg"] = int(rb.SEG_START + np.flatnonzero(dd > 1.0)[0]) if np.any(dd > 1.0) else -1
        r_out["first_over_10deg"] = int(rb.SEG_START + np.flatnonzero(dd > 10.0)[0]) if np.any(dd > 10.0) else -1
        r_out["first_over_90deg"] = int(rb.SEG_START + np.flatnonzero(dd > 90.0)[0]) if np.any(dd > 90.0) else -1
        r_out["max_abs_dtheta_diff_deg"] = float(np.max(dd))
        # Fit FTLE across full pre-crossing window (1301..1420 for 1e-15, 1301..1400 for 1e-13)
        # AND across the sharp resonant-chaos burst (1345..1405, 60 segs = 929.8 yr)
        k_end_pre = 120 if abs(float(r["dx0_AU"])) <= 1e-14 else 100
        r_out["ftle_pre_yr"] = round(fit_ftle_yr(dr, 1, k_end_pre), 2)
        r_out["ftle_burst_1345_1405_yr"] = round(fit_ftle_yr(dr, 45, 105), 2)
        ftle_out.append(r_out)
    if ftle_out:
        df_ftle = pd.DataFrame(ftle_out).sort_values(["bg_label", "dx0_AU"])
        df_ftle.to_csv(DATA_DIR / "b_perturbation_ftle.csv", index=False)
    else:
        df_ftle = pd.DataFrame()

    # 6. Transparent record of budget-stopped runs & qwide/q64 high-word check
    budget_info = {
        "qwide_vs_q64_max_edge_diff": qwide_vs_q64_max,
        "completed_counts": {
            "common_ep_double_runs": len(df_common),
            "segregated_ep_extended_runs": len(df_seg),
            "segregated_ftle_perturbation_runs": len(df_ftle),
            "total_partB_full_200seg_runs": len(df_common) + len(df_seg) + len(df_ftle),
        },
        "budget_stopped_runs": [
            {
                "tag": "b_w10_rk8_q128_q128_epdbl_96000_and_128000",
                "reason": "1-segment benchmark took 36.45 s -> projected 200-segment runtime ~7,289 s (96k) / ~9,719 s (128k), exceeding preregistered 500 s batch budget",
                "seg0_calibration": {
                    "wall_sec_1seg_96k": 36.45,
                    "seg1301_pos_diff_vs_rk8_ld_epdbl_96k_AU": 4.202295205518533e-15,
                    "seg1301_max_state_diff_vs_rk8_ld_epdbl_96k": 1.687538997430238e-13,
                    "guards": 0,
                },
            },
            {
                "tag": "b_w10_rk8_ld_ld_epext_160000",
                "reason": "Projected ~755 s wall time (based on 453.6 s at 96k) exceeded 600 s single-command ceiling; ep_extended 96k & 128k both completed and converged to 1.685e-15 AU at edge 1301 and 6.44 deg at edge 1500",
            },
        ],
    }
    (DATA_DIR / "b_budget_stops.json").write_text(json.dumps(budget_info, indent=2) + "\n")

    print(f"[analyze_full] Wrote {len(df_common)} ep_double + {len(df_seg)} ep_extended + {len(df_ftle)} FTLE runs = {len(df_common)+len(df_seg)+len(df_ftle)} total Part B runs.")
    if len(df_ftle) > 0:
        print("\n=== Matched FTLE Perturbation Table (8 runs: 4 ep_double 128k Kahan + 4 ep_extended 96k) ===")
        print(df_ftle[["bg_label", "dx0_AU", "raw", "direction", "dx_p_1301_AU", "dx_p_1423_AU", "first_over_1deg", "first_over_10deg", "first_over_90deg", "ftle_pre_yr", "ftle_burst_1345_1405_yr", "theta_end_deg"]].to_string(index=False))


if __name__ == "__main__":
    main()
