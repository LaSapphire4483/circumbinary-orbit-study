"""
Round 05 Stage 5 (Neon Independent) — Part 1: Independent Raw-Archive Recomputation
of ALL Stage 4 Claims & Cross-Review Disputes (Phase 7 Dispute Table Audit).

Reads ONLY sealed Stage 4 raw timeseries and tables (Neon, Codex, Cross-Review);
writes recomputed audit tables strictly under round-05/stage-5/neon/data/.
"""

from __future__ import annotations

import json
import math
import os
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S5_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S5_DATA = os.path.join(S5_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S5_DIR, "..", "..", ".."))
S4_NEON = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon")
S4_CODEX = os.path.join(REPO_ROOT, "round-05", "stage-4", "codex")
S4_XREV = os.path.join(REPO_ROOT, "round-05", "stage-4", "cross-review")
os.makedirs(S5_DATA, exist_ok=True)


def audit_a1_a2_a3() -> Dict[str, object]:
    """Recompute A1, A2, A3 directly from raw Stage 4 .npz archives and Codex growth.csv."""
    ts_dir = os.path.join(S4_NEON, "data", "timeseries")

    # 1) Original finite-difference delta0 in {1e-10, 1e-12} from raw s4_ftle_p7_*.npz
    fd_rows = []
    for tag in ("kepler_ias15", "kepler_whfast_dt", "whfast_dt"):
        p = os.path.join(ts_dir, f"s4_ftle_p7_{tag}.npz")
        d = np.load(p)
        for d0_str in ("1e-10", "1e-12"):
            for seg_str in ("s6", "s32"):
                vals = []
                for dr in ("ex", "evy", "diag"):
                    k = f"d{d0_str}_{seg_str}_{dr}_ftle_cum"
                    if k in d.files:
                        vals.append(float(d[k][-1]))
                if vals:
                    fd_rows.append({
                        "tag": tag,
                        "delta0": float(d0_str),
                        "interval": seg_str,
                        "median_ftle_end": float(np.median(vals)),
                        "min_ftle_end": float(np.min(vals)),
                        "max_ftle_end": float(np.max(vals)),
                    })
    df_fd = pd.DataFrame(fd_rows)
    fd_scale_spreads = []
    for tag in df_fd["tag"].unique():
        for seg_str in ("s6", "s32"):
            sub = df_fd[(df_fd["tag"] == tag) & (df_fd["interval"] == seg_str)]
            v10 = float(sub[sub["delta0"] == 1e-10]["median_ftle_end"].iloc[0])
            v12 = float(sub[sub["delta0"] == 1e-12]["median_ftle_end"].iloc[0])
            rel = abs(v12 - v10) / (0.5 * (abs(v10) + abs(v12)))
            fd_scale_spreads.append({"tag": tag, "interval": seg_str, "v_1e10": v10, "v_1e12": v12, "rel_diff_pct": 100.0 * rel})

    # 2) Check Codex P4 (codex/results/growth.csv) for identical finite-difference cancellation signature
    df_cg = pd.read_csv(os.path.join(S4_CODEX, "results", "growth.csv"))
    codex_p4 = df_cg.to_dict(orient="records")

    # 3) Exact variational FTLE directly from raw s4_varftle_p7_*.npz (original windows AND exact seg 780-1224, 1230-1500)
    t_end = 23245.269879226656
    dt_seg = t_end / 1500.0
    t_780 = 780 * dt_seg
    t_1224 = 1224 * dt_seg
    t_1230 = 1230 * dt_seg

    var_rows = []
    onset_profiles = {}
    for tag in ("kepler_ias15", "kepler_whfast_dt", "whfast_dt", "whfast_dt2", "ias15", "ias15_eps1e11", "ias15_shadow_plus1e10"):
        d = np.load(os.path.join(ts_dir, f"s4_varftle_p7_{tag}.npz"))
        probes = sorted(set(k.rsplit("_cum_log", 1)[0] for k in d.files if k.endswith("_cum_log")))
        for pr in probes:
            t = d[f"{pr}_t"]
            cl = d[f"{pr}_cum_log"]
            fo = d[f"{pr}_frac_orth"]

            def win_rate(ta: float, tb: float) -> Tuple[float, float, float]:
                # Exact interval sum over complete renorm steps ending in (ta, tb]
                # (matches Stage 4 original window convention)
                dt_arr = np.diff(np.concatenate([[0.0], t]))
                ls_arr = np.diff(np.concatenate([[0.0], cl]))
                m = (t > ta + 1e-9) & (t <= tb + 1e-9)
                tot_dt = float(np.sum(dt_arr[m]))
                tot_ls = float(np.sum(ls_arr[m]))
                return (tot_ls / tot_dt if tot_dt > 0 else float("nan")), tot_dt, tot_ls

            def exact_bound_rate(ta: float, tb: float) -> float:
                i0 = int(np.argmin(np.abs(t - ta)))
                i1 = int(np.argmin(np.abs(t - tb)))
                c0 = 0.0 if ta == 0.0 else float(cl[i0])
                t0 = 0.0 if ta == 0.0 else float(t[i0])
                return float((cl[i1] - c0) / (t[i1] - t0))

            r_full, _, _ = win_rate(0.0, 23246.0)
            r_mid, _, _ = win_rate(6000.0, 12000.0)
            r_on, _, _ = win_rate(12000.0, 19000.0)
            r_un, _, _ = win_rate(19000.0, 23246.0)

            # Exact segment-boundary rates (only exact for s6 which divides 780, 1224, 1230, 1500!)
            is_s6 = "_s6_" in pr
            r_780_1224 = exact_bound_rate(t_780, t_1224) if is_s6 else float("nan")
            r_1230_1500 = exact_bound_rate(t_1230, t_end) if is_s6 else float("nan")

            # Pythagorean check on unit tangent vector over [12k, 19k]
            m12_19 = (t > 12000.0) & (t <= 19000.0)
            u_orth_mean = float(np.mean(fo[m12_19]))
            u_par_exact = float(np.mean(np.sqrt(np.maximum(0.0, 1.0 - fo[m12_19] ** 2))))
            var_orth_pct = 100.0 * float(np.mean(fo[m12_19] ** 2))

            var_rows.append({
                "tag": tag,
                "probe": pr,
                "ftle_mid_6k_12k": r_mid,
                "ftle_onset_12k_19k": r_on,
                "ftle_unlock_19k_end": r_un,
                "ftle_full": r_full,
                "exact_780_1224": r_780_1224,
                "exact_1230_1500": r_1230_1500,
                "u_orth_norm_mean": u_orth_mean,
                "u_par_norm_exact": u_par_exact,
                "u_orth_sq_pct": var_orth_pct,
            })

            if is_s6:
                # 1000-yr sliding local FTLE from s6 (~93 yr steps) to pinpoint empirical chaos onset
                ls_step = np.diff(np.concatenate([[0.0], cl]))
                dt_step = np.diff(np.concatenate([[0.0], t]))
                # Rolling 10-step (~930 yr) local FTLE
                roll_t = []
                roll_g = []
                for idx in range(10, len(t)):
                    roll_t.append(0.5 * (t[idx - 10] + t[idx]))
                    roll_g.append(float(np.sum(ls_step[idx - 9 : idx + 1]) / np.sum(dt_step[idx - 9 : idx + 1])))
                onset_profiles[tag] = (np.array(roll_t), np.array(roll_g))

    df_var = pd.DataFrame(var_rows)
    df_var.to_csv(os.path.join(S5_DATA, "s5_part1_var_recomputed.csv"), index=False)

    # Verify A3 pairs: 55.0% / 53.3% (orig 3) vs 20.4% / 17.4% (tightened IAS15)
    def med_full(tg: str) -> float:
        return float(df_var[df_var["tag"] == tg]["ftle_full"].median())

    w_dt = med_full("whfast_dt")
    w_dt2 = med_full("whfast_dt2")
    ias9 = med_full("ias15")
    ias11 = med_full("ias15_eps1e11")

    orig3 = [w_dt, w_dt2, ias9]
    orig3_spread_pct = 100.0 * (max(orig3) - min(orig3)) / float(np.mean(orig3))
    orig_ias_dt2_pct = 100.0 * abs(ias9 - w_dt2) / (0.5 * (ias9 + w_dt2))

    tight3 = [w_dt, w_dt2, ias11]
    tight3_spread_pct = 100.0 * (max(tight3) - min(tight3)) / float(np.mean(tight3))
    tight_ias_dt2_pct = 100.0 * abs(ias11 - w_dt2) / (0.5 * (ias11 + w_dt2))

    # Empirical chaos onset localization: first t > 6000 yr where rolling ~930-yr local FTLE exceeds 5e-4 yr^-1 (and 1e-3 yr^-1) sustained for >= 1500 yr
    onset_summary = {}
    for tag in ("whfast_dt", "whfast_dt2", "ias15", "ias15_eps1e11", "ias15_shadow_plus1e10"):
        rt, rg = onset_profiles[tag]
        res_t = {}
        for thr in (5e-4, 1e-3):
            t_hit = float("nan")
            for k in range(len(rt) - 16):
                if rt[k] > 6000.0 and np.all(rg[k : k + 16] > thr):
                    t_hit = float(rt[k])
                    break
            res_t[f"sustained_gt_{thr:.0e}_yr"] = t_hit
        onset_summary[tag] = res_t

    return {
        "fd_scale_spreads": fd_scale_spreads,
        "codex_p4_growth_rows": codex_p4,
        "a3_recomputed": {
            "whfast_dt_full": w_dt,
            "whfast_dt2_full": w_dt2,
            "ias15_eps9_full": ias9,
            "ias15_eps11_full": ias11,
            "orig3_spread_pct": orig3_spread_pct,
            "orig_ias9_vs_dt2_pct": orig_ias_dt2_pct,
            "tight3_spread_pct": tight3_spread_pct,
            "tight_ias11_vs_dt2_pct": tight_ias_dt2_pct,
        },
        "empirical_onset_rolling_930yr": onset_summary,
    }


def audit_b1_b2_b3() -> Dict[str, object]:
    """Recompute B1, B2, B3, window crossings, missed kicks, paired_events, and matched-sample slopes."""
    df_sum = pd.read_csv(os.path.join(S4_NEON, "data", "s4_p7_unrenorm_summary.csv"))
    df_cp = pd.read_csv(os.path.join(S4_NEON, "data", "s4_p7_burst_geometry.csv"))
    df_pe = pd.read_csv(os.path.join(S4_XREV, "paired_events.csv"))

    # 1) Check B1 (20yr & 5yr), B2, window crossing unlock, and missed kicks inside 22-yr burst
    b_rows = []
    body_sum = df_sum[df_sum["group"].str.startswith("4body_")].copy()
    for _, sr in body_sum.iterrows():
        grp = sr["group"]
        pert = float(sr["pert"])
        t_un = float(sr["earlier_unlock_yr"])
        sub = df_cp[(df_cp["group"] == grp) & ((df_cp["pert"] * pert > 0))].sort_values("t_yr")
        pre = sub[sub["t_yr"] < t_un]
        # Check if last pre-unlock 20-yr window [t_k, t_k + 20] crosses t_unlock!
        last_pre_t = float(pre["t_yr"].max())
        win20_end = last_pre_t + 20.0
        crosses_unlock_20yr = win20_end >= t_un
        b1_20 = float(pre["de_vec_20yr"].max()) > 0.005
        b1_5 = float(pre["de_vec_5yr"].max()) > 0.005
        b2_20 = (float(pre["dr_geom_20yr_au"].max()) > 0.002) and (float(pre["dag_20yr_au"].max()) > 1e-4)

        # Also check strictly before t_un - 20 yr
        strict_pre = sub[sub["t_yr"] + 20.0 < t_un]
        b1_20_strict = float(strict_pre["de_vec_20yr"].max()) > 0.005

        b_rows.append({
            "group": grp,
            "pert": pert,
            "earlier_unlock_yr": t_un,
            "last_pre_cp_yr": last_pre_t,
            "last_pre_win20_end_yr": win20_end,
            "win20_crosses_unlock": crosses_unlock_20yr,
            "max_pre_de_20yr": float(pre["de_vec_20yr"].max()),
            "max_pre_de_5yr": float(pre["de_vec_5yr"].max()),
            "max_pre_dr_geom_20yr": float(pre["dr_geom_20yr_au"].max()),
            "max_pre_dag_20yr": float(pre["dag_20yr_au"].max()),
            "B1_20yr_pass": b1_20,
            "B1_20yr_strict_pass": b1_20_strict,
            "B1_5yr_pass": b1_5,
            "B2_20yr_pass": b2_20,
        })
    df_b = pd.DataFrame(b_rows)
    df_b.to_csv(os.path.join(S5_DATA, "s5_part1_b1_b2_audit.csv"), index=False)

    # 2) Inspect cross-review/paired_events.csv (window=full, mask=all, G_limit=0.01) & WHFast dt +1e-10 near 18,635 yr
    pe_main = df_pe[(df_pe["window"] == "full") & (df_pe["mask"] == "all") & (np.isclose(df_pe["G_limit"], 0.01))]
    whf_pos_cp = df_cp[(df_cp["group"] == "4body_whfast_dt") & (df_cp["pert"] > 0) & (df_cp["t_yr"] >= 17500) & (df_cp["t_yr"] <= 21600)][
        ["t_yr", "dr_inst_au", "dlam_wrapped_rad", "cum_abs_dlam_rad", "de_vec_20yr", "dr_geom_20yr_au", "dag_20yr_au", "dtheta_20yr_deg"]
    ]

    # 3) Matched-sample log-slope fits with OLS standard errors on valid points in [1e-10, 1e-2] over [12k, 19k]
    slope_rows = []
    for _, sr in body_sum.iterrows():
        grp, pert = sr["group"], float(sr["pert"])
        sub = df_cp[(df_cp["group"] == grp) & ((df_cp["pert"] * pert > 0)) & (df_cp["t_yr"] >= 11900) & (df_cp["t_yr"] <= 19100)].sort_values("t_yr")
        for pcol in ("dlam_wrapped_rad", "cum_abs_dlam_rad"):
            for gcol in ("de_vec_20yr", "dr_geom_20yr_au"):
                m = (sub[pcol] >= 1e-10) & (sub[pcol] <= 1e-2) & (sub[gcol] >= 1e-10) & (sub[gcol] <= 1e-2)
                n_pts = int(m.sum())
                if n_pts >= 3:
                    x = sub.loc[m, "t_yr"].to_numpy()
                    yp = np.log(sub.loc[m, pcol].to_numpy())
                    yg = np.log(sub.loc[m, gcol].to_numpy())
                    xm = x - np.mean(x)
                    sxx = float(np.sum(xm * xm))
                    sp = float(np.sum(xm * (yp - np.mean(yp))) / sxx)
                    sg = float(np.sum(xm * (yg - np.mean(yg))) / sxx)
                    # Standard errors
                    res_p = yp - (np.mean(yp) + sp * xm)
                    res_g = yg - (np.mean(yg) + sg * xm)
                    se_p = math.sqrt(float(np.sum(res_p ** 2)) / max(n_pts - 2, 1) / sxx)
                    se_g = math.sqrt(float(np.sum(res_g ** 2)) / max(n_pts - 2, 1) / sxx)
                    r2_p = 1.0 - float(np.sum(res_p ** 2)) / max(float(np.sum((yp - np.mean(yp)) ** 2)), 1e-30)
                    r2_g = 1.0 - float(np.sum(res_g ** 2)) / max(float(np.sum((yg - np.mean(yg)) ** 2)), 1e-30)
                else:
                    sp = sg = se_p = se_g = r2_p = r2_g = float("nan")
                slope_rows.append({
                    "group": grp,
                    "pert": pert,
                    "phase_col": pcol,
                    "geom_col": gcol,
                    "n_matched_pts": n_pts,
                    "slope_phase": sp,
                    "se_phase": se_p,
                    "r2_phase": r2_p,
                    "slope_geom": sg,
                    "se_geom": se_g,
                    "r2_geom": r2_g,
                })
    df_sl = pd.DataFrame(slope_rows)
    df_sl.to_csv(os.path.join(S5_DATA, "s5_part1_matched_slopes.csv"), index=False)

    return {
        "b1_20yr_count": int(df_b["B1_20yr_pass"].sum()),
        "b1_5yr_count": int(df_b["B1_5yr_pass"].sum()),
        "b2_20yr_count": int(df_b["B2_20yr_pass"].sum()),
        "any_win20_crosses_unlock": bool(df_b["win20_crosses_unlock"].any()),
        "missed_kicks_per_22yr_burst": "1 to 2 kicks (segment spacing = 15.497 yr < 22.0 yr burst)",
        "paired_events_main": pe_main[["case", "sign", "D_year", "G_year", "lag", "G_at_D", "peak_G"]].to_dict(orient="records"),
        "whf_dt_pos_around_18635": whf_pos_cp.to_dict(orient="records"),
    }


def audit_d2_ias15_0p1yr() -> Dict[str, object]:
    """Independently remeasure outer-minus-inner timing from archived 0.1-yr s4_p7_ias15_d2_angles.npz."""
    d2 = np.load(os.path.join(S4_NEON, "data", "s4_p7_ias15_d2_angles.npz"))
    t = d2["t_yr"]
    dt = float(np.median(np.diff(t)))
    psi_rad = np.radians(d2["psi_deg"])
    th_deg = d2["theta_deg"]
    m_base = (t >= 19000.0) & (t <= 20000.0)
    th_c = float(np.median(th_deg[m_base]))
    i180 = np.flatnonzero((t >= 19500.0) & (np.abs(th_deg - th_c) > 180.0))
    i360 = np.flatnonzero((t >= 19500.0) & (np.abs(th_deg - th_c) > 360.0))
    t_th180 = float(t[i180[0]])
    t_th360 = float(t[i360[0]])

    out = {"archived_dt_yr": dt, "original_sampling_dt_yr": 0.01, "t_theta_unlock_180_yr": t_th180, "t_theta_unlock_360_yr": t_th360}
    for W_yr in (50.0, 100.0):
        w_pts = int(round(W_yr / dt))
        s_pts = int(round(10.0 / dt))
        t_starts = t[:-w_pts:s_pts]
        dpsi = psi_rad[w_pts::s_pts] - psi_rad[:-w_pts:s_pts]
        t_psi = float("nan")
        for idx in range(len(t_starts) - 10):
            if t_starts[idx] >= 19500.0 and np.all(dpsi[idx : idx + 10] < 0.0):
                t_psi = float(t_starts[idx])
                break
        out[f"t_psi_turn_W{int(W_yr)}_yr"] = t_psi
        out[f"lag_theta_minus_psi_W{int(W_yr)}_yr"] = t_th180 - t_psi

    # Century bins (100-yr)
    b_psi_neg = float("nan")
    b_th_drop = float("nan")
    for b0 in range(19500, int(t[-1]) - 100, 100):
        mb = (t >= b0) & (t <= b0 + 100.0)
        if np.sum(mb) < 5:
            continue
        if math.isnan(b_psi_neg) and (psi_rad[mb][-1] - psi_rad[mb][0]) < 0.0:
            b_psi_neg = float(b0)
        if math.isnan(b_th_drop) and np.max(np.abs(th_deg[mb] - th_c)) > 180.0:
            b_th_drop = float(b0)
    out["century_bin_psi_neg_start"] = b_psi_neg
    out["century_bin_th_drop_start"] = b_th_drop
    out["century_bin_lag_yr"] = b_th_drop - b_psi_neg
    return out


def main() -> None:
    res = {
        "audit_a1_a2_a3": audit_a1_a2_a3(),
        "audit_b1_b2_b3": audit_b1_b2_b3(),
        "audit_d2_ias15_0p1yr": audit_d2_ias15_0p1yr(),
    }
    with open(os.path.join(S5_DATA, "s5_part1_audit_summary.json"), "w") as f:
        json.dump(res, f, indent=2)
    print("=== [Stage 5 Part 1] Independent Raw-Archive Recomputation Complete ===")
    print("A3 recomputed:", json.dumps(res["audit_a1_a2_a3"]["a3_recomputed"], indent=2))
    print("FD scale spreads:", json.dumps(res["audit_a1_a2_a3"]["fd_scale_spreads"], indent=2))
    print("Empirical 930-yr rolling onset:", json.dumps(res["audit_a1_a2_a3"]["empirical_onset_rolling_930yr"], indent=2))
    print("B1/B2 summary:", {k: res["audit_b1_b2_b3"][k] for k in ("b1_20yr_count", "b1_5yr_count", "b2_20yr_count", "any_win20_crosses_unlock")})
    print("D2 0.1-yr recomputed:", json.dumps(res["audit_d2_ias15_0p1yr"], indent=2))


if __name__ == "__main__":
    main()
