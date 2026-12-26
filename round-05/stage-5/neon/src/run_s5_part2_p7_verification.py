"""
Round 05 Stage 5 (Neon Independent) — Part 2: Phase 7 Verification Under Revised Protocol.
  2A) Analytic Kepler + Static 4-Body Controls + Cancellation-Free FD Cross-Check (1e-7, 1e-8);
  2B) Kick-Consistent Dual-Frame Geometry (Inertial + Outer-Rotating) & Paired Missed-Kick Audit
      on Phase 7 Unrenormalized Free Shadows (IAS15 & WHFast dt, ref & +-1e-10 AU);
  2C) Crossed 4 Physical Starts ({0, +1e-10, -1e-10, +2e-10} AU) x 3 Solver Resolutions
      (WHFast dt, WHFast dt/2, IAS15 eps=1e-9) + IAS15 eps=1e-11 Anchors (14 Variational Runs)
      with Formal Paired-Distribution Variance Decomposition & R1/R2/R3 Gate Evaluation.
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

from common_s5 import (
    BURST_CHECKPOINTS_YR,
    L0_SCALE_AU,
    S5_DATA,
    S5_TS,
    UNITS_META,
    _apply_binary_homothety,
    _rebind_whfast,
    angle_diff_rad,
    build_kepler_control_sim,
    build_v1_4body_sim,
    compute_analytic_kepler_benchmark,
    compute_unlock_marker,
    extract_full_snapshot,
    load_v1_setup,
    run_kick_consistent_burst,
    run_s5_variational_x,
    run_static_fd_safe_check,
)

# Checkpoints where we pair apply_kicks=True vs apply_kicks=False to quantify Stage 4 missed-kick bias
MISSED_KICK_AUDIT_YR = np.array([18000, 18500, 19000, 19500, 20000, 20500, 21000, 21500], dtype=float)


def _worker_var(job: Tuple) -> Dict[str, object]:
    tag, pidx, cal, irow, integ, wdt, eps, dx, is_kep, is_stat, rints = job
    return run_s5_variational_x(
        tag=tag,
        phase_idx=pidx,
        cal=cal,
        irow=irow,
        integrator=integ,
        whfast_dt=wdt,
        ias15_eps=eps,
        dx_pert_au=dx,
        is_kepler=is_kep,
        is_static=is_stat,
        reset_intervals=rints,
    )


def _worker_static_fd(args: Tuple) -> Dict[str, object]:
    cal, irow = args
    return run_static_fd_safe_check(cal=cal, irow=irow, ias15_eps=1e-9, deltas=(1e-7, 1e-8), reset_segs=30)


def run_unrenorm_dual_frame(job: Tuple) -> Dict[str, object]:
    """
    Integrate one unrenormalized trajectory (migrating 4-body or static 4-body),
    saving full-state segment boundaries and running KICK-CONSISTENT dual-frame burst copies
    (plus paired no-kick burst copies on audit epochs if audit_missed_kicks=True).
    """
    t0_wall = time.perf_counter()
    tag, pidx, is_static, integ, wdt, eps, dx, audit_missed_kicks, cal, irow = job
    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    sim = build_v1_4body_sim(cal=cal, irow=irow, integrator=integ, whfast_dt=wdt, ias15_eps=eps, dx_pert_au=dx)

    keys = [
        "t_yr", "px_rel", "py_rel", "pvx_rel", "pvy_rel",
        "s1_x", "s1_y", "s2_x", "s2_y", "out_x", "out_y",
        "a_b", "lam_b", "lam_out", "a_p", "e_p", "varpi_p", "lam_p", "phi_p", "ex", "ey", "X", "Y",
    ]
    rec = {k: np.full(n_segments + 1, np.nan) for k in keys}
    t_kicks_actual = np.full(n_segments, np.nan)

    def store(idx: int, sn: Dict[str, float]) -> None:
        for k in keys:
            rec[k][idx] = sn[k]

    store(0, extract_full_snapshot(sim, is_kepler=False))
    cp_seg_indices = sorted(set(int(np.argmin(np.abs(seg_edges - tc))) for tc in BURST_CHECKPOINTS_YR))
    cp_set = set(cp_seg_indices)
    audit_set = set(int(np.argmin(np.abs(seg_edges - tc))) for tc in MISSED_KICK_AUDIT_YR) if (audit_missed_kicks and not is_static) else set()

    bursts_kicked: Dict[int, Dict[str, object]] = {}
    bursts_nokick: Dict[int, Dict[str, object]] = {}
    if 0 in cp_set:
        bursts_kicked[0] = run_kick_consistent_burst(sim, 0, seg_edges, tau_ab, False, is_static, True, integ, wdt)

    t_now = 0.0
    max_jump = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev
        if not is_static:
            pb = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            pa = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            max_jump = max(max_jump, max(abs(a - b) for a, b in zip(pb, pa)))
            if integ == "whfast":
                _rebind_whfast(sim, wdt)
        sim.integrate(t_aim, exact_finish_time=0 if integ == "whfast" else 1)
        t_now = float(sim.t)
        t_kicks_actual[s] = t_now
        if not is_static:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            pb = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            pa = (sim.particles[2].x, sim.particles[2].y, sim.particles[2].vx, sim.particles[2].vy)
            max_jump = max(max_jump, max(abs(a - b) for a, b in zip(pb, pa)))
            if integ == "whfast":
                _rebind_whfast(sim, wdt)

        sn = extract_full_snapshot(sim, is_kepler=False)
        store(s + 1, sn)
        if (s + 1) in cp_set:
            bursts_kicked[s + 1] = run_kick_consistent_burst(sim, s + 1, seg_edges, tau_ab, False, is_static, True, integ, wdt)
        if (s + 1) in audit_set:
            bursts_nokick[s + 1] = run_kick_consistent_burst(sim, s + 1, seg_edges, tau_ab, False, is_static, False, integ, wdt)

    np.savez_compressed(os.path.join(S5_TS, f"s5_unrenorm_{tag}.npz"), **rec, t_kicks_actual=t_kicks_actual, units_json=json.dumps(UNITS_META))
    t_unlock, A_late, dth_late = compute_unlock_marker(rec["t_yr"], rec["X"], rec["Y"])
    outcome = "static_4body" if is_static else ("sustained_capture" if (A_late < 140.0 and dth_late < 300.0 and math.isnan(t_unlock)) else "temporary_capture")
    return {
        "tag": tag,
        "phase_idx": pidx,
        "is_static": is_static,
        "integrator": integ,
        "dx_pert_au": dx,
        "outcome": outcome,
        "t_unlock_yr": t_unlock,
        "e_final_raw": float(rec["e_p"][-1]),
        "max_jump": max_jump,
        "rec_t": rec["t_yr"],
        "rec_px": rec["px_rel"],
        "rec_py": rec["py_rel"],
        "bursts_kicked": bursts_kicked,
        "bursts_nokick": bursts_nokick,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def summarize_dual_frame_pair(
    ref: Dict[str, object],
    sh: Dict[str, object],
    phase_idx: int,
    group: str,
    pert_str: str,
    use_nokick: bool = False,
) -> Tuple[Dict[str, object], List[Dict[str, object]]]:
    """Compare shadow vs ref in BOTH inertial and outer-companion co-rotating frames."""
    t = ref["rec_t"]
    dr_full = np.hypot(ref["rec_px"] - sh["rec_px"], ref["rec_py"] - sh["rec_py"])
    t_un = np.nanmin([ref["t_unlock_yr"], sh["t_unlock_yr"]]) if (math.isfinite(ref["t_unlock_yr"]) or math.isfinite(sh["t_unlock_yr"])) else float("nan")
    bdict_r = ref["bursts_nokick"] if use_nokick else ref["bursts_kicked"]
    bdict_s = sh["bursts_nokick"] if use_nokick else sh["bursts_kicked"]

    cp_rows = []
    for idx in sorted(set(bdict_r.keys()) & set(bdict_s.keys())):
        b1, b2 = bdict_r[idx], bdict_s[idx]
        tk = float(b1["t_yr"])
        dr_inst = math.hypot(b2["osc"]["px_rel"] - b1["osc"]["px_rel"], b2["osc"]["py_rel"] - b1["osc"]["py_rel"])
        dlam = abs(angle_diff_rad(b2["osc"]["lam_p"], b1["osc"]["lam_p"]))
        dag_20 = abs(b2["avg20"]["a_g"] - b1["avg20"]["a_g"])
        de_5 = math.hypot(b2["avg5"]["ex"] - b1["avg5"]["ex"], b2["avg5"]["ey"] - b1["avg5"]["ey"])
        de_20 = math.hypot(b2["avg20"]["ex"] - b1["avg20"]["ex"], b2["avg20"]["ey"] - b1["avg20"]["ey"])
        dE_rot_20 = math.hypot(b2["avg20"]["X"] - b1["avg20"]["X"], b2["avg20"]["Y"] - b1["avg20"]["Y"])
        dtheta_deg = math.degrees(abs(angle_diff_rad(b2["avg20"]["theta"], b1["avg20"]["theta"])))
        dr_inert = float(np.sqrt(np.mean((b2["r_prof_inert_20"] - b1["r_prof_inert_20"]) ** 2)))
        dr_rot = float(np.sqrt(np.mean((b2["r_prof_rot_20"] - b1["r_prof_rot_20"]) ** 2)))
        G_rot_pct = 100.0 * dr_rot / L0_SCALE_AU

        cp_rows.append({
            "phase_idx": phase_idx,
            "group": group,
            "pert": pert_str,
            "burst_mode": "nokick" if use_nokick else "kicked",
            "t_yr": tk,
            "kicks_in_burst": int(b1["kicks_applied_in_burst"]),
            "dr_inst_au": dr_inst,
            "dlam_wrapped_rad": dlam,
            "dag_20yr_au": dag_20,
            "de_vec_5yr": de_5,
            "de_vec_20yr": de_20,
            "dE_rot_20yr": dE_rot_20,
            "dtheta_20yr_deg": dtheta_deg,
            "dr_geom_inert_au": dr_inert,
            "dr_geom_rot_au": dr_rot,
            "G_rot_pct": G_rot_pct,
        })

    df_cp = pd.DataFrame(cp_rows)
    pre = df_cp[df_cp["t_yr"] < t_un] if math.isfinite(t_un) else df_cp

    def fcross(times: np.ndarray, vals: np.ndarray, thr: float) -> float:
        ii = np.flatnonzero(vals >= thr)
        return float(times[ii[0]]) if len(ii) else float("nan")

    srow = {
        "phase_idx": phase_idx,
        "group": group,
        "pert": pert_str,
        "burst_mode": "nokick" if use_nokick else "kicked",
        "ref_outcome": ref["outcome"],
        "sh_outcome": sh["outcome"],
        "earlier_unlock_yr": t_un,
        "first_D_0p1AU_yr": fcross(t, dr_full, 0.10),
        "first_G_rot_1pct_yr": fcross(df_cp["t_yr"].to_numpy(), df_cp["G_rot_pct"].to_numpy(), 1.0) if len(df_cp) else float("nan"),
        "first_de_20yr_0p005_yr": fcross(df_cp["t_yr"].to_numpy(), df_cp["de_vec_20yr"].to_numpy(), 0.005) if len(df_cp) else float("nan"),
        "max_pre_de_20yr": float(pre["de_vec_20yr"].max()) if len(pre) else float("nan"),
        "max_pre_de_5yr": float(pre["de_vec_5yr"].max()) if len(pre) else float("nan"),
        "max_pre_dr_inert_au": float(pre["dr_geom_inert_au"].max()) if len(pre) else float("nan"),
        "max_pre_dr_rot_au": float(pre["dr_geom_rot_au"].max()) if len(pre) else float("nan"),
        "max_pre_G_rot_pct": float(pre["G_rot_pct"].max()) if len(pre) else float("nan"),
        "max_pre_dag_au": float(pre["dag_20yr_au"].max()) if len(pre) else float("nan"),
        "end_G_rot_pct": float(df_cp["G_rot_pct"].iloc[-1]) if len(df_cp) else float("nan"),
        "B1_20yr_pass": bool(len(pre) and float(pre["de_vec_20yr"].max()) > 0.005),
        "B2_inert_pass": bool(len(pre) and float(pre["dr_geom_inert_au"].max()) > 0.002 and float(pre["dag_20yr_au"].max()) > 1e-4),
        "R3_rot_1pct_pre_unlock": bool(len(pre) and float(pre["G_rot_pct"].max()) >= 1.0),
    }
    return srow, cp_rows


def decompose_crossed_variance(df_cross: pd.DataFrame) -> Dict[str, object]:
    """
    Formal two-way variance decomposition on the 4 starts x 3 solvers crossed matrix
    (exact s6 variational FTLE on seg 780-1224, 1230-1500, and 0-1500).
    """
    sub = df_cross[(df_cross["reset_segs"] == 6) & (df_cross["solver_group"].isin(["whfast_dt", "whfast_dt2", "ias15_eps9"]))].copy()
    out = {}
    for col in ("rate_780_1224", "rate_1230_1500", "rate_0_1500"):
        piv = sub.pivot(index="dx_pert_au", columns="solver_group", values=col)
        mat = piv.to_numpy(dtype=float)  # shape (4 starts, 3 solvers)
        grand = float(np.mean(mat))
        # Within-solver std across 4 physical starts -> realization scatter
        sd_real_by_solver = np.std(mat, axis=0, ddof=1)
        sigma_real = float(np.sqrt(np.mean(sd_real_by_solver ** 2)))
        # Within-start std across 3 numerical solvers -> solver scatter
        sd_num_by_start = np.std(mat, axis=1, ddof=1)
        sigma_num = float(np.sqrt(np.mean(sd_num_by_start ** 2)))

        # Exact paired differences:
        # 1) Same-solver, different physical start (all pairs of 4 starts within each solver -> 3 * 6 = 18 pairs)
        real_pair_diffs = []
        for c in range(mat.shape[1]):
            for i in range(mat.shape[0]):
                for j in range(i + 1, mat.shape[0]):
                    real_pair_diffs.append(abs(mat[i, c] - mat[j, c]))
        # 2) Same-start, different solver (all pairs of 3 solvers within each start -> 4 * 3 = 12 pairs)
        num_pair_diffs = []
        for r in range(mat.shape[0]):
            for i in range(mat.shape[1]):
                for j in range(i + 1, mat.shape[1]):
                    num_pair_diffs.append(abs(mat[r, i] - mat[r, j]))

        # Two-way ANOVA sums of squares
        ss_start = float(mat.shape[1] * np.sum((np.mean(mat, axis=1) - grand) ** 2))
        ss_solver = float(mat.shape[0] * np.sum((np.mean(mat, axis=0) - grand) ** 2))
        ss_tot = float(np.sum((mat - grand) ** 2))
        ss_inter = max(0.0, ss_tot - ss_start - ss_solver)

        # IAS15 1e-9 vs 1e-11 paired diff at dx0 = 0 and +1e-10
        ias11_sub = df_cross[(df_cross["reset_segs"] == 6) & (df_cross["solver_group"] == "ias15_eps11")]
        ias9_sub = df_cross[(df_cross["reset_segs"] == 6) & (df_cross["solver_group"] == "ias15_eps9")]
        tol_diffs = []
        for dxv in ias11_sub["dx_pert_au"].unique():
            v11 = float(ias11_sub[ias11_sub["dx_pert_au"] == dxv][col].iloc[0])
            v9 = float(ias9_sub[ias9_sub["dx_pert_au"] == dxv][col].iloc[0])
            tol_diffs.append(abs(v9 - v11))

        out[col] = {
            "grand_mean": grand,
            "sigma_real_within_solver": sigma_real,
            "sigma_num_within_start": sigma_num,
            "ratio_sigma_real_over_num": sigma_real / max(sigma_num, 1e-15),
            "median_abs_pair_diff_real": float(np.median(real_pair_diffs)),
            "max_abs_pair_diff_real": float(np.max(real_pair_diffs)),
            "median_abs_pair_diff_num": float(np.median(num_pair_diffs)),
            "max_abs_pair_diff_num": float(np.max(num_pair_diffs)),
            "ias9_vs_ias11_abs_diffs": tol_diffs,
            "anova_ss_start_frac": ss_start / max(ss_tot, 1e-30),
            "anova_ss_solver_frac": ss_solver / max(ss_tot, 1e-30),
            "anova_ss_interaction_frac": ss_inter / max(ss_tot, 1e-30),
            "realization_dominates_or_parity": bool((sigma_real / max(sigma_num, 1e-15)) >= 1.0),
            "realization_falsified": bool(sigma_num > 2.0 * sigma_real),
        }
    return out


def main() -> None:
    t0_all = time.perf_counter()
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    seg_edges = np.linspace(0.0, float(cal["t_end"]), 1501)

    print("=== [Stage 5 Part 2A] Analytic Kepler Benchmark + Numerical Controls (Kepler & Static 4-Body) ===", flush=True)
    ak = compute_analytic_kepler_benchmark(irow7, seg_edges)
    print("  Analytic Kepler exact rates:", json.dumps(ak["rates"], indent=2), flush=True)

    # Launch 2A controls + 2C crossed variational matrix in optimized 4-core pool!
    # 2A numerical variational controls: Kepler (IAS15, WHFast dt), Static 4-body (IAS15)
    # 2C crossed matrix: 4 starts x 3 solvers + 2 IAS15 eps=1e-11 anchors = 14 runs
    var_jobs = [
        # Longest jobs first (IAS15 eps=1e-11 & IAS15 2-probe anchors) for optimal 4-core load balancing
        ("ias15_eps11_dx0", 7, cal, irow7, "ias15", 1.25e-4, 1e-11, 0.0, False, False, (6, 30)),
        ("ias15_eps11_dxp1", 7, cal, irow7, "ias15", 1.25e-4, 1e-11, +1e-10, False, False, (6,)),
        ("ias15_eps9_dx0", 7, cal, irow7, "ias15", 1.25e-4, 1e-9, 0.0, False, False, (6, 30)),
        ("ias15_eps9_dxp1", 7, cal, irow7, "ias15", 1.25e-4, 1e-9, +1e-10, False, False, (6,)),
        ("ias15_eps9_dxm1", 7, cal, irow7, "ias15", 1.25e-4, 1e-9, -1e-10, False, False, (6,)),
        ("ias15_eps9_dxp2", 7, cal, irow7, "ias15", 1.25e-4, 1e-9, +2e-10, False, False, (6,)),
        ("static_ias15_dx0", 7, cal, irow7, "ias15", 1.25e-4, 1e-9, 0.0, False, True, (6, 30)),
        ("whfast_dt2_dx0", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, 0.0, False, False, (6, 30)),
        ("whfast_dt2_dxp1", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, +1e-10, False, False, (6,)),
        ("whfast_dt2_dxm1", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, -1e-10, False, False, (6,)),
        ("whfast_dt2_dxp2", 7, cal, irow7, "whfast", 6.25e-5, 1e-9, +2e-10, False, False, (6,)),
        ("whfast_dt_dx0", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, 0.0, False, False, (6, 30)),
        ("whfast_dt_dxp1", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, +1e-10, False, False, (6,)),
        ("whfast_dt_dxm1", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, -1e-10, False, False, (6,)),
        ("whfast_dt_dxp2", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, +2e-10, False, False, (6,)),
        ("kepler_ias15", 7, cal, irow7, "ias15", 1.25e-4, 1e-9, 0.0, True, False, (6, 30)),
        ("kepler_whfast_dt", 7, cal, irow7, "whfast", 1.25e-4, 1e-9, 0.0, True, False, (6, 30)),
    ]

    var_rows = []
    static_fd_rows = []
    kepler_errors = {}
    timings = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_var, jb): ("var", jb[0]) for jb in var_jobs}
        futs[ex.submit(_worker_static_fd, (cal, irow7))] = ("sfd", "static_fd_safe")
        for fut in as_completed(futs):
            kind, tg = futs[fut]
            res = fut.result()
            if kind == "sfd":
                timings[tg] = float(res["wall_sec"])
                static_fd_rows.extend(res["rows"])
                for r in res["rows"]:
                    print(
                        f"  done sfd {r['tag']:18s} | 780-1224={r['rate_780_1224']:.3e} | "
                        f"1230-1500={r['rate_1230_1500']:.3e} | full={r['rate_0_1500']:.3e} | {r['wall_sec']:.1f}s",
                        flush=True,
                    )
                continue
            timings[f"var_{tg}"] = float(res["wall_sec"])
            for r in res["rows"]:
                # Tag solver_group cleanly
                if tg.startswith("ias15_eps11"):
                    sg = "ias15_eps11"
                elif tg.startswith("ias15_eps9"):
                    sg = "ias15_eps9"
                elif tg.startswith("whfast_dt2"):
                    sg = "whfast_dt2"
                elif tg.startswith("whfast_dt"):
                    sg = "whfast_dt"
                else:
                    sg = tg
                r["solver_group"] = sg
                var_rows.append(r)

            if tg in ("kepler_ias15", "kepler_whfast_dt"):
                pos_err = float(np.max(np.hypot(res["ref_x_hist"] - ak["pos_x"], res["ref_y_hist"] - ak["pos_y"])))
                cl_errs = [abs(res["bound_cl_s6"][sb] - ak["cum_log"][sb]) for sb in (390, 774, 780, 1224, 1230, 1500)]
                r6 = [x for x in res["rows"] if x["reset_segs"] == 6][0]
                kepler_errors[tg] = {
                    "max_pos_err_au": pos_err,
                    "max_cum_log_err": max(cl_errs),
                    "rate_err_780_1224": abs(r6["rate_780_1224"] - ak["rates"]["precursor_780_1224"]["rate_yr_inv"]),
                    "rate_err_1230_1500": abs(r6["rate_1230_1500"] - ak["rates"]["late_1230_1500"]["rate_yr_inv"]),
                    "rate_err_0_1500": abs(r6["rate_0_1500"] - ak["rates"]["full_0_1500"]["rate_yr_inv"]),
                }
            r0 = res["rows"][0]
            print(
                f"  done var {tg:18s} | 780-1224={r0['rate_780_1224']:.3e} | 1230-1500={r0['rate_1230_1500']:.3e} | "
                f"full={r0['rate_0_1500']:.3e} | J={r0['max_kick_j_err']:.1e} sv={r0['max_star_var']:.1e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    df_var = pd.DataFrame(var_rows)
    df_var.to_csv(os.path.join(S5_DATA, "s5_part2_p7_crossed_var.csv"), index=False)
    df_sfd = pd.DataFrame(static_fd_rows)
    df_sfd.to_csv(os.path.join(S5_DATA, "s5_part2_static_fd_safe.csv"), index=False)

    # Part 2B: Kick-Consistent Dual-Frame Geometry & Missed-Kick Audit on p=7 (IAS15, WHFast dt, Static IAS15)
    print("\n=== [Stage 5 Part 2B] Kick-Consistent Dual-Frame Geometry & Missed-Kick Audit (p=7 + Static) ===", flush=True)
    un_jobs = [
        ("p7_ias15_ref", 7, False, "ias15", 1.25e-4, 1e-9, 0.0, True, cal, irow7),
        ("p7_ias15_plus1e10", 7, False, "ias15", 1.25e-4, 1e-9, +1e-10, True, cal, irow7),
        ("p7_ias15_minus1e10", 7, False, "ias15", 1.25e-4, 1e-9, -1e-10, True, cal, irow7),
        ("p7_static_ias15_ref", 7, True, "ias15", 1.25e-4, 1e-9, 0.0, False, cal, irow7),
        ("p7_static_ias15_plus1e10", 7, True, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow7),
        ("p7_static_ias15_minus1e10", 7, True, "ias15", 1.25e-4, 1e-9, -1e-10, False, cal, irow7),
        ("p7_whfast_dt_ref", 7, False, "whfast", 1.25e-4, 1e-9, 0.0, True, cal, irow7),
        ("p7_whfast_dt_plus1e10", 7, False, "whfast", 1.25e-4, 1e-9, +1e-10, True, cal, irow7),
        ("p7_whfast_dt_minus1e10", 7, False, "whfast", 1.25e-4, 1e-9, -1e-10, True, cal, irow7),
    ]
    un_res: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_unrenorm_dual_frame, jb): jb[0] for jb in un_jobs}
        for fut in as_completed(futs):
            tg = futs[fut]
            res = fut.result()
            un_res[tg] = res
            timings[f"un_{tg}"] = float(res["wall_sec"])
            print(
                f"  done unrenorm {tg:26s} | {res['outcome']:18s} | t_un={res['t_unlock_yr']:8.1f} | "
                f"e_fin={res['e_final_raw']:.4f} | jump={res['max_jump']:.1e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    pair_specs = [
        ("4body_ias15", "p7_ias15_ref", "p7_ias15_plus1e10", "+1e-10", True),
        ("4body_ias15", "p7_ias15_ref", "p7_ias15_minus1e10", "-1e-10", True),
        ("4body_whfast_dt", "p7_whfast_dt_ref", "p7_whfast_dt_plus1e10", "+1e-10", True),
        ("4body_whfast_dt", "p7_whfast_dt_ref", "p7_whfast_dt_minus1e10", "-1e-10", True),
        ("static_ias15", "p7_static_ias15_ref", "p7_static_ias15_plus1e10", "+1e-10", False),
        ("static_ias15", "p7_static_ias15_ref", "p7_static_ias15_minus1e10", "-1e-10", False),
    ]
    sum_rows, cp_rows, kick_audit_rows = [], [], []
    for grp, rtag, stag, plab, has_nk in pair_specs:
        sr, crs = summarize_dual_frame_pair(un_res[rtag], un_res[stag], 7, grp, plab, use_nokick=False)
        sum_rows.append(sr)
        cp_rows.extend(crs)
        if has_nk:
            sr_nk, crs_nk = summarize_dual_frame_pair(un_res[rtag], un_res[stag], 7, grp, plab, use_nokick=True)
            df_k = pd.DataFrame(crs).set_index("t_yr")
            df_nk = pd.DataFrame(crs_nk).set_index("t_yr")
            for tk in df_nk.index:
                if tk in df_k.index:
                    de_k, de_nk = float(df_k.loc[tk, "de_vec_20yr"]), float(df_nk.loc[tk, "de_vec_20yr"])
                    gr_k, gr_nk = float(df_k.loc[tk, "G_rot_pct"]), float(df_nk.loc[tk, "G_rot_pct"])
                    gi_k, gi_nk = float(df_k.loc[tk, "dr_geom_inert_au"]), float(df_nk.loc[tk, "dr_geom_inert_au"])
                    kick_audit_rows.append({
                        "group": grp,
                        "pert": plab,
                        "t_yr": float(tk),
                        "kicks_applied": int(df_k.loc[tk, "kicks_in_burst"]),
                        "de_20yr_kicked": de_k,
                        "de_20yr_nokick": de_nk,
                        "de_rel_diff_pct": 100.0 * abs(de_k - de_nk) / max(de_k, 1e-15),
                        "G_rot_pct_kicked": gr_k,
                        "G_rot_pct_nokick": gr_nk,
                        "G_rot_rel_diff_pct": 100.0 * abs(gr_k - gr_nk) / max(gr_k, 1e-15),
                        "dr_inert_kicked": gi_k,
                        "dr_inert_nokick": gi_nk,
                        "dr_inert_rel_diff_pct": 100.0 * abs(gi_k - gi_nk) / max(gi_k, 1e-15),
                    })

    df_sum = pd.DataFrame(sum_rows)
    df_cp = pd.DataFrame(cp_rows)
    df_ka = pd.DataFrame(kick_audit_rows)
    df_sum.to_csv(os.path.join(S5_DATA, "s5_part2_p7_dualframe_summary.csv"), index=False)
    df_cp.to_csv(os.path.join(S5_DATA, "s5_part2_p7_dualframe_bursts.csv"), index=False)
    df_ka.to_csv(os.path.join(S5_DATA, "s5_part2_missed_kick_audit.csv"), index=False)

    # Evaluate R1, R2, R3 gates
    vdecomp = decompose_crossed_variance(df_var)
    # R1 checks
    max_kep_cl_err = max(kepler_errors[k]["max_cum_log_err"] for k in kepler_errors)
    max_kep_rate_err = max(max(kepler_errors[k]["rate_err_780_1224"], kepler_errors[k]["rate_err_1230_1500"], kepler_errors[k]["rate_err_0_1500"]) for k in kepler_errors)
    max_j_err = float(df_var["max_kick_j_err"].max())
    max_sv_err = float(df_var["max_star_var"].max())
    # Reset interval s6 vs s30 relative diff on all dx0=0 anchors
    int_diffs = []
    for tg in ("whfast_dt_dx0", "whfast_dt2_dx0", "ias15_eps9_dx0", "ias15_eps11_dx0", "static_ias15_dx0", "kepler_ias15"):
        sub_t = df_var[df_var["tag"] == tg]
        if set(sub_t["reset_segs"]) == {6, 30}:
            r6 = sub_t[sub_t["reset_segs"] == 6].iloc[0]
            r30 = sub_t[sub_t["reset_segs"] == 30].iloc[0]
            for col in ("rate_780_1224", "rate_1230_1500", "rate_0_1500"):
                int_diffs.append(abs(float(r6[col]) - float(r30[col])) / max(abs(float(r6[col])), 1e-12))
    max_int_rel = max(int_diffs) if int_diffs else float("nan")
    r1_pass = (max_kep_cl_err < 1e-4) and (max_kep_rate_err < 1e-6) and (max_j_err == 0.0) and (max_sv_err == 0.0) and (max_int_rel < 0.01)

    # R2 checks: all 14 migrating runs > 10x (780-1224) and > 100x (1230-1500) BOTH analytic Kepler & static 4-body
    st_row = df_var[(df_var["tag"] == "static_ias15_dx0") & (df_var["reset_segs"] == 6)].iloc[0]
    base_pre = max(ak["rates"]["precursor_780_1224"]["rate_yr_inv"], float(st_row["rate_780_1224"]))
    base_late = max(ak["rates"]["late_1230_1500"]["rate_yr_inv"], float(st_row["rate_1230_1500"]))
    mig_s6 = df_var[(~df_var["is_kepler"]) & (~df_var["is_static"]) & (df_var["reset_segs"] == 6)]
    min_ratio_pre = float(mig_s6["rate_780_1224"].min()) / base_pre
    min_ratio_late = float(mig_s6["rate_1230_1500"].min()) / base_late
    r2_pass = (min_ratio_pre > 10.0) and (min_ratio_late > 100.0)

    # Static geometry control check (R3 falsifier)
    static_max_G = float(df_sum[df_sum["group"] == "static_ias15"]["max_pre_G_rot_pct"].max())
    r3_control_ok = static_max_G < 1.0

    gate = {
        "R1_numerical_self_checks": {
            "max_kepler_cum_log_err": max_kep_cl_err,
            "max_kepler_rate_err": max_kep_rate_err,
            "max_kick_j_err": max_j_err,
            "max_star_var_err": max_sv_err,
            "max_s6_vs_s30_rel_diff": max_int_rel,
            "pass": bool(r1_pass),
        },
        "R2_phase7_excess_growth": {
            "analytic_kepler_780_1224": ak["rates"]["precursor_780_1224"]["rate_yr_inv"],
            "static_4body_780_1224": float(st_row["rate_780_1224"]),
            "analytic_kepler_1230_1500": ak["rates"]["late_1230_1500"]["rate_yr_inv"],
            "static_4body_1230_1500": float(st_row["rate_1230_1500"]),
            "min_migrating_ratio_780_1224": min_ratio_pre,
            "min_migrating_ratio_1230_1500": min_ratio_late,
            "pass": bool(r2_pass),
        },
        "R3_static_control_max_G_rot_pct": static_max_G,
        "R3_control_ok": bool(r3_control_ok),
        "variance_decomposition": vdecomp,
        "proceed_to_part3_p0_p15": bool(r1_pass and r2_pass and r3_control_ok),
    }

    meta = {
        "part": "Stage5_Part2_Phase7_Verification",
        "units": UNITS_META,
        "kepler_control_errors": kepler_errors,
        "static_fd_safe": static_fd_rows,
        "gate": gate,
        "wall_sec": time.perf_counter() - t0_all,
        "timings_sec": timings,
    }
    with open(os.path.join(S5_DATA, "s5_part2_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== Stage 5 Part 2 Gate & Crossed Variance Decomposition ===")
    print(json.dumps(gate, indent=2))
    print(f"Part 2 total wall time: {meta['wall_sec']:.1f} s ({meta['wall_sec']/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    main()
