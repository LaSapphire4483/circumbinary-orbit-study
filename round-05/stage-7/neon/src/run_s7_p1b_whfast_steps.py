"""
Round 05 Stage 7 (Part 1B, Neon Independent) — Direct WHFast Integer Step Count (`sim.steps_done`) Fix.

Preserves original Stage 5 R1 FAIL (2.67e-4) and Stage 6 R1_v2 FAIL (1.80e-4) verbatim without
modifying any prior stage files.

Implements frozen preregistration_p1_1a1b §3:
  1. Runs REBOUND 5.2.5 2-probe (s6, s30) Kepler control (whfast, safe_mode=0, corrector=11,
     dt=0.000125 yr, exact_finish_time=0) reading `sim.steps_done` DIRECTLY (never substituting
     round(sim.t/dt) into the true count column), under BOTH:
       - `float_precision='round_trip'` CSV parsing
       - default pandas CSV parsing
     logging exact IEEE-754 `.hex()` initial states.
  2. Audits all 250 six-segment checkpoints (highlighting 390, 774, 780, 1224, 1230, 1500),
     saving t_target, sim.t, n_est=round(sim.t/dt), t_est=n_est*dt, steps_done, delta_N=n_est-steps_done,
     t_counted=steps_done*dt, exact pre-reset L6/L30 (zero interpolation at 1224), and independent
     complex-step Kepler tangent error across all 4 clocks.
  3. Runs independent `kepler_ias15_2probe`, `static_ias15_2probe`, and `p7_ias15_2probe` controls
     and adjudicates each frozen 1B gate separately.

Outputs:
  data/p1b_whfast_250checkpoints_rt.csv
  data/p1b_whfast_250checkpoints_default.csv
  data/p1b_six_checkpoints.csv
  data/p1b_reset_invariance.csv
  data/p1b_summary.json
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

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S7_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S7_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S7_DIR, "..", "..", ".."))

CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "v1_calibration.json")
INIT_CSV = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "v1_16phase_initial_states.csv")
S5_R1_JSON = os.path.join(REPO_ROOT, "round-05", "stage-5", "neon", "data", "r1_calibration_summary.json")
S6_R1_JSON = os.path.join(REPO_ROOT, "round-05", "stage-6", "neon", "data", "s6_p2_r1_v2_summary.json")

S4_SRC = os.path.join(REPO_ROOT, "round-05", "stage-4", "neon", "src")
S5_SRC = os.path.join(REPO_ROOT, "round-05", "stage-5", "neon", "src")
for p in (S5_SRC, S4_SRC):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_s4 import (  # noqa: E402
    L0_SCALE_AU,
    V0_SCALE_AU_YR,
    _apply_binary_homothety,
    _rebind_whfast,
    build_kepler_control_sim,
    build_v1_4body_sim,
)
from common_s5 import _analytic_kepler_state_complex  # noqa: E402

SIX_CHECKPOINTS = [390, 774, 780, 1224, 1230, 1500]
WINDOWS = [(0, 390), (390, 774), (780, 1224), (1230, 1500), (0, 1500)]


def analytic_kepler_cum_log_at_times(irow: Dict[str, float], times: np.ndarray) -> np.ndarray:
    x0, y0 = float(irow["p_rel_x"]), float(irow["p_rel_y"])
    vx0, vy0 = float(irow["p_rel_vx"]), float(irow["p_rel_vy"])
    h_cs = 1e-30
    out = np.empty(len(times), dtype=np.float64)
    for k, tk in enumerate(times):
        xc, yc, vxc, vyc = _analytic_kepler_state_complex(
            x0 + 1j * h_cs * L0_SCALE_AU, y0, vx0, vy0, float(tk)
        )
        wx = float(np.imag(xc) / h_cs) / L0_SCALE_AU
        wy = float(np.imag(yc) / h_cs) / L0_SCALE_AU
        wvx = float(np.imag(vxc) / h_cs) / V0_SCALE_AU_YR
        wvy = float(np.imag(vyc) / h_cs) / V0_SCALE_AU_YR
        wn = math.sqrt(wx * wx + wy * wy + wvx * wvx + wvy * wvy)
        out[k] = math.log(max(wn, 1e-300))
    return out


def _run_2probe_audit(job: Tuple) -> Dict[str, object]:
    t0_wall = time.perf_counter()
    tag, cal, irow, integ, wdt, eps, is_kep, is_stat, csv_mode = job
    rints = (6, 30)
    n_segments = 1500
    t_end = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_edges = np.linspace(0.0, t_end, n_segments + 1)

    if is_kep:
        sim = build_kepler_control_sim(irow=irow, integrator=integ, whfast_dt=wdt, ias15_eps=eps, dx_pert_au=0.0)
        ref_idx = 1
        massive_indices = [0]
    else:
        sim = build_v1_4body_sim(cal=cal, irow=irow, integrator=integ, whfast_dt=wdt, ias15_eps=eps, dx_pert_au=0.0)
        ref_idx = 2
        massive_indices = [0, 1, 3]

    use_tp_var = (integ == "ias15")
    vsets = []
    for _ in rints:
        if use_tp_var:
            vs = sim.add_variation(testparticle=ref_idx)
            vp = vs.particles[0]
        else:
            vs = sim.add_variation()
            vp = vs.particles[ref_idx]
        vp.x = float(L0_SCALE_AU)
        vp.y = 0.0
        vp.vx = 0.0
        vp.vy = 0.0
        vsets.append(vs)

    if integ == "whfast":
        _rebind_whfast(sim, wdt)
    else:
        sim.integrator = "ias15"
        sim.integrator.epsilon = eps
        sim.dt = min(wdt, 2.5e-4)

    n_p = len(rints)
    cum_log = [0.0 for _ in range(n_p)]
    do_kicks = (not is_kep) and (not is_stat)
    max_kick_j_err = 0.0
    max_star_var = 0.0

    def read_v() -> np.ndarray:
        arr = np.empty((n_p, 4), dtype=np.float64)
        for j, vs in enumerate(vsets):
            vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
            arr[j] = [vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR]
        return arr

    # Record every 6-segment checkpoint (250 checkpoints: seg 6, 12, ..., 1500) PLUS seg 0
    checkpoints: List[Dict[str, object]] = [{
        "seg": 0,
        "t_target": 0.0,
        "sim_t": 0.0,
        "n_est": 0,
        "t_est": 0.0,
        "steps_done": int(sim.steps_done),
        "delta_N": 0,
        "t_counted": 0.0,
        "L6": 0.0,
        "L30": 0.0,
    }]

    t_now = 0.0
    for s in range(n_segments):
        t_prev = t_now
        t_aim = float(seg_edges[s + 1])
        dt_sub = t_aim - t_prev
        if do_kicks:
            wb = read_v()
            _apply_binary_homothety(sim, math.exp(0.5 * dt_sub / tau_ab))
            wa = read_v()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integ == "whfast":
                _rebind_whfast(sim, wdt)

        sim.integrate(t_aim, exact_finish_time=0 if integ == "whfast" else 1)
        t_now = float(sim.t)
        steps_direct = int(sim.steps_done)

        if do_kicks:
            dt_rem = (t_now - t_prev) - 0.5 * dt_sub
            wb = read_v()
            _apply_binary_homothety(sim, math.exp(dt_rem / tau_ab))
            wa = read_v()
            max_kick_j_err = max(max_kick_j_err, float(np.max(np.abs(wa - wb))))
            if integ == "whfast":
                _rebind_whfast(sim, wdt)

        seg_num = s + 1
        # Exact pre-reset instantaneous cumulative log stretch at EVERY 6-segment checkpoint!
        if seg_num % 6 == 0:
            wv = read_v()
            l_vals = [cum_log[j] + math.log(max(float(np.linalg.norm(wv[j])), 1e-300)) for j in range(n_p)]
            n_est = int(round(t_now / wdt)) if integ == "whfast" else -1
            t_est = n_est * wdt if integ == "whfast" else float("nan")
            t_counted = steps_direct * wdt if integ == "whfast" else float("nan")
            delta_n = (n_est - steps_direct) if integ == "whfast" else 0
            checkpoints.append({
                "seg": seg_num,
                "t_target": t_aim,
                "sim_t": t_now,
                "n_est": n_est,
                "t_est": t_est,
                "steps_done": steps_direct,
                "delta_N": delta_n,
                "t_counted": t_counted,
                "L6": float(l_vals[0]),
                "L30": float(l_vals[1]),
            })

        any_reset = False
        for j, iseg in enumerate(rints):
            if (seg_num % iseg == 0) or (seg_num == n_segments):
                vs = vsets[j]
                if not use_tp_var:
                    for mi in massive_indices:
                        pm = vs.particles[mi]
                        max_star_var = max(max_star_var, abs(pm.x), abs(pm.y), abs(pm.vx), abs(pm.vy))
                vp = vs.particles[0] if use_tp_var else vs.particles[ref_idx]
                w = np.array([vp.x / L0_SCALE_AU, vp.y / L0_SCALE_AU, vp.vx / V0_SCALE_AU_YR, vp.vy / V0_SCALE_AU_YR])
                wn = float(np.linalg.norm(w))
                cum_log[j] += math.log(max(wn, 1e-300))
                vp.x /= wn
                vp.y /= wn
                vp.vx /= wn
                vp.vy /= wn
                any_reset = True

        if any_reset and integ == "whfast":
            _rebind_whfast(sim, wdt)

    return {
        "tag": tag,
        "csv_mode": csv_mode,
        "integrator": integ,
        "whfast_dt": wdt,
        "is_kep": is_kep,
        "is_stat": is_stat,
        "max_kick_j_err": max_kick_j_err,
        "max_star_var": max_star_var,
        "checkpoints": checkpoints,
        "wall_sec": time.perf_counter() - t0_wall,
    }


def main() -> None:
    t0_all = time.perf_counter()
    os.makedirs(DATA_DIR, exist_ok=True)

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)

    # Load Phase 7 under BOTH float_precision='round_trip' and default CSV parsing
    df_rt = pd.read_csv(INIT_CSV, float_precision="round_trip")
    df_def = pd.read_csv(INIT_CSV)
    irow7_rt = df_rt[df_rt["phase_idx"] == 7].iloc[0].to_dict()
    irow7_def = df_def[df_def["phase_idx"] == 7].iloc[0].to_dict()

    hex_audit = {}
    for col in ("p_rel_x", "p_rel_y", "p_rel_vx", "p_rel_vy"):
        v_rt = float(irow7_rt[col])
        v_def = float(irow7_def[col])
        hex_audit[col] = {
            "round_trip_hex": v_rt.hex(),
            "default_hex": v_def.hex(),
            "exact_bit_match": (v_rt.hex() == v_def.hex()),
            "abs_diff": abs(v_rt - v_def),
        }

    print(f"=== [Stage 7 Part 1B] Direct sim.steps_done Audit (REBOUND {rebound.__version__}) ===", flush=True)
    for col, info in hex_audit.items():
        print(f"  {col:8s}: rt={info['round_trip_hex']} | def={info['default_hex']} | eq={info['exact_bit_match']}", flush=True)

    jobs = [
        ("kepler_whfast_rt", cal, irow7_rt, "whfast", 1.25e-4, 1e-9, True, False, "round_trip"),
        ("kepler_whfast_default", cal, irow7_def, "whfast", 1.25e-4, 1e-9, True, False, "default"),
        ("kepler_ias15_rt", cal, irow7_rt, "ias15", 1.25e-4, 1e-9, True, False, "round_trip"),
        ("static_ias15_rt", cal, irow7_rt, "ias15", 1.25e-4, 1e-9, False, True, "round_trip"),
        ("p7_ias15_rt", cal, irow7_rt, "ias15", 1.25e-4, 1e-9, False, False, "round_trip"),
    ]

    res_map: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_run_2probe_audit, jb): jb[0] for jb in jobs}
        for fut in as_completed(futs):
            tg = futs[fut]
            r = fut.result()
            res_map[tg] = r
            print(
                f"  done {tg:24s} | J={r['max_kick_j_err']:.1e} sv={r['max_star_var']:.1e} | {r['wall_sec']:.1f}s",
                flush=True,
            )

    # Evaluate exact analytic Kepler tangent across ALL 250 six-segment checkpoints for both WHFast runs
    whfast_audits = {}
    six_rows = []
    for tg, irow, fname in (
        ("kepler_whfast_rt", irow7_rt, "p1b_whfast_250checkpoints_rt.csv"),
        ("kepler_whfast_default", irow7_def, "p1b_whfast_250checkpoints_default.csv"),
    ):
        df_cp = pd.DataFrame(res_map[tg]["checkpoints"])
        df_250 = df_cp[df_cp["seg"] > 0].copy().reset_index(drop=True)
        cl_tgt = analytic_kepler_cum_log_at_times(irow, df_250["t_target"].to_numpy())
        cl_simt = analytic_kepler_cum_log_at_times(irow, df_250["sim_t"].to_numpy())
        cl_est = analytic_kepler_cum_log_at_times(irow, df_250["t_est"].to_numpy())
        cl_cnt = analytic_kepler_cum_log_at_times(irow, df_250["t_counted"].to_numpy())

        df_250["L_an_t_target"] = cl_tgt
        df_250["L_an_sim_t"] = cl_simt
        df_250["L_an_t_est"] = cl_est
        df_250["L_an_t_counted"] = cl_cnt
        df_250["err_t_target"] = np.abs(df_250["L6"] - cl_tgt)
        df_250["err_sim_t"] = np.abs(df_250["L6"] - cl_simt)
        df_250["err_t_est"] = np.abs(df_250["L6"] - cl_est)
        df_250["err_t_counted"] = np.abs(df_250["L6"] - cl_cnt)
        df_250.to_csv(os.path.join(DATA_DIR, fname), index=False)

        undercount_segs = df_250[df_250["delta_N"] == -1]["seg"].astype(int).tolist()
        overcount_segs = df_250[df_250["delta_N"] == 1]["seg"].astype(int).tolist()
        other_segs = df_250[~df_250["delta_N"].isin([-1, 0, 1])]["seg"].astype(int).tolist()
        df_six = df_250[df_250["seg"].isin(SIX_CHECKPOINTS)].copy()

        for _, row in df_six.iterrows():
            six_rows.append({
                "run": tg,
                "seg": int(row["seg"]),
                "t_target": float(row["t_target"]),
                "sim_t": float(row["sim_t"]),
                "n_est": int(row["n_est"]),
                "steps_done": int(row["steps_done"]),
                "delta_N": int(row["delta_N"]),
                "t_est": float(row["t_est"]),
                "t_counted": float(row["t_counted"]),
                "L6": float(row["L6"]),
                "L30": float(row["L30"]),
                "err_t_target": float(row["err_t_target"]),
                "err_sim_t": float(row["err_sim_t"]),
                "err_t_est": float(row["err_t_est"]),
                "err_t_counted": float(row["err_t_counted"]),
            })

        seg1224_row = df_250[df_250["seg"] == 1224].iloc[0]
        whfast_audits[tg] = {
            "n_checkpoints": int(len(df_250)),
            "n_undercount_minus1": int(len(undercount_segs)),
            "n_overcount_plus1": int(len(overcount_segs)),
            "n_other_deltaN": int(len(other_segs)),
            "undercount_segs": undercount_segs,
            "seg1224_n_est": int(seg1224_row["n_est"]),
            "seg1224_steps_done": int(seg1224_row["steps_done"]),
            "seg1224_delta_N": int(seg1224_row["delta_N"]),
            "max_err_250_t_target": float(df_250["err_t_target"].max()),
            "max_err_250_sim_t": float(df_250["err_sim_t"].max()),
            "max_err_250_t_est": float(df_250["err_t_est"].max()),
            "max_err_250_t_counted": float(df_250["err_t_counted"].max()),
            "max_err_6pt_t_target": float(df_six["err_t_target"].max()),
            "max_err_6pt_sim_t": float(df_six["err_sim_t"].max()),
            "max_err_6pt_t_est": float(df_six["err_t_est"].max()),
            "max_err_6pt_t_counted": float(df_six["err_t_counted"].max()),
        }
        print(
            f"  {tg}: undercounts(-1)={len(undercount_segs)}/250 | seg1224 steps_done={int(seg1224_row['steps_done'])} "
            f"(n_est={int(seg1224_row['n_est'])}) | 6pt max err: t_est={df_six['err_t_est'].max():.3e}, "
            f"t_counted={df_six['err_t_counted'].max():.3e} | 250pt max err t_counted={df_250['err_t_counted'].max():.3e}",
            flush=True,
        )

    # IAS15 Kepler audit at 6 checkpoints + all 250 checkpoints
    df_ias_cp = pd.DataFrame(res_map["kepler_ias15_rt"]["checkpoints"])
    df_ias_250 = df_ias_cp[df_ias_cp["seg"] > 0].copy().reset_index(drop=True)
    cl_ias_tgt = analytic_kepler_cum_log_at_times(irow7_rt, df_ias_250["t_target"].to_numpy())
    df_ias_250["err_t_target"] = np.abs(df_ias_250["L6"] - cl_ias_tgt)
    df_ias_six = df_ias_250[df_ias_250["seg"].isin(SIX_CHECKPOINTS)]
    for _, row in df_ias_six.iterrows():
        six_rows.append({
            "run": "kepler_ias15_rt",
            "seg": int(row["seg"]),
            "t_target": float(row["t_target"]),
            "sim_t": float(row["sim_t"]),
            "n_est": -1,
            "steps_done": int(row["steps_done"]),
            "delta_N": 0,
            "t_est": float("nan"),
            "t_counted": float("nan"),
            "L6": float(row["L6"]),
            "L30": float(row["L30"]),
            "err_t_target": float(row["err_t_target"]),
            "err_sim_t": float(row["err_t_target"]),
            "err_t_est": float("nan"),
            "err_t_counted": float("nan"),
        })

    ias15_kepler_audit = {
        "max_err_6pt_t_target": float(df_ias_six["err_t_target"].max()),
        "max_err_250_t_target": float(df_ias_250["err_t_target"].max()),
    }
    print(
        f"  kepler_ias15_rt: 6pt max err t_target={ias15_kepler_audit['max_err_6pt_t_target']:.3e}, "
        f"250pt={ias15_kepler_audit['max_err_250_t_target']:.3e}",
        flush=True,
    )

    # Zero-interpolation pre-reset s6 vs s30 check across all windows
    reset_rows = []
    max_s6_s30_gate_windows = 0.0
    gate_windows = {(780, 1224), (1230, 1500), (0, 1500)}
    for tg in ("kepler_whfast_rt", "kepler_whfast_default", "kepler_ias15_rt", "static_ias15_rt", "p7_ias15_rt"):
        cp_map = {int(c["seg"]): c for c in res_map[tg]["checkpoints"]}
        for sa, sb in WINDOWS:
            d6 = float(cp_map[sb]["L6"] - cp_map[sa]["L6"])
            d30 = float(cp_map[sb]["L30"] - cp_map[sa]["L30"])
            dt_win = float(cp_map[sb]["t_target"] - cp_map[sa]["t_target"])
            l6 = d6 / dt_win
            l30 = d30 / dt_win
            rel = abs(l6 - l30) / max(abs(l6), abs(l30), 1e-12)
            if (sa, sb) in gate_windows:
                max_s6_s30_gate_windows = max(max_s6_s30_gate_windows, rel)
            reset_rows.append({
                "run": tg,
                "window": f"{sa}-{sb}",
                "dL6": d6,
                "dL30": d30,
                "lambda_s6": l6,
                "lambda_s30": l30,
                "rel_diff": rel,
            })

    # Load historical Stage 5 R1 and Stage 6 R1_v2 verbatim
    with open(S5_R1_JSON, "r", encoding="utf-8") as f:
        s5_hist = json.load(f)
    with open(S6_R1_JSON, "r", encoding="utf-8") as f:
        s6_hist = json.load(f)

    # Separate frozen gates
    gate_whfast_rt = bool(whfast_audits["kepler_whfast_rt"]["max_err_6pt_t_counted"] < 1e-6)
    gate_whfast_def = bool(whfast_audits["kepler_whfast_default"]["max_err_6pt_t_counted"] < 1e-6)
    gate_ias15_kep = bool(ias15_kepler_audit["max_err_6pt_t_target"] < 1e-6)
    gate_s6_s30 = bool(max_s6_s30_gate_windows < 1e-4)

    pd.DataFrame(six_rows).to_csv(os.path.join(DATA_DIR, "p1b_six_checkpoints.csv"), index=False)
    pd.DataFrame(reset_rows).to_csv(os.path.join(DATA_DIR, "p1b_reset_invariance.csv"), index=False)

    summary = {
        "rebound_version": rebound.__version__,
        "csv_float_hex_audit": hex_audit,
        "historical_records_preserved": {
            "stage5_R1_verdict": s5_hist.get("r1_pass", False),
            "stage5_R1_whfast_kepler_max_err": s5_hist.get("kepler_checks", {}).get("kepler_whfast_dt", {}).get("max_abs_err_vs_analytic", 2.67e-4),
            "stage6_R1v2_verdict": s6_hist.get("r1_v2_pass", False),
            "stage6_R1v2_whfast_t_int_step_max_err": s6_hist.get("clock_audit", {}).get("kepler_whfast_dt_2probe", {}).get("max_err_t_int_step", 1.80e-4),
        },
        "whfast_audits": whfast_audits,
        "ias15_kepler_audit": ias15_kepler_audit,
        "max_s6_s30_rel_diff_gate_windows": max_s6_s30_gate_windows,
        "gates": {
            "gate1_whfast_steps_done_rt_lt_1e6": gate_whfast_rt,
            "gate1_whfast_steps_done_default_lt_1e6": gate_whfast_def,
            "gate2_ias15_kepler_lt_1e6": gate_ias15_kep,
            "gate3_zero_interp_s6_vs_s30_lt_1e4": gate_s6_s30,
            "all_1b_gates_pass": bool(gate_whfast_rt and gate_whfast_def and gate_ias15_kep and gate_s6_s30),
        },
        "total_wall_sec": time.perf_counter() - t0_all,
    }
    with open(os.path.join(DATA_DIR, "p1b_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(
        f"\n=== Part 1B Complete in {summary['total_wall_sec']:.1f}s | gates={summary['gates']} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
