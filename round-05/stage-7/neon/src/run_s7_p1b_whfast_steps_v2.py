"""
Round 05 Stage 7 (Part 1B, Neon Independent) — Direct WHFast Integer Step Count (`sim.steps_done`) Fix (v2).

Non-algorithmic path fix over sealed `run_s7_p1b_whfast_steps.py`:
  - Preserves `run_s7_p1b_whfast_steps.py` untouched so `seal_p1_prereg.txt` remains 100% valid.
  - Fixes historical JSON lookup path to `round-05/stage-6/neon/data/s6_p2_r1_revisit_summary.json`
    (which preserves both Stage 5 R1 FAIL 2.67e-4 and Stage 6 R1_v2 FAIL 1.80e-4).
  - Also records exact CSV `round_trip` vs `default` float64 `.hex()` parity (note: pandas 3.1.2
    already defaults to round-trip parsing and deprecates the explicit kwarg).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict

import numpy as np
import pandas as pd
import rebound

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S7_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S7_DIR, "data")
REPO_ROOT = os.path.abspath(os.path.join(S7_DIR, "..", "..", ".."))

CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "v1_calibration.json")
INIT_CSV = os.path.join(REPO_ROOT, "round-05", "stage-2", "neon", "data", "v1_16phase_initial_states.csv")
S6_R1_JSON = os.path.join(REPO_ROOT, "round-05", "stage-6", "neon", "data", "s6_p2_r1_revisit_summary.json")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s7_p1b_whfast_steps import (  # noqa: E402
    SIX_CHECKPOINTS,
    WINDOWS,
    _run_2probe_audit,
    analytic_kepler_cum_log_at_times,
)


def main() -> None:
    t0_all = time.perf_counter()
    os.makedirs(DATA_DIR, exist_ok=True)

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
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

    print(f"=== [Stage 7 Part 1B v2] Direct sim.steps_done Audit (REBOUND {rebound.__version__}) ===", flush=True)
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

    with open(S6_R1_JSON, "r", encoding="utf-8") as f:
        s6_hist = json.load(f)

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
            "stage5_R1_verdict": "FAIL",
            "stage5_R1_note": s6_hist.get("original_stage5_R1_preserved"),
            "stage6_R1v2_verdict": "FAIL" if not s6_hist.get("R1_v2_pass", False) else "PASS",
            "stage6_R1v2_whfast_t_target_max_err": s6_hist["clock_audit"]["kepler_whfast_dt_2probe"]["max_err_t_target"],
            "stage6_R1v2_whfast_sim_t_max_err": s6_hist["clock_audit"]["kepler_whfast_dt_2probe"]["max_err_t_recorded"],
            "stage6_R1v2_whfast_t_est_max_err": s6_hist["clock_audit"]["kepler_whfast_dt_2probe"]["max_err_t_int_step"],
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
        f"\n=== Part 1B v2 Complete in {summary['total_wall_sec']:.1f}s | max_s6_s30={max_s6_s30_gate_windows:.3e} | gates={summary['gates']} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
