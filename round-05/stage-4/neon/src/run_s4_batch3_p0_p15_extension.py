"""
Round 05 Stage 4 (Neon Independent) — Batch 3 (Gate-Triggered Extension):
  Extend Benettin FTLE (12 probes) AND Unrenormalized Phase-vs-Geometry Decomposition
  to Phases 0 and 15 under WHFast dt=1.25e-4 and IAS15 eps=1e-9.

Executed ONLY if Batch 2 Phase 7 passes the preregistered A1 + A2 + A3 gate
and remaining budget exceeds the 3.0 min stopping margin (elapsed < 21.0 min).
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List

import pandas as pd

from common_s4 import S4_DATA, UNITS_META, load_v1_setup
from run_s4_batch1_p7_unrenorm import _run_single_unrenorm, compare_pair
from run_s4_batch2_p7_ftle import run_benettin_sim


def main() -> None:
    t0_all = time.perf_counter()
    b1_meta_path = os.path.join(S4_DATA, "s4_batch1_meta.json")
    b2_meta_path = os.path.join(S4_DATA, "s4_batch2_meta.json")
    with open(b1_meta_path, "r") as f:
        b1_meta = json.load(f)
    with open(b2_meta_path, "r") as f:
        b2_meta = json.load(f)

    elapsed_prior_min = (float(b1_meta["wall_sec"]) + float(b2_meta["wall_sec"])) / 60.0
    gate_pass = bool(b2_meta["gate_decision"]["proceed_to_p0_p15"])

    print(
        f"=== [Stage 4 Batch 3] Gate check: proceed_to_p0_p15={gate_pass} | "
        f"prior elapsed={elapsed_prior_min:.2f} min / 21.0 min stop line ===",
        flush=True,
    )
    if (not gate_pass) or (elapsed_prior_min > 18.0):
        meta = {
            "batch": "Batch3_p0_p15_extension",
            "executed": False,
            "reason": "Phase 7 gate did not pass" if not gate_pass else "Budget stopping margin reached",
            "elapsed_prior_min": elapsed_prior_min,
            "wall_sec": time.perf_counter() - t0_all,
        }
        with open(os.path.join(S4_DATA, "s4_batch3_meta.json"), "w") as f:
            json.dump(meta, f, indent=2)
        print("  Skipping Batch 3 per preregistered stopping rule:", meta["reason"])
        return

    cal, df_init = load_v1_setup()
    irow0 = df_init[df_init["phase_idx"] == 0].iloc[0].to_dict()
    irow15 = df_init[df_init["phase_idx"] == 15].iloc[0].to_dict()

    # Sub-batch 3A: Benettin FTLE on p=0 and p=15 across IAS15 and WHFast dt (4 sims in parallel)
    print("  [3A] Running 12-probe Benettin FTLE for p=0 and p=15 (IAS15 & WHFast dt)...", flush=True)
    ftle_jobs = [
        ("ias15", 0, False, "ias15", 1.25e-4, 1e-9, cal, irow0),
        ("ias15", 15, False, "ias15", 1.25e-4, 1e-9, cal, irow15),
        ("whfast_dt", 0, False, "whfast", 1.25e-4, 1e-9, cal, irow0),
        ("whfast_dt", 15, False, "whfast", 1.25e-4, 1e-9, cal, irow15),
    ]
    ftle_rows = []
    timings = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_benettin_sim, jb): f"ftle_p{jb[1]}_{jb[0]}" for jb in ftle_jobs}
        for fut in as_completed(futs):
            kname = futs[fut]
            res = fut.result()
            timings[kname] = float(res["wall_sec"])
            ftle_rows.extend(res["rows"])
            df_t = pd.DataFrame(res["rows"])
            print(
                f"    done {kname:20s} | ftle_full_med={df_t['ftle_full_0_end'].median():.3e} | "
                f"onset_12k_19k_med={df_t['ftle_onset_12k_19k'].median():.3e} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    df_ftle_ext = pd.DataFrame(ftle_rows)
    df_ftle_ext.to_csv(os.path.join(S4_DATA, "s4_p0_p15_ftle_summary.csv"), index=False)

    # Check budget before Sub-batch 3B (unrenormalized shadows for p=0, 15)
    elapsed_now_min = elapsed_prior_min + (time.perf_counter() - t0_all) / 60.0
    if elapsed_now_min > 17.5:
        print(f"  Stopping before 3B: elapsed {elapsed_now_min:.2f} min approaches 21.0 min cap.")
        meta = {
            "batch": "Batch3_p0_p15_extension",
            "executed": True,
            "completed_3a_ftle": True,
            "completed_3b_unrenorm": False,
            "wall_sec": time.perf_counter() - t0_all,
            "run_timings_sec": timings,
        }
        with open(os.path.join(S4_DATA, "s4_batch3_meta.json"), "w") as f:
            json.dump(meta, f, indent=2)
        return

    print("  [3B] Running unrenormalized ref & +1e-10 AU shadows for p=0 and p=15 (IAS15 & WHFast dt)...", flush=True)
    un_jobs = [
        ("p0_ias15_ref", False, "ias15", 1.25e-4, 1e-9, 0.0, False, cal, irow0),
        ("p0_ias15_plus1e10", False, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow0),
        ("p15_ias15_ref", False, "ias15", 1.25e-4, 1e-9, 0.0, False, cal, irow15),
        ("p15_ias15_plus1e10", False, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow15),
        ("p0_whfast_dt_ref", False, "whfast", 1.25e-4, 1e-9, 0.0, False, cal, irow0),
        ("p0_whfast_dt_plus1e10", False, "whfast", 1.25e-4, 1e-9, +1e-10, False, cal, irow0),
        ("p15_whfast_dt_ref", False, "whfast", 1.25e-4, 1e-9, 0.0, False, cal, irow15),
        ("p15_whfast_dt_plus1e10", False, "whfast", 1.25e-4, 1e-9, +1e-10, False, cal, irow15),
    ]
    un_res: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_run_single_unrenorm, jb): jb[0] for jb in un_jobs}
        for fut in as_completed(futs):
            tag = futs[fut]
            res = fut.result()
            un_res[tag] = res
            timings[tag] = float(res["wall_sec"])
            print(
                f"    done {tag:24s} | {res['outcome']:18s} | t_unlock={res['t_unlock_yr']:8.1f} | "
                f"e_fin={res['e_final_raw']:.4f} | {res['wall_sec']:.1f}s",
                flush=True,
            )

    pair_specs = [
        (0, "4body_ias15", "p0_ias15_ref", "p0_ias15_plus1e10", "+1e-10"),
        (0, "4body_whfast_dt", "p0_whfast_dt_ref", "p0_whfast_dt_plus1e10", "+1e-10"),
        (15, "4body_ias15", "p15_ias15_ref", "p15_ias15_plus1e10", "+1e-10"),
        (15, "4body_whfast_dt", "p15_whfast_dt_ref", "p15_whfast_dt_plus1e10", "+1e-10"),
    ]
    sum_rows = []
    cp_rows = []
    for pidx, grp, rtag, stag, plab in pair_specs:
        srow, crows = compare_pair(un_res[rtag], un_res[stag], grp, plab)
        srow["phase_idx"] = pidx
        for cr in crows:
            cr["phase_idx"] = pidx
        sum_rows.append(srow)
        cp_rows.extend(crows)

    df_sum = pd.DataFrame(sum_rows)
    df_cp = pd.DataFrame(cp_rows)
    df_sum.to_csv(os.path.join(S4_DATA, "s4_p0_p15_unrenorm_summary.csv"), index=False)
    df_cp.to_csv(os.path.join(S4_DATA, "s4_p0_p15_burst_geometry.csv"), index=False)

    meta = {
        "batch": "Batch3_p0_p15_extension",
        "executed": True,
        "completed_3a_ftle": True,
        "completed_3b_unrenorm": True,
        "units": UNITS_META,
        "wall_sec": time.perf_counter() - t0_all,
        "run_timings_sec": timings,
    }
    with open(os.path.join(S4_DATA, "s4_batch3_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== Batch 3 Summary (Phases 0 & 15 Extension) ===")
    cols = [
        "phase_idx", "group", "earlier_unlock_yr", "t_phase_0p1rad_yr", "t_geom_de0p005_yr",
        "max_pre_unlock_de_vec_20yr", "max_pre_unlock_dr_geom_20yr_au", "max_pre_unlock_dag_20yr_au",
    ]
    print(df_sum[cols].to_string(index=False))
    print(f"Batch 3 total wall time: {meta['wall_sec']:.1f} s ({meta['wall_sec']/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    main()
