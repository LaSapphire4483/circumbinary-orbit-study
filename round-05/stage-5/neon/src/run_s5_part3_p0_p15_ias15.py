"""
Round 05 Stage 5 (Neon Independent) — Part 3 (Gate-Triggered):
  Extend IAS15 (eps=1e-9) exact variational FTLE (s6 + s30 on exact shared segment boundaries)
  AND IAS15 unrenormalized free shadows (ref, +1e-10 AU, -1e-10 AU) with kick-consistent
  dual-frame geometry to Phases 0 and 15, paired directly against Stage 4 exploratory WHFast dt runs.

Executed ONLY if Part 2 passes R1 + R2 + R3_control_ok and remaining budget exceeds stopping margin.
Note: Phases 0 and 15 already have partial public WHFast data; they serve as cross-phase
verification, NOT blind out-of-sample tests. Reserved unseen systems U1-U3 remain untouched.
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict

import numpy as np
import pandas as pd

from common_s5 import S5_DATA, UNITS_META, load_v1_setup
from run_s5_part2_p7_verification import _worker_var, run_unrenorm_dual_frame, summarize_dual_frame_pair


def main() -> None:
    t0_all = time.perf_counter()
    with open(os.path.join(S5_DATA, "s5_part2_meta.json"), "r") as f:
        p2 = json.load(f)

    elapsed_prior_min = float(p2["wall_sec"]) / 60.0
    gate_pass = bool(p2["gate"]["proceed_to_part3_p0_p15"])
    print(
        f"=== [Stage 5 Part 3] Gate check: proceed={gate_pass} | "
        f"prior elapsed={elapsed_prior_min:.2f} min / 23.0 min stop line ===",
        flush=True,
    )

    if (not gate_pass) or (elapsed_prior_min > 20.5):
        meta = {
            "part": "Stage5_Part3_p0_p15_IAS15",
            "executed": False,
            "reason": "Part 2 gate did not pass" if not gate_pass else "Budget stopping margin reached",
            "elapsed_prior_min": elapsed_prior_min,
            "wall_sec": time.perf_counter() - t0_all,
        }
        with open(os.path.join(S5_DATA, "s5_part3_meta.json"), "w") as f:
            json.dump(meta, f, indent=2)
        print("  Skipping Part 3:", meta["reason"])
        return

    cal, df_init = load_v1_setup()
    irow0 = df_init[df_init["phase_idx"] == 0].iloc[0].to_dict()
    irow15 = df_init[df_init["phase_idx"] == 15].iloc[0].to_dict()

    # Run 2 IAS15 variational runs (s6 + s30) + 6 IAS15 unrenormalized runs (ref, +-1e-10) = 8 jobs on 4 cores
    var_jobs = [
        ("ias15_eps9_dx0", 0, cal, irow0, "ias15", 1.25e-4, 1e-9, 0.0, False, False, (6, 30)),
        ("ias15_eps9_dx0", 15, cal, irow15, "ias15", 1.25e-4, 1e-9, 0.0, False, False, (6, 30)),
    ]
    un_jobs = [
        ("p0_ias15_ref", 0, False, "ias15", 1.25e-4, 1e-9, 0.0, False, cal, irow0),
        ("p0_ias15_plus1e10", 0, False, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow0),
        ("p0_ias15_minus1e10", 0, False, "ias15", 1.25e-4, 1e-9, -1e-10, False, cal, irow0),
        ("p15_ias15_ref", 15, False, "ias15", 1.25e-4, 1e-9, 0.0, False, cal, irow15),
        ("p15_ias15_plus1e10", 15, False, "ias15", 1.25e-4, 1e-9, +1e-10, False, cal, irow15),
        ("p15_ias15_minus1e10", 15, False, "ias15", 1.25e-4, 1e-9, -1e-10, False, cal, irow15),
    ]

    var_rows = []
    un_res: Dict[str, Dict[str, object]] = {}
    timings = {}

    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {}
        for jb in var_jobs:
            futs[ex.submit(_worker_var, jb)] = ("var", f"p{jb[1]}_{jb[0]}")
        for jb in un_jobs:
            futs[ex.submit(run_unrenorm_dual_frame, jb)] = ("un", jb[0])

        for fut in as_completed(futs):
            kind, name = futs[fut]
            res = fut.result()
            timings[f"{kind}_{name}"] = float(res["wall_sec"])
            if kind == "var":
                var_rows.extend(res["rows"])
                r0 = res["rows"][0]
                print(
                    f"  done var {name:20s} | 780-1224={r0['rate_780_1224']:.3e} | "
                    f"1230-1500={r0['rate_1230_1500']:.3e} | full={r0['rate_0_1500']:.3e} | {res['wall_sec']:.1f}s",
                    flush=True,
                )
            else:
                un_res[name] = res
                print(
                    f"  done un  {name:20s} | {res['outcome']:18s} | t_un={res['t_unlock_yr']:8.1f} | "
                    f"e_fin={res['e_final_raw']:.4f} | {res['wall_sec']:.1f}s",
                    flush=True,
                )

    df_var = pd.DataFrame(var_rows)
    df_var.to_csv(os.path.join(S5_DATA, "s5_part3_p0_p15_ias15_var.csv"), index=False)

    # Also compute exact 780-1224 & 1230-1500 rates from archived Stage 4 WHFast dt exploratory runs for direct pairing
    s4_ts = os.path.join(os.path.dirname(S5_DATA), "..", "..", "stage-4", "neon", "data", "timeseries")
    t_end = float(cal["t_end"])
    dt_seg = t_end / 1500.0
    t780, t1224, t1230 = 780 * dt_seg, 1224 * dt_seg, 1230 * dt_seg
    paired_whf = []
    for pidx in (0, 15):
        d = np.load(os.path.join(s4_ts, f"s4_varftle_p{pidx}_whfast_dt.npz"))
        t = d["var_d1e0_s6_ex_t"]
        cl = d["var_d1e0_s6_ex_cum_log"]
        i780 = int(np.argmin(np.abs(t - t780)))
        i1224 = int(np.argmin(np.abs(t - t1224)))
        i1230 = int(np.argmin(np.abs(t - t1230)))
        i1500 = len(t) - 1
        paired_whf.append({
            "phase_idx": pidx,
            "solver": "stage4_whfast_dt_exploratory",
            "rate_780_1224": float((cl[i1224] - cl[i780]) / (t[i1224] - t[i780])),
            "rate_1230_1500": float((cl[i1500] - cl[i1230]) / (t[i1500] - t[i1230])),
            "rate_0_1500": float(cl[i1500] / t[i1500]),
        })
        r_ias = df_var[(df_var["phase_idx"] == pidx) & (df_var["reset_segs"] == 6)].iloc[0]
        paired_whf.append({
            "phase_idx": pidx,
            "solver": "stage5_ias15_eps9",
            "rate_780_1224": float(r_ias["rate_780_1224"]),
            "rate_1230_1500": float(r_ias["rate_1230_1500"]),
            "rate_0_1500": float(r_ias["rate_0_1500"]),
        })
    df_pair_var = pd.DataFrame(paired_whf)
    df_pair_var.to_csv(os.path.join(S5_DATA, "s5_part3_p0_p15_var_paired_whf_ias15.csv"), index=False)

    # Dual-frame geometry summary for p=0 and p=15 (both signs)
    sum_rows, cp_rows = [], []
    for pidx, rtag, ptag, mtag in [
        (0, "p0_ias15_ref", "p0_ias15_plus1e10", "p0_ias15_minus1e10"),
        (15, "p15_ias15_ref", "p15_ias15_plus1e10", "p15_ias15_minus1e10"),
    ]:
        for stag, plab in [(ptag, "+1e-10"), (mtag, "-1e-10")]:
            sr, crs = summarize_dual_frame_pair(un_res[rtag], un_res[stag], pidx, "4body_ias15", plab, use_nokick=False)
            sum_rows.append(sr)
            cp_rows.extend(crs)

    df_sum = pd.DataFrame(sum_rows)
    df_cp = pd.DataFrame(cp_rows)
    df_sum.to_csv(os.path.join(S5_DATA, "s5_part3_p0_p15_dualframe_summary.csv"), index=False)
    df_cp.to_csv(os.path.join(S5_DATA, "s5_part3_p0_p15_dualframe_bursts.csv"), index=False)

    meta = {
        "part": "Stage5_Part3_p0_p15_IAS15",
        "executed": True,
        "units": UNITS_META,
        "wall_sec": time.perf_counter() - t0_all,
        "timings_sec": timings,
    }
    with open(os.path.join(S5_DATA, "s5_part3_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)

    print("\n=== Stage 5 Part 3: Phases 0 & 15 Paired Variational FTLE (WHFast dt vs IAS15) ===")
    print(df_pair_var.to_string(index=False))
    print("\n=== Stage 5 Part 3: Phases 0 & 15 IAS15 Dual-Frame Geometry Summary ===")
    print(df_sum[["phase_idx", "pert", "earlier_unlock_yr", "first_D_0p1AU_yr", "first_G_rot_1pct_yr", "max_pre_de_20yr", "max_pre_G_rot_pct"]].to_string(index=False))
    print(f"Part 3 total wall time: {meta['wall_sec']:.1f} s ({meta['wall_sec']/60.0:.2f} min)", flush=True)


if __name__ == "__main__":
    main()
