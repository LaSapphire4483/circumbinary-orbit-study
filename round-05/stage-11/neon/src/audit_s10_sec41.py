"""Independent re-audit of Stage 10 Section 4.1 physical-vs-canonical outer angle across all 42 archived runs."""

from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s11_p1 import (  # noqa: E402
    DATA_DIR,
    S10_DATA_DIR,
    compile_s11,
    load_p09_joined,
    reconstruct_physical_states_s11,
    score_outer_s11,
)


def main() -> None:
    compile_s11()
    full_s, full_t, _ = load_p09_joined()
    rows = []

    # 30 Stage 10 Part 2 (edge 1300) primary trajectories
    df2 = pd.read_csv(os.path.join(S10_DATA_DIR, "p2_1300_events.csv"))
    for _, r in df2.iterrows():
        d = np.load(os.path.join(S10_DATA_DIR, "p2_states", f"{r['tag']}.npz"))
        st, tm = d["states"], d["time"]
        dw10, trs, trd = float(d["dw10"]), float(d["t_ramp_start"]), float(d["t_ramp_dur"])
        sc_c = score_outer_s11(full_s, full_t, st, tm, 1300)
        ps, _ = reconstruct_physical_states_s11(st, tm, dw10, trs, trd)
        sc_p = score_outer_s11(full_s, full_t, ps, tm, 1300)
        diff = np.abs(sc_p["dth_post"] - sc_c["dth_post"])
        imax = int(np.argmax(diff))
        rows.append({
            "suite": "S10_P2_1300",
            "tag": r["tag"],
            "first_cross_can": sc_c["first_cross_edge"],
            "first_cross_phys": sc_p["first_cross_edge"],
            "med3_can": sc_c["first_med3_edge"],
            "med3_phys": sc_p["first_med3_edge"],
            "c3_can": sc_c["first_3consec_edge"],
            "c3_phys": sc_p["first_3consec_edge"],
            "ret_can": sc_c["n_returns"],
            "ret_phys": sc_p["n_returns"],
            "any_event_change": bool(
                (sc_c["first_cross_edge"] != sc_p["first_cross_edge"])
                or (sc_c["first_med3_edge"] != sc_p["first_med3_edge"])
                or (sc_c["first_3consec_edge"] != sc_p["first_3consec_edge"])
                or (sc_c["n_returns"] != sc_p["n_returns"])
            ),
            "max_abs_dtheta_deg": float(diff[imax]),
            "max_diff_edge": int(1300 + imax),
            "diff_at_cross_deg": float(diff[sc_c["first_cross_edge"] - 1300]) if sc_c["crossed"] else float("nan"),
        })

    # 12 Stage 10 Part 1 (edge 1360) trajectories
    df1 = pd.read_csv(os.path.join(S10_DATA_DIR, "p1_1360_events.csv"))
    for _, r in df1.iterrows():
        d = np.load(os.path.join(S10_DATA_DIR, "p1_states", f"{r['tag']}.npz"))
        st, tm = d["seg_states"], d["seg_times"]
        ps = d["phys_seg_states"]
        sc_c = score_outer_s11(full_s, full_t, st, tm, 1360)
        sc_p = score_outer_s11(full_s, full_t, ps, tm, 1360)
        diff = np.abs(sc_p["dth_post"] - sc_c["dth_post"])
        imax = int(np.argmax(diff))
        rows.append({
            "suite": "S10_P1_1360",
            "tag": r["tag"],
            "first_cross_can": sc_c["first_cross_edge"],
            "first_cross_phys": sc_p["first_cross_edge"],
            "med3_can": sc_c["first_med3_edge"],
            "med3_phys": sc_p["first_med3_edge"],
            "c3_can": sc_c["first_3consec_edge"],
            "c3_phys": sc_p["first_3consec_edge"],
            "ret_can": sc_c["n_returns"],
            "ret_phys": sc_p["n_returns"],
            "any_event_change": bool(
                (sc_c["first_cross_edge"] != sc_p["first_cross_edge"])
                or (sc_c["first_med3_edge"] != sc_p["first_med3_edge"])
                or (sc_c["first_3consec_edge"] != sc_p["first_3consec_edge"])
                or (sc_c["n_returns"] != sc_p["n_returns"])
            ),
            "max_abs_dtheta_deg": float(diff[imax]),
            "max_diff_edge": int(1360 + imax),
            "diff_at_cross_deg": float(diff[sc_c["first_cross_edge"] - 1360]) if sc_c["crossed"] else float("nan"),
        })

    adf = pd.DataFrame(rows)
    out_csv = os.path.join(DATA_DIR, "p1_s10_sec41_erratum_audit.csv")
    adf.to_csv(out_csv, index=False)
    for suite in ("S10_P2_1300", "S10_P1_1360"):
        sub = adf[adf["suite"] == suite]
        imx = sub["max_abs_dtheta_deg"].idxmax()
        print(
            f"Audit {suite}: n={len(sub)}, max_diff={sub.loc[imx, 'max_abs_dtheta_deg']:.6f} deg "
            f"(tag={sub.loc[imx, 'tag']}, edge={sub.loc[imx, 'max_diff_edge']}), "
            f"any_event_change={int(sub['any_event_change'].sum())}/{len(sub)}",
            flush=True,
        )


if __name__ == "__main__":
    main()
