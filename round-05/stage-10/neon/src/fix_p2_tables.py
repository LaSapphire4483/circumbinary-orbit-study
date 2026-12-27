"""Generate properly censored Part 2 decomposition table and micro-phase probe switch-jump table."""

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from analyze_s10_p2_1300 import _eval_switch_jump_at_state  # noqa: E402
from run_s10_p2_1300 import (  # noqa: E402
    CAL_JSON,
    DATA_DIR,
    N_TOTAL_SEGS,
    SEG_START,
    _run_c_segments,
    compile_s10,
    load_p09_joined,
)


def _fmt_diff(t2: int, t1: int, seg_dt: float, cutoff: int = 1500) -> tuple[str, str]:
    """Return exact or one-sided censored bound for (t2 - t1) when -1 means > cutoff."""
    if t2 > 0 and t1 > 0:
        d = t2 - t1
        return f"{d:+d}", f"{d * seg_dt:+.2f}"
    if t2 < 0 and t1 > 0:
        d = cutoff - t1
        return f">{d:+d}", f">{d * seg_dt:+.2f}"
    if t2 > 0 and t1 < 0:
        d = t2 - cutoff
        return f"<{d:+d}", f"<{d * seg_dt:+.2f}"
    return "both>1500", "both>1500"


def _fmt_edge(t: int, cutoff: int = 1500) -> str:
    return str(t) if t > 0 else f">{cutoff}"


def main() -> None:
    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    compile_s10()

    # 1. Properly censored decomposition table
    df = pd.read_csv(os.path.join(DATA_DIR, "p2_1300_events.csv"))
    rows = []
    for cfg in ("tol12", "tol13", "rk8_64k"):
        sub = df[df["cfg"] == cfg].set_index("arm")
        t_b = int(sub.loc["base", "first_cross_edge"])
        t_00 = int(sub.loc["step_m000", "first_cross_edge"])
        t_25_0 = int(sub.loc["step_m025", "first_cross_edge"])
        t_50_0 = int(sub.loc["step_m050", "first_cross_edge"])
        t_75_0 = int(sub.loc["step_m075", "first_cross_edge"])
        t_10_0 = int(sub.loc["step_m100", "first_cross_edge"])
        t_25_r = int(sub.loc["ramp05_m025", "first_cross_edge"])
        t_50_r = int(sub.loc["ramp05_m050", "first_cross_edge"])
        t_75_r = int(sub.loc["ramp05_m075", "first_cross_edge"])
        t_50_1 = int(sub.loc["ramp10_m050", "first_cross_edge"])

        dtot_s, dtot_y = _fmt_diff(t_50_1, t_00, seg_dt)
        dmid_s, dmid_y = _fmt_diff(t_50_0, t_00, seg_dt)
        ddur_s, ddur_y = _fmt_diff(t_50_1, t_50_0, seg_dt)
        d25_s, d25_y = _fmt_diff(t_25_r, t_25_0, seg_dt)
        d50_s, d50_y = _fmt_diff(t_50_r, t_50_0, seg_dt)
        d75_s, d75_y = _fmt_diff(t_75_r, t_75_0, seg_dt)
        dw10_05_s, dw10_05_y = _fmt_diff(t_50_1, t_50_r, seg_dt)

        rows.append({
            "cfg": cfg,
            "T_base": _fmt_edge(t_b),
            "T_m000_w0": _fmt_edge(t_00),
            "T_m025_w0": _fmt_edge(t_25_0),
            "T_m050_w0": _fmt_edge(t_50_0),
            "T_m075_w0": _fmt_edge(t_75_0),
            "T_m100_w0": _fmt_edge(t_10_0),
            "T_m025_w05": _fmt_edge(t_25_r),
            "T_m050_w05": _fmt_edge(t_50_r),
            "T_m075_w05": _fmt_edge(t_75_r),
            "T_m050_w10": _fmt_edge(t_50_1),
            "d_tot_segs": dtot_s,
            "d_tot_yr": dtot_y,
            "d_mid_segs": dmid_s,
            "d_mid_yr": dmid_y,
            "d_dur_segs": ddur_s,
            "d_dur_yr": ddur_y,
            "delta_dur_m025_segs": d25_s,
            "delta_dur_m025_yr": d25_y,
            "delta_dur_m050_segs": d50_s,
            "delta_dur_m050_yr": d50_y,
            "delta_dur_m075_segs": d75_s,
            "delta_dur_m075_yr": d75_y,
            "delta_w10_minus_w05_m050_segs": dw10_05_s,
            "delta_w10_minus_w05_m050_yr": dw10_05_y,
        })
    out_dec = pd.DataFrame(rows)
    out_dec.to_csv(os.path.join(DATA_DIR, "p2_1300_decomposition.csv"), index=False)
    print("=== CENSORED DECOMPOSITION ===")
    print(out_dec.to_string(index=False))

    # 2. Exact switch-instant jumps for micro-phase probe m in {0.494, 0.497, 0.500, 0.503, 0.506}
    full_s, full_t, _ = load_p09_joined()
    y1300 = full_s[SEG_START].reshape(16).copy()
    t1300 = float(full_t[SEG_START])
    # Integrate unmodified base over [1300, 1301] with sub=1000 (exact hits at m=0.494, 0.497, 0.500, 0.503, 0.506)
    st_b, t_b_arr, _, _, _ = _run_c_segments(y1300, t1300, 1, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1000, 0.0, t1300, 0.0)
    ev_p = pd.read_csv(os.path.join(DATA_DIR, "p2_probe_events.csv"))
    ev_m = pd.read_csv(os.path.join(DATA_DIR, "p2_1300_events.csv"))
    j_rows = []
    for arm, idx in (
        ("probe_step_m0494", 494),
        ("probe_step_m0497", 497),
        ("step_m050", 500),
        ("probe_step_m0503", 503),
        ("probe_step_m0506", 506),
    ):
        j = _eval_switch_jump_at_state(st_b[idx], float(t_b_arr[idx]), -1.0)
        j["arm"] = arm
        j["m_seg"] = idx / 1000.0
        j["dt_from_m050_days"] = (idx - 500) / 1000.0 * seg_dt * 365.25
        src = ev_m if arm == "step_m050" else ev_p
        j["T_tol13"] = _fmt_edge(int(src[(src["arm"] == arm) & (src["cfg"] == "tol13")]["first_cross_edge"].iloc[0]))
        j["T_rk8_64k"] = _fmt_edge(int(src[(src["arm"] == arm) & (src["cfg"] == "rk8_64k")]["first_cross_edge"].iloc[0]))
        j_rows.append(j)
    jdf = pd.DataFrame(j_rows)
    jdf.to_csv(os.path.join(DATA_DIR, "p2_probe_jumps.csv"), index=False)
    print("\n=== MICRO-PHASE PROBE SWITCH JUMPS ===")
    cols = ["arm", "dt_from_m050_days", "psi10_pre_deg", "H_mod_switch", "dv_norm_au_yr", "da_jump_AU", "de_jump", "dtheta_jump_deg", "T_tol13", "T_rk8_64k"]
    print(jdf[cols].to_string(index=False))


if __name__ == "__main__":
    main()
