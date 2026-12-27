"""Pre-run Part 2 unit check wrapper using exact Stage 9 archive filenames and identical segment-loop timing."""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s10_p2_1300 import (  # noqa: E402
    CAL_JSON,
    DATA_DIR,
    N_TOTAL_SEGS,
    PRIMARY_ARMS,
    S9_STATES_DIR,
    SEG_START,
    _run_c_segments,
    arm_ramp_times,
    compile_s10,
    load_p09_joined,
)


def main() -> None:
    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    compile_s10()
    os.makedirs(DATA_DIR, exist_ok=True)
    full_s, full_t, seam = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    y1300 = full_s[SEG_START].reshape(16).copy()
    t1300 = float(full_t[SEG_START])

    # 1. Exact bit-for-bit match vs Stage 9 archived 1300 abrupt & ramp1 (tol13, same 1-seg loop as Stage 9)
    s9_step = np.load(os.path.join(S9_STATES_DIR, "p9_s1300_no10_abrupt_tol13.npz"))["states"]
    s9_ramp = np.load(os.path.join(S9_STATES_DIR, "p9_s1300_no10_ramp1_tol13.npz"))["states"]
    ya = y1300.copy()
    yr = y1300.copy()
    diff_s9_step_1seg = 0.0
    diff_s9_ramp_1seg = 0.0
    gh1 = 0
    gh2 = 0
    for s in range(10):
        ts = t1300 + seg_dt * float(s)
        sa, _, gha, _, _ = _run_c_segments(ya, ts, 1, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, -1.0, t1300, 0.0)
        sr, _, ghr, _, _ = _run_c_segments(yr, ts, 1, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, -1.0, t1300, seg_dt)
        gh1 += gha
        gh2 += ghr
        ya = sa[-1].reshape(16)
        yr = sr[-1].reshape(16)
        diff_s9_step_1seg = max(diff_s9_step_1seg, float(np.max(np.abs(sa[-1] - s9_step[s + 1]))))
        diff_s9_ramp_1seg = max(diff_s9_ramp_1seg, float(np.max(np.abs(sr[-1] - s9_ramp[s + 1]))))

    # 2. Zero extra binary homothety contraction at segment 1301 across all within-segment knot arms
    st_base_rk, _, _, _, _ = _run_c_segments(y1300, t1300, 2, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, 0.0, t1300, 0.0)
    st_base_t13, _, _, _, _ = _run_c_segments(y1300, t1300, 2, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, 0.0, t1300, 0.0)
    db_1300 = float(math.hypot(full_s[SEG_START, 1, 0] - full_s[SEG_START, 0, 0], full_s[SEG_START, 1, 1] - full_s[SEG_START, 0, 1]))
    db_ref_rk = float(math.hypot(st_base_rk[1, 1, 0] - st_base_rk[1, 0, 0], st_base_rk[1, 1, 1] - st_base_rk[1, 0, 1]))
    db_ref_t13 = float(math.hypot(st_base_t13[1, 1, 0] - st_base_t13[1, 0, 0], st_base_t13[1, 1, 1] - st_base_t13[1, 0, 1]))

    max_db_err_rk = 0.0
    max_db_err_t13 = 0.0
    for name, dw10, m, w in PRIMARY_ARMS:
        if name == "base":
            continue
        trs, trd = arm_ramp_times(t1300, seg_dt, m, w)
        sr, _, _, _, _ = _run_c_segments(y1300, t1300, 1, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, dw10, trs, trd)
        sa, _, _, _, _ = _run_c_segments(y1300, t1300, 1, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, dw10, trs, trd)
        dbr = math.hypot(sr[1, 1, 0] - sr[1, 0, 0], sr[1, 1, 1] - sr[1, 0, 1])
        dba = math.hypot(sa[1, 1, 0] - sa[1, 0, 0], sa[1, 1, 1] - sa[1, 0, 1])
        max_db_err_rk = max(max_db_err_rk, abs(dbr - db_ref_rk))
        max_db_err_t13 = max(max_db_err_t13, abs(dba - db_ref_t13))

    # 3. Exact equivalence of step_m100 from 1300 vs step from base's edge-1301 state (at exact edge 1301 + 1-seg loop)
    s_m100_rk, _, _, _, _ = _run_c_segments(
        y1300, t1300, 1, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, -1.0, t1300 + seg_dt, 0.0
    )
    diff_m100_at_1301 = float(np.max(np.abs(s_m100_rk[1] - st_base_rk[1])))
    # Also verify exact bit-for-bit equality over segments 1301..1320 under identical segment timestamps
    ym1 = s_m100_rk[1].reshape(16).copy()
    ym2 = st_base_rk[1].reshape(16).copy()
    diff_m100_20seg = 0.0
    for s in range(1, 20):
        ts = t1300 + seg_dt * float(s)
        a1, _, _, _, _ = _run_c_segments(ym1, ts, 1, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, -1.0, t1300 + seg_dt, 0.0)
        a2, _, _, _, _ = _run_c_segments(ym2, ts, 1, seg_dt, tau_ab, 0.0, 0.0, 64000, 1, -1.0, t1300 + seg_dt, 0.0)
        ym1 = a1[-1].reshape(16)
        ym2 = a2[-1].reshape(16)
        diff_m100_20seg = max(diff_m100_20seg, float(np.max(np.abs(a1[-1] - a2[-1]))))

    # 4. Pre-switch continuity: base [1299 -> 1300] matches archived states[70]
    y1299 = full_s[SEG_START - 1].reshape(16).copy()
    t1299 = float(full_t[SEG_START - 1])
    s_pre, _, _, _, _ = _run_c_segments(y1299, t1299, 1, seg_dt, tau_ab, 1e-13, 1e-15, 0, 1, 0.0, t1299, 0.0)
    pre_seam_diff = float(np.max(np.abs(s_pre[-1] - full_s[SEG_START])))

    passed = bool(
        seam["seam_state_diff"] == 0.0
        and seam["seam_time_diff"] == 0.0
        and gh1 == 0 and gh2 == 0
        and diff_s9_step_1seg == 0.0
        and diff_s9_ramp_1seg == 0.0
        and max_db_err_rk < 1e-14
        and max_db_err_t13 < 1e-14
        and diff_m100_at_1301 == 0.0
        and diff_m100_20seg == 0.0
        and pre_seam_diff == 0.0
    )
    res = {
        "seam_state_diff": seam["seam_state_diff"],
        "seam_time_diff": seam["seam_time_diff"],
        "t_1300": t1300,
        "s10_vs_s9_1300_abrupt_1seg_max_diff": diff_s9_step_1seg,
        "s10_vs_s9_1300_ramp1_1seg_max_diff": diff_s9_ramp_1seg,
        "d_bin_1300_AU": db_1300,
        "d_bin_1301_base_rk8_AU": db_ref_rk,
        "max_dbin_1301_err_rk8_64k_AU": max_db_err_rk,
        "max_dbin_1301_err_tol13_AU": max_db_err_t13,
        "step_m100_vs_base_at_1301_diff": diff_m100_at_1301,
        "step_m100_vs_start1301_20seg_diff": diff_m100_20seg,
        "pre_1299_to_1300_seam_diff_tol13": pre_seam_diff,
        "pass": passed,
    }
    with open(os.path.join(DATA_DIR, "p2_unit_check.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2), flush=True)
    if not passed:
        raise RuntimeError(f"Part 2 unit check FAILED: {res}")


if __name__ == "__main__":
    main()
