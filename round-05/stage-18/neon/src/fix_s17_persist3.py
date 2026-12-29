#!/usr/bin/env python3
"""
Fixed Stage 17 boundary-clock event scorer (correcting the 16 persist3 final_deg rows
and removing hardcoded zero return/re-exit counts) + synthetic unit test suite.
"""

from __future__ import annotations

import math
from typing import Dict, List
import numpy as np


def _sign_char(val: float) -> str:
    if val > 0.0:
        return "+"
    if val < 0.0:
        return "-"
    return "0"


def score_clock_fixed(series_deg: np.ndarray, times_seg: np.ndarray, mode: str) -> Dict:
    """
    Evaluate boundary-clock crossings (|series| > 180 deg) cleanly without hardcoded zero counts.

    Modes:
      - raw / phys_raw : 0-segment right margin; evaluates series_deg on times_seg.
      - med3           : 1-segment centered median on indices [1 .. N-2] (valid_last_seg = times_seg[-2]).
      - persist3       : 2-segment right margin (valid first-point indices [0 .. N-3], valid_last_seg = times_seg[-3]).
                         A valid first point i is True iff |series[i]| > 180, |series[i+1]| > 180, |series[i+2]| > 180.
                         Records the 3-point sign pattern at first crossing (e.g. '+++', '---', '+-+').
                         Counts returns as True -> False transitions of the valid first-point boolean stream,
                         and ALSO records the raw-angle time(s) where |series| actually returned <= 180 deg.
                         Counts re-exits as False -> True transitions after a return.
                         Reports final_deg at valid_last_seg (series[N-3]), NOT at the unaligned tail series[N-1].
    """
    n = len(series_deg)
    if mode == "med3":
        if n < 3:
            return {
                "crossed": False, "first_cross_seg": -1.0, "direction": "none",
                "first_cross_signs": "", "n_returns": 0, "n_reexits": 0,
                "return_stream_segs": "", "return_raw_segs": "", "reexit_stream_segs": "",
                "peak_abs_deg": float("nan"), "peak_seg": float("nan"),
                "final_deg": float("nan"), "valid_last_seg": float("nan"),
            }
        s = np.array([np.median(series_deg[i - 1 : i + 2]) for i in range(1, n - 1)], dtype=np.float64)
        t = times_seg[1:-1]
        outside = np.abs(s) > 180.0
    elif mode == "persist3":
        if n < 3:
            return {
                "crossed": False, "first_cross_seg": -1.0, "direction": "none",
                "first_cross_signs": "", "n_returns": 0, "n_reexits": 0,
                "return_stream_segs": "", "return_raw_segs": "", "reexit_stream_segs": "",
                "peak_abs_deg": float("nan"), "peak_seg": float("nan"),
                "final_deg": float("nan"), "valid_last_seg": float("nan"),
            }
        abs_raw = np.abs(series_deg)
        outside = (abs_raw[:-2] > 180.0) & (abs_raw[1:-1] > 180.0) & (abs_raw[2:] > 180.0)
        s = series_deg[:-2]
        t = times_seg[:-2]
    else:
        s = series_deg
        t = times_seg
        outside = np.abs(s) > 180.0

    # Peak over the valid clock series (and for persist3 note raw full-series peak separately if desired)
    pk_i = int(np.argmax(np.abs(s)))
    peak_abs = float(np.abs(s[pk_i]))
    peak_seg = float(t[pk_i])
    final_deg = float(s[-1])
    valid_last = float(t[-1])

    idx = np.where(outside)[0]
    if idx.size == 0:
        return {
            "crossed": False, "first_cross_seg": -1.0, "direction": "none",
            "first_cross_signs": "", "n_returns": 0, "n_reexits": 0,
            "return_stream_segs": "", "return_raw_segs": "", "reexit_stream_segs": "",
            "peak_abs_deg": peak_abs, "peak_seg": peak_seg,
            "final_deg": final_deg, "valid_last_seg": valid_last,
        }

    fc = int(idx[0])
    direction = "+180" if s[fc] > 0.0 else "-180"
    if mode == "persist3":
        fc_signs = "".join(_sign_char(float(series_deg[fc + k])) for k in range(3))
    else:
        fc_signs = _sign_char(float(s[fc]))

    state_out = True
    ret_stream: List[float] = []
    ret_raw: List[float] = []
    reex_stream: List[float] = []
    for k in range(fc + 1, len(outside)):
        if state_out and not outside[k]:
            ret_stream.append(float(t[k]))
            if mode == "persist3":
                # First point in the 3-point window [k, k+1, k+2] where raw |series| <= 180
                raw_hit = next((float(times_seg[k + j]) for j in range(3) if abs(series_deg[k + j]) <= 180.0), float("nan"))
                ret_raw.append(raw_hit)
            else:
                ret_raw.append(float(t[k]))
            state_out = False
        elif not state_out and outside[k]:
            reex_stream.append(float(t[k]))
            state_out = True

    return {
        "crossed": True,
        "first_cross_seg": float(t[fc]),
        "direction": direction,
        "first_cross_signs": fc_signs,
        "n_returns": len(ret_stream),
        "n_reexits": len(reex_stream),
        "return_stream_segs": ";".join(f"{x:g}" for x in ret_stream),
        "return_raw_segs": ";".join(f"{x:g}" for x in ret_raw),
        "reexit_stream_segs": ";".join(f"{x:g}" for x in reex_stream),
        "peak_abs_deg": peak_abs,
        "peak_seg": peak_seg,
        "final_deg": final_deg,
        "valid_last_seg": valid_last,
    }


def run_synthetic_unit_tests() -> List[Dict]:
    """Run synthetic unit tests covering +, -, mixed signs, returns, re-exits, and <3-point tails."""
    cases = [
        (
            "pos_cross_return_reexit",
            np.array([10.0, 185.0, 190.0, 195.0, 200.0, 170.0, 185.0, 190.0, 192.0, 50.0, 40.0]),
            np.arange(100, 111, dtype=np.float64),
            dict(crossed=True, first_cross_seg=101.0, direction="+180", first_cross_signs="+++",
                 n_returns=2, n_reexits=1, return_stream_segs="103;107", return_raw_segs="105;109",
                 reexit_stream_segs="106", final_deg=192.0, valid_last_seg=108.0),
        ),
        (
            "neg_cross_return_reexit",
            np.array([-20.0, -181.0, -185.0, -190.0, -179.9, -182.0, -188.0, -195.0, -199.0, 0.0]),
            np.arange(200, 210, dtype=np.float64),
            dict(crossed=True, first_cross_seg=201.0, direction="-180", first_cross_signs="---",
                 n_returns=2, n_reexits=1, return_stream_segs="202;207", return_raw_segs="204;209",
                 reexit_stream_segs="205", final_deg=-195.0, valid_last_seg=207.0),
        ),
        (
            "mixed_sign_triplet",
            np.array([0.0, 185.0, -190.0, 195.0, 10.0, 20.0]),
            np.arange(300, 306, dtype=np.float64),
            dict(crossed=True, first_cross_seg=301.0, direction="+180", first_cross_signs="+-+",
                 n_returns=1, n_reexits=0, return_stream_segs="302", return_raw_segs="304",
                 reexit_stream_segs="", final_deg=195.0, valid_last_seg=303.0),
        ),
        (
            "tail_fewer_than_3_points_uncrossed",
            np.array([10.0, 20.0, 30.0, 195.0, 205.0]),
            np.arange(400, 405, dtype=np.float64),
            dict(crossed=False, first_cross_seg=-1.0, direction="none", first_cross_signs="",
                 n_returns=0, n_reexits=0, return_stream_segs="", return_raw_segs="",
                 reexit_stream_segs="", final_deg=30.0, valid_last_seg=402.0),
        ),
        (
            "too_short_series_len2",
            np.array([190.0, 195.0]),
            np.arange(500, 502, dtype=np.float64),
            dict(crossed=False, first_cross_seg=-1.0, direction="none", first_cross_signs="",
                 n_returns=0, n_reexits=0, return_stream_segs="", return_raw_segs="",
                 reexit_stream_segs="", final_deg=float("nan"), valid_last_seg=float("nan")),
        ),
    ]
    rows = []
    for name, arr, ts, exp in cases:
        got = score_clock_fixed(arr, ts, "persist3")
        ok = True
        for k, ev in exp.items():
            gv = got[k]
            if isinstance(ev, float) and math.isnan(ev):
                ok = ok and (isinstance(gv, float) and math.isnan(gv))
            else:
                ok = ok and (gv == ev)
        assert ok, f"Synthetic test {name} FAILED: got={got}, exp={exp}"
        rows.append({"test_case": name, "n_points": len(arr), "passed": ok, **got})
    return rows


if __name__ == "__main__":
    res = run_synthetic_unit_tests()
    print(f"All {len(res)} synthetic persist3 unit tests PASSED.")
