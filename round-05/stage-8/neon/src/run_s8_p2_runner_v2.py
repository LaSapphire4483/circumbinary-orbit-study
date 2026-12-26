"""
Round 05 Stage 8 (Part 2, Neon Independent) — Domain-Exit-Safe Wrapper (v2).

Preserves sealed `run_s8_p2_strength_competition.py` (`seal_p2_prereg.txt`) bit-for-bit intact,
while adding a clean domain-exit stop in `_worker_run_s8_safe` whenever `guard_hits > 0`
(first exit from the e < 0.50 Chebyshev domain of `hansen_s8_L20.h`, triggered by real physical
q ~ 0.20 AU circumbinary pericenter scattering).

This leaves every segment prior to domain exit (all `guard_hits == 0` segments) bit-for-bit
identical to the sealed script, while preventing 85-minute adaptive-step stalls on the e = 0.50
cutoff boundary (e.g., `p06 w11=0.375 tol13` at seg 1,431).
"""

from __future__ import annotations

import argparse
import ctypes
import json
import os
import sys
import time
from typing import Dict

import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import run_s8_p2_strength_competition as p2  # noqa: E402
from run_s8_p1a_amplitude import bind_s8, compile_s8  # noqa: E402


def _worker_run_s8_safe_v2(job: Dict[str, object]) -> Dict[str, object]:
    out_npz = str(job["out_npz"])
    if os.path.exists(out_npz) and not bool(job.get("force", False)):
        d = np.load(out_npz)
        return {
            "tag": str(job["tag"]),
            "skipped": True,
            "guard_hits": int(d["guard_hits"]),
            "n_accept": int(d["n_accept"]),
            "n_reject": int(d["n_reject"]),
            "early_stop": bool(not np.all(np.isfinite(d["states"]))),
            "wall_sec": 0.0,
        }

    t0_wall = time.perf_counter()
    y_cur = np.asarray(job["y0"], dtype=np.float64).reshape(16).copy()
    t0 = float(job["t0"])
    n_segs = int(job["n_segs"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    max_L = int(job["max_L"])
    dw10 = float(job["dw10"])
    dw11 = float(job["dw11"])
    dw12 = float(job["dw12"])
    dw_sham = float(job["dw_sham"])
    k_sham = int(job["k_sham"])
    omega_sham = float(job["omega_sham"])

    lib = bind_s8()
    full_states = np.full((n_segs + 1, 4, 4), np.nan, dtype=np.float64)
    full_t = t0 + seg_dt * np.arange(n_segs + 1, dtype=np.float64)
    full_states[0] = y_cur.reshape(4, 4)

    tot_gh = 0
    tot_na = 0
    tot_nr = 0
    stopped_early = False

    out_s = np.empty((2, 16), dtype=np.float64)
    out_t = np.empty(2, dtype=np.float64)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)

    for s in range(n_segs):
        t_seg0 = t0 + seg_dt * s
        lib.run_segments_s8(
            y_cur.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            t_seg0, 1, seg_dt, tau_ab, rtol, atol, max_L,
            dw10, dw11, dw12, dw_sham, k_sham, omega_sham,
            0, 1,
            out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
        )
        tot_gh += int(gh.value)
        tot_na += int(na.value)
        tot_nr += int(nr.value)
        st_end = out_s[1].reshape(4, 4)
        # Stop cleanly on first domain exit (gh > 0, i.e. e >= 0.50 scattering) or escape
        if int(gh.value) > 0 or p2._is_escaped_44(st_end):
            # Leave full_states[s + 1] as NaN when gh > 0 so valid_end is strictly last gh==0 segment
            stopped_early = True
            break
        full_states[s + 1] = st_end
        full_t[s + 1] = out_t[1]
        y_cur = out_s[1].copy()

    np.savez_compressed(
        out_npz,
        states=full_states,
        time=full_t,
        tag=str(job["tag"]),
        suite=str(job["suite"]),
        phase=int(job["phase"]),
        arm=str(job["arm"]),
        max_L=max_L,
        rtol=rtol,
        w10=1.0 + dw10,
        w11=1.0 + dw11,
        w12=1.0 + dw12,
        dw_sham=dw_sham,
        guard_hits=int(tot_gh),
        n_accept=int(tot_na),
        n_reject=int(tot_nr),
    )
    return {
        "tag": str(job["tag"]),
        "skipped": False,
        "guard_hits": int(tot_gh),
        "n_accept": int(tot_na),
        "n_reject": int(tot_nr),
        "early_stop": stopped_early,
        "wall_sec": time.perf_counter() - t0_wall,
    }


# Monkey-patch worker in module p2 so all wave functions use domain-exit-safe v2 worker
p2._worker_run_s8_safe = _worker_run_s8_safe_v2


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--wave", required=True, choices=["strength", "refine", "comp10", "comp12", "dense", "analyze"])
    args = parser.parse_args()

    os.makedirs(p2.DATA_DIR, exist_ok=True)
    os.makedirs(p2.STATES_DIR, exist_ok=True)
    compile_s8()
    with open(p2.CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)

    if args.wave == "strength":
        p2.wave_strength(cal)
    elif args.wave == "refine":
        p2.wave_refine(cal)
    elif args.wave == "comp10":
        p2.wave_comp10(cal)
    elif args.wave == "comp12":
        p2.wave_comp12(cal)
    elif args.wave == "dense":
        p2.wave_dense(cal)
    elif args.wave == "analyze":
        p2.wave_analyze()


if __name__ == "__main__":
    main()
