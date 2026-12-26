"""
Round 05 Stage 8 (Part 2, Neon Independent) — Alias-Free Resonant-Angle Check (k = 10, 11, 12).

Samples `psi_k = k*lam_p - 2*lam_b - (k-2)*varpi_p` at `dt = seg_dt / 16000 ~ 9.68e-4 yr`
(~58 points per binary orbit; max single-step jump < 0.20 rad, zero aliasing) over a 62-yr
window (4 segments) immediately preceding baseline unlock on p01, p06, and p09, comparing
`base (w11 = 1)` vs `w11 = 0 (w11_0000)`.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys

import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S8_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S8_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
REPO_ROOT = os.path.abspath(os.path.join(S8_DIR, "..", "..", ".."))
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s8_p1a_amplitude import bind_s8, compile_s8  # noqa: E402
from run_s8_p2_strength_competition import SEG_START, extract_full_elements  # noqa: E402


def main() -> None:
    compile_s8()
    lib = bind_s8()
    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    seg_dt = float(cal["t_end"]) / 1500.0
    tau_ab = float(cal["tau_ab_4b_cal"])

    # 4-segment (62 yr) pre-unlock windows on each phase
    windows = [(1, 1346), (6, 1318), (9, 1376)]
    n_segs = 4
    sub = 16000
    n_pts = n_segs * sub + 1
    dt_s = seg_dt / sub

    out = {}
    for p, seg_pick in windows:
        for arm, dw11 in (("base", 0.0), ("w11_0000", -1.0)):
            fname = f"p2_p{p:02d}_L20_{'w11_1000' if arm == 'base' else 'w11_0000'}_tol13.npz"
            d = np.load(os.path.join(STATES_DIR, fname))
            idx0 = seg_pick - SEG_START
            y0 = d["states"][idx0].reshape(16).copy()
            t0 = float(d["time"][idx0])

            out_s = np.empty((n_pts, 16), dtype=np.float64)
            out_t = np.empty(n_pts, dtype=np.float64)
            gh = ctypes.c_int64(0); na = ctypes.c_int64(0); nr = ctypes.c_int64(0)
            lib.run_segments_s8(
                y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                t0, n_segs, seg_dt, tau_ab, 1e-13, 1e-15, 20,
                0.0, dw11, 0.0, 0.0, 11, 0.0, 0, sub,
                out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
            )
            el = extract_full_elements(out_s.reshape(n_pts, 4, 4))
            psi10 = np.unwrap(el["psi"][10])
            psi11 = np.unwrap(el["psi"][11])
            psi12 = np.unwrap(el["psi"][12])

            # Longest continuous bounded interval where running p2p(psi11) < 2*pi (360 deg) and < 1.5*pi (270 deg)
            # Sample at 0.05 yr stride (~50 pts) for exact greedy longest-interval computation
            stride = max(1, int(round(0.05 / dt_s)))
            p_sub = psi11[::stride]
            t_sub = out_t[::stride]
            max_dur_180 = 0.0
            max_dur_270 = 0.0
            max_dur_360 = 0.0
            for lim_deg, name in ((180.0, "180"), (270.0, "270"), (360.0, "360")):
                lim_rad = math.radians(lim_deg)
                best = 0.0
                j = 0
                for i in range(len(p_sub)):
                    if j < i:
                        j = i
                    while j + 1 < len(p_sub):
                        seg_slice = p_sub[i : j + 2]
                        if float(np.max(seg_slice) - np.min(seg_slice)) <= lim_rad:
                            j += 1
                        else:
                            break
                    dur = float(t_sub[j] - t_sub[i])
                    if dur > best:
                        best = dur
                if name == "180":
                    max_dur_180 = best
                elif name == "270":
                    max_dur_270 = best
                else:
                    max_dur_360 = best

            w_sm = int(round(0.5 / dt_s))
            dpsi11_sm = (psi11[w_sm:] - psi11[:-w_sm]) / (w_sm * dt_s)
            rec = {
                "phase": p, "arm": arm,
                "seg_window": [seg_pick, seg_pick + n_segs],
                "t_window": [float(out_t[0]), float(out_t[-1])],
                "dt_samp_yr": dt_s,
                "max_step_psi11_rad": float(np.max(np.abs(np.diff(psi11)))),
                "net_turns_psi10": float((psi10[-1] - psi10[0]) / (2.0 * math.pi)),
                "net_turns_psi11": float((psi11[-1] - psi11[0]) / (2.0 * math.pi)),
                "net_turns_psi12": float((psi12[-1] - psi12[0]) / (2.0 * math.pi)),
                "total_p2p_psi11_deg": math.degrees(float(np.ptp(psi11))),
                "mean_dpsi11_dt_rad_yr": float((psi11[-1] - psi11[0]) / (out_t[-1] - out_t[0])),
                "dpsi11_0p5yr_min_rad_yr": float(np.min(dpsi11_sm)),
                "dpsi11_0p5yr_max_rad_yr": float(np.max(dpsi11_sm)),
                "frac_0p5yr_dpsi11_pos": float(np.mean(dpsi11_sm > 0)),
                "longest_bounded_180deg_yr": max_dur_180,
                "longest_bounded_270deg_yr": max_dur_270,
                "longest_bounded_360deg_yr": max_dur_360,
                "guard_hits": int(gh.value),
            }
            out[f"p{p:02d}_{arm}"] = rec
            print(
                f"p{p:02d} {arm:8s} seg {seg_pick}-{seg_pick+n_segs} | "
                f"turns(10,11,12)=({rec['net_turns_psi10']:+6.1f}, {rec['net_turns_psi11']:+5.2f}, {rec['net_turns_psi12']:+6.1f}) | "
                f"p2p11={rec['total_p2p_psi11_deg']:6.1f} deg | "
                f"bounded(180/270/360)={max_dur_180:.1f}/{max_dur_270:.1f}/{max_dur_360:.1f} yr | "
                f"dot11_0.5yr=[{rec['dpsi11_0p5yr_min_rad_yr']:+.2f}, {rec['dpsi11_0p5yr_max_rad_yr']:+.2f}] (f>0={rec['frac_0p5yr_dpsi11_pos']:.2f})",
                flush=True,
            )

    with open(os.path.join(DATA_DIR, "p2_psi11_aliasfree_check.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
