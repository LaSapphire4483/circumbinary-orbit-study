"""
Round 05 Stage 7 (Part 2, Neon Independent) — Early-Escape-Safe Chunked Runner (v2).

Non-algorithmic engineering wrapper over sealed `run_s7_p2_multiphase.py`:
  - Preserves `run_s7_p2_multiphase.py` untouched so `seal_p2_prereg.txt` remains 100% valid.
  - Advances each 16D trajectory in 15-segment blocks and cleanly terminates ONLY if a planet has
    already undergone hyperbolic ejection / escape (a_p <= 0 or a_p > 5 AU or e_p >= 0.99 or non-finite),
    filling remaining segments with NaN so `analyze_trajectory` marks `early_stop=True` and truncates
    paired comparisons at T_common (preventing post-ejection close stellar flybys in `sham` from
    stalling adaptive RKF7(8) workers).
  - Healthy trajectories never trigger the early-stop branch and run to full segment 1,500.
"""

from __future__ import annotations

import argparse
import ctypes
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List

import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s7_p2_multiphase import (  # noqa: E402
    ARMS,
    CODEX_ARCHIVES,
    DATA_DIR,
    EXPANSION_WAVE1_PHASES,
    EXPANSION_WAVE2_PHASES,
    N_POST_SEGS,
    N_TOTAL_SEGS,
    SEG_START_LATE,
    STATES_DIR,
    _bind_s7,
    _build_late_jobs_for_source,
    ensure_compiled,
    extract_elements,
    load_cal_and_init,
    row_to_y0_44,
    wave_analyze,
)


def _state_is_escaped(state_44: np.ndarray) -> bool:
    if not np.all(np.isfinite(state_44)):
        return True
    el = extract_elements(state_44[None, :, :])
    a = float(el["a_p"][0])
    e = float(el["e_p"][0])
    return (not math.isfinite(a)) or (not math.isfinite(e)) or (a <= 0.0) or (a > 5.0) or (e >= 0.99)


def _worker_integrate_16d_safe(job: Dict[str, object]) -> Dict[str, object]:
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
    mode = int(job["mode"])
    k_target = int(job["k_target"])
    delta_w = float(job["delta_w"])
    omega_off = float(job["omega_off"])

    lib = _bind_s7()
    block = 1  # check physical health at every segment boundary (zero overhead, instant escape stop)

    full_states = np.full((n_segs + 1, 4, 4), np.nan, dtype=np.float64)
    full_t = t0 + seg_dt * np.arange(n_segs + 1, dtype=np.float64)
    full_states[0] = y_cur.reshape(4, 4)

    tot_gh = 0
    tot_na = 0
    tot_nr = 0
    stopped_early = False

    s_done = 0
    while s_done < n_segs:
        n_chunk = min(block, n_segs - s_done)
        out_s = np.empty((n_chunk + 1, 16), dtype=np.float64)
        out_t = np.empty(n_chunk + 1, dtype=np.float64)
        out_cl = np.empty(n_chunk + 1, dtype=np.float64)
        gh = ctypes.c_int64(0)
        na = ctypes.c_int64(0)
        nr = ctypes.c_int64(0)

        t_chunk0 = t0 + seg_dt * s_done
        lib.run_segment_audit(
            y_cur.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            t_chunk0, n_chunk, seg_dt, tau_ab, rtol, atol,
            mode, k_target, 0, 1, delta_w, omega_off,
            0, 0,
            0.0, 0, 0.0,
            out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_cl.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
        )
        tot_gh += int(gh.value)
        tot_na += int(na.value)
        tot_nr += int(nr.value)

        chunk_44 = out_s.reshape(n_chunk + 1, 4, 4)
        for k in range(1, n_chunk + 1):
            full_states[s_done + k] = chunk_44[k]
            full_t[s_done + k] = out_t[k]
            if _state_is_escaped(chunk_44[k]):
                stopped_early = True
                break

        s_done += n_chunk
        if stopped_early:
            break
        y_cur = out_s[-1].copy()

    np.savez_compressed(
        out_npz,
        states=full_states,
        time=full_t,
        tag=str(job["tag"]),
        source=str(job["source"]),
        phase=int(job["phase"]),
        arm=str(job["arm"]),
        rtol=rtol,
        atol=atol,
        mode=mode,
        k_target=k_target,
        delta_w=delta_w,
        omega_off=omega_off,
        seg_start=int(job["seg_start"]),
        n_segs=n_segs,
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


def run_batch_safe(jobs: List[Dict[str, object]], label: str) -> None:
    t0 = time.perf_counter()
    print(f"\n=== [Stage 7 Part 2 v2 | {label}] Launching {len(jobs)} jobs on 4 workers ===", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_integrate_16d_safe, jb): jb for jb in jobs}
        done_n = 0
        for fut in as_completed(futs):
            r = fut.result()
            done_n += 1
            if (not r["skipped"]) or (done_n == len(jobs)):
                st = (
                    "cached"
                    if r["skipped"]
                    else f"gh={r['guard_hits']} acc={r['n_accept']} rej={r['n_reject']} es={r['early_stop']} ({r['wall_sec']:.1f}s)"
                )
                print(f"  [{done_n:2d}/{len(jobs):2d}] {r['tag']:36s} | {st}", flush=True)
    print(f"=== [{label}] Finished in {time.perf_counter() - t0:.1f}s ===", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--wave",
        required=True,
        choices=["primary_finish", "expand1", "expand2", "phases", "fullrun_p0", "fullrun_p15", "analyze"],
    )
    parser.add_argument("--phases", type=str, default="")
    args = parser.parse_args()
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)
    ensure_compiled()
    cal, df_init = load_cal_and_init()

    if args.wave == "primary_finish":
        jobs = []
        for p in (0, 15, 7):
            d = np.load(os.path.join(STATES_DIR, f"pre1230_own_p{p:02d}.npz"))
            jobs.extend(_build_late_jobs_for_source(f"own_p{p:02d}", p, d["states"][SEG_START_LATE], float(d["time"][SEG_START_LATE]), cal))
        for cname, (p, cpath) in CODEX_ARCHIVES.items():
            cd = np.load(cpath)
            jobs.extend(_build_late_jobs_for_source(cname, p, cd["states"][SEG_START_LATE, :4, :].astype(np.float64), float(cd["t"][SEG_START_LATE]), cal))
        run_batch_safe(jobs, "Wave 1 finish (cached skip + missing sham)")

    elif args.wave in ("expand1", "expand2", "phases"):
        if args.wave == "phases":
            plist = [int(x) for x in args.phases.split(",") if x.strip()]
        else:
            plist = EXPANSION_WAVE1_PHASES if args.wave == "expand1" else EXPANSION_WAVE2_PHASES
        jobs = []
        for p in plist:
            src = f"own_p{p:02d}"
            d = np.load(os.path.join(STATES_DIR, f"pre1230_{src}.npz"))
            jobs.extend(_build_late_jobs_for_source(src, p, d["states"][SEG_START_LATE], float(d["time"][SEG_START_LATE]), cal))
        run_batch_safe(jobs, f"Expansion {args.wave}: phases {plist}")

    elif args.wave in ("fullrun_p0", "fullrun_p15"):
        phase = 0 if args.wave == "fullrun_p0" else 15
        seg_dt = float(cal["t_end"]) / N_TOTAL_SEGS
        tau_ab = float(cal["tau_ab_4b_cal"])
        row = df_init[df_init["phase_idx"] == phase].iloc[0]
        y0 = row_to_y0_44(row)
        jobs = []
        for arm_name, mode, kt, dw, om in ARMS:
            for rtol in (1e-12, 1e-13):
                rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
                tag = f"full_own_p{phase:02d}_{arm_name}_{rtag}"
                jobs.append({
                    "tag": tag,
                    "source": f"own_p{phase:02d}",
                    "phase": phase,
                    "arm": arm_name,
                    "y0": y0,
                    "t0": 0.0,
                    "seg_start": 0,
                    "n_segs": N_TOTAL_SEGS,
                    "seg_dt": seg_dt,
                    "tau_ab": tau_ab,
                    "rtol": rtol,
                    "atol": rtol / 100.0,
                    "mode": mode,
                    "k_target": kt,
                    "delta_w": dw,
                    "omega_off": om,
                    "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
                })
        run_batch_safe(jobs, f"Wave 4 Separate Full-Run 0->1500 on primary Phase {phase}")

    elif args.wave == "analyze":
        wave_analyze()


if __name__ == "__main__":
    main()
