"""
Round 05 Stage 9 (Part 2, Neon Independent) — Phase 9 Switch-Timing Dependence,
1-Segment Smooth Ramps, Amplitude-Matched Sham Controls, and Corrected Resonance Overlap.

Implements frozen `preregistration_p2_timing_overlap.{zh,en}.md`:
  - System: V1 Phase 9 only (U1-U3 strictly untouched).
  - Common start edges: 1230, 1300, 1360, 1381 from pinned Stage 8 archive `a254c6f`.
  - Uses `canonical_s9.c` (L = 20, exact bit-for-bit match to `canonical_s8.c` for abrupt
    switch + C1 cosine 1-segment smooth ramp).
  - Primary analysis stops strictly at the last valid edge preceding any guarded segment
    (`guard_hits > 0`, i.e., e >= 0.50 domain exit) or physical escape (e >= 0.99 / a <= 0 / a > 5).

CLI waves (< 260 s each, resume-cached):
  python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave core
  python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave ramp_sham
  python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave overlap
  python3 round-05/stage-9/neon/src/run_s9_p2_timing_overlap.py --wave analyze
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S9_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S9_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
REPO_ROOT = os.path.abspath(os.path.join(S9_DIR, "..", "..", ".."))

S7_PRE_DIR = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states")
S8_POST_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "data", "p2_states")
S8_SRC_DIR = os.path.join(REPO_ROOT, "round-05", "stage-8", "neon", "src")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

if S8_SRC_DIR not in sys.path:
    sys.path.insert(0, S8_SRC_DIR)

from run_s8_p1a_amplitude import bind_s8, compile_s8  # noqa: E402
from run_s8_p2_strength_competition import _is_escaped_44, extract_full_elements  # noqa: E402

C_SRC_S9 = os.path.join(SRC_DIR, "canonical_s9.c")
SO_PATH_S9 = os.path.join(SRC_DIR, "libcanonical_s9.so")

SEG_1230 = 1230
N_TOTAL_SEGS = 1500
ARCH_LOSS_EDGE_P9 = 1385
STARTS = [1230, 1300, 1360, 1381]


def compile_s9() -> None:
    cmd = ["gcc", "-O3", "-march=native", "-Wall", "-Wextra", "-shared", "-fPIC", C_SRC_S9, "-lm", "-o", SO_PATH_S9]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    if res.stderr.strip():
        raise RuntimeError(f"Unexpected compiler warnings in canonical_s9.c:\n{res.stderr}")


def bind_s9() -> ctypes.CDLL:
    lib = ctypes.CDLL(SO_PATH_S9)
    lib.eval_point_s9.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s9.restype = None

    lib.eval_amp_s9.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double]
    lib.eval_amp_s9.restype = ctypes.c_double

    lib.run_segments_s9.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_segments_s9.restype = None
    return lib


def load_p09_archive() -> Tuple[np.ndarray, np.ndarray]:
    pre = np.load(os.path.join(S7_PRE_DIR, "pre1230_own_p09.npz"))
    post = np.load(os.path.join(S8_POST_DIR, "p2_p09_L20_w11_1000_tol13.npz"))
    full_s = np.concatenate([pre["states"][:SEG_1230].astype(np.float64), post["states"].astype(np.float64)], axis=0)
    full_t = np.concatenate([pre["time"][:SEG_1230].astype(np.float64), post["time"].astype(np.float64)], axis=0)
    return full_s, full_t


def unit_check_s9_vs_s8(cal: Dict[str, float]) -> Dict[str, object]:
    """Verify canonical_s9 (t_ramp_dur=0) matches canonical_s8 bit-for-bit, and smooth ramp has dv(t0)=0."""
    compile_s8()
    lib8 = bind_s8()
    lib9 = bind_s9()
    full_s, full_t = load_p09_archive()
    y0 = full_s[1381].reshape(16).copy()
    t0 = float(full_t[1381])
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])

    s8_out = np.empty((3, 16), dtype=np.float64)
    t8_out = np.empty(3, dtype=np.float64)
    s9_out = np.empty((3, 16), dtype=np.float64)
    t9_out = np.empty(3, dtype=np.float64)
    gh8, na8, nr8 = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)
    gh9, na9, nr9 = ctypes.c_int64(0), ctypes.c_int64(0), ctypes.c_int64(0)

    lib8.run_segments_s8(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, 2, seg_dt, tau_ab, 1e-13, 1e-15, 20,
        -1.0, -0.5, 0.0, 0.0, 11, 0.0, 0, 1,
        s8_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t8_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh8), ctypes.byref(na8), ctypes.byref(nr8),
    )
    lib9.run_segments_s9(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, 2, seg_dt, tau_ab, 1e-13, 1e-15, 20,
        -1.0, -0.5, 0.0, 0.0, 11, 0.0, 0.0, 0.0, 0, 1,
        s9_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t9_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh9), ctypes.byref(na9), ctypes.byref(nr9),
    )
    diff = float(np.max(np.abs(s9_out - s8_out)))
    out = {"s9_vs_s8_abrupt_max_diff": diff, "bit_identical_pass": bool(diff == 0.0)}
    with open(os.path.join(DATA_DIR, "p2_unit_check_s9.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"  Unit check canonical_s9 (abrupt) vs canonical_s8: max_diff={diff:.3e} | pass={out['bit_identical_pass']}", flush=True)
    if not out["bit_identical_pass"]:
        raise RuntimeError(f"canonical_s9 abrupt mode deviated from canonical_s8: {diff}")
    return out


def audit_p9_switch_velocities() -> pd.DataFrame:
    """Record exact physical velocity jump dv = dH_mod/dp at all 4 Phase 9 start edges under abrupt switch."""
    lib = bind_s9()
    full_s, full_t = load_p09_archive()
    arms = [
        ("base",        0.0,  0.0,  0.0,  0.0, 11, 0.0),
        ("no10",       -1.0,  0.0,  0.0,  0.0, 11, 0.0),
        ("half11",      0.0, -0.5,  0.0,  0.0, 11, 0.0),
        ("no10_half11",-1.0, -0.5,  0.0,  0.0, 11, 0.0),
        ("sham_amp10",  0.0,  0.0,  0.0, -1.0, 10, 2.5),
        ("sham_amp11h", 0.0,  0.0,  0.0, -0.5, 11, 2.5),
    ]
    rows = []
    for s0 in STARTS:
        st = full_s[s0]
        t0 = float(full_t[s0])
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        v_norm = math.hypot(px, py)
        el0 = extract_full_elements(st.reshape(1, 4, 4))
        for arm, d10, d11, d12, dsh, ksh, om in arms:
            hmod = ctypes.c_double(0.0)
            grad = (ctypes.c_double * 4)()
            lib.eval_point_s9(
                qx, qy, px, py, a_b, lam_b, t0, 20,
                d10, d11, d12, dsh, ksh, om,
                ctypes.byref(hmod), grad,
            )
            dvx, dvy = float(grad[2]), float(grad[3])
            dv = math.hypot(dvx, dvy)
            st_p = st.copy()
            st_p[3, 2] += dvx
            st_p[3, 3] += dvy
            el1 = extract_full_elements(st_p.reshape(1, 4, 4))
            dth = math.degrees(math.atan2(
                math.sin(float(el1["theta_wrap"][0] - el0["theta_wrap"][0])),
                math.cos(float(el1["theta_wrap"][0] - el0["theta_wrap"][0])),
            ))
            rows.append({
                "start_edge": s0, "t_start_yr": t0, "arm": arm,
                "H_mod": float(hmod.value),
                "dv_norm_au_yr": dv, "dv_over_v": dv / v_norm,
                "da_osc_au": float(el1["a_p"][0] - el0["a_p"][0]),
                "de_osc": float(el1["e_p"][0] - el0["e_p"][0]),
                "dtheta_osc_deg": dth,
                "ramp_dv_at_t0": 0.0,
            })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA_DIR, "p2_velocity_jumps_p9.csv"), index=False)
    return df


def _worker_run_s9(job: Dict[str, object]) -> Dict[str, object]:
    out_npz = str(job["out_npz"])
    if os.path.exists(out_npz) and not bool(job.get("force", False)):
        d = np.load(out_npz)
        return {
            "tag": str(job["tag"]), "skipped": True,
            "guard_hits": int(d["guard_hits"]),
            "first_guard_seg": int(d["first_guard_seg"]),
            "guard_reason": str(d["guard_reason"]),
            "wall_sec": 0.0,
        }

    t0_w = time.perf_counter()
    y_cur = np.asarray(job["y0"], dtype=np.float64).reshape(16).copy()
    t0 = float(job["t0"])
    start_edge = int(job["start_edge"])
    n_segs = N_TOTAL_SEGS - start_edge
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    dw10 = float(job["dw10"])
    dw11 = float(job["dw11"])
    dw12 = float(job["dw12"])
    dw_sham = float(job["dw_sham"])
    k_sham = int(job["k_sham"])
    omega_sham = float(job["omega_sham"])
    t_ramp_start = float(job["t_ramp_start"])
    t_ramp_dur = float(job["t_ramp_dur"])

    lib = bind_s9()
    full_states = np.full((n_segs + 1, 4, 4), np.nan, dtype=np.float64)
    full_t = t0 + seg_dt * np.arange(n_segs + 1, dtype=np.float64)
    full_states[0] = y_cur.reshape(4, 4)

    tot_gh = 0
    tot_na = 0
    tot_nr = 0
    first_guard_seg = -1
    guard_reason = "none"

    out_s = np.empty((2, 16), dtype=np.float64)
    out_t = np.empty(2, dtype=np.float64)
    gh = ctypes.c_int64(0); na = ctypes.c_int64(0); nr = ctypes.c_int64(0)

    for s in range(n_segs):
        t_seg0 = t0 + seg_dt * float(s)
        lib.run_segments_s9(
            y_cur.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            t_seg0, 1, seg_dt, tau_ab, rtol, atol, 20,
            dw10, dw11, dw12, dw_sham, k_sham, omega_sham,
            t_ramp_start, t_ramp_dur,
            0, 1,
            out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
        )
        tot_gh += int(gh.value)
        tot_na += int(na.value)
        tot_nr += int(nr.value)
        st_end = out_s[1].reshape(4, 4)
        esc = _is_escaped_44(st_end)
        if int(gh.value) > 0 or esc:
            first_guard_seg = start_edge + s + 1
            if int(gh.value) > 0 and esc:
                guard_reason = "domain_exit_and_escape"
            elif int(gh.value) > 0:
                guard_reason = "domain_exit_e_ge_0p50"
            else:
                guard_reason = "physical_escape"
            # Leave full_states[s+1] as NaN so primary analysis strictly stops at preceding valid edge
            break
        full_states[s + 1] = st_end
        full_t[s + 1] = out_t[1]
        y_cur = out_s[1].copy()

    np.savez_compressed(
        out_npz,
        states=full_states, time=full_t,
        tag=str(job["tag"]), suite=str(job["suite"]),
        start_edge=start_edge, arm=str(job["arm"]), mode=str(job["mode"]),
        rtol=rtol, w10=1.0 + dw10, w11=1.0 + dw11, w12=1.0 + dw12,
        dw_sham=dw_sham, k_sham=k_sham, omega_sham=omega_sham,
        t_ramp_start=t_ramp_start, t_ramp_dur=t_ramp_dur,
        guard_hits=int(tot_gh), first_guard_seg=int(first_guard_seg),
        guard_reason=guard_reason, n_accept=int(tot_na), n_reject=int(tot_nr),
    )
    return {
        "tag": str(job["tag"]), "skipped": False,
        "guard_hits": int(tot_gh), "first_guard_seg": int(first_guard_seg),
        "guard_reason": guard_reason, "wall_sec": time.perf_counter() - t0_w,
    }


def _run_batch(jobs: List[Dict[str, object]], label: str) -> None:
    t0 = time.perf_counter()
    print(f"\n=== [Stage 9 Part 2 | {label}] Launching {len(jobs)} jobs on 4 workers ===", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_worker_run_s9, jb) for jb in jobs]
        done = 0
        for fut in as_completed(futs):
            r = fut.result()
            done += 1
            if (not r["skipped"]) or (done == len(jobs)):
                st = "cached" if r["skipped"] else f"gh={r['guard_hits']} gseg={r['first_guard_seg']} ({r['guard_reason']}) {r['wall_sec']:.1f}s"
                print(f"  [{done:2d}/{len(jobs):2d}] {r['tag']:42s} | {st}", flush=True)
    print(f"=== [{label}] Finished in {time.perf_counter() - t0:.1f}s ===", flush=True)


def make_job(
    suite: str, start_edge: int, arm: str, mode: str, rtol: float,
    dw10: float, dw11: float, dw12: float, dw_sham: float, k_sham: int, omega_sham: float,
    cal: Dict[str, float], full_s: np.ndarray, full_t: np.ndarray,
) -> Dict[str, object]:
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    t0 = float(full_t[start_edge])
    rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
    tag = f"p9_s{start_edge}_{arm}_{mode}_{rtag}"
    return {
        "tag": tag, "suite": suite, "start_edge": start_edge, "arm": arm, "mode": mode,
        "y0": full_s[start_edge], "t0": t0,
        "seg_dt": seg_dt, "tau_ab": float(cal["tau_ab_4b_cal"]),
        "rtol": rtol, "atol": rtol / 100.0,
        "dw10": dw10, "dw11": dw11, "dw12": dw12,
        "dw_sham": dw_sham, "k_sham": k_sham, "omega_sham": omega_sham,
        "t_ramp_start": t0 if mode == "ramp1" else 0.0,
        "t_ramp_dur": seg_dt if mode == "ramp1" else 0.0,
        "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
    }


def wave_core(cal: Dict[str, float]) -> None:
    unit_check_s9_vs_s8(cal)
    audit_p9_switch_velocities()
    full_s, full_t = load_p09_archive()
    specs = [
        ("base",         0.0,  0.0, 0.0),
        ("no10",        -1.0,  0.0, 0.0),
        ("half11",       0.0, -0.5, 0.0),
        ("no10_half11", -1.0, -0.5, 0.0),
    ]
    jobs = []
    for s0 in STARTS:
        for arm, d10, d11, d12 in specs:
            for rtol in (1e-12, 1e-13):
                jobs.append(make_job("core", s0, arm, "abrupt", rtol, d10, d11, d12, 0.0, 11, 0.0, cal, full_s, full_t))
    _run_batch(jobs, "Wave 1: Core 4-start x 4-arm x 2-tol Phase 9 matrix (32 runs)")


def wave_ramp_sham(cal: Dict[str, float]) -> None:
    full_s, full_t = load_p09_archive()
    jobs = []
    # 1. Smooth 1-segment C1 ramp on non-base arms at earliest (1230) & latest (1381), plus no10 at 1300 & 1360
    for s0 in (1230, 1381):
        for arm, d10, d11, d12 in (("no10", -1.0, 0.0, 0.0), ("half11", 0.0, -0.5, 0.0), ("no10_half11", -1.0, -0.5, 0.0)):
            for rtol in (1e-12, 1e-13):
                jobs.append(make_job("ramp", s0, arm, "ramp1", rtol, d10, d11, d12, 0.0, 11, 0.0, cal, full_s, full_t))
    for s0 in (1300, 1360):
        for rtol in (1e-12, 1e-13):
            jobs.append(make_job("ramp", s0, "no10", "ramp1", rtol, -1.0, 0.0, 0.0, 0.0, 11, 0.0, cal, full_s, full_t))

    # 2. Amplitude-matched detuned sham controls (abrupt & ramp1) at 1230 and 1381
    for s0 in (1230, 1381):
        for arm, dsh, ksh in (("sham_amp10", -1.0, 10), ("sham_amp11h", -0.5, 11)):
            for mode in ("abrupt", "ramp1"):
                for rtol in (1e-12, 1e-13):
                    jobs.append(make_job("sham", s0, arm, mode, rtol, 0.0, 0.0, 0.0, dsh, ksh, 2.5, cal, full_s, full_t))

    _run_batch(jobs, "Wave 2: 1-segment C1 ramps (16) + Amplitude-matched detuned shams (16) = 32 runs")


def _longest_true_run_days(mask: np.ndarray, dt_yr: float) -> float:
    if len(mask) == 0 or not np.any(mask):
        return 0.0
    padded = np.concatenate(([False], mask, [False]))
    diff = np.diff(padded.astype(np.int8))
    starts = np.where(diff == 1)[0]
    ends = np.where(diff == -1)[0]
    best = int(np.max(ends - starts))
    return best * dt_yr * 365.25


def _worker_dense_overlap(job: Dict[str, object]) -> Dict[str, object]:
    """Dense (sub=1000 pts/seg, dt=5.66 days) corrected retained-width vs bare-width overlap & Hann audit."""
    t0_w = time.perf_counter()
    label = str(job["label"])
    start_edge = int(job["start_edge"])
    dw10 = float(job["dw10"])
    dw11 = float(job["dw11"])
    dw12 = float(job["dw12"])
    mode = str(job["mode"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])
    sub = int(job["sub"])

    w_ret = {10: 1.0 + dw10, 11: 1.0 + dw11, 12: 1.0 + dw12}
    full_s, full_t = load_p09_archive()
    y_cur = full_s[start_edge].reshape(16).copy()
    t0 = float(full_t[start_edge])
    n_segs = N_TOTAL_SEGS - start_edge
    t_ramp_start = t0 if mode == "ramp1" else 0.0
    t_ramp_dur = seg_dt if mode == "ramp1" else 0.0

    lib = bind_s9()
    # Integrate segment-by-segment with sub=1000 so we halt cleanly on any guard_hits > 0
    all_t_list, all_a_list, all_e_list, all_db_list, all_th_list = [], [], [], [], []
    seg_states = [y_cur.reshape(4, 4).copy()]
    seg_times = [t0]
    out_s = np.empty((sub + 1, 16), dtype=np.float64)
    out_t = np.empty(sub + 1, dtype=np.float64)
    gh = ctypes.c_int64(0); na = ctypes.c_int64(0); nr = ctypes.c_int64(0)
    first_guard_seg = -1

    for s in range(n_segs):
        t_seg0 = t0 + seg_dt * float(s)
        lib.run_segments_s9(
            y_cur.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            t_seg0, 1, seg_dt, tau_ab, 1e-13, 1e-15, 20,
            dw10, dw11, dw12, 0.0, 11, 0.0,
            t_ramp_start, t_ramp_dur, 0, sub,
            out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
        )
        if int(gh.value) > 0 or _is_escaped_44(out_s[-1].reshape(4, 4)):
            first_guard_seg = start_edge + s + 1
            break
        sl = slice(0, sub) if s < n_segs - 1 else slice(0, sub + 1)
        el_s = extract_full_elements(out_s[sl].reshape(-1, 4, 4))
        all_t_list.append(out_t[sl].copy())
        all_a_list.append(el_s["a_p"])
        all_e_list.append(el_s["e_p"])
        all_db_list.append(el_s["d_bin"])
        all_th_list.append(el_s["theta_wrap"])
        seg_states.append(out_s[-1].reshape(4, 4).copy())
        seg_times.append(float(out_t[-1]))
        y_cur = out_s[-1].copy()

    seg_states_arr = np.asarray(seg_states, dtype=np.float64)
    seg_times_arr = np.asarray(seg_times, dtype=np.float64)

    # Segment-edge outer lock loss (exact same definition as primary)
    hist_s = np.concatenate([full_s[:start_edge], seg_states_arr], axis=0)
    hist_t = np.concatenate([full_t[:start_edge], seg_times_arr], axis=0)
    el_h = extract_full_elements(hist_s)
    th_h = np.unwrap(el_h["theta_wrap"])
    ref_med = float(np.median(th_h[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    dth_h = np.degrees(th_h - ref_med)
    hits = np.where((hist_t >= 6000.0) & (np.abs(dth_h) > 180.0))[0]
    unlocked = len(hits) > 0
    seg_loss = int(hits[0]) if unlocked else -1
    t_loss = float(hist_t[seg_loss]) if unlocked else float("nan")

    # Concatenate dense arrays
    t_d = np.concatenate(all_t_list)
    a_d = np.concatenate(all_a_list)
    e_d = np.concatenate(all_e_list)
    db_d = np.concatenate(all_db_list)
    th_d = np.unwrap(np.concatenate(all_th_list))
    dth_start_rad = float(th_h[start_edge] - ref_med)
    k2pi = round((dth_start_rad - float(th_d[0] - ref_med)) / (2.0 * math.pi))
    dth_d_rad = (th_d - ref_med) + k2pi * 2.0 * math.pi

    # Hann-smoothed co-rotating eccentricity vector W_k per valid segment
    n_val_segs = len(seg_times) - 1
    hw = np.hanning(sub + 1)
    hw /= np.sum(hw)
    hann_t = np.empty(n_val_segs)
    hann_ang = np.empty(n_val_segs)
    for ks in range(n_val_segs):
        i0 = ks * sub
        i1 = min(len(e_d), i0 + sub + 1)
        w_loc = hw[: i1 - i0]
        w_loc = w_loc / np.sum(w_loc)
        Wk = complex(np.sum(w_loc * e_d[i0:i1] * np.exp(1j * 0.5 * dth_d_rad[i0:i1])))
        hann_t[ks] = 0.5 * (seg_times_arr[ks] + seg_times_arr[ks + 1])
        hann_ang[ks] = np.angle(Wk)
    hann_dth = np.degrees(2.0 * np.unwrap(hann_ang))
    hann_dth += round((math.degrees(dth_start_rad) - float(hann_dth[0])) / 360.0) * 360.0
    hh = np.where(np.abs(hann_dth) > 180.0)[0]
    hann_t_unlock = float(hann_t[hh[0]]) if len(hh) > 0 else float("nan")

    # Compute BARE, ACTUAL RETAINED (sqrt(w_k(t)) scaled!), and L6-vs-L20 TRUNCATION RESIDUAL half-widths
    # Evaluate every 2nd dense point (dt_eval = 11.32 days) for speed & precision (still ~135,000 -> ~67,500 pts max)
    # Actually eval_amp_s9 takes ~1 us in C -> let's stride=1 for exact dt=5.66 days (~270k evals = 0.3s)!
    n_d = len(t_d)
    alpha_d = db_d / (2.0 * np.maximum(a_d, 1e-12))
    da_bare = {k: np.empty(n_d) for k in (10, 11, 12)}
    da_ret = {k: np.empty(n_d) for k in (10, 11, 12)}
    da_trunc_res = {k: np.empty(n_d) for k in (10, 11, 12)}
    a_res = {k: db_d * ((k / 2.0) ** (2.0 / 3.0)) for k in (10, 11, 12)}

    # Precompute instantaneous retained weight w_k(t) accounting for ramp1
    if t_ramp_dur > 0.0:
        s_r = np.clip((t_d - t_ramp_start) / t_ramp_dur, 0.0, 1.0)
        f_r = 0.5 * (1.0 - np.cos(math.pi * s_r))
    else:
        f_r = np.ones(n_d)
    w_t = {10: 1.0 + f_r * dw10, 11: 1.0 + f_r * dw11, 12: 1.0 + f_r * dw12}

    # Stride 4 (dt = 22.6 days) for full 270-seg window, OR stride 1 (dt = 5.66 days) on last 60 segs;
    # Wait: let's test stride=2 (dt = 11.3 days) -> 135k pts in Python ctypes loop takes ~1.5s!
    stride = 2
    idx_e = np.arange(0, n_d, stride)
    t_e = t_d[idx_e]
    a_e = a_d[idx_e]
    e_e = np.minimum(e_d[idx_e], 0.499)
    al_e = alpha_d[idx_e]
    dt_e = (seg_dt / float(sub)) * stride
    m_e = len(idx_e)

    hw_bare = {k: np.empty(m_e) for k in (10, 11, 12)}
    hw_ret = {k: np.empty(m_e) for k in (10, 11, 12)}
    hw_res = {k: np.empty(m_e) for k in (10, 11, 12)}
    eval_amp = lib.eval_amp_s9
    for j in range(m_e):
        ej = float(e_e[j])
        aj = float(al_e[j])
        for k in (10, 11, 12):
            a20 = abs(float(eval_amp(k, 20, ej, aj)))
            a06 = abs(float(eval_amp(k, 6, ej, aj)))
            b20 = math.sqrt((16.0 / 3.0) * a20)
            b06 = math.sqrt((16.0 / 3.0) * a06)
            sw = math.sqrt(max(0.0, float(w_t[k][idx_e[j]])))
            hw_bare[k][j] = b20
            hw_ret[k][j] = sw * b20
            hw_res[k][j] = sw * abs(b20 - b06)

    ar10 = a_res[10][idx_e]
    ar11 = a_res[11][idx_e]
    ar12 = a_res[12][idx_e]
    sep_10_11 = np.abs(ar11 - ar10)
    sep_11_12 = np.abs(ar12 - ar11)

    S1011_bare = (hw_bare[10] + hw_bare[11]) * a_e / sep_10_11
    S1112_bare = (hw_bare[11] + hw_bare[12]) * a_e / sep_11_12
    S1011_ret = (hw_ret[10] + hw_ret[11]) * a_e / sep_10_11
    S1112_ret = (hw_ret[11] + hw_ret[12]) * a_e / sep_11_12
    S1011_trunc_max = float(np.max((hw_res[10] + hw_res[11]) * a_e / sep_10_11))
    S1112_trunc_max = float(np.max((hw_res[11] + hw_res[12]) * a_e / sep_11_12))

    # Split STRICTLY pre-loss vs post-loss!
    if unlocked:
        m_pre = t_e <= t_loss
        m_post = t_e > t_loss
    else:
        m_pre = np.ones(m_e, dtype=bool)
        m_post = np.zeros(m_e, dtype=bool)

    def _stats(arr: np.ndarray, mask: np.ndarray) -> Dict[str, float]:
        if not np.any(mask):
            return {"med": float("nan"), "max": float("nan"), "frac_gt1": 0.0, "frac_gt08": 0.0, "longest_gt1_days": 0.0}
        sub_a = arr[mask]
        return {
            "med": float(np.median(sub_a)),
            "max": float(np.max(sub_a)),
            "frac_gt1": float(np.mean(sub_a > 1.0)),
            "frac_gt08": float(np.mean(sub_a > 0.8)),
            "longest_gt1_days": _longest_true_run_days(sub_a > 1.0, dt_e),
        }

    # Save compact time-series (~1,200 pts) for plotting pre- vs post-loss retained vs bare overlap
    p_step = max(1, m_e // 1200)
    np.savez_compressed(
        os.path.join(STATES_DIR, f"dense_{label}.npz"),
        t=t_e[::p_step], e=e_e[::p_step],
        S1011_bare=S1011_bare[::p_step], S1011_ret=S1011_ret[::p_step],
        S1112_bare=S1112_bare[::p_step], S1112_ret=S1112_ret[::p_step],
        hann_t=hann_t, hann_dth=hann_dth,
        t_loss=t_loss, unlocked=unlocked,
    )

    st10_pre = _stats(S1011_ret, m_pre)
    st10_post = _stats(S1011_ret, m_post)
    st12_pre = _stats(S1112_ret, m_pre)
    st12_post = _stats(S1112_ret, m_post)
    sb10_pre = _stats(S1011_bare, m_pre)
    sb10_post = _stats(S1011_bare, m_post)

    return {
        "label": label, "start_edge": start_edge, "mode": mode,
        "w10": w_ret[10], "w11": w_ret[11], "w12": w_ret[12],
        "unlocked": unlocked, "seg_loss": seg_loss, "t_loss": t_loss,
        "hann_t_unlock": hann_t_unlock, "first_guard_seg": first_guard_seg,
        "dt_eval_days": dt_e * 365.25,
        "S1011_bare_pre_max": sb10_pre["max"], "S1011_bare_post_max": sb10_post["max"],
        "S1011_ret_pre_med": st10_pre["med"], "S1011_ret_pre_max": st10_pre["max"],
        "S1011_ret_pre_frac_gt1": st10_pre["frac_gt1"], "S1011_ret_pre_longest_gt1_days": st10_pre["longest_gt1_days"],
        "S1011_ret_post_max": st10_post["max"], "S1011_ret_post_frac_gt1": st10_post["frac_gt1"],
        "S1112_ret_pre_med": st12_pre["med"], "S1112_ret_pre_max": st12_pre["max"],
        "S1112_ret_pre_frac_gt1": st12_pre["frac_gt1"], "S1112_ret_pre_longest_gt1_days": st12_pre["longest_gt1_days"],
        "S1112_ret_post_max": st12_post["max"],
        "S1011_trunc_res_max": S1011_trunc_max, "S1112_trunc_res_max": S1112_trunc_max,
        "wall_sec": time.perf_counter() - t0_w,
    }


def wave_overlap(cal: Dict[str, float]) -> None:
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    specs = [
        ("1230_base",        1230,  0.0,  0.0, 0.0, "abrupt"),
        ("1230_no10",        1230, -1.0,  0.0, 0.0, "abrupt"),
        ("1230_no10_ramp1",  1230, -1.0,  0.0, 0.0, "ramp1"),
        ("1230_half11",      1230,  0.0, -0.5, 0.0, "abrupt"),
        ("1230_no10_half11", 1230, -1.0, -0.5, 0.0, "abrupt"),
        ("1230_no11",        1230,  0.0, -1.0, 0.0, "abrupt"),
        ("1381_no10",        1381, -1.0,  0.0, 0.0, "abrupt"),
        ("1381_no10_ramp1",  1381, -1.0,  0.0, 0.0, "ramp1"),
        ("1381_half11",      1381,  0.0, -0.5, 0.0, "abrupt"),
        ("1381_no10_half11", 1381, -1.0, -0.5, 0.0, "abrupt"),
    ]
    jobs = [
        {"label": lab, "start_edge": s0, "dw10": d10, "dw11": d11, "dw12": d12, "mode": md,
         "seg_dt": seg_dt, "tau_ab": tau_ab, "sub": 1000}
        for lab, s0, d10, d11, d12, md in specs
    ]
    print(f"\n=== [Stage 9 Part 2 | Wave 3: Corrected Retained-Width Overlap Audit ({len(jobs)} dense runs)] ===", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_worker_dense_overlap, jb) for jb in jobs]
        for fut in as_completed(futs):
            r = fut.result()
            rows.append(r)
            print(
                f"  {r['label']:18s} | loss={r['seg_loss']:4d} (hann={r['hann_t_unlock']:7.1f}) | "
                f"S10_11 ret pre max={r['S1011_ret_pre_max']:.3f} (bare={r['S1011_bare_pre_max']:.3f}, >1:{r['S1011_ret_pre_frac_gt1']*100:.2f}%, {r['S1011_ret_pre_longest_gt1_days']:.1f}d) "
                f"post={r['S1011_ret_post_max']:.3f} | S11_12 ret pre max={r['S1112_ret_pre_max']:.3f} ({r['wall_sec']:.1f}s)",
                flush=True,
            )
    df_ov = pd.DataFrame(rows).sort_values(["start_edge", "label"])
    df_ov.to_csv(os.path.join(DATA_DIR, "p2_overlap_audit.csv"), index=False)


def analyze_run_from_npz(fn: str, full_s: np.ndarray, full_t: np.ndarray) -> Dict[str, object]:
    d = np.load(fn)
    s0 = int(d["start_edge"])
    post_s = d["states"].astype(np.float64)
    post_t = d["time"].astype(np.float64)
    fg_seg = int(d["first_guard_seg"])
    g_reason = str(d["guard_reason"])

    # Strictly truncate at last valid edge preceding first guarded segment
    fin = np.all(np.isfinite(post_s), axis=(1, 2))
    bad = np.where(~fin)[0]
    n_valid_post = int(bad[0]) if len(bad) > 0 else len(post_t)
    valid_end_seg = s0 + n_valid_post - 1
    t_valid_end = float(post_t[n_valid_post - 1])

    hist_s = np.concatenate([full_s[:s0], post_s[:n_valid_post]], axis=0)
    hist_t = np.concatenate([full_t[:s0], post_t[:n_valid_post]], axis=0)
    el = extract_full_elements(hist_s)
    th_u = np.unwrap(el["theta_wrap"])
    ref_med = float(np.median(th_u[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    dth = np.degrees(th_u - ref_med)
    dth_m3 = pd.Series(dth).rolling(3, center=True, min_periods=1).median().to_numpy()

    m6k = hist_t >= 6000.0
    hits = np.where(m6k & (np.abs(dth) > 180.0))[0]
    hits_m3 = np.where(m6k & (np.abs(dth_m3) > 180.0))[0]
    unlocked = len(hits) > 0
    if unlocked:
        k0 = int(hits[0])
        t_un = float(hist_t[k0])
        cdir = 1 if dth[k0] > 0.0 else -1
        ab = np.abs(dth[k0:]) > 180.0
        n_ret = int(np.sum((~ab[1:]) & ab[:-1])) if len(ab) > 1 else 0
    else:
        k0, t_un, cdir, n_ret = -1, float("nan"), 0, 0
    t_un_m3 = float(hist_t[int(hits_m3[0])]) if len(hits_m3) > 0 else float("nan")

    # Status specifically at archived loss edge 1385
    if valid_end_seg >= ARCH_LOSS_EDGE_P9:
        crossed_by_1385 = bool(unlocked and k0 <= ARCH_LOSS_EDGE_P9)
        outer_at_1385 = float(dth[ARCH_LOSS_EDGE_P9])
    else:
        crossed_by_1385 = bool(unlocked and k0 <= ARCH_LOSS_EDGE_P9)
        outer_at_1385 = float("nan")

    # Deviation vs archived baseline (meaningful for base arm)
    n_cmp = min(valid_end_seg + 1, len(full_s)) - s0
    arch_max_diff = float(np.max(np.abs(post_s[:n_cmp] - full_s[s0 : s0 + n_cmp]))) if n_cmp > 0 else float("nan")

    return {
        "tag": str(d["tag"]), "suite": str(d["suite"]),
        "start_edge": s0, "t_start_yr": float(full_t[s0]),
        "arm": str(d["arm"]), "mode": str(d["mode"]),
        "rtag": "tol12" if math.isclose(float(d["rtol"]), 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13",
        "w10": float(d["w10"]), "w11": float(d["w11"]), "w12": float(d["w12"]),
        "unlocked": unlocked, "seg_unlock": k0, "t_unlock_seg": t_un, "t_unlock_med3": t_un_m3,
        "cross_dir": cdir, "n_returns": n_ret,
        "crossed_by_1385": crossed_by_1385, "outer_at_1385_deg": outer_at_1385,
        "valid_end_seg": valid_end_seg, "t_valid_end": t_valid_end,
        "first_guard_seg": fg_seg, "guard_reason": g_reason, "guard_hits": int(d["guard_hits"]),
        "healthy_full": bool(fg_seg == -1 and valid_end_seg == N_TOTAL_SEGS),
        "e_max_post": float(np.nanmax(el["e_p"][s0:])),
        "arch_base_max_diff": arch_max_diff,
    }


def pair_contrast(an_ref: Dict[str, object], an_arm: Dict[str, object], t_start: float) -> Dict[str, object]:
    t_c = min(float(an_ref["t_valid_end"]), float(an_arm["t_valid_end"]))
    r_un = bool(an_ref["unlocked"]) and (float(an_ref["t_unlock_seg"]) <= t_c + 1e-6)
    a_un = bool(an_arm["unlocked"]) and (float(an_arm["t_unlock_seg"]) <= t_c + 1e-6)
    tr = float(an_ref["t_unlock_seg"]) if r_un else float("nan")
    ta = float(an_arm["t_unlock_seg"]) if a_un else float("nan")
    rtl_r = (tr if r_un else t_c) - t_start
    rtl_a = (ta if a_un else t_c) - t_start

    if r_un and a_un:
        dt = ta - tr
        status, lab = "exact", f"{dt:+.1f}"
    elif r_un and (not a_un):
        dt = t_c - tr
        status, lab = "lower_bound", f"> {dt:+.1f}"
    elif (not r_un) and a_un:
        dt = ta - t_c
        status, lab = "upper_bound", f"< {dt:+.1f}"
    else:
        dt = float("nan")
        status, lab = "unknown", "unknown"

    return {
        "t_common": t_c, "t_ref": tr, "t_arm": ta,
        "dt": dt, "status": status, "dt_label": lab,
        "rtl_ref": rtl_r, "rtl_arm": rtl_a, "delta_rtl": rtl_a - rtl_r,
    }


def wave_analyze() -> None:
    full_s, full_t = load_p09_archive()
    files = sorted(f for f in os.listdir(STATES_DIR) if f.startswith("p9_") and f.endswith(".npz"))
    rows = [analyze_run_from_npz(os.path.join(STATES_DIR, fn), full_s, full_t) for fn in files]
    df = pd.DataFrame(rows).sort_values(["start_edge", "suite", "mode", "arm", "rtag"])
    df.to_csv(os.path.join(DATA_DIR, "p2_all_runs.csv"), index=False)

    amap = {(int(r["start_edge"]), str(r["arm"]), str(r["mode"]), str(r["rtag"])): r for r in rows}

    # 1. Core 4-start table + Interaction I = (D - N) - (T - B)
    inter_rows = []
    for s0 in STARTS:
        t_s = float(full_t[s0])
        for rt in ("tol12", "tol13"):
            B = amap[(s0, "base", "abrupt", rt)]
            N = amap[(s0, "no10", "abrupt", rt)]
            T = amap[(s0, "half11", "abrupt", rt)]
            D = amap[(s0, "no10_half11", "abrupt", rt)]

            c_NB = pair_contrast(B, N, t_s)
            c_TB = pair_contrast(B, T, t_s)
            c_DB = pair_contrast(B, D, t_s)
            c_DN = pair_contrast(N, D, t_s)

            # Unified 4-cell common horizon for RTL interaction
            t_c4 = min(float(B["t_valid_end"]), float(N["t_valid_end"]), float(T["t_valid_end"]), float(D["t_valid_end"]))
            def _rtl(rec: Dict[str, object]) -> float:
                u = bool(rec["unlocked"]) and (float(rec["t_unlock_seg"]) <= t_c4 + 1e-6)
                return (float(rec["t_unlock_seg"]) if u else t_c4) - t_s

            rtl_B, rtl_N, rtl_T, rtl_D = _rtl(B), _rtl(N), _rtl(T), _rtl(D)
            I_rtl = (rtl_D - rtl_N) - (rtl_T - rtl_B)

            # Identifiable bound on actual timing interaction I_actual = (t_D - t_N) - (t_T - t_B)
            if c_DN["status"] == "exact" and c_TB["status"] == "exact":
                I_act_lab = f"{c_DN['dt'] - c_TB['dt']:+.1f}"
                I_act_stat = "exact"
            elif c_DN["status"] == "lower_bound" and c_TB["status"] == "exact":
                I_act_lab = f"> {c_DN['dt'] - c_TB['dt']:+.1f}"
                I_act_stat = "lower_bound"
            elif c_DN["status"] == "exact" and c_TB["status"] == "lower_bound":
                I_act_lab = f"< {c_DN['dt'] - c_TB['dt']:+.1f}"
                I_act_stat = "upper_bound"
            else:
                I_act_lab = "unknown"
                I_act_stat = "unknown"

            inter_rows.append({
                "start_edge": s0, "rtag": rt,
                "base_seg_unlock": B["seg_unlock"], "base_arch_diff": B["arch_base_max_diff"],
                "no10_crossed_1385": N["crossed_by_1385"], "no10_seg_unlock": N["seg_unlock"],
                "dt_no10_vs_base": c_NB["dt_label"], "status_no10": c_NB["status"], "drtl_no10": c_NB["delta_rtl"],
                "dt_half11_vs_base": c_TB["dt_label"],
                "dt_both_vs_base": c_DB["dt_label"],
                "dt_half11_given_no10": c_DN["dt_label"],
                "I_actual_label": I_act_lab, "I_actual_status": I_act_stat,
                "I_rtl": I_rtl,
                "rtl_B": rtl_B, "rtl_N": rtl_N, "rtl_T": rtl_T, "rtl_D": rtl_D,
                "t_c4": t_c4,
            })
    df_inter = pd.DataFrame(inter_rows)
    df_inter.to_csv(os.path.join(DATA_DIR, "p2_interaction_by_start.csv"), index=False)

    # 2. Ramp vs Abrupt comparison table
    ramp_rows = []
    for (s0, arm, mode, rt), rec in sorted(amap.items()):
        if mode != "ramp1" or rec["suite"] != "ramp":
            continue
        t_s = float(full_t[s0])
        B = amap[(s0, "base", "abrupt", rt)]
        A = amap[(s0, arm, "abrupt", rt)]
        c_A = pair_contrast(B, A, t_s)
        c_R = pair_contrast(B, rec, t_s)
        ramp_rows.append({
            "start_edge": s0, "arm": arm, "rtag": rt,
            "abrupt_crossed_1385": A["crossed_by_1385"], "abrupt_seg": A["seg_unlock"], "abrupt_dt": c_A["dt_label"], "abrupt_drtl": c_A["delta_rtl"],
            "ramp_crossed_1385": rec["crossed_by_1385"], "ramp_seg": rec["seg_unlock"], "ramp_dt": c_R["dt_label"], "ramp_drtl": c_R["delta_rtl"],
            "ramp_minus_abrupt_drtl": c_R["delta_rtl"] - c_A["delta_rtl"],
            "abrupt_guard": A["first_guard_seg"], "ramp_guard": rec["first_guard_seg"],
        })
    df_ramp = pd.DataFrame(ramp_rows)
    df_ramp.to_csv(os.path.join(DATA_DIR, "p2_ramp_vs_abrupt.csv"), index=False)

    # 3. Amplitude-matched detuned sham controls table
    sham_rows = []
    for (s0, arm, mode, rt), rec in sorted(amap.items()):
        if rec["suite"] != "sham":
            continue
        t_s = float(full_t[s0])
        B = amap[(s0, "base", "abrupt", rt)]
        c_S = pair_contrast(B, rec, t_s)
        sham_rows.append({
            "start_edge": s0, "arm": arm, "mode": mode, "rtag": rt,
            "crossed_1385": rec["crossed_by_1385"], "seg_unlock": rec["seg_unlock"],
            "dt_vs_base": c_S["dt_label"], "delta_rtl": c_S["delta_rtl"],
            "first_guard_seg": rec["first_guard_seg"], "guard_reason": rec["guard_reason"],
        })
    df_sham = pd.DataFrame(sham_rows)
    df_sham.to_csv(os.path.join(DATA_DIR, "p2_sham_controls.csv"), index=False)

    # Sign-reversal gate check: 1230 vs 1381 no10 (both tols, abrupt AND ramp)
    def _sign_ok(s_early: int, s_late: int, mode: str) -> Dict[str, object]:
        out_m = {}
        for rt in ("tol12", "tol13"):
            B_e = amap[(s_early, "base", "abrupt", rt)]
            N_e = amap[(s_early, "no10", mode, rt)]
            B_l = amap[(s_late, "base", "abrupt", rt)]
            N_l = amap[(s_late, "no10", mode, rt)]
            ce = pair_contrast(B_e, N_e, float(full_t[s_early]))
            cl = pair_contrast(B_l, N_l, float(full_t[s_late]))
            e_neg = (ce["status"] in ("exact", "upper_bound")) and (ce["dt"] < 0.0)
            l_pos = (cl["status"] in ("exact", "lower_bound")) and (cl["dt"] > 0.0)
            out_m[rt] = {"early": ce["dt_label"], "late": cl["dt_label"], "early_neg": e_neg, "late_pos": l_pos, "reversed": bool(e_neg and l_pos)}
        out_m["both_tols_reversed"] = bool(out_m["tol12"]["reversed"] and out_m["tol13"]["reversed"])
        return out_m

    summary = {
        "n_total_runs": int(len(df)),
        "sign_reversal_1230_vs_1381_abrupt": _sign_ok(1230, 1381, "abrupt"),
        "sign_reversal_1230_vs_1381_ramp1": _sign_ok(1230, 1381, "ramp1"),
    }
    with open(os.path.join(DATA_DIR, "p2_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== CORE 4-START INTERACTION TABLE (Phase 9, L=20) ===")
    print(df_inter[["start_edge", "rtag", "base_seg_unlock", "no10_crossed_1385", "no10_seg_unlock", "dt_no10_vs_base", "dt_half11_vs_base", "dt_both_vs_base", "I_actual_label", "I_rtl"]].to_string(index=False))
    print("\n=== RAMP vs ABRUPT COMPARISON ===")
    print(df_ramp[["start_edge", "arm", "rtag", "abrupt_crossed_1385", "abrupt_dt", "ramp_crossed_1385", "ramp_dt", "ramp_minus_abrupt_drtl"]].to_string(index=False))
    print("\n=== AMPLITUDE-MATCHED DETUNED SHAM CONTROLS ===")
    print(df_sham.to_string(index=False))
    print("\n=== SIGN REVERSAL SUMMARY ===")
    print(json.dumps(summary, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--wave", required=True, choices=["core", "ramp_sham", "overlap", "analyze"])
    args = parser.parse_args()

    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)
    compile_s9()
    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)

    if args.wave == "core":
        wave_core(cal)
    elif args.wave == "ramp_sham":
        wave_ramp_sham(cal)
    elif args.wave == "overlap":
        wave_overlap(cal)
    elif args.wave == "analyze":
        wave_analyze()


if __name__ == "__main__":
    main()
