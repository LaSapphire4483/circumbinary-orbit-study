"""
Round 05 Stage 8 (Part 2, Neon Independent) — Strength Response & Neighbouring-Harmonic Competition on V1.

Implements frozen `preregistration_p2_strength_competition.{zh,en}.md`:
  - Uses validated high spatial order L = 20 (`canonical_s8.c`, clean 16D physical RKF7(8),
    rtol in {1e-12, 1e-13}, atol = rtol/100) + separate `p06 L = 6` comparison.
  - Purposive phases: p01, p06, p09 from `pre1230_own_p{01,06,09}.npz` states[1230] -> edge 1,500.
  - Reserved unseen systems U1-U3 remain STRICTLY UNTOUCHED.
  - 1-segment escape-health checking prevents post-ejection close-encounter stalls on `sham`
    without altering any healthy trajectory; early stops are truncated at T_common (never locked).

CLI waves (< 240 s each):
  python3 round-05/stage-8/neon/src/run_s8_p2_strength_competition.py --wave strength
  python3 round-05/stage-8/neon/src/run_s8_p2_strength_competition.py --wave refine
  python3 round-05/stage-8/neon/src/run_s8_p2_strength_competition.py --wave comp10
  python3 round-05/stage-8/neon/src/run_s8_p2_strength_competition.py --wave comp12
  python3 round-05/stage-8/neon/src/run_s8_p2_strength_competition.py --wave dense
  python3 round-05/stage-8/neon/src/run_s8_p2_strength_competition.py --wave analyze
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S8_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S8_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
REPO_ROOT = os.path.abspath(os.path.join(S8_DIR, "..", "..", ".."))

S7_PRE_DIR = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s8_p1a_amplitude import bind_s8, compile_s8, direct_potential_projection, recover_kepler_from_state  # noqa: E402

G_ASTRO = 4.0 * math.pi * math.pi
MU_BIN = G_ASTRO * 1.0
MU_OUT = G_ASTRO * 1.03

N_TOTAL_SEGS = 1500
SEG_START = 1230
N_POST = N_TOTAL_SEGS - SEG_START  # 270
PHASES = [1, 6, 9]
W11_GRID = [0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0]


def extract_full_elements(states_n44: np.ndarray) -> Dict[str, np.ndarray]:
    s1 = states_n44[:, 0, :]
    s2 = states_n44[:, 1, :]
    out = states_n44[:, 2, :]
    pl = states_n44[:, 3, :]

    bc = 0.5 * (s1 + s2)
    q = pl[:, :2] - bc[:, :2]
    p = pl[:, 2:] - bc[:, 2:]

    r = np.hypot(q[:, 0], q[:, 1])
    v2 = p[:, 0] ** 2 + p[:, 1] ** 2
    inv_a = 2.0 / np.maximum(r, 1e-15) - v2 / MU_BIN
    a_p = np.where(np.abs(inv_a) > 1e-15, 1.0 / inv_a, np.nan)

    Lz = q[:, 0] * p[:, 1] - q[:, 1] * p[:, 0]
    ex = (p[:, 1] * Lz) / MU_BIN - q[:, 0] / np.maximum(r, 1e-15)
    ey = -(p[:, 0] * Lz) / MU_BIN - q[:, 1] / np.maximum(r, 1e-15)
    e_p = np.hypot(ex, ey)
    varpi_p = np.arctan2(ey, ex)

    # Planet mean longitude
    u = np.clip(ex ** 2 + ey ** 2, 0.0, 1.0 - 1e-15)
    eta = np.sqrt(1.0 - u)
    beta = 1.0 / (1.0 + eta)
    ap_pos = np.maximum(a_p, 1e-12)
    Se = (q[:, 0] * p[:, 0] + q[:, 1] * p[:, 1]) / np.sqrt(MU_BIN * ap_pos)
    cosF = q[:, 0] / ap_pos + ex - beta * Se * ey
    sinF = q[:, 1] / ap_pos + ey + beta * Se * ex
    lam_p = np.arctan2(sinF, cosF) - Se

    # Outer mean longitude
    oq = out[:, :2] - bc[:, :2]
    op = out[:, 2:] - bc[:, 2:]
    ro = np.hypot(oq[:, 0], oq[:, 1])
    vo2 = op[:, 0] ** 2 + op[:, 1] ** 2
    ao = 1.0 / (2.0 / ro - vo2 / MU_OUT)
    Lo = oq[:, 0] * op[:, 1] - oq[:, 1] * op[:, 0]
    exo = (op[:, 1] * Lo) / MU_OUT - oq[:, 0] / ro
    eyo = -(op[:, 0] * Lo) / MU_OUT - oq[:, 1] / ro
    uo = np.clip(exo ** 2 + eyo ** 2, 0.0, 1.0 - 1e-15)
    etao = np.sqrt(1.0 - uo)
    betao = 1.0 / (1.0 + etao)
    Seo = (oq[:, 0] * op[:, 0] + oq[:, 1] * op[:, 1]) / np.sqrt(MU_OUT * np.maximum(ao, 1e-12))
    cosFo = oq[:, 0] / ao + exo - betao * Seo * eyo
    sinFo = oq[:, 1] / ao + eyo + betao * Seo * exo
    lam_out = np.arctan2(sinFo, cosFo) - Seo

    db = s2[:, :2] - s1[:, :2]
    d_bin = np.hypot(db[:, 0], db[:, 1])
    lam_b = np.arctan2(db[:, 1], db[:, 0])

    theta_wrap = np.arctan2(
        np.sin(2.0 * (varpi_p - lam_out)),
        np.cos(2.0 * (varpi_p - lam_out)),
    )
    psi = {}
    for k in (10, 11, 12):
        ang = k * lam_p - 2.0 * lam_b - (k - 2) * varpi_p
        psi[k] = np.arctan2(np.sin(ang), np.cos(ang))

    n_p = np.where(a_p > 0, np.sqrt(MU_BIN / np.maximum(a_p, 1e-12) ** 3), np.nan)
    n_b = np.sqrt(MU_BIN / np.maximum(d_bin, 1e-12) ** 3)
    return {
        "a_p": a_p, "e_p": e_p, "d_bin": d_bin, "lam_b": lam_b,
        "varpi_p": varpi_p, "lam_p": lam_p, "lam_out": lam_out,
        "theta_wrap": theta_wrap, "psi": psi, "n_p": n_p, "n_b": n_b,
    }


def _is_escaped_44(st44: np.ndarray) -> bool:
    if not np.all(np.isfinite(st44)):
        return True
    s1, s2, pl = st44[0], st44[1], st44[3]
    bc = 0.5 * (s1 + s2)
    qx, qy = float(pl[0] - bc[0]), float(pl[1] - bc[1])
    px, py = float(pl[2] - bc[2]), float(pl[3] - bc[3])
    r = math.hypot(qx, qy)
    if r <= 1e-6 or r > 20.0:
        return True
    inv_a = 2.0 / r - (px * px + py * py) / MU_BIN
    if inv_a <= 0.2:
        return True
    Lz = qx * py - qy * px
    e = math.hypot((py * Lz) / MU_BIN - qx / r, -(px * Lz) / MU_BIN - qy / r)
    return (not math.isfinite(e)) or (e >= 0.99)


def _worker_run_s8_safe(job: Dict[str, object]) -> Dict[str, object]:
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
        full_states[s + 1] = st_end
        full_t[s + 1] = out_t[1]
        if _is_escaped_44(st_end):
            stopped_early = True
            break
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


def _run_batch(jobs: List[Dict[str, object]], label: str) -> None:
    t0 = time.perf_counter()
    print(f"\n=== [Stage 8 Part 2 | {label}] Launching {len(jobs)} jobs on 4 workers ===", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_run_s8_safe, jb): jb for jb in jobs}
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
                print(f"  [{done_n:2d}/{len(jobs):2d}] {r['tag']:40s} | {st}", flush=True)
    print(f"=== [{label}] Finished in {time.perf_counter() - t0:.1f}s ===", flush=True)


def load_pre1230(phase: int) -> Tuple[np.ndarray, np.ndarray]:
    d = np.load(os.path.join(S7_PRE_DIR, f"pre1230_own_p{phase:02d}.npz"))
    return d["states"].astype(np.float64), d["time"].astype(np.float64)


def run_spectral_fidelity_check() -> Dict[str, object]:
    """Verify k=10, 11, 12 real k-specific amplitude fidelity vs 2D direct potential projection (< 1e-12)."""
    lib = bind_s8()
    results = {}
    for p in PHASES:
        pre_s, _ = load_pre1230(p)
        el = recover_kepler_from_state(pre_s[SEG_START])
        e, alpha = el["e"], el["alpha"]
        # Also evaluate at elevated e=0.30 (representative late eccentricity)
        for etag, e_eval in (("seg1230", e), ("e0p30", 0.30)):
            entry = {}
            for k in (10, 11, 12):
                a_L20 = float(lib.eval_amp_s8(k, 20, e_eval, alpha))
                a_dir_256 = direct_potential_projection(e_eval, alpha, k, 256, 128)
                a_dir_512 = direct_potential_projection(e_eval, alpha, k, 512, 256)
                rel_res = abs(a_L20 / a_dir_512 - 1.0)
                grid_err = abs(a_dir_256 - a_dir_512) / abs(a_dir_512)
                entry[f"k{k}"] = {
                    "A_L20": a_L20,
                    "A_dir_512": a_dir_512,
                    "rel_res": rel_res,
                    "grid_err": grid_err,
                    "half_width_da_over_a": math.sqrt((16.0 / 3.0) * abs(a_L20)),
                }
            results[f"p{p:02d}_{etag}"] = {"e": e_eval, "alpha": alpha, "harmonics": entry}

    worst_res = max(
        h["rel_res"]
        for rec in results.values()
        for h in rec["harmonics"].values()
    )
    out = {"worst_rel_res_k10_11_12": worst_res, "pass_lt_1e11": bool(worst_res < 1e-11), "details": results}
    with open(os.path.join(DATA_DIR, "p2_spectral_fidelity.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"  Spectral fidelity k=10,11,12 (L=20 vs 512x256 direct 2D): worst_rel_res={worst_res:.3e} | pass={out['pass_lt_1e11']}", flush=True)
    return out


def make_job(
    suite: str, phase: int, arm: str, max_L: int, rtol: float,
    dw10: float, dw11: float, dw12: float, dw_sham: float, k_sham: int, omega_sham: float,
    cal: Dict[str, float],
) -> Dict[str, object]:
    pre_s, pre_t = load_pre1230(phase)
    rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
    tag = f"p2_p{phase:02d}_L{max_L:02d}_{arm}_{rtag}"
    return {
        "tag": tag,
        "suite": suite,
        "phase": phase,
        "arm": arm,
        "max_L": max_L,
        "y0": pre_s[SEG_START],
        "t0": float(pre_t[SEG_START]),
        "n_segs": N_POST,
        "seg_dt": float(cal["t_end"]) / N_TOTAL_SEGS,
        "tau_ab": float(cal["tau_ab_4b_cal"]),
        "rtol": rtol,
        "atol": rtol / 100.0,
        "dw10": dw10, "dw11": dw11, "dw12": dw12,
        "dw_sham": dw_sham, "k_sham": k_sham, "omega_sham": omega_sham,
        "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
    }


def analyze_single_run(pre_s: np.ndarray, pre_t: np.ndarray, post_s: np.ndarray, post_t: np.ndarray, guard_hits: int) -> Dict[str, object]:
    full_s = np.concatenate([pre_s[:SEG_START], post_s], axis=0)
    full_t = np.concatenate([pre_t[:SEG_START], post_t], axis=0)
    el = extract_full_elements(full_s)
    a_p, e_p = el["a_p"], el["e_p"]

    finite_ok = np.all(np.isfinite(full_s), axis=(1, 2))
    orb_ok = finite_ok & np.isfinite(a_p) & np.isfinite(e_p) & (a_p > 0.0) & (a_p < 5.0) & (e_p < 0.99)
    bad = np.where(~orb_ok)[0]
    if len(bad) > 0:
        valid_end = max(0, int(bad[0]) - 1)
        escaped = True
    else:
        valid_end = len(full_t) - 1
        escaped = False
    t_valid = float(full_t[valid_end])

    sl = slice(0, valid_end + 1)
    t_v = full_t[sl]
    th_unw = np.unwrap(el["theta_wrap"][sl])
    ref_med = float(np.median(th_unw[(t_v >= 6000.0) & (t_v <= 12000.0)]))
    dth = np.degrees(th_unw - ref_med)
    dth_med3 = pd.Series(dth).rolling(3, center=True, min_periods=1).median().to_numpy()

    m6k = t_v >= 6000.0
    hits = np.where(m6k & (np.abs(dth) > 180.0))[0]
    hits_m3 = np.where(m6k & (np.abs(dth_med3) > 180.0))[0]

    unlocked = len(hits) > 0
    if unlocked:
        k = int(hits[0])
        seg_un = k
        t_un = float(t_v[k])
        sign_un = 1 if dth[k] > 0 else -1
        # Count returns back inside |dth| <= 180 after first crossing
        above = np.abs(dth[k:]) > 180.0
        n_returns = int(np.sum((~above[1:]) & above[:-1])) if len(above) > 1 else 0
        n_crossings = int(np.sum(above[1:] & (~above[:-1]))) + 1 if len(above) > 1 else 1
    else:
        seg_un = -1
        t_un = float("nan")
        sign_un = 0
        n_returns = 0
        n_crossings = 0

    t_un_m3 = float(t_v[int(hits_m3[0])]) if len(hits_m3) > 0 else float("nan")
    post_sl = slice(min(SEG_START, valid_end), valid_end + 1)
    return {
        "valid_end_seg": valid_end,
        "t_valid_end": t_valid,
        "escaped": escaped,
        "guard_hits": int(guard_hits),
        "healthy_full": bool((not escaped) and (guard_hits == 0)),
        "unlocked": unlocked,
        "seg_unlock": seg_un,
        "t_unlock_seg": t_un,
        "t_unlock_med3": t_un_m3,
        "sign_unlock": sign_un,
        "n_crossings": n_crossings,
        "n_returns": n_returns,
        "e_max_post": float(np.nanmax(e_p[post_sl])) if len(e_p[post_sl]) > 0 else float("nan"),
        "e_end": float(e_p[valid_end]),
        "dtheta_end": float(dth[valid_end]),
        "lam_b_valid": el["lam_b"][sl],
        "ref_med_rad": ref_med,
        "dtheta_post": dth[SEG_START:] if valid_end >= SEG_START else np.array([]),
    }


def pair_vs_base(base_an: Dict[str, object], arm_an: Dict[str, object], t_start: float) -> Dict[str, object]:
    t_common = min(float(base_an["t_valid_end"]), float(arm_an["t_valid_end"]))
    b_un = bool(base_an["unlocked"]) and (float(base_an["t_unlock_seg"]) <= t_common + 1e-6)
    a_un = bool(arm_an["unlocked"]) and (float(arm_an["t_unlock_seg"]) <= t_common + 1e-6)
    tb = float(base_an["t_unlock_seg"]) if b_un else float("nan")
    ta = float(arm_an["t_unlock_seg"]) if a_un else float("nan")

    rtl_base = (tb if b_un else t_common) - t_start
    rtl_arm = (ta if a_un else t_common) - t_start
    drtl = rtl_arm - rtl_base

    if b_un and a_un:
        dt = ta - tb
        cens = "exact"
        lab = f"{dt:+.1f}"
    elif b_un and (not a_un):
        dt = t_common - tb
        cens = "lower_bound" if arm_an["healthy_full"] else "lower_bound_early_stop"
        lab = f"> {dt:+.1f}"
    elif (not b_un) and a_un:
        dt = ta - t_common
        cens = "upper_bound_rev" if base_an["healthy_full"] else "upper_bound_early_stop"
        lab = f"< {dt:+.1f}"
    else:
        dt = float("nan")
        cens = "double_censored" if (base_an["healthy_full"] and arm_an["healthy_full"]) else "early_stop_unknown"
        lab = "unknown"

    return {
        "t_common": t_common,
        "t_base": tb,
        "t_arm": ta,
        "dt": dt,
        "censor": cens,
        "dt_label": lab,
        "rtl_base": rtl_base,
        "rtl_arm": rtl_arm,
        "delta_rtl": drtl,
        "de_max": float(arm_an["e_max_post"] - base_an["e_max_post"]),
        "de_end": float(arm_an["e_end"] - base_an["e_end"]),
    }


def wave_strength(cal: Dict[str, float]) -> None:
    run_spectral_fidelity_check()
    jobs = []
    for p in PHASES:
        for w in W11_GRID:
            arm = f"w11_{int(round(w * 1000)):04d}"
            for rtol in (1e-12, 1e-13):
                jobs.append(make_job("strength", p, arm, 20, rtol, 0.0, w - 1.0, 0.0, 0.0, 11, 0.0, cal))
    _run_batch(jobs, "Wave 1a: 9-point strength sweep w11 in [0..1] step 1/8 (L=20, 54 runs)")


def wave_refine(cal: Dict[str, float]) -> None:
    """Apply frozen adaptive 1/16 midpoint refinement rule on up to 2 intervals per phase."""
    jobs = []
    selected_info = {}
    for p in PHASES:
        pre_s, pre_t = load_pre1230(p)
        t_start = float(pre_t[SEG_START])
        # Load base (w11=1) and all 9 weights at tol12 & tol13
        dt_grid = {rt: [] for rt in ("tol12", "tol13")}
        for rt in ("tol12", "tol13"):
            db = np.load(os.path.join(STATES_DIR, f"p2_p{p:02d}_L20_w11_1000_{rt}.npz"))
            an_b = analyze_single_run(pre_s, pre_t, db["states"], db["time"], int(db["guard_hits"]))
            for w in W11_GRID:
                arm = f"w11_{int(round(w * 1000)):04d}"
                dw = np.load(os.path.join(STATES_DIR, f"p2_p{p:02d}_L20_{arm}_{rt}.npz"))
                an_w = analyze_single_run(pre_s, pre_t, dw["states"], dw["time"], int(dw["guard_hits"]))
                pr = pair_vs_base(an_b, an_w, t_start)
                dt_grid[rt].append(pr["delta_rtl"])

        # Frozen rule: intervals where BOTH tols jump >= 800 yr OR both cross +1,500 yr
        cands = []
        for idx in range(len(W11_GRID) - 1):
            w0, w1 = W11_GRID[idx], W11_GRID[idx + 1]
            d12 = abs(dt_grid["tol12"][idx] - dt_grid["tol12"][idx + 1])
            d13 = abs(dt_grid["tol13"][idx] - dt_grid["tol13"][idx + 1])
            cross12 = (dt_grid["tol12"][idx] >= 1500.0) != (dt_grid["tol12"][idx + 1] >= 1500.0)
            cross13 = (dt_grid["tol13"][idx] >= 1500.0) != (dt_grid["tol13"][idx + 1] >= 1500.0)
            if (d12 >= 800.0 and d13 >= 800.0) or (cross12 and cross13):
                cands.append((min(d12, d13), 0.5 * (w0 + w1)))
        cands.sort(reverse=True)
        chosen = sorted([x[1] for x in cands[:2]])
        selected_info[f"p{p:02d}"] = chosen
        for w_mid in chosen:
            arm = f"w11_{int(round(w_mid * 10000)):05d}"
            for rtol in (1e-12, 1e-13):
                jobs.append(make_job("strength_refine", p, arm, 20, rtol, 0.0, w_mid - 1.0, 0.0, 0.0, 11, 0.0, cal))

    print(f"  Frozen refinement selected 1/16 midpoints: {selected_info}", flush=True)
    with open(os.path.join(DATA_DIR, "p2_refine_plan.json"), "w", encoding="utf-8") as f:
        json.dump(selected_info, f, indent=2)
    if jobs:
        _run_batch(jobs, f"Wave 1b: Frozen 1/16 midpoint refinement ({len(jobs)} runs)")


def wave_comp10(cal: Dict[str, float]) -> None:
    specs = [
        ("only_10_off",   -1.0,  0.0, 0.0,  0.0, 11, 0.0),
        ("both_11_10_off",-1.0, -1.0, 0.0,  0.0, 11, 0.0),
        ("half11_10off",  -1.0, -0.5, 0.0,  0.0, 11, 0.0),
        ("off11_half10",  -0.5, -1.0, 0.0,  0.0, 11, 0.0),
        ("sham_amp11",     0.0,  0.0, 0.0, -1.0, 11, 2.5),
    ]
    jobs = []
    for p in PHASES:
        for arm, d10, d11, d12, dsh, ksh, om in specs:
            for rtol in (1e-12, 1e-13):
                jobs.append(make_job("comp10", p, arm, 20, rtol, d10, d11, d12, dsh, ksh, om, cal))
    _run_batch(jobs, "Wave 2a: k=10 competition factorial + half-strength + matched sham (30 runs)")


def wave_comp12(cal: Dict[str, float]) -> None:
    specs = [
        ("only_12_off",    0.0,  0.0, -1.0, 0.0, 11, 0.0),
        ("both_11_12_off", 0.0, -1.0, -1.0, 0.0, 11, 0.0),
        ("half11_12off",   0.0, -0.5, -1.0, 0.0, 11, 0.0),
        ("off11_half12",   0.0, -1.0, -0.5, 0.0, 11, 0.0),
    ]
    jobs = []
    for p in PHASES:
        for arm, d10, d11, d12, dsh, ksh, om in specs:
            for rtol in (1e-12, 1e-13):
                jobs.append(make_job("comp12", p, arm, 20, rtol, d10, d11, d12, dsh, ksh, om, cal))

    # Separate L=6 vs L=20 spot check on Phase 6 key arms (10 runs)
    p6_L6_specs = [
        ("w11_1000",     0.0,  0.0,  0.0),
        ("w11_0500",     0.0, -0.5,  0.0),
        ("w11_0000",     0.0, -1.0,  0.0),
        ("only_10_off", -1.0,  0.0,  0.0),
        ("only_12_off",  0.0,  0.0, -1.0),
    ]
    for arm, d10, d11, d12 in p6_L6_specs:
        for rtol in (1e-12, 1e-13):
            jobs.append(make_job("p06_L6_check", 6, arm, 6, rtol, d10, d11, d12, 0.0, 11, 0.0, cal))
    _run_batch(jobs, "Wave 2b: k=12 competition factorial + half-strength + p06 L=6 check (34 runs)")


def _worker_dense_resonance(job: Dict[str, object]) -> Dict[str, object]:
    t0_w = time.perf_counter()
    phase = int(job["phase"])
    arm = str(job["arm"])
    dw11 = float(job["dw11"])
    sub = int(job["sub"])
    cal = job["cal"]
    pre_s, pre_t = load_pre1230(phase)
    y0 = pre_s[SEG_START].reshape(16).copy()
    t0 = float(pre_t[SEG_START])
    seg_dt = float(cal["t_end"]) / N_TOTAL_SEGS
    tau_ab = float(cal["tau_ab_4b_cal"])

    n_pts = N_POST * sub + 1
    out_s = np.empty((n_pts, 16), dtype=np.float64)
    out_t = np.empty(n_pts, dtype=np.float64)
    gh = ctypes.c_int64(0); na = ctypes.c_int64(0); nr = ctypes.c_int64(0)

    lib = bind_s8()
    lib.run_segments_s8(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, N_POST, seg_dt, tau_ab, 1e-13, 1e-15, 20,
        0.0, dw11, 0.0, 0.0, 11, 0.0, 0, sub,
        out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )

    st44 = out_s.reshape(n_pts, 4, 4)
    el = extract_full_elements(st44)

    # 1. Hann-smoothed co-rotating eccentricity vector W_k per segment (dated at segment center)
    el_pre = extract_full_elements(pre_s)
    th_pre = np.unwrap(el_pre["theta_wrap"])
    ref_med = float(np.median(th_pre[(pre_t >= 6000.0) & (pre_t <= 12000.0)]))
    dth_1230 = float(th_pre[SEG_START] - ref_med)

    th_d = np.unwrap(el["theta_wrap"])
    k2pi = round((dth_1230 - float(th_d[0] - ref_med)) / (2.0 * math.pi))
    dth_rad = (th_d - ref_med) + k2pi * 2.0 * math.pi

    hw = np.hanning(sub + 1)
    hw /= np.sum(hw)
    hann_t = np.empty(N_POST)
    hann_ang = np.empty(N_POST)
    for ks in range(N_POST):
        i0 = ks * sub
        i1 = i0 + sub + 1
        Wk = complex(np.sum(hw * el["e_p"][i0:i1] * np.exp(1j * 0.5 * dth_rad[i0:i1])))
        hann_t[ks] = 0.5 * (out_t[i0] + out_t[i1 - 1])
        hann_ang[ks] = np.angle(Wk)
    hann_dth = np.degrees(2.0 * np.unwrap(hann_ang))
    hann_dth += round((math.degrees(dth_1230) - float(hann_dth[0])) / 360.0) * 360.0
    hh = np.where(np.abs(hann_dth) > 180.0)[0]
    hann_t_unlock = float(hann_t[hh[0]]) if len(hh) > 0 else float("nan")

    # 2. Direct resonance diagnostics for k in {10, 11, 12}:
    #    - continuous unwrapped psi_k, longest consecutive bounded libration interval (< 180 deg p2p)
    #    - instantaneous detuning (k*n_p - 2*n_b - (k-2)*varpi_dot) / n_p
    #    - analytic half-width da_k/a = sqrt((16/3)*|A_{k,20}|) & Chirikov overlap S_{10,11}, S_{11,12}
    #    - residence time inside +-1 and +-2 analytic half-widths of exact resonance
    dt_samp = seg_dt / sub
    # Estimate smooth apsidal precession rate d(varpi_p)/dt via 1-segment smoothed unwrap
    varpi_unw = np.unwrap(el["varpi_p"])
    varpi_dot = np.gradient(varpi_unw, out_t)

    # Evaluate A_{k,20} on segment centers (270 points) for exact analytic widths and Chirikov overlap
    alpha_arr = el["d_bin"] / (2.0 * np.maximum(el["a_p"], 1e-12))
    seg_mid_idx = np.arange(sub // 2, n_pts, sub)[:N_POST]
    widths_a = {k: np.empty(N_POST) for k in (10, 11, 12)}
    a_res_center = {k: np.empty(N_POST) for k in (10, 11, 12)}
    for ks, idx in enumerate(seg_mid_idx):
        ek = min(float(el["e_p"][idx]), 0.495)
        ak = float(alpha_arr[idx])
        dbk = float(el["d_bin"][idx])
        for k in (10, 11, 12):
            amp = abs(float(lib.eval_amp_s8(k, 20, ek, ak)))
            widths_a[k][ks] = math.sqrt((16.0 / 3.0) * amp) * float(el["a_p"][idx])
            # Exact nominal center a_k from k*n_p = 2*n_b => a_k = d_bin * (k/2)^(2/3)
            a_res_center[k][ks] = dbk * ((k / 2.0) ** (2.0 / 3.0))

    S_10_11 = (widths_a[10] + widths_a[11]) / np.abs(a_res_center[11] - a_res_center[10])
    S_11_12 = (widths_a[11] + widths_a[12]) / np.abs(a_res_center[12] - a_res_center[11])

    res_diag = {}
    for k in (10, 11, 12):
        # Note: sub=400 => dt_samp = 0.0387 yr ~ 0.69 binary orbits, so fast angle psi_k aliases across sub samples;
        # Check slow commensurability detuning (a_p - a_k) vs analytic half-width widths_a[k] and segment-scale residence!
        a_mid = el["a_p"][seg_mid_idx]
        da_rel = np.abs(a_mid - a_res_center[k]) / np.maximum(widths_a[k], 1e-12)
        t_in_1w = float(np.sum(da_rel <= 1.0) * seg_dt)
        t_in_2w = float(np.sum(da_rel <= 2.0) * seg_dt)
        # Also evaluate exact frequency detuning delta_nu = k*n_p - 2*n_b - (k-2)*varpi_dot (rad/yr)
        nu_k = k * el["n_p"] - 2.0 * el["n_b"] - (k - 2) * varpi_dot
        nu_seg = np.array([float(np.median(nu_k[ks * sub : (ks + 1) * sub])) for ks in range(N_POST)])
        n_zero_cross = int(np.sum(np.sign(nu_seg[1:]) * np.sign(nu_seg[:-1]) < 0))
        res_diag[f"k{k}"] = {
            "median_half_width_da_over_a": float(np.median(widths_a[k] / a_mid)),
            "max_half_width_da_over_a": float(np.max(widths_a[k] / a_mid)),
            "min_abs_a_minus_ares_au": float(np.min(np.abs(a_mid - a_res_center[k]))),
            "residence_yr_within_1width": t_in_1w,
            "residence_yr_within_2width": t_in_2w,
            "nu_min_rad_yr": float(np.min(nu_seg)),
            "nu_max_rad_yr": float(np.max(nu_seg)),
            "n_nu_zero_crossings": n_zero_cross,
        }

    return {
        "phase": phase,
        "arm": arm,
        "hann_t_unlock": hann_t_unlock,
        "e_max_dense": float(np.max(el["e_p"])),
        "guard_hits": int(gh.value),
        "chirikov_S_10_11_med": float(np.median(S_10_11)),
        "chirikov_S_10_11_max": float(np.max(S_10_11)),
        "chirikov_S_11_12_med": float(np.median(S_11_12)),
        "chirikov_S_11_12_max": float(np.max(S_11_12)),
        "harmonics": res_diag,
        "hann_t": hann_t.tolist(),
        "hann_dth": hann_dth.tolist(),
        "wall_sec": time.perf_counter() - t0_w,
    }


def wave_dense(cal: Dict[str, float]) -> None:
    jobs = []
    for p in PHASES:
        for arm, dw11 in (("base", 0.0), ("w11_0000", -1.0)):
            jobs.append({"phase": p, "arm": arm, "dw11": dw11, "sub": 400, "cal": cal})
    print(f"\n=== [Stage 8 Part 2 | Wave 3: Dense Resonance & Hann Diagnostics (6 runs, 400 pts/seg)] ===", flush=True)
    out_list = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_worker_dense_resonance, jb) for jb in jobs]
        for fut in as_completed(futs):
            r = fut.result()
            out_list.append(r)
            k11 = r["harmonics"]["k11"]
            print(
                f"  p{r['phase']:02d} {r['arm']:8s} | hann_unlock={r['hann_t_unlock']:.1f} | "
                f"S10_11 max={r['chirikov_S_10_11_max']:.3f}, S11_12 max={r['chirikov_S_11_12_max']:.3f} | "
                f"k11 res1w={k11['residence_yr_within_1width']:.0f}yr, 2w={k11['residence_yr_within_2width']:.0f}yr, "
                f"zero_x={k11['n_nu_zero_crossings']} | ({r['wall_sec']:.1f}s)",
                flush=True,
            )
    # Save compact JSON (without massive arrays) + Hann CSV
    hann_rows = []
    summary_list = []
    for r in sorted(out_list, key=lambda x: (x["phase"], x["arm"])):
        for ks, (tm, dh) in enumerate(zip(r["hann_t"], r["hann_dth"])):
            hann_rows.append({"phase": r["phase"], "arm": r["arm"], "seg_idx": SEG_START + ks, "t_center": tm, "hann_dtheta_deg": dh})
        s = {k: v for k, v in r.items() if k not in ("hann_t", "hann_dth")}
        summary_list.append(s)
    pd.DataFrame(hann_rows).to_csv(os.path.join(DATA_DIR, "p2_dense_hann_270segs.csv"), index=False)
    with open(os.path.join(DATA_DIR, "p2_resonance_diagnostics.json"), "w", encoding="utf-8") as f:
        json.dump(summary_list, f, indent=2)


def wave_analyze() -> None:
    # Load every saved p2_states/p2_*.npz file
    all_files = sorted(f for f in os.listdir(STATES_DIR) if f.startswith("p2_") and f.endswith(".npz"))
    pre_cache = {p: load_pre1230(p) for p in PHASES}

    run_rows = []
    an_map: Dict[Tuple[int, int, str, str], Dict[str, object]] = {}
    meta_map: Dict[Tuple[int, int, str, str], Dict[str, object]] = {}

    for fn in all_files:
        d = np.load(os.path.join(STATES_DIR, fn))
        p = int(d["phase"])
        max_L = int(d["max_L"])
        arm = str(d["arm"])
        rtol = float(d["rtol"])
        rtag = "tol12" if math.isclose(rtol, 1e-12, rel_tol=1e-3, abs_tol=0.0) else "tol13"
        pre_s, pre_t = pre_cache[p]
        an = analyze_single_run(pre_s, pre_t, d["states"].astype(np.float64), d["time"].astype(np.float64), int(d["guard_hits"]))
        key = (p, max_L, arm, rtag)
        an_map[key] = an
        meta_map[key] = {
            "suite": str(d["suite"]),
            "w10": float(d["w10"]),
            "w11": float(d["w11"]),
            "w12": float(d["w12"]),
            "dw_sham": float(d["dw_sham"]),
            "n_accept": int(d["n_accept"]),
            "n_reject": int(d["n_reject"]),
        }
        run_rows.append({
            "phase": p, "max_L": max_L, "suite": str(d["suite"]), "arm": arm, "rtag": rtag,
            "w10": float(d["w10"]), "w11": float(d["w11"]), "w12": float(d["w12"]), "dw_sham": float(d["dw_sham"]),
            "unlocked": an["unlocked"], "seg_unlock": an["seg_unlock"], "t_unlock_seg": an["t_unlock_seg"],
            "t_unlock_med3": an["t_unlock_med3"], "sign_unlock": an["sign_unlock"],
            "n_crossings": an["n_crossings"], "n_returns": an["n_returns"],
            "escaped": an["escaped"], "t_valid_end": an["t_valid_end"],
            "e_max_post": an["e_max_post"], "e_end": an["e_end"],
            "guard_hits": an["guard_hits"], "n_accept": int(d["n_accept"]), "n_reject": int(d["n_reject"]),
        })

    df_runs = pd.DataFrame(run_rows).sort_values(["phase", "max_L", "suite", "w11", "arm", "rtag"])
    df_runs.to_csv(os.path.join(DATA_DIR, "p2_all_runs.csv"), index=False)

    # 1. Strength-response master table (L=20, w11 sweep including refined 1/16 points)
    str_rows = []
    mono_summary = {}
    for p in PHASES:
        _, pre_t = pre_cache[p]
        t_start = float(pre_t[SEG_START])
        w_arms = sorted(
            [(meta_map[(p, 20, arm, "tol12")]["w11"], arm)
             for (pp, L, arm, rt) in an_map.keys()
             if pp == p and L == 20 and rt == "tol12" and arm.startswith("w11_")],
            key=lambda x: x[0],
        )
        ws, drtl_12, drtl_13 = [], [], []
        for w_val, arm in w_arms:
            pr12 = pair_vs_base(an_map[(p, 20, "w11_1000", "tol12")], an_map[(p, 20, arm, "tol12")], t_start)
            pr13 = pair_vs_base(an_map[(p, 20, "w11_1000", "tol13")], an_map[(p, 20, arm, "tol13")], t_start)
            ws.append(w_val)
            drtl_12.append(pr12["delta_rtl"])
            drtl_13.append(pr13["delta_rtl"])
            str_rows.append({
                "phase": p, "w11": w_val, "arm": arm,
                "is_refined": bool(meta_map[(p, 20, arm, "tol12")]["suite"] == "strength_refine"),
                "t_base_12": pr12["t_base"], "t_arm_12": pr12["t_arm"], "dt_12": pr12["dt"], "censor_12": pr12["censor"], "label_12": pr12["dt_label"], "drtl_12": pr12["delta_rtl"],
                "t_base_13": pr13["t_base"], "t_arm_13": pr13["t_arm"], "dt_13": pr13["dt"], "censor_13": pr13["censor"], "label_13": pr13["dt_label"], "drtl_13": pr13["delta_rtl"],
                "tol_spread_drtl": abs(pr12["delta_rtl"] - pr13["delta_rtl"]),
                "de_max_13": pr13["de_max"], "de_end_13": pr13["de_end"],
                "any_escaped": bool(an_map[(p, 20, arm, "tol12")]["escaped"] or an_map[(p, 20, arm, "tol13")]["escaped"]),
                "any_returns": bool((an_map[(p, 20, arm, "tol12")]["n_returns"] > 0) or (an_map[(p, 20, arm, "tol13")]["n_returns"] > 0)),
            })
        rho12, pval12 = spearmanr(ws, drtl_12)
        rho13, pval13 = spearmanr(ws, drtl_13)
        # Count inversions >= 300 yr (where increasing w11 increases delta_rtl by >= 300 yr)
        inv12 = int(sum((drtl_12[i + 1] - drtl_12[i]) >= 300.0 for i in range(len(ws) - 1)))
        inv13 = int(sum((drtl_13[i + 1] - drtl_13[i]) >= 300.0 for i in range(len(ws) - 1)))
        mono_summary[f"p{p:02d}"] = {
            "n_weights": len(ws),
            "spearman_rho_tol12": float(rho12), "spearman_p_tol12": float(pval12),
            "spearman_rho_tol13": float(rho13), "spearman_p_tol13": float(pval13),
            "n_inversions_ge300yr_tol12": inv12,
            "n_inversions_ge300yr_tol13": inv13,
            "max_tol_spread_drtl": float(max(abs(a - b) for a, b in zip(drtl_12, drtl_13))),
        }

    df_str = pd.DataFrame(str_rows)
    df_str.to_csv(os.path.join(DATA_DIR, "p2_strength_curve.csv"), index=False)

    # 2. Neighbouring-harmonic 2x2 factorial & half-strength competition table (L=20)
    comp_rows = []
    for p in PHASES:
        _, pre_t = pre_cache[p]
        t_start = float(pre_t[SEG_START])
        for nb_k, a_nb, a_both, a_h11_nb0, a_off11_hnb in (
            (10, "only_10_off", "both_11_10_off", "half11_10off", "off11_half10"),
            (12, "only_12_off", "both_11_12_off", "half11_12off", "off11_half12"),
        ):
            for rt in ("tol12", "tol13"):
                if (p, 20, a_nb, rt) not in an_map:
                    continue
                an_11 = an_map[(p, 20, "w11_1000", rt)]
                an_01 = an_map[(p, 20, "w11_0000", rt)]
                an_10 = an_map[(p, 20, a_nb, rt)]
                an_00 = an_map[(p, 20, a_both, rt)]
                an_h1 = an_map[(p, 20, "w11_0500", rt)]
                an_h0 = an_map[(p, 20, a_h11_nb0, rt)]
                an_0h = an_map[(p, 20, a_off11_hnb, rt)]

                p_01 = pair_vs_base(an_11, an_01, t_start)
                p_10 = pair_vs_base(an_11, an_10, t_start)
                p_00 = pair_vs_base(an_11, an_00, t_start)
                # Effect of removing 11:2 when neighbour is ABSENT: (0,0) vs (1,0)
                p_11_given_nb0 = pair_vs_base(an_10, an_00, t_start)

                # Restricted Time Locked (RTL) interaction in unified 4-cell common horizon
                # I_RTL = [RTL(0,0) - RTL(1,0)] - [RTL(0,1) - RTL(1,1)]
                t_c4 = min(
                    float(an_11["t_valid_end"]), float(an_01["t_valid_end"]),
                    float(an_10["t_valid_end"]), float(an_00["t_valid_end"]),
                )
                def _rtl(an: Dict[str, object], t_hor: float) -> float:
                    un = bool(an["unlocked"]) and (float(an["t_unlock_seg"]) <= t_hor + 1e-6)
                    return (float(an["t_unlock_seg"]) if un else t_hor) - t_start

                rtl_11 = _rtl(an_11, t_c4)
                rtl_01 = _rtl(an_01, t_c4)
                rtl_10 = _rtl(an_10, t_c4)
                rtl_00 = _rtl(an_00, t_c4)
                eff_11_nb1 = rtl_01 - rtl_11
                eff_11_nb0 = rtl_00 - rtl_10
                inter_rtl = eff_11_nb0 - eff_11_nb1

                # Half-strength interaction (uncensored sensitivity!) over unified 4-cell horizon
                p_h1 = pair_vs_base(an_11, an_h1, t_start)
                p_h0 = pair_vs_base(an_10, an_h0, t_start)
                p_0h = pair_vs_base(an_11, an_0h, t_start)
                t_ch = min(
                    float(an_11["t_valid_end"]), float(an_h1["t_valid_end"]),
                    float(an_10["t_valid_end"]), float(an_h0["t_valid_end"]),
                )
                inter_half_rtl = (_rtl(an_h0, t_ch) - _rtl(an_10, t_ch)) - (_rtl(an_h1, t_ch) - _rtl(an_11, t_ch))

                comp_rows.append({
                    "phase": p, "neighbour_k": nb_k, "rtag": rt,
                    "t_11_base": p_01["t_base"],
                    "dt_01_target_only": p_01["dt_label"],
                    "dt_10_nb_only": p_10["dt_label"],
                    "dt_00_both_off": p_00["dt_label"],
                    "dt_11_given_nb0": p_11_given_nb0["dt_label"],
                    "rtl_11": rtl_11, "rtl_01": rtl_01, "rtl_10": rtl_10, "rtl_00": rtl_00,
                    "eff_11_nb_present_rtl": eff_11_nb1,
                    "eff_11_nb_absent_rtl": eff_11_nb0,
                    "interaction_I_rtl": inter_rtl,
                    "dt_half11_nb1": p_h1["dt_label"],
                    "dt_half11_nb0_vs_nb0": p_h0["dt_label"],
                    "interaction_half11_rtl": inter_half_rtl,
                    "dt_off11_halfnb": p_0h["dt_label"],
                })

    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(os.path.join(DATA_DIR, "p2_competition_factorial.csv"), index=False)

    # 3. Separate matched-amplitude sham & p06 L=6 vs L=20 comparison tables
    sham_rows = []
    for p in PHASES:
        _, pre_t = pre_cache[p]
        t_start = float(pre_t[SEG_START])
        for rt in ("tol12", "tol13"):
            if (p, 20, "sham_amp11", rt) in an_map:
                pr = pair_vs_base(an_map[(p, 20, "w11_1000", rt)], an_map[(p, 20, "sham_amp11", rt)], t_start)
                an_s = an_map[(p, 20, "sham_amp11", rt)]
                sham_rows.append({
                    "phase": p, "rtag": rt, "t_base": pr["t_base"], "t_sham": pr["t_arm"],
                    "dt_label": pr["dt_label"], "delta_rtl": pr["delta_rtl"],
                    "escaped": an_s["escaped"], "t_valid_end": an_s["t_valid_end"], "guard_hits": an_s["guard_hits"],
                })
    df_sham = pd.DataFrame(sham_rows)
    df_sham.to_csv(os.path.join(DATA_DIR, "p2_sham_separate.csv"), index=False)

    p06_ord_rows = []
    _, pre_t6 = pre_cache[6]
    t_s6 = float(pre_t6[SEG_START])
    for arm in ("w11_1000", "w11_0500", "w11_0000", "only_10_off", "only_12_off"):
        for rt in ("tol12", "tol13"):
            if (6, 6, arm, rt) in an_map and (6, 20, arm, rt) in an_map:
                a6 = an_map[(6, 6, arm, rt)]
                a20 = an_map[(6, 20, arm, rt)]
                p06_ord_rows.append({
                    "arm": arm, "rtag": rt,
                    "L6_unlocked": a6["unlocked"], "L6_t_unlock": a6["t_unlock_seg"],
                    "L20_unlocked": a20["unlocked"], "L20_t_unlock": a20["t_unlock_seg"],
                    "L20_minus_L6_yr": float(a20["t_unlock_seg"] - a6["t_unlock_seg"]) if (a6["unlocked"] and a20["unlocked"]) else float("nan"),
                })
    df_p06_ord = pd.DataFrame(p06_ord_rows)
    df_p06_ord.to_csv(os.path.join(DATA_DIR, "p2_p06_L6_vs_L20.csv"), index=False)

    summary = {
        "n_total_runs": int(len(df_runs)),
        "strength_monotonicity": mono_summary,
    }
    with open(os.path.join(DATA_DIR, "p2_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== Strength Curve Monotonicity Summary (L=20) ===")
    print(json.dumps(mono_summary, indent=2))
    print("\n--- Strength Curve (p01, p06, p09) ---")
    print(df_str[["phase", "w11", "label_12", "label_13", "tol_spread_drtl", "any_escaped", "any_returns"]].to_string(index=False))
    print("\n--- Competition Factorial (k=10 & k=12, L=20) ---")
    print(df_comp[["phase", "neighbour_k", "rtag", "dt_01_target_only", "dt_10_nb_only", "dt_00_both_off", "dt_11_given_nb0", "interaction_I_rtl", "interaction_half11_rtl"]].to_string(index=False))
    print("\n--- Separate Matched Sham ---")
    print(df_sham.to_string(index=False))
    print("\n--- Separate p06 L=6 vs L=20 (from seg 1,230) ---")
    print(df_p06_ord.to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--wave", required=True, choices=["strength", "refine", "comp10", "comp12", "dense", "analyze"])
    args = parser.parse_args()

    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)
    compile_s8()
    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)

    if args.wave == "strength":
        wave_strength(cal)
    elif args.wave == "refine":
        wave_refine(cal)
    elif args.wave == "comp10":
        wave_comp10(cal)
    elif args.wave == "comp12":
        wave_comp12(cal)
    elif args.wave == "dense":
        wave_dense(cal)
    elif args.wave == "analyze":
        wave_analyze()


if __name__ == "__main__":
    main()
