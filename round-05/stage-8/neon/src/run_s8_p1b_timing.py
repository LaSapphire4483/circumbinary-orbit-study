"""
Round 05 Stage 8 (Part 1B, Neon Independent) — Matched-Order Timing Replication on Phase 6 (seg 1,451 -> 1,467).

Implements frozen `preregistration_p1_1a1b §3`:
  1. Restarts from `late_own_p06_w0_tol13.npz` `states[221]` (global edge 1,451, t = 22,485.92 yr),
     joining `pre1230_own_p06.npz[:1230]` + `late_own_p06_w0_tol13.npz[:221]` (each join counted once!),
     with immediate full [11:2](2) removal (dw11 = -1.0, no ramp) through global edge 1,467 (16 segments).
  2. At fixed integrator, driver, and start, varies ONLY spatial order L in {6, 8, 10, 20}:
       - Adaptive 16D RKF7(8) at rtol in {1e-12, 1e-13} (atol = rtol/100);
       - Fixed-step RK8 common massive-body driver at 32,000, 64,000, 128,000 steps/segment for all L,
         plus 256,000 steps/segment for L in {6, 8, 20}.
  3. Dense 1,600 samples/segment output (25,600 samples) for Hann-weighted co-rotating eccentricity
     vector W_k dated at segment centers, checking sign, persistence, and returns.
  4. Audits massive-body (S1, S2, Outer) trajectory differences across orders, eccentricity peaks,
     domain/guard hits, step counts, and convergence.
  5. Separate sensitivity restart from `states[223]` (global edge 1,453) for L in {6, 20} (adaptive + fixed),
     reported strictly separately without replacing the primary seg-1,451 replication.

Outputs:
  data/p1b_orders_timing.csv
  data/p1b_hann_centers.csv
  data/p1b_massive_body_diffs.csv
  data/p1b_sensitivity_1453.csv
  data/p1b_summary.json
  data/p1b_states/*.npz
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S8_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S8_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1b_states")
REPO_ROOT = os.path.abspath(os.path.join(S8_DIR, "..", "..", ".."))

PRE_P06_NPZ = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states", "pre1230_own_p06.npz")
LATE_P06_NPZ = os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states", "late_own_p06_w0_tol13.npz")
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s8_p1a_amplitude import bind_s8, compile_s8  # noqa: E402

G_ASTRO = 4.0 * math.pi * math.pi
MU_BIN = G_ASTRO * 1.0
MU_OUT = G_ASTRO * 1.03

ORDERS = [6, 8, 10, 20]
SUB_DENSE = 1600


def extract_elements_4body(states_n44: np.ndarray) -> Dict[str, np.ndarray]:
    s1 = states_n44[:, 0, :]
    s2 = states_n44[:, 1, :]
    out = states_n44[:, 2, :]
    pl = states_n44[:, 3, :]

    bc = 0.5 * (s1 + s2)
    q = pl[:, :2] - bc[:, :2]
    p = pl[:, 2:] - bc[:, 2:]

    r = np.hypot(q[:, 0], q[:, 1])
    v2 = p[:, 0] ** 2 + p[:, 1] ** 2
    a_p = 1.0 / (2.0 / r - v2 / MU_BIN)
    Lz = q[:, 0] * p[:, 1] - q[:, 1] * p[:, 0]
    ex = (p[:, 1] * Lz) / MU_BIN - q[:, 0] / r
    ey = -(p[:, 0] * Lz) / MU_BIN - q[:, 1] / r
    e_p = np.hypot(ex, ey)
    varpi_p = np.arctan2(ey, ex)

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

    theta_wrap = np.arctan2(
        np.sin(2.0 * (varpi_p - lam_out)),
        np.cos(2.0 * (varpi_p - lam_out)),
    )
    return {"a_p": a_p, "e_p": e_p, "theta_wrap": theta_wrap}


def _worker_run_p1b(job: Dict[str, object]) -> Dict[str, object]:
    t0_wall = time.perf_counter()
    y0 = np.asarray(job["y0"], dtype=np.float64).reshape(16)
    t0 = float(job["t0"])
    n_segs = int(job["n_segs"])
    seg_dt = float(job["seg_dt"])
    tau_ab = float(job["tau_ab"])
    rtol = float(job["rtol"])
    atol = float(job["atol"])
    max_L = int(job["max_L"])
    fixed_steps_seg = int(job["fixed_steps_seg"])
    sub_per_seg = int(job["sub_per_seg"])

    n_pts = n_segs * sub_per_seg + 1
    out_states = np.empty((n_pts, 16), dtype=np.float64)
    out_t = np.empty(n_pts, dtype=np.float64)
    gh = ctypes.c_int64(0)
    na = ctypes.c_int64(0)
    nr = ctypes.c_int64(0)

    lib = bind_s8()
    lib.run_segments_s8(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, n_segs, seg_dt, tau_ab,
        rtol, atol, max_L,
        0.0, -1.0, 0.0, 0.0, 11, 0.0,
        fixed_steps_seg, sub_per_seg,
        out_states.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )

    states_44 = out_states.reshape(n_pts, 4, 4)
    b_states = states_44[::sub_per_seg]
    b_t = out_t[::sub_per_seg]

    # Save boundary states (+ compact dense metrics if sub_per_seg > 1)
    out_npz = str(job["out_npz"])
    save_kwargs = dict(
        states=b_states,
        time=b_t,
        tag=str(job["tag"]),
        max_L=max_L,
        scheme=str(job["scheme"]),
        res_label=str(job["res_label"]),
        start_seg=int(job["start_seg"]),
        rtol=rtol,
        fixed_steps_seg=fixed_steps_seg,
        sub_per_seg=sub_per_seg,
        guard_hits=int(gh.value),
        n_accept=int(na.value),
        n_reject=int(nr.value),
    )

    dense_info = None
    if sub_per_seg > 1:
        el_d = extract_elements_4body(states_44)
        save_kwargs["dense_e_min"] = float(np.min(el_d["e_p"]))
        save_kwargs["dense_e_max"] = float(np.max(el_d["e_p"]))
        save_kwargs["dense_a_min"] = float(np.min(el_d["a_p"]))
        save_kwargs["dense_a_max"] = float(np.max(el_d["a_p"]))
        dense_info = {
            "t": out_t,
            "theta_wrap": el_d["theta_wrap"],
            "e_p": el_d["e_p"],
            "a_p": el_d["a_p"],
        }

    np.savez_compressed(out_npz, **save_kwargs)
    return {
        "tag": str(job["tag"]),
        "max_L": max_L,
        "scheme": str(job["scheme"]),
        "res_label": str(job["res_label"]),
        "start_seg": int(job["start_seg"]),
        "b_states": b_states,
        "b_t": b_t,
        "dense_info": dense_info,
        "guard_hits": int(gh.value),
        "n_accept": int(na.value),
        "n_reject": int(nr.value),
        "wall_sec": time.perf_counter() - t0_wall,
    }


def main() -> None:
    t0_all = time.perf_counter()
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(STATES_DIR, exist_ok=True)

    comp = compile_s8()
    print(f"=== [Stage 8 Part 1B] Compiled canonical_s8.c | stderr='{comp['stderr']}' ===", flush=True)

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    t_end_full = float(cal["t_end"])
    tau_ab = float(cal["tau_ab_4b_cal"])
    seg_dt = t_end_full / 1500.0

    pre = np.load(PRE_P06_NPZ)
    late = np.load(LATE_P06_NPZ)

    # Exact history join up to global seg 1,451 (local 221): each join counted ONCE!
    # pre["states"] has 0..1230 (len 1231), late["states"] has 1230..1500 (len 271)
    assert np.array_equal(pre["states"][1230], late["states"][0]), "Join 1230 mismatch!"
    hist_to_1451_s = np.concatenate([pre["states"][:1230], late["states"][:221]], axis=0).astype(np.float64)
    hist_to_1451_t = np.concatenate([pre["time"][:1230], late["time"][:221]], axis=0).astype(np.float64)
    assert len(hist_to_1451_t) == 1451

    hist_to_1453_s = np.concatenate([pre["states"][:1230], late["states"][:223]], axis=0).astype(np.float64)
    hist_to_1453_t = np.concatenate([pre["time"][:1230], late["time"][:223]], axis=0).astype(np.float64)

    # Compute exact 6,000-12,000 yr reference median on the shared prehistory
    el_pre = extract_elements_4body(hist_to_1451_s)
    th_pre_unw = np.unwrap(el_pre["theta_wrap"])
    mask_ref = (hist_to_1451_t >= 6000.0) & (hist_to_1451_t <= 12000.0)
    ref_med = float(np.median(th_pre_unw[mask_ref]))

    y_1451 = late["states"][221].astype(np.float64)
    t_1451 = float(late["time"][221])
    y_1453 = late["states"][223].astype(np.float64)
    t_1453 = float(late["time"][223])

    # Build primary seg-1,451 -> 1,467 (16 segments) job grid
    jobs: List[Dict[str, object]] = []
    for L in ORDERS:
        # 1. Adaptive RKF7(8) at tol12 & tol13 (with 1,600 samples/seg for Hann!)
        for rtol, rlab in ((1e-12, "tol12"), (1e-13, "tol13")):
            tag = f"p1b_s1451_L{L:02d}_adapt_{rlab}"
            jobs.append({
                "tag": tag, "max_L": L, "scheme": "adaptive_rkf78", "res_label": rlab,
                "start_seg": 1451, "y0": y_1451, "t0": t_1451, "n_segs": 16,
                "seg_dt": seg_dt, "tau_ab": tau_ab, "rtol": rtol, "atol": rtol / 100.0,
                "fixed_steps_seg": 0, "sub_per_seg": SUB_DENSE,
                "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
            })
        # 2. Fixed-step RK8 common massive-body driver: 32k, 64k, 128k (plus 256k for L=6,8,20)
        step_list = [32000, 64000, 128000, 256000] if L in (6, 8, 20) else [32000, 64000, 128000]
        for nst in step_list:
            # Use 1,600 samples/seg on 64k (exact divisor: 64000 / 1600 = 40 steps/sample!) for Hann check too
            sub_n = SUB_DENSE if nst == 64000 else 1
            tag = f"p1b_s1451_L{L:02d}_fix_{nst}"
            jobs.append({
                "tag": tag, "max_L": L, "scheme": "fixed_rk8_common", "res_label": f"n{nst}",
                "start_seg": 1451, "y0": y_1451, "t0": t_1451, "n_segs": 16,
                "seg_dt": seg_dt, "tau_ab": tau_ab, "rtol": 1e-13, "atol": 1e-15,
                "fixed_steps_seg": nst, "sub_per_seg": sub_n,
                "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
            })

    # 3. Separate sensitivity restart from global seg 1,453 -> 1,467 (14 segments) for L=6 and L=20
    for L in (6, 20):
        for rtol, rlab in ((1e-12, "tol12"), (1e-13, "tol13")):
            tag = f"p1b_s1453_L{L:02d}_adapt_{rlab}"
            jobs.append({
                "tag": tag, "max_L": L, "scheme": "adaptive_rkf78", "res_label": rlab,
                "start_seg": 1453, "y0": y_1453, "t0": t_1453, "n_segs": 14,
                "seg_dt": seg_dt, "tau_ab": tau_ab, "rtol": rtol, "atol": rtol / 100.0,
                "fixed_steps_seg": 0, "sub_per_seg": 1,
                "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
            })
        for nst in (64000, 128000):
            tag = f"p1b_s1453_L{L:02d}_fix_{nst}"
            jobs.append({
                "tag": tag, "max_L": L, "scheme": "fixed_rk8_common", "res_label": f"n{nst}",
                "start_seg": 1453, "y0": y_1453, "t0": t_1453, "n_segs": 14,
                "seg_dt": seg_dt, "tau_ab": tau_ab, "rtol": 1e-13, "atol": 1e-15,
                "fixed_steps_seg": nst, "sub_per_seg": 1,
                "out_npz": os.path.join(STATES_DIR, f"{tag}.npz"),
            })

    print(f"--- Launching {len(jobs)} Part 1B trajectories on 4 workers ---", flush=True)
    res_map: Dict[str, Dict[str, object]] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(_worker_run_p1b, jb): jb["tag"] for jb in jobs}
        for fut in as_completed(futs):
            r = fut.result()
            res_map[r["tag"]] = r
            print(
                f"  done {r['tag']:30s} | gh={r['guard_hits']} acc={r['n_accept']} rej={r['n_reject']} | {r['wall_sec']:.1f}s",
                flush=True,
            )

    # Analyze all runs (segment-boundary unlock + Hann center crossing + persistence/returns)
    timing_rows = []
    sens_rows = []
    hann_rows = []
    hann_w = np.hanning(SUB_DENSE + 1)
    hann_w = hann_w / np.sum(hann_w)

    for jb in jobs:
        tag = str(jb["tag"])
        r = res_map[tag]
        start_seg = int(r["start_seg"])
        pre_s = hist_to_1451_s if start_seg == 1451 else hist_to_1453_s
        pre_t = hist_to_1451_t if start_seg == 1451 else hist_to_1453_t

        full_s = np.concatenate([pre_s, r["b_states"]], axis=0)
        full_t = np.concatenate([pre_t, r["b_t"]], axis=0)
        el_full = extract_elements_4body(full_s)
        th_unw = np.unwrap(el_full["theta_wrap"])
        dth_deg = np.degrees(th_unw - ref_med)

        # Check crossings after t = 6,000 yr
        mask_6k = full_t >= 6000.0
        hits = np.where(mask_6k & (np.abs(dth_deg) > 180.0))[0]
        unlocked = len(hits) > 0
        seg_un = int(hits[0]) if unlocked else -1
        t_un = float(full_t[seg_un]) if unlocked else float("nan")
        sign_un = (1 if dth_deg[seg_un] > 0 else -1) if unlocked else 0

        # Persistence & returns after first crossing within [start_seg..1467]
        if unlocked:
            post_hit = np.abs(dth_deg[seg_un:]) > 180.0
            n_segs_above = int(np.sum(post_hit))
            any_return = bool(not np.all(post_hit))
        else:
            n_segs_above = 0
            any_return = False

        # Hann-weighted co-rotating eccentricity vector W_k dated at segment centers (when dense)
        hann_seg_cross = -1
        hann_t_cross_center = float("nan")
        hann_sign = 0
        hann_returns = False
        e_max_win = float(np.max(el_full["e_p"][start_seg:]))
        e_end_win = float(el_full["e_p"][-1])

        if r["dense_info"] is not None:
            di = r["dense_info"]
            e_max_win = float(np.max(di["e_p"]))
            th_d = np.unwrap(di["theta_wrap"])
            # Align point 0 of dense trace to dth_deg[start_seg]
            dth0_rad = math.radians(float(dth_deg[start_seg]))
            raw0 = float(th_d[0] - ref_med)
            k2pi = round((dth0_rad - raw0) / (2.0 * math.pi))
            dth_d_rad = (th_d - ref_med) + k2pi * 2.0 * math.pi

            n_segs_run = int(jb["n_segs"])
            seg_t_mid = []
            seg_ang = []
            seg_amp = []
            for ks in range(n_segs_run):
                i0 = ks * SUB_DENSE
                i1 = i0 + SUB_DENSE + 1
                z = di["e_p"][i0:i1] * np.exp(1j * 0.5 * dth_d_rad[i0:i1])
                Wk = complex(np.sum(hann_w * z))
                seg_t_mid.append(float(0.5 * (di["t"][i0] + di["t"][i1 - 1])))
                seg_amp.append(float(abs(Wk)))
                seg_ang.append(float(np.angle(Wk)))
            hann_dth = np.degrees(2.0 * np.unwrap(np.array(seg_ang)))
            shift_h = round((float(dth_deg[start_seg]) - float(hann_dth[0])) / 360.0) * 360.0
            hann_dth = hann_dth + shift_h

            hh = np.where(np.abs(hann_dth) > 180.0)[0]
            if len(hh) > 0:
                k_h = int(hh[0])
                hann_seg_cross = start_seg + k_h
                hann_t_cross_center = float(seg_t_mid[k_h])
                hann_sign = 1 if hann_dth[k_h] > 0 else -1
                hann_returns = bool(not np.all(np.abs(hann_dth[k_h:]) > 180.0))

            for ks in range(n_segs_run):
                hann_rows.append({
                    "tag": tag,
                    "max_L": int(r["max_L"]),
                    "scheme": str(r["scheme"]),
                    "res_label": str(r["res_label"]),
                    "seg_idx": start_seg + ks,
                    "t_center": seg_t_mid[ks],
                    "hann_dtheta_deg": float(hann_dth[ks]),
                    "hann_e_amp": float(seg_amp[ks]),
                })

        row = {
            "tag": tag,
            "start_seg": start_seg,
            "max_L": int(r["max_L"]),
            "scheme": str(r["scheme"]),
            "res_label": str(r["res_label"]),
            "unlocked": unlocked,
            "seg_unlock": seg_un,
            "t_unlock_yr": t_un,
            "sign_unlock": sign_un,
            "n_segs_above_180": n_segs_above,
            "any_return": any_return,
            "hann_center_seg": hann_seg_cross,
            "hann_t_center_yr": hann_t_cross_center,
            "hann_sign": hann_sign,
            "hann_returns": hann_returns,
            "e_max": e_max_win,
            "e_end": e_end_win,
            "dtheta_end_deg": float(dth_deg[-1]),
            "guard_hits": int(r["guard_hits"]),
            "n_accept": int(r["n_accept"]),
            "n_reject": int(r["n_reject"]),
        }
        if start_seg == 1451:
            timing_rows.append(row)
        else:
            sens_rows.append(row)

    # Audit massive-body (S1, S2, Outer) differences across orders L vs L=6 at matched scheme & resolution
    mb_rows = []
    for scheme, res_list in (("adaptive_rkf78", ["tol12", "tol13"]), ("fixed_rk8_common", ["n32000", "n64000", "n128000", "n256000"])):
        for rl in res_list:
            prefix = "adapt" if scheme == "adaptive_rkf78" else "fix"
            rl_key = rl if scheme == "adaptive_rkf78" else rl[1:]
            ref_tag = f"p1b_s1451_L06_{prefix}_{rl_key}"
            if ref_tag not in res_map:
                continue
            s_ref = res_map[ref_tag]["b_states"]
            for L in (8, 10, 20):
                otag = f"p1b_s1451_L{L:02d}_{prefix}_{rl_key}"
                if otag not in res_map:
                    continue
                s_cur = res_map[otag]["b_states"]
                diff_s1 = float(np.max(np.abs(s_cur[:, 0, :] - s_ref[:, 0, :])))
                diff_s2 = float(np.max(np.abs(s_cur[:, 1, :] - s_ref[:, 1, :])))
                diff_out = float(np.max(np.abs(s_cur[:, 2, :] - s_ref[:, 2, :])))
                diff_pl = float(np.max(np.abs(s_cur[:, 3, :2] - s_ref[:, 3, :2])))
                mb_rows.append({
                    "scheme": scheme,
                    "res_label": rl,
                    "compare_L_vs_L6": L,
                    "max_abs_diff_S1": diff_s1,
                    "max_abs_diff_S2": diff_s2,
                    "max_abs_diff_Outer": diff_out,
                    "max_abs_diff_Planet_pos_au": diff_pl,
                })

    df_time = pd.DataFrame(timing_rows).sort_values(["scheme", "max_L", "res_label"])
    df_sens = pd.DataFrame(sens_rows).sort_values(["scheme", "max_L", "res_label"])
    df_hann = pd.DataFrame(hann_rows)
    df_mb = pd.DataFrame(mb_rows)

    df_time.to_csv(os.path.join(DATA_DIR, "p1b_orders_timing.csv"), index=False)
    df_sens.to_csv(os.path.join(DATA_DIR, "p1b_sensitivity_1453.csv"), index=False)
    df_hann.to_csv(os.path.join(DATA_DIR, "p1b_hann_centers.csv"), index=False)
    df_mb.to_csv(os.path.join(DATA_DIR, "p1b_massive_body_diffs.csv"), index=False)

    # Adjudicate primary frozen Part 1B gate across BOTH adaptive RKF7(8) and fixed-step common driver
    def check_scheme_gate(scheme_name: str, res_pair: Tuple[str, str]) -> Dict[str, object]:
        sub = df_time[(df_time["scheme"] == scheme_name) & (df_time["res_label"].isin(res_pair))]
        l6 = sub[sub["max_L"] == 6]
        l20 = sub[sub["max_L"] == 20]
        s6 = l6["seg_unlock"].tolist()
        s20 = l20["seg_unlock"].tolist()
        t6 = l6["t_unlock_yr"].tolist()
        t20 = l20["t_unlock_yr"].tolist()
        signs = set(l6["sign_unlock"].tolist() + l20["sign_unlock"].tolist())
        conv_ok = (len(set(s6)) == 1) and (len(set(s20)) == 1) and (s6[0] > 0) and (s20[0] > 0)
        shift_segs = (s6[0] - s20[0]) if conv_ok else -999
        shift_yr = (t6[0] - t20[0]) if conv_ok else float("nan")
        within_1seg = bool(
            conv_ok
            and (len(signs) == 1)
            and (abs(s6[0] - 1463) <= 1)
            and (abs(s20[0] - 1459) <= 1)
            and (abs(shift_segs - 4) <= 1)
            and (int(sub["guard_hits"].sum()) == 0)
        )
        exact_edge = bool(conv_ok and (s6[0] == 1463) and (s20[0] == 1459) and (shift_segs == 4))
        return {
            "res_pair": list(res_pair),
            "L6_segs": s6,
            "L20_segs": s20,
            "L6_t_yr": t6[0] if conv_ok else float("nan"),
            "L20_t_yr": t20[0] if conv_ok else float("nan"),
            "shift_segs": int(shift_segs),
            "shift_yr": float(shift_yr),
            "same_sign": bool(len(signs) == 1),
            "guard_hits_sum": int(sub["guard_hits"].sum()),
            "primary_gate_pass": within_1seg,
            "exact_edge_match": exact_edge,
        }

    gate_adapt = check_scheme_gate("adaptive_rkf78", ("tol12", "tol13"))
    gate_fix = check_scheme_gate("fixed_rk8_common", ("n64000", "n128000"))
    max_mb_fix = float(df_mb[df_mb["scheme"] == "fixed_rk8_common"][["max_abs_diff_S1", "max_abs_diff_S2", "max_abs_diff_Outer"]].max().max())
    max_mb_adapt = float(df_mb[df_mb["scheme"] == "adaptive_rkf78"][["max_abs_diff_S1", "max_abs_diff_S2", "max_abs_diff_Outer"]].max().max())

    summary = {
        "compile": comp,
        "seg_dt_yr": seg_dt,
        "ref_L6_seg": 1463,
        "ref_L20_seg": 1459,
        "ref_shift_yr": 4.0 * seg_dt,
        "adaptive_gate": gate_adapt,
        "fixed_common_driver_gate": gate_fix,
        "max_massive_body_diff_fixed": max_mb_fix,
        "max_massive_body_diff_adaptive": max_mb_adapt,
        "wall_sec": time.perf_counter() - t0_all,
    }
    with open(os.path.join(DATA_DIR, "p1b_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n--- Part 1B Primary Timing Table (seg 1,451 -> 1,467) ---")
    print(df_time[["scheme", "max_L", "res_label", "seg_unlock", "t_unlock_yr", "sign_unlock", "hann_center_seg", "hann_t_center_yr", "any_return", "e_max", "guard_hits"]].to_string(index=False))
    print("\n--- Part 1B Sensitivity Restart (seg 1,453 -> 1,467) ---")
    print(df_sens[["scheme", "max_L", "res_label", "seg_unlock", "t_unlock_yr", "sign_unlock", "e_max", "guard_hits"]].to_string(index=False))
    print(
        f"\n=== Part 1B Done ({summary['wall_sec']:.1f}s) | adapt_pass={gate_adapt['primary_gate_pass']} (exact={gate_adapt['exact_edge_match']}) "
        f"| fix_pass={gate_fix['primary_gate_pass']} (exact={gate_fix['exact_edge_match']}) | max_mb_fix={max_mb_fix:.2e} ===",
        flush=True,
    )


if __name__ == "__main__":
    main()
