"""
Round 05 Stage 11 Part 2 (Neon Independent) — Phase-Sensitivity Window Structure & Mechanistic Controls.

Implements frozen `preregistration_p2.{zh,en}.md`:
  - Block P2-A Primary Uniform Scan: 13 instantaneous steps m in [0.4970, 0.5030] at dm=0.0005 (2.830 d),
    embedding all three Stage 10 clock controls (0.4970, 0.5000, 0.5030).
  - Block P2-A Held-Out Validation: 4 frozen interleaved steps {0.49725, 0.49875, 0.50125, 0.50275}.
  - Block P2-A Local Bisection: up to 3 levels (down to dm=0.0000625 = 0.3538 d = 8.5 hr) on the primary
    converged locked <-> crossing cliff, plus rk8_160k verification of the tightest bracket.
  - Block P2-B Mechanistic Controls (7 arms):
      smooth_w002_m0500 (0.5000, 0.02), smooth_w002_m0503 (0.5030, 0.02);
      smooth_w0002_m0500 (0.5000, 0.002), smooth_w0002_m0503 (0.5030, 0.002);
      step_m04925 (0.4925, 0), step_m05075 (0.5075, 0), step_m05105 (0.5105, 0).
  - Dual fixed-step RK8 precision (`rk8_96k` & `rk8_128k`, plus `rk8_160k` on tightest bisection bracket),
    with every knot aligned to exact integer step boundaries and zero extra binary contraction.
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
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S11_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S11_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
P1_STATES_DIR = os.path.join(DATA_DIR, "p1_states")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s11_p1 import (  # noqa: E402
    CAL_JSON,
    N_POST,
    N_TOTAL_SEGS,
    SEG_START,
    SETTINGS_S11,
    _is_escaped_44,
    arm_ramp_times,
    bind_s11,
    compile_s11,
    extract_full_elements,
    load_p09_joined,
    reconstruct_physical_states_s11,
    run_c_s11,
    score_outer_s11,
)

# (arm_name, block, dw10, m_seg, w_seg)
SCAN_ARMS: List[Tuple[str, str, float, float, float]] = [
    (f"scan_m{int(round(m * 10000)):04d}", "P2A_scan", -1.0, m, 0.0)
    for m in [
        0.4970, 0.4975, 0.4980, 0.4985, 0.4990, 0.4995, 0.5000,
        0.5005, 0.5010, 0.5015, 0.5020, 0.5025, 0.5030,
    ]
]

HOLDOUT_ARMS: List[Tuple[str, str, float, float, float]] = [
    (f"hold_m{int(round(m * 100000)):05d}", "P2A_holdout", -1.0, m, 0.0)
    for m in [0.49725, 0.49875, 0.50125, 0.50275]
]

CONTROL_ARMS: List[Tuple[str, str, float, float, float]] = [
    ("smooth_w002_m0500", "P2B_smooth002", -1.0, 0.5000, 0.02),
    ("smooth_w002_m0503", "P2B_smooth002", -1.0, 0.5030, 0.02),
    ("smooth_w0002_m0500", "P2B_smooth0002", -1.0, 0.5000, 0.002),
    ("smooth_w0002_m0503", "P2B_smooth0002", -1.0, 0.5030, 0.002),
    ("step_m04925", "P2B_recurrence", -1.0, 0.4925, 0.0),
    ("step_m05075", "P2B_recurrence", -1.0, 0.5075, 0.0),
    ("step_m05105", "P2B_recurrence", -1.0, 0.5105, 0.0),
]


def _run_one_p2_job(args: Tuple[str, str, float, float, float, str, float, float, int, float, float]) -> Dict[str, object]:
    arm_name, block, dw10, m_seg, w_seg, cfg_name, rtol, atol, fsteps, seg_dt, tau_ab = args
    os.makedirs(STATES_DIR, exist_ok=True)
    tag = f"p2_1300_{arm_name}_{cfg_name}"
    out_path = os.path.join(STATES_DIR, f"{tag}.npz")
    if os.path.exists(out_path):
        d = np.load(out_path)
        return {
            "tag": tag, "cached": True, "guard_hits": int(d["guard_hits"]),
            "n_accept": int(d["n_accept"]), "wall_sec": float(d["wall_sec"]),
        }

    full_s, full_t, _ = load_p09_joined()
    y0 = full_s[SEG_START].reshape(16).copy()
    t0 = float(full_t[SEG_START])
    trs, trd = arm_ramp_times(t0, seg_dt, m_seg, w_seg)

    t_st = time.perf_counter()
    res = run_c_s11(y0, t0, N_POST, seg_dt, tau_ab, rtol, atol, fsteps, 1, dw10, trs, trd)
    wall = time.perf_counter() - t_st

    np.savez_compressed(
        out_path,
        states=res["states"],
        time=res["time"],
        seg_accept=res["seg_accept"],
        seg_reject=res["seg_reject"],
        seg_guards=res["seg_guards"],
        homothety_kicks=res["homothety_kicks"],
        guard_hits=res["guard_hits"],
        first_guard_seg=res["first_guard_seg"],
        n_accept=res["n_accept"],
        n_reject=res["n_reject"],
        arm=arm_name,
        block=block,
        cfg=cfg_name,
        dw10=dw10,
        m_seg=m_seg,
        w_seg=w_seg,
        t_ramp_start=trs,
        t_ramp_dur=trd,
        fixed_steps_seg=fsteps,
        wall_sec=wall,
    )
    return {
        "tag": tag, "cached": False, "guard_hits": res["guard_hits"],
        "n_accept": res["n_accept"], "wall_sec": wall,
    }


def run_batch(
    arms: List[Tuple[str, str, float, float, float]], cfg_names: List[str],
    cal: Dict[str, float], workers: int = 4
) -> None:
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    jobs = []
    for cfg in cfg_names:
        rtol, atol, fsteps = SETTINGS_S11[cfg]
        for arm_name, block, dw10, m_seg, w_seg in arms:
            jobs.append((arm_name, block, dw10, m_seg, w_seg, cfg, rtol, atol, fsteps, seg_dt, tau_ab))

    print(f"Launching {len(jobs)} Part 2 jobs (cfgs={cfg_names}, workers={workers})...", flush=True)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_run_one_p2_job, j) for j in jobs]
        for f in as_completed(futs):
            r = f.result()
            st = "CACHED" if r["cached"] else f"{r['wall_sec']:.1f}s"
            print(f"  done {r['tag']:38s} | steps={r['n_accept']:10d} | guards={r['guard_hits']} | {st}", flush=True)
    print(f"Batch finished in {time.perf_counter() - t0:.1f}s.", flush=True)


def _score_npz(path: str, full_s: np.ndarray, full_t: np.ndarray) -> Dict[str, object]:
    d = np.load(path)
    st, tm = d["states"], d["time"]
    gh, fg = int(d["guard_hits"]), int(d["first_guard_seg"])
    dw10, trs, trd = float(d["dw10"]), float(d["t_ramp_start"]), float(d["t_ramp_dur"])
    valid_end = (fg - 1) if (gh > 0 and fg > SEG_START) else N_TOTAL_SEGS
    n_val = valid_end - SEG_START + 1
    st_v, t_v = st[:n_val], tm[:n_val]
    sc_c = score_outer_s11(full_s, full_t, st_v, t_v, SEG_START)
    ps, _ = reconstruct_physical_states_s11(st_v, t_v, dw10, trs, trd)
    sc_p = score_outer_s11(full_s, full_t, ps, t_v, SEG_START)

    esc_edge = -1
    for k_i in range(len(st_v)):
        if _is_escaped_44(st_v[k_i]):
            esc_edge = SEG_START + k_i
            break

    return {
        "arm": str(d["arm"]),
        "block": str(d["block"]),
        "cfg": str(d["cfg"]),
        "m_seg": float(d["m_seg"]),
        "w_seg": float(d["w_seg"]),
        "valid_end_seg": valid_end,
        "first_guard_seg": fg,
        "guard_hits": gh,
        "escaped": esc_edge >= 0,
        "escape_edge": esc_edge,
        "crossed_can": sc_c["crossed"],
        "first_cross_edge": sc_c["first_cross_edge"],
        "first_cross_t_yr": sc_c["first_cross_t_yr"],
        "cross_dir": sc_c["cross_dir"],
        "first_med3_edge": sc_c["first_med3_edge"],
        "first_3consec_edge": sc_c["first_3consec_edge"],
        "n_returns": sc_c["n_returns"],
        "return_edges": json.dumps(sc_c["return_edges"]),
        "peak_abs_dth_deg": sc_c["peak_abs_dth_deg"],
        "peak_abs_dth_edge": sc_c["peak_abs_dth_edge"],
        "outer_end_deg": sc_c["outer_end_deg"],
        "first_cross_edge_phys": sc_p["first_cross_edge"],
        "first_med3_edge_phys": sc_p["first_med3_edge"],
        "first_3consec_edge_phys": sc_p["first_3consec_edge"],
        "max_abs_dtheta_phys_minus_can_deg": float(np.max(np.abs(sc_p["dth_post"] - sc_c["dth_post"]))),
        "total_accept_steps": int(d["n_accept"]),
        "homothety_kicks": int(d["homothety_kicks"]),
        "wall_sec": float(d["wall_sec"]),
        "_states": st_v,
        "_dth_post": sc_c["dth_post"],
    }


def run_bisection(m_left: float, m_right: float, cal: Dict[str, float], workers: int = 4) -> None:
    """Execute up to 3 levels of local bisection on a locked <-> crossing cliff, plus rk8_160k verification."""
    full_s, full_t, _ = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)

    def _eval_m(m_val: float, cfgs: List[str], tag_prefix: str = "bisect") -> Dict[str, Dict[str, object]]:
        arm_name = f"{tag_prefix}_m{int(round(m_val * 10000000)):07d}"
        # Check if already present under scan_ or hold_
        arms_to_run = []
        paths: Dict[str, str] = {}
        for cfg in cfgs:
            found = None
            for fn in os.listdir(STATES_DIR) if os.path.exists(STATES_DIR) else []:
                if fn.endswith(f"_{cfg}.npz"):
                    p = os.path.join(STATES_DIR, fn)
                    dd = np.load(p)
                    if abs(float(dd["m_seg"]) - m_val) < 1e-12 and float(dd["w_seg"]) == 0.0:
                        found = p
                        break
            if found:
                paths[cfg] = found
            else:
                arms_to_run.append((arm_name, "P2A_bisect", -1.0, m_val, 0.0))
                paths[cfg] = os.path.join(STATES_DIR, f"p2_1300_{arm_name}_{cfg}.npz")
        if arms_to_run:
            # Deduplicate arm list across cfgs
            unique_arms = list({a[0]: a for a in arms_to_run}.values())
            run_batch(unique_arms, cfgs, cal, workers=workers)
        return {cfg: _score_npz(paths[cfg], full_s, full_t) for cfg in cfgs}

    rL = _eval_m(m_left, ["rk8_96k", "rk8_128k"])
    rR = _eval_m(m_right, ["rk8_96k", "rk8_128k"])

    def _cls(res_dict: Dict[str, Dict[str, object]]) -> str:
        t96 = int(res_dict["rk8_96k"]["first_cross_edge"])
        t128 = int(res_dict["rk8_128k"]["first_cross_edge"])
        if t96 < 0 and t128 < 0:
            return "locked"
        if t96 > 0 and t128 > 0 and abs(t96 - t128) <= 1:
            return "crossed"
        return "split"

    cL, cR = _cls(rL), _cls(rR)
    logs = [{
        "level": 0, "m_left": m_left, "m_right": m_right,
        "width_seg": m_right - m_left, "width_days": (m_right - m_left) * seg_dt * 365.25,
        "m_mid": float("nan"), "class_left": cL, "class_right": cR, "class_mid": "init",
        "T96_mid": -999, "T128_mid": -999, "stopped_reason": "",
    }]
    print(f"Bisect L0: [{m_left:.7f} ({cL}), {m_right:.7f} ({cR})] width={(m_right - m_left)*seg_dt*365.25:.4f} d", flush=True)

    a_cur, b_cur, ca, cb = m_left, m_right, cL, cR
    for lvl in range(1, 4):
        mid = 0.5 * (a_cur + b_cur)
        rM = _eval_m(mid, ["rk8_96k", "rk8_128k"])
        cM = _cls(rM)
        t96 = int(rM["rk8_96k"]["first_cross_edge"])
        t128 = int(rM["rk8_128k"]["first_cross_edge"])
        stop_reason = ""
        if cM == "split":
            stop_reason = f"midpoint_split_96k({t96})_vs_128k({t128})"
            logs.append({
                "level": lvl, "m_left": a_cur, "m_right": b_cur,
                "width_seg": b_cur - a_cur, "width_days": (b_cur - a_cur) * seg_dt * 365.25,
                "m_mid": mid, "class_left": ca, "class_right": cb, "class_mid": cM,
                "T96_mid": t96, "T128_mid": t128, "stopped_reason": stop_reason,
            })
            print(f"Bisect L{lvl}: mid={mid:.7f} SPLIT ({t96} vs {t128}) -> STOP", flush=True)
            break
        if cM == ca:
            a_cur, ca = mid, cM
        else:
            b_cur, cb = mid, cM
        logs.append({
            "level": lvl, "m_left": a_cur, "m_right": b_cur,
            "width_seg": b_cur - a_cur, "width_days": (b_cur - a_cur) * seg_dt * 365.25,
            "m_mid": mid, "class_left": ca, "class_right": cb, "class_mid": cM,
            "T96_mid": t96, "T128_mid": t128, "stopped_reason": "max_level_3" if lvl == 3 else "",
        })
        print(
            f"Bisect L{lvl}: mid={mid:.7f} -> {cM} ({t96}/{t128}) | new bracket "
            f"[{a_cur:.7f} ({ca}), {b_cur:.7f} ({cb})] width={(b_cur - a_cur)*seg_dt*365.25:.4f} d",
            flush=True,
        )

    # Verify tightest bracket endpoints at rk8_160k
    print(f"Verifying tightest bracket [{a_cur:.7f}, {b_cur:.7f}] at rk8_160k...", flush=True)
    rA160 = _eval_m(a_cur, ["rk8_160k"])
    rB160 = _eval_m(b_cur, ["rk8_160k"])
    logs[-1]["T160_left"] = int(rA160["rk8_160k"]["first_cross_edge"])
    logs[-1]["T160_right"] = int(rB160["rk8_160k"]["first_cross_edge"])
    pd.DataFrame(logs).to_csv(os.path.join(DATA_DIR, "p2_bisection_log.csv"), index=False)
    print(f"Tightest bracket rk8_160k: left={logs[-1]['T160_left']}, right={logs[-1]['T160_right']}", flush=True)


def _eval_switch_jump_exact(st44: np.ndarray, t_val: float, dw10: float) -> Dict[str, float]:
    lib = bind_s11()
    bc = 0.5 * (st44[0] + st44[1])
    qx, qy = float(st44[3, 0] - bc[0]), float(st44[3, 1] - bc[1])
    px, py = float(st44[3, 2] - bc[2]), float(st44[3, 3] - bc[3])
    dbx, dby = float(st44[1, 0] - st44[0, 0]), float(st44[1, 1] - st44[0, 1])
    a_b = math.hypot(dbx, dby)
    lam_b = math.atan2(dby, dbx)
    hmod = ctypes.c_double(0.0)
    grad = (ctypes.c_double * 4)()
    lib.eval_point_s10(
        qx, qy, px, py, a_b, lam_b, float(t_val), 20,
        float(dw10), 0.0, 0.0, 0.0, 11, 0.0,
        ctypes.byref(hmod), grad,
    )
    dvx, dvy = float(grad[2]), float(grad[3])
    dv_norm = math.hypot(dvx, dvy)
    st_post = st44.copy()
    st_post[3, 2] += dvx
    st_post[3, 3] += dvy
    el = extract_full_elements(np.stack([st44, st_post], axis=0))
    lam_p, varpi_p = el["lam_p"], el["varpi_p"]
    lb = np.array([lam_b, lam_b])
    psi10 = np.arctan2(np.sin(10 * lam_p - 2 * lb - 8 * varpi_p), np.cos(10 * lam_p - 2 * lb - 8 * varpi_p))
    psi11 = np.arctan2(np.sin(11 * lam_p - 2 * lb - 9 * varpi_p), np.cos(11 * lam_p - 2 * lb - 9 * varpi_p))

    def _wd(a1: float, a0: float) -> float:
        return math.degrees((a1 - a0 + math.pi) % (2 * math.pi) - math.pi)

    return {
        "H_mod_switch": float(hmod.value),
        "dvx_au_yr": dvx, "dvy_au_yr": dvy, "dv_norm_au_yr": dv_norm,
        "a_pre_AU": float(el["a_p"][0]), "da_jump_AU": float(el["a_p"][1] - el["a_p"][0]),
        "e_pre": float(el["e_p"][0]), "de_jump": float(el["e_p"][1] - el["e_p"][0]),
        "lam_p_pre_deg": math.degrees(float(lam_p[0])),
        "lam_b_pre_deg": math.degrees(lam_b),
        "varpi_pre_deg": math.degrees(float(varpi_p[0])),
        "dtheta_jump_deg": _wd(float(el["theta_wrap"][1]), float(el["theta_wrap"][0])),
        "psi10_pre_deg": math.degrees(float(psi10[0])),
        "psi11_pre_deg": math.degrees(float(psi11[0])),
    }


def summarize_p2(cal: Dict[str, float]) -> None:
    full_s, full_t, _ = load_p09_joined()
    seg_dt = float(cal["t_end"]) / float(N_TOTAL_SEGS)
    tau_ab = float(cal["tau_ab_4b_cal"])
    y1300 = full_s[SEG_START].reshape(16).copy()
    t1300 = float(full_t[SEG_START])

    if not os.path.exists(STATES_DIR):
        raise FileNotFoundError(f"No Part 2 state directory: {STATES_DIR}")

    ev_rows = []
    rec_by_arm_cfg: Dict[Tuple[str, str], Dict[str, object]] = {}
    for fn in sorted(os.listdir(STATES_DIR)):
        if not fn.endswith(".npz"):
            continue
        rec = _score_npz(os.path.join(STATES_DIR, fn), full_s, full_t)
        rec_by_arm_cfg[(rec["arm"], rec["cfg"])] = rec
        ev_rows.append({k: v for k, v in rec.items() if not k.startswith("_")})

    # Add Part 1 paired base (rk8_96k, rk8_128k, rk8_160k) reference
    base_edges: Dict[str, int] = {}
    for cfg in ("rk8_96k", "rk8_128k", "rk8_160k"):
        bp = os.path.join(P1_STATES_DIR, f"p1_1300_base_{cfg}.npz")
        if os.path.exists(bp):
            db = np.load(bp)
            scb = score_outer_s11(full_s, full_t, db["states"], db["time"], SEG_START)
            base_edges[cfg] = int(scb["first_cross_edge"])

    df = pd.DataFrame(ev_rows).sort_values(["block", "m_seg", "w_seg", "cfg"]).reset_index(drop=True)
    df["dt_from_m050_days"] = (df["m_seg"] - 0.50) * seg_dt * 365.25
    df["base_edge_same_cfg"] = df["cfg"].map(base_edges)
    df["delta_vs_base_segs"] = np.where(df["crossed_can"], df["first_cross_edge"] - df["base_edge_same_cfg"], np.nan)
    df["delta_vs_base_yr"] = df["delta_vs_base_segs"] * seg_dt
    df.to_csv(os.path.join(DATA_DIR, "p2_events.csv"), index=False)

    # Build arm-level convergence & exact switch-jump diagnostic table (directly traced to rk8_128k long path)
    # Integrate unmodified base over [1300, 1301] at sub=16000 (exact hits at every 0.0000625 = 1/16000!)
    r_base_sw = run_c_s11(y1300, t1300, 1, seg_dt, tau_ab, 0.0, 0.0, 128000, 16000, 0.0, t1300, 0.0)
    st_sw_grid, t_sw_grid = r_base_sw["states"], r_base_sw["time"]

    arms_unique = sorted({(r["block"], r["arm"], r["m_seg"], r["w_seg"]) for r in ev_rows}, key=lambda x: (x[0], x[2], x[3]))
    diag_rows = []
    for block, arm, m_seg, w_seg in arms_unique:
        r96 = rec_by_arm_cfg.get((arm, "rk8_96k"))
        r128 = rec_by_arm_cfg.get((arm, "rk8_128k"))
        r160 = rec_by_arm_cfg.get((arm, "rk8_160k"))
        t96 = int(r96["first_cross_edge"]) if r96 else -999
        t128 = int(r128["first_cross_edge"]) if r128 else -999
        t160 = int(r160["first_cross_edge"]) if r160 else -999
        if t96 < 0 and t128 < 0 and t96 != -999 and t128 != -999:
            status = "locked_converged"
        elif t96 > 0 and t128 > 0 and abs(t96 - t128) <= 1:
            status = "crossed_converged"
        else:
            status = "unresolved_split"

        row: Dict[str, object] = {
            "block": block, "arm": arm, "m_seg": m_seg, "w_seg": w_seg,
            "dt_from_m050_days": (m_seg - 0.50) * seg_dt * 365.25,
            "T_rk8_96k": t96, "T_rk8_128k": t128, "T_rk8_160k": t160,
            "status_96_128": status,
            "outer_end_128k_deg": float(r128["outer_end_deg"]) if r128 else float("nan"),
            "peak_abs_128k_deg": float(r128["peak_abs_dth_deg"]) if r128 else float("nan"),
            "n_returns_128k": int(r128["n_returns"]) if r128 else -1,
        }
        # Direct edge-1301 & 1303 trace from same long rk8_128k trajectory
        if r128 is not None:
            st128 = r128["_states"]
            dth128 = r128["_dth_post"]
            el13 = extract_full_elements(st128[[1, 3]])
            for idx_e, lbl_e in ((0, "1301"), (1, "1303")):
                lp, lb, vp = float(el13["lam_p"][idx_e]), float(el13["lam_b"][idx_e]), float(el13["varpi_p"][idx_e])
                row[f"a_{lbl_e}_AU"] = float(el13["a_p"][idx_e])
                row[f"e_{lbl_e}"] = float(el13["e_p"][idx_e])
                row[f"dth_{lbl_e}_deg"] = float(dth128[1 if lbl_e == "1301" else 3])
                row[f"psi10_{lbl_e}_deg"] = math.degrees(math.atan2(math.sin(10 * lp - 2 * lb - 8 * vp), math.cos(10 * lp - 2 * lb - 8 * vp)))
                row[f"psi11_{lbl_e}_deg"] = math.degrees(math.atan2(math.sin(11 * lp - 2 * lb - 9 * vp), math.cos(11 * lp - 2 * lb - 9 * vp)))

        # Exact switch-instant jump for w=0 steps
        if w_seg == 0.0:
            idx_g = int(round(m_seg * 16000))
            if abs(idx_g / 16000.0 - m_seg) < 1e-12:
                j = _eval_switch_jump_exact(st_sw_grid[idx_g], float(t_sw_grid[idx_g]), -1.0)
                row.update(j)
            else:
                # Exact integration to m_seg
                r_ex = run_c_s11(y1300, t1300, 1, seg_dt * m_seg, tau_ab, 0.0, 0.0, max(1000, int(round(m_seg * 128000))), 1, 0.0, t1300, 0.0)
                j = _eval_switch_jump_exact(r_ex["states"][-1], float(r_ex["time"][-1]), -1.0)
                row.update(j)
        diag_rows.append(row)

    ddf = pd.DataFrame(diag_rows)
    ddf.to_csv(os.path.join(DATA_DIR, "p2_switch_diagnostics.csv"), index=False)
    print("\n=== PART 2 SUMMARY (CONVERGENCE & SWITCH DIAGNOSTICS) ===")
    cols = ["block", "arm", "dt_from_m050_days", "w_seg", "T_rk8_96k", "T_rk8_128k", "T_rk8_160k",
            "status_96_128", "psi10_pre_deg", "dv_norm_au_yr", "de_jump", "dth_1303_deg"]
    print(ddf[[c for c in cols if c in ddf.columns]].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["scan", "holdout", "controls", "bisect", "summarize"], required=True)
    parser.add_argument("--settings", default="rk8_96k,rk8_128k")
    parser.add_argument("--slice", default="")
    parser.add_argument("--m_left", type=float, default=0.5000)
    parser.add_argument("--m_right", type=float, default=0.5030)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    compile_s11()
    cfg_list = [s.strip() for s in args.settings.split(",") if s.strip()]

    def _apply_slice(lst: List) -> List:
        if not args.slice:
            return lst
        a, b = args.slice.split(":")
        return lst[int(a) if a else None : int(b) if b else None]

    if args.mode == "scan":
        run_batch(_apply_slice(SCAN_ARMS), cfg_list, cal, workers=args.workers)
    elif args.mode == "holdout":
        run_batch(_apply_slice(HOLDOUT_ARMS), cfg_list, cal, workers=args.workers)
    elif args.mode == "controls":
        run_batch(_apply_slice(CONTROL_ARMS), cfg_list, cal, workers=args.workers)
    elif args.mode == "bisect":
        run_bisection(args.m_left, args.m_right, cal, workers=args.workers)
    elif args.mode == "summarize":
        summarize_p2(cal)


if __name__ == "__main__":
    main()
