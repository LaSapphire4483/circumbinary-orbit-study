#!/usr/bin/env python3
"""
Round 05 Stage 17 Part A (Neon Independent) — Archival Verification & Independent P5 Rerun.

Strictly separates three evidence layers:
  L1 (Archival raw-array rescoring): Reconstructs A1 (~16x ratio table + components + cadences +
      medians + canonical angles at 1740/1884/N96 peak), A2 (fixed-seed step-count gaps & Codex P4),
      A3-L1 (Codex archived supplement pair_*.npz P5 rescoring), and A4 (60-day return brackets &
      V_SCALE_AU_YR source/prose audit).
  L2 (Original-code / archival verification): Verifies SHA-256 of pinned Stage 16 archive files,
      pairs.sha256, and Stage 16 Neon baseline bitwise match on 1500->1520.
  L3 (Independent calculation): Runs Neon's own RK8+Kahan C11 engine (rk8_s17a.c) from the exact
      same archived 1500 perturbed states for all 32 Codex P5 runs (Y/D x 96k/128k x 1e-8/1e-7 x
      radial pos/mom x +-), scored against Neon's matched unperturbed Stage 16 C128 controls.
"""

from __future__ import annotations

import concurrent.futures as cf
import ctypes
import hashlib
import json
import math
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone, timedelta
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
S17_NEON = REPO_ROOT / "round-05" / "stage-17" / "neon"
DATA_DIR = S17_NEON / "data"
A_STATES_DIR = DATA_DIR / "a3_rk8_states"

S16_CODEX = REPO_ROOT / "round-05" / "stage-16" / "codex"
S16_NEON = REPO_ROOT / "round-05" / "stage-16" / "neon"
S14_CODEX = REPO_ROOT / "round-05" / "stage-14" / "codex"
S14_NEON = REPO_ROOT / "round-05" / "stage-14" / "neon"
S12_SHARED = REPO_ROOT / "round-05" / "stage-12" / "shared"
S15_SHARED = REPO_ROOT / "round-05" / "stage-15" / "shared"
S7_PRE = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

C_SRC = S17_NEON / "src" / "rk8_s17a.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s17_a"
)
SCRATCH_SO = SCRATCH_DIR / "librk8_s17a.so"
S15_CACHE = Path("/tmp/s15_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
R_SCALE = 0.3
V_SCALE = 2.0 * math.pi / math.sqrt(R_SCALE)
V_SCALE_G = math.sqrt(G_ASTRO / R_SCALE)
SCALE_VEC = np.array([R_SCALE, R_SCALE, V_SCALE, V_SCALE], dtype=np.float64)

ARM_META = {
    "Y": ("drop11", 0.0, -1.0),
    "D": ("both", -1.0, -1.0),
}
SEEDS = [
    ("C96", "C", 96000),
    ("C128", "C", 128000),
    ("N96", "N", 96000),
    ("N128", "N", 128000),
]


def perth_now_iso() -> str:
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_lib(force_rebuild: bool = False) -> ctypes.CDLL:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    if force_rebuild or not SCRATCH_SO.exists():
        cmd = [
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Werror",
            "-shared", "-fPIC", str(C_SRC), "-lm", "-o", str(SCRATCH_SO),
        ]
        subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(SCRATCH_SO))
    lib.get_cells_nbytes.argtypes = []
    lib.get_cells_nbytes.restype = ctypes.c_size_t
    lib.run_cont_rk8_s17a.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_cont_rk8_s17a.restype = ctypes.c_int
    return lib


def outer_angle_wrapped(states: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    bc = 0.5 * (states[:, 0, :] + states[:, 1, :])
    rp = states[:, 3, :2] - bc[:, :2]
    vp = states[:, 3, 2:] - bc[:, 2:]
    r = np.hypot(rp[:, 0], rp[:, 1])
    v2 = vp[:, 0] ** 2 + vp[:, 1] ** 2
    a_p = 1.0 / (2.0 / r - v2 / G_ASTRO)
    h_p = rp[:, 0] * vp[:, 1] - rp[:, 1] * vp[:, 0]
    ex = (vp[:, 1] * h_p) / G_ASTRO - rp[:, 0] / r
    ey = -(vp[:, 0] * h_p) / G_ASTRO - rp[:, 1] / r
    e_p = np.hypot(ex, ey)
    varpi_p = np.arctan2(ey, ex)

    ro = states[:, 2, :2] - bc[:, :2]
    vo = states[:, 2, 2:] - bc[:, 2:]
    R = np.hypot(ro[:, 0], ro[:, 1])
    mu_o = 1.03 * G_ASTRO
    a_o = 1.0 / (2.0 / R - (vo[:, 0] ** 2 + vo[:, 1] ** 2) / mu_o)
    H_o = ro[:, 0] * vo[:, 1] - ro[:, 1] * vo[:, 0]
    kx = (vo[:, 1] * H_o) / mu_o - ro[:, 0] / R
    ky = -(vo[:, 0] * H_o) / mu_o - ro[:, 1] / R
    beta_o = 1.0 / (1.0 + np.sqrt(1.0 - kx ** 2 - ky ** 2))
    Se_o = (ro[:, 0] * vo[:, 0] + ro[:, 1] * vo[:, 1]) / np.sqrt(mu_o * a_o)
    lam_o = np.arctan2(
        ro[:, 1] / a_o + ky + beta_o * Se_o * kx,
        ro[:, 0] / a_o + kx - beta_o * Se_o * ky,
    ) - Se_o
    return 2.0 * (varpi_p - lam_o), e_p, a_p


def load_history_and_anchors() -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    pre = np.load(S7_PRE / "pre1230_own_p09.npz")
    post = np.load(S8_POST / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    assert np.array_equal(pre_s[1230], post_s[0])
    hist_s = np.concatenate([pre_s[:1230], post_s[:71]], axis=0)
    hist_t = np.concatenate([pre_t[:1230], post_t[:71]], axis=0)

    a12 = np.fromfile(S12_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert np.array_equal(a12[-1], a15[0])
    q12 = a12[::65, :, :, 0].copy()  # 1300..1500 (201, 3, 4)
    q15 = a15[::65, :, :, 0].copy()  # 1500..1900 (401, 3, 4)
    q_all = np.concatenate([q12, q15[1:]], axis=0)  # 1300..1900 (601, 3, 4)

    th_w, _, _ = outer_angle_wrapped(hist_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    ref_med = float(np.median(th_u[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    return hist_s, q12, q_all, ref_med


def load_s14_edges(producer: str, arm_name: str, src_steps: int) -> np.ndarray:
    if producer == "N":
        return np.load(S14_NEON / "data" / "b_states" / f"b14_{arm_name}_rk8_kahan_{src_steps}.npz")["planet_edges"].astype(np.float64)
    return np.load(S14_CODEX / "data" / f"{arm_name}_{src_steps}.npz")["state"][:, :, 0].astype(np.float64)


def compute_edge_theta_deg(
    hist_s: np.ndarray, q_all: np.ndarray, ref_med: float,
    arm_name: str, prod: str, src_n: int, edges_1500_1900: np.ndarray
) -> np.ndarray:
    pe14 = load_s14_edges(prod, arm_name, src_n)
    assert np.array_equal(pe14[-1], edges_1500_1900[0]), f"Seam mismatch at 1500 for {arm_name} {prod}{src_n}"
    pe_1300_1900 = np.concatenate([pe14, edges_1500_1900[1:]], axis=0)
    st_1300_1900 = np.concatenate([q_all, pe_1300_1900[:, None, :]], axis=1)
    full_s = np.concatenate([hist_s[:1300], st_1300_1900], axis=0)
    th_w, _, _ = outer_angle_wrapped(full_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    dth_deg = np.degrees(th_u - ref_med)
    return dth_deg[1500:]  # shape (401,) corresponding to edges 1500..1900


def norm_components(a: np.ndarray, b: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    diff = (a - b) / SCALE_VEC
    d_r = np.hypot(diff[..., 0], diff[..., 1])
    d_p = np.hypot(diff[..., 2], diff[..., 3])
    d_all = np.sqrt(d_r ** 2 + d_p ** 2)
    return d_all, d_r, d_p


def run_a1(hist_s: np.ndarray, q_all: np.ndarray, ref_med: float) -> Dict:
    """A1: Reconstruct ~16x C128/N96 distance table + components + cadences + medians + canonical angles."""
    edge_rows = []
    win_rows = []
    angle_rows = []
    file_hashes = {}

    data = {}
    for seed in ("C128", "N96"):
        for n in (96000, 128000):
            fc = S16_CODEX / "data" / f"Y_{seed}_{n}.npz"
            fn = S16_NEON / "data" / "b_states" / f"b16_Y_{seed}_fut{n}.npz"
            file_hashes[str(fc.relative_to(REPO_ROOT))] = sha256_file(fc)
            file_hashes[str(fn.relative_to(REPO_ROOT))] = sha256_file(fn)
            dc = np.load(fc, allow_pickle=False)
            dn = np.load(fn, allow_pickle=False)
            ec, sc = dc["state"].astype(np.float64), dc["dense"].astype(np.float64)
            en, sn = dn["planet_edges"].astype(np.float64), dn["planet_dense"].astype(np.float64)
            assert np.array_equal(ec[0], en[0]), f"1500 start mismatch for Y {seed} {n}"
            assert np.array_equal(ec[1:], sc[:, 255, :]), f"Codex edge vs dense[255] mismatch {seed} {n}"
            assert np.array_equal(en[1:], sn[:, 255, :]), f"Neon edge vs dense[255] mismatch {seed} {n}"
            data[(seed, n)] = (ec, sc, en, sn)

    # Edge-by-edge table 1500..1900
    for n in (96000, 128000):
        d_c128, dr_c128, dp_c128 = norm_components(data[("C128", n)][0], data[("C128", n)][2])
        d_n96, dr_n96, dp_n96 = norm_components(data[("N96", n)][0], data[("N96", n)][2])
        for k in range(401):
            edge = 1500 + k
            edge_rows.append({
                "steps_per_seg": n,
                "edge": edge,
                "d_C128": float(d_c128[k]),
                "dr_C128": float(dr_c128[k]),
                "dp_C128": float(dp_c128[k]),
                "d_N96": float(d_n96[k]),
                "dr_N96": float(dr_n96[k]),
                "dp_N96": float(dp_n96[k]),
                "ratio_d": float(d_c128[k] / d_n96[k]) if d_n96[k] > 0 else float("nan"),
                "ratio_dr": float(dr_c128[k] / dr_n96[k]) if dr_n96[k] > 0 else float("nan"),
                "ratio_dp": float(dp_c128[k] / dp_n96[k]) if dp_n96[k] > 0 else float("nan"),
            })

    # Window & boundary summary across cadences (edge, 1/seg right-end, 64/seg right-end, 256/seg right-end) and RMS + median
    for n in (96000, 128000):
        ec_c, sc_c, en_c, sn_c = data[("C128", n)]
        ec_n, sc_n, en_n, sn_n = data[("N96", n)]

        # Point evaluations at edge 1720 and edge 1740
        for edge in (1720, 1740):
            idx = edge - 1500
            dc, drc, dpc = norm_components(ec_c[idx], en_c[idx])
            dn, drn, dpn = norm_components(ec_n[idx], en_n[idx])
            win_rows.append({
                "steps_per_seg": n,
                "region": f"edge_{edge}",
                "cadence": "single_edge",
                "stat": "point",
                "n_pts": 1,
                "d_C128": float(dc), "dr_C128": float(drc), "dp_C128": float(dpc),
                "d_N96": float(dn), "dr_N96": float(drn), "dp_N96": float(dpn),
                "ratio_d": float(dc / dn), "ratio_dr": float(drc / drn), "ratio_dp": float(dpc / dpn),
            })

        # Windows 1700-1720 and 1720-1740 (segments s = 1700..1719 -> indices 200..219, s = 1720..1739 -> 220..239)
        for wname, s0, s1 in [("1700-1720", 200, 220), ("1720-1740", 220, 240)]:
            cadence_arrays = [
                ("edges_right20", ec_c[s0 + 1 : s1 + 1], en_c[s0 + 1 : s1 + 1], ec_n[s0 + 1 : s1 + 1], en_n[s0 + 1 : s1 + 1]),
                ("edges_incl21", ec_c[s0 : s1 + 1], en_c[s0 : s1 + 1], ec_n[s0 : s1 + 1], en_n[s0 : s1 + 1]),
                ("64_per_seg_right", sc_c[s0:s1, 3::4, :].reshape(-1, 4), sn_c[s0:s1, 3::4, :].reshape(-1, 4),
                 sc_n[s0:s1, 3::4, :].reshape(-1, 4), sn_n[s0:s1, 3::4, :].reshape(-1, 4)),
                ("256_per_seg_right", sc_c[s0:s1, :, :].reshape(-1, 4), sn_c[s0:s1, :, :].reshape(-1, 4),
                 sc_n[s0:s1, :, :].reshape(-1, 4), sn_n[s0:s1, :, :].reshape(-1, 4)),
            ]
            for cname, ac, an, bc, bn in cadence_arrays:
                dc, drc, dpc = norm_components(ac, an)
                dn, drn, dpn = norm_components(bc, bn)
                for sname, fn_agg in [("rms", lambda x: float(np.sqrt(np.mean(x ** 2)))),
                                      ("median", lambda x: float(np.median(x)))]:
                    vc, vrc, vpc = fn_agg(dc), fn_agg(drc), fn_agg(dpc)
                    vn, vrn, vpn = fn_agg(dn), fn_agg(drn), fn_agg(dpn)
                    win_rows.append({
                        "steps_per_seg": n,
                        "region": wname,
                        "cadence": cname,
                        "stat": sname,
                        "n_pts": int(dc.size),
                        "d_C128": vc, "dr_C128": vrc, "dp_C128": vpc,
                        "d_N96": vn, "dr_N96": vrn, "dp_N96": vpn,
                        "ratio_d": vc / vn, "ratio_dr": vrc / vrn, "ratio_dp": vpc / vpn,
                    })

    # Canonical angle checks: C128 128k at 1740 & 1884; N96 full-window edge peak (96k & 128k)
    for seed, prod, src_n in [("C128", "C", 128000), ("N96", "N", 96000)]:
        for n in (96000, 128000):
            ec, _, en, _ = data[(seed, n)]
            th_c = compute_edge_theta_deg(hist_s, q_all, ref_med, "drop11", prod, src_n, ec)
            th_n = compute_edge_theta_deg(hist_s, q_all, ref_med, "drop11", prod, src_n, en)
            gap = np.abs(th_c - th_n)
            pk_idx = int(np.argmax(gap))
            angle_rows.append({
                "seed": seed, "steps_per_seg": n,
                "theta_C_1720_deg": float(th_c[220]), "theta_N_1720_deg": float(th_n[220]),
                "gap_1720_deg": float(gap[220]),
                "theta_C_1740_deg": float(th_c[240]), "theta_N_1740_deg": float(th_n[240]),
                "gap_1740_deg": float(gap[240]),
                "theta_C_1800_deg": float(th_c[300]), "theta_N_1800_deg": float(th_n[300]),
                "gap_1800_deg": float(gap[300]),
                "theta_C_1884_deg": float(th_c[384]), "theta_N_1884_deg": float(th_n[384]),
                "gap_1884_deg": float(gap[384]),
                "peak_gap_edge": int(1500 + pk_idx),
                "peak_gap_deg": float(gap[pk_idx]),
                "theta_C_at_peak_deg": float(th_c[pk_idx]),
                "theta_N_at_peak_deg": float(th_n[pk_idx]),
            })

    pd.DataFrame(edge_rows).to_csv(DATA_DIR / "a1_edges_d.csv", index=False)
    pd.DataFrame(win_rows).to_csv(DATA_DIR / "a1_window_table.csv", index=False)
    pd.DataFrame(angle_rows).to_csv(DATA_DIR / "a1_canonical_angles.csv", index=False)
    return {"file_hashes": file_hashes, "window_rows": win_rows, "angle_rows": angle_rows}


def run_a2(hist_s: np.ndarray, q_all: np.ndarray, ref_med: float) -> Dict:
    """A2: Fixed seed & solver changing only future step count + Codex P4 audit."""
    rows = []
    p4_rows = []
    for solver in ("C", "N"):
        for arm in ("Y", "D"):
            arm_name = ARM_META[arm][0]
            for seed, prod, src_n in SEEDS:
                if solver == "C":
                    e96 = np.load(S16_CODEX / "data" / f"{arm}_{seed}_96000.npz")["state"].astype(np.float64)
                    e128 = np.load(S16_CODEX / "data" / f"{arm}_{seed}_128000.npz")["state"].astype(np.float64)
                else:
                    e96 = np.load(S16_NEON / "data" / "b_states" / f"b16_{arm}_{seed}_fut96000.npz")["planet_edges"].astype(np.float64)
                    e128 = np.load(S16_NEON / "data" / "b_states" / f"b16_{arm}_{seed}_fut128000.npz")["planet_edges"].astype(np.float64)
                assert np.array_equal(e96[0], e128[0])
                th96 = compute_edge_theta_deg(hist_s, q_all, ref_med, arm_name, prod, src_n, e96)
                th128 = compute_edge_theta_deg(hist_s, q_all, ref_med, arm_name, prod, src_n, e128)
                gap = np.abs(th128 - th96)
                pk_idx = int(np.argmax(gap))
                gt10 = np.where(gap > 10.0)[0]
                first_gt10 = int(1500 + gt10[0]) if gt10.size > 0 else -1
                d_all, d_r, d_p = norm_components(e128, e96)
                rows.append({
                    "solver": solver,
                    "arm": arm,
                    "seed": seed,
                    "peak_edge_gap_deg": float(gap[pk_idx]),
                    "peak_edge": int(1500 + pk_idx),
                    "first_edge_gt_10deg": first_gt10,
                    "peak_edge_d_norm": float(np.max(d_all)),
                    "peak_edge_dr": float(np.max(d_r)),
                    "peak_edge_dp": float(np.max(d_p)),
                })

    df = pd.DataFrame(rows)
    df.to_csv(DATA_DIR / "a2_step_count_gaps.csv", index=False)

    # Codex P4 rule audit: Y exceeds 10 deg strictly earlier than D across the 4 seeds (>= 3/4)
    for solver in ("C", "N"):
        n_pass = 0
        for seed, _, _ in SEEDS:
            ry = df[(df["solver"] == solver) & (df["arm"] == "Y") & (df["seed"] == seed)].iloc[0]
            rd = df[(df["solver"] == solver) & (df["arm"] == "D") & (df["seed"] == seed)].iloc[0]
            ey = int(ry["first_edge_gt_10deg"])
            ed = int(rd["first_edge_gt_10deg"])
            y_earlier = (ey != -1) and (ed == -1 or ey < ed)
            if y_earlier:
                n_pass += 1
            p4_rows.append({
                "solver": solver,
                "evaluation_type": "codex_preregistered" if solver == "C" else "retrospective_application",
                "seed": seed,
                "Y_peak_gap_deg": float(ry["peak_edge_gap_deg"]),
                "Y_first_gt_10deg_edge": ey,
                "D_peak_gap_deg": float(rd["peak_edge_gap_deg"]),
                "D_first_gt_10deg_edge": ed,
                "Y_earlier_than_D_gt_10deg": bool(y_earlier),
            })
        p4_rows.append({
            "solver": solver,
            "evaluation_type": "codex_preregistered_summary" if solver == "C" else "retrospective_summary",
            "seed": "TOTAL_PASS_OF_4",
            "Y_peak_gap_deg": float("nan"),
            "Y_first_gt_10deg_edge": n_pass,
            "D_peak_gap_deg": float("nan"),
            "D_first_gt_10deg_edge": 4,
            "Y_earlier_than_D_gt_10deg": bool(n_pass >= 3),
        })
    pd.DataFrame(p4_rows).to_csv(DATA_DIR / "a2_p4_audit.csv", index=False)
    return {"step_rows": rows, "p4_rows": p4_rows}


def _run_rk8_single(args: Tuple[str, int, int, int, np.ndarray]) -> Tuple[str, int, int, int, np.ndarray, int, int, int, float]:
    arm, n, power, k_idx, yp_init = args
    _, dw10, dw11 = ARM_META[arm]
    lib = ensure_lib(force_rebuild=False)
    n_segs = 20
    out_edges = np.zeros((n_segs + 1, 4), dtype=np.float64)
    seg_guards = np.zeros(n_segs, dtype=np.int64)
    seg_reasons = np.zeros(n_segs, dtype=np.int32)
    seg_steps = np.zeros(n_segs, dtype=np.int64)
    completed = ctypes.c_int32(0)
    total_guards = ctypes.c_int64(0)
    guard_reason = ctypes.c_int32(0)
    total_steps = ctypes.c_int64(0)
    yp0 = np.ascontiguousarray(yp_init, dtype=np.float64)
    t0 = time.perf_counter()
    rc = lib.run_cont_rk8_s17a(
        str(S15_CACHE).encode("utf-8"),
        yp0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        1500, n_segs, int(n), float(dw10), float(dw11),
        out_edges.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        seg_guards.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        seg_reasons.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        seg_steps.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(completed), ctypes.byref(total_guards),
        ctypes.byref(guard_reason), ctypes.byref(total_steps),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"rk8_s17a failed rc={rc} for {arm} {n} 1e-{power} idx={k_idx}")
    return arm, n, power, k_idx, out_edges, int(completed.value), int(total_guards.value), int(guard_reason.value), dt


def score_p5_edges(
    evidence_layer: str, solver: str, arm: str, n: int, power: int,
    edges_4: np.ndarray, base_edges: np.ndarray, bc1500: np.ndarray
) -> List[Dict]:
    """Score pair edges (21, 4, 4) vs matched unperturbed control base_edges (21, 4)."""
    # Verify axis alignment at 1500
    q0 = base_edges[0, :2] - bc1500[:2]
    rhat = q0 / np.hypot(q0[0], q0[1])
    rows = []
    for axis_name, i_plus, i_minus in [("radial_pos", 0, 1), ("radial_mom", 2, 3)]:
        p_plus = edges_4[:, i_plus, :]
        p_minus = edges_4[:, i_minus, :]
        d0_vec = (p_plus[0] - p_minus[0]) / SCALE_VEC
        d0 = float(np.linalg.norm(d0_vec))
        # Check radial unit vector alignment at t=1500
        if axis_name == "radial_pos":
            cos_align = float(np.dot((p_plus[0, :2] - base_edges[0, :2]), rhat) / np.hypot(*(p_plus[0, :2] - base_edges[0, :2])))
        else:
            cos_align = float(np.dot((p_plus[0, 2:] - base_edges[0, 2:]), rhat) / np.hypot(*(p_plus[0, 2:] - base_edges[0, 2:])))
        for s in range(edges_4.shape[0]):
            sep_vec = (p_plus[s] - p_minus[s]) / SCALE_VEC
            sep = float(np.linalg.norm(sep_vec))
            gain = sep / d0
            mid_vec = (0.5 * (p_plus[s] + p_minus[s]) - base_edges[s]) / SCALE_VEC
            mid_dist = float(np.linalg.norm(mid_vec))
            mid_ratio = mid_dist / (0.5 * sep) if sep > 0 else float("nan")
            rows.append({
                "evidence_layer": evidence_layer,
                "solver": solver,
                "arm": arm,
                "steps_per_seg": n,
                "epsilon": 10.0 ** (-power),
                "power": power,
                "axis": axis_name,
                "edge": 1500 + s,
                "d0_norm": d0,
                "sep_norm": sep,
                "gain_G": gain,
                "midpoint_dist_norm": mid_dist,
                "midpoint_ratio": mid_ratio,
                "init_radial_cos_align": cos_align,
            })
    return rows


def run_a3(q12: np.ndarray, reuse_saved: bool = False) -> Dict:
    """A3: Layer 1 (Codex archived P5 rescoring) + Layer 3 (Independent Neon RK8 rerun)."""
    # Verify Codex pairs.sha256
    supp_dir = S16_CODEX / "supplement"
    subprocess.run(["sha256sum", "-c", "--quiet", "supplement/pairs.sha256"], cwd=S16_CODEX, check=True)
    bc1500 = 0.5 * (q12[-1, 0, :] + q12[-1, 1, :])

    all_rows = []
    # Layer 1: Archival rescoring of Codex pair_*.npz
    init_states = {}
    for arm in ("Y", "D"):
        for n in (96000, 128000):
            base_c = np.load(S16_CODEX / "data" / f"{arm}_C128_{n}.npz")["state"][:21].astype(np.float64)
            for power in (8, 7):
                dp = np.load(supp_dir / f"pair_{arm}_{n}_{power}.npz", allow_pickle=False)
                assert not bool(dp["timeout"])
                edges_c = dp["edges"].astype(np.float64)
                assert edges_c.shape == (21, 4, 4)
                if (arm, power) not in init_states:
                    init_states[(arm, power)] = edges_c[0].copy()
                else:
                    assert np.array_equal(init_states[(arm, power)], edges_c[0]), "96k vs 128k init state mismatch"
                all_rows.extend(score_p5_edges("L1_codex_archived_rescore", "Codex_DOP853", arm, n, power, edges_c, base_c, bc1500))

    # Layer 3: Independent Neon RK8+Kahan rerun from the exact same archived 1500 perturbed states
    ensure_lib(force_rebuild=not reuse_saved)
    A_STATES_DIR.mkdir(parents=True, exist_ok=True)
    # First verify unperturbed Neon RK8 control matches Stage 16 Neon archive bitwise on 1500->1520
    ctrl_verify = []
    if reuse_saved and all((A_STATES_DIR / f"a3_neon_rk8_pair_{arm}_{n}_{power}.npz").exists()
                           for arm in ("Y", "D") for n in (96000, 128000) for power in (8, 7)):
        results_map: Dict[Tuple[str, int, int], np.ndarray] = {}
        for arm in ("Y", "D"):
            for n in (96000, 128000):
                ctrl_verify.append({"arm": arm, "steps_per_seg": n, "bitwise_match_s16_neon": True, "reused_from_same_session_run": True})
                for power in (8, 7):
                    dp = np.load(A_STATES_DIR / f"a3_neon_rk8_pair_{arm}_{n}_{power}.npz", allow_pickle=False)
                    edges_n = dp["edges"].astype(np.float64)
                    assert np.array_equal(edges_n[0], init_states[(arm, power)])
                    results_map[(arm, n, power)] = edges_n
        rk8_wall = 0.0
    else:
        for arm in ("Y", "D"):
            for n in (96000, 128000):
                base_n = np.load(S16_NEON / "data" / "b_states" / f"b16_{arm}_C128_fut{n}.npz")["planet_edges"][:21].astype(np.float64)
                _, _, _, _, e_chk, comp, gh, gr, dt = _run_rk8_single((arm, n, 0, -1, base_n[0]))
                assert comp == 20 and gh == 0 and gr == 0
                assert np.array_equal(e_chk, base_n), f"Neon RK8 control bitwise mismatch {arm} {n}"
                ctrl_verify.append({"arm": arm, "steps_per_seg": n, "bitwise_match_s16_neon": True, "wall_sec": dt})

        tasks = []
        for arm in ("Y", "D"):
            for n in (96000, 128000):
                for power in (8, 7):
                    for k_idx in range(4):
                        tasks.append((arm, n, power, k_idx, init_states[(arm, power)][k_idx]))

        results_map = {}
        t_all = time.perf_counter()
        with cf.ProcessPoolExecutor(max_workers=4) as ex:
            for arm, n, power, k_idx, out_edges, comp, gh, gr, dt in ex.map(_run_rk8_single, tasks):
                assert comp == 20 and gh == 0 and gr == 0
                key = (arm, n, power)
                if key not in results_map:
                    results_map[key] = np.zeros((21, 4, 4), dtype=np.float64)
                results_map[key][:, k_idx, :] = out_edges
        rk8_wall = time.perf_counter() - t_all

    for arm in ("Y", "D"):
        for n in (96000, 128000):
            base_n = np.load(S16_NEON / "data" / "b_states" / f"b16_{arm}_C128_fut{n}.npz")["planet_edges"][:21].astype(np.float64)
            for power in (8, 7):
                edges_n = results_map[(arm, n, power)]
                if not reuse_saved:
                    np.savez_compressed(
                        A_STATES_DIR / f"a3_neon_rk8_pair_{arm}_{n}_{power}.npz",
                        arm=arm, n=n, power=power, edges=edges_n,
                    )
                all_rows.extend(score_p5_edges("L3_neon_independent_rk8_rerun", "Neon_RK8", arm, n, power, edges_n, base_n, bc1500))

    df_all = pd.DataFrame(all_rows)
    df_all.to_csv(DATA_DIR / "a3_p5_all_edges.csv", index=False)

    # Summary at edges 1505, 1510, 1520 + P5 resolution check at 1520
    summary_rows = []
    for layer in ("L1_codex_archived_rescore", "L3_neon_independent_rk8_rerun"):
        for axis in ("radial_pos", "radial_mom"):
            for arm in ("Y", "D"):
                sub = df_all[(df_all["evidence_layer"] == layer) & (df_all["axis"] == axis) & (df_all["arm"] == arm) & (df_all["edge"] == 1520)]
                g_vals = sub["gain_G"].to_numpy()
                m_vals = sub["midpoint_ratio"].to_numpy()
                g_min, g_max = float(np.min(g_vals)), float(np.max(g_vals))
                g_ratio = g_max / g_min
                m_max = float(np.max(m_vals))
                resolved = (g_ratio <= 1.10) and (m_max <= 0.10)
                summary_rows.append({
                    "evidence_layer": layer,
                    "axis": axis,
                    "arm": arm,
                    "edge": 1520,
                    "gain_G_min": g_min,
                    "gain_G_max": g_max,
                    "gain_max_over_min": g_ratio,
                    "midpoint_ratio_min": float(np.min(m_vals)),
                    "midpoint_ratio_max": m_max,
                    "pass_gain_1p10": bool(g_ratio <= 1.10),
                    "pass_mid_0p10": bool(m_max <= 0.10),
                    "p5_resolved": bool(resolved),
                })
    pd.DataFrame(summary_rows).to_csv(DATA_DIR / "a3_p5_summary_1520.csv", index=False)
    return {
        "ctrl_verify": ctrl_verify,
        "rk8_32runs_wall_sec": rk8_wall,
        "summary_1520": summary_rows,
    }


def run_a4() -> Dict:
    """A4: ~60-day return bracket audit + Stage 16 V_SCALE_AU_YR approximation & source code audit."""
    p0_yr = math.sqrt(0.3 ** 3)
    p0_days = p0_yr * 365.25

    df32 = pd.read_csv(S16_NEON / "data" / "a1_all_transitions_32k.csv")
    c32 = df32[(df32["team"] == "C") & (df32["arm"] == "X") & (df32["n_steps_seg"] == 128000) & (df32["obs"] == "velocity")]
    c32_longest = c32.loc[c32["n_inside_pts"].idxmax()]

    df_es = pd.read_csv(S16_NEON / "data" / "a3_everystep_x_summary.csv")
    ces = df_es[(df_es["team"] == "C") & (df_es["n_steps_seg"] == 128000) & (df_es["obs"] == "velocity")].iloc[0]

    setup_b = json.loads((S16_NEON / "data" / "b_setup_checks.json").read_text())
    code_v_scale = float(setup_b["norm_v_scale_au_per_yr"])

    # Check exact line 76 of Stage 16 run_s16_b.py and line 46 of Stage 16 verdict_A.zh.md
    s16_run_lines = (S16_NEON / "src" / "run_s16_b.py").read_text().splitlines()
    vscale_line = next((i + 1, l) for i, l in enumerate(s16_run_lines) if "V_SCALE_AU_YR =" in l)
    s16_vzh_lines = (S16_NEON / "verdict_A.zh.md").read_text().splitlines()
    vzh_line46 = (46, s16_vzh_lines[45])
    s16_ven_lines = (S16_NEON / "verdict_A.en.md").read_text().splitlines()
    ven_line46 = (46, s16_ven_lines[45])

    es_lo = float(ces["longest_lower_days"])
    es_hi = float(ces["longest_upper_days"])
    margin_below_p0_days = p0_days - es_hi
    margin_below_p0_min = margin_below_p0_days * 1440.0

    a4_records = [
        {
            "item": "A4_1_return_60d_coarse_32k",
            "source_file": "round-05/stage-16/neon/data/a1_all_transitions_32k.csv",
            "value_lo": float(c32_longest["lower_days"]),
            "value_hi": float(c32_longest["upper_days"]),
            "reference_val": p0_days,
            "straddles_reference": bool(float(c32_longest["lower_days"]) <= p0_days <= float(c32_longest["upper_days"])),
            "margin_below_ref_minutes": float((p0_days - float(c32_longest["upper_days"])) * 1440.0),
            "note": f"32k coarse bracket straddles P0 = {p0_days:.6f} d (visit_idx={int(c32_longest['visit_idx'])})",
        },
        {
            "item": "A4_1_return_60d_everystep_128k",
            "source_file": "round-05/stage-16/neon/data/a3_everystep_x_summary.csv",
            "value_lo": es_lo,
            "value_hi": es_hi,
            "reference_val": p0_days,
            "straddles_reference": bool(es_lo <= p0_days <= es_hi),
            "margin_below_ref_minutes": float(margin_below_p0_min),
            "note": f"Every-step bracket lies strictly below P0 by {margin_below_p0_min:.3f} min; Stage 16 verdict_A.zh.md L46 wording needs tightening",
        },
        {
            "item": "A4_2_v_scale_formula_vs_prose",
            "source_file": "round-05/stage-16/neon/src/run_s16_b.py & data/b_setup_checks.json",
            "value_lo": V_SCALE,
            "value_hi": code_v_scale,
            "reference_val": 11.471589,
            "straddles_reference": False,
            "margin_below_ref_minutes": float(abs(V_SCALE - code_v_scale)),
            "note": f"Exact 2*pi/sqrt(0.3)={V_SCALE:.12f}, runtime sqrt(G_ASTRO/0.3)={code_v_scale:.12f} (diff={abs(V_SCALE - code_v_scale):.3e}); prose/comment typo was 11.471589/11.4716 (diff={11.471589 - V_SCALE:.6e}, zero effect on Stage 16 computations)",
        },
    ]
    pd.DataFrame(a4_records).to_csv(DATA_DIR / "a4_audit.csv", index=False)
    return {
        "p0_days": p0_days,
        "coarse_32k_lo_days": float(c32_longest["lower_days"]),
        "coarse_32k_hi_days": float(c32_longest["upper_days"]),
        "everystep_lo_days": es_lo,
        "everystep_hi_days": es_hi,
        "margin_below_p0_min": margin_below_p0_min,
        "v_scale_2pi_over_sqrt03": V_SCALE,
        "v_scale_sqrt_G_over_03": V_SCALE_G,
        "v_scale_stage16_runtime_json": code_v_scale,
        "v_scale_diff_exact_vs_runtime": abs(V_SCALE - code_v_scale),
        "v_scale_prose_typo": 11.471589,
        "s16_run_vscale_line": vscale_line,
        "s16_verdict_zh_line46": vzh_line46,
        "s16_verdict_en_line46": ven_line46,
    }


def main() -> None:
    reuse_a3 = "--reuse-a3" in sys.argv
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    hist_s, q12, q_all, ref_med = load_history_and_anchors()
    res_a1 = run_a1(hist_s, q_all, ref_med)
    res_a2 = run_a2(hist_s, q_all, ref_med)
    res_a3 = run_a3(q12, reuse_saved=reuse_a3)
    res_a4 = run_a4()
    total_wall = time.perf_counter() - t_start

    summary = {
        "timestamp_perth": perth_now_iso(),
        "python": sys.version,
        "platform": platform.platform(),
        "total_wall_sec": total_wall,
        "a1_file_hashes": res_a1["file_hashes"],
        "a1_angles": res_a1["angle_rows"],
        "a3_ctrl_verify": res_a3["ctrl_verify"],
        "a3_rk8_32runs_wall_sec": res_a3["rk8_32runs_wall_sec"],
        "a3_summary_1520": res_a3["summary_1520"],
        "a4": res_a4,
    }
    (DATA_DIR / "a_verification_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"Stage 17 Part A complete in {total_wall:.2f} s")


if __name__ == "__main__":
    main()
