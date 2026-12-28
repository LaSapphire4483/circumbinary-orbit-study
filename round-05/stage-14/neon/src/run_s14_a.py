#!/usr/bin/env python3
"""
Round 05 Stage 14 Part A (Neon Independent Audit of Stage 13 Archive 4fc7101)

Modes:
  check    : Verify Stage 13 Codex/Neon/Cross-review manifests, Stage 12 & 13 shared manifests,
             and all 200 cached .cells files.
  rescore  : Independently read & rescore ALL 32 raw Stage 13 continuations (16 Codex + 16 Neon)
             using Neon's own reader & scorer BEFORE comparing against cross-review tables.
             Produces:
               - data/a_32_rescore.csv
               - data/a1_crossover_did.csv
               - data/a1_single_factor.csv
               - data/a2_closer_starts.csv
               - data/a3_compensation_limits.csv
               - data/a3_k_sets.json
  replay   : In an isolated scratch copy of round-05/stage-13/codex (old data/ moved aside,
             fresh empty data/, EP12/CACHE12/SRC12 set), run integrate.preflight() and
             integrate.job((n, 1, deadline)) for n in (96000, 128000), replaying all 8 Codex
             continuations receiving NP and NK. Compares state (200x4), dense (199x64x4), and
             records (199x3) bit-for-bit vs archived files and logs first differences if any.
             Produces:
               - data/a4_codex_replay.csv
               - data/a4_replay_log.txt
               - data/a4_replay_states/codex_s13_replay_{seed}_{add}_{n}.npz
  all      : Run check, rescore, replay in sequence.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import ctypes
import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE14_DIR = REPO_ROOT / "round-05" / "stage-14" / "neon"
DATA_DIR = STAGE14_DIR / "data"
REPLAY_STATES_DIR = DATA_DIR / "a4_replay_states"

S12_SHARED_DIR = REPO_ROOT / "round-05" / "stage-12" / "shared"
S12_CODEX_DIR = REPO_ROOT / "round-05" / "stage-12" / "codex"
S13_SHARED_DIR = REPO_ROOT / "round-05" / "stage-13" / "shared"
S13_CODEX_DIR = REPO_ROOT / "round-05" / "stage-13" / "codex"
S13_NEON_DIR = REPO_ROOT / "round-05" / "stage-13" / "neon"
S13_XREV_DIR = REPO_ROOT / "round-05" / "stage-13" / "cross-review"
S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

# Use Neon's sealed Stage 13 C source solely for independent physical-velocity gradient evaluation
S13_NEON_C = S13_NEON_DIR / "src" / "restart_rk8_s13b.c"
SCRATCH_ROOT = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s14_a"
)
SCRATCH_SO = SCRATCH_ROOT / "libeval_s14a.so"
DEFAULT_CACHE = Path("/tmp/s12_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
SEG_1230 = 1230
SEG_1300 = 1300
SEG_1301 = 1301


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_eval_lib() -> ctypes.CDLL:
    SCRATCH_ROOT.mkdir(parents=True, exist_ok=True)
    if not SCRATCH_SO.exists():
        cmd = [
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra",
            "-shared", "-fPIC", str(S13_NEON_C), "-lm", "-o", str(SCRATCH_SO),
        ]
        subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(SCRATCH_SO))
    lib.eval_point_s13b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s13b_d.restype = None
    return lib


def load_common_history_and_edges() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    pre = np.load(S7_PRE_DIR / "pre1230_own_p09.npz")
    post = np.load(S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    assert np.array_equal(pre_s[SEG_1230], post_s[0])
    hist_s = np.concatenate([pre_s[:SEG_1230], post_s], axis=0)
    hist_t = np.concatenate([pre_t[:SEG_1230], post_t], axis=0)

    anchors = np.fromfile(S12_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert anchors.shape == (13001, 3, 4, 2)
    q64_edges = anchors[::65, :, :, 0].copy()  # 201 edges: 1300..1500
    assert np.array_equal(q64_edges[0], hist_s[SEG_1300, :3, :])
    return hist_s, hist_t, q64_edges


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


def score_edge1301_path(
    hist_s: np.ndarray, hist_t: np.ndarray, q64_edges: np.ndarray,
    planet_edges_1301_1500: np.ndarray, lib: ctypes.CDLL
) -> Dict[str, object]:
    """Independent Neon scorer on edges 1301..1500 spliced onto common history through 1300."""
    n_pts = len(planet_edges_1301_1500)
    assert n_pts == 200
    post_s = np.empty((n_pts, 4, 4), dtype=np.float64)
    post_s[:, :3, :] = q64_edges[1:1 + n_pts]
    post_s[:, 3, :] = planet_edges_1301_1500

    post_t = H_SEG * np.arange(SEG_1301, SEG_1301 + n_pts, dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_1300 + 1], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_1300 + 1], post_t], axis=0)

    def _score_one(s_all: np.ndarray) -> Dict[str, object]:
        th_w, e_p, a_p = outer_angle_wrapped(s_all)
        inc = np.diff(th_w)
        th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
        ref_med = float(np.median(th_u[(full_t >= 6000.0) & (full_t <= 12000.0)]))
        dth = np.degrees(th_u - ref_med)

        m6k = full_t >= 6000.0
        above = m6k & (np.abs(dth) > 180.0)
        hits = np.flatnonzero(above)
        crossed = len(hits) > 0

        med3 = np.full_like(dth, np.nan)
        for j in range(1, len(dth) - 1):
            med3[j] = float(np.median(dth[j - 1:j + 2]))
        hits_m3 = np.flatnonzero(m6k & np.isfinite(med3) & (np.abs(med3) > 180.0))
        first_m3 = int(hits_m3[0]) if len(hits_m3) > 0 else -1

        if crossed:
            k0 = int(hits[0])
            cdir = 1 if dth[k0] > 0.0 else -1
            first_3c = -1
            for idx in range(k0, len(above) - 2):
                if above[idx] and above[idx + 1] and above[idx + 2]:
                    first_3c = idx
                    break
            ret_edges = [int(idx) for idx in range(k0 + 1, len(above)) if (not above[idx]) and above[idx - 1]]
            reexit_edges = [int(idx) for idx in range(k0 + 1, len(above)) if above[idx] and (not above[idx - 1])]
        else:
            k0, cdir, first_3c, ret_edges, reexit_edges = -1, 0, -1, [], []

        dth_post = dth[SEG_1301:]
        e_post = e_p[SEG_1301:]
        a_post = a_p[SEG_1301:]
        pk_i = int(np.argmax(np.abs(dth_post)))
        esc_mask = (~np.isfinite(a_post)) | (a_post <= 0.0) | (a_post > 5.0) | (e_post >= 1.0)
        escaped = bool(np.any(esc_mask))
        esc_edge = int(SEG_1301 + int(np.flatnonzero(esc_mask)[0])) if escaped else -1

        return {
            "raw": k0,
            "sign": cdir,
            "med3": first_m3,
            "persist3": first_3c,
            "n_returns": len(ret_edges),
            "return_edges": ret_edges,
            "reexit_edges": reexit_edges,
            "theta_1422": float(dth[1422]),
            "theta_1423": float(dth[1423]),
            "theta_1424": float(dth[1424]),
            "theta_1425": float(dth[1425]),
            "theta_1426": float(dth[1426]),
            "theta_1500": float(dth[1500]),
            "peak_abs_deg": float(abs(dth_post[pk_i])),
            "peak_edge": int(SEG_1301 + pk_i),
            "e_peak": float(np.nanmax(e_post)),
            "escaped": escaped,
            "escape_edge": esc_edge,
            "cutoff_raw": 1500,
            "cutoff_med3": 1499,
            "cutoff_persist3": 1498,
            "cutoff_phys": 1500,
            "dth_post": dth_post,
        }

    can = _score_one(full_s)
    phys_post = post_s.copy()
    for idx in range(n_pts):
        st = post_s[idx]
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        hmod = ctypes.c_double(0.0)
        grad = (ctypes.c_double * 4)()
        lib.eval_point_s13b_d(qx, qy, px, py, a_b, lam_b, -1.0, ctypes.byref(hmod), grad)
        phys_post[idx, 3, 2] += float(grad[2])
        phys_post[idx, 3, 3] += float(grad[3])
    phys = _score_one(np.concatenate([hist_s[:SEG_1300 + 1], phys_post], axis=0))
    can["phys_raw"] = phys["raw"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["phys_n_returns"] = phys["n_returns"]
    can["max_abs_phys_minus_can_deg"] = float(np.max(np.abs(phys["dth_post"] - can["dth_post"])))
    return can


def circular_distance_deg(a_deg: float, b_deg: float) -> float:
    diff = (a_deg - b_deg + 180.0) % 360.0 - 180.0
    return abs(diff)


def mode_check(cache_dir: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    checks = [
        ("s13_codex_manifest", S13_CODEX_DIR, "MANIFEST.sha256"),
        ("s13_xrev_manifest", S13_XREV_DIR, "MANIFEST.sha256"),
        ("s12_shared_manifest", S12_SHARED_DIR, "MANIFEST.sha256"),
        ("s13_shared_manifest", S13_SHARED_DIR, "MANIFEST.sha256"),
    ]
    out = {}
    for key, cwd, fname in checks:
        subprocess.run(["sha256sum", "-c", "--quiet", fname], cwd=cwd, check=True)
        out[f"{key}_ok"] = True
        out[f"{key}_sha256"] = sha256_file(cwd / fname)
    subprocess.run(["sha256sum", "-c", "--quiet", "round-05/stage-13/neon/seal_final.txt"], cwd=REPO_ROOT, check=True)
    out["s13_neon_seal_final_ok"] = True
    out["s13_neon_seal_final_sha256"] = sha256_file(S13_NEON_DIR / "seal_final.txt")
    subprocess.run(["sha256sum", "-c", "--quiet", str(S12_SHARED_DIR / "cells.sha256")], cwd=cache_dir, check=True)
    out["s12_200_cells_ok"] = True

    gcc_ver = subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    cpu_model = ""
    for line in Path("/proc/cpuinfo").read_text().splitlines():
        if line.startswith("model name"):
            cpu_model = line.split(":", 1)[1].strip()
            break
    out.update({
        "gcc_version": gcc_ver,
        "cpu_model": cpu_model,
        "cpu_count": os.cpu_count(),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "pandas": pd.__version__,
    })
    (DATA_DIR / "a_archive_checks.json").write_text(json.dumps(out, indent=2) + "\n")
    print("[s14a:check] OK: All Stage 13 (Codex/Neon/Cross-review) & Stage 12/13 shared manifests + 200 .cells verified!")


def mode_rescore() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_eval_lib()
    hist_s, hist_t, q64_edges = load_common_history_and_edges()

    # Load all 32 raw Stage 13 trajectories independently (16 Codex + 16 Neon)
    rows = []
    rec: Dict[Tuple[str, int, str, str], Dict[str, object]] = {}
    edge_states: Dict[Tuple[str, int, str, str], np.ndarray] = {}

    for n_st in (96000, 128000):
        for seed in ("CP", "CK", "NP", "NK"):
            for add in ("P", "K"):
                # 1. Codex Stage 13 raw .npz
                cp = S13_CODEX_DIR / "data" / f"{seed}_{add}_{n_st}.npz"
                zc = np.load(cp)
                st_c = zc["state"].astype(np.float64)
                guards_c = int(np.sum(zc["records"][:, 1] != 0))
                steps_c = int(np.sum(zc["records"][:, 0]))
                sc_c = score_edge1301_path(hist_s, hist_t, q64_edges, st_c, lib)
                key_c = ("codex", n_st, seed, add)
                rec[key_c] = sc_c
                edge_states[key_c] = st_c
                rows.append({
                    "evidence_tier": "archive_rescore",
                    "receiver": "codex",
                    "n_steps_seg": n_st,
                    "seed": seed,
                    "seed_team": seed[0],
                    "seed_add": seed[1],
                    "cont_add": add,
                    "source_file": str(cp.relative_to(REPO_ROOT)),
                    "total_steps": steps_c,
                    "total_guards": guards_c,
                    "cutoff_raw": sc_c["cutoff_raw"],
                    "cutoff_med3": sc_c["cutoff_med3"],
                    "cutoff_persist3": sc_c["cutoff_persist3"],
                    "cutoff_phys": sc_c["cutoff_phys"],
                    "raw": sc_c["raw"],
                    "sign": sc_c["sign"],
                    "med3": sc_c["med3"],
                    "persist3": sc_c["persist3"],
                    "phys_raw": sc_c["phys_raw"],
                    "phys_med3": sc_c["phys_med3"],
                    "phys_persist3": sc_c["phys_persist3"],
                    "n_returns": sc_c["n_returns"],
                    "phys_n_returns": sc_c["phys_n_returns"],
                    "escaped": sc_c["escaped"],
                    "theta_1422_deg": sc_c["theta_1422"],
                    "theta_1423_deg": sc_c["theta_1423"],
                    "theta_1424_deg": sc_c["theta_1424"],
                    "theta_1425_deg": sc_c["theta_1425"],
                    "theta_1426_deg": sc_c["theta_1426"],
                    "theta_1500_deg": sc_c["theta_1500"],
                    "overshoot_neg180_at_1423_deg": -180.0 - sc_c["theta_1423"],
                    "peak_abs_deg": sc_c["peak_abs_deg"],
                    "e_peak": sc_c["e_peak"],
                })

                # 2. Neon Stage 13 raw .npz
                np_path = S13_NEON_DIR / "data" / "b_states" / f"b13_{seed}_{n_st}_to_{add}.npz"
                zn = np.load(np_path)
                st_n = zn["planet_edges"].astype(np.float64)
                guards_n = int(zn["total_guards"])
                steps_n = int(zn["total_steps"])
                sc_n = score_edge1301_path(hist_s, hist_t, q64_edges, st_n, lib)
                key_n = ("neon", n_st, seed, add)
                rec[key_n] = sc_n
                edge_states[key_n] = st_n
                rows.append({
                    "evidence_tier": "archive_rescore",
                    "receiver": "neon",
                    "n_steps_seg": n_st,
                    "seed": seed,
                    "seed_team": seed[0],
                    "seed_add": seed[1],
                    "cont_add": add,
                    "source_file": str(np_path.relative_to(REPO_ROOT)),
                    "total_steps": steps_n,
                    "total_guards": guards_n,
                    "cutoff_raw": sc_n["cutoff_raw"],
                    "cutoff_med3": sc_n["cutoff_med3"],
                    "cutoff_persist3": sc_n["cutoff_persist3"],
                    "cutoff_phys": sc_n["cutoff_phys"],
                    "raw": sc_n["raw"],
                    "sign": sc_n["sign"],
                    "med3": sc_n["med3"],
                    "persist3": sc_n["persist3"],
                    "phys_raw": sc_n["phys_raw"],
                    "phys_med3": sc_n["phys_med3"],
                    "phys_persist3": sc_n["phys_persist3"],
                    "n_returns": sc_n["n_returns"],
                    "phys_n_returns": sc_n["phys_n_returns"],
                    "escaped": sc_n["escaped"],
                    "theta_1422_deg": sc_n["theta_1422"],
                    "theta_1423_deg": sc_n["theta_1423"],
                    "theta_1424_deg": sc_n["theta_1424"],
                    "theta_1425_deg": sc_n["theta_1425"],
                    "theta_1426_deg": sc_n["theta_1426"],
                    "theta_1500_deg": sc_n["theta_1500"],
                    "overshoot_neg180_at_1423_deg": -180.0 - sc_n["theta_1423"],
                    "peak_abs_deg": sc_n["peak_abs_deg"],
                    "e_peak": sc_n["e_peak"],
                })

    df32 = pd.DataFrame(rows)

    # Cross-check AFTER independent rescoring against cross-review/events.csv
    xrev = pd.read_csv(S13_XREV_DIR / "events.csv")
    xrev_map = {}
    for _, xr in xrev.iterrows():
        rcv = "codex" if str(xr["solver"]).upper() == "C" else "neon"
        xrev_map[(rcv, int(xr["n"]), str(xr["seed"]), str(xr["add"]))] = (
            int(xr["T"]), int(xr["sign"]), float(xr["a1423"]), float(xr["end"])
        )
    max_angle_diff_xrev = 0.0
    xrev_T_matches = []
    xrev_1423_diffs = []
    for _, r in df32.iterrows():
        k = (str(r["receiver"]), int(r["n_steps_seg"]), str(r["seed"]), str(r["cont_add"]))
        xt, xs, xa1423, xend = xrev_map[k]
        xrev_T_matches.append(int(r["raw"]) == xt and int(r["sign"]) == xs)
        da = abs(float(r["theta_1423_deg"]) - xa1423)
        max_angle_diff_xrev = max(max_angle_diff_xrev, da)
        xrev_1423_diffs.append(da)
    df32["matches_xrev_T_sign"] = xrev_T_matches
    df32["abs_diff_xrev_1423_deg"] = xrev_1423_diffs
    df32.to_csv(DATA_DIR / "a_32_rescore.csv", index=False)

    # A1: Ordinary 2x2 crossover & difference-in-differences
    did_rows = []
    for n_st in (128000, 96000):
        c_cp = rec[("codex", n_st, "CP", "P")]
        n_cp = rec[("neon",  n_st, "CP", "P")]
        c_np = rec[("codex", n_st, "NP", "P")]
        n_np = rec[("neon",  n_st, "NP", "P")]

        # (Neon - Codex) per row, then (NP row - CP row)
        dT_cp = int(n_cp["raw"]) - int(c_cp["raw"])
        dT_np = int(n_np["raw"]) - int(c_np["raw"])
        did_T = dT_np - dT_cp

        dth_cp = float(n_cp["theta_1423"]) - float(c_cp["theta_1423"])
        dth_np = float(n_np["theta_1423"]) - float(c_np["theta_1423"])
        did_th = dth_np - dth_cp

        did_rows.append({
            "n_steps_seg": n_st,
            "T_CP_Codex_P": int(c_cp["raw"]),
            "T_CP_Neon_P": int(n_cp["raw"]),
            "T_NP_Codex_P": int(c_np["raw"]),
            "T_NP_Neon_P": int(n_np["raw"]),
            "sign_all_neg": all(int(x["sign"]) == -1 for x in (c_cp, n_cp, c_np, n_np)),
            "theta1423_CP_Codex_P": float(c_cp["theta_1423"]),
            "theta1423_CP_Neon_P": float(n_cp["theta_1423"]),
            "theta1423_NP_Codex_P": float(c_np["theta_1423"]),
            "theta1423_NP_Neon_P": float(n_np["theta_1423"]),
            "Neon_minus_Codex_T_CP": dT_cp,
            "Neon_minus_Codex_T_NP": dT_np,
            "DiD_T_NP_minus_CP": did_T,
            "Neon_minus_Codex_1423_CP_deg": dth_cp,
            "Neon_minus_Codex_1423_NP_deg": dth_np,
            "DiD_1423_NP_minus_CP_deg": did_th,
        })
    df_did = pd.DataFrame(did_rows)
    df_did.to_csv(DATA_DIR / "a1_crossover_did.csv", index=False)

    # Single-factor swaps around both delayed cells (128k CP->Codex P = 1424; 96k CP->Neon P = 1426)
    sf_specs = [
        ("128k_delay_1424", "change_start_CP_to_NP",   ("codex", 128000, "CP", "P"), ("codex", 128000, "NP", "P")),
        ("128k_delay_1424", "change_receiver_C_to_N",  ("codex", 128000, "CP", "P"), ("neon",  128000, "CP", "P")),
        ("128k_delay_1424", "change_addition_P_to_K",  ("codex", 128000, "CP", "P"), ("codex", 128000, "CP", "K")),
        ("96k_delay_1426",  "change_start_CP_to_NP",   ("neon",   96000, "CP", "P"), ("neon",   96000, "NP", "P")),
        ("96k_delay_1426",  "change_receiver_N_to_C",  ("neon",   96000, "CP", "P"), ("codex",  96000, "CP", "P")),
        ("96k_delay_1426",  "change_addition_P_to_K",  ("neon",   96000, "CP", "P"), ("neon",   96000, "CP", "K")),
    ]
    sf_rows = []
    for case, factor, k_ref, k_alt in sf_specs:
        r1, r2 = rec[k_ref], rec[k_alt]
        sf_rows.append({
            "delayed_case": case,
            "single_factor_change": factor,
            "ref_path": f"{k_ref[0]}_{k_ref[1]}_{k_ref[2]}_{k_ref[3]}",
            "alt_path": f"{k_alt[0]}_{k_alt[1]}_{k_alt[2]}_{k_alt[3]}",
            "T_ref": int(r1["raw"]),
            "T_alt": int(r2["raw"]),
            "delta_T": int(r2["raw"]) - int(r1["raw"]),
            "theta1423_ref_deg": float(r1["theta_1423"]),
            "theta1423_alt_deg": float(r2["theta_1423"]),
            "delta_theta1423_deg": float(r2["theta_1423"]) - float(r1["theta_1423"]),
            "returns_to_1423": int(r2["raw"]) == 1423,
        })
    df_sf = pd.DataFrame(sf_rows)
    df_sf.to_csv(DATA_DIR / "a1_single_factor.csv", index=False)

    # A2: Closer starts counterexample (fixed Neon 96k ordinary: CP_96000 vs NP_96000)
    st_cp96 = edge_states[("neon", 96000, "CP", "P")][0]
    st_np96 = edge_states[("neon", 96000, "NP", "P")][0]
    d1301 = st_cp96 - st_np96
    sc_cp96 = rec[("neon", 96000, "CP", "P")]
    sc_np96 = rec[("neon", 96000, "NP", "P")]
    a2_row = {
        "fixed_continuation": "neon_96000_ordinary_P",
        "start_1": "CP_96000",
        "start_2": "NP_96000",
        "dx_1301_AU": float(d1301[0]),
        "dy_1301_AU": float(d1301[1]),
        "dpx_1301_AUyr": float(d1301[2]),
        "dpy_1301_AUyr": float(d1301[3]),
        "pos_gap_1301_AU": float(math.hypot(d1301[0], d1301[1])),
        "mom_gap_1301_AUyr": float(math.hypot(d1301[2], d1301[3])),
        "T_CP_96k_P": int(sc_cp96["raw"]),
        "T_NP_96k_P": int(sc_np96["raw"]),
        "delta_T_segs": int(sc_cp96["raw"]) - int(sc_np96["raw"]),
        "delta_T_years": (int(sc_cp96["raw"]) - int(sc_np96["raw"])) * H_SEG,
        "CP_1422_deg": float(sc_cp96["theta_1422"]),
        "CP_1423_deg": float(sc_cp96["theta_1423"]),
        "CP_1424_deg": float(sc_cp96["theta_1424"]),
        "CP_1425_deg": float(sc_cp96["theta_1425"]),
        "CP_1426_deg": float(sc_cp96["theta_1426"]),
        "NP_1422_deg": float(sc_np96["theta_1422"]),
        "NP_1423_deg": float(sc_np96["theta_1423"]),
        "NP_1424_deg": float(sc_np96["theta_1424"]),
        "NP_1425_deg": float(sc_np96["theta_1425"]),
        "NP_1426_deg": float(sc_np96["theta_1426"]),
        "falsifies_1seg_guarantee": (int(sc_cp96["raw"]) - int(sc_np96["raw"])) > 1,
    }
    pd.DataFrame([a2_row]).to_csv(DATA_DIR / "a2_closer_starts.csv", index=False)

    # A3: Compensation boundaries (6 original K-to-K, all 8 K-to-K, all 16 ending in K, plus 128k NK at 1500)
    k6_keys = [
        ("neon", 96000, "CK", "K"), ("neon", 96000, "NK", "K"),
        ("neon", 128000, "CK", "K"), ("neon", 128000, "NK", "K"),
        ("codex", 96000, "CK", "K"), ("codex", 128000, "CK", "K"),
    ]
    k8_keys = k6_keys + [("codex", 96000, "NK", "K"), ("codex", 128000, "NK", "K")]
    k16_keys = [
        (rcv, n_st, seed, "K")
        for rcv in ("codex", "neon")
        for n_st in (96000, 128000)
        for seed in ("CP", "CK", "NP", "NK")
    ]

    def summarize_k_set(name: str, keys: List[Tuple[str, int, str, str]]) -> Dict[str, object]:
        vals_1423 = [float(rec[k]["theta_1423"]) for k in keys]
        vals_T = [int(rec[k]["raw"]) for k in keys]
        vals_sign = [int(rec[k]["sign"]) for k in keys]
        overshoots = [-180.0 - v for v in vals_1423]
        min_os_idx = int(np.argmin(overshoots))
        return {
            "set_name": name,
            "n_paths": len(keys),
            "members": [f"{k[0]}_{k[1]}_{k[2]}_{k[3]}" for k in keys],
            "all_T_1423_neg": all(t == 1423 and s == -1 for t, s in zip(vals_T, vals_sign)),
            "min_theta1423_deg": float(min(vals_1423)),
            "max_theta1423_deg": float(max(vals_1423)),
            "spread_1423_deg": float(max(vals_1423) - min(vals_1423)),
            "min_overshoot_past_neg180_deg": float(min(overshoots)),
            "min_overshoot_member": f"{keys[min_os_idx][0]}_{keys[min_os_idx][1]}_{keys[min_os_idx][2]}_{keys[min_os_idx][3]}",
        }

    s6 = summarize_k_set("orig_6_K_to_K", k6_keys)
    s8 = summarize_k_set("all_8_K_to_K", k8_keys)
    s16 = summarize_k_set("all_16_ending_K", k16_keys)

    c_nk128_1500 = float(rec[("codex", 128000, "NK", "K")]["theta_1500"])
    n_nk128_1500 = float(rec[("neon",  128000, "NK", "K")]["theta_1500"])
    unwrapped_diff_1500 = abs(c_nk128_1500 - n_nk128_1500)
    circ_dist_1500 = circular_distance_deg(c_nk128_1500, n_nk128_1500)
    winding_turns_diff = unwrapped_diff_1500 / 360.0

    a3_summary = {
        "sets": [s6, s8, s16],
        "nk128_k_to_k_edge1500": {
            "codex_NK_K_128k_theta1500_deg": c_nk128_1500,
            "neon_NK_K_128k_theta1500_deg": n_nk128_1500,
            "unwrapped_abs_diff_1500_deg": unwrapped_diff_1500,
            "winding_cycles_diff": winding_turns_diff,
            "circular_distance_mod360_deg": circ_dist_1500,
        },
        "all_32_clocks_identical": bool(
            (df32["raw"] == df32["med3"]).all()
            and (df32["raw"] == df32["persist3"]).all()
            and (df32["raw"] == df32["phys_raw"]).all()
        ),
        "all_32_zero_returns": bool((df32["n_returns"] == 0).all() and (df32["phys_n_returns"] == 0).all()),
        "all_32_zero_guards": bool((df32["total_guards"] == 0).all()),
        "all_32_zero_escapes": bool((~df32["escaped"]).all()),
        "all_32_match_xrev_T_sign": bool(df32["matches_xrev_T_sign"].all()),
        "max_abs_diff_vs_xrev_1423_deg": float(max_angle_diff_xrev),
    }
    (DATA_DIR / "a3_k_sets.json").write_text(json.dumps(a3_summary, indent=2) + "\n")
    pd.DataFrame([
        {k: v for k, v in s.items() if k != "members"} for s in (s6, s8, s16)
    ]).to_csv(DATA_DIR / "a3_compensation_limits.csv", index=False)

    print(f"[s14a:rescore] 32/32 independent rescore done! matches_xrev_T_sign={a3_summary['all_32_match_xrev_T_sign']}, max_1423_diff_vs_xrev={max_angle_diff_xrev:.3e} deg")
    print("\n--- A1 2x2 Ordinary Crossover DiD ---")
    print(df_did[["n_steps_seg", "T_CP_Codex_P", "T_CP_Neon_P", "T_NP_Codex_P", "T_NP_Neon_P", "DiD_T_NP_minus_CP", "DiD_1423_NP_minus_CP_deg"]].to_string(index=False))
    print("\n--- A2 Closer Starts (Neon 96k P: CP vs NP) ---")
    print(f"pos_gap={a2_row['pos_gap_1301_AU']:.6e} AU, mom_gap={a2_row['mom_gap_1301_AUyr']:.6e} AU/yr, T={a2_row['T_CP_96k_P']} vs {a2_row['T_NP_96k_P']} (delta={a2_row['delta_T_segs']} segs / {a2_row['delta_T_years']:.2f} yr)")
    print("\n--- A3 Compensation Spreads & NK128 Edge-1500 ---")
    for s in (s6, s8, s16):
        print(f"  {s['set_name']} (n={s['n_paths']}): spread={s['spread_1423_deg']:.4f} deg, min_overshoot={s['min_overshoot_past_neg180_deg']:.4f} deg ({s['min_overshoot_member']})")
    print(f"  128k NK K-to-K @ 1500: Codex={c_nk128_1500:.2f} deg, Neon={n_nk128_1500:.2f} deg, unwrapped_diff={unwrapped_diff_1500:.2f} deg ({winding_turns_diff:.2f} turns), circ_dist={circ_dist_1500:.2f} deg")


def _run_codex_job(args: Tuple[str, int, float, Dict[str, str]]) -> Tuple[int, float, str, str]:
    replay_dir_str, n_st, budget_sec, env = args
    t0 = time.monotonic()
    cmd = [
        sys.executable, "-c",
        f"import time, integrate; integrate.job(({n_st}, 1, time.monotonic() + {budget_sec:.1f}))",
    ]
    res = subprocess.run(cmd, cwd=replay_dir_str, env=env, capture_output=True, text=True, check=True)
    return n_st, round(time.monotonic() - t0, 2), res.stdout, res.stderr


def mode_replay(cache_dir: Path) -> None:
    """A4: Isolated replay of Stage 13 Codex continuations receiving NP and NK on 96k and 128k."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    REPLAY_STATES_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_eval_lib()
    hist_s, hist_t, q64_edges = load_common_history_and_edges()

    replay_dir = SCRATCH_ROOT / "codex_s13_replay"
    if replay_dir.exists():
        shutil.rmtree(replay_dir)
    shutil.copytree(S13_CODEX_DIR, replay_dir)
    shutil.move(str(replay_dir / "data"), str(replay_dir / "data_old_aside"))
    (replay_dir / "data").mkdir()
    for so_f in (replay_dir / "src").glob("*.so"):
        so_f.unlink()

    env = os.environ.copy()
    env["EP12"] = str(S12_SHARED_DIR.resolve())
    env["CACHE12"] = str(cache_dir.resolve())
    env["SRC12"] = str(S12_CODEX_DIR.resolve())
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    log_lines: List[str] = []
    t_pre = time.monotonic()
    pre_res = subprocess.run(
        [sys.executable, "-c", "import integrate; integrate.preflight()"],
        cwd=str(replay_dir), env=env, capture_output=True, text=True, check=True,
    )
    pre_wall = round(time.monotonic() - t_pre, 2)
    log_lines.append(f"=== preflight ({pre_wall}s) ===\n{pre_res.stdout.strip()}")
    print(f"[s14a:replay] Codex integrate.preflight() passed in {pre_wall}s")

    # Run 96k and 128k team=1 (NP, NK) in parallel (2 workers)
    t_all = time.monotonic()
    wall_by_n: Dict[int, float] = {}
    with cf.ProcessPoolExecutor(max_workers=2) as ex:
        futs = [
            ex.submit(_run_codex_job, (str(replay_dir), n_st, 520.0, env))
            for n_st in (128000, 96000)
        ]
        for fut in cf.as_completed(futs):
            n_st, w_sec, so, se = fut.result()
            wall_by_n[n_st] = w_sec
            log_lines.append(f"\n=== job({n_st}, 1) ({w_sec}s) ===\n{so.strip()}")
            if se.strip():
                log_lines.append(f"STDERR:\n{se.strip()}")
            print(f"[s14a:replay] Codex job({n_st}, 1) finished in {w_sec}s", flush=True)
    total_wall = round(time.monotonic() - t_all, 2)
    (DATA_DIR / "a4_replay_log.txt").write_text("\n".join(log_lines) + "\n")

    rows = []
    for n_st in (96000, 128000):
        for seed in ("NP", "NK"):
            for add in ("P", "K"):
                rp_path = replay_dir / "data" / f"{seed}_{add}_{n_st}.npz"
                ar_path = S13_CODEX_DIR / "data" / f"{seed}_{add}_{n_st}.npz"
                dr = np.load(rp_path)
                da = np.load(ar_path)

                st_r, st_a = dr["state"], da["state"]
                dn_r, dn_a = dr["dense"], da["dense"]
                rc_r, rc_a = dr["records"], da["records"]

                same_st = bool(np.array_equal(st_r, st_a))
                same_dn = bool(np.array_equal(dn_r, dn_a))
                same_rc = bool(np.array_equal(rc_r, rc_a))
                max_st = float(np.max(np.abs(st_r - st_a)))
                max_dn = float(np.max(np.abs(dn_r - dn_a)))
                max_rc = float(np.max(np.abs(rc_r - rc_a)))

                first_edge_mm = -1
                if not same_st:
                    mm = np.flatnonzero(np.any(st_r != st_a, axis=1))
                    first_edge_mm = int(SEG_1301 + mm[0]) if len(mm) > 0 else -1
                first_dense_mm = "none"
                if not same_dn:
                    mm2 = np.argwhere(np.any(dn_r != dn_a, axis=2))
                    if len(mm2) > 0:
                        first_dense_mm = f"seg{SEG_1301 + int(mm2[0, 0])}_sub{int(mm2[0, 1])}"

                sc = score_edge1301_path(hist_s, hist_t, q64_edges, st_r.astype(np.float64), lib)

                # Save compact replay state + bitwise verification flags (full dense already verified bit-for-bit)
                np.savez_compressed(
                    REPLAY_STATES_DIR / f"codex_s13_replay_{seed}_{add}_{n_st}.npz",
                    state=st_r,
                    records=rc_r,
                    n=dr["n"],
                    seed=dr["seed"],
                    addition=dr["addition"],
                    stop=dr["stop"],
                    timeout=dr["timeout"],
                    same_edges_bitwise=same_st,
                    same_dense_bitwise=same_dn,
                    same_records_bitwise=same_rc,
                    dense_sha256=hashlib.sha256(dn_r.tobytes()).hexdigest(),
                    archive_dense_sha256=hashlib.sha256(dn_a.tobytes()).hexdigest(),
                )

                rows.append({
                    "evidence_tier": "codex_isolated_replay",
                    "n_steps_seg": n_st,
                    "seed": seed,
                    "cont_add": add,
                    "batch_wall_sec": wall_by_n[n_st],
                    "total_parallel_wall_sec": total_wall,
                    "stop_seg": int(dr["stop"]),
                    "timeout": bool(dr["timeout"]),
                    "total_steps": int(np.sum(rc_r[:, 0])),
                    "total_guards": int(np.sum(rc_r[:, 1] != 0)),
                    "same_edges_bitwise_vs_archive": same_st,
                    "same_dense_bitwise_vs_archive": same_dn,
                    "same_records_bitwise_vs_archive": same_rc,
                    "max_edge_diff": max_st,
                    "max_dense_diff": max_dn,
                    "max_records_diff": max_rc,
                    "first_edge_mismatch": first_edge_mm,
                    "first_dense_mismatch": first_dense_mm,
                    "raw": sc["raw"],
                    "sign": sc["sign"],
                    "med3": sc["med3"],
                    "persist3": sc["persist3"],
                    "phys_raw": sc["phys_raw"],
                    "theta_1423_deg": sc["theta_1423"],
                    "theta_1500_deg": sc["theta_1500"],
                })

    df_rp = pd.DataFrame(rows)
    df_rp.to_csv(DATA_DIR / "a4_codex_replay.csv", index=False)
    print(f"[s14a:replay] Completed all 8 NP/NK Codex replays in {total_wall}s parallel wall:")
    print(df_rp[["n_steps_seg", "seed", "cont_add", "same_edges_bitwise_vs_archive", "same_dense_bitwise_vs_archive", "same_records_bitwise_vs_archive", "raw", "theta_1423_deg", "theta_1500_deg"]].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 14 Part A (Neon Independent Audit) Driver")
    parser.add_argument("--mode", choices=["check", "rescore", "replay", "all"], required=True)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    args = parser.parse_args()
    if args.mode in ("check", "all"):
        mode_check(args.cache)
    if args.mode in ("rescore", "all"):
        mode_rescore()
    if args.mode in ("replay", "all"):
        mode_replay(args.cache)


if __name__ == "__main__":
    main()
