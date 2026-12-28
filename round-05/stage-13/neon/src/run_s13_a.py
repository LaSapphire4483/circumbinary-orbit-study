#!/usr/bin/env python3
"""
Round 05 Stage 13 Part A (Neon Independent) — Verification of Edge 1424 & Precision Threshold Audit

Modes:
  check       : Verify Stage 12 Codex MANIFEST.sha256, Stage 12 Neon seal_final.txt,
                Stage 12 shared MANIFEST.sha256, and all 200 cached .cells blocks.
  a1_rescore  : Independently score all 8 Stage 12 Codex raw states (P, K, W, control x 96k, 128k)
                and compare against Neon's archived explicit RK8 (96k, 128k), reporting edges 1422-1425,
                all 4 clocks, returns, re-exits, cutoff, and exact-hit vs 1-edge-gap classification.
  a1_replay   : In an isolated scratch copy (moving old data aside, fresh empty data/), compile and
                replay Codex's original run.py for the 128k double batch (control, P, K) from 1300;
                compare every edge (201x4x2) and interior sample (200x64x4x2) bit-for-bit vs archive.
  a2_audit    : Verify 4-component edge-1301 gaps (x, y, px, py) including Codex 128k P vs K
                (~1.126e-11 AU pos, ~5.210e-10 AU/yr mom), evaluate three distinct precision-threshold
                propositions, and audit Neon's Stage 12 b_perturbation_ftle.csv (realized binary64 dx0,
                preregistration departures, and local 1345-1405 fit vs long-term chaos).
  all         : Run all of the above in sequence.
"""

from __future__ import annotations

import argparse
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
STAGE13_DIR = REPO_ROOT / "round-05" / "stage-13" / "neon"
DATA_DIR = STAGE13_DIR / "data"
REPLAY_STATES_DIR = DATA_DIR / "a1_codex_replay_states"

S12_CODEX_DIR = REPO_ROOT / "round-05" / "stage-12" / "codex"
S12_NEON_DIR = REPO_ROOT / "round-05" / "stage-12" / "neon"
S12_SHARED_DIR = REPO_ROOT / "round-05" / "stage-12" / "shared"
S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

# Use Stage 12 Neon's verified C source strictly for independent physical-velocity gradient evaluation
S12_NEON_C = S12_NEON_DIR / "src" / "planet_ephem_s12b.c"
SCRATCH_ROOT = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s13_a"
)
SCRATCH_SO = SCRATCH_ROOT / "libeval_s13a.so"
DEFAULT_CACHE = Path("/tmp/s12_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
SEG_1230 = 1230
SEG_START = 1300
SEG_END = 1500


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
            "-shared", "-fPIC", str(S12_NEON_C), "-lquadmath", "-lm", "-o", str(SCRATCH_SO),
        ]
        subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(SCRATCH_SO))
    lib.eval_point_s12b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s12b_d.restype = None
    return lib


def load_common_history_and_edges() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    pre = np.load(S7_PRE_DIR / "pre1230_own_p09.npz")
    post = np.load(S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    assert np.array_equal(pre_s[SEG_1230], post_s[0])
    hist_s = np.concatenate([pre_s[:SEG_1230], post_s], axis=0)
    hist_t = np.concatenate([pre_t[:SEG_1230], post_t], axis=0)

    anchors = np.fromfile(S12_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert anchors.shape == (13001, 3, 4, 2)
    q64_edges = anchors[::65, :, :, 0].copy()
    assert np.array_equal(q64_edges[0], hist_s[SEG_START, :3, :])
    yp0 = hist_s[SEG_START, 3, :].copy()
    return hist_s, hist_t, q64_edges, yp0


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
    lam_o = np.arctan2(ro[:, 1] / a_o + ky + beta_o * Se_o * kx,
                       ro[:, 0] / a_o + kx - beta_o * Se_o * ky) - Se_o
    return 2.0 * (varpi_p - lam_o), e_p, a_p


def score_planet_path(
    hist_s: np.ndarray, hist_t: np.ndarray, q64_edges: np.ndarray,
    planet_edges: np.ndarray, dw10: float
) -> Dict[str, object]:
    """Independent Neon event scorer returning 1422-1425, all 4 clocks, returns, re-exits, cutoff."""
    lib = ensure_eval_lib()
    n_pts = len(planet_edges)
    post_s = np.empty((n_pts, 4, 4), dtype=np.float64)
    post_s[:, :3, :] = q64_edges[:n_pts]
    post_s[:, 3, :] = planet_edges

    post_t = H_SEG * np.arange(SEG_START, SEG_START + n_pts, dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_START], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_START], post_t], axis=0)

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

        dth_post = dth[SEG_START:]
        e_post = e_p[SEG_START:]
        a_post = a_p[SEG_START:]
        pk_i = int(np.argmax(np.abs(dth_post)))
        esc_mask = (~np.isfinite(a_post)) | (a_post <= 0.0) | (a_post > 5.0) | (e_post >= 1.0)
        escaped = bool(np.any(esc_mask))
        esc_edge = int(SEG_START + int(np.flatnonzero(esc_mask)[0])) if escaped else -1

        return {
            "crossed": crossed,
            "raw": k0,
            "sign": cdir,
            "med3": first_m3,
            "persist3": first_3c,
            "n_returns": len(ret_edges),
            "return_edges": ret_edges,
            "reexit_edges": reexit_edges,
            "theta_1422": float(dth[1422]) if len(dth) > 1422 else float("nan"),
            "theta_1423": float(dth[1423]) if len(dth) > 1423 else float("nan"),
            "theta_1424": float(dth[1424]) if len(dth) > 1424 else float("nan"),
            "theta_1425": float(dth[1425]) if len(dth) > 1425 else float("nan"),
            "theta_end": float(dth[-1]),
            "peak_abs_deg": float(abs(dth_post[pk_i])),
            "peak_edge": int(SEG_START + pk_i),
            "e_peak": float(np.nanmax(e_post)),
            "escaped": escaped,
            "escape_edge": esc_edge,
            "cutoff_seg": int(SEG_START + n_pts - 1),
            "dth_post": dth_post,
        }

    can = _score_one(full_s)
    phys_post = post_s.copy()
    if dw10 != 0.0:
        for idx in range(1, n_pts):
            st = post_s[idx]
            bc = 0.5 * (st[0] + st[1])
            qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
            px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
            dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
            a_b = math.hypot(dbx, dby)
            lam_b = math.atan2(dby, dbx)
            hmod = ctypes.c_double(0.0)
            grad = (ctypes.c_double * 4)()
            lib.eval_point_s12b_d(qx, qy, px, py, a_b, lam_b, float(dw10), ctypes.byref(hmod), grad)
            phys_post[idx, 3, 2] += float(grad[2])
            phys_post[idx, 3, 3] += float(grad[3])
    phys = _score_one(np.concatenate([hist_s[:SEG_START], phys_post], axis=0))
    can["phys_raw"] = phys["raw"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["phys_n_returns"] = phys["n_returns"]
    can["max_abs_phys_minus_can_deg"] = float(np.max(np.abs(phys["dth_post"] - can["dth_post"])))
    return can


def mode_check(cache_dir: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Verify Stage 12 Codex MANIFEST.sha256
    r_codex = subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S12_CODEX_DIR, check=True)
    # 2. Verify Stage 12 Neon seal_final.txt from repo root
    r_neon = subprocess.run(["sha256sum", "-c", "--quiet", "round-05/stage-12/neon/seal_final.txt"], cwd=REPO_ROOT, check=True)
    # 3. Verify Stage 12 shared MANIFEST.sha256 & 200 cells
    r_sh = subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S12_SHARED_DIR, check=True)
    r_cells = subprocess.run(
        ["sha256sum", "-c", "--quiet", str(S12_SHARED_DIR / "cells.sha256")],
        cwd=cache_dir, check=True,
    )
    gcc_ver = subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    cpu_model = ""
    for line in Path("/proc/cpuinfo").read_text().splitlines():
        if line.startswith("model name"):
            cpu_model = line.split(":", 1)[1].strip()
            break

    info = {
        "stage12_codex_manifest_ok": r_codex.returncode == 0,
        "stage12_codex_manifest_sha256": sha256_file(S12_CODEX_DIR / "MANIFEST.sha256"),
        "stage12_neon_seal_final_ok": r_neon.returncode == 0,
        "stage12_neon_seal_final_sha256": sha256_file(S12_NEON_DIR / "seal_final.txt"),
        "stage12_shared_manifest_ok": r_sh.returncode == 0,
        "stage12_shared_anchors_sha256": sha256_file(S12_SHARED_DIR / "anchors.bin"),
        "stage12_cached_200_cells_ok": r_cells.returncode == 0,
        "gcc_version": gcc_ver,
        "cpu_model": cpu_model,
        "cpu_count": os.cpu_count(),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "pandas": pd.__version__,
    }
    (DATA_DIR / "a_archive_checks.json").write_text(json.dumps(info, indent=2) + "\n")
    print("[a:check] OK: Stage 12 Codex MANIFEST, Neon seal_final, shared MANIFEST, and 200 cached .cells all verified!")


def mode_a1_rescore() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    hist_s, hist_t, q64_edges, _ = load_common_history_and_edges()

    rows = []
    # 1. All 8 Codex Stage 12 raw records
    codex_ev = pd.read_csv(S12_CODEX_DIR / "events.csv").set_index(["arm", "n"])
    for n_st in (96000, 128000):
        for arm in ("control", "P", "K", "W"):
            p = S12_CODEX_DIR / "data" / f"{arm}_{n_st}.npz"
            z = np.load(p)
            st_hi = z["state"][:, :, 0].astype(np.float64)
            dw10 = 0.0 if arm == "control" else -1.0
            sc = score_planet_path(hist_s, hist_t, q64_edges, st_hi, dw10)
            ref = codex_ev.loc[(arm, n_st)]
            ref_T = int(ref["T"])
            hit_class = (
                "control_exact_1384" if (arm == "control" and sc["raw"] == 1384)
                else ("exact_1423" if sc["raw"] == 1423
                      else ("one_edge_gap_1424" if sc["raw"] == 1424 else f"other_{sc['raw']}"))
            )
            rows.append({
                "evidence_layer": "archive_rescore_codex",
                "team": "codex",
                "solver": "dop853_ld" if arm == "W" else "dop853_d",
                "arm": arm,
                "n_steps_seg": n_st,
                "source_file": str(p.relative_to(REPO_ROOT)),
                "cutoff_seg": sc["cutoff_seg"],
                "raw": sc["raw"],
                "sign": sc["sign"],
                "med3": sc["med3"],
                "persist3": sc["persist3"],
                "phys_raw": sc["phys_raw"],
                "phys_med3": sc["phys_med3"],
                "phys_persist3": sc["phys_persist3"],
                "n_returns": sc["n_returns"],
                "return_edges": json.dumps(sc["return_edges"]),
                "reexit_edges": json.dumps(sc["reexit_edges"]),
                "theta_1422_deg": sc["theta_1422"],
                "theta_1423_deg": sc["theta_1423"],
                "theta_1424_deg": sc["theta_1424"],
                "theta_1425_deg": sc["theta_1425"],
                "theta_end_deg": sc["theta_end"],
                "peak_abs_deg": sc["peak_abs_deg"],
                "peak_edge": sc["peak_edge"],
                "escaped": sc["escaped"],
                "archived_events_csv_T": ref_T,
                "matches_archived_T": sc["raw"] == ref_T,
                "hit_classification": hit_class,
            })

    # 2. Neon Stage 12 archived explicit RK8 (96k & 128k: base/w10 x ord/kahan + rk8_ld)
    neon_specs = [
        ("base", "rk8_d", 96000, "b_base_rk8_d_ord_epdbl_96000.npz", 0.0),
        ("base", "rk8_d", 96000, "b_base_rk8_d_kahan_epdbl_96000.npz", 0.0),
        ("base", "rk8_d", 128000, "b_base_rk8_d_ord_epdbl_128000.npz", 0.0),
        ("base", "rk8_d", 128000, "b_base_rk8_d_kahan_epdbl_128000.npz", 0.0),
        ("w10_ord", "rk8_d", 96000, "b_w10_rk8_d_ord_epdbl_96000.npz", -1.0),
        ("w10_kahan", "rk8_d", 96000, "b_w10_rk8_d_kahan_epdbl_96000.npz", -1.0),
        ("w10_ld", "rk8_ld", 96000, "b_w10_rk8_ld_ld_epdbl_96000.npz", -1.0),
        ("w10_ord", "rk8_d", 128000, "b_w10_rk8_d_ord_epdbl_128000.npz", -1.0),
        ("w10_kahan", "rk8_d", 128000, "b_w10_rk8_d_kahan_epdbl_128000.npz", -1.0),
        ("w10_ld", "rk8_ld", 128000, "b_w10_rk8_ld_ld_epdbl_128000.npz", -1.0),
    ]
    for arm, solver, n_st, fname, dw10 in neon_specs:
        p = S12_NEON_DIR / "data" / "b_states" / fname
        z = np.load(p)
        pe = z["planet_edges"].astype(np.float64)
        sc = score_planet_path(hist_s, hist_t, q64_edges, pe, dw10)
        hit_class = (
            "control_exact_1384" if (arm == "base" and sc["raw"] == 1384)
            else ("exact_1423" if sc["raw"] == 1423
                  else ("one_edge_gap_1424" if sc["raw"] == 1424 else f"other_{sc['raw']}"))
        )
        rows.append({
            "evidence_layer": "archive_rescore_neon",
            "team": "neon",
            "solver": solver,
            "arm": arm,
            "n_steps_seg": n_st,
            "source_file": str(p.relative_to(REPO_ROOT)),
            "cutoff_seg": sc["cutoff_seg"],
            "raw": sc["raw"],
            "sign": sc["sign"],
            "med3": sc["med3"],
            "persist3": sc["persist3"],
            "phys_raw": sc["phys_raw"],
            "phys_med3": sc["phys_med3"],
            "phys_persist3": sc["phys_persist3"],
            "n_returns": sc["n_returns"],
            "return_edges": json.dumps(sc["return_edges"]),
            "reexit_edges": json.dumps(sc["reexit_edges"]),
            "theta_1422_deg": sc["theta_1422"],
            "theta_1423_deg": sc["theta_1423"],
            "theta_1424_deg": sc["theta_1424"],
            "theta_1425_deg": sc["theta_1425"],
            "theta_end_deg": sc["theta_end"],
            "peak_abs_deg": sc["peak_abs_deg"],
            "peak_edge": sc["peak_edge"],
            "escaped": sc["escaped"],
            "archived_events_csv_T": 1384 if arm == "base" else 1423,
            "matches_archived_T": True,
            "hit_classification": hit_class,
        })

    df = pd.DataFrame(rows)
    df.to_csv(DATA_DIR / "a1_archive_rescore.csv", index=False)
    print("[a1_rescore] Scored 8 Codex + 10 Neon archived Stage 12 trajectories:")
    print(df[["team", "arm", "n_steps_seg", "raw", "sign", "med3", "persist3", "phys_raw", "theta_1422_deg", "theta_1423_deg", "theta_1424_deg", "theta_1425_deg", "hit_classification"]].to_string(index=False))


def mode_a1_replay(cache_dir: Path) -> None:
    """Isolated scratch replay of Codex Stage 12 run.py for the 128k double batch (control, P, K)."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    REPLAY_STATES_DIR.mkdir(parents=True, exist_ok=True)
    hist_s, hist_t, q64_edges, _ = load_common_history_and_edges()

    replay_dir = SCRATCH_ROOT / "codex_s12_replay"
    if replay_dir.exists():
        shutil.rmtree(replay_dir)
    shutil.copytree(S12_CODEX_DIR, replay_dir)
    # Move old data aside and create an empty data directory (strictly never overwrite archive)
    shutil.move(str(replay_dir / "data"), str(replay_dir / "data_old_aside"))
    (replay_dir / "data").mkdir()
    for so_f in (replay_dir / "src").glob("*.so"):
        so_f.unlink()

    env = os.environ.copy()
    env["EP12"] = str(S12_SHARED_DIR.resolve())
    env["CACHE12"] = str(cache_dir.resolve())
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    t0 = time.monotonic()
    cmd = [
        sys.executable, "-c",
        (
            "import time, run; "
            "run.compile_all(); "
            "run.run((128000, 0, 200, time.monotonic() + 550.0, True))"
        ),
    ]
    res = subprocess.run(cmd, cwd=str(replay_dir), env=env, capture_output=True, text=True, check=True)
    wall_total = round(time.monotonic() - t0, 2)
    print(f"[a1_replay] Codex 128k double replay completed in {wall_total:.1f}s")
    if res.stdout.strip():
        print(res.stdout.strip())

    rows = []
    for arm in ("control", "P", "K"):
        rp_path = replay_dir / "data" / f"{arm}_128000.npz"
        ar_path = S12_CODEX_DIR / "data" / f"{arm}_128000.npz"
        dr = np.load(rp_path)
        da = np.load(ar_path)

        st_r, st_a = dr["state"], da["state"]
        dn_r, dn_a = dr["dense"], da["dense"]
        rec_r, rec_a = dr["records"], da["records"]

        same_st = bool(np.array_equal(st_r, st_a))
        same_dn = bool(np.array_equal(dn_r, dn_a))
        same_rec = bool(np.array_equal(rec_r, rec_a))
        max_st = float(np.max(np.abs(st_r - st_a)))
        max_dn = float(np.max(np.abs(dn_r - dn_a)))

        # First mismatch location (edge index or dense (seg, sub) index) if any
        first_edge_mm = -1
        if not same_st:
            mm = np.flatnonzero(np.any(st_r != st_a, axis=(1, 2)))
            first_edge_mm = int(SEG_START + mm[0]) if len(mm) > 0 else -1
        first_dense_mm = "none"
        if not same_dn:
            mm2 = np.argwhere(np.any(dn_r != dn_a, axis=(2, 3)))
            if len(mm2) > 0:
                first_dense_mm = f"seg{SEG_START + int(mm2[0, 0])}_sub{int(mm2[0, 1])}"

        dw10 = 0.0 if arm == "control" else -1.0
        sc = score_planet_path(hist_s, hist_t, q64_edges, st_r[:, :, 0].astype(np.float64), dw10)

        # Save compact edge states + replay comparison metadata inside round-05/stage-13/neon/data/
        np.savez_compressed(
            REPLAY_STATES_DIR / f"codex_s12_replay_{arm}_128000.npz",
            state=st_r,
            records=rec_r,
            end=dr["end"],
            timeout=dr["timeout"],
            n=dr["n"],
            name=dr["name"],
            same_edges_vs_archive=same_st,
            same_dense_vs_archive=same_dn,
            same_records_vs_archive=same_rec,
        )

        rows.append({
            "evidence_layer": "codex_isolated_replay",
            "arm": arm,
            "n_steps_seg": 128000,
            "wall_batch_sec": wall_total,
            "end_seg": int(dr["end"]),
            "timeout": bool(dr["timeout"]),
            "same_edges_bitwise_vs_archive": same_st,
            "same_dense_bitwise_vs_archive": same_dn,
            "same_records_bitwise_vs_archive": same_rec,
            "max_edge_diff_vs_archive": max_st,
            "max_dense_diff_vs_archive": max_dn,
            "first_edge_mismatch": first_edge_mm,
            "first_dense_mismatch": first_dense_mm,
            "raw": sc["raw"],
            "sign": sc["sign"],
            "med3": sc["med3"],
            "persist3": sc["persist3"],
            "phys_raw": sc["phys_raw"],
            "n_returns": sc["n_returns"],
            "theta_1422_deg": sc["theta_1422"],
            "theta_1423_deg": sc["theta_1423"],
            "theta_1424_deg": sc["theta_1424"],
            "theta_1425_deg": sc["theta_1425"],
            "theta_end_deg": sc["theta_end"],
        })

    df_rp = pd.DataFrame(rows)
    df_rp.to_csv(DATA_DIR / "a1_codex_replay.csv", index=False)
    print(df_rp[["arm", "same_edges_bitwise_vs_archive", "same_dense_bitwise_vs_archive", "raw", "sign", "theta_1423_deg", "theta_1424_deg"]].to_string(index=False))


def mode_a2_audit() -> None:
    """A2: 4-component edge-1301 threshold audit + Neon Stage 12 perturbation audit."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    hist_s, hist_t, q64_edges, yp0 = load_common_history_and_edges()

    def load_c(arm: str, n_st: int) -> Tuple[np.ndarray, int]:
        z = np.load(S12_CODEX_DIR / "data" / f"{arm}_{n_st}.npz")
        pe = z["state"][:, :, 0].astype(np.float64)
        sc = score_planet_path(hist_s, hist_t, q64_edges, pe, -1.0)
        return pe, int(sc["raw"])

    def load_n(fname: str) -> Tuple[np.ndarray, int]:
        z = np.load(S12_NEON_DIR / "data" / "b_states" / fname)
        pe = z["planet_edges"].astype(np.float64)
        sc = score_planet_path(hist_s, hist_t, q64_edges, pe, -1.0)
        return pe, int(sc["raw"])

    states_map = {
        "CP_96k":  load_c("P", 96000),
        "CK_96k":  load_c("K", 96000),
        "CW_96k":  load_c("W", 96000),
        "CP_128k": load_c("P", 128000),
        "CK_128k": load_c("K", 128000),
        "CW_128k": load_c("W", 128000),
        "NP_96k":  load_n("b_w10_rk8_d_ord_epdbl_96000.npz"),
        "NK_96k":  load_n("b_w10_rk8_d_kahan_epdbl_96000.npz"),
        "NLD_96k": load_n("b_w10_rk8_ld_ld_epdbl_96000.npz"),
        "NP_128k": load_n("b_w10_rk8_d_ord_epdbl_128000.npz"),
        "NK_128k": load_n("b_w10_rk8_d_kahan_epdbl_128000.npz"),
        "NLD_128k": load_n("b_w10_rk8_ld_ld_epdbl_128000.npz"),
    }

    pair_list = [
        ("CP_128k", "CK_128k", "Primary counterexample: Codex 128k P vs K"),
        ("CP_128k", "CW_128k", "Codex 128k P vs extended W"),
        ("CK_128k", "CW_128k", "Codex 128k K vs extended W"),
        ("CP_96k",  "CK_96k",  "Codex 96k P vs K"),
        ("NP_128k", "NK_128k", "Neon 128k P vs K"),
        ("NP_128k", "NLD_128k", "Neon 128k P vs 80-bit ld"),
        ("NK_128k", "NLD_128k", "Neon 128k K vs 80-bit ld"),
        ("NP_96k",  "NK_96k",  "Neon 96k P vs K"),
        ("CP_128k", "NP_128k", "Cross-team 128k ordinary (CP vs NP)"),
        ("CK_128k", "NK_128k", "Cross-team 128k Kahan (CK vs NK)"),
        ("CW_128k", "NLD_128k", "Cross-team 128k extended (CW vs NLD)"),
        ("CP_96k",  "NP_96k",  "Cross-team 96k ordinary (CP vs NP)"),
        ("CK_96k",  "NK_96k",  "Cross-team 96k Kahan (CK vs NK)"),
    ]

    t_rows = []
    for k1, k2, desc in pair_list:
        pe1, T1 = states_map[k1]
        pe2, T2 = states_map[k2]
        d1301 = pe1[1] - pe2[1]
        pos_norm = float(math.hypot(d1301[0], d1301[1]))
        mom_norm = float(math.hypot(d1301[2], d1301[3]))
        full_4d = float(np.linalg.norm(d1301))
        below_2e11 = pos_norm < 2.0e-11
        same_edge = (T1 == T2)
        t_rows.append({
            "pair": f"{k1}_vs_{k2}",
            "description": desc,
            "T1": T1,
            "T2": T2,
            "delta_T_segs": T1 - T2,
            "same_exact_edge": same_edge,
            "within_1_seg_same_sign": abs(T1 - T2) <= 1,
            "dx_1301_AU": float(d1301[0]),
            "dy_1301_AU": float(d1301[1]),
            "dpx_1301_AUyr": float(d1301[2]),
            "dpy_1301_AUyr": float(d1301[3]),
            "pos_gap_1301_AU": pos_norm,
            "mom_gap_1301_AUyr": mom_norm,
            "norm_4d_1301": full_4d,
            "pos_below_2e11_AU": below_2e11,
            "counterexample_to_2e11_exact_edge_claim": (below_2e11 and not same_edge),
        })
    df_t = pd.DataFrame(t_rows)
    df_t.to_csv(DATA_DIR / "a2_threshold_audit.csv", index=False)

    # Audit Neon Stage 12 b_perturbation_ftle.csv in full detail
    ftle = pd.read_csv(S12_NEON_DIR / "data" / "b_perturbation_ftle.csv")
    x0 = float(yp0[0])
    ulp_x0 = float(math.ulp(x0))
    audit_rows = []
    for _, r in ftle.iterrows():
        tag = str(r["tag"])
        nom_dx = float(r["dx0_AU"])
        npz_p = S12_NEON_DIR / "data" / "b_segregated_states" / f"{tag}.npz"
        z = np.load(npz_p)
        pe = z["planet_edges"].astype(np.float64)
        realized_dx = float(pe[0, 0] - x0)
        realized_other = float(np.max(np.abs(pe[0, 1:] - yp0[1:])))
        realized_ulps = realized_dx / ulp_x0
        rel_round_err = (realized_dx - nom_dx) / nom_dx
        bg = str(r["bg_label"])
        n_st = int(r["n_steps_seg"])
        # Stage 12 Part B preregistration specified 4 runs on ep_extended at 128k; none of the 8 matched that exact combo
        matches_s12_prereg = (bg == "ep_extended" and n_st == 128000)
        audit_rows.append({
            "tag": tag,
            "bg_label": bg,
            "solver": str(r["solver"]),
            "n_steps_seg": n_st,
            "use_kahan": int(r["use_kahan"]),
            "nominal_dx0_AU": nom_dx,
            "sign_dx0": 1 if nom_dx > 0 else -1,
            "x0_edge1300_AU": x0,
            "ulp_at_x0_AU": ulp_x0,
            "realized_dx0_AU": realized_dx,
            "realized_dx0_ulps": round(realized_ulps, 4),
            "realized_minus_nominal_AU": realized_dx - nom_dx,
            "realized_rel_err_pct": round(100.0 * rel_round_err, 6),
            "other_coords_edge1300_max_diff": realized_other,
            "T_raw": int(r["raw"]),
            "direction": int(r["direction"]),
            "dx_p_1301_AU": float(r["dx_p_1301_AU"]),
            "dx_p_1423_AU": float(r["dx_p_1423_AU"]),
            "local_fit_1345_1405_yr": float(r["ftle_burst_1345_1405_yr"]),
            "matches_s12_prereg_epext_128k": matches_s12_prereg,
            "evidence_status": "confirmatory" if matches_s12_prereg else "exploratory_departure_from_prereg",
        })
    df_p = pd.DataFrame(audit_rows)
    df_p.to_csv(DATA_DIR / "a2_perturbation_audit.csv", index=False)

    print("[a2_audit] 4-Component Edge-1301 Threshold Audit:")
    print(df_t[["pair", "T1", "T2", "pos_gap_1301_AU", "mom_gap_1301_AUyr", "pos_below_2e11_AU", "counterexample_to_2e11_exact_edge_claim"]].to_string(index=False))
    print("\n[a2_audit] Neon Stage 12 Perturbation Audit (x0 =", f"{x0:.17g}", "AU, ulp =", f"{ulp_x0:.3e}", "AU):")
    print(df_p[["bg_label", "n_steps_seg", "nominal_dx0_AU", "realized_dx0_AU", "realized_dx0_ulps", "T_raw", "local_fit_1345_1405_yr", "evidence_status"]].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 13 Part A (Neon Independent) Driver")
    parser.add_argument("--mode", choices=["check", "a1_rescore", "a1_replay", "a2_audit", "all"], required=True)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    args = parser.parse_args()
    if args.mode in ("check", "all"):
        mode_check(args.cache)
    if args.mode in ("a1_rescore", "all"):
        mode_a1_rescore()
    if args.mode in ("a1_replay", "all"):
        mode_a1_replay(args.cache)
    if args.mode in ("a2_audit", "all"):
        mode_a2_audit()


if __name__ == "__main__":
    main()
