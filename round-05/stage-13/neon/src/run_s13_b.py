#!/usr/bin/env python3
"""
Round 05 Stage 13 Part B (Neon Independent) — Edge-1301 Crossover Continuations

Matrix:
  2 step sizes (96,000 and 128,000 steps/H)
  x 4 exact handoff states at edge 1301 from round-05/stage-13/shared/states.bin (CP, CK, NP, NK)
  x 2 continuation arithmetic modes in Neon's explicit RK8 double (P = plain/ordinary, K = per-segment Kahan)
  = 16 free continuations across 199 segments (1301 -> 1500, first new output 1302).

Modes:
  check     : Verify Stage 13 shared MANIFEST/states.bin/extract.py, Stage 12 shared MANIFEST & 200 .cells,
              compile restart_rk8_s13b.c (zero warnings, exact Stage 12 flags), and verify all 336x12
              probes.csv ep_double hex words bit-for-bit.
  run_96k   : Execute all 8 continuations at 96,000 steps/H (4-core parallel, resume-cached).
  run_128k  : Execute all 8 continuations at 128,000 steps/H (4-core parallel, resume-cached).
  analyze   : Verify 4/4 native restarts bit-for-bit vs Stage 12 Neon archive, score all 16 paths
              on all 4 clocks, and generate comprehensive contrast & edge-detail CSVs.
  all       : Run check, run_96k, run_128k, analyze in sequence.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import ctypes
import hashlib
import json
import math
import os
import platform
import struct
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
STATES_DIR = DATA_DIR / "b_states"

S13_SHARED_DIR = REPO_ROOT / "round-05" / "stage-13" / "shared"
S12_SHARED_DIR = REPO_ROOT / "round-05" / "stage-12" / "shared"
S12_CODEX_DIR = REPO_ROOT / "round-05" / "stage-12" / "codex"
S12_NEON_DIR = REPO_ROOT / "round-05" / "stage-12" / "neon"
S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

C_SRC = STAGE13_DIR / "src" / "restart_rk8_s13b.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s13_b"
)
SCRATCH_SO = SCRATCH_DIR / "librestart_rk8_s13b.so"
DEFAULT_CACHE = Path("/tmp/s12_ephem_cache")

EXPECTED_STATES_BIN_SHA256 = "c7e6d1e7c1a01802573f379ea021f3a8f12a2962e6d7e1df7d89a3f21d073399"
G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
SEG_1230 = 1230
SEG_1300 = 1300
SEG_1301 = 1301
N_SEGS = 199
DENSE_PER_SEG = 64


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_lib(force_rebuild: bool = False) -> ctypes.CDLL:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    if force_rebuild or (not SCRATCH_SO.exists()):
        cmd = [
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra",
            "-shared", "-fPIC", str(C_SRC), "-lm", "-o", str(SCRATCH_SO),
        ]
        subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(SCRATCH_SO))
    lib.get_cells_nbytes.argtypes = []
    lib.get_cells_nbytes.restype = ctypes.c_size_t
    lib.probe_ep_double.argtypes = [
        ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.probe_ep_double.restype = None
    lib.eval_point_s13b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_point_s13b_d.restype = None
    lib.run_restart_rk8_s13b.argtypes = [
        ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_restart_rk8_s13b.restype = ctypes.c_int
    return lib


def load_handoff_states() -> List[Dict[str, object]]:
    """Read states.bin + states.csv and verify exact bit-for-bit consistency and SHA-256."""
    bin_path = S13_SHARED_DIR / "states.bin"
    csv_path = S13_SHARED_DIR / "states.csv"
    actual_sha = sha256_file(bin_path)
    assert actual_sha == EXPECTED_STATES_BIN_SHA256, f"states.bin sha mismatch: {actual_sha}"
    raw_bin = bin_path.read_bytes()
    assert len(raw_bin) == 256, f"Unexpected states.bin length: {len(raw_bin)}"
    arr_bin = np.frombuffer(raw_bin, dtype="<f8").reshape(8, 4).copy()

    rows = []
    with open(csv_path, "r", newline="") as f:
        reader = list(csv.DictReader(f))
    assert len(reader) == 8
    for idx, r in enumerate(reader):
        words = [float.fromhex(r[c]) for c in ("x", "y", "px", "py")]
        packed = struct.pack("<4d", *words)
        assert packed == raw_bin[idx * 32:(idx + 1) * 32], f"Binary/CSV mismatch at row {idx}"
        assert hashlib.sha256(packed).hexdigest() == r["sha256_le4d"], f"Row sha256 mismatch at {idx}"
        assert int(r["edge"]) == 1301
        rows.append({
            "row_idx": idx,
            "id": r["id"],
            "n_steps_seg": int(r["n"]),
            "source_team": r["source"],
            "source_add": r["addition"],
            "edge": 1301,
            "state": arr_bin[idx].copy(),
            "sha256_le4d": r["sha256_le4d"],
            "source_file": r["file"],
            "sha256_file": r["sha256_file"],
        })
    return rows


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


def score_restart_path(
    hist_s: np.ndarray, hist_t: np.ndarray, q64_edges: np.ndarray,
    planet_edges_1301_1500: np.ndarray, lib: ctypes.CDLL, dw10: float = -1.0
) -> Dict[str, object]:
    """Append edge 1301..1500 onto common history through 1300 and score on all 4 clocks."""
    assert planet_edges_1301_1500.shape == (200, 4)
    post_s = np.empty((200, 4, 4), dtype=np.float64)
    post_s[:, :3, :] = q64_edges[1:201]  # official anchors.bin high words at edges 1301..1500
    post_s[:, 3, :] = planet_edges_1301_1500

    post_t = H_SEG * np.arange(SEG_1301, SEG_1301 + 200, dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_1300 + 1], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_1300 + 1], post_t], axis=0)
    assert full_s.shape == (1501, 4, 4)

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

        dth_post = dth[SEG_1301:]  # length 200: edges 1301..1500
        e_post = e_p[SEG_1301:]
        a_post = a_p[SEG_1301:]
        pk_i = int(np.argmax(np.abs(dth_post)))
        esc_mask = (~np.isfinite(a_post)) | (a_post <= 0.0) | (a_post > 5.0) | (e_post >= 1.0)
        escaped = bool(np.any(esc_mask))
        esc_edge = int(SEG_1301 + int(np.flatnonzero(esc_mask)[0])) if escaped else -1

        return {
            "crossed": crossed,
            "raw": k0,
            "sign": cdir,
            "med3": first_m3,
            "persist3": first_3c,
            "n_returns": len(ret_edges),
            "return_edges": ret_edges,
            "reexit_edges": reexit_edges,
            "theta_1301": float(dth[1301]),
            "theta_1302": float(dth[1302]),
            "theta_1303": float(dth[1303]),
            "theta_1422": float(dth[1422]),
            "theta_1423": float(dth[1423]),
            "theta_1424": float(dth[1424]),
            "theta_1425": float(dth[1425]),
            "theta_end": float(dth[1500]),
            "peak_abs_deg": float(abs(dth_post[pk_i])),
            "peak_edge": int(SEG_1301 + pk_i),
            "e_peak": float(np.nanmax(e_post)),
            "escaped": escaped,
            "escape_edge": esc_edge,
            "cutoff_seg": 1500,
            "dth_1301_1500": dth_post,
        }

    can = _score_one(full_s)
    phys_post = post_s.copy()
    if dw10 != 0.0:
        for idx in range(200):
            st = post_s[idx]
            bc = 0.5 * (st[0] + st[1])
            qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
            px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
            dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
            a_b = math.hypot(dbx, dby)
            lam_b = math.atan2(dby, dbx)
            hmod = ctypes.c_double(0.0)
            grad = (ctypes.c_double * 4)()
            lib.eval_point_s13b_d(qx, qy, px, py, a_b, lam_b, float(dw10), ctypes.byref(hmod), grad)
            phys_post[idx, 3, 2] += float(grad[2])
            phys_post[idx, 3, 3] += float(grad[3])
    phys = _score_one(np.concatenate([hist_s[:SEG_1300 + 1], phys_post], axis=0))
    can["phys_raw"] = phys["raw"]
    can["phys_med3"] = phys["med3"]
    can["phys_persist3"] = phys["persist3"]
    can["phys_n_returns"] = phys["n_returns"]
    can["max_abs_phys_minus_can_deg"] = float(np.max(np.abs(phys["dth_1301_1500"] - can["dth_1301_1500"])))
    return can


def mode_check(cache_dir: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Stage 13 shared handoff verification
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S13_SHARED_DIR, check=True)
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    ext_res = subprocess.run(
        [sys.executable, "extract.py"], cwd=S13_SHARED_DIR, env=env,
        capture_output=True, text=True, check=True,
    )
    handoffs = load_handoff_states()

    # 2. Stage 12 shared ephemeris + 200 cached cells
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S12_SHARED_DIR, check=True)
    subprocess.run(
        ["sha256sum", "-c", "--quiet", str(S12_SHARED_DIR / "cells.sha256")],
        cwd=cache_dir, check=True,
    )

    # 3. Compile restart_rk8_s13b.c fresh and verify all 336x12 probes.csv ep_double hex words bit-for-bit
    lib = ensure_lib(force_rebuild=True)
    nbytes = lib.get_cells_nbytes()
    cell_cache: Dict[int, np.ndarray] = {}
    n_hex_ok = 0
    n_hex_total = 0
    n_probes = 0
    cols = [f"{k}{b}" for b in range(3) for k in ("x", "y", "vx", "vy")]
    out12 = (ctypes.c_double * 12)()
    with open(S12_SHARED_DIR / "probes.csv", newline="") as fp:
        for row in csv.DictReader(fp):
            seg = int(row["segment"])
            n_st = int(row["N"])
            idx = int(row["i"])
            c_val = float(row["c"])
            if seg not in cell_cache:
                buf = np.fromfile(cache_dir / f"{seg}.cells", dtype=np.uint8)
                assert buf.size == nbytes
                cell_cache[seg] = buf
            buf = cell_cache[seg]
            lib.probe_ep_double(buf.ctypes.data, idx, c_val, n_st, out12)
            for m, col in enumerate(cols):
                exp_hex = row[col]
                got_hex = float(out12[m]).hex()
                n_hex_total += 1
                assert got_hex == exp_hex, f"Probe mismatch seg={seg} N={n_st} i={idx} {col}: {got_hex} != {exp_hex}"
                n_hex_ok += 1
            n_probes += 1
    assert n_probes == 336 and n_hex_ok == 336 * 12

    gcc_ver = subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    info = {
        "stage13_shared_manifest_ok": True,
        "stage13_states_bin_sha256": sha256_file(S13_SHARED_DIR / "states.bin"),
        "stage13_states_csv_sha256": sha256_file(S13_SHARED_DIR / "states.csv"),
        "stage13_extract_stdout": ext_res.stdout.strip().splitlines(),
        "stage13_handoff_count": len(handoffs),
        "stage12_shared_manifest_ok": True,
        "stage12_200_cells_ok": True,
        "probes_rows": n_probes,
        "probes_ep_double_hex_exact": f"{n_hex_ok}/{n_hex_total}",
        "gcc_version": gcc_ver,
        "compile_flags": "-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -lm",
        "platform": platform.platform(),
        "python": sys.version.split()[0],
    }
    (DATA_DIR / "b_setup_checks.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"[b:check] OK: states.bin verified, extract.py verified, 200 .cells verified, probes.csv ep_double {n_hex_ok}/{n_hex_total} exact!")


def _run_one_continuation(job: Tuple[Dict[str, object], str, str]) -> Dict[str, object]:
    handoff, cont_add, cache_dir_str = job
    STATES_DIR.mkdir(parents=True, exist_ok=True)
    src_id = str(handoff["id"])
    n_st = int(handoff["n_steps_seg"])
    use_kahan = 1 if cont_add == "K" else 0
    out_path = STATES_DIR / f"b13_{src_id}_to_{cont_add}.npz"

    if out_path.exists():
        z = np.load(out_path)
        return {
            "run_id": f"{src_id}_to_{cont_add}",
            "cached": True,
            "wall_sec": float(z["wall_sec"]),
            "total_steps": int(z["total_steps"]),
            "total_guards": int(z["total_guards"]),
        }

    lib = ensure_lib(force_rebuild=False)
    yp_init = np.ascontiguousarray(handoff["state"], dtype=np.float64)
    out_edges = np.empty((N_SEGS + 1, 4), dtype=np.float64)
    out_dense = np.empty((N_SEGS, DENSE_PER_SEG, 4), dtype=np.float64)
    out_seg_guards = np.empty(N_SEGS, dtype=np.int64)
    out_seg_steps = np.empty(N_SEGS, dtype=np.int64)
    total_guards = ctypes.c_int64(0)
    total_steps = ctypes.c_int64(0)

    t0 = time.monotonic()
    rc = lib.run_restart_rk8_s13b(
        cache_dir_str.encode("utf-8"),
        yp_init.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        1,              # start_offset = 1 -> 1301.cells
        N_SEGS,         # 199 segments -> 1301..1500
        n_st,
        -1.0,           # dw10_const = -1.0 (ramp complete)
        use_kahan,
        DENSE_PER_SEG,
        out_edges.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_dense.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_seg_guards.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        out_seg_steps.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(total_guards),
        ctypes.byref(total_steps),
    )
    wall = round(time.monotonic() - t0, 2)
    assert rc == 0, f"run_restart_rk8_s13b failed with rc={rc} on {src_id}_to_{cont_add}"
    assert np.isfinite(out_edges).all() and np.isfinite(out_dense).all()
    assert np.array_equal(out_edges[0], yp_init)
    assert np.array_equal(out_edges[1:], out_dense[:, -1, :])
    assert int(total_steps.value) == N_SEGS * n_st

    np.savez_compressed(
        out_path,
        planet_edges=out_edges,
        planet_dense=out_dense,
        seg_guards=out_seg_guards,
        seg_steps=out_seg_steps,
        total_guards=int(total_guards.value),
        total_steps=int(total_steps.value),
        wall_sec=wall,
        n_steps_seg=n_st,
        use_kahan=use_kahan,
        source_id=src_id,
        source_team=str(handoff["source_team"]),
        source_add=str(handoff["source_add"]),
        cont_add=cont_add,
        start_offset=1,
        n_segs=N_SEGS,
        dw10=-1.0,
        state1301_sha256=str(handoff["sha256_le4d"]),
    )
    return {
        "run_id": f"{src_id}_to_{cont_add}",
        "cached": False,
        "wall_sec": wall,
        "total_steps": int(total_steps.value),
        "total_guards": int(total_guards.value),
    }


def mode_run_tier(n_target: int, cache_dir: Path, workers: int) -> None:
    ensure_lib(force_rebuild=False)
    handoffs = [h for h in load_handoff_states() if int(h["n_steps_seg"]) == n_target]
    assert len(handoffs) == 4
    jobs = [(h, cont_add, str(cache_dir.resolve())) for h in handoffs for cont_add in ("P", "K")]
    t0 = time.monotonic()
    results = []
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_run_one_continuation, j) for j in jobs]
        for fut in cf.as_completed(futs):
            r = fut.result()
            results.append(r)
            print(
                f"[b:run_{n_target}] done {r['run_id']}: wall={r['wall_sec']}s "
                f"steps={r['total_steps']} guards={r['total_guards']} cached={r['cached']}",
                flush=True,
            )
    print(f"[b:run_{n_target}] All 8 continuations finished in {time.monotonic() - t0:.1f}s total wall.")


def mode_analyze() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_lib(force_rebuild=False)
    hist_s, hist_t, q64_edges = load_common_history_and_edges()
    handoffs = load_handoff_states()

    # 1. Native restart bitwise checks (4/4: NP->P and NK->K at 96k and 128k)
    native_rows = []
    for n_st in (96000, 128000):
        for add, s12_mode in (("P", "ord"), ("K", "kahan")):
            src_id = f"N{add}_{n_st}"
            run_id = f"{src_id}_to_{add}"
            new_z = np.load(STATES_DIR / f"b13_{run_id}.npz")
            old_z = np.load(S12_NEON_DIR / "data" / "b_states" / f"b_w10_rk8_d_{s12_mode}_epdbl_{n_st}.npz")

            new_e = new_z["planet_edges"]
            old_e = old_z["planet_edges"][1:]  # edges 1301..1500
            new_d = new_z["planet_dense"]
            old_d = old_z["planet_dense"][1:]  # segments 1301..1499 (199 x 64 x 4)

            same_1301 = bool(np.array_equal(new_e[0], old_e[0]))
            same_edges = bool(np.array_equal(new_e[1:], old_e[1:]))
            same_dense = bool(np.array_equal(new_d, old_d))
            max_e = float(np.max(np.abs(new_e - old_e)))
            max_d = float(np.max(np.abs(new_d - old_d)))
            native_rows.append({
                "run_id": run_id,
                "n_steps_seg": n_st,
                "addition": add,
                "s12_reference_file": f"round-05/stage-12/neon/data/b_states/b_w10_rk8_d_{s12_mode}_epdbl_{n_st}.npz",
                "same_1301_bitwise": same_1301,
                "same_199_edges_bitwise": same_edges,
                "same_12736_dense_bitwise": same_dense,
                "max_edge_diff": max_e,
                "max_dense_diff": max_d,
            })
    df_nat = pd.DataFrame(native_rows)
    df_nat.to_csv(DATA_DIR / "b_native_restarts.csv", index=False)
    print("[b:analyze] Native Restart Bitwise Verification:")
    print(df_nat[["run_id", "same_1301_bitwise", "same_199_edges_bitwise", "same_12736_dense_bitwise", "max_edge_diff", "max_dense_diff"]].to_string(index=False))

    # 2. Score all 16 Part B continuations
    ev_rows = []
    scored_cache: Dict[str, Tuple[np.ndarray, Dict[str, object]]] = {}
    for h in handoffs:
        src_id = str(h["id"])
        n_st = int(h["n_steps_seg"])
        src_team = str(h["source_team"])
        src_add = str(h["source_add"])
        ref_src_T = 1424 if src_id == "CP_128000" else 1423
        for cont_add in ("P", "K"):
            run_id = f"{src_id}_to_{cont_add}"
            z = np.load(STATES_DIR / f"b13_{run_id}.npz")
            pe = z["planet_edges"].astype(np.float64)
            sc = score_restart_path(hist_s, hist_t, q64_edges, pe, lib, dw10=-1.0)
            scored_cache[run_id] = (pe, sc)
            is_native = (src_team == "N" and src_add == cont_add)
            ev_rows.append({
                "run_id": run_id,
                "n_steps_seg": n_st,
                "source_id": src_id,
                "source_team": src_team,
                "source_add": src_add,
                "cont_solver": "neon_rk8_d",
                "cont_add": cont_add,
                "is_native_restart": is_native,
                "s12_source_archive_T": ref_src_T,
                "total_steps": int(z["total_steps"]),
                "total_guards": int(z["total_guards"]),
                "wall_sec": float(z["wall_sec"]),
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
                "theta_1301_deg": sc["theta_1301"],
                "theta_1302_deg": sc["theta_1302"],
                "theta_1303_deg": sc["theta_1303"],
                "theta_1422_deg": sc["theta_1422"],
                "theta_1423_deg": sc["theta_1423"],
                "theta_1424_deg": sc["theta_1424"],
                "theta_1425_deg": sc["theta_1425"],
                "theta_end_deg": sc["theta_end"],
                "peak_abs_deg": sc["peak_abs_deg"],
                "peak_edge": sc["peak_edge"],
                "e_peak": sc["e_peak"],
                "max_abs_phys_minus_can_deg": sc["max_abs_phys_minus_can_deg"],
                "escaped": sc["escaped"],
                "escape_edge": sc["escape_edge"],
            })

    df_ev = pd.DataFrame(ev_rows)
    df_ev.to_csv(DATA_DIR / "b_events.csv", index=False)

    # Compact 1422-1425 edge detail table
    ref_1423 = float(df_ev.loc[df_ev["run_id"] == "NK_128000_to_K", "theta_1423_deg"].iloc[0])
    df_e4 = df_ev[[
        "run_id", "n_steps_seg", "source_team", "source_add", "cont_add", "is_native_restart",
        "raw", "sign", "med3", "persist3", "phys_raw", "n_returns",
        "theta_1422_deg", "theta_1423_deg", "theta_1424_deg", "theta_1425_deg",
    ]].copy()
    df_e4["delta_theta_1423_vs_NK128K_deg"] = df_e4["theta_1423_deg"] - ref_1423
    df_e4.to_csv(DATA_DIR / "b_edges_1422_1425.csv", index=False)

    print("\n[b:analyze] All 16 Part B Continuations (Edges 1422-1425 & All 4 Clocks):")
    print(df_e4[["run_id", "raw", "sign", "med3", "persist3", "phys_raw", "theta_1422_deg", "theta_1423_deg", "theta_1424_deg", "delta_theta_1423_vs_NK128K_deg"]].to_string(index=False))

    # Load Codex Stage 12 archived trajectories (1301..1500) for cross-solver contrast on identical handoff states
    codex_cache: Dict[str, Tuple[np.ndarray, Dict[str, object]]] = {}
    for n_st in (96000, 128000):
        for add in ("P", "K"):
            z = np.load(S12_CODEX_DIR / "data" / f"{add}_{n_st}.npz")
            pe = z["state"][1:, :, 0].astype(np.float64)  # edges 1301..1500
            sc = score_restart_path(hist_s, hist_t, q64_edges, pe, lib, dw10=-1.0)
            codex_cache[f"CodexArch_C{add}_{n_st}"] = (pe, sc)

    all_cache = {**scored_cache, **codex_cache}

    # 3. Comprehensive contrast matrix
    contrast_specs: List[Tuple[str, int, str, str, str]] = []
    for n_st in (128000, 96000):
        # A. Inherited-state contrasts (fixed Neon continuation & fixed N)
        contrast_specs.extend([
            ("inherited_state_cross_team", n_st, f"CP_{n_st}_to_P", f"NP_{n_st}_to_P", "Fixed Neon plain cont: CP vs NP"),
            ("inherited_state_cross_team", n_st, f"CP_{n_st}_to_K", f"NP_{n_st}_to_K", "Fixed Neon Kahan cont: CP vs NP"),
            ("inherited_state_cross_team", n_st, f"CK_{n_st}_to_P", f"NK_{n_st}_to_P", "Fixed Neon plain cont: CK vs NK"),
            ("inherited_state_cross_team", n_st, f"CK_{n_st}_to_K", f"NK_{n_st}_to_K", "Fixed Neon Kahan cont: CK vs NK"),
            ("inherited_state_within_team", n_st, f"CP_{n_st}_to_P", f"CK_{n_st}_to_P", "Fixed Neon plain cont: CP vs CK"),
            ("inherited_state_within_team", n_st, f"CP_{n_st}_to_K", f"CK_{n_st}_to_K", "Fixed Neon Kahan cont: CP vs CK"),
            ("inherited_state_within_team", n_st, f"NP_{n_st}_to_P", f"NK_{n_st}_to_P", "Fixed Neon plain cont: NP vs NK"),
            ("inherited_state_within_team", n_st, f"NP_{n_st}_to_K", f"NK_{n_st}_to_K", "Fixed Neon Kahan cont: NP vs NK"),
            # B. Subsequent-summation contrasts (fixed exact 1301 state & fixed N)
            ("subsequent_summation", n_st, f"CP_{n_st}_to_P", f"CP_{n_st}_to_K", "Fixed CP state: Neon plain vs Kahan"),
            ("subsequent_summation", n_st, f"CK_{n_st}_to_P", f"CK_{n_st}_to_K", "Fixed CK state: Neon plain vs Kahan"),
            ("subsequent_summation", n_st, f"NP_{n_st}_to_P", f"NP_{n_st}_to_K", "Fixed NP state: Neon plain vs Kahan"),
            ("subsequent_summation", n_st, f"NK_{n_st}_to_P", f"NK_{n_st}_to_K", "Fixed NK state: Neon plain vs Kahan"),
            # C. Subsequent-integrator contrasts vs Stage 12 Codex archive (fixed exact 1301 state & fixed N)
            ("subsequent_integrator_vs_s12codex", n_st, f"CodexArch_CP_{n_st}", f"CP_{n_st}_to_P", "Fixed CP state, plain add: Codex DOP853 vs Neon RK8"),
            ("subsequent_integrator_vs_s12codex", n_st, f"CodexArch_CK_{n_st}", f"CK_{n_st}_to_K", "Fixed CK state, Kahan add: Codex DOP853 vs Neon RK8"),
        ])

    c_rows = []
    for cat, n_st, id1, id2, desc in contrast_specs:
        pe1, sc1 = all_cache[id1]
        pe2, sc2 = all_cache[id2]
        diff = pe1 - pe2  # shape (200, 4) for edges 1301..1500
        dth_diff = sc1["dth_1301_1500"] - sc2["dth_1301_1500"]
        abs_dth = np.abs(dth_diff)

        def first_over(thresh: float) -> int:
            idx = np.flatnonzero(abs_dth > thresh)
            return int(SEG_1301 + idx[0]) if len(idx) > 0 else -1

        c_rows.append({
            "category": cat,
            "n_steps_seg": n_st,
            "path_1": id1,
            "path_2": id2,
            "description": desc,
            "T1": sc1["raw"],
            "T2": sc2["raw"],
            "delta_T": int(sc1["raw"]) - int(sc2["raw"]),
            "pos_diff_1301_AU": float(math.hypot(diff[0, 0], diff[0, 1])),
            "mom_diff_1301_AUyr": float(math.hypot(diff[0, 2], diff[0, 3])),
            "pos_diff_1302_AU": float(math.hypot(diff[1, 0], diff[1, 1])),
            "mom_diff_1302_AUyr": float(math.hypot(diff[1, 2], diff[1, 3])),
            "pos_diff_1303_AU": float(math.hypot(diff[2, 0], diff[2, 1])),
            "mom_diff_1303_AUyr": float(math.hypot(diff[2, 2], diff[2, 3])),
            "dtheta_1301_deg": float(dth_diff[0]),
            "dtheta_1302_deg": float(dth_diff[1]),
            "dtheta_1303_deg": float(dth_diff[2]),
            "dtheta_1423_deg": float(dth_diff[1423 - SEG_1301]),
            "dtheta_1424_deg": float(dth_diff[1424 - SEG_1301]),
            "first_over_1deg": first_over(1.0),
            "first_over_10deg": first_over(10.0),
            "first_over_90deg": first_over(90.0),
            "max_abs_dtheta_deg": float(np.max(abs_dth)),
        })
    df_c = pd.DataFrame(c_rows)
    df_c.to_csv(DATA_DIR / "b_contrasts.csv", index=False)
    print("\n[b:analyze] Key 128k Contrasts:")
    sub_c = df_c[df_c["n_steps_seg"] == 128000]
    print(sub_c[["category", "path_1", "path_2", "T1", "T2", "pos_diff_1301_AU", "pos_diff_1302_AU", "dtheta_1423_deg", "first_over_1deg", "first_over_10deg"]].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 13 Part B (Neon Independent) Driver")
    parser.add_argument("--mode", choices=["check", "run_96k", "run_128k", "analyze", "all"], required=True)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.mode in ("check", "all"):
        mode_check(args.cache)
    if args.mode in ("run_96k", "all"):
        mode_run_tier(96000, args.cache, args.workers)
    if args.mode in ("run_128k", "all"):
        mode_run_tier(128000, args.cache, args.workers)
    if args.mode in ("analyze", "all"):
        mode_analyze()


if __name__ == "__main__":
    main()
