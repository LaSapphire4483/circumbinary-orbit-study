#!/usr/bin/env python3
"""
Round 05 Stage 19 Part A (Neon Independent):
  1. Pre-flight verification (replay-review.sh --verify, manifests, seals, initial bytes).
  2. Native replay of Neon's 4 N96 baselines + 16 N96 direct signed paths using unmodified
     round-05/stage-18/neon/src/rk8_s18.c (bitwise comparison against archived .npz).
  3. Independent archived_rescore from BOTH Codex and Neon raw .npz states for Y, N96,
     C/N, direct at 1e-8 and 1e-7, 96k and 128k across edges 1728..1734, 1740, and 5120 RMS,
     with BOTH midpoint arithmetic orders (sum_first and sub_first), keeping 4-cell gates
     separate from E <= 20%, and then comparing against cross-review matched.csv/unresolved.csv.
  4. Legacy [1729, 1731] trough audit at 64 and 256 points/seg (minimum, earliest time,
     adjacent neighbors, endpoint censoring, and actual handoff gap trough).
  5. Independent recomputation of all 16 midpoints (C, 128k, 1e-8) from Neon raw states
     plus full audit of cross-review Sections 5-6 metrics and dense baseline resonance angles.

All writes strictly confined to round-05/stage-19/neon/ (and compiled .so in /tmp scratch).
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import ctypes
import hashlib
import json
import math
import os
import subprocess
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
S12_SHARED = ROOT / "round-05" / "stage-12" / "shared"
S15_SHARED = ROOT / "round-05" / "stage-15" / "shared"
S18_SHARED = ROOT / "round-05" / "stage-18" / "shared"
S18_NEON = ROOT / "round-05" / "stage-18" / "neon"
S18_CODEX = ROOT / "round-05" / "stage-18" / "codex"
S18_CR = ROOT / "round-05" / "stage-18" / "cross-review"
S19_NEON = ROOT / "round-05" / "stage-19" / "neon"
OUT_DATA = S19_NEON / "data"

SCRATCH_DIR = Path("/tmp/s19_neon_build")
S15_CACHE = Path("/tmp/s15_ephem_cache")

SC = np.array([0.3, 0.3, 2.0 * math.pi / math.sqrt(0.3), 2.0 * math.pi / math.sqrt(0.3)], dtype=np.float64)
EDGES_AUDIT = [1728, 1729, 1730, 1731, 1732, 1733, 1734, 1740]
DIRS_ALL = ["direct", "flat", "flip", "swap", "swaprev", "normal", "turn0", "turn"]


def perth_now_iso() -> str:
    tz = timezone(timedelta(hours=8))
    return datetime.now(tz).isoformat(timespec="seconds")


def write_csv(path: Path, rows: List[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def run_cmd(cmd: List[str], cwd: Path) -> Tuple[int, str]:
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout.strip()


def compile_s18_rk8() -> Path:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    so_path = SCRATCH_DIR / "librk8_s18_replay.so"
    c_src = S18_NEON / "src" / "rk8_s18.c"
    cmd = [
        "gcc", "-std=c11", "-O3", "-march=native",
        "-fno-math-errno", "-ffp-contract=off", "-fno-fast-math",
        "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC",
        str(c_src), "-lm", "-o", str(so_path),
    ]
    rc, out = run_cmd(cmd, ROOT)
    if rc != 0:
        raise RuntimeError(f"gcc failed: {out}")
    return so_path


def load_rk8_lib(so_path: Path) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(so_path))
    p64 = ctypes.POINTER(ctypes.c_double)
    pi64 = ctypes.POINTER(ctypes.c_int64)
    pi32 = ctypes.POINTER(ctypes.c_int32)
    lib.run_cont_rk8_s18.argtypes = [
        ctypes.c_char_p, p64, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        p64, p64, pi64, pi32, pi64, pi32, pi64, pi32, pi64,
    ]
    lib.run_cont_rk8_s18.restype = ctypes.c_int
    lib.eval_dense_obs_s18.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        p64, p64, p64, ctypes.c_double, ctypes.c_double,
        p64, p64, p64, p64, p64, p64, pi32,
    ]
    lib.eval_dense_obs_s18.restype = ctypes.c_int
    return lib


def preflight_checks() -> Dict[str, Any]:
    res: Dict[str, Any] = {}
    rc, out = run_cmd(["bash", "round-05/stage-18/replay-review.sh", "--verify"], ROOT)
    if rc != 0:
        raise RuntimeError(f"replay-review.sh --verify failed: {out}")
    res["replay_review_verify"] = "OK"

    checks = [
        ("s18_shared_manifest", ["sha256sum", "-c", "MANIFEST.sha256"], S18_SHARED),
        ("s15_shared_manifest", ["sha256sum", "-c", "MANIFEST.sha256"], S15_SHARED),
        ("s12_shared_manifest", ["sha256sum", "-c", "MANIFEST.sha256"], S12_SHARED),
        ("s18_neon_seal", ["sha256sum", "-c", "round-05/stage-18/neon/seal_final.txt"], ROOT),
        ("s18_codex_raw", ["sha256sum", "-c", "raw.sha256"], S18_CODEX),
        ("s18_codex_manifest", ["sha256sum", "-c", "MANIFEST.sha256"], S18_CODEX),
    ]
    for name, cmd, cwd in checks:
        rc, out = run_cmd(cmd, cwd)
        if rc != 0:
            raise RuntimeError(f"Preflight check {name} failed:\n{out}")
        res[name] = "OK"

    if not S15_CACHE.exists() or len(list(S15_CACHE.glob("*.cells"))) < 400:
        raise RuntimeError(f"Expected 400 .cells in {S15_CACHE}")
    res["s15_cache_cells"] = len(list(S15_CACHE.glob("*.cells")))
    res["states_bin_sha256"] = hashlib.sha256((S18_SHARED / "states.bin").read_bytes()).hexdigest()
    return res


def replay_one_neon_path(args: Tuple[str, str, int]) -> Dict[str, Any]:
    so_path_str, job_id, n_steps = args
    lib = load_rk8_lib(Path(so_path_str))
    npz_path = S18_NEON / "data" / "states" / f"{job_id}.npz"
    d = np.load(npz_path)
    y0 = np.ascontiguousarray(d["planet_edges"][0], dtype=np.float64)
    old_edges = np.ascontiguousarray(d["planet_edges"], dtype=np.float64)
    old_dense = np.ascontiguousarray(d["planet_dense"], dtype=np.float64)

    out_edges = np.zeros((21, 4), dtype=np.float64)
    out_dense = np.zeros((20, 256, 4), dtype=np.float64)
    seg_g = np.zeros(20, dtype=np.int64)
    seg_r = np.zeros(20, dtype=np.int32)
    seg_s = np.zeros(20, dtype=np.int64)
    completed = ctypes.c_int32(0)
    tot_g = ctypes.c_int64(0)
    g_reason = ctypes.c_int32(0)
    tot_s = ctypes.c_int64(0)

    p64 = ctypes.POINTER(ctypes.c_double)
    pi64 = ctypes.POINTER(ctypes.c_int64)
    pi32 = ctypes.POINTER(ctypes.c_int32)

    t0 = time.perf_counter()
    rc = lib.run_cont_rk8_s18(
        str(S15_CACHE).encode("utf-8"),
        y0.ctypes.data_as(p64),
        1720, 20, n_steps,
        0.0, -1.0, 256,
        out_edges.ctypes.data_as(p64),
        out_dense.ctypes.data_as(p64),
        seg_g.ctypes.data_as(pi64),
        seg_r.ctypes.data_as(pi32),
        seg_s.ctypes.data_as(pi64),
        ctypes.byref(completed),
        ctypes.byref(tot_g),
        ctypes.byref(g_reason),
        ctypes.byref(tot_s),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"Replay failed for {job_id}: rc={rc}")

    e_diff_bits = int(np.count_nonzero(out_edges.view(np.uint64) != old_edges.view(np.uint64)))
    d_diff_bits = int(np.count_nonzero(out_dense.view(np.uint64) != old_dense.view(np.uint64)))
    max_e_abs = float(np.max(np.abs(out_edges - old_edges)))
    max_d_abs = float(np.max(np.abs(out_dense - old_dense)))

    return {
        "evidence_layer": "native_replay",
        "job_id": job_id,
        "steps_per_seg": n_steps,
        "completed_segs": int(completed.value),
        "total_steps": int(tot_s.value),
        "archived_total_steps": int(d["total_steps"]),
        "total_guards": int(tot_g.value),
        "archived_total_guards": int(d["total_guards"]),
        "edge_diff_float64_count": e_diff_bits,
        "dense_diff_float64_count": d_diff_bits,
        "max_edge_abs_diff": max_e_abs,
        "max_dense_abs_diff": max_d_abs,
        "bitwise_exact": (e_diff_bits == 0 and d_diff_bits == 0 and int(tot_g.value) == 0),
        "wall_sec": round(dt, 3),
    }


def load_team_n96_arrays() -> Tuple[Dict[str, Dict[str, np.ndarray]], Dict[str, Dict[str, np.ndarray]], List[Dict[str, Any]]]:
    """Load raw states for N96 (centers 2 and 3) base + direct for BOTH Codex and Neon, verifying initial bytes."""
    states_bin = np.fromfile(S18_SHARED / "states.bin", dtype="<f8").reshape(132, 4)
    byte_rows: List[Dict[str, Any]] = []

    codex_raw: Dict[str, Dict[str, np.ndarray]] = {}
    neon_raw: Dict[str, Dict[str, np.ndarray]] = {}

    row_map = {
        ("N96_C", "base", 0, 0): 66,
        ("N96_C", "direct", 8, -1): 67,
        ("N96_C", "direct", 8, 1): 68,
        ("N96_C", "direct", 7, -1): 69,
        ("N96_C", "direct", 7, 1): 70,
        ("N96_N", "base", 0, 0): 99,
        ("N96_N", "direct", 8, -1): 100,
        ("N96_N", "direct", 8, 1): 101,
        ("N96_N", "direct", 7, -1): 102,
        ("N96_N", "direct", 7, 1): 103,
    }

    for n_steps in (96000, 128000):
        # Load Codex
        b_npz = np.load(S18_CODEX / "data" / f"base_{n_steps}.npz")
        d2_npz = np.load(S18_CODEX / "data" / f"direct2_{n_steps}.npz")
        d3_npz = np.load(S18_CODEX / "data" / f"direct3_{n_steps}.npz")

        def extract_codex(npz: Any, idx: int, expected_id: str, expected_row: int) -> Dict[str, np.ndarray]:
            assert str(npz["ids"][idx]) == expected_id, f"ID mismatch: {npz['ids'][idx]} != {expected_id}"
            assert int(npz["rows"][idx]) == expected_row, f"Row mismatch: {npz['rows'][idx]} != {expected_row}"
            edges = np.ascontiguousarray(npz["edges"][:, idx, :], dtype=np.float64)   # (21, 4)
            dense = np.ascontiguousarray(npz["dense"][:, :, idx, :], dtype=np.float64)  # (20, 256, 4)
            guards = int(np.sum(npz["stats"][:, idx, 0]))
            steps = int(np.sum(npz["stats"][:, idx, 1]))
            return {"edges": edges, "dense": dense, "guards": np.array(guards), "steps": np.array(steps), "timeout": npz["timeout"]}

        codex_map = {
            f"N96_C_base_0_0_{n_steps}": (b_npz, 2, 66),
            f"N96_N_base_0_0_{n_steps}": (b_npz, 3, 99),
            f"N96_C_direct_8_-1_{n_steps}": (d2_npz, 0, 67),
            f"N96_C_direct_8_1_{n_steps}": (d2_npz, 1, 68),
            f"N96_C_direct_7_-1_{n_steps}": (d2_npz, 2, 69),
            f"N96_C_direct_7_1_{n_steps}": (d2_npz, 3, 70),
            f"N96_N_direct_8_-1_{n_steps}": (d3_npz, 0, 100),
            f"N96_N_direct_8_1_{n_steps}": (d3_npz, 1, 101),
            f"N96_N_direct_7_-1_{n_steps}": (d3_npz, 2, 102),
            f"N96_N_direct_7_1_{n_steps}": (d3_npz, 3, 103),
        }

        for jid, (npz, idx, r_idx) in codex_map.items():
            c_arr = extract_codex(npz, idx, jid, r_idx)
            codex_raw[jid] = c_arr
            n_npz = np.load(S18_NEON / "data" / "states" / f"{jid}.npz")
            n_arr = {
                "edges": np.ascontiguousarray(n_npz["planet_edges"], dtype=np.float64),
                "dense": np.ascontiguousarray(n_npz["planet_dense"], dtype=np.float64),
                "guards": np.array(int(n_npz["total_guards"])),
                "steps": np.array(int(n_npz["total_steps"])),
                "timeout": n_npz["timeout"],
            }
            neon_raw[jid] = n_arr

            ref_bytes = states_bin[r_idx].tobytes()
            c_bytes = c_arr["edges"][0].tobytes()
            n_bytes = n_arr["edges"][0].tobytes()
            byte_rows.append({
                "evidence_layer": "archived_rescore",
                "job_id": jid,
                "states_bin_row": r_idx,
                "codex_init_bytes_exact": (c_bytes == ref_bytes),
                "neon_init_bytes_exact": (n_bytes == ref_bytes),
                "codex_vs_neon_init_exact": (c_bytes == n_bytes),
                "codex_guards": int(c_arr["guards"]),
                "neon_guards": int(n_arr["guards"]),
                "codex_steps": int(c_arr["steps"]),
                "neon_steps": int(n_arr["steps"]),
                "codex_edges_shape": str(c_arr["edges"].shape),
                "neon_edges_shape": str(n_arr["edges"].shape),
                "codex_dense_shape": str(c_arr["dense"].shape),
                "neon_dense_shape": str(n_arr["dense"].shape),
            })

    return codex_raw, neon_raw, byte_rows


def compute_pair_metrics(
    y0: np.ndarray, ym: np.ndarray, yp: np.ndarray,
    h_actual: float, delta_vec: np.ndarray, delta0_norm: float
) -> Dict[str, float]:
    """
    Compute realized R, G, signal, BOTH midpoint arithmetic orders, and closure E
    for either a single state shape (4,) or a stacked window shape (M, 4).
    """
    if y0.ndim == 1:
        diff_norm = (yp - ym) / SC
        sig = float(np.linalg.norm(diff_norm))
        R = diff_norm / h_actual
        G = float(np.linalg.norm(R))
        mid_num_sum = float(np.linalg.norm((0.5 * (yp + ym) - y0) / SC))
        mid_num_sub = float(np.linalg.norm((0.5 * ((yp - y0) + (ym - y0))) / SC))
        mid_sum = mid_num_sum / (0.5 * sig) if sig > 0.0 else float("nan")
        mid_sub = mid_num_sub / (0.5 * sig) if sig > 0.0 else float("nan")
        d_norm = float(np.linalg.norm(delta_vec))
        E = float(np.linalg.norm(delta0_norm * R - delta_vec) / d_norm) if d_norm > 0.0 else float("nan")
        return {
            "G": G, "signal": sig,
            "mid_sum_first": mid_sum, "mid_sub_first": mid_sub,
            "mid_abs_diff": abs(mid_sum - mid_sub),
            "G_actual": d_norm / delta0_norm, "E": E,
            "Rx": float(R[0]), "Ry": float(R[1]), "Rpx": float(R[2]), "Rpy": float(R[3]),
        }
    else:
        # Stacked window RMS across M points (5120 right endpoints)
        M = y0.shape[0]
        diff_norm = (yp - ym) / SC[None, :]
        sig_rms = float(math.sqrt(np.mean(np.sum(diff_norm ** 2, axis=1))))
        R_arr = diff_norm / h_actual
        G_rms = float(math.sqrt(np.mean(np.sum(R_arr ** 2, axis=1))))
        msum_arr = (0.5 * (yp + ym) - y0) / SC[None, :]
        msub_arr = (0.5 * ((yp - y0) + (ym - y0))) / SC[None, :]
        msum_rms = float(math.sqrt(np.mean(np.sum(msum_arr ** 2, axis=1))))
        msub_rms = float(math.sqrt(np.mean(np.sum(msub_arr ** 2, axis=1))))
        mid_sum = msum_rms / (0.5 * sig_rms)
        mid_sub = msub_rms / (0.5 * sig_rms)
        d_rms = float(math.sqrt(np.mean(np.sum(delta_vec ** 2, axis=1))))
        err_rms = float(math.sqrt(np.mean(np.sum((delta0_norm * R_arr - delta_vec) ** 2, axis=1))))
        E_rms = err_rms / d_rms
        return {
            "G": G_rms, "signal": sig_rms,
            "mid_sum_first": mid_sum, "mid_sub_first": mid_sub,
            "mid_abs_diff": abs(mid_sum - mid_sub),
            "G_actual": d_rms / delta0_norm, "E": E_rms,
            "Rx": float("nan"), "Ry": float("nan"), "Rpx": float("nan"), "Rpy": float("nan"),
        }


def analyze_n96_both_teams(
    codex_raw: Dict[str, Dict[str, np.ndarray]],
    neon_raw: Dict[str, Dict[str, np.ndarray]],
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Full N96 direct independent rescore across edges 1728..1734, 1740, rms5120 + [1729,1731] trough."""
    edge_rows: List[Dict[str, Any]] = []
    gate_rows: List[Dict[str, Any]] = []
    trough_rows: List[Dict[str, Any]] = []

    teams = [("C", codex_raw), ("N", neon_raw)]
    centers = [(2, "C"), (3, "N")]

    # Cache per-(team, center, n, power, tag) for 4-cell gate aggregation & cross-review matching
    cell_cache: Dict[Tuple[str, int, int, int, str], Dict[str, Any]] = {}

    for team, raw in teams:
        for n_steps in (96000, 128000):
            yC = raw[f"N96_C_base_0_0_{n_steps}"]
            yN = raw[f"N96_N_base_0_0_{n_steps}"]
            delta_edges = (yC["edges"] - yN["edges"]) / SC[None, :]
            delta_dense = (yC["dense"].reshape(-1, 4) - yN["dense"].reshape(-1, 4)) / SC[None, :]
            delta0_norm = float(np.linalg.norm(delta_edges[0]))

            for center_id, src in centers:
                y0_e = raw[f"N96_{src}_base_0_0_{n_steps}"]["edges"]
                y0_d = raw[f"N96_{src}_base_0_0_{n_steps}"]["dense"].reshape(-1, 4)
                for power in (8, 7):
                    ym_e = raw[f"N96_{src}_direct_{power}_-1_{n_steps}"]["edges"]
                    yp_e = raw[f"N96_{src}_direct_{power}_1_{n_steps}"]["edges"]
                    ym_d = raw[f"N96_{src}_direct_{power}_-1_{n_steps}"]["dense"].reshape(-1, 4)
                    yp_d = raw[f"N96_{src}_direct_{power}_1_{n_steps}"]["dense"].reshape(-1, 4)
                    h_actual = float(np.linalg.norm((yp_e[0] - ym_e[0]) / SC))

                    # Audit edges 1728..1734 and 1740
                    for seg in EDGES_AUDIT:
                        idx = seg - 1720
                        m = compute_pair_metrics(y0_e[idx], ym_e[idx], yp_e[idx], h_actual, delta_edges[idx], delta0_norm)
                        row = {
                            "evidence_layer": "archived_rescore",
                            "team": team, "center": center_id, "seed": "N96", "source": src,
                            "n": n_steps, "power": power, "epoch": str(seg), "h_actual": h_actual,
                            **m,
                        }
                        edge_rows.append(row)
                        cell_cache[(team, center_id, n_steps, power, str(seg))] = row

                    # Audit 5120 right-endpoint RMS
                    m_rms = compute_pair_metrics(y0_d, ym_d, yp_d, h_actual, delta_dense, delta0_norm)
                    row_rms = {
                        "evidence_layer": "archived_rescore",
                        "team": team, "center": center_id, "seed": "N96", "source": src,
                        "n": n_steps, "power": power, "epoch": "rms5120", "h_actual": h_actual,
                        **m_rms,
                    }
                    edge_rows.append(row_rms)
                    cell_cache[(team, center_id, n_steps, power, "rms5120")] = row_rms

                    # [1729, 1731] legacy trough audit at 64 and 256 pts/seg
                    # Build exact closed interval [1729, 1731]: left endpoint edge 1729 (idx 9)
                    # + seg 1729 dense (s=9, 256 pts) + seg 1730 dense (s=10, 256 pts) => 513 pts
                    y0_w = np.vstack([y0_e[9:10], raw[f"N96_{src}_base_0_0_{n_steps}"]["dense"][9:11].reshape(-1, 4)])
                    ym_w = np.vstack([ym_e[9:10], raw[f"N96_{src}_direct_{power}_-1_{n_steps}"]["dense"][9:11].reshape(-1, 4)])
                    yp_w = np.vstack([yp_e[9:10], raw[f"N96_{src}_direct_{power}_1_{n_steps}"]["dense"][9:11].reshape(-1, 4)])
                    d_w = np.vstack([
                        delta_edges[9:10],
                        (yC["dense"][9:11].reshape(-1, 4) - yN["dense"][9:11].reshape(-1, 4)) / SC[None, :],
                    ])
                    t_256 = 1729.0 + np.arange(513, dtype=np.float64) / 256.0
                    G_256 = np.linalg.norm((yp_w - ym_w) / SC[None, :], axis=1) / h_actual
                    sig_256 = np.linalg.norm((yp_w - ym_w) / SC[None, :], axis=1)
                    mid_sum_256 = np.linalg.norm((0.5 * (yp_w + ym_w) - y0_w) / SC[None, :], axis=1) / (0.5 * sig_256)
                    mid_sub_256 = np.linalg.norm((0.5 * ((yp_w - y0_w) + (ym_w - y0_w))) / SC[None, :], axis=1) / (0.5 * sig_256)
                    G_act_256 = np.linalg.norm(d_w, axis=1) / delta0_norm

                    for cadence, stride in ((64, 4), (256, 1)):
                        sl = slice(0, 513, stride)
                        ts = t_256[sl]
                        gs = G_256[sl]
                        ms = mid_sum_256[sl]
                        mb = mid_sub_256[sl]
                        sg = sig_256[sl]
                        ga = G_act_256[sl]
                        kmin = int(np.argmin(gs))  # earliest index on ties
                        kact = int(np.argmin(ga))
                        cens = "left_endpoint_1729" if kmin == 0 else ("right_endpoint_1731" if kmin == len(gs) - 1 else "interior_uncensored")
                        trough_rows.append({
                            "evidence_layer": "archived_rescore",
                            "team": team, "center": center_id, "source": src,
                            "n": n_steps, "power": power, "cadence_per_seg": cadence,
                            "n_points_closed": len(gs),
                            "k_min": kmin, "t_min": float(ts[kmin]), "G_min": float(gs[kmin]),
                            "signal_at_min": float(sg[kmin]),
                            "mid_sum_at_min": float(ms[kmin]), "mid_sub_at_min": float(mb[kmin]),
                            "t_prev": float(ts[kmin - 1]) if kmin > 0 else float("nan"),
                            "G_prev": float(gs[kmin - 1]) if kmin > 0 else float("nan"),
                            "t_next": float(ts[kmin + 1]) if kmin < len(gs) - 1 else float("nan"),
                            "G_next": float(gs[kmin + 1]) if kmin < len(gs) - 1 else float("nan"),
                            "censoring": cens,
                            "actual_t_min": float(ts[kact]), "actual_G_min": float(ga[kact]),
                        })

    # Joint 4-cell gates (separate from E <= 20% closure)
    for team in ("C", "N"):
        for center_id, src in centers:
            for ep in [str(s) for s in EDGES_AUDIT] + ["rms5120"]:
                c96_8 = cell_cache[(team, center_id, 96000, 8, ep)]
                c96_7 = cell_cache[(team, center_id, 96000, 7, ep)]
                c128_8 = cell_cache[(team, center_id, 128000, 8, ep)]
                c128_7 = cell_cache[(team, center_id, 128000, 7, ep)]
                all4 = [c96_8, c96_7, c128_8, c128_7]
                gs = [x["G"] for x in all4]
                size_f = max(max(c96_8["G"], c96_7["G"]) / min(c96_8["G"], c96_7["G"]),
                             max(c128_8["G"], c128_7["G"]) / min(c128_8["G"], c128_7["G"]))
                step_f = max(max(c96_8["G"], c128_8["G"]) / min(c96_8["G"], c128_8["G"]),
                             max(c96_7["G"], c128_7["G"]) / min(c96_7["G"], c128_7["G"]))
                all_f = max(gs) / min(gs)
                mid_max_sum = max(x["mid_sum_first"] for x in all4)
                mid_max_sub = max(x["mid_sub_first"] for x in all4)
                sig_min = min(x["signal"] for x in all4)
                e_max = max(x["E"] for x in all4)

                pass_4cell_sum = (all_f <= 1.10 and mid_max_sum <= 0.10 and sig_min > 1e-12)
                pass_4cell_sub = (all_f <= 1.10 and mid_max_sub <= 0.10 and sig_min > 1e-12)
                pass_closure = (e_max <= 0.20)

                gate_rows.append({
                    "evidence_layer": "archived_rescore",
                    "team": team, "center": center_id, "source": src, "epoch": ep,
                    "size_factor": size_f, "step_factor": step_f, "all_factor": all_f,
                    "mid_max_sum_first": mid_max_sum, "mid_max_sub_first": mid_max_sub,
                    "mid_order_gate_flip": (pass_4cell_sum != pass_4cell_sub),
                    "signal_min": sig_min,
                    "pass_4cell_common": pass_4cell_sum,
                    "direct_E_max": e_max,
                    "pass_closure_E_0p20": pass_closure,
                    "pass_both": (pass_4cell_sum and pass_closure),
                })

    # Compare our independently computed values against cross-review matched.csv and unresolved.csv
    cr_compare: List[Dict[str, Any]] = []
    with open(S18_CR / "matched.csv", encoding="utf-8") as f:
        m_rows = [r for r in csv.DictReader(f) if r["direction"] == "direct" and r["seed"] == "N96"]
    max_diffs = {"G_C": 0.0, "G_N": 0.0, "E_C": 0.0, "E_N": 0.0, "mid_C": 0.0, "mid_N": 0.0}
    matched_checked = 0
    for r in m_rows:
        t_str = r["t"]
        if t_str == "window":
            ep = "rms5120"
        elif t_str.isdigit() and int(t_str) in EDGES_AUDIT:
            ep = t_str
        else:
            continue
        cid = int(r["center"]); n_s = int(r["n"]); pw = int(r["power"])
        c_row = cell_cache[("C", cid, n_s, pw, ep)]
        n_row = cell_cache[("N", cid, n_s, pw, ep)]
        dGC = abs(c_row["G"] - float(r["G_C"]))
        dGN = abs(n_row["G"] - float(r["G_N"]))
        dEC = abs(c_row["E"] - float(r["E_C"]))
        dEN = abs(n_row["E"] - float(r["E_N"]))
        dMC = abs(c_row["mid_sum_first"] - float(r["mid_C"]))
        dMN = abs(n_row["mid_sum_first"] - float(r["mid_N"]))
        max_diffs["G_C"] = max(max_diffs["G_C"], dGC)
        max_diffs["G_N"] = max(max_diffs["G_N"], dGN)
        max_diffs["E_C"] = max(max_diffs["E_C"], dEC)
        max_diffs["E_N"] = max(max_diffs["E_N"], dEN)
        max_diffs["mid_C"] = max(max_diffs["mid_C"], dMC)
        max_diffs["mid_N"] = max(max_diffs["mid_N"], dMN)
        matched_checked += 1
        if ep in ("1730", "1740", "rms5120"):
            cr_compare.append({
                "source_table": "matched.csv",
                "center": cid, "source": r["source"], "n": n_s, "power": pw, "epoch": ep,
                "G_C_recomp": c_row["G"], "G_C_cr": float(r["G_C"]), "abs_diff_G_C": dGC,
                "G_N_recomp": n_row["G"], "G_N_cr": float(r["G_N"]), "abs_diff_G_N": dGN,
                "ratio_N_over_C": n_row["G"] / c_row["G"],
                "mid_C_recomp": c_row["mid_sum_first"], "mid_C_cr": float(r["mid_C"]), "abs_diff_mid_C": dMC,
                "mid_N_recomp": n_row["mid_sum_first"], "mid_N_cr": float(r["mid_N"]), "abs_diff_mid_N": dMN,
                "E_C_recomp": c_row["E"], "E_C_cr": float(r["E_C"]), "abs_diff_E_C": dEC,
                "E_N_recomp": n_row["E"], "E_N_cr": float(r["E_N"]), "abs_diff_E_N": dEN,
            })

    # Verify unresolved.csv exact match
    gate_map = {(g["team"], g["center"], g["epoch"]): g for g in gate_rows}
    unres_max_diff = 0.0
    unres_flag_mismatches = 0
    with open(S18_CR / "unresolved.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            g = gate_map[(r["team"], int(r["center"]), r["t"])]
            for gk, rk in [("all_factor", "all_factor"), ("mid_max_sum_first", "mid_max"),
                           ("signal_min", "signal_min"), ("direct_E_max", "direct_E_max")]:
                unres_max_diff = max(unres_max_diff, abs(g[gk] - float(r[rk])))
            if str(g["pass_4cell_common"]) != r["eligible"] or str(g["pass_closure_E_0p20"]) != r["closure"]:
                unres_flag_mismatches += 1

    print(f"Cross-review matched.csv checked ({matched_checked} rows) max_diffs: {max_diffs}")
    print(f"Cross-review unresolved.csv max_diff={unres_max_diff:.3e}, flag_mismatches={unres_flag_mismatches}")
    return edge_rows, gate_rows, trough_rows, cr_compare


def audit_16_midpoints_and_section56(lib: ctypes.CDLL) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """Independently recompute all 16 midpoints (C, 128k, 1e-8) from Neon raw states & audit Sections 5-6."""
    # Load sealed Stage 18 b_pairs_1740.csv
    with open(S18_NEON / "data" / "b_pairs_1740.csv", encoding="utf-8") as f:
        s18_pairs = list(csv.DictReader(f))
    s18_map = {(r["seed"], r["source"], r["direction"], int(r["n"]), int(r["power"])): r for r in s18_pairs}

    with open(S18_CR / "report_fixes.csv", encoding="utf-8") as f:
        fixes_map = {(r["seed"], r["source"], r["direction"]): r for r in csv.DictReader(f)}

    mid_rows: List[Dict[str, Any]] = []
    for seed in ("C128", "N96"):
        y0 = np.load(S18_NEON / "data" / "states" / f"{seed}_C_base_0_0_128000.npz")["planet_edges"][-1]
        for dname in DIRS_ALL:
            ym = np.load(S18_NEON / "data" / "states" / f"{seed}_C_{dname}_8_-1_128000.npz")["planet_edges"][-1]
            yp = np.load(S18_NEON / "data" / "states" / f"{seed}_C_{dname}_8_1_128000.npz")["planet_edges"][-1]
            sig = float(np.linalg.norm((yp - ym) / SC))
            msum = float(np.linalg.norm((0.5 * (yp + ym) - y0) / SC) / (0.5 * sig))
            msub = float(np.linalg.norm((0.5 * ((yp - y0) + (ym - y0))) / SC) / (0.5 * sig))
            csv_mid = float(s18_map[(seed, "C", dname, 128000, 8)]["mid_1740"])
            fx = fixes_map.get((seed, "C", dname))
            mid_rows.append({
                "evidence_layer": "archived_rescore",
                "seed": seed, "source": "C", "direction": dname, "n": 128000, "power": 8,
                "raw_mid_sum_first": msum,
                "raw_mid_sub_first": msub,
                "abs_diff_orders": abs(msum - msub),
                "s18_sealed_csv_mid": csv_mid,
                "abs_diff_raw_vs_csv": abs(msum - csv_mid),
                "in_report_fixes": (fx is not None),
                "s18_report_printed": fx["printed"] if fx else f"{csv_mid:.2e}",
                "expected_replacement": f"{msum:.2e}",
                "cr_replacement": fx["replacement"] if fx else "",
                "matches_cr_fix": (fx is None) or (f"{msum:.2e}" == fx["replacement"]),
            })

    # Audit cross-review Sections 5-6 metrics from Neon's sealed Stage 18 CSVs & raw states
    with open(S18_NEON / "data" / "b_q1_superposition.csv", encoding="utf-8") as f:
        q1_rows = list(csv.DictReader(f))
    with open(S18_NEON / "data" / "b_q2_c128_over_n96.csv", encoding="utf-8") as f:
        q2_rows = list(csv.DictReader(f))
    with open(S18_NEON / "data" / "b_within_center_ratios.csv", encoding="utf-8") as f:
        wc_rows = list(csv.DictReader(f))

    dir_q2 = [float(r["ratio_1740"]) for r in q2_rows if r["direction"] == "direct"]
    td_wc = [float(r["ratio_1740"]) for r in wc_rows if r["ratio_name"] == "turn_over_direct"]
    n96_c_swap_q1 = [r for r in q1_rows if r["seed"] == "N96" and r["source"] == "C"
                     and r["target_dir"] == "swap" and r["n"] == "128000" and r["power"] == "8"][0]
    dir_ang_dev = [abs(180.0 - float(r["angle_tan_norm_deg"])) for r in q1_rows if r["target_dir"] == "direct"]

    # All 64 1e-8 cells of Stage 17 four-axis M error, and E_M17 * G across C128/N96 at 1e-7
    m17_e8 = [float(r["s17_M_rel_vec_err"]) for r in s18_pairs if r["power"] == "8"]
    m17_e7_prod = [
        (r["seed"], r["source"], r["direction"], int(r["n"]), float(r["G_1740"]),
         float(r["s17_M_rel_vec_err"]), float(r["G_1740"]) * float(r["s17_M_rel_vec_err"]))
        for r in s18_pairs if r["power"] == "7"
    ]
    n96_c_128_p7 = [x for x in m17_e7_prod if x[0] == "N96" and x[1] == "C" and x[3] == 128000]
    c128_c_128_p7 = [x for x in m17_e7_prod if x[0] == "C128" and x[1] == "C" and x[3] == 128000]

    # Inter-trajectory angle differences across BOTH 1e-8 and 1e-7 (all 128 rows)
    max_dth_can = max(abs(float(r["dth_can_1740_deg"])) for r in s18_pairs)
    max_dth_phys = max(abs(float(r["dth_phys_1740_deg"])) for r in s18_pairs)
    max_dlam = max(abs(float(r["dlam_short_1740_deg"])) for r in s18_pairs)

    # Dense 256/seg baseline resonance angle peaks across 1720..1740 using rk8_s18.c eval_dense_obs_s18
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    q15_20 = np.ascontiguousarray(a15[220 * 65 : 241 * 65 : 65, :, :, 0].reshape(-1, 12), dtype=np.float64)
    p64 = ctypes.POINTER(ctypes.c_double)
    pi32 = ctypes.POINTER(ctypes.c_int32)
    base_dense_peaks: Dict[str, Dict[str, float]] = {}
    for seed in ("C128", "N96"):
        for src in ("C", "N"):
            for n_s in (96000, 128000):
                jid = f"{seed}_{src}_base_0_0_{n_s}"
                d = np.load(S18_NEON / "data" / "states" / f"{jid}.npz")
                y0 = np.ascontiguousarray(d["planet_edges"][0], dtype=np.float64)
                pd = np.ascontiguousarray(d["planet_dense"].reshape(-1, 4), dtype=np.float64)
                nsamp = 20 * 256 + 1
                th_c = np.zeros(nsamp, dtype=np.float64)
                th_p = np.zeros(nsamp, dtype=np.float64)
                ec = np.zeros(nsamp, dtype=np.float64)
                ac = np.zeros(nsamp, dtype=np.float64)
                ep = np.zeros(nsamp, dtype=np.float64)
                ap = np.zeros(nsamp, dtype=np.float64)
                fl = np.zeros(nsamp, dtype=np.int32)
                rc = lib.eval_dense_obs_s18(
                    str(S15_CACHE).encode("utf-8"), 1720, 20, 256,
                    q15_20.ctypes.data_as(p64), y0.ctypes.data_as(p64), pd.ctypes.data_as(p64),
                    0.0, -1.0,
                    th_c.ctypes.data_as(p64), th_p.ctypes.data_as(p64),
                    ec.ctypes.data_as(p64), ac.ctypes.data_as(p64),
                    ep.ctypes.data_as(p64), ap.ctypes.data_as(p64),
                    fl.ctypes.data_as(pi32),
                )
                if rc != 0:
                    raise RuntimeError(f"eval_dense_obs_s18 failed for {jid}: rc={rc}")
                # Unwrap smoothly near 0 (starting near Stage 17 initial angle) — wrap to (-180, 180]
                th_c_deg = (np.degrees(th_c) + 180.0) % 360.0 - 180.0
                th_p_deg = (np.degrees(th_p) + 180.0) % 360.0 - 180.0
                base_dense_peaks[jid] = {
                    "max_abs_th_can_256_deg": float(np.max(np.abs(th_c_deg))),
                    "max_abs_th_phys_256_deg": float(np.max(np.abs(th_p_deg))),
                    "n_viol": int(np.count_nonzero(fl)),
                }

    sec56 = {
        "q2_direct_c128_over_n96_all16_range": [min(dir_q2), max(dir_q2)],
        "wc_turn_over_direct_all16_range": [min(td_wc), max(td_wc)],
        "n96_C_swap_128k_1e8_cancel_factor": float(n96_c_swap_q1["cancellation_factor"]),
        "direct_max_antiparallel_dev_deg": max(dir_ang_dev),
        "s17_M_rel_err_all64_1e8_range": [min(m17_e8), max(m17_e8)],
        "s17_M_E_times_G_N96_C_128k_1e7": {x[2]: x[6] for x in n96_c_128_p7},
        "s17_M_E_times_G_C128_C_128k_1e7": {x[2]: x[6] for x in c128_c_128_p7},
        "max_abs_dth_can_1740_all128_deg": max_dth_can,
        "max_abs_dth_phys_1740_all128_deg": max_dth_phys,
        "max_abs_dlam_short_1740_all128_deg": max_dlam,
        "base_dense_256_peaks": base_dense_peaks,
        "max_base_dense_th_can_deg": max(v["max_abs_th_can_256_deg"] for v in base_dense_peaks.values()),
        "max_base_dense_th_phys_deg": max(v["max_abs_th_phys_256_deg"] for v in base_dense_peaks.values()),
    }
    return mid_rows, sec56


def main() -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    print(f"[{perth_now_iso()}] Stage 19 Part A start")

    pf = preflight_checks()
    print("Pre-flight checks:", json.dumps(pf, indent=2))

    so_path = compile_s18_rk8()
    lib = load_rk8_lib(so_path)

    # 1. Native replay of Neon's 4 N96 baselines + 16 N96 direct signed paths (20 paths)
    replay_jobs: List[Tuple[str, str, int]] = []
    for n_steps in (96000, 128000):
        for src in ("C", "N"):
            replay_jobs.append((str(so_path), f"N96_{src}_base_0_0_{n_steps}", n_steps))
            for pw in (8, 7):
                for sgn in (-1, 1):
                    replay_jobs.append((str(so_path), f"N96_{src}_direct_{pw}_{sgn}_{n_steps}", n_steps))

    print(f"Replaying {len(replay_jobs)} Neon Stage 18 N96 paths with 4 workers...")
    with cf.ProcessPoolExecutor(max_workers=4) as ex:
        replay_rows = list(ex.map(replay_one_neon_path, replay_jobs))
    write_csv(OUT_DATA / "a_neon_native_replay.csv", replay_rows)
    n_exact = sum(1 for r in replay_rows if r["bitwise_exact"])
    print(f"Native replay complete: {n_exact}/{len(replay_rows)} bitwise exact, "
          f"max_edge_diff={max(r['max_edge_abs_diff'] for r in replay_rows):.3e}, "
          f"max_dense_diff={max(r['max_dense_abs_diff'] for r in replay_rows):.3e}")

    # 2. Load raw arrays from BOTH Codex and Neon, verify initial bytes
    codex_raw, neon_raw, byte_rows = load_team_n96_arrays()
    write_csv(OUT_DATA / "a_initial_bytes_audit.csv", byte_rows)
    assert all(r["codex_init_bytes_exact"] and r["neon_init_bytes_exact"] for r in byte_rows), "Initial byte mismatch!"
    print(f"Initial bytes verified: {len(byte_rows)}/{len(byte_rows)} exact 32-byte match for both Codex and Neon.")

    # 3. Independent N96 direct rescore across 1728..1734, 1740, rms5120 + [1729, 1731] trough
    edge_rows, gate_rows, trough_rows, cr_compare = analyze_n96_both_teams(codex_raw, neon_raw)
    write_csv(OUT_DATA / "a_n96_edges_and_rms.csv", edge_rows)
    write_csv(OUT_DATA / "a_n96_4cell_gates.csv", gate_rows)
    write_csv(OUT_DATA / "a_n96_trough_1729_1731.csv", trough_rows)
    write_csv(OUT_DATA / "a_n96_cross_review_compare.csv", cr_compare)

    # 4. Audit 16 midpoints (C, 128k, 1e-8) and Sections 5-6 metrics
    mid_rows, sec56 = audit_16_midpoints_and_section56(lib)
    write_csv(OUT_DATA / "a_16midpoints_audit.csv", mid_rows)

    summary = {
        "timestamp_perth": perth_now_iso(),
        "wall_sec_total": round(time.perf_counter() - t_start, 2),
        "preflight": pf,
        "native_replay_count": len(replay_rows),
        "native_replay_bitwise_exact": n_exact,
        "initial_bytes_all_exact": all(r["codex_init_bytes_exact"] and r["neon_init_bytes_exact"] for r in byte_rows),
        "mid_order_gate_flips": sum(1 for g in gate_rows if g["mid_order_gate_flip"]),
        "max_mid_order_abs_diff": max(r["mid_abs_diff"] for r in edge_rows),
        "n_16midpoints_in_report_fixes": sum(1 for r in mid_rows if r["in_report_fixes"]),
        "all_16midpoints_match_cr_fixes": all(r["matches_cr_fix"] for r in mid_rows),
        "section56_audit": sec56,
    }
    with open(OUT_DATA / "a_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"[{perth_now_iso()}] Stage 19 Part A complete in {summary['wall_sec_total']} s")


if __name__ == "__main__":
    main()
