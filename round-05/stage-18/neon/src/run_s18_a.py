#!/usr/bin/env python3
"""
Round 05 Stage 18 Part A (Neon Independent):
  A1: Archival rescoring of Codex's 8 post-hoc direct-perturbation files (stage-17/codex/diag/base{0..3}_{96k,128k}.npz)
      verified against stage-17/codex/diag/end.csv & design.md (Layer L1 + L2 hash checks).
  A2: Pre-flight integrity checks (replay-review.sh --verify, stage-18/shared MANIFEST & design.py,
      stage-12/15 manifests, 1500 high/low seams, 200+400 .cells, 336+528 ep_double probes, 8 native first-segment
      pilots) + independent Neon RK8+Kahan integration of ALL 40 Phase A paths (8 base + 32 direct = 89.6M steps),
      bitwise verification of all 8 base runs against Stage 17 Neon B1, and full scoring against Neon's own Delta (L2 + L3).
  A3: Independent correction of Stage 17 Neon b1_events.csv 16 persist3 rows from raw Stage 17 B1 states,
      verified against stage-17/cross-review/persist3_alignment.csv + audit of other 3 clocks + synthetic unit tests.
"""

from __future__ import annotations

import concurrent.futures as cf
import csv
import ctypes
import hashlib
import json
import math
import platform
import struct
import subprocess
import sys
import time
from datetime import datetime, timezone, timedelta
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fix_s17_persist3 import score_clock_fixed, run_synthetic_unit_tests

REPO_ROOT = Path(__file__).resolve().parents[4]
S18_SHARED = REPO_ROOT / "round-05" / "stage-18" / "shared"
S18_NEON = REPO_ROOT / "round-05" / "stage-18" / "neon"
DATA_DIR = S18_NEON / "data"
STATES_DIR = DATA_DIR / "states"
CORR_DIR = S18_NEON / "corrections"

S17_CODEX_DIAG = REPO_ROOT / "round-05" / "stage-17" / "codex" / "diag"
S17_CODEX_DATA = REPO_ROOT / "round-05" / "stage-17" / "codex" / "data"
S17_NEON = REPO_ROOT / "round-05" / "stage-17" / "neon"
S17_REVIEW = REPO_ROOT / "round-05" / "stage-17" / "cross-review"
S17_SHARED = REPO_ROOT / "round-05" / "stage-17" / "shared"
S12_SHARED = REPO_ROOT / "round-05" / "stage-12" / "shared"
S15_SHARED = REPO_ROOT / "round-05" / "stage-15" / "shared"
S14_CODEX = REPO_ROOT / "round-05" / "stage-14" / "codex"
S14_NEON = REPO_ROOT / "round-05" / "stage-14" / "neon"
S16_CODEX = REPO_ROOT / "round-05" / "stage-16" / "codex"
S16_NEON = REPO_ROOT / "round-05" / "stage-16" / "neon"
S7_PRE = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

C_SRC = S18_NEON / "src" / "rk8_s18.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s18"
)
SCRATCH_SO = SCRATCH_DIR / "librk8_s18.so"
S12_CACHE = Path("/tmp/s12_ephem_cache")
S15_CACHE = Path("/tmp/s15_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
R_SCALE = 0.3
V_SCALE = 2.0 * math.pi / math.sqrt(R_SCALE)
SCALE_VEC = np.array([R_SCALE, R_SCALE, V_SCALE, V_SCALE], dtype=np.float64)
DW10_Y = 0.0
DW11_Y = -1.0
DENSE_PER_SEG = 256
EXPECTED_S15_ANCHORS_SHA256 = "fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0"


def perth_now_iso() -> str:
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def decode_guard_reason(mask: int) -> str:
    if mask == 0:
        return "none"
    parts = []
    if mask & 1: parts.append("nonfinite")
    if mask & 2: parts.append("inv_a_le_0.2")
    if mask & 4: parts.append("u_ge_0.25")
    return "+".join(parts)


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
    lib.probe_ep_double.argtypes = [
        ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.probe_ep_double.restype = None
    lib.run_cont_rk8_s18.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_cont_rk8_s18.restype = ctypes.c_int
    lib.eval_dense_obs_s18.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    lib.eval_dense_obs_s18.restype = ctypes.c_int
    return lib


def read_state_bin(offset: int) -> np.ndarray:
    raw = (S18_SHARED / "states.bin").read_bytes()
    return np.array(struct.unpack_from("<4d", raw, int(offset)), dtype=np.float64)


def run_preflight_checks(lib: ctypes.CDLL) -> Dict:
    """Verify Stage 17 review, Stage 18 shared inputs, Stage 12/15 seams/probes/cells, and 8 base pilots."""
    subprocess.run(["bash", "round-05/stage-17/replay-review.sh", "--verify"], cwd=REPO_ROOT, check=True)
    subprocess.run(["sha256sum", "--quiet", "-c", "MANIFEST.sha256"], cwd=S18_SHARED, check=True)
    subprocess.run([sys.executable, "design.py"], cwd=S18_SHARED, check=True)
    subprocess.run(["sha256sum", "--quiet", "-c", "MANIFEST.sha256"], cwd=S12_SHARED, check=True)
    subprocess.run(["sha256sum", "--quiet", "-c", "MANIFEST.sha256"], cwd=S15_SHARED, check=True)
    assert sha256_file(S15_SHARED / "anchors.bin") == EXPECTED_S15_ANCHORS_SHA256

    a12 = np.fromfile(S12_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f12 = np.fromfile(S12_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f15 = np.fromfile(S15_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert np.array_equal(a12[-1], a15[0])
    assert np.array_equal(f12[-1], f15[0])

    nbytes = int(lib.get_cells_nbytes())
    assert len(list(S12_CACHE.glob("*.cells"))) == 200
    assert len(list(S15_CACHE.glob("*.cells"))) == 400
    for seg in range(1300, 1500):
        assert (S12_CACHE / f"{seg}.cells").stat().st_size == nbytes
    for seg in range(1500, 1900):
        assert (S15_CACHE / f"{seg}.cells").stat().st_size == nbytes

    def check_probes(probes_path: Path, cache_dir: Path, expected_rows: int) -> Tuple[int, float]:
        max_err = 0.0
        n_rows = 0
        out = (ctypes.c_double * 12)()
        names12 = ["x0", "y0", "vx0", "vy0", "x1", "y1", "vx1", "vy1", "x2", "y2", "vx2", "vy2"]
        with open(probes_path, "r", newline="") as f:
            by_seg: Dict[int, List[Dict]] = {}
            for r in csv.DictReader(f):
                by_seg.setdefault(int(r["segment"]), []).append(r)
            for seg, rows in by_seg.items():
                buf = (cache_dir / f"{seg}.cells").read_bytes()
                arr = np.frombuffer(buf, dtype=np.uint8)
                for r in rows:
                    c = float.fromhex(r["c"]) if r["c"].startswith(("0x", "-0x")) else float(r["c"])
                    lib.probe_ep_double(arr.ctypes.data, int(r["i"]), c, int(r["N"]), out)
                    got = np.array([out[k] for k in range(12)], dtype=np.float64)
                    exp = np.array([float.fromhex(r[nm]) if r[nm].startswith(("0x", "-0x")) else float(r[nm]) for nm in names12], dtype=np.float64)
                    max_err = max(max_err, float(np.max(np.abs(got - exp))))
                    n_rows += 1
        assert n_rows == expected_rows and max_err == 0.0
        return n_rows, max_err

    n336, e336 = check_probes(S12_SHARED / "probes.csv", S12_CACHE, 336)
    n528, e528 = check_probes(S15_SHARED / "probes.csv", S15_CACHE, 528)

    # First-segment pilot on all 8 base jobs (1720 -> 1721) vs Stage 17 Neon B1
    plan = list(csv.DictReader(open(S18_SHARED / "plan.csv")))
    base_jobs = [j for j in plan if j["phase"] == "A" and j["direction"] == "base"]
    assert len(base_jobs) == 8
    pilot_rows = []
    for job in base_jobs:
        yp0 = np.ascontiguousarray(read_state_bin(int(job["offset"])), dtype=np.float64)
        n = int(job["n"])
        out_e = np.zeros((2, 4), dtype=np.float64)
        out_d = np.zeros((1, DENSE_PER_SEG, 4), dtype=np.float64)
        sg = np.zeros(1, dtype=np.int64)
        sr = np.zeros(1, dtype=np.int32)
        ss = np.zeros(1, dtype=np.int64)
        comp = ctypes.c_int32(0)
        tg = ctypes.c_int64(0)
        gr = ctypes.c_int32(0)
        ts = ctypes.c_int64(0)
        t0 = time.perf_counter()
        rc = lib.run_cont_rk8_s18(
            str(S15_CACHE).encode("utf-8"),
            yp0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            1720, 1, n, DW10_Y, DW11_Y, DENSE_PER_SEG,
            out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
        )
        dt = time.perf_counter() - t0
        assert rc == 0 and comp.value == 1 and tg.value == 0 and gr.value == 0
        s17 = np.load(S17_NEON / "data" / "b1_states" / f"{job['seed']}_1720_{job['source']}_base_{n}.npz", allow_pickle=False)
        edge_ok = np.array_equal(out_e, s17["planet_edges"][:2])
        dense_ok = np.array_equal(out_d[0], s17["planet_dense"][0])
        assert edge_ok and dense_ok, f"Pilot mismatch on {job['id']}"
        pilot_rows.append({
            "job_id": job["id"], "seed": job["seed"], "source": job["source"], "n": n,
            "pilot_seg": "1720-1721", "edge_bitwise_ok": bool(edge_ok),
            "dense256_bitwise_ok": bool(dense_ok), "guards": int(tg.value), "wall_sec": dt,
        })
    pd.DataFrame(pilot_rows).to_csv(DATA_DIR / "a_pilot_base_controls.csv", index=False)
    return {
        "replay_review_verify_ok": True,
        "s18_shared_manifest_and_design_ok": True,
        "s18_states_bin_sha256": sha256_file(S18_SHARED / "states.bin"),
        "s12_s15_manifests_and_seams_ok": True,
        "cells_200_and_400_ok": True,
        "probes_336_max_err": e336,
        "probes_528_max_err": e528,
        "pilot_8_base_bitwise_ok": True,
    }


def run_a1_codex_rescore() -> Dict:
    """A1: Verify Codex diag hashes (L2) and rescore all 8 raw base{j}_{n}.npz against end.csv (L1)."""
    subprocess.run(["sha256sum", "--quiet", "-c", "diag/raw.sha256"], cwd=S17_CODEX_DIAG.parent, check=True)
    subprocess.run(["sha256sum", "--quiet", "-c", "diag/derived.sha256"], cwd=S17_CODEX_DIAG.parent, check=True)

    df_end = pd.read_csv(S17_CODEX_DIAG / "end.csv")
    starts17 = np.frombuffer((S17_SHARED / "starts.bin").read_bytes(), dtype="<f8").reshape(8, 4)[:4]
    delta_map = {
        "C128": (starts17[0] - starts17[1]) / SCALE_VEC,
        "N96": (starts17[2] - starts17[3]) / SCALE_VEC,
    }
    v_map = {k: d / float(np.linalg.norm(d)) for k, d in delta_map.items()}
    center_meta = [(0, "C128", "C"), (1, "C128", "N"), (2, "N96", "C"), (3, "N96", "N")]

    # Load Codex Stage 17 B1 baselines (for Delta and midpoint check)
    c_b1 = {}
    for _, seed, src in center_meta:
        for n in (96000, 128000):
            d = np.load(S17_CODEX_DATA / f"{seed}_1720_{src}_base_{n}.npz", allow_pickle=False)
            c_b1[(seed, src, n)] = d["state"][:21].astype(np.float64)

    rows = []
    # First compute all 16 cells, then attach per-center 4-cell spread
    raw_cells = []
    for j, seed, src in center_meta:
        delta = delta_map[seed]
        d_norm = float(np.linalg.norm(delta))
        v = v_map[seed]
        for n in (96000, 128000):
            z = np.load(S17_CODEX_DIAG / f"base{j}_{n}.npz", allow_pickle=False)
            assert not bool(z["timeout"])
            edges = z["edges"].astype(np.float64)  # (21, 4, 4)
            dense = z["dense"].astype(np.float64)  # (20, 256, 4, 4)
            assert np.array_equal(edges[1:], dense[:, 255, :, :])
            base_e = c_b1[(seed, src, n)]
            Delta_c = (c_b1[(seed, "C", n)][-1] - c_b1[(seed, "N", n)][-1]) / SCALE_VEC
            Delta_norm = float(np.linalg.norm(Delta_c))
            actual_gain = Delta_norm / d_norm

            # Pair order: (0,1)=1e-8 (-,+), (2,3)=1e-7 (-,+)
            for power, idx_m, idx_p in [(8, 0, 1), (7, 2, 3)]:
                eps = 10.0 ** (-power)
                ym, yp = edges[:, idx_m, :], edges[:, idx_p, :]
                dz0 = (yp[0] - ym[0]) / SCALE_VEC
                h = float(np.linalg.norm(dz0))
                # Confirm sign order (+ aligns with +v)
                cos_sign = float(np.dot(dz0 / h, v))
                assert cos_sign > 0.999999, f"Sign order mismatch center={j} power={power}"
                dir_err = float(np.linalg.norm(dz0 / h - v))

                dz_end = (yp[-1] - ym[-1]) / SCALE_VEC
                sig = float(np.linalg.norm(dz_end))
                R_vec = dz_end / h
                G = float(np.linalg.norm(R_vec))
                rel = float(np.linalg.norm(d_norm * R_vec - Delta_c) / Delta_norm)
                mid_vec = (0.5 * (yp[-1] + ym[-1]) - base_e[-1]) / SCALE_VEC
                mid = float(np.linalg.norm(mid_vec) / (0.5 * sig))

                # Compare against end.csv row
                ref = df_end[(df_end["seed"] == seed) & (df_end["source"] == src) &
                             (df_end["n"] == n) & np.isclose(df_end["eps"], eps)].iloc[0]
                raw_cells.append({
                    "evidence_layer": "L1_codex_diag_rescore",
                    "center": j, "seed": seed, "source": src, "n": n, "power": power, "eps": eps,
                    "h_actual": h, "cos_sign_order": cos_sign, "dir_error": dir_err,
                    "actual_gain": actual_gain, "gain_G": G, "rel_E": rel, "mid_ratio": mid,
                    "signal": sig,
                    "ref_gain": float(ref["gain"]), "ref_rel": float(ref["rel"]),
                    "ref_mid": float(ref["mid"]), "ref_axis_rel": float(ref["axis_rel"]),
                    "diff_gain": abs(G - float(ref["gain"])),
                    "diff_rel": abs(rel - float(ref["rel"])),
                    "diff_mid": abs(mid - float(ref["mid"])),
                    "improves_over_axis_rel": bool(rel < float(ref["axis_rel"])),
                })

    df_res = pd.DataFrame(raw_cells)
    # Compute 4-cell spread per center and separate size/grid spreads + gate checks
    spreads = {}
    for j in range(4):
        sub = df_res[df_res["center"] == j]
        spreads[j] = float(sub["gain_G"].max() / sub["gain_G"].min())
    df_res["spread_4cell"] = df_res["center"].map(spreads)
    df_res["pass_mid_0p10"] = df_res["mid_ratio"] <= 0.10
    df_res["pass_sig_1e12"] = df_res["signal"] > 1e-12
    df_res["pass_spread_1p10"] = df_res["spread_4cell"] <= 1.10
    df_res["pass_E_0p20"] = df_res["rel_E"] <= 0.20
    df_res["all_gates_pass"] = df_res["pass_mid_0p10"] & df_res["pass_sig_1e12"] & df_res["pass_spread_1p10"] & df_res["pass_E_0p20"]
    df_res.to_csv(DATA_DIR / "a1_codex_diag_rescore.csv", index=False)

    n96_1e7_improved = int(df_res[(df_res["seed"] == "N96") & (df_res["power"] == 7)]["improves_over_axis_rel"].sum())
    return {
        "codex_hashes_ok": True,
        "max_diff_gain_vs_end_csv": float(df_res["diff_gain"].max()),
        "max_diff_rel_vs_end_csv": float(df_res["diff_rel"].max()),
        "max_diff_mid_vs_end_csv": float(df_res["diff_mid"].max()),
        "all_16_cells_pass": bool(df_res["all_gates_pass"].all()),
        "n96_1e7_improved_count_of_4": n96_1e7_improved,
    }


def _worker_rk8(job: Dict) -> Dict:
    jid = job["id"]
    n = int(job["n"])
    yp0 = np.ascontiguousarray(read_state_bin(int(job["offset"])), dtype=np.float64)
    lib = ensure_lib(force_rebuild=False)
    n_segs = 20
    out_e = np.zeros((n_segs + 1, 4), dtype=np.float64)
    out_d = np.zeros((n_segs, DENSE_PER_SEG, 4), dtype=np.float64)
    sg = np.zeros(n_segs, dtype=np.int64)
    sr = np.zeros(n_segs, dtype=np.int32)
    ss = np.zeros(n_segs, dtype=np.int64)
    comp = ctypes.c_int32(0)
    tg = ctypes.c_int64(0)
    gr = ctypes.c_int32(0)
    ts = ctypes.c_int64(0)

    t0 = time.perf_counter()
    rc = lib.run_cont_rk8_s18(
        str(S15_CACHE).encode("utf-8"),
        yp0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        1720, n_segs, n, DW10_Y, DW11_Y, DENSE_PER_SEG,
        out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"rk8_s18 failed rc={rc} on {jid}")

    STATES_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        STATES_DIR / f"{jid}.npz",
        job_id=jid, phase=job["phase"], center=np.int64(int(job["center"])),
        seed=job["seed"], source=job["source"], direction=job["direction"],
        power=np.int64(int(job["power"])), sign=np.int64(int(job["sign"])),
        offset=np.int64(int(job["offset"])), steps_per_seg=np.int64(n),
        start_seg=np.int64(1720), stop_seg=np.int64(1740),
        planet_edges=out_e, planet_dense=out_d,
        seg_guards=sg, seg_reasons=sr, seg_steps=ss,
        completed_segs=np.int64(comp.value),
        total_guards=np.int64(tg.value),
        guard_reason=np.int64(gr.value),
        guard_reason_str=decode_guard_reason(int(gr.value)),
        total_steps=np.int64(ts.value),
        timeout=np.bool_(False), wall_sec=np.float64(dt),
    )
    return {
        "job_id": jid, "direction": job["direction"], "n": n,
        "completed_segs": int(comp.value), "total_guards": int(tg.value),
        "guard_reason": decode_guard_reason(int(gr.value)),
        "total_steps": int(ts.value), "wall_sec": dt,
    }


def run_a2_neon_independent(lib: ctypes.CDLL) -> Dict:
    """A2: Run all 40 Phase A jobs with Neon RK8, verify 8 base runs bitwise vs Stage 17, score 32 direct runs."""
    plan = list(csv.DictReader(open(S18_SHARED / "plan.csv")))
    jobs_a = [j for j in plan if j["phase"] == "A"]
    assert len(jobs_a) == 40

    t0 = time.perf_counter()
    run_rows = []
    with cf.ProcessPoolExecutor(max_workers=4) as ex:
        for res in ex.map(_worker_rk8, jobs_a):
            run_rows.append(res)
            print(f"[A2] {res['job_id']}: {res['completed_segs']}/20 segs, guards={res['total_guards']}, {res['wall_sec']:.2f}s", flush=True)
    wall_all = time.perf_counter() - t0
    pd.DataFrame(run_rows).to_csv(DATA_DIR / "a2_runlog_40paths.csv", index=False)

    # Common-checks in C over all 40 Phase A runs (256/seg)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    q_sub = np.ascontiguousarray(a15[220 * 65 : 241 * 65 : 65, :, :, 0].reshape(-1, 12), dtype=np.float64)
    n_pts = 20 * DENSE_PER_SEG + 1
    chk_rows = []
    for j in jobs_a:
        jid = j["id"]
        d = np.load(STATES_DIR / f"{jid}.npz", allow_pickle=False)
        edges = d["planet_edges"].astype(np.float64)
        dense = d["planet_dense"].astype(np.float64)
        th_c = np.zeros(n_pts); th_p = np.zeros(n_pts)
        e_c = np.zeros(n_pts); a_c = np.zeros(n_pts)
        e_p = np.zeros(n_pts); a_p = np.zeros(n_pts)
        flags = np.zeros(n_pts, dtype=np.int32)
        rc = lib.eval_dense_obs_s18(
            str(S15_CACHE).encode("utf-8"), 1720, 20, DENSE_PER_SEG,
            q_sub.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(edges[0]).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(dense).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            DW10_Y, DW11_Y,
            th_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            th_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            e_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            e_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            flags.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        assert rc == 0
        chk_rows.append({
            "job_id": jid, "direction": j["direction"], "n": int(j["n"]),
            "completed_segs": int(d["completed_segs"]), "total_guards": int(d["total_guards"]),
            "n_samples": n_pts, "n_common_violations": int(np.sum(flags != 0)),
            "max_e_can": float(np.max(e_c)), "min_a_can": float(np.min(a_c)), "max_a_can": float(np.max(a_c)),
        })
    df_chk = pd.DataFrame(chk_rows)
    df_chk.to_csv(DATA_DIR / "a2_common_checks_40paths.csv", index=False)
    assert int(df_chk["n_common_violations"].sum()) == 0

    # Bitwise verify all 8 base controls vs Stage 17 Neon B1 first 20 segments
    base_verify = []
    n_base = {}
    for j_idx, seed, src in [(0, "C128", "C"), (1, "C128", "N"), (2, "N96", "C"), (3, "N96", "N")]:
        for n in (96000, 128000):
            jid = f"{seed}_{src}_base_0_0_{n}"
            d18 = np.load(STATES_DIR / f"{jid}.npz", allow_pickle=False)
            d17 = np.load(S17_NEON / "data" / "b1_states" / f"{seed}_1720_{src}_base_{n}.npz", allow_pickle=False)
            eq_e = np.array_equal(d18["planet_edges"], d17["planet_edges"][:21])
            eq_d = np.array_equal(d18["planet_dense"], d17["planet_dense"][:20])
            eq_g = int(d18["total_guards"]) == int(np.sum(d17["seg_guards"][:20]))
            assert eq_e and eq_d and eq_g, f"Stage 18 base vs Stage 17 B1 mismatch on {jid}"
            n_base[(seed, src, n)] = (d18["planet_edges"].astype(np.float64), d18["planet_dense"].astype(np.float64))
            base_verify.append({
                "job_id": jid, "seed": seed, "source": src, "n": n,
                "edges_21_bitwise_ok": bool(eq_e), "dense_5120_bitwise_ok": bool(eq_d),
                "guards_equal": bool(eq_g), "total_guards": int(d18["total_guards"]),
            })
    pd.DataFrame(base_verify).to_csv(DATA_DIR / "a2_base_bitwise_verify.csv", index=False)

    # Score all 32 Neon RK8 direct runs against Neon's own Delta + compare to Codex end.csv & Neon Stage 17 4-axis M
    df_s17_b2 = pd.read_csv(S17_NEON / "data" / "b2_response_1740.csv")
    df_codex_end = pd.read_csv(S17_CODEX_DIAG / "end.csv")
    starts17 = np.frombuffer((S17_SHARED / "starts.bin").read_bytes(), dtype="<f8").reshape(8, 4)[:4]
    delta_map = {
        "C128": (starts17[0] - starts17[1]) / SCALE_VEC,
        "N96": (starts17[2] - starts17[3]) / SCALE_VEC,
    }
    v_map = {k: d / float(np.linalg.norm(d)) for k, d in delta_map.items()}

    cells = []
    edge_rows = []
    for j_idx, seed, src in [(0, "C128", "C"), (1, "C128", "N"), (2, "N96", "C"), (3, "N96", "N")]:
        delta = delta_map[seed]
        d_norm = float(np.linalg.norm(delta))
        v = v_map[seed]
        for n in (96000, 128000):
            base_e, base_d = n_base[(seed, src, n)]
            Delta_e = (n_base[(seed, "C", n)][0] - n_base[(seed, "N", n)][0]) / SCALE_VEC
            Delta_d = (n_base[(seed, "C", n)][1] - n_base[(seed, "N", n)][1]) / SCALE_VEC
            Delta_end = Delta_e[-1]
            Delta_end_norm = float(np.linalg.norm(Delta_end))
            actual_gain = Delta_end_norm / d_norm

            for power in (8, 7):
                eps = 10.0 ** (-power)
                dm = np.load(STATES_DIR / f"{seed}_{src}_direct_{power}_-1_{n}.npz", allow_pickle=False)
                dp = np.load(STATES_DIR / f"{seed}_{src}_direct_{power}_1_{n}.npz", allow_pickle=False)
                em, dm_ = dm["planet_edges"].astype(np.float64), dm["planet_dense"].astype(np.float64)
                ep, dp_ = dp["planet_edges"].astype(np.float64), dp["planet_dense"].astype(np.float64)
                dz0 = (ep[0] - em[0]) / SCALE_VEC
                h = float(np.linalg.norm(dz0))
                dir_err = float(np.linalg.norm(dz0 / h - v))

                # Edge-by-edge
                for s in range(21):
                    dz_s = (ep[s] - em[s]) / SCALE_VEC
                    sig_s = float(np.linalg.norm(dz_s))
                    R_s = dz_s / h
                    G_s = float(np.linalg.norm(R_s))
                    mid_s = float(np.linalg.norm((0.5 * (ep[s] + em[s]) - base_e[s]) / SCALE_VEC) / (0.5 * sig_s))
                    Dn_s = float(np.linalg.norm(Delta_e[s]))
                    E_s = float(np.linalg.norm(d_norm * R_s - Delta_e[s]) / Dn_s) if Dn_s > 0 else float("nan")
                    edge_rows.append({
                        "center": j_idx, "seed": seed, "source": src, "n": n, "power": power, "edge": 1720 + s,
                        "G_direct": G_s, "E_rel": E_s, "mid_ratio": mid_s, "signal": sig_s,
                    })

                # 256/seg window RMS on 1720-1740 (5120 right endpoints)
                R_d = ((dp_ - dm_).reshape(-1, 4) / SCALE_VEC) / h
                G_rms_256 = float(np.sqrt(np.mean(np.sum(R_d ** 2, axis=1))))
                Dd_flat = Delta_d.reshape(-1, 4)
                E_rms_256 = float(np.sqrt(np.mean(np.sum((d_norm * R_d - Dd_flat) ** 2, axis=1))) / np.sqrt(np.mean(np.sum(Dd_flat ** 2, axis=1))))

                # 1740 primary endpoint
                dz_end = (ep[-1] - em[-1]) / SCALE_VEC
                sig = float(np.linalg.norm(dz_end))
                R_end = dz_end / h
                G = float(np.linalg.norm(R_end))
                E_rel = float(np.linalg.norm(d_norm * R_end - Delta_end) / Delta_end_norm)
                mid = float(np.linalg.norm((0.5 * (ep[-1] + em[-1]) - base_e[-1]) / SCALE_VEC) / (0.5 * sig))

                s17_row = df_s17_b2[(df_s17_b2["seed"] == seed) & (df_s17_b2["source"] == src) &
                                    (df_s17_b2["steps_per_seg"] == n) & np.isclose(df_s17_b2["epsilon"], eps)].iloc[0]
                cx_row = df_codex_end[(df_codex_end["seed"] == seed) & (df_codex_end["source"] == src) &
                                      (df_codex_end["n"] == n) & np.isclose(df_codex_end["eps"], eps)].iloc[0]

                cells.append({
                    "evidence_layer": "L3_neon_independent_rk8",
                    "center": j_idx, "seed": seed, "source": src, "n": n, "power": power, "eps": eps,
                    "h_actual": h, "dir_error": dir_err,
                    "actual_gain_neon": actual_gain, "gain_G_neon": G, "E_rel_neon": E_rel,
                    "mid_ratio_neon": mid, "signal_neon": sig,
                    "G_rms_256_neon": G_rms_256, "E_rms_256_neon": E_rms_256,
                    "s17_neon_4axis_G": float(s17_row["G_1740"]),
                    "s17_neon_4axis_E": float(s17_row["recon_residual_1740"]),
                    "improves_over_s17_4axis_E": bool(E_rel < float(s17_row["recon_residual_1740"])),
                    "codex_diag_G": float(cx_row["gain"]),
                    "codex_diag_E": float(cx_row["rel"]),
                    "rel_diff_G_vs_codex": abs(G - float(cx_row["gain"])) / float(cx_row["gain"]),
                })

    df_n = pd.DataFrame(cells)
    # Compute 4-cell spread, size spread, and grid spread per center
    gate_summary = []
    for j_idx, seed, src in [(0, "C128", "C"), (1, "C128", "N"), (2, "N96", "C"), (3, "N96", "N")]:
        sub = df_n[df_n["center"] == j_idx]
        sp4 = float(sub["gain_G_neon"].max() / sub["gain_G_neon"].min())
        sp_sz = max(float(sub[sub["n"] == n]["gain_G_neon"].max() / sub[sub["n"] == n]["gain_G_neon"].min()) for n in (96000, 128000))
        sp_gr = max(float(sub[sub["power"] == p]["gain_G_neon"].max() / sub[sub["power"] == p]["gain_G_neon"].min()) for p in (8, 7))
        max_mid = float(sub["mid_ratio_neon"].max())
        min_sig = float(sub["signal_neon"].min())
        max_E = float(sub["E_rel_neon"].max())
        df_n.loc[df_n["center"] == j_idx, "spread_4cell"] = sp4
        df_n.loc[df_n["center"] == j_idx, "spread_size"] = sp_sz
        df_n.loc[df_n["center"] == j_idx, "spread_grid"] = sp_gr
        ok = (max_mid <= 0.10) and (min_sig > 1e-12) and (sp4 <= 1.10) and (sp_sz <= 1.10) and (sp_gr <= 1.10) and (max_E <= 0.20)
        df_n.loc[df_n["center"] == j_idx, "all_gates_pass"] = ok
        gate_summary.append({
            "center": j_idx, "seed": seed, "source": src,
            "G_min": float(sub["gain_G_neon"].min()), "G_max": float(sub["gain_G_neon"].max()),
            "spread_4cell": sp4, "spread_size": sp_sz, "spread_grid": sp_gr,
            "max_mid": max_mid, "min_signal": min_sig, "max_E_rel": max_E,
            "all_gates_pass": bool(ok),
        })

    df_n.to_csv(DATA_DIR / "a2_neon_direct_1740.csv", index=False)
    pd.DataFrame(edge_rows).to_csv(DATA_DIR / "a2_neon_direct_edges.csv", index=False)
    pd.DataFrame(gate_summary).to_csv(DATA_DIR / "a2_neon_direct_gates.csv", index=False)
    return {
        "wall_sec_40paths": wall_all,
        "base_8_all_bitwise_ok": True,
        "neon_direct_gates": gate_summary,
        "n96_1e7_improved_of_4": int(df_n[(df_n["seed"] == "N96") & (df_n["power"] == 7)]["improves_over_s17_4axis_E"].sum()),
    }


def outer_angle_wrapped(states: np.ndarray) -> np.ndarray:
    bc = 0.5 * (states[:, 0, :] + states[:, 1, :])
    rp = states[:, 3, :2] - bc[:, :2]
    vp = states[:, 3, 2:] - bc[:, 2:]
    r = np.hypot(rp[:, 0], rp[:, 1])
    h_p = rp[:, 0] * vp[:, 1] - rp[:, 1] * vp[:, 0]
    ex = (vp[:, 1] * h_p) / G_ASTRO - rp[:, 0] / r
    ey = -(vp[:, 0] * h_p) / G_ASTRO - rp[:, 1] / r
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
    return 2.0 * (varpi_p - lam_o)


def run_a3_persist3_correction(lib: ctypes.CDLL) -> Dict:
    """A3: Re-score all 16 Stage 17 Neon B1 raw trajectories, fix 16 persist3 rows, verify other 3 clocks, run synthetic tests."""
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Synthetic unit tests
    syn_rows = run_synthetic_unit_tests()
    pd.DataFrame(syn_rows).to_csv(CORR_DIR / "persist3_synthetic_tests.csv", index=False)

    # 2. Load history & anchors to rebuild exact unwrapped angles from Stage 17 raw .npz files
    pre = np.load(S7_PRE / "pre1230_own_p09.npz")
    post = np.load(S8_POST / "p2_p09_L20_w11_1000_tol13.npz")
    hist_s = np.concatenate([pre["states"][:1230], post["states"][:71]], axis=0).astype(np.float64)
    hist_t = np.concatenate([pre["time"][:1230], post["time"][:71]], axis=0).astype(np.float64)
    th_w0 = outer_angle_wrapped(hist_s)
    th_u0 = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(np.diff(th_w0)), np.cos(np.diff(th_w0))))])
    ref_med = float(np.median(th_u0[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))

    a12 = np.fromfile(S12_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    q12 = a12[::65, :, :, 0].copy()
    q15 = a15[::65, :, :, 0].copy()
    q_all = np.concatenate([q12, q15[1:]], axis=0)

    df_old = pd.read_csv(S17_NEON / "data" / "b1_events.csv")
    df_align = pd.read_csv(S17_REVIEW / "persist3_alignment.csv")

    corrected_rows = []
    persist3_diff_rows = []
    other3_rows = []

    b1_plan = [j for j in csv.DictReader(open(S17_SHARED / "plan.csv")) if j["study"] == "B1"]
    assert len(b1_plan) == 16

    for job in b1_plan:
        jid = job["id"]
        seed = job["seed"]
        start_seg = int(job["start"])
        source = job["source"]
        n = int(job["steps_per_segment"])
        k_hand = start_seg - 1500
        comp = 1900 - start_seg

        d = np.load(S17_NEON / "data" / "b1_states" / f"{jid}.npz", allow_pickle=False)
        edges = d["planet_edges"].astype(np.float64)
        dense = d["planet_dense"].astype(np.float64)

        pe14 = (np.load(S14_CODEX / "data" / "drop11_128000.npz")["state"][:, :, 0].astype(np.float64)
                if seed == "C128" else
                np.load(S14_NEON / "data" / "b_states" / "b14_drop11_rk8_kahan_96000.npz")["planet_edges"].astype(np.float64))
        s16_e = (np.load(S16_CODEX / "data" / f"Y_{seed}_128000.npz")["state"].astype(np.float64)
                 if source == "C" else
                 np.load(S16_NEON / "data" / "b_states" / f"b16_Y_{seed}_fut128000.npz")["planet_edges"].astype(np.float64))
        pe_full = np.concatenate([pe14, s16_e[1 : k_hand + 1], edges[1:]], axis=0)
        st_full = np.concatenate([hist_s[:1300], np.concatenate([q_all, pe_full[:, None, :]], axis=1)], axis=0)
        th_w_full = outer_angle_wrapped(st_full)
        th_u_full = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(np.diff(th_w_full)), np.cos(np.diff(th_w_full))))])
        offset_rad = float(th_u_full[start_seg] - ref_med)

        # Evaluate canonical & physical velocity angles at edges via C dense observer (for bitwise consistency with phys_raw)
        n_pts = comp * DENSE_PER_SEG + 1
        th_c = np.zeros(n_pts); th_p = np.zeros(n_pts)
        e_c = np.zeros(n_pts); a_c = np.zeros(n_pts)
        e_p = np.zeros(n_pts); a_p = np.zeros(n_pts)
        flags = np.zeros(n_pts, dtype=np.int32)
        q_sub = np.ascontiguousarray(q15[k_hand : k_hand + comp + 1].reshape(-1, 12), dtype=np.float64)
        rc = lib.eval_dense_obs_s18(
            str(S15_CACHE).encode("utf-8"), start_seg, comp, DENSE_PER_SEG,
            q_sub.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(edges[0]).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(dense).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            DW10_Y, DW11_Y,
            th_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            th_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            e_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            e_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a_p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            flags.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        assert rc == 0
        inc_c = np.diff(th_c)
        d_can_256 = np.degrees(np.concatenate([[offset_rad], offset_rad + np.cumsum(np.arctan2(np.sin(inc_c), np.cos(inc_c)))]))
        diff0 = math.atan2(math.sin(th_p[0] - th_c[0]), math.cos(th_p[0] - th_c[0]))
        inc_p = np.diff(th_p)
        d_phys_256 = np.degrees(np.concatenate([[offset_rad + diff0], offset_rad + diff0 + np.cumsum(np.arctan2(np.sin(inc_p), np.cos(inc_p)))]))

        e_idx = np.arange(0, n_pts, DENSE_PER_SEG)
        t_edge = np.arange(start_seg, 1901, dtype=np.float64)
        d_can_edge = d_can_256[e_idx]
        d_phys_edge = d_phys_256[e_idx]

        for clock_name, ser, mode in [
            ("raw", d_can_edge, "raw"),
            ("med3", d_can_edge, "med3"),
            ("persist3", d_can_edge, "persist3"),
            ("phys_raw", d_phys_edge, "raw"),
        ]:
            sc = score_clock_fixed(ser, t_edge, mode)
            old = df_old[(df_old["job_id"] == jid) & (df_old["clock"] == clock_name)].iloc[0]
            censor = "right_censored_uncrossed" if not sc["crossed"] else "crossed"
            corrected_rows.append({
                "job_id": jid, "seed": seed, "start_seg": start_seg, "source": source,
                "steps_per_seg": n, "clock": clock_name, "censoring": censor, **sc,
            })
            if clock_name == "persist3":
                al = df_align[df_align["id"] == jid].iloc[0]
                old_fin = float(old["final_deg"])
                new_fin = float(sc["final_deg"])
                persist3_diff_rows.append({
                    "job_id": jid, "seed": seed, "start_seg": start_seg, "source": source, "steps_per_seg": n,
                    "old_final_deg_1900": old_fin,
                    "new_final_deg_1898": new_fin,
                    "correction_new_minus_old_deg": new_fin - old_fin,
                    "abs_correction_deg": abs(new_fin - old_fin),
                    "cross_review_at_1898": float(al["at_1898"]),
                    "abs_diff_vs_cross_review": abs(new_fin - float(al["at_1898"])),
                    "peak_abs_deg": float(sc["peak_abs_deg"]),
                    "old_peak_abs_deg": float(old["peak_abs_deg"]),
                    "peak_seg": float(sc["peak_seg"]),
                    "first_cross_seg": float(sc["first_cross_seg"]),
                    "direction": sc["direction"],
                    "n_returns": int(sc["n_returns"]),
                    "n_reexits": int(sc["n_reexits"]),
                    "valid_last_seg": float(sc["valid_last_seg"]),
                    "censoring": censor,
                })
            else:
                other3_rows.append({
                    "job_id": jid, "clock": clock_name,
                    "old_final_deg": float(old["final_deg"]), "new_final_deg": float(sc["final_deg"]),
                    "abs_diff_final_deg": abs(float(sc["final_deg"]) - float(old["final_deg"])),
                    "old_peak_abs_deg": float(old["peak_abs_deg"]), "new_peak_abs_deg": float(sc["peak_abs_deg"]),
                    "abs_diff_peak_deg": abs(float(sc["peak_abs_deg"]) - float(old["peak_abs_deg"])),
                    "old_valid_last_seg": float(old["valid_last_seg"]), "new_valid_last_seg": float(sc["valid_last_seg"]),
                    "crossed_match": bool(sc["crossed"] == bool(old["crossed"])),
                })

    pd.DataFrame(corrected_rows).to_csv(CORR_DIR / "b1_events_corrected.csv", index=False)
    df_p3 = pd.DataFrame(persist3_diff_rows)
    df_p3.to_csv(CORR_DIR / "persist3_16rows_diff.csv", index=False)
    df_o3 = pd.DataFrame(other3_rows)
    df_o3.to_csv(CORR_DIR / "other_3clocks_audit.csv", index=False)

    return {
        "synthetic_tests_passed": len(syn_rows),
        "persist3_rows_corrected": len(df_p3),
        "persist3_max_abs_correction_deg": float(df_p3["abs_correction_deg"].max()),
        "persist3_max_diff_vs_cross_review_deg": float(df_p3["abs_diff_vs_cross_review"].max()),
        "other_3clocks_max_diff_final_deg": float(df_o3["abs_diff_final_deg"].max()),
        "other_3clocks_max_diff_peak_deg": float(df_o3["abs_diff_peak_deg"].max()),
        "other_3clocks_all_crossed_match": bool(df_o3["crossed_match"].all()),
    }


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    lib = ensure_lib(force_rebuild=True)
    res_pre = run_preflight_checks(lib)
    res_a1 = run_a1_codex_rescore()
    res_a2 = run_a2_neon_independent(lib)
    res_a3 = run_a3_persist3_correction(lib)
    total_wall = time.perf_counter() - t_start

    summary = {
        "timestamp_perth": perth_now_iso(),
        "python": sys.version,
        "platform": platform.platform(),
        "total_wall_sec": total_wall,
        "preflight": res_pre,
        "a1_codex_diag_rescore": res_a1,
        "a2_neon_independent": res_a2,
        "a3_persist3_correction": res_a3,
    }
    (DATA_DIR / "a_verification_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"Stage 18 Part A complete in {total_wall:.2f} s")


if __name__ == "__main__":
    main()
