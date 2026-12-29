#!/usr/bin/env python3
"""
Round 05 Stage 17 Part B (Neon Independent) — B1 (16-Path State Exchange at 1720 & 1800)
and B2 (128-Path 4-Axis Equal-Amplitude Perturbations on 1720 -> 1740), Y Arm Only.

Modes:
  check    : Verify stage-17/shared MANIFEST.sha256, verify_starts.py ../../stage-16, temp-dir
             reconstruction & byte-compare of design.py outputs (plan.csv, perturbed.bin, perturbed.csv);
             verify stage-12/15 manifests, anchors.bin SHA-256, 1500 high/low-word seams (main+finer),
             336 + 528 ep_double probes, 400 .cells; pilot first segment of all 4 native 128k controls.
  b1_1720  : Run 8 B1 paths starting at 1720 -> 1900 (180 segs each, 161,280,000 steps).
  b1_1800  : Run 8 B1 paths starting at 1800 -> 1900 (100 segs each, 89,600,000 steps).
  b2_96k   : Run 64 B2 paths starting at 1720 -> 1740 at 96k/seg (20 segs each, 122,880,000 steps).
  b2_128k  : Run 64 B2 paths starting at 1720 -> 1740 at 128k/seg (20 segs each, 163,840,000 steps).
  analyze  : Verify 4/4 native 128k B1 controls bitwise vs Stage 16; score all 16 B1 paths (4 clocks,
             64/256/seg dense, common checks, multi-observable gaps, first exceedances 1/5/10/30/90 deg,
             fixed-solver source x step-count 2x2 factorial & cancellation); assemble all 16 B2 4x4 local
             response matrices M(t) (S, sigma_max, G, A, residual, midpoint & consistency gates); run
             exact analytical pure Keplerian phase-shear control; archive Stage 16 D descriptive baseline.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import ctypes
import hashlib
import json
import math
import platform
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone, timedelta
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
S17_SHARED = REPO_ROOT / "round-05" / "stage-17" / "shared"
S17_NEON = REPO_ROOT / "round-05" / "stage-17" / "neon"
DATA_DIR = S17_NEON / "data"
B1_STATES_DIR = DATA_DIR / "b1_states"
B2_STATES_DIR = DATA_DIR / "b2_states"

S12_SHARED = REPO_ROOT / "round-05" / "stage-12" / "shared"
S15_SHARED = REPO_ROOT / "round-05" / "stage-15" / "shared"
S14_CODEX = REPO_ROOT / "round-05" / "stage-14" / "codex"
S14_NEON = REPO_ROOT / "round-05" / "stage-14" / "neon"
S16_CODEX = REPO_ROOT / "round-05" / "stage-16" / "codex"
S16_NEON = REPO_ROOT / "round-05" / "stage-16" / "neon"
S7_PRE = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

C_SRC = S17_NEON / "src" / "rk8_s17b.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s17_b"
)
SCRATCH_SO = SCRATCH_DIR / "librk8_s17b.so"
S12_CACHE = Path("/tmp/s12_ephem_cache")
S15_CACHE = Path("/tmp/s15_ephem_cache")

EXPECTED_STARTS_SHA256 = "0b4330f7bea34c0e89a89b08434b6c833c9c6ed7b8f2f6932105b3649d93b2bc"
EXPECTED_S15_ANCHORS_SHA256 = "fcd0cd5182566084d15da07eaa90128731224aa57517a0fa87ff37bdd6dc39b0"

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
R_SCALE = 0.3
V_SCALE = 2.0 * math.pi / math.sqrt(R_SCALE)
SCALE_VEC = np.array([R_SCALE, R_SCALE, V_SCALE, V_SCALE], dtype=np.float64)

DW10_Y = 0.0
DW11_Y = -1.0
DENSE_PER_SEG = 256
AXES_ORDER = ["x", "y", "px", "py"]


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


def decode_common_flags(mask: int) -> str:
    if mask == 0:
        return "ok"
    parts = []
    if mask & 1: parts.append("nonfinite")
    if mask & 2: parts.append("retrograde")
    if mask & 4: parts.append("a_out_of_0_5")
    if mask & 8: parts.append("e_gt_0.44")
    if mask & 16: parts.append("rbin_over_2a_gt_0.21")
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
    lib.run_cont_rk8_s17b.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_cont_rk8_s17b.restype = ctypes.c_int
    lib.eval_dense_obs_s17b.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int32),
    ]
    lib.eval_dense_obs_s17b.restype = ctypes.c_int
    return lib


def load_plan() -> List[Dict]:
    with open(S17_SHARED / "plan.csv", "r", newline="") as f:
        return list(csv.DictReader(f))


def read_row_bin(filename: str, offset: int) -> np.ndarray:
    raw = (S17_SHARED / filename).read_bytes()
    vals = struct.unpack_from("<4d", raw, int(offset))
    return np.array(vals, dtype=np.float64)


def run_job_worker(job: Dict) -> Dict:
    """Execute one plan.csv job (B1 or B2) with Neon RK8+Kahan."""
    job_id = job["id"]
    study = job["study"]
    start_seg = int(job["start"])
    stop_seg = int(job["stop"])
    n_segs = stop_seg - start_seg
    steps_per_seg = int(job["steps_per_segment"])
    yp_init = read_row_bin(job["file"], int(job["offset"]))

    lib = ensure_lib(force_rebuild=False)
    out_edges = np.zeros((n_segs + 1, 4), dtype=np.float64)
    out_dense = np.zeros((n_segs, DENSE_PER_SEG, 4), dtype=np.float64)
    seg_guards = np.zeros(n_segs, dtype=np.int64)
    seg_reasons = np.zeros(n_segs, dtype=np.int32)
    seg_steps = np.zeros(n_segs, dtype=np.int64)
    completed = ctypes.c_int32(0)
    total_guards = ctypes.c_int64(0)
    guard_reason = ctypes.c_int32(0)
    total_steps = ctypes.c_int64(0)

    yp0 = np.ascontiguousarray(yp_init, dtype=np.float64)
    t0 = time.perf_counter()
    rc = lib.run_cont_rk8_s17b(
        str(S15_CACHE).encode("utf-8"),
        yp0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        start_seg, n_segs, steps_per_seg,
        DW10_Y, DW11_Y, DENSE_PER_SEG,
        out_edges.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_dense.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        seg_guards.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        seg_reasons.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        seg_steps.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        ctypes.byref(completed), ctypes.byref(total_guards),
        ctypes.byref(guard_reason), ctypes.byref(total_steps),
    )
    wall_sec = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"run_cont_rk8_s17b rc={rc} on {job_id}")

    comp = int(completed.value)
    out_dir = B1_STATES_DIR if study == "B1" else B2_STATES_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{job_id}.npz"
    np.savez_compressed(
        out_path,
        job_id=job_id,
        study=study,
        arm="Y",
        seed=job["seed"],
        source=job["source"],
        start_seg=np.int64(start_seg),
        stop_seg=np.int64(stop_seg),
        steps_per_seg=np.int64(steps_per_seg),
        native_for=job["native_for"],
        file_origin=job["file"],
        file_offset=np.int64(int(job["offset"])),
        planet_edges=out_edges,
        planet_dense=out_dense,
        seg_guards=seg_guards,
        seg_reasons=seg_reasons,
        seg_steps=seg_steps,
        completed_segs=np.int64(comp),
        valid_stop_seg=np.int64(start_seg + comp),
        total_guards=np.int64(total_guards.value),
        guard_reason=np.int64(guard_reason.value),
        guard_reason_str=decode_guard_reason(int(guard_reason.value)),
        total_steps=np.int64(total_steps.value),
        timeout=np.bool_(False),
        wall_sec=np.float64(wall_sec),
        dw10=np.float64(DW10_Y),
        dw11=np.float64(DW11_Y),
        dense_per_seg=np.int64(DENSE_PER_SEG),
    )
    return {
        "job_id": job_id,
        "study": study,
        "completed_segs": comp,
        "expected_segs": n_segs,
        "total_guards": int(total_guards.value),
        "guard_reason": decode_guard_reason(int(guard_reason.value)),
        "total_steps": int(total_steps.value),
        "wall_sec": wall_sec,
    }


def mode_check() -> None:
    """Verify Stage 17 shared inputs, Stage 12/15 seams & probes & 400 .cells, and pilot 4 native controls."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Stage 17 shared MANIFEST, verify_starts.py ../../stage-16, temp-dir design.py reconstruction
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S17_SHARED, check=True)
    subprocess.run([sys.executable, "verify_starts.py", "../../stage-16"], cwd=S17_SHARED, check=True)
    assert sha256_file(S17_SHARED / "starts.bin") == EXPECTED_STARTS_SHA256
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        for fn in ("starts.bin", "starts.csv", "design.py"):
            shutil.copy2(S17_SHARED / fn, tmp_p / fn)
        subprocess.run([sys.executable, "design.py"], cwd=tmp_p, check=True)
        for fn in ("plan.csv", "perturbed.bin", "perturbed.csv"):
            b1 = (S17_SHARED / fn).read_bytes()
            b2 = (tmp_p / fn).read_bytes()
            assert b1 == b2, f"Reconstructed {fn} differs from shared!"

    # 2. Stage 12 & 15 shared manifests, anchors.bin SHA-256, 1500 seams (high & low words, main & finer)
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S12_SHARED, check=True)
    subprocess.run(["sha256sum", "-c", "--quiet", "MANIFEST.sha256"], cwd=S15_SHARED, check=True)
    assert sha256_file(S15_SHARED / "anchors.bin") == EXPECTED_S15_ANCHORS_SHA256

    a12 = np.fromfile(S12_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f12 = np.fromfile(S12_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f15 = np.fromfile(S15_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert np.array_equal(a12[-1], a15[0]), "Main 1500 anchor seam (high+low) mismatch!"
    assert np.array_equal(f12[-1], f15[0]), "Finer 1500 anchor seam (high+low) mismatch!"

    # 3. Verify 400 .cells caches + 336 (stage-12) + 528 (stage-15) ep_double probes
    lib = ensure_lib(force_rebuild=True)
    nbytes = int(lib.get_cells_nbytes())
    assert len(list(S12_CACHE.glob("*.cells"))) == 200
    assert len(list(S15_CACHE.glob("*.cells"))) == 400

    # Verify 400 .cells SHA-256 digests against Stage 15/16 cache consistency & exact size
    cells_sha_hasher = hashlib.sha256()
    for seg in range(1500, 1900):
        p = S15_CACHE / f"{seg}.cells"
        raw = p.read_bytes()
        assert len(raw) == nbytes
        cells_sha_hasher.update(hashlib.sha256(raw).digest())
    cells400_digest = cells_sha_hasher.hexdigest()

    def check_probes(probes_path: Path, cache_dir: Path, expected_rows: int) -> Tuple[int, float]:
        max_err = 0.0
        n_rows = 0
        out = (ctypes.c_double * 12)()
        names12 = ["x0", "y0", "vx0", "vy0", "x1", "y1", "vx1", "vy1", "x2", "y2", "vx2", "vy2"]
        with open(probes_path, "r", newline="") as f:
            rdr = csv.DictReader(f)
            by_seg: Dict[int, List[Dict]] = {}
            for r in rdr:
                seg = int(r["segment"])
                by_seg.setdefault(seg, []).append(r)
            for seg, rows in by_seg.items():
                buf = (cache_dir / f"{seg}.cells").read_bytes()
                arr = np.frombuffer(buf, dtype=np.uint8)
                for r in rows:
                    n = int(r["N"])
                    idx = int(r["i"])
                    c = float.fromhex(r["c"]) if r["c"].startswith(("0x", "-0x")) else float(r["c"])
                    lib.probe_ep_double(arr.ctypes.data, idx, c, n, out)
                    got = np.array([out[k] for k in range(12)], dtype=np.float64)
                    exp_vals = [float.fromhex(r[nm]) if r[nm].startswith(("0x", "-0x")) else float(r[nm]) for nm in names12]
                    exp = np.array(exp_vals, dtype=np.float64)
                    err = float(np.max(np.abs(got - exp)))
                    if err > max_err:
                        max_err = err
                    n_rows += 1
        assert n_rows == expected_rows, f"Expected {expected_rows} probes, got {n_rows}"
        assert max_err == 0.0, f"Probe mismatch max_err={max_err}"
        return n_rows, max_err

    n336, err336 = check_probes(S12_SHARED / "probes.csv", S12_CACHE, 336)
    n528, err528 = check_probes(S15_SHARED / "probes.csv", S15_CACHE, 528)

    # 4. First-segment pilot on all 4 native 128k controls (1720->1721 & 1800->1801)
    plan = load_plan()
    native_jobs = [j for j in plan if j["native_for"] == "N"]
    assert len(native_jobs) == 4
    pilot_rows = []
    for job in native_jobs:
        start_seg = int(job["start"])
        seed = job["seed"]
        yp_init = read_row_bin(job["file"], int(job["offset"]))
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
        rc = lib.run_cont_rk8_s17b(
            str(S15_CACHE).encode("utf-8"),
            np.ascontiguousarray(yp_init).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            start_seg, 1, 128000, DW10_Y, DW11_Y, DENSE_PER_SEG,
            out_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            sg.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            sr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            ss.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            ctypes.byref(comp), ctypes.byref(tg), ctypes.byref(gr), ctypes.byref(ts),
        )
        dt = time.perf_counter() - t0
        assert rc == 0 and comp.value == 1 and tg.value == 0 and gr.value == 0
        s16 = np.load(S16_NEON / "data" / "b_states" / f"b16_Y_{seed}_fut128000.npz", allow_pickle=False)
        k0 = start_seg - 1500
        edge_ok = np.array_equal(out_e, s16["planet_edges"][k0 : k0 + 2])
        dense_ok = np.array_equal(out_d[0], s16["planet_dense"][k0])
        assert edge_ok and dense_ok, f"Pilot bitwise mismatch on {job['id']}"
        pilot_rows.append({
            "job_id": job["id"],
            "seed": seed,
            "start_seg": start_seg,
            "pilot_stop_seg": start_seg + 1,
            "edge_bitwise_match": bool(edge_ok),
            "dense256_bitwise_match": bool(dense_ok),
            "guards": int(tg.value),
            "wall_sec": dt,
        })

    pd.DataFrame(pilot_rows).to_csv(DATA_DIR / "b_pilot_controls.csv", index=False)
    checks = {
        "timestamp_perth": perth_now_iso(),
        "python": sys.version,
        "platform": platform.platform(),
        "starts_bin_sha256": EXPECTED_STARTS_SHA256,
        "perturbed_bin_sha256": sha256_file(S17_SHARED / "perturbed.bin"),
        "plan_csv_sha256": sha256_file(S17_SHARED / "plan.csv"),
        "design_temp_reconstruct_cmp_ok": True,
        "s15_anchors_bin_sha256": EXPECTED_S15_ANCHORS_SHA256,
        "seam_1500_main_hi_lo_ok": True,
        "seam_1500_finer_hi_lo_ok": True,
        "probes_s12_count": n336,
        "probes_s12_max_err": err336,
        "probes_s15_count": n528,
        "probes_s15_max_err": err528,
        "cells400_meta_sha256": cells400_digest,
        "v_scale_2pi_over_sqrt03": V_SCALE,
        "pilot_4_native_controls_all_bitwise_ok": True,
    }
    (DATA_DIR / "b_setup_checks.json").write_text(json.dumps(checks, indent=2))
    print("Stage 17 Part B setup checks & 4/4 native first-segment pilots PASSED.")


def run_wave(wave: str, max_workers: int = 4) -> None:
    plan = load_plan()
    if wave == "b1_1720":
        jobs = [j for j in plan if j["study"] == "B1" and int(j["start"]) == 1720]
    elif wave == "b1_1800":
        jobs = [j for j in plan if j["study"] == "B1" and int(j["start"]) == 1800]
    elif wave == "b2_96k":
        jobs = [j for j in plan if j["study"] == "B2" and int(j["steps_per_segment"]) == 96000]
    elif wave == "b2_128k":
        jobs = [j for j in plan if j["study"] == "B2" and int(j["steps_per_segment"]) == 128000]
    else:
        raise ValueError(f"Unknown wave {wave}")

    ensure_lib(force_rebuild=False)
    t0 = time.perf_counter()
    results = []
    with cf.ProcessPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(run_job_worker, jobs):
            results.append(res)
            print(f"[{wave}] {res['job_id']}: {res['completed_segs']}/{res['expected_segs']} segs, "
                  f"guards={res['total_guards']}, {res['wall_sec']:.2f}s", flush=True)
    wall = time.perf_counter() - t0
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_csv(DATA_DIR / f"runlog_{wave}.csv", index=False)
    print(f"Wave {wave} finished ({len(results)} jobs) in {wall:.2f} s")


# ----------------------- Analysis Helpers -----------------------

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


def planet_elements_at_edges(q_bg: np.ndarray, yp: np.ndarray) -> Dict[str, np.ndarray]:
    """Compute canonical barycentric elements (a, ex, ey, e, varpi, lam_p, theta_can) at segment edges."""
    bc = 0.5 * (q_bg[:, 0, :] + q_bg[:, 1, :])
    rp = yp[:, :2] - bc[:, :2]
    vp = yp[:, 2:] - bc[:, 2:]
    r = np.hypot(rp[:, 0], rp[:, 1])
    v2 = vp[:, 0] ** 2 + vp[:, 1] ** 2
    inv_a = 2.0 / r - v2 / G_ASTRO
    a_p = 1.0 / inv_a
    h_p = rp[:, 0] * vp[:, 1] - rp[:, 1] * vp[:, 0]
    ex = (vp[:, 1] * h_p) / G_ASTRO - rp[:, 0] / r
    ey = -(vp[:, 0] * h_p) / G_ASTRO - rp[:, 1] / r
    e_p = np.hypot(ex, ey)
    eta = np.sqrt(np.maximum(1.0 - ex ** 2 - ey ** 2, 0.0))
    beta = 1.0 / (1.0 + eta)
    Se = (rp[:, 0] * vp[:, 0] + rp[:, 1] * vp[:, 1]) / np.sqrt(G_ASTRO * a_p)
    lam_p_w = np.arctan2(
        rp[:, 1] * inv_a + ey + beta * Se * ex,
        rp[:, 0] * inv_a + ex - beta * Se * ey,
    ) - Se
    return {
        "a": a_p, "ex": ex, "ey": ey, "e": e_p,
        "lam_p_wrapped": lam_p_w,
    }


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
    q12 = a12[::65, :, :, 0].copy()
    q15 = a15[::65, :, :, 0].copy()
    q_all = np.concatenate([q12, q15[1:]], axis=0)  # 1300..1900 (601, 3, 4)

    th_w, _, _ = outer_angle_wrapped(hist_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    ref_med = float(np.median(th_u[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    return hist_s, q15, q_all, ref_med


def load_s14_edges(seed: str) -> np.ndarray:
    if seed == "C128":
        return np.load(S14_CODEX / "data" / "drop11_128000.npz")["state"][:, :, 0].astype(np.float64)
    return np.load(S14_NEON / "data" / "b_states" / "b14_drop11_rk8_kahan_96000.npz")["planet_edges"].astype(np.float64)


def load_s16_y_128k(seed: str, source: str) -> Tuple[np.ndarray, np.ndarray]:
    if source == "C":
        d = np.load(S16_CODEX / "data" / f"Y_{seed}_128000.npz", allow_pickle=False)
        return d["state"].astype(np.float64), d["dense"].astype(np.float64)
    d = np.load(S16_NEON / "data" / "b_states" / f"b16_Y_{seed}_fut128000.npz", allow_pickle=False)
    return d["planet_edges"].astype(np.float64), d["planet_dense"].astype(np.float64)


def unwrap_from_offset_deg(th_w: np.ndarray, start_offset_rad: float) -> np.ndarray:
    inc = np.diff(th_w)
    th_u = np.concatenate([[start_offset_rad], start_offset_rad + np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    return np.degrees(th_u)


def score_crossings(series_deg: np.ndarray, times_seg: np.ndarray, mode: str) -> Dict:
    """Evaluate crossings (>180 deg after 6000 yr) on raw, med3, persist3, or dense series."""
    if mode == "med3":
        s = np.array([np.median(series_deg[i - 1 : i + 2]) for i in range(1, len(series_deg) - 1)], dtype=np.float64)
        t = times_seg[1:-1]
    elif mode == "persist3":
        abs_s = np.abs(series_deg)
        out = (abs_s[:-2] > 180.0) & (abs_s[1:-1] > 180.0) & (abs_s[2:] > 180.0)
        s = series_deg[:-2]
        t = times_seg[:-2]
        idx = np.where(out)[0]
        if idx.size == 0:
            return {
                "crossed": False, "first_cross_seg": -1.0, "direction": "none",
                "n_returns": 0, "n_reexits": 0,
                "peak_abs_deg": float(np.max(np.abs(series_deg))),
                "peak_seg": float(times_seg[int(np.argmax(np.abs(series_deg)))]),
                "final_deg": float(series_deg[-1]),
                "valid_last_seg": float(t[-1]),
            }
        fc = int(idx[0])
        return {
            "crossed": True, "first_cross_seg": float(t[fc]),
            "direction": "+180" if s[fc] > 0 else "-180",
            "n_returns": 0, "n_reexits": 0,
            "peak_abs_deg": float(np.max(np.abs(series_deg))),
            "peak_seg": float(times_seg[int(np.argmax(np.abs(series_deg)))]),
            "final_deg": float(series_deg[-1]),
            "valid_last_seg": float(t[-1]),
        }
    else:
        s = series_deg
        t = times_seg

    outside = np.abs(s) > 180.0
    idx = np.where(outside)[0]
    if idx.size == 0:
        return {
            "crossed": False, "first_cross_seg": -1.0, "direction": "none",
            "n_returns": 0, "n_reexits": 0,
            "peak_abs_deg": float(np.max(np.abs(s))),
            "peak_seg": float(t[int(np.argmax(np.abs(s)))]),
            "final_deg": float(s[-1]),
            "valid_last_seg": float(t[-1]),
        }
    fc = int(idx[0])
    state_out = True
    n_ret = 0
    n_reex = 0
    for k in range(fc + 1, len(outside)):
        if state_out and not outside[k]:
            n_ret += 1
            state_out = False
        elif not state_out and outside[k]:
            n_reex += 1
            state_out = True
    return {
        "crossed": True, "first_cross_seg": float(t[fc]),
        "direction": "+180" if s[fc] > 0 else "-180",
        "n_returns": n_ret, "n_reexits": n_reex,
        "peak_abs_deg": float(np.max(np.abs(s))),
        "peak_seg": float(t[int(np.argmax(np.abs(s)))]),
        "final_deg": float(s[-1]),
        "valid_last_seg": float(t[-1]),
    }


def kepler_propagate_2body(q0: np.ndarray, p0: np.ndarray, dt: float, mu: float = G_ASTRO) -> Tuple[np.ndarray, np.ndarray]:
    """Exact 2D planar elliptic Keplerian propagation in barycentric coordinates using Gauss f,g functions."""
    r0 = math.hypot(q0[0], q0[1])
    v02 = p0[0] * p0[0] + p0[1] * p0[1]
    inv_a = 2.0 / r0 - v02 / mu
    a = 1.0 / inv_a
    n = math.sqrt(mu * inv_a * inv_a * inv_a)
    u0 = (q0[0] * p0[0] + q0[1] * p0[1]) / math.sqrt(mu * a)  # e sin E0
    c0 = 1.0 - r0 * inv_a  # e cos E0
    dM = n * dt
    # Reduce dM mod 2*pi for clean Newton convergence
    dM_mod = math.atan2(math.sin(dM), math.cos(dM))
    if dM_mod < 0.0:
        dM_mod += 2.0 * math.pi
    dE = dM_mod
    for _ in range(30):
        sE = math.sin(dE)
        cE = math.cos(dE)
        F = dE - c0 * sE + u0 * (1.0 - cE) - dM_mod
        Fp = 1.0 - c0 * cE + u0 * sE
        step = F / Fp
        dE -= step
        if abs(step) < 1e-15:
            break
    sE = math.sin(dE)
    cE = math.cos(dE)
    r = a * (1.0 - c0 * cE + u0 * sE)
    f = 1.0 - (a / r0) * (1.0 - cE)
    g = (dM_mod - (dE - sE)) / n
    fdot = -math.sqrt(mu * a) * sE / (r * r0)
    gdot = 1.0 - (a / r) * (1.0 - cE)
    q = f * q0 + g * p0
    p = fdot * q0 + gdot * p0
    return q, p


def mode_analyze() -> None:
    lib = ensure_lib(force_rebuild=False)
    plan = load_plan()
    hist_s, q15, q_all, ref_med = load_history_and_anchors()

    # ----------------------- B1 ANALYSIS -----------------------
    b1_jobs = [j for j in plan if j["study"] == "B1"]
    assert len(b1_jobs) == 16

    native_verify_rows = []
    b1_events_rows = []
    b1_dense_rows = []
    b1_checks_rows = []
    b1_loaded: Dict[Tuple[str, int, str, int], Dict] = {}

    for job in b1_jobs:
        jid = job["id"]
        seed = job["seed"]
        start_seg = int(job["start"])
        stop_seg = int(job["stop"])
        n_segs = stop_seg - start_seg
        source = job["source"]
        n = int(job["steps_per_segment"])
        npz = np.load(B1_STATES_DIR / f"{jid}.npz", allow_pickle=False)

        edges = npz["planet_edges"].astype(np.float64)
        dense = npz["planet_dense"].astype(np.float64)
        comp = int(npz["completed_segs"])
        total_guards = int(npz["total_guards"])
        guard_reason_str = str(npz["guard_reason_str"])
        timeout = bool(npz["timeout"])
        wall_sec = float(npz["wall_sec"])

        # Bitwise check for 4 native Neon 128k controls against Stage 16 archive
        if job["native_for"] == "N":
            s16 = np.load(S16_NEON / "data" / "b_states" / f"b16_Y_{seed}_fut128000.npz", allow_pickle=False)
            k0 = start_seg - 1500
            edge_eq = np.array_equal(edges, s16["planet_edges"][k0:])
            dense_eq = np.array_equal(dense, s16["planet_dense"][k0:])
            guards_eq = (total_guards == int(np.sum(s16["seg_guards"][k0:])))
            assert edge_eq and dense_eq and guards_eq, f"Native control bitwise mismatch on {jid}"
            native_verify_rows.append({
                "job_id": jid, "seed": seed, "start_seg": start_seg, "steps_per_seg": n,
                "n_edges_checked": edges.shape[0], "n_dense_checked": dense.shape[0] * dense.shape[1],
                "edges_bitwise_equal": bool(edge_eq), "dense256_bitwise_equal": bool(dense_eq),
                "guards_equal": bool(guards_eq), "total_guards": total_guards,
            })

        # Splice exact history 0..1300..1500..start_seg (counting handoff once)
        pe14 = load_s14_edges(seed)  # 1300..1500 (201, 4)
        s16_edges, _ = load_s16_y_128k(seed, source)  # 1500..1900 (401, 4)
        k_hand = start_seg - 1500
        assert np.array_equal(pe14[-1], s16_edges[0])
        assert np.array_equal(s16_edges[k_hand], edges[0]), f"Handoff mismatch for {jid}"

        pe_1300_hand = np.concatenate([pe14, s16_edges[1 : k_hand + 1]], axis=0)
        pe_1300_end = np.concatenate([pe_1300_hand, edges[1 : comp + 1]], axis=0)
        st_1300_end = np.concatenate([q_all[: len(pe_1300_end)], pe_1300_end[:, None, :]], axis=1)
        full_s = np.concatenate([hist_s[:1300], st_1300_end], axis=0)

        th_w_full, e_can_full, a_can_full = outer_angle_wrapped(full_s)
        inc_full = np.diff(th_w_full)
        th_u_full = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc_full), np.cos(inc_full)))])
        dth_can_full_deg = np.degrees(th_u_full - ref_med)
        offset_at_hand_rad = float(th_u_full[start_seg] - ref_med)

        # Evaluate 256/seg dense observables & common checks in C on start_seg -> start_seg + comp
        n_pts = comp * DENSE_PER_SEG + 1
        out_th_can = np.zeros(n_pts, dtype=np.float64)
        out_th_phys = np.zeros(n_pts, dtype=np.float64)
        out_e_can = np.zeros(n_pts, dtype=np.float64)
        out_a_can = np.zeros(n_pts, dtype=np.float64)
        out_e_phys = np.zeros(n_pts, dtype=np.float64)
        out_a_phys = np.zeros(n_pts, dtype=np.float64)
        out_chk = np.zeros(n_pts, dtype=np.int32)

        q_sub = np.ascontiguousarray(q15[k_hand : k_hand + comp + 1].reshape(-1, 12), dtype=np.float64)
        rc = lib.eval_dense_obs_s17b(
            str(S15_CACHE).encode("utf-8"),
            start_seg, comp, DENSE_PER_SEG,
            q_sub.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(edges[0]).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            np.ascontiguousarray(dense[:comp]).ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            DW10_Y, DW11_Y,
            out_th_can.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_th_phys.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_e_can.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_a_can.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_e_phys.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_a_phys.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_chk.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        assert rc == 0

        # Unwrap dense canonical & velocity from exact historical offset at handoff
        d_can_256 = unwrap_from_offset_deg(out_th_can, offset_at_hand_rad)
        # Align velocity initial offset to canonical at handoff (mod 2*pi)
        diff0 = math.atan2(math.sin(out_th_phys[0] - out_th_can[0]), math.cos(out_th_phys[0] - out_th_can[0]))
        d_phys_256 = unwrap_from_offset_deg(out_th_phys, offset_at_hand_rad + diff0)
        t_256 = start_seg + np.arange(n_pts, dtype=np.float64) / float(DENSE_PER_SEG)

        # Edge slices
        edge_idx = np.arange(0, n_pts, DENSE_PER_SEG)
        t_edge = np.arange(start_seg, start_seg + comp + 1, dtype=np.float64)
        d_can_edge = d_can_256[edge_idx]
        d_phys_edge = d_phys_256[edge_idx]
        assert np.max(np.abs(d_can_edge - dth_can_full_deg[start_seg : start_seg + comp + 1])) < 1e-10

        # Verify common checks
        viol_mask = int(np.bitwise_or.reduce(out_chk))
        n_viol = int(np.sum(out_chk != 0))
        b1_checks_rows.append({
            "job_id": jid, "seed": seed, "start_seg": start_seg, "source": source, "steps_per_seg": n,
            "completed_segs": comp, "valid_stop_seg": start_seg + comp,
            "total_guards": total_guards, "guard_reason": guard_reason_str, "timeout": timeout,
            "n_samples_checked": n_pts, "n_common_violations": n_viol,
            "common_flags": decode_common_flags(viol_mask),
            "min_a_can": float(np.nanmin(out_a_can)), "max_a_can": float(np.nanmax(out_a_can)),
            "max_e_can": float(np.nanmax(out_e_can)), "max_e_phys": float(np.nanmax(out_e_phys)),
            "wall_sec": wall_sec,
        })

        # 4 boundary clocks (note: raw, med3, persist3 on full spliced 6000yr..end or post-handoff; since 1720>387 segs=6000yr, score on post-handoff window AND verify pre-handoff never crossed)
        # Note: for med3 & persist3 starting at handoff, prepend 2 edges from spliced history before handoff so handoff edge itself is centered if needed; still reserve 0/1/2/0 margins at the right end (1900/1899/1898/1900)
        for clock_name, series, mode in [
            ("raw", d_can_edge, "raw"),
            ("med3", d_can_edge, "med3"),
            ("persist3", d_can_edge, "persist3"),
            ("phys_raw", d_phys_edge, "raw"),
        ]:
            sc = score_crossings(series, t_edge, mode)
            b1_events_rows.append({
                "job_id": jid, "seed": seed, "start_seg": start_seg, "source": source, "steps_per_seg": n,
                "clock": clock_name, "censoring": "right_censored_uncrossed" if not sc["crossed"] else "crossed",
                **sc,
            })

        # Dense 64/seg and 256/seg diagnostics (canonical & velocity) + winding turns
        for obs_name, arr_256 in [("canonical", d_can_256), ("velocity", d_phys_256)]:
            for cad, step_s in [(64, 4), (256, 1)]:
                sub_a = arr_256[::step_s]
                sub_t = t_256[::step_s]
                sc = score_crossings(sub_a, sub_t, "raw")
                turns = (sub_a[-1] - sub_a[0]) / 360.0
                max_turns = (np.max(sub_a) - np.min(sub_a)) / 360.0
                b1_dense_rows.append({
                    "job_id": jid, "seed": seed, "start_seg": start_seg, "source": source, "steps_per_seg": n,
                    "obs": obs_name, "samples_per_seg": cad,
                    "net_turns": float(turns), "span_turns": float(max_turns),
                    **sc,
                })

        # Orbital elements at edges (for multi-observable comparisons: lam_p, a_p, ex, ey)
        elems = planet_elements_at_edges(q15[k_hand : k_hand + comp + 1], edges[: comp + 1])
        # Unwrap lam_p from edge start_seg
        lam_inc = np.diff(elems["lam_p_wrapped"])
        lam_u_deg = np.degrees(np.concatenate([[elems["lam_p_wrapped"][0]], elems["lam_p_wrapped"][0] + np.cumsum(np.arctan2(np.sin(lam_inc), np.cos(lam_inc)))]))

        b1_loaded[(seed, start_seg, source, n)] = {
            "job_id": jid,
            "edges": edges[: comp + 1],
            "dense": dense[:comp],
            "t_edge": t_edge,
            "d_can_edge": d_can_edge,
            "d_phys_edge": d_phys_edge,
            "d_can_256": d_can_256,
            "d_phys_256": d_phys_256,
            "a_edge": elems["a"],
            "ex_edge": elems["ex"],
            "ey_edge": elems["ey"],
            "e_edge": elems["e"],
            "lam_u_deg": lam_u_deg,
            "comp": comp,
        }

    pd.DataFrame(native_verify_rows).to_csv(DATA_DIR / "b1_native_controls_verify.csv", index=False)
    pd.DataFrame(b1_checks_rows).to_csv(DATA_DIR / "b1_common_checks.csv", index=False)
    pd.DataFrame(b1_events_rows).to_csv(DATA_DIR / "b1_events.csv", index=False)
    pd.DataFrame(b1_dense_rows).to_csv(DATA_DIR / "b1_dense_diagnostics.csv", index=False)

    # Helper to compute multi-observable pair diff stats over a given edge slice [i0:i1+1] and dense right-endpoints [i0:i1]
    def pair_metrics(recA: Dict, recB: Dict, start_seg: int, w_start: int, w_end: int) -> Dict:
        i0 = w_start - start_seg
        i1 = w_end - start_seg
        eA, eB = recA["edges"][i0 : i1 + 1], recB["edges"][i0 : i1 + 1]
        d_raw = eA - eB
        dr_au = np.hypot(d_raw[:, 0], d_raw[:, 1])
        dp_auyr = np.hypot(d_raw[:, 2], d_raw[:, 3])
        dr_n = dr_au / R_SCALE
        dp_n = dp_auyr / V_SCALE
        d4_n = np.sqrt(dr_n ** 2 + dp_n ** 2)

        # Dense 256/seg right endpoints on [w_start, w_end] (omitting left boundary)
        dnA = recA["dense"][i0:i1].reshape(-1, 4)
        dnB = recB["dense"][i0:i1].reshape(-1, 4)
        dn_diff = (dnA - dnB) / SCALE_VEC
        d4_256 = np.linalg.norm(dn_diff, axis=1)

        dth_can = recA["d_can_edge"][i0 : i1 + 1] - recB["d_can_edge"][i0 : i1 + 1]
        dth_phys = recA["d_phys_edge"][i0 : i1 + 1] - recB["d_phys_edge"][i0 : i1 + 1]
        dth_can_256 = recA["d_can_256"][i0 * DENSE_PER_SEG + 1 : i1 * DENSE_PER_SEG + 1] - recB["d_can_256"][i0 * DENSE_PER_SEG + 1 : i1 * DENSE_PER_SEG + 1]

        da = recA["a_edge"][i0 : i1 + 1] - recB["a_edge"][i0 : i1 + 1]
        dex = recA["ex_edge"][i0 : i1 + 1] - recB["ex_edge"][i0 : i1 + 1]
        dey = recA["ey_edge"][i0 : i1 + 1] - recB["ey_edge"][i0 : i1 + 1]
        de_vec = np.hypot(dex, dey)
        # Mean longitude diff aligned at window start mod 360 to avoid integer-turn offset
        dlam = recA["lam_u_deg"][i0 : i1 + 1] - recB["lam_u_deg"][i0 : i1 + 1]
        dlam -= 360.0 * np.round(dlam[0] / 360.0)

        abs_th = np.abs(dth_can)
        pk_i = int(np.argmax(abs_th))
        out = {
            "window": f"{w_start}-{w_end}",
            "w_start": w_start, "w_end": w_end,
            "end_d4_norm": float(d4_n[-1]),
            "peak_d4_norm": float(np.max(d4_n)),
            "rms_d4_edge": float(np.sqrt(np.mean(d4_n[1:] ** 2))),
            "rms_d4_256": float(np.sqrt(np.mean(d4_256 ** 2))),
            "peak_d4_256": float(np.max(d4_256)),
            "peak_dr_au": float(np.max(dr_au)),
            "peak_dp_auyr": float(np.max(dp_auyr)),
            "peak_dr_norm": float(np.max(dr_n)),
            "peak_dp_norm": float(np.max(dp_n)),
            "peak_abs_dth_can_deg": float(abs_th[pk_i]),
            "peak_dth_can_edge": int(w_start + pk_i),
            "end_dth_can_deg": float(dth_can[-1]),
            "rms_dth_can_edge_deg": float(np.sqrt(np.mean(dth_can[1:] ** 2))),
            "peak_abs_dth_can_256_deg": float(np.max(np.abs(dth_can_256))),
            "peak_abs_dth_phys_deg": float(np.max(np.abs(dth_phys))),
            "peak_abs_dlam_p_deg": float(np.max(np.abs(dlam))),
            "peak_abs_da_au": float(np.max(np.abs(da))),
            "peak_de_vec": float(np.max(de_vec)),
        }
        for thr in (1, 5, 10, 30, 90):
            hits = np.where(abs_th > float(thr))[0]
            out[f"first_gt_{thr}deg_edge"] = int(w_start + hits[0]) if hits.size > 0 else -1
        return out

    # B1 Pairwise Contrasts:
    #   (1) Fixed start (seed, start_seg, source), changing step count (128k - 96k)
    #   (2) Fixed solver & step count (seed, start_seg, n), changing handoff source (C - N)
    contrast_rows = []
    for seed in ("C128", "N96"):
        for start_seg in (1720, 1800):
            windows = [(1720, 1740), (1720, 1900), (1800, 1900)] if start_seg == 1720 else [(1800, 1820), (1800, 1900)]
            for source in ("C", "N"):
                r128 = b1_loaded[(seed, start_seg, source, 128000)]
                r96 = b1_loaded[(seed, start_seg, source, 96000)]
                for w0, w1 in windows:
                    contrast_rows.append({
                        "contrast_type": "step_count_128k_minus_96k",
                        "seed": seed, "start_seg": start_seg, "fixed_factor": f"source_{source}",
                        **pair_metrics(r128, r96, start_seg, w0, w1),
                    })
            for n in (96000, 128000):
                rC = b1_loaded[(seed, start_seg, "C", n)]
                rN = b1_loaded[(seed, start_seg, "N", n)]
                for w0, w1 in windows:
                    contrast_rows.append({
                        "contrast_type": "handoff_source_C_minus_N",
                        "seed": seed, "start_seg": start_seg, "fixed_factor": f"grid_{n}",
                        **pair_metrics(rC, rN, start_seg, w0, w1),
                    })
    pd.DataFrame(contrast_rows).to_csv(DATA_DIR / "b1_contrasts.csv", index=False)

    # Fixed-solver (Neon RK8) 2x2 factorial: source (C vs N) x step_count (96k vs 128k)
    # a=(C,96k), b=(C,128k), c=(N,96k), d=(N,128k) -> pointwise a-c, b-d, a-b, c-d, I=a-b-c+d, a-d
    fact_rows = []
    for seed in ("C128", "N96"):
        for start_seg in (1720, 1800):
            ra = b1_loaded[(seed, start_seg, "C", 96000)]
            rb = b1_loaded[(seed, start_seg, "C", 128000)]
            rc_ = b1_loaded[(seed, start_seg, "N", 96000)]
            rd = b1_loaded[(seed, start_seg, "N", 128000)]
            windows = [(1720, 1740), (1720, 1900), (1800, 1900)] if start_seg == 1720 else [(1800, 1820), (1800, 1900)]
            for w0, w1 in windows:
                i0, i1 = w0 - start_seg, w1 - start_seg
                th_a = ra["d_can_edge"][i0 : i1 + 1]
                th_b = rb["d_can_edge"][i0 : i1 + 1]
                th_c = rc_["d_can_edge"][i0 : i1 + 1]
                th_d = rd["d_can_edge"][i0 : i1 + 1]
                z_a = ra["edges"][i0 : i1 + 1] / SCALE_VEC
                z_b = rb["edges"][i0 : i1 + 1] / SCALE_VEC
                z_c = rc_["edges"][i0 : i1 + 1] / SCALE_VEC
                z_d = rd["edges"][i0 : i1 + 1] / SCALE_VEC

                # Pointwise components
                ac_th, bd_th = th_a - th_c, th_b - th_d
                ab_th, cd_th = th_a - th_b, th_c - th_d
                I_th = th_a - th_b - th_c + th_d
                ad_th = th_a - th_d
                assert np.max(np.abs((ab_th + bd_th) - ad_th)) < 1e-12
                assert np.max(np.abs((ac_th + cd_th) - ad_th)) < 1e-12

                ac_z, bd_z = z_a - z_c, z_b - z_d
                ab_z, cd_z = z_a - z_b, z_c - z_d
                I_z = z_a - z_b - z_c + z_d
                ad_z = z_a - z_d

                # Cancellation check at peak of |I_th| and peak of |ab_th| + |bd_th|
                sum_path1 = np.abs(ab_th) + np.abs(bd_th)
                idx_c1 = int(np.argmax(sum_path1 - np.abs(ad_th)))
                sum_path2 = np.abs(ac_th) + np.abs(cd_th)
                idx_c2 = int(np.argmax(sum_path2 - np.abs(ad_th)))

                fact_rows.append({
                    "seed": seed, "start_seg": start_seg, "window": f"{w0}-{w1}",
                    "peak_src_ac_deg": float(np.max(np.abs(ac_th))),
                    "peak_src_bd_deg": float(np.max(np.abs(bd_th))),
                    "peak_step_ab_deg": float(np.max(np.abs(ab_th))),
                    "peak_step_cd_deg": float(np.max(np.abs(cd_th))),
                    "peak_I_deg": float(np.max(np.abs(I_th))),
                    "peak_I_edge": int(w0 + int(np.argmax(np.abs(I_th)))),
                    "peak_ad_deg": float(np.max(np.abs(ad_th))),
                    "peak_src_ac_d4": float(np.max(np.linalg.norm(ac_z, axis=1))),
                    "peak_src_bd_d4": float(np.max(np.linalg.norm(bd_z, axis=1))),
                    "peak_step_ab_d4": float(np.max(np.linalg.norm(ab_z, axis=1))),
                    "peak_step_cd_d4": float(np.max(np.linalg.norm(cd_z, axis=1))),
                    "peak_I_d4": float(np.max(np.linalg.norm(I_z, axis=1))),
                    "peak_ad_d4": float(np.max(np.linalg.norm(ad_z, axis=1))),
                    "cancel_path1_edge": int(w0 + idx_c1),
                    "cancel_path1_ab_deg": float(ab_th[idx_c1]),
                    "cancel_path1_bd_deg": float(bd_th[idx_c1]),
                    "cancel_path1_ad_deg": float(ad_th[idx_c1]),
                    "cancel_path2_edge": int(w0 + idx_c2),
                    "cancel_path2_ac_deg": float(ac_th[idx_c2]),
                    "cancel_path2_cd_deg": float(cd_th[idx_c2]),
                    "cancel_path2_ad_deg": float(ad_th[idx_c2]),
                })
    pd.DataFrame(fact_rows).to_csv(DATA_DIR / "b1_factorial_2x2.csv", index=False)

    # Save edge-by-edge B1 trajectories for plotting (1720..1900 & 1800..1900)
    edge_traj_rows = []
    for (seed, start_seg, source, n), rec in sorted(b1_loaded.items()):
        for k, seg in enumerate(rec["t_edge"]):
            edge_traj_rows.append({
                "seed": seed, "start_seg": start_seg, "source": source, "steps_per_seg": n,
                "edge": int(seg),
                "theta_can_deg": float(rec["d_can_edge"][k]),
                "theta_phys_deg": float(rec["d_phys_edge"][k]),
                "a_p": float(rec["a_edge"][k]),
                "e_p": float(rec["e_edge"][k]),
            })
    pd.DataFrame(edge_traj_rows).to_csv(DATA_DIR / "b1_edge_trajectories.csv", index=False)

    # ----------------------- B2 ANALYSIS -----------------------
    b2_jobs = [j for j in plan if j["study"] == "B2"]
    assert len(b2_jobs) == 128

    # Load all B2 states and verify zero guards/timeouts & common checks at edges
    b2_map: Dict[Tuple[str, str, int, str, str, str], Tuple[np.ndarray, np.ndarray]] = {}
    b2_guard_summary = {"total_jobs": 128, "completed_20_segs": 0, "total_guards": 0, "any_timeout": False}
    for job in b2_jobs:
        jid = job["id"]
        npz = np.load(B2_STATES_DIR / f"{jid}.npz", allow_pickle=False)
        comp = int(npz["completed_segs"])
        tg = int(npz["total_guards"])
        if comp == 20:
            b2_guard_summary["completed_20_segs"] += 1
        b2_guard_summary["total_guards"] += tg
        if bool(npz["timeout"]):
            b2_guard_summary["any_timeout"] = True
        # Parse axis, eps, sign from job id: {seed}_1720_{source}_{axis}_{eps}_{m|p}_{n}
        parts = jid.split("_")
        seed, source, axis, eps_str, sgn, n_str = parts[0], parts[2], parts[3], parts[4], parts[5], parts[6]
        b2_map[(seed, source, int(n_str), axis, eps_str, sgn)] = (
            npz["planet_edges"].astype(np.float64),
            npz["planet_dense"].astype(np.float64),
        )

    # Observed handoff differences delta = z_C(1720) - z_N(1720) from starts.bin
    starts_raw = (S17_SHARED / "starts.bin").read_bytes()
    starts_arr = np.frombuffer(starts_raw, dtype="<f8").reshape(8, 4)
    # Row order in starts.csv: 0=1720 C128 C, 1=1720 C128 N, 2=1720 N96 C, 3=1720 N96 N
    delta_1720 = {
        "C128": (starts_arr[0] - starts_arr[1]) / SCALE_VEC,
        "N96": (starts_arr[2] - starts_arr[3]) / SCALE_VEC,
    }
    v_hat_1720 = {s: d / float(np.linalg.norm(d)) for s, d in delta_1720.items()}

    b2_edge_rows = []
    b2_axis_mid_rows = []
    b2_1740_rows = []
    b2_win_rms_rows = []

    for seed in ("C128", "N96"):
        delta = delta_1720[seed]
        v_hat = v_hat_1720[seed]
        for source in ("C", "N"):
            for n in (96000, 128000):
                base_edges = b1_loaded[(seed, 1720, source, n)]["edges"][:21]
                base_dense = b1_loaded[(seed, 1720, source, n)]["dense"][:20]
                # Actual B1 same-solver same-resolution difference Delta(t) = z_{C-start}(t) - z_{N-start}(t)
                Delta_edges = (b1_loaded[(seed, 1720, "C", n)]["edges"][:21] - b1_loaded[(seed, 1720, "N", n)]["edges"][:21]) / SCALE_VEC
                Delta_dense = (b1_loaded[(seed, 1720, "C", n)]["dense"][:20] - b1_loaded[(seed, 1720, "N", n)]["dense"][:20]) / SCALE_VEC

                for eps_str in ("1e-08", "1e-07"):
                    eps_val = float(eps_str)
                    # Build M(t) at every edge s = 0..20 and every dense point (5120)
                    M_edges = np.zeros((21, 4, 4), dtype=np.float64)
                    M_dense = np.zeros((20 * DENSE_PER_SEG, 4, 4), dtype=np.float64)
                    mid_ratios_edges = np.zeros((21, 4), dtype=np.float64)
                    mid_ratios_1740 = {}

                    for j, ax_name in enumerate(AXES_ORDER):
                        ep, dp_ = b2_map[(seed, source, n, ax_name, eps_str, "p")]
                        em, dm_ = b2_map[(seed, source, n, ax_name, eps_str, "m")]
                        dz_in_j = float((ep[0, j] - em[0, j]) / SCALE_VEC[j])
                        assert dz_in_j > 0.0
                        # Edge column j
                        dz_out_e = (ep - em) / SCALE_VEC
                        M_edges[:, :, j] = dz_out_e / dz_in_j
                        # Midpoint ratio at every edge
                        mid_e = (0.5 * (ep + em) - base_edges) / SCALE_VEC
                        sep_e = np.linalg.norm(dz_out_e, axis=1)
                        mid_r = np.linalg.norm(mid_e, axis=1) / (0.5 * sep_e)
                        mid_ratios_edges[:, j] = mid_r
                        mid_ratios_1740[ax_name] = float(mid_r[-1])
                        b2_axis_mid_rows.append({
                            "seed": seed, "source": source, "steps_per_seg": n, "epsilon": eps_val,
                            "axis": ax_name, "dz_in_actual": dz_in_j,
                            "col_norm_1740": float(np.linalg.norm(M_edges[-1, :, j])),
                            "midpoint_ratio_1740": float(mid_r[-1]),
                            "midpoint_ratio_max_1721_1740": float(np.max(mid_r[1:])),
                            "pass_mid_0p10_at_1740": bool(mid_r[-1] <= 0.10),
                        })
                        # Dense 256/seg column j
                        dz_out_d = (dp_.reshape(-1, 4) - dm_.reshape(-1, 4)) / SCALE_VEC
                        M_dense[:, :, j] = dz_out_d / dz_in_j

                    # Edge-by-edge metrics (1720..1740)
                    for s in range(21):
                        Ms = M_edges[s]
                        sv = np.linalg.svd(Ms, compute_uv=False)
                        S_val = float(np.linalg.norm(Ms, "fro") / 2.0)
                        smax = float(sv[0])
                        G_val = float(np.linalg.norm(Ms @ v_hat))
                        A_val = G_val / S_val if S_val > 0 else float("nan")
                        D_s = Delta_edges[s]
                        D_norm = float(np.linalg.norm(D_s))
                        res_val = float(np.linalg.norm(Ms @ delta - D_s) / D_norm) if D_norm > 0 else float("nan")
                        b2_edge_rows.append({
                            "seed": seed, "source": source, "steps_per_seg": n, "epsilon": eps_val,
                            "edge": 1720 + s,
                            "S_rms_gain": S_val, "sigma_max": smax, "sigma_2": float(sv[1]),
                            "sigma_3": float(sv[2]), "sigma_min": float(sv[3]),
                            "det_M": float(np.linalg.det(Ms)),
                            "G_dir_gain": G_val, "A_dir_factor": A_val,
                            "Delta_norm": D_norm, "Mdelta_norm": float(np.linalg.norm(Ms @ delta)),
                            "recon_residual": res_val,
                            "max_axis_mid_ratio": float(np.max(mid_ratios_edges[s])),
                        })

                    # Window 1720-1740 (256/seg right endpoints) RMS summary
                    S_d = np.linalg.norm(M_dense, axis=(1, 2)) / 2.0
                    G_d = np.linalg.norm(np.einsum("nij,j->ni", M_dense, v_hat), axis=1)
                    Mdelta_d = np.einsum("nij,j->ni", M_dense, delta)
                    Delta_d = Delta_dense.reshape(-1, 4)
                    D_d_norm = np.linalg.norm(Delta_d, axis=1)
                    res_d_rms = float(np.sqrt(np.mean(np.sum((Mdelta_d - Delta_d) ** 2, axis=1))) / np.sqrt(np.mean(D_d_norm ** 2)))
                    S_rms_w = float(np.sqrt(np.mean(S_d ** 2)))
                    G_rms_w = float(np.sqrt(np.mean(G_d ** 2)))
                    b2_win_rms_rows.append({
                        "seed": seed, "source": source, "steps_per_seg": n, "epsilon": eps_val,
                        "S_rms_1720_1740_256": S_rms_w,
                        "G_rms_1720_1740_256": G_rms_w,
                        "A_rms_ratio_256": G_rms_w / S_rms_w,
                        "Delta_rms_256": float(np.sqrt(np.mean(D_d_norm ** 2))),
                        "Mdelta_rms_256": float(np.sqrt(np.mean(np.sum(Mdelta_d ** 2, axis=1)))),
                        "recon_rms_residual_256": res_d_rms,
                    })

                    # Primary endpoint 1740 row
                    r1740 = b2_edge_rows[-1]
                    b2_1740_rows.append({
                        "seed": seed, "source": source, "steps_per_seg": n, "epsilon": eps_val,
                        "delta_1720_norm": float(np.linalg.norm(delta)),
                        "S_1740": r1740["S_rms_gain"],
                        "sigma_max_1740": r1740["sigma_max"],
                        "sigma_2_1740": r1740["sigma_2"],
                        "sigma_3_1740": r1740["sigma_3"],
                        "sigma_min_1740": r1740["sigma_min"],
                        "det_M_1740": r1740["det_M"],
                        "G_1740": r1740["G_dir_gain"],
                        "A_1740": r1740["A_dir_factor"],
                        "Delta_1740_norm": r1740["Delta_norm"],
                        "Mdelta_1740_norm": r1740["Mdelta_norm"],
                        "recon_residual_1740": r1740["recon_residual"],
                        "mid_x_1740": mid_ratios_1740["x"],
                        "mid_y_1740": mid_ratios_1740["y"],
                        "mid_px_1740": mid_ratios_1740["px"],
                        "mid_py_1740": mid_ratios_1740["py"],
                        "max_mid_1740": float(max(mid_ratios_1740.values())),
                        "pass_mid_all4_0p10": bool(max(mid_ratios_1740.values()) <= 0.10),
                        "pass_recon_0p20": bool(r1740["recon_residual"] <= 0.20),
                    })

    df_b2_1740 = pd.DataFrame(b2_1740_rows)
    df_b2_edge = pd.DataFrame(b2_edge_rows)
    df_b2_mid = pd.DataFrame(b2_axis_mid_rows)
    df_b2_wrms = pd.DataFrame(b2_win_rms_rows)

    # Quality-gate checks across sizes (1e-8 vs 1e-7) and resolutions (96k vs 128k) separately
    gate_rows = []
    for seed in ("C128", "N96"):
        for source in ("C", "N"):
            sub = df_b2_1740[(df_b2_1740["seed"] == seed) & (df_b2_1740["source"] == source)]
            # Across sizes at each fixed grid
            s_size_ratios, g_size_ratios = [], []
            for n in (96000, 128000):
                sn = sub[sub["steps_per_seg"] == n]
                s_size_ratios.append(float(sn["S_1740"].max() / sn["S_1740"].min()))
                g_size_ratios.append(float(sn["G_1740"].max() / sn["G_1740"].min()))
            # Across grids at each fixed size
            s_grid_ratios, g_grid_ratios = [], []
            for eps in (1e-8, 1e-7):
                se = sub[np.isclose(sub["epsilon"], eps)]
                s_grid_ratios.append(float(se["S_1740"].max() / se["S_1740"].min()))
                g_grid_ratios.append(float(se["G_1740"].max() / se["G_1740"].min()))
            max_mid = float(sub["max_mid_1740"].max())
            max_res = float(sub["recon_residual_1740"].max())
            pass_mid = max_mid <= 0.10
            pass_size = (max(s_size_ratios) <= 1.10) and (max(g_size_ratios) <= 1.10)
            pass_grid = (max(s_grid_ratios) <= 1.10) and (max(g_grid_ratios) <= 1.10)
            pass_recon = max_res <= 0.20
            gate_rows.append({
                "seed": seed, "source": source,
                "S_size_max_over_min": max(s_size_ratios),
                "G_size_max_over_min": max(g_size_ratios),
                "S_grid_max_over_min": max(s_grid_ratios),
                "G_grid_max_over_min": max(g_grid_ratios),
                "max_mid_ratio_1740": max_mid,
                "max_recon_residual_1740": max_res,
                "pass_mid_0p10": bool(pass_mid),
                "pass_size_1p10": bool(pass_size),
                "pass_grid_1p10": bool(pass_grid),
                "pass_recon_0p20": bool(pass_recon),
                "all_gates_pass": bool(pass_mid and pass_size and pass_grid and pass_recon),
            })

    # Matched C128 / N96 ratios for S, A, G, sigma_max at 1740 & 1720-1740 RMS
    ratio_rows = []
    for source in ("C", "N"):
        for n in (96000, 128000):
            for eps in (1e-8, 1e-7):
                rc_ = df_b2_1740[(df_b2_1740["seed"] == "C128") & (df_b2_1740["source"] == source) &
                                 (df_b2_1740["steps_per_seg"] == n) & np.isclose(df_b2_1740["epsilon"], eps)].iloc[0]
                rn_ = df_b2_1740[(df_b2_1740["seed"] == "N96") & (df_b2_1740["source"] == source) &
                                 (df_b2_1740["steps_per_seg"] == n) & np.isclose(df_b2_1740["epsilon"], eps)].iloc[0]
                wc_ = df_b2_wrms[(df_b2_wrms["seed"] == "C128") & (df_b2_wrms["source"] == source) &
                                 (df_b2_wrms["steps_per_seg"] == n) & np.isclose(df_b2_wrms["epsilon"], eps)].iloc[0]
                wn_ = df_b2_wrms[(df_b2_wrms["seed"] == "N96") & (df_b2_wrms["source"] == source) &
                                 (df_b2_wrms["steps_per_seg"] == n) & np.isclose(df_b2_wrms["epsilon"], eps)].iloc[0]
                ratio_S = float(rc_["S_1740"] / rn_["S_1740"])
                ratio_A = float(rc_["A_1740"] / rn_["A_1740"])
                ratio_G = float(rc_["G_1740"] / rn_["G_1740"])
                assert abs(ratio_G - ratio_S * ratio_A) < 1e-12
                ratio_rows.append({
                    "source": source, "steps_per_seg": n, "epsilon": eps,
                    "S_C128_1740": float(rc_["S_1740"]), "S_N96_1740": float(rn_["S_1740"]),
                    "ratio_S_1740": ratio_S,
                    "sigma_max_C128_1740": float(rc_["sigma_max_1740"]), "sigma_max_N96_1740": float(rn_["sigma_max_1740"]),
                    "ratio_sigma_max_1740": float(rc_["sigma_max_1740"] / rn_["sigma_max_1740"]),
                    "A_C128_1740": float(rc_["A_1740"]), "A_N96_1740": float(rn_["A_1740"]),
                    "ratio_A_1740": ratio_A,
                    "G_C128_1740": float(rc_["G_1740"]), "G_N96_1740": float(rn_["G_1740"]),
                    "ratio_G_1740": ratio_G,
                    "ratio_Delta_actual_1740": float(rc_["Delta_1740_norm"] / rn_["Delta_1740_norm"]),
                    "ratio_delta_1720": float(rc_["delta_1720_norm"] / rn_["delta_1720_norm"]),
                    "ratio_S_rms_256": float(wc_["S_rms_1720_1740_256"] / wn_["S_rms_1720_1740_256"]),
                    "ratio_A_rms_256": float(wc_["A_rms_ratio_256"] / wn_["A_rms_ratio_256"]),
                    "ratio_G_rms_256": float(wc_["G_rms_1720_1740_256"] / wn_["G_rms_1720_1740_256"]),
                    "max_mid_either": float(max(rc_["max_mid_1740"], rn_["max_mid_1740"])),
                    "max_recon_either": float(max(rc_["recon_residual_1740"], rn_["recon_residual_1740"])),
                })

    df_b2_1740.to_csv(DATA_DIR / "b2_response_1740.csv", index=False)
    df_b2_edge.to_csv(DATA_DIR / "b2_response_all_edges.csv", index=False)
    df_b2_mid.to_csv(DATA_DIR / "b2_axis_midpoints.csv", index=False)
    df_b2_wrms.to_csv(DATA_DIR / "b2_window_rms_256.csv", index=False)
    pd.DataFrame(gate_rows).to_csv(DATA_DIR / "b2_quality_gates.csv", index=False)
    pd.DataFrame(ratio_rows).to_csv(DATA_DIR / "b2_c128_over_n96_ratios.csv", index=False)

    # ----------------------- ANALYTICAL PURE KEPLERIAN PHASE-SHEAR CONTROL -----------------------
    bc1720 = 0.5 * (q15[220, 0, :] + q15[220, 1, :])
    pert_rows = list(csv.DictReader(open(S17_SHARED / "perturbed.csv")))
    pert_raw = (S17_SHARED / "perturbed.bin").read_bytes()
    pert_lookup = {}
    for pr in pert_rows:
        vals = np.array(struct.unpack_from("<4d", pert_raw, int(pr["offset"])), dtype=np.float64)
        pert_lookup[(pr["base"], pr["axis"], float(pr["epsilon"]), int(pr["sign"]))] = vals

    kep_rows = []
    kep_edge_rows = []
    for base_idx, (seed, source) in enumerate([("C128", "C"), ("C128", "N"), ("N96", "C"), ("N96", "N")]):
        base_key = f"{seed}_1720_{source}"
        y0_in = starts_arr[base_idx]
        q0_rel = y0_in[:2] - bc1720[:2]
        p0_rel = y0_in[2:] - bc1720[2:]
        v_hat = v_hat_1720[seed]
        for eps in (1e-8, 1e-7):
            # Propagate base + 8 perturbed states across s = 1..20 segments (dt = s * H_SEG)
            M_kep_all = np.zeros((21, 4, 4), dtype=np.float64)
            M_kep_all[0] = np.eye(4)
            mid_kep_1740 = {}
            base_k = np.zeros((21, 4), dtype=np.float64)
            base_k[0] = np.concatenate([q0_rel, p0_rel])
            for s in range(1, 21):
                qk, pk = kepler_propagate_2body(q0_rel, p0_rel, s * H_SEG)
                base_k[s] = np.concatenate([qk, pk])
            for j, ax_name in enumerate(AXES_ORDER):
                yp_p = pert_lookup[(base_key, ax_name, eps, 1)]
                yp_m = pert_lookup[(base_key, ax_name, eps, -1)]
                dz_in_j = float((yp_p[j] - yp_m[j]) / SCALE_VEC[j])
                qp0, pp0 = yp_p[:2] - bc1720[:2], yp_p[2:] - bc1720[2:]
                qm0, pm0 = yp_m[:2] - bc1720[:2], yp_m[2:] - bc1720[2:]
                for s in range(1, 21):
                    qps, pps = kepler_propagate_2body(qp0, pp0, s * H_SEG)
                    qms, pms = kepler_propagate_2body(qm0, pm0, s * H_SEG)
                    zp = np.concatenate([qps, pps]) / SCALE_VEC
                    zm = np.concatenate([qms, pms]) / SCALE_VEC
                    M_kep_all[s, :, j] = (zp - zm) / dz_in_j
                    if s == 20:
                        z0s = base_k[s] / SCALE_VEC
                        mid_kep_1740[ax_name] = float(np.linalg.norm(0.5 * (zp + zm) - z0s) / (0.5 * np.linalg.norm(zp - zm)))
            for s in range(21):
                Ms = M_kep_all[s]
                sv = np.linalg.svd(Ms, compute_uv=False)
                S_k = float(np.linalg.norm(Ms, "fro") / 2.0)
                G_k = float(np.linalg.norm(Ms @ v_hat))
                kep_edge_rows.append({
                    "seed": seed, "source": source, "epsilon": eps, "edge": 1720 + s,
                    "S_kepler": S_k, "sigma_max_kepler": float(sv[0]),
                    "G_kepler": G_k, "A_kepler": G_k / S_k, "det_M_kepler": float(np.linalg.det(Ms)),
                })
            r20 = kep_edge_rows[-1]
            kep_rows.append({
                "seed": seed, "source": source, "epsilon": eps,
                "S_kepler_1740": r20["S_kepler"],
                "sigma_max_kepler_1740": r20["sigma_max_kepler"],
                "G_kepler_1740": r20["G_kepler"],
                "A_kepler_1740": r20["A_kepler"],
                "det_M_kepler_1740": r20["det_M_kepler"],
                "max_mid_kepler_1740": float(max(mid_kep_1740.values())),
            })
    pd.DataFrame(kep_rows).to_csv(DATA_DIR / "b2_kepler_control_1740.csv", index=False)
    pd.DataFrame(kep_edge_rows).to_csv(DATA_DIR / "b2_kepler_control_edges.csv", index=False)

    # ----------------------- DESCRIPTIVE STAGE 16 D COMPARISON -----------------------
    d_ref_rows = []
    for seed in ("C128", "N96"):
        for n in (96000, 128000):
            dc = np.load(S16_CODEX / "data" / f"D_{seed}_{n}.npz", allow_pickle=False)
            dn = np.load(S16_NEON / "data" / "b_states" / f"b16_D_{seed}_fut{n}.npz", allow_pickle=False)
            ec, sc = dc["state"].astype(np.float64), dc["dense"].astype(np.float64)
            en, sn = dn["planet_edges"].astype(np.float64), dn["planet_dense"].astype(np.float64)
            d_e = np.linalg.norm((ec - en) / SCALE_VEC, axis=1)
            d_w1 = np.linalg.norm((sc[200:220] - sn[200:220]).reshape(-1, 4) / SCALE_VEC, axis=1)
            d_w2 = np.linalg.norm((sc[220:240] - sn[220:240]).reshape(-1, 4) / SCALE_VEC, axis=1)
            d_ref_rows.append({
                "arm": "D_stage16_descriptive", "seed": seed, "steps_per_seg": n,
                "d_edge_1720": float(d_e[220]), "d_edge_1740": float(d_e[240]),
                "d_edge_1800": float(d_e[300]), "d_edge_1900": float(d_e[400]),
                "d_peak_1500_1900": float(np.max(d_e)),
                "d_rms_1700_1720_256": float(np.sqrt(np.mean(d_w1 ** 2))),
                "d_rms_1720_1740_256": float(np.sqrt(np.mean(d_w2 ** 2))),
            })
    pd.DataFrame(d_ref_rows).to_csv(DATA_DIR / "b_stage16_D_descriptive.csv", index=False)

    summary = {
        "timestamp_perth": perth_now_iso(),
        "b1_native_controls_all_4_bitwise_ok": len(native_verify_rows) == 4 and all(r["edges_bitwise_equal"] and r["dense256_bitwise_equal"] for r in native_verify_rows),
        "b1_any_crossing": any(r["crossed"] for r in b1_events_rows) or any(r["crossed"] for r in b1_dense_rows),
        "b1_any_common_violation": any(r["n_common_violations"] > 0 for r in b1_checks_rows),
        "b2_guard_summary": b2_guard_summary,
        "b2_quality_gates": gate_rows,
        "b2_c128_over_n96_ratios": ratio_rows,
        "b2_kepler_control_1740": kep_rows,
    }
    (DATA_DIR / "b_analysis_summary.json").write_text(json.dumps(summary, indent=2))
    print("Stage 17 Part B analysis complete.")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["check", "b1_1720", "b1_1800", "b2_96k", "b2_128k", "analyze"])
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if args.mode == "check":
        mode_check()
    elif args.mode == "analyze":
        mode_analyze()
    else:
        run_wave(args.mode, max_workers=args.workers)


if __name__ == "__main__":
    main()
