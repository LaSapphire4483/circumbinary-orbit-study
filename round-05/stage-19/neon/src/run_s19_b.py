#!/usr/bin/env python3
"""
Round 05 Stage 19 Part B (Neon Independent):
  --mode preflight : Ephemeris seams/probes, identity, AD Jacobian vs multi-step 4th-order CD,
                     pure-Kepler RK8 variational vs analytic Kepler STM, 1-seg pilot vs Stage 18.
  --mode run_96k   : Integrate 8 variational trajectories (4 centers x {Y, Y-10}) at 96,000 steps/seg
                     (plus 6,400 pts/seg on 1729..1731 for Y, N96 C & N).
  --mode run_128k  : Integrate 8 variational trajectories (4 centers x {Y, Y-10}) at 128,000 steps/seg
                     (plus 6,400 pts/seg on 1729..1731 for Y, N96 C & N).
  --mode analyze   : Run complete variational quality, B1 trough/offset decomposition,
                     B2 geometry/phase-flow/timing/Kepler controls, and B3 time-split & Y vs Y-10.

All writes strictly confined to round-05/stage-19/neon/ (compiled .so in /tmp/s19_neon_build).
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import ctypes
import json
import math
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
S19_NEON = ROOT / "round-05" / "stage-19" / "neon"
OUT_DATA = S19_NEON / "data"
OUT_STATES = OUT_DATA / "states"

SCRATCH_DIR = Path("/tmp/s19_neon_build")
S12_CACHE = Path("/tmp/s12_ephem_cache")
S15_CACHE = Path("/tmp/s15_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")  # exact 4*pi^2
H_SEG = 15.496846586151104
SC = np.array([0.3, 0.3, 2.0 * math.pi / math.sqrt(0.3), 2.0 * math.pi / math.sqrt(0.3)], dtype=np.float64)
J_SYMP = np.array(
    [[0.0, 0.0, 1.0, 0.0],
     [0.0, 0.0, 0.0, 1.0],
     [-1.0, 0.0, 0.0, 0.0],
     [0.0, -1.0, 0.0, 0.0]],
    dtype=np.float64,
)

CENTER_ROWS = [0, 33, 66, 99]
CENTER_META = [
    (0, "C128", "C"),
    (1, "C128", "N"),
    (2, "N96", "C"),
    (3, "N96", "N"),
]
MODELS = [("Y", 0), ("Yminus10", 1)]


def perth_now_iso() -> str:
    return datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")


def write_csv(path: Path, rows: List[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def compile_var_lib() -> Path:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    so_path = SCRATCH_DIR / "librk8_var_s19.so"
    c_src = S19_NEON / "src" / "rk8_var_s19.c"
    cmd = [
        "gcc", "-std=c11", "-O3", "-march=native",
        "-fno-math-errno", "-ffp-contract=off", "-fno-fast-math",
        "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC",
        str(c_src), "-lm", "-o", str(so_path),
    ]
    p = subprocess.run(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"gcc failed:\n{p.stdout}")
    return so_path


def load_var_lib(so_path: Path) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(so_path))
    p64 = ctypes.POINTER(ctypes.c_double)
    pi64 = ctypes.POINTER(ctypes.c_int64)
    pi32 = ctypes.POINTER(ctypes.c_int32)
    lib.probe_ep_double_s19.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_double, ctypes.c_int, p64]
    lib.probe_ep_double_s19.restype = None
    lib.get_cells_nbytes_s19.argtypes = []
    lib.get_cells_nbytes_s19.restype = ctypes.c_size_t
    lib.probe_rhs_jac_s19.argtypes = [p64, p64, ctypes.c_double, ctypes.c_double, p64, p64, p64]
    lib.probe_rhs_jac_s19.restype = None
    lib.run_kepler_var_rk8_s19.argtypes = [p64, p64, ctypes.c_int, ctypes.c_int, p64, p64]
    lib.run_kepler_var_rk8_s19.restype = ctypes.c_int
    lib.run_var_rk8_s19.argtypes = [
        ctypes.c_char_p, p64, p64, p64,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        p64, p64, p64, p64, p64, p64, p64, p64, p64,
        pi32, pi64, pi32, pi64,
    ]
    lib.run_var_rk8_s19.restype = ctypes.c_int
    return lib


def load_shared_inputs() -> Tuple[np.ndarray, Dict[int, Dict[str, Any]], Dict[int, np.ndarray], Dict[Tuple[int, int], Tuple[np.ndarray, float]]]:
    """Load states.bin (132,4), centers.csv vectors, planned direct unit v, and realized signed v."""
    states = np.fromfile(S18_SHARED / "states.bin", dtype="<f8").reshape(132, 4)

    centers: Dict[int, Dict[str, Any]] = {}
    with open(S18_SHARED / "centers.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            cid = int(r["center"])
            n_vec = np.array([float.fromhex(r[f"n_{k}"]) for k in ("x", "y", "px", "py")], dtype=np.float64)
            t_vec = np.array([float.fromhex(r[f"t_{k}"]) for k in ("x", "y", "px", "py")], dtype=np.float64)
            w_vec = np.array([float.fromhex(r[f"w_{k}"]) for k in ("x", "y", "px", "py")], dtype=np.float64)
            centers[cid] = {
                "center": cid, "seed": r["seed"], "source": r["source"],
                "a": float(r["a"]), "g": float(r["g"]), "alpha": float(r["alpha"]),
                "swap_alpha": float(r["swap_alpha"]),
                "n": n_vec, "t": t_vec, "w": w_vec,
                "y0": states[CENTER_ROWS[cid]].copy(),
            }

    v_planned: Dict[int, np.ndarray] = {}
    v_realized: Dict[Tuple[int, int], Tuple[np.ndarray, float]] = {}
    with open(S18_SHARED / "pairs.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["direction"] != "direct":
                continue
            cid = int(r["center"])
            pw = int(r["power"])
            v_p = np.array([float.fromhex(r[f"v_{k}"]) for k in ("x", "y", "px", "py")], dtype=np.float64)
            v_planned[cid] = v_p
            row_m = int(r["minus"]) // 32
            row_p = int(r["plus"]) // 32
            diff = (states[row_p] - states[row_m]) / SC
            h_act = float(np.linalg.norm(diff))
            v_realized[(cid, pw)] = (diff / h_act, h_act)

    return states, centers, v_planned, v_realized


def kepler_2body_state(q0: np.ndarray, dt_arr: np.ndarray) -> np.ndarray:
    """Exact analytic 2-body planar Kepler propagator (mu = G_ASTRO) for vector of elapsed times."""
    x0, y0, vx0, vy0 = [float(x) for x in q0]
    r0 = math.hypot(x0, y0)
    v2 = vx0 * vx0 + vy0 * vy0
    inv_a = 2.0 / r0 - v2 / G_ASTRO
    a = 1.0 / inv_a
    n_mm = math.sqrt(G_ASTRO / (a ** 3))
    sig0 = (x0 * vx0 + y0 * vy0) / math.sqrt(G_ASTRO * a)
    c0 = 1.0 - r0 / a
    # Solve Kepler's equation dM = dE - (1 - r0/a) sin(dE) + sig0 (1 - cos(dE))
    dM = n_mm * dt_arr
    # Reduce dM mod 2*pi for fast Newton convergence (Lagrange f,g depend only on dE mod 2*pi)
    dM_w = (dM + math.pi) % (2.0 * math.pi) - math.pi
    dE = dM_w.copy()
    for _ in range(12):
        sE = np.sin(dE)
        cE = np.cos(dE)
        f_val = dE - c0 * sE + sig0 * (1.0 - cE) - dM_w
        fp_val = 1.0 - c0 * cE + sig0 * sE
        step = f_val / fp_val
        dE -= step
        if float(np.max(np.abs(step))) < 1e-15:
            break
    sE = np.sin(dE)
    cE = np.cos(dE)
    r = a * (1.0 - c0 * cE + sig0 * sE)
    f = 1.0 - (a / r0) * (1.0 - cE)
    g = dt_arr - (dE - sE) / n_mm
    # Use wrapped-consistent g? Wait: dt_arr has full turns, dE was wrapped! Use unwrapped dE!
    n_turns = np.round((dM - dM_w) / (2.0 * math.pi))
    dE_unw = dE + 2.0 * math.pi * n_turns
    g = (dM - (dE_unw - sE)) / n_mm  # = (c0 * sE - sig0 * (1 - cE) + sE - ... ) wait: exact g = (a^1.5/sqrt(mu))*(dE_unw - sE)? NO!
    # Wait: dt = (1/n)*(dE_unw - c0*sE + sig0*(1 - cE)), so dt - (dE_unw - sE)/n = (1/n)*((1 - c0)*sE + sig0*(1 - cE)) = (r0/a * sE + sig0*(1-cE))/n!
    g = ((r0 / a) * sE + sig0 * (1.0 - cE)) / n_mm
    fd = -(math.sqrt(G_ASTRO * a) / (r * r0)) * sE
    gd = 1.0 - (a / r) * (1.0 - cE)

    out = np.empty((len(dt_arr), 4), dtype=np.float64)
    out[:, 0] = f * x0 + g * vx0
    out[:, 1] = f * y0 + g * vy0
    out[:, 2] = fd * x0 + gd * vx0
    out[:, 3] = fd * y0 + gd * vy0
    return out


def kepler_2body_stm_analytic(q0: np.ndarray, dt_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Exact 2-body Kepler states y(t) and normalized canonical STM M_kep(t) = S^{-1} (dy/dq0) S.
    Uses complex-step exact differentiation (imag step 1e-30 -> machine precision 1e-16, zero
    truncation error, zero cancellation!) on the closed-form Lagrange (f, g, fd, gd) solution!
    """
    def kepler_complex(qc: np.ndarray) -> np.ndarray:
        x0, y0, vx0, vy0 = qc[0], qc[1], qc[2], qc[3]
        r0 = np.sqrt(x0 * x0 + y0 * y0)
        v2 = vx0 * vx0 + vy0 * vy0
        inv_a = 2.0 / r0 - v2 / G_ASTRO
        a = 1.0 / inv_a
        n_mm = np.sqrt(G_ASTRO / (a ** 3))
        sig0 = (x0 * vx0 + y0 * vy0) / np.sqrt(G_ASTRO * a)
        c0 = 1.0 - r0 / a
        dM = n_mm * dt_arr
        # Wrap using real part only so imaginary part of dM is preserved 100% intact!
        n_turns = np.floor((dM.real + math.pi) / (2.0 * math.pi))
        dM_w = dM - 2.0 * math.pi * n_turns
        dE = dM_w.astype(np.complex128)
        for _ in range(14):
            sE = np.sin(dE)
            cE = np.cos(dE)
            f_val = dE - c0 * sE + sig0 * (1.0 - cE) - dM_w
            fp_val = 1.0 - c0 * cE + sig0 * sE
            step = f_val / fp_val
            dE = dE - step
            if float(np.max(np.abs(step.real))) < 1e-15 and float(np.max(np.abs(step.imag))) < 1e-42:
                break
        sE = np.sin(dE)
        cE = np.cos(dE)
        r = a * (1.0 - c0 * cE + sig0 * sE)
        f = 1.0 - (a / r0) * (1.0 - cE)
        g = ((r0 / a) * sE + sig0 * (1.0 - cE)) / n_mm
        fd = -(np.sqrt(G_ASTRO * a) / (r * r0)) * sE
        gd = 1.0 - (a / r) * (1.0 - cE)
        out = np.empty((len(dt_arr), 4), dtype=np.complex128)
        out[:, 0] = f * x0 + g * vx0
        out[:, 1] = f * y0 + g * vy0
        out[:, 2] = fd * x0 + gd * vx0
        out[:, 3] = fd * y0 + gd * vy0
        return out

    y_base = kepler_2body_state(q0, dt_arr)
    M_norm = np.empty((len(dt_arr), 4, 4), dtype=np.float64)
    h_cs = 1e-30
    for col in range(4):
        qc = q0.astype(np.complex128).copy()
        qc[col] += 1j * h_cs * SC[col]
        yc = kepler_complex(qc)
        # Normalized derivative column: imag(yc) / h_cs / SC
        M_norm[:, :, col] = (yc.imag / h_cs) / SC[None, :]
    return y_base, M_norm


def check_ephem_seams_and_probes(lib: ctypes.CDLL) -> Dict[str, Any]:
    """Verify 200+400 .cells caches, both high/low seams, and 336+528 probes."""
    nbytes = lib.get_cells_nbytes_s19()
    assert S12_CACHE.exists() and len(list(S12_CACHE.glob("*.cells"))) == 200
    assert S15_CACHE.exists() and len(list(S15_CACHE.glob("*.cells"))) == 400

    # Check high/low seams at seg 1500 between stage-12 and stage-15
    a12 = np.fromfile(S12_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f12 = np.fromfile(S12_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    f15 = np.fromfile(S15_SHARED / "finer.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    seam_main = float(np.max(np.abs(a12[-1] - a15[0])))
    seam_finer = float(np.max(np.abs(f12[-1] - f15[0])))
    assert seam_main == 0.0 and seam_finer == 0.0

    # Check 336 + 528 probes
    p64 = ctypes.POINTER(ctypes.c_double)
    max_err_s12 = 0.0
    n_s12 = 0
    buf = ctypes.create_string_buffer(nbytes)
    out12 = np.zeros(12, dtype=np.float64)
    for cache_dir, probe_csv, label in [
        (S12_CACHE, S12_SHARED / "probes.csv", "s12"),
        (S15_CACHE, S15_SHARED / "probes.csv", "s15"),
    ]:
        with open(probe_csv, encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        by_seg: Dict[int, List[Dict[str, str]]] = {}
        for r in rows:
            by_seg.setdefault(int(r["segment"]), []).append(r)
        ref_cols = ["x0", "y0", "vx0", "vy0", "x1", "y1", "vx1", "vy1", "x2", "y2", "vx2", "vy2"]
        merr = 0.0
        for seg, srows in by_seg.items():
            raw = (cache_dir / f"{seg}.cells").read_bytes()
            assert len(raw) == nbytes
            ctypes.memmove(buf, raw, nbytes)
            for r in srows:
                i_val = int(r["i"])
                c_val = float.fromhex(r["c"]) if r["c"].startswith(("0x", "-0x")) else float(r["c"])
                n_val = int(r["N"])
                lib.probe_ep_double_s19(buf, i_val, c_val, n_val, out12.ctypes.data_as(p64))
                ref = np.array([float.fromhex(r[k]) if r[k].startswith(("0x", "-0x")) else float(r[k]) for k in ref_cols], dtype=np.float64)
                merr = max(merr, float(np.max(np.abs(out12 - ref))))
        if label == "s12":
            max_err_s12, n_s12 = merr, len(rows)
        else:
            max_err_s15, n_s15 = merr, len(rows)

    return {
        "s12_cells": 200, "s15_cells": 400,
        "seam_main_diff": seam_main, "seam_finer_diff": seam_finer,
        "s12_probes": n_s12, "s12_probe_max_err": max_err_s12,
        "s15_probes": n_s15, "s15_probe_max_err": max_err_s15,
    }


def mode_preflight(lib: ctypes.CDLL) -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    _, centers, v_planned, _ = load_shared_inputs()
    p64 = ctypes.POINTER(ctypes.c_double)

    print("=== 1. Ephemeris seams & 336+528 probes ===")
    ep_res = check_ephem_seams_and_probes(lib)
    print(json.dumps(ep_res, indent=2))
    assert ep_res["s12_probe_max_err"] == 0.0 and ep_res["s15_probe_max_err"] == 0.0

    print("=== 2. Local AD Jacobian vs 4th-order central differences (h=1e-5, 1e-6, 1e-7) ===")
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    bg1720 = np.ascontiguousarray(a15[220 * 65, :, :, 0].reshape(12), dtype=np.float64)
    sc_c = np.ascontiguousarray(SC, dtype=np.float64)

    jac_checks = []
    max_jac_rel = 0.0
    max_symp_local = 0.0
    for cid in range(4):
        y0 = np.ascontiguousarray(centers[cid]["y0"], dtype=np.float64)
        for label, dw10, dw11 in [("Y", 0.0, -1.0), ("Y10_mid_u05", -0.5, -1.0), ("Y10_full", -1.0, -1.0)]:
            f0 = np.zeros(4, dtype=np.float64)
            Jad = np.zeros(16, dtype=np.float64)
            lib.probe_rhs_jac_s19(bg1720.ctypes.data_as(p64), y0.ctypes.data_as(p64),
                                  dw10, dw11, sc_c.ctypes.data_as(p64),
                                  f0.ctypes.data_as(p64), Jad.ctypes.data_as(p64))
            Jad_m = Jad.reshape(4, 4)
            # Local Hamiltonian symplecticity: J_norm^T J_symp + J_symp J_norm == 0
            symp_err = float(np.linalg.norm(Jad_m.T @ J_SYMP + J_SYMP @ Jad_m)) / float(np.linalg.norm(Jad_m))
            max_symp_local = max(max_symp_local, symp_err)

            for h_cd in (1e-4, 1e-5, 1e-6, 1e-7):
                Jcd = np.zeros((4, 4), dtype=np.float64)
                tmpJ = np.zeros(16, dtype=np.float64)
                for col in range(4):
                    def eval_f(delta_norm: float) -> np.ndarray:
                        yt = y0.copy()
                        yt[col] += delta_norm * SC[col]
                        fo = np.zeros(4, dtype=np.float64)
                        lib.probe_rhs_jac_s19(bg1720.ctypes.data_as(p64), yt.ctypes.data_as(p64),
                                              dw10, dw11, sc_c.ctypes.data_as(p64),
                                              fo.ctypes.data_as(p64), tmpJ.ctypes.data_as(p64))
                        return fo / SC
                    fp1 = eval_f(+h_cd); fm1 = eval_f(-h_cd)
                    fp2 = eval_f(+2.0 * h_cd); fm2 = eval_f(-2.0 * h_cd)
                    Jcd[:, col] = (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0 * h_cd)
                rel = float(np.linalg.norm(Jad_m - Jcd) / np.linalg.norm(Jad_m))
                max_jac_rel = max(max_jac_rel, rel)
                jac_checks.append({
                    "center": cid, "model_point": label, "h_cd": h_cd,
                    "rel_err_ad_vs_cd4": rel, "local_symp_rel": symp_err,
                })
    by_h = {h: max(x["rel_err_ad_vs_cd4"] for x in jac_checks if x["h_cd"] == h) for h in (1e-4, 1e-5, 1e-6, 1e-7)}
    print(f"AD Jacobian vs 4th-order CD: by_h={by_h}, max_local_symp={max_symp_local:.3e}")
    assert by_h[1e-4] < 1e-11 and by_h[1e-5] < 1e-10 and by_h[1e-6] < 1e-9 and by_h[1e-7] < 1e-8 and max_symp_local < 1e-13

    print("=== 3. Pure 2-Body Kepler RK8 Variational vs Analytic Complex-Step STM (20 segs) ===")
    star1720 = a15[220 * 65, :2, :, 0]
    cm1720 = star1720.mean(axis=0)
    dt_edges = np.arange(21, dtype=np.float64) * H_SEG
    kep_checks = []
    max_kep_y_err = 0.0
    max_kep_M_err = 0.0
    for cid in range(4):
        q0 = np.ascontiguousarray(centers[cid]["y0"] - cm1720, dtype=np.float64)
        y_an, M_an = kepler_2body_stm_analytic(q0, dt_edges)
        y_rk = np.zeros((21, 4), dtype=np.float64)
        M_rk = np.zeros((21, 16), dtype=np.float64)
        rc = lib.run_kepler_var_rk8_s19(
            q0.ctypes.data_as(p64), sc_c.ctypes.data_as(p64), 20, 96000,
            y_rk.ctypes.data_as(p64), M_rk.ctypes.data_as(p64),
        )
        assert rc == 0
        M_rk = M_rk.reshape(21, 4, 4)
        y_err = float(np.max(np.linalg.norm((y_rk - y_an) / SC[None, :], axis=1)))
        M_err = float(np.max(np.linalg.norm(M_rk - M_an, axis=(1, 2)) / np.linalg.norm(M_an, axis=(1, 2))))
        symp_an = float(np.max([np.linalg.norm(M_an[k].T @ J_SYMP @ M_an[k] - J_SYMP) for k in range(21)]))
        max_kep_y_err = max(max_kep_y_err, y_err)
        max_kep_M_err = max(max_kep_M_err, M_err)
        kep_checks.append({
            "center": cid, "max_y_norm_err": y_err, "max_M_rel_err": M_err, "analytic_symp_defect": symp_an,
        })
    print(f"Kepler RK8 vs Analytic STM (20 segs): max_y={max_kep_y_err:.3e}, max_M_rel={max_kep_M_err:.3e}")
    assert max_kep_y_err < 1e-11 and max_kep_M_err < 1e-11

    print("=== 4. First-segment pilot (1720->1721, 128k, Y) vs archived Stage 18 baselines ===")
    pi64 = ctypes.POINTER(ctypes.c_int64)
    pi32 = ctypes.POINTER(ctypes.c_int32)
    pilot_rows = []
    for cid, seed, src in CENTER_META:
        y0 = np.ascontiguousarray(centers[cid]["y0"], dtype=np.float64)
        v0 = np.ascontiguousarray(v_planned[cid], dtype=np.float64)
        ye = np.zeros((2, 4), dtype=np.float64)
        Me = np.zeros((2, 16), dtype=np.float64)
        xe = np.zeros((2, 4), dtype=np.float64)
        yd = np.zeros((1, 256, 4), dtype=np.float64)
        Md = np.zeros((1, 256, 16), dtype=np.float64)
        xd = np.zeros((1, 256, 4), dtype=np.float64)
        comp = ctypes.c_int32(0); totg = ctypes.c_int64(0); gr = ctypes.c_int32(0); tots = ctypes.c_int64(0)
        null_p = ctypes.cast(0, p64)
        rc = lib.run_var_rk8_s19(
            str(S15_CACHE).encode("utf-8"), y0.ctypes.data_as(p64), v0.ctypes.data_as(p64), sc_c.ctypes.data_as(p64),
            1720, 1, 128000, 0, 256, -1, 0, 0,
            ye.ctypes.data_as(p64), Me.ctypes.data_as(p64), xe.ctypes.data_as(p64),
            yd.ctypes.data_as(p64), Md.ctypes.data_as(p64), xd.ctypes.data_as(p64),
            null_p, null_p, null_p,
            ctypes.byref(comp), ctypes.byref(totg), ctypes.byref(gr), ctypes.byref(tots),
        )
        assert rc == 0 and totg.value == 0
        # Identity check at t=1720
        id_err = float(np.max(np.abs(Me[0].reshape(4, 4) - np.eye(4))))
        xi0_err = float(np.max(np.abs(xe[0] - v0)))
        assert id_err == 0.0 and xi0_err == 0.0
        # Compare bitwise to archived Stage 18 base
        arch = np.load(S18_NEON / "data" / "states" / f"{seed}_{src}_base_0_0_128000.npz")
        e_bits = int(np.count_nonzero(ye.view(np.uint64) != arch["planet_edges"][:2].view(np.uint64)))
        d_bits = int(np.count_nonzero(yd[0].view(np.uint64) != arch["planet_dense"][0].view(np.uint64)))
        M1 = Me[1].reshape(4, 4)
        symp1 = float(np.linalg.norm(M1.T @ J_SYMP @ M1 - J_SYMP))
        col_rel = float(np.linalg.norm(xe[1] - M1 @ v0) / np.linalg.norm(xe[1]))
        pilot_rows.append({
            "center": cid, "seed": seed, "source": src,
            "id_err": id_err, "xi0_err": xi0_err,
            "edge_diff_bits_vs_s18": e_bits, "dense_diff_bits_vs_s18": d_bits,
            "symp_defect_1721": symp1, "col_vs_Mv_rel_1721": col_rel,
        })
        assert e_bits == 0 and d_bits == 0 and symp1 < 1e-11 and col_rel < 1e-12
    print("Pilot 1-seg (128k, Y) all 4 centers bitwise identical to Stage 18, symp < 1e-11, col_rel < 1e-12!")

    pf_out = {
        "timestamp_perth": perth_now_iso(),
        "ephemeris": ep_res,
        "jacobian_max_rel_err": max_jac_rel,
        "jacobian_max_local_symp": max_symp_local,
        "kepler_max_y_err": max_kep_y_err,
        "kepler_max_M_rel_err": max_kep_M_err,
        "jacobian_checks": jac_checks,
        "kepler_checks": kep_checks,
        "pilot_1seg_checks": pilot_rows,
    }
    with open(OUT_DATA / "b_preflight_checks.json", "w", encoding="utf-8") as f:
        json.dump(pf_out, f, indent=2)
    print(f"Wrote {OUT_DATA / 'b_preflight_checks.json'}: ALL PRE-FLIGHT CHECKS PASSED!")


def run_one_var_job(args: Tuple[str, int, str, str, str, int, int]) -> Dict[str, Any]:
    so_path_str, cid, seed, src, model_name, model_id, n_steps = args
    lib = load_var_lib(Path(so_path_str))
    _, centers, v_planned, _ = load_shared_inputs()

    y0 = np.ascontiguousarray(centers[cid]["y0"], dtype=np.float64)
    v0 = np.ascontiguousarray(v_planned[cid], dtype=np.float64)
    sc_c = np.ascontiguousarray(SC, dtype=np.float64)

    do_fine = (model_id == 0 and seed == "N96")
    fine_start = 1729 if do_fine else -1
    fine_nsegs = 2 if do_fine else 0
    fine_per = 6400 if do_fine else 0

    ye = np.zeros((21, 4), dtype=np.float64)
    Me = np.zeros((21, 16), dtype=np.float64)
    xe = np.zeros((21, 4), dtype=np.float64)
    yd = np.zeros((20, 256, 4), dtype=np.float64)
    Md = np.zeros((20, 256, 16), dtype=np.float64)
    xd = np.zeros((20, 256, 4), dtype=np.float64)

    p64 = ctypes.POINTER(ctypes.c_double)
    pi64 = ctypes.POINTER(ctypes.c_int64)
    pi32 = ctypes.POINTER(ctypes.c_int32)
    if do_fine:
        yf = np.zeros((2, 6400, 4), dtype=np.float64)
        Mf = np.zeros((2, 6400, 16), dtype=np.float64)
        xf = np.zeros((2, 6400, 4), dtype=np.float64)
        pf_y = yf.ctypes.data_as(p64)
        pf_M = Mf.ctypes.data_as(p64)
        pf_x = xf.ctypes.data_as(p64)
    else:
        yf = Mf = xf = None
        pf_y = pf_M = pf_x = ctypes.cast(0, p64)

    comp = ctypes.c_int32(0)
    totg = ctypes.c_int64(0)
    gr = ctypes.c_int32(0)
    tots = ctypes.c_int64(0)

    t0 = time.perf_counter()
    rc = lib.run_var_rk8_s19(
        str(S15_CACHE).encode("utf-8"),
        y0.ctypes.data_as(p64), v0.ctypes.data_as(p64), sc_c.ctypes.data_as(p64),
        1720, 20, n_steps, model_id,
        256, fine_start, fine_nsegs, fine_per,
        ye.ctypes.data_as(p64), Me.ctypes.data_as(p64), xe.ctypes.data_as(p64),
        yd.ctypes.data_as(p64), Md.ctypes.data_as(p64), xd.ctypes.data_as(p64),
        pf_y, pf_M, pf_x,
        ctypes.byref(comp), ctypes.byref(totg), ctypes.byref(gr), ctypes.byref(tots),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"run_var_rk8_s19 failed for {model_name}_{seed}_{src}_{n_steps}: rc={rc}")

    Me4 = Me.reshape(21, 4, 4)
    Md4 = Md.reshape(20, 256, 4, 4)

    # Check bitwise agreement with Stage 18 archived Y baseline if model == Y
    s18_edge_bits = -1
    s18_dense_bits = -1
    if model_id == 0:
        arch = np.load(S18_NEON / "data" / "states" / f"{seed}_{src}_base_0_0_{n_steps}.npz")
        s18_edge_bits = int(np.count_nonzero(ye.view(np.uint64) != arch["planet_edges"].view(np.uint64)))
        s18_dense_bits = int(np.count_nonzero(yd.view(np.uint64) != arch["planet_dense"].view(np.uint64)))

    # Verify nested samples if fine enabled (6400 contains 256 identically at stride 25)
    nested_max_diff = -1.0
    if do_fine:
        Mf4 = Mf.reshape(2, 6400, 4, 4)
        # dense segs 1729, 1730 are indices 9, 10; stride 6400/256 = 25 -> indices 24, 49, ..., 6399
        nested_y = float(np.max(np.abs(yf[:, 24::25, :] - yd[9:11, :, :])))
        nested_M = float(np.max(np.abs(Mf4[:, 24::25, :, :] - Md4[9:11, :, :, :])))
        nested_x = float(np.max(np.abs(xf[:, 24::25, :] - xd[9:11, :, :])))
        nested_max_diff = max(nested_y, nested_M, nested_x)

    job_id = f"{model_name}_{seed}_{src}_{n_steps}"
    OUT_STATES.mkdir(parents=True, exist_ok=True)
    save_dict: Dict[str, Any] = dict(
        job_id=job_id, model=model_name, model_id=model_id,
        center=cid, seed=seed, source=src, steps_per_seg=n_steps,
        y_edges=ye, M_edges=Me4, xi_edges=xe,
        y_dense=yd, M_dense=Md4, xi_dense=xd,
        completed_segs=int(comp.value), total_guards=int(totg.value),
        guard_reason=int(gr.value), total_steps=int(tots.value), wall_sec=dt,
    )
    if do_fine:
        save_dict.update(y_fine=yf, M_fine=Mf4, xi_fine=xf, fine_start=fine_start, fine_per_seg=fine_per)
    np.savez_compressed(OUT_STATES / f"{job_id}.npz", **save_dict)

    M_end = Me4[-1]
    symp_end = float(np.linalg.norm(M_end.T @ J_SYMP @ M_end - J_SYMP))
    col_abs = float(np.linalg.norm(xe[-1] - M_end @ v0))
    col_rel = col_abs / float(np.linalg.norm(xe[-1]))
    cond_end = float(np.linalg.cond(M_end))
    return {
        "job_id": job_id, "model": model_name, "center": cid, "seed": seed, "source": src,
        "steps_per_seg": n_steps, "completed_segs": int(comp.value), "total_steps": int(tots.value),
        "total_guards": int(totg.value), "guard_reason": int(gr.value),
        "s18_edge_diff_bits": s18_edge_bits, "s18_dense_diff_bits": s18_dense_bits,
        "nested_6400_vs_256_max_diff": nested_max_diff,
        "G_xi_1740": float(np.linalg.norm(xe[-1])),
        "symp_defect_1740": symp_end, "cond_M_1740": cond_end,
        "col_vs_Mv_abs_1740": col_abs, "col_vs_Mv_rel_1740": col_rel,
        "wall_sec": round(dt, 2),
    }


def mode_run_wave(so_path: Path, n_steps: int, workers: int) -> None:
    jobs = []
    for model_name, model_id in MODELS:
        for cid, seed, src in CENTER_META:
            jobs.append((str(so_path), cid, seed, src, model_name, model_id, n_steps))
    t0 = time.perf_counter()
    print(f"[{perth_now_iso()}] Running {len(jobs)} variational trajectories at n={n_steps} ({workers} workers)...")
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        rows = list(ex.map(run_one_var_job, jobs))
    dt = time.perf_counter() - t0
    write_csv(OUT_DATA / f"b_runlog_{n_steps}.csv", rows)
    print(f"[{perth_now_iso()}] Wave n={n_steps} done in {dt:.1f}s:")
    for r in rows:
        print(f"  {r['job_id']:24s}: G1740={r['G_xi_1740']:9.4f} symp={r['symp_defect_1740']:.2e} "
              f"col_rel={r['col_vs_Mv_rel_1740']:.2e} s18_bits=({r['s18_edge_diff_bits']},{r['s18_dense_diff_bits']}) "
              f"nested={r['nested_6400_vs_256_max_diff']:.1e} t={r['wall_sec']}s")


def compute_kepler_flow_unit(y_planet: np.ndarray, bc_bin: np.ndarray) -> np.ndarray:
    """Instantaneous normalized 2-body Kepler flow unit vector f_hat_K = unit(p, -r/|r|^3)."""
    z = (y_planet - bc_bin) / SC[None, :]
    r = z[:, :2]
    p = z[:, 2:]
    r_norm = np.linalg.norm(r, axis=1, keepdims=True)
    f_k = np.hstack([p, -r / (r_norm ** 3)])
    return f_k / np.linalg.norm(f_k, axis=1, keepdims=True)


def geometry_metrics_point(
    T: np.ndarray, N: np.ndarray, alpha: float, fhat: np.ndarray,
    W: np.ndarray | None = None
) -> Dict[str, float]:
    """Simultaneous-vector B2 geometry metrics with nonnegative decomposition & small-angle stability."""
    c_t = math.sqrt(1.0 - alpha * alpha)
    A = c_t * T
    B = alpha * N
    ApB = A + B
    nA = float(np.linalg.norm(A))
    nB = float(np.linalg.norm(B))
    nApB = float(np.linalg.norm(ApB))
    rho = nApB / (nA + nB) if (nA + nB) > 0.0 else float("nan")

    uA = A / nA if nA > 0.0 else np.zeros(4)
    uB = B / nB if nB > 0.0 else np.zeros(4)
    # Numerically stable angle in [0, 180] deg
    angle_deg = float(math.degrees(2.0 * math.atan2(float(np.linalg.norm(uA - uB)), float(np.linalg.norm(uA + uB)))))
    dev_180_deg = float(math.degrees(2.0 * math.atan2(float(np.linalg.norm(uA + uB)), float(np.linalg.norm(uA - uB)))))

    # Nonnegative decomposition: ||A+B||^2 = (||A|| - ||B||)^2 + ||A|| ||B|| ||uA + uB||^2
    term_mag = (nA - nB) ** 2
    term_ang = nA * nB * float(np.dot(uA + uB, uA + uB))
    lhs = float(np.dot(ApB, ApB))
    decomp_rel = abs(lhs - (term_mag + term_ang)) / max(lhs, 1e-300)
    share_mag = term_mag / lhs if lhs > 0.0 else float("nan")
    share_ang = term_ang / lhs if lhs > 0.0 else float("nan")

    # Singular values of [T, N] (4x2)
    sv = np.linalg.svd(np.column_stack([T, N]), compute_uv=False)
    s1, s2 = float(sv[0]), float(sv[1])
    s_ratio = s1 / s2 if s2 > 0.0 else float("inf")

    # Squared projected fractions onto normalized Kepler flow fhat
    nT2 = float(np.dot(T, T))
    nN2 = float(np.dot(N, N))
    p2_T = float(np.dot(T, fhat) ** 2) / nT2 if nT2 > 0.0 else float("nan")
    p2_N = float(np.dot(N, fhat) ** 2) / nN2 if nN2 > 0.0 else float("nan")
    p2_ApB = float(np.dot(ApB, fhat) ** 2) / lhs if lhs > 0.0 else float("nan")

    out = {
        "norm_T": math.sqrt(nT2), "norm_N": math.sqrt(nN2),
        "norm_A": nA, "norm_B": nB, "norm_ApB": nApB,
        "rho": rho, "angle_AB_deg": angle_deg, "dev_from_180_deg": dev_180_deg,
        "term_mag": term_mag, "term_ang": term_ang,
        "share_mag": share_mag, "share_ang": share_ang, "decomp_rel_err": decomp_rel,
        "sigma1_TN": s1, "sigma2_TN": s2, "sigma_ratio_TN": s_ratio,
        "proj2_T": p2_T, "proj2_N": p2_N, "proj2_ApB": p2_ApB,
        "near_cancel_0p02": float(rho <= 0.02),
        "phase_dom_0p90": float(p2_T >= 0.90 and p2_N >= 0.90),
    }
    if W is not None:
        # Controls: flip (A - B) and turn (c_t * W + B)
        AmB = A - B
        Aw = c_t * W
        AwpB = Aw + B
        nW = float(np.linalg.norm(W))
        nAw = float(np.linalg.norm(Aw))
        out["rho_flip"] = float(np.linalg.norm(AmB)) / (nA + nB)
        out["norm_flip"] = float(np.linalg.norm(AmB))
        out["rho_turn"] = float(np.linalg.norm(AwpB)) / (nAw + nB)
        out["norm_turn"] = float(np.linalg.norm(AwpB))
        out["proj2_W"] = float(np.dot(W, fhat) ** 2) / (nW * nW) if nW > 0.0 else float("nan")
    return out


def geometry_metrics_window(
    T_arr: np.ndarray, N_arr: np.ndarray, alpha: float, fhat_arr: np.ndarray,
    W_arr: np.ndarray | None = None
) -> Dict[str, float]:
    """Stacked-vector window geometry metrics (stacking signed vectors before norms/inner products)."""
    c_t = math.sqrt(1.0 - alpha * alpha)
    A = c_t * T_arr
    B = alpha * N_arr
    ApB = A + B
    M = T_arr.shape[0]
    norm_scale = 1.0 / math.sqrt(M)

    # Stacked norms (RMS = ||stack|| / sqrt(M))
    nT = float(np.linalg.norm(T_arr)) * norm_scale
    nN = float(np.linalg.norm(N_arr)) * norm_scale
    nA = float(np.linalg.norm(A)) * norm_scale
    nB = float(np.linalg.norm(B)) * norm_scale
    nApB = float(np.linalg.norm(ApB)) * norm_scale
    rho = nApB / (nA + nB)

    uA = A.ravel() / float(np.linalg.norm(A))
    uB = B.ravel() / float(np.linalg.norm(B))
    angle_deg = float(math.degrees(2.0 * math.atan2(float(np.linalg.norm(uA - uB)), float(np.linalg.norm(uA + uB)))))
    dev_180_deg = float(math.degrees(2.0 * math.atan2(float(np.linalg.norm(uA + uB)), float(np.linalg.norm(uA - uB)))))

    term_mag = (nA - nB) ** 2
    term_ang = nA * nB * float(np.dot(uA + uB, uA + uB))
    lhs = nApB ** 2
    decomp_rel = abs(lhs - (term_mag + term_ang)) / max(lhs, 1e-300)

    # Singular values of stacked [T_stack, N_stack] (4M x 2) / sqrt(M)
    sv = np.linalg.svd(np.column_stack([T_arr.ravel(), N_arr.ravel()]) * norm_scale, compute_uv=False)
    s1, s2 = float(sv[0]), float(sv[1])

    # Stacked projection energy onto instantaneous fhat_k
    p2_T = float(np.sum(np.sum(T_arr * fhat_arr, axis=1) ** 2) / np.sum(T_arr ** 2))
    p2_N = float(np.sum(np.sum(N_arr * fhat_arr, axis=1) ** 2) / np.sum(N_arr ** 2))
    p2_ApB = float(np.sum(np.sum(ApB * fhat_arr, axis=1) ** 2) / np.sum(ApB ** 2))

    out = {
        "norm_T": nT, "norm_N": nN, "norm_A": nA, "norm_B": nB, "norm_ApB": nApB,
        "rho": rho, "angle_AB_deg": angle_deg, "dev_from_180_deg": dev_180_deg,
        "term_mag": term_mag, "term_ang": term_ang,
        "share_mag": term_mag / lhs, "share_ang": term_ang / lhs, "decomp_rel_err": decomp_rel,
        "sigma1_TN": s1, "sigma2_TN": s2, "sigma_ratio_TN": s1 / s2 if s2 > 0.0 else float("inf"),
        "proj2_T": p2_T, "proj2_N": p2_N, "proj2_ApB": p2_ApB,
        "near_cancel_0p02": float(rho <= 0.02),
        "phase_dom_0p90": float(p2_T >= 0.90 and p2_N >= 0.90),
    }
    if W_arr is not None:
        AmB = A - B
        Aw = c_t * W_arr
        AwpB = Aw + B
        nAw = float(np.linalg.norm(Aw)) * norm_scale
        out["rho_flip"] = (float(np.linalg.norm(AmB)) * norm_scale) / (nA + nB)
        out["norm_flip"] = float(np.linalg.norm(AmB)) * norm_scale
        out["rho_turn"] = (float(np.linalg.norm(AwpB)) * norm_scale) / (nAw + nB)
        out["norm_turn"] = float(np.linalg.norm(AwpB)) * norm_scale
        out["proj2_W"] = float(np.sum(np.sum(W_arr * fhat_arr, axis=1) ** 2) / np.sum(W_arr ** 2))
    return out


def compute_barycenter_on_grid(lib: ctypes.CDLL) -> Tuple[np.ndarray, np.ndarray]:
    """Compute exact binary barycenter (bcx, bcy, bcvx, bcvy) on 21 edges and 5,120 dense right endpoints."""
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    q15_20 = a15[220 * 65 : 241 * 65 : 65, :, :, 0]  # (21, 3, 4)
    bc_edges = 0.5 * (q15_20[:, 0, :] + q15_20[:, 1, :])  # (21, 4)

    nbytes = lib.get_cells_nbytes_s19()
    buf = ctypes.create_string_buffer(nbytes)
    p64 = ctypes.POINTER(ctypes.c_double)
    bg = np.zeros(12, dtype=np.float64)
    bc_dense = np.zeros((20, 256, 4), dtype=np.float64)
    for s in range(20):
        raw = (S15_CACHE / f"{1720 + s}.cells").read_bytes()
        ctypes.memmove(buf, raw, nbytes)
        for j in range(1, 257):
            if j < 256:
                lib.probe_ep_double_s19(buf, j, 0.0, 256, bg.ctypes.data_as(p64))
                bc_dense[s, j - 1, :] = 0.5 * (bg[0:4] + bg[4:8])
            else:
                bc_dense[s, j - 1, :] = bc_edges[s + 1]
    return bc_edges, bc_dense.reshape(-1, 4)


def find_secondary_troughs(ts: np.ndarray, gs: np.ndarray, k_global: int, min_sep_seg: float = 0.02) -> List[Tuple[float, float]]:
    """Find interior local minima separated from k_global by >= min_sep_seg, sorted by depth."""
    loc = []
    for k in range(1, len(gs) - 1):
        if gs[k] <= gs[k - 1] and gs[k] <= gs[k + 1] and (gs[k] < gs[k - 1] or gs[k] < gs[k + 1]):
            if abs(ts[k] - ts[k_global]) >= min_sep_seg:
                loc.append((float(gs[k]), float(ts[k])))
    loc.sort()
    # Keep distinct troughs separated from each other by >= min_sep_seg
    picked: List[Tuple[float, float]] = []
    for gval, tval in loc:
        if all(abs(tval - pt) >= min_sep_seg for _, pt in picked):
            picked.append((gval, tval))
        if len(picked) >= 2:
            break
    return picked


def mode_analyze(lib: ctypes.CDLL) -> None:
    print(f"[{perth_now_iso()}] Stage 19 Part B full analysis start")
    _, centers, v_planned, v_realized = load_shared_inputs()
    bc_edges, bc_dense = compute_barycenter_on_grid(lib)

    # Load all 16 saved variational archives
    runs: Dict[Tuple[str, int, int], Dict[str, np.ndarray]] = {}
    for model_name, _ in MODELS:
        for cid, seed, src in CENTER_META:
            for n_steps in (96000, 128000):
                d = np.load(OUT_STATES / f"{model_name}_{seed}_{src}_{n_steps}.npz")
                runs[(model_name, cid, n_steps)] = {k: d[k] for k in d.files}

    # Verify common safety checks on all 16 runs using Stage 18's compiled evaluator
    s18_so = SCRATCH_DIR / "librk8_s18_replay.so"
    if not s18_so.exists():
        import run_s19_a as ra
        s18_so = ra.compile_s18_rk8()
    lib18 = ctypes.CDLL(str(s18_so))
    p64 = ctypes.POINTER(ctypes.c_double); pi32 = ctypes.POINTER(ctypes.c_int32)
    lib18.eval_dense_obs_s18.argtypes = [
        ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        p64, p64, p64, ctypes.c_double, ctypes.c_double,
        p64, p64, p64, p64, p64, p64, pi32,
    ]
    lib18.eval_dense_obs_s18.restype = ctypes.c_int
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    q15_20 = np.ascontiguousarray(a15[220 * 65 : 241 * 65 : 65, :, :, 0].reshape(-1, 12), dtype=np.float64)

    common_viol_total = 0
    for (mname, cid, n_steps), r in runs.items():
        y0 = np.ascontiguousarray(r["y_edges"][0], dtype=np.float64)
        yd = np.ascontiguousarray(r["y_dense"].reshape(-1, 4), dtype=np.float64)
        ns = 20 * 256 + 1
        tc = np.zeros(ns); tp = np.zeros(ns); ec = np.zeros(ns); ac = np.zeros(ns); ep = np.zeros(ns); ap = np.zeros(ns)
        fl = np.zeros(ns, dtype=np.int32)
        dw10_chk = 0.0 if mname == "Y" else -1.0
        rc = lib18.eval_dense_obs_s18(
            str(S15_CACHE).encode("utf-8"), 1720, 20, 256,
            q15_20.ctypes.data_as(p64), y0.ctypes.data_as(p64), yd.ctypes.data_as(p64),
            dw10_chk, -1.0,
            tc.ctypes.data_as(p64), tp.ctypes.data_as(p64), ec.ctypes.data_as(p64),
            ac.ctypes.data_as(p64), ep.ctypes.data_as(p64), ap.ctypes.data_as(p64), fl.ctypes.data_as(pi32),
        )
        assert rc == 0
        common_viol_total += int(np.count_nonzero(fl))
    print(f"Common safety checks across all 16 variational runs ({16 * 5121} samples): violations = {common_viol_total}")

    # ========================================================================
    # 1. Variational Quality, Symplecticity, Condition Number & Grid Convergence
    # ========================================================================
    qual_rows: List[Dict[str, Any]] = []
    for mname, _ in MODELS:
        for cid, seed, src in CENTER_META:
            v0 = v_planned[cid]
            r96 = runs[(mname, cid, 96000)]
            r128 = runs[(mname, cid, 128000)]
            for ep_name, idx_type in [("1730", "edge10"), ("1740", "edge20"), ("late_1735_1740", "late"), ("rms5120", "full")]:
                def get_mx(r: Dict[str, np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
                    if idx_type == "edge10":
                        return r["M_edges"][10:11], r["xi_edges"][10:11]
                    if idx_type == "edge20":
                        return r["M_edges"][20:21], r["xi_edges"][20:21]
                    if idx_type == "late":
                        return r["M_dense"][15:20].reshape(-1, 4, 4), r["xi_dense"][15:20].reshape(-1, 4)
                    return r["M_dense"].reshape(-1, 4, 4), r["xi_dense"].reshape(-1, 4)

                M96, x96 = get_mx(r96)
                M128, x128 = get_mx(r128)
                n96 = float(np.linalg.norm(x96))
                n128 = float(np.linalg.norm(x128))
                grid_abs = float(np.linalg.norm(x96 - x128)) / math.sqrt(len(x128))
                grid_rel = float(np.linalg.norm(x96 - x128)) / n128 if n128 > 0 else float("nan")

                for n_s, M_arr, x_arr in [(96000, M96, x96), (128000, M128, x128)]:
                    Mv = np.einsum("ijk,k->ij", M_arr, v0)
                    col_abs = float(np.linalg.norm(x_arr - Mv)) / math.sqrt(len(x_arr))
                    col_rel = float(np.linalg.norm(x_arr - Mv)) / float(np.linalg.norm(x_arr))
                    symp_max = float(np.max([np.linalg.norm(M_arr[k].T @ J_SYMP @ M_arr[k] - J_SYMP) for k in range(len(M_arr))]))
                    cond_max = float(np.max([np.linalg.cond(M_arr[k]) for k in range(len(M_arr))]))
                    G_val = float(np.linalg.norm(x_arr)) / math.sqrt(len(x_arr))
                    qual_rows.append({
                        "model": mname, "center": cid, "seed": seed, "source": src,
                        "n": n_s, "epoch": ep_name,
                        "G_xi": G_val,
                        "symp_defect_max": symp_max, "cond_M_max": cond_max,
                        "col_vs_Mv_abs": col_abs, "col_vs_Mv_rel": col_rel,
                        "grid_96k_vs_128k_abs": grid_abs, "grid_96k_vs_128k_rel": grid_rel,
                        "pass_grid_0p10": (grid_rel <= 0.10),
                        "pass_col_0p01": (col_rel <= 0.01),
                        "qualified": (grid_rel <= 0.10 and col_rel <= 0.01 and G_val > 1e-12),
                    })
    write_csv(OUT_DATA / "b_variational_quality.csv", qual_rows)

    # ========================================================================
    # 2. B1: Trough Cadence Convergence (64, 256, 1280, 6400) & 1730/1740 Decomposition
    # ========================================================================
    trough_rows: List[Dict[str, Any]] = []
    trough_gate_cache: Dict[Tuple[int, int], Dict[str, Any]] = {}
    for cid, src in [(2, "C"), (3, "N")]:
        for n_steps in (96000, 128000):
            r = runs[("Y", cid, n_steps)]
            # Closed [1729, 1731] at 6400/seg: edge 1729 (idx 9) + 2*6400 = 12801 points
            xi_w = np.vstack([r["xi_edges"][9:10], r["xi_fine"].reshape(-1, 4)])
            M_w = np.vstack([r["M_edges"][9:10], r["M_fine"].reshape(-1, 4, 4)])
            v0 = v_planned[cid]
            Mv_w = np.einsum("ijk,k->ij", M_w, v0)
            Mv_r8 = np.einsum("ijk,k->ij", M_w, v_realized[(cid, 8)][0])
            Mv_r7 = np.einsum("ijk,k->ij", M_w, v_realized[(cid, 7)][0])

            t_6400 = 1729.0 + np.arange(12801, dtype=np.float64) / 6400.0
            G_xi = np.linalg.norm(xi_w, axis=1)
            G_r8 = np.linalg.norm(Mv_r8, axis=1)
            G_r7 = np.linalg.norm(Mv_r7, axis=1)
            abs_col_err = np.linalg.norm(xi_w - Mv_w, axis=1)

            for cad, stride in [(64, 100), (256, 25), (1280, 5), (6400, 1)]:
                sl = slice(0, 12801, stride)
                ts = t_6400[sl]; gs = G_xi[sl]; g8 = G_r8[sl]; g7 = G_r7[sl]; ce = abs_col_err[sl]
                kmin = int(np.argmin(gs))
                cens = "left_endpoint_1729" if kmin == 0 else ("right_endpoint_1731" if kmin == len(gs) - 1 else "interior_uncensored")
                sec = find_secondary_troughs(ts, gs, kmin, min_sep_seg=0.02)
                row = {
                    "model": "Y", "center": cid, "source": src, "n": n_steps,
                    "cadence_per_seg": cad, "n_points_closed": len(gs),
                    "k_min": kmin, "t_min": float(ts[kmin]), "G_min_xi": float(gs[kmin]),
                    "G_at_min_Mv_real8": float(g8[kmin]), "G_at_min_Mv_real7": float(g7[kmin]),
                    "col_vs_Mv_abs_at_min": float(ce[kmin]),
                    "t_prev": float(ts[kmin - 1]) if kmin > 0 else float("nan"),
                    "G_prev": float(gs[kmin - 1]) if kmin > 0 else float("nan"),
                    "t_next": float(ts[kmin + 1]) if kmin < len(gs) - 1 else float("nan"),
                    "G_next": float(gs[kmin + 1]) if kmin < len(gs) - 1 else float("nan"),
                    "sec1_t": sec[0][1] if len(sec) >= 1 else float("nan"),
                    "sec1_G": sec[0][0] if len(sec) >= 1 else float("nan"),
                    "sec2_t": sec[1][1] if len(sec) >= 2 else float("nan"),
                    "sec2_G": sec[1][0] if len(sec) >= 2 else float("nan"),
                    "censoring": cens,
                }
                trough_rows.append(row)
                if cad == 6400:
                    trough_gate_cache[(cid, n_steps)] = row

    # Evaluate 6400-pt trough gates between 96k and 128k
    trough_gates = []
    for cid, src in [(2, "C"), (3, "N")]:
        a = trough_gate_cache[(cid, 96000)]
        b = trough_gate_cache[(cid, 128000)]
        dt_min = abs(a["t_min"] - b["t_min"])
        rel_g = abs(a["G_min_xi"] - b["G_min_xi"]) / b["G_min_xi"]
        uncens = (a["censoring"] == "interior_uncensored" and b["censoring"] == "interior_uncensored")
        trough_gates.append({
            "center": cid, "source": src,
            "t_min_96k": a["t_min"], "t_min_128k": b["t_min"], "abs_dt_min": dt_min,
            "pass_dt_1over256": (dt_min <= 1.0 / 256.0),
            "G_min_96k": a["G_min_xi"], "G_min_128k": b["G_min_xi"], "rel_diff_G_min": rel_g,
            "pass_depth_0p10": (rel_g <= 0.10),
            "uncensored_both": uncens,
            "trough_qualified": (dt_min <= 1.0 / 256.0 and rel_g <= 0.10 and uncens),
        })
    write_csv(OUT_DATA / "b1_trough_cadences.csv", trough_rows)
    write_csv(OUT_DATA / "b1_trough_gates.csv", trough_gates)

    # B1 Decomposition at 1728..1734, 1740, rms5120: xi vs M*v_real8/7 vs Stage 18 finite offsets vs actual Delta
    decomp_rows: List[Dict[str, Any]] = []
    for n_steps in (96000, 128000):
        yC_e = runs[("Y", 2, n_steps)]["y_edges"]
        yN_e = runs[("Y", 3, n_steps)]["y_edges"]
        d_edges = (yC_e - yN_e) / SC[None, :]
        d0_norm = float(np.linalg.norm(d_edges[0]))
        d_dense = (runs[("Y", 2, n_steps)]["y_dense"].reshape(-1, 4) - runs[("Y", 3, n_steps)]["y_dense"].reshape(-1, 4)) / SC[None, :]

        for cid, src in [(2, "C"), (3, "N")]:
            r = runs[("Y", cid, n_steps)]
            vr8, h8 = v_realized[(cid, 8)]
            vr7, h7 = v_realized[(cid, 7)]
            # Load Stage 18 Neon finite-offset signed states
            ym8 = np.load(S18_NEON / "data" / "states" / f"N96_{src}_direct_8_-1_{n_steps}.npz")
            yp8 = np.load(S18_NEON / "data" / "states" / f"N96_{src}_direct_8_1_{n_steps}.npz")
            ym7 = np.load(S18_NEON / "data" / "states" / f"N96_{src}_direct_7_-1_{n_steps}.npz")
            yp7 = np.load(S18_NEON / "data" / "states" / f"N96_{src}_direct_7_1_{n_steps}.npz")

            for ep in [1728, 1729, 1730, 1731, 1732, 1733, 1734, 1740]:
                idx = ep - 1720
                M_e = r["M_edges"][idx]
                xi_e = r["xi_edges"][idx]
                R_vr8 = M_e @ vr8
                R_vr7 = M_e @ vr7
                R_fd8 = ((yp8["planet_edges"][idx] - ym8["planet_edges"][idx]) / SC) / h8
                R_fd7 = ((yp7["planet_edges"][idx] - ym7["planet_edges"][idx]) / SC) / h7
                R_act = d_edges[idx] / d0_norm
                decomp_rows.append({
                    "center": cid, "source": src, "n": n_steps, "epoch": str(ep),
                    "G_xi_planned": float(np.linalg.norm(xi_e)),
                    "G_M_vreal8": float(np.linalg.norm(R_vr8)),
                    "G_M_vreal7": float(np.linalg.norm(R_vr7)),
                    "G_fd_1e8": float(np.linalg.norm(R_fd8)),
                    "G_fd_1e7": float(np.linalg.norm(R_fd7)),
                    "G_actual_gap": float(np.linalg.norm(R_act)),
                    "abs_round_err_8": float(np.linalg.norm(R_vr8 - xi_e)),
                    "abs_round_err_7": float(np.linalg.norm(R_vr7 - xi_e)),
                    "abs_fd_nonlin_8": float(np.linalg.norm(R_fd8 - R_vr8)),
                    "abs_fd_nonlin_7": float(np.linalg.norm(R_fd7 - R_vr7)),
                    "E_xi_vs_actual": float(np.linalg.norm(xi_e - R_act) / np.linalg.norm(R_act)),
                })

            # Also rms5120
            Md = r["M_dense"].reshape(-1, 4, 4)
            xd = r["xi_dense"].reshape(-1, 4)
            R_vr8_d = np.einsum("ijk,k->ij", Md, vr8)
            R_vr7_d = np.einsum("ijk,k->ij", Md, vr7)
            R_fd8_d = ((yp8["planet_dense"].reshape(-1, 4) - ym8["planet_dense"].reshape(-1, 4)) / SC[None, :]) / h8
            R_fd7_d = ((yp7["planet_dense"].reshape(-1, 4) - ym7["planet_dense"].reshape(-1, 4)) / SC[None, :]) / h7
            R_act_d = d_dense / d0_norm
            sM = 1.0 / math.sqrt(len(xd))
            decomp_rows.append({
                "center": cid, "source": src, "n": n_steps, "epoch": "rms5120",
                "G_xi_planned": float(np.linalg.norm(xd)) * sM,
                "G_M_vreal8": float(np.linalg.norm(R_vr8_d)) * sM,
                "G_M_vreal7": float(np.linalg.norm(R_vr7_d)) * sM,
                "G_fd_1e8": float(np.linalg.norm(R_fd8_d)) * sM,
                "G_fd_1e7": float(np.linalg.norm(R_fd7_d)) * sM,
                "G_actual_gap": float(np.linalg.norm(R_act_d)) * sM,
                "abs_round_err_8": float(np.linalg.norm(R_vr8_d - xd)) * sM,
                "abs_round_err_7": float(np.linalg.norm(R_vr7_d - xd)) * sM,
                "abs_fd_nonlin_8": float(np.linalg.norm(R_fd8_d - R_vr8_d)) * sM,
                "abs_fd_nonlin_7": float(np.linalg.norm(R_fd7_d - R_vr7_d)) * sM,
                "E_xi_vs_actual": float(np.linalg.norm(xd - R_act_d) / np.linalg.norm(R_act_d)),
            })
    write_csv(OUT_DATA / "b1_1730_1740_decompose.csv", decomp_rows)

    # ========================================================================
    # 3. B2: Geometry, Phase-Flow Dominance, Timing (rho <= 0.02) & Pure Kepler Control
    # ========================================================================
    b2_summary_rows: List[Dict[str, Any]] = []
    b2_edge_rows: List[Dict[str, Any]] = []
    b2_timing_rows: List[Dict[str, Any]] = []

    for mname, _ in MODELS:
        for cid, seed, src in CENTER_META:
            cinfo = centers[cid]
            t_vec, n_vec, w_vec, alpha = cinfo["t"], cinfo["n"], cinfo["w"], cinfo["alpha"]
            c_t = math.sqrt(1.0 - alpha * alpha)
            for n_steps in (96000, 128000):
                r = runs[(mname, cid, n_steps)]
                ye = r["y_edges"]; Me = r["M_edges"]
                yd = r["y_dense"].reshape(-1, 4); Md = r["M_dense"].reshape(-1, 4, 4)

                fh_e = compute_kepler_flow_unit(ye, bc_edges)
                fh_d = compute_kepler_flow_unit(yd, bc_dense)

                T_e = np.einsum("ijk,k->ij", Me, t_vec)
                N_e = np.einsum("ijk,k->ij", Me, n_vec)
                W_e = np.einsum("ijk,k->ij", Me, w_vec)
                T_d = np.einsum("ijk,k->ij", Md, t_vec)
                N_d = np.einsum("ijk,k->ij", Md, n_vec)
                W_d = np.einsum("ijk,k->ij", Md, w_vec)

                # All 21 edges
                for k in range(21):
                    gm = geometry_metrics_point(T_e[k], N_e[k], alpha, fh_e[k], W_e[k])
                    b2_edge_rows.append({
                        "model": mname, "center": cid, "seed": seed, "source": src,
                        "n": n_steps, "edge": 1720 + k, **gm,
                    })

                # Primary epochs: 1740, 1730, late (1735, 1740], full 5120
                gm_1740 = geometry_metrics_point(T_e[20], N_e[20], alpha, fh_e[20], W_e[20])
                gm_1730 = geometry_metrics_point(T_e[10], N_e[10], alpha, fh_e[10], W_e[10])
                gm_late = geometry_metrics_window(T_d[15 * 256 : 20 * 256], N_d[15 * 256 : 20 * 256], alpha, fh_d[15 * 256 : 20 * 256], W_d[15 * 256 : 20 * 256])
                gm_full = geometry_metrics_window(T_d, N_d, alpha, fh_d, W_d)
                for ep_lbl, gm in [("1740", gm_1740), ("1730", gm_1730), ("late_1735_1740", gm_late), ("full_5120", gm_full)]:
                    b2_summary_rows.append({
                        "model": mname, "center": cid, "seed": seed, "source": src,
                        "n": n_steps, "epoch": ep_lbl, **gm,
                    })

                # Timing of rho <= 0.02 on dense 256/seg (5,120 right endpoints) AND 21 edges
                for cad_lbl, Ta, Na, ts in [
                    ("dense_256", T_d, N_d, 1720.0 + np.arange(1, 5121, dtype=np.float64) / 256.0),
                    ("edges_1", T_e, N_e, 1720.0 + np.arange(21, dtype=np.float64)),
                ]:
                    Aa = c_t * Ta; Ba = alpha * Na
                    rho_ts = np.linalg.norm(Aa + Ba, axis=1) / (np.linalg.norm(Aa, axis=1) + np.linalg.norm(Ba, axis=1))
                    mask = (rho_ts <= 0.02)
                    idxs = np.flatnonzero(mask)
                    first_t = float(ts[idxs[0]]) if len(idxs) > 0 else float("nan")
                    # Longest consecutive run + all exits and re-entries
                    max_run = 0; cur = 0
                    exits = []; reentries = []
                    in_zone = False
                    for i, flag in enumerate(mask):
                        if flag:
                            cur += 1
                            if cur > max_run:
                                max_run = cur
                            if not in_zone:
                                if len(exits) > 0:
                                    reentries.append(float(ts[i]))
                                in_zone = True
                        else:
                            cur = 0
                            if in_zone:
                                exits.append(float(ts[i]))
                                in_zone = False
                    dt_step = 1.0 / 256.0 if cad_lbl == "dense_256" else 1.0
                    b2_timing_rows.append({
                        "model": mname, "center": cid, "seed": seed, "source": src,
                        "n": n_steps, "cadence": cad_lbl,
                        "n_samples_le_0p02": int(len(idxs)),
                        "frac_samples_le_0p02": float(len(idxs) / len(ts)),
                        "first_t_le_0p02": first_t,
                        "longest_run_samples": max_run,
                        "longest_run_segs": max_run * dt_step,
                        "n_exits": len(exits), "n_reentries": len(reentries),
                        "exits_t": ";".join(f"{x:.5f}" for x in exits[:20]),
                        "reentries_t": ";".join(f"{x:.5f}" for x in reentries[:20]),
                    })

    # Analytic pure 2-body Kepler control at identical relative starts & elapsed times
    star1720 = a15[220 * 65, :2, :, 0]
    cm1720 = star1720.mean(axis=0)
    dt_edges = np.arange(21, dtype=np.float64) * H_SEG
    dt_dense = (np.arange(1, 5121, dtype=np.float64) / 256.0) * H_SEG
    zero_bc_e = np.zeros((21, 4), dtype=np.float64)
    zero_bc_d = np.zeros((5120, 4), dtype=np.float64)
    b2_kep_rows: List[Dict[str, Any]] = []
    for cid, seed, src in CENTER_META:
        cinfo = centers[cid]
        q0 = cinfo["y0"] - cm1720
        t_vec, n_vec, w_vec, alpha = cinfo["t"], cinfo["n"], cinfo["w"], cinfo["alpha"]
        ye_k, Me_k = kepler_2body_stm_analytic(q0, dt_edges)
        yd_k, Md_k = kepler_2body_stm_analytic(q0, dt_dense)
        fh_ek = compute_kepler_flow_unit(ye_k, zero_bc_e)
        fh_dk = compute_kepler_flow_unit(yd_k, zero_bc_d)
        Te_k = np.einsum("ijk,k->ij", Me_k, t_vec)
        Ne_k = np.einsum("ijk,k->ij", Me_k, n_vec)
        We_k = np.einsum("ijk,k->ij", Me_k, w_vec)
        Td_k = np.einsum("ijk,k->ij", Md_k, t_vec)
        Nd_k = np.einsum("ijk,k->ij", Md_k, n_vec)
        Wd_k = np.einsum("ijk,k->ij", Md_k, w_vec)
        for ep_lbl, gm in [
            ("1740", geometry_metrics_point(Te_k[20], Ne_k[20], alpha, fh_ek[20], We_k[20])),
            ("1730", geometry_metrics_point(Te_k[10], Ne_k[10], alpha, fh_ek[10], We_k[10])),
            ("late_1735_1740", geometry_metrics_window(Td_k[15 * 256 : 20 * 256], Nd_k[15 * 256 : 20 * 256], alpha, fh_dk[15 * 256 : 20 * 256], Wd_k[15 * 256 : 20 * 256])),
            ("full_5120", geometry_metrics_window(Td_k, Nd_k, alpha, fh_dk, Wd_k)),
        ]:
            b2_kep_rows.append({"model": "Kepler_analytic", "center": cid, "seed": seed, "source": src, "epoch": ep_lbl, **gm})

    write_csv(OUT_DATA / "b2_geometry_summary.csv", b2_summary_rows)
    write_csv(OUT_DATA / "b2_geometry_edges.csv", b2_edge_rows)
    write_csv(OUT_DATA / "b2_timing_rho002.csv", b2_timing_rows)
    write_csv(OUT_DATA / "b2_kepler_control.csv", b2_kep_rows)

    # ========================================================================
    # 4. B3: Time-Split Fit (1720,1725] -> (1735,1740] & Paired Y vs Y-10 Controls
    # ========================================================================
    b3_fit_rows: List[Dict[str, Any]] = []
    c_star_cache: Dict[Tuple[str, int, int], float] = {}

    # First pass: compute c* on (1720, 1725] (1,280 right endpoints: s = 0..4) for every (model, center, n)
    for mname, _ in MODELS:
        for cid, seed, src in CENTER_META:
            cinfo = centers[cid]
            t_vec, n_vec = cinfo["t"], cinfo["n"]
            for n_steps in (96000, 128000):
                Md = runs[(mname, cid, n_steps)]["M_dense"].reshape(-1, 4, 4)
                Te = np.einsum("ijk,k->ij", Md[: 5 * 256], t_vec)
                Ne = np.einsum("ijk,k->ij", Md[: 5 * 256], n_vec)
                c_star = -float(np.sum(Te * Ne) / np.sum(Ne * Ne))
                c_star_cache[(mname, cid, n_steps)] = c_star

    for mname, _ in MODELS:
        for cid, seed, src in CENTER_META:
            cinfo = centers[cid]
            t_vec, n_vec, w_vec, alpha = cinfo["t"], cinfo["n"], cinfo["w"], cinfo["alpha"]
            c0 = alpha / math.sqrt(1.0 - alpha * alpha)
            c_t = math.sqrt(1.0 - alpha * alpha)
            for n_steps in (96000, 128000):
                Md = runs[(mname, cid, n_steps)]["M_dense"].reshape(-1, 4, 4)
                M_late = Md[15 * 256 : 20 * 256]  # 1,280 right endpoints in (1735, 1740]
                Tl = np.einsum("ijk,k->ij", M_late, t_vec)
                Nl = np.einsum("ijk,k->ij", M_late, n_vec)
                Wl = np.einsum("ijk,k->ij", M_late, w_vec)
                c_star = c_star_cache[(mname, cid, n_steps)]
                c_star_Y = c_star_cache[("Y", cid, n_steps)]
                c_late_opt = -float(np.sum(Tl * Nl) / np.sum(Nl * Nl))

                def rms_unnorm(c_val: float) -> float:
                    return float(math.sqrt(np.mean(np.sum((Tl + c_val * Nl) ** 2, axis=1))))

                r_cstar = rms_unnorm(c_star)
                r_c0 = rms_unnorm(c0)
                r_0 = rms_unnorm(0.0)
                r_negc0 = rms_unnorm(-c0)
                r_opt = rms_unnorm(c_late_opt)
                r_cY = rms_unnorm(c_star_Y)

                # Separate equal-length unit-norm controls on late window (1735, 1740]
                sL = 1.0 / math.sqrt(len(Tl))
                eq_direct = float(np.linalg.norm(c_t * Tl + alpha * Nl)) * sL
                eq_flip = float(np.linalg.norm(c_t * Tl - alpha * Nl)) * sL
                eq_turn = float(np.linalg.norm(c_t * Wl + alpha * Nl)) * sL
                eq_flat = float(np.linalg.norm(Tl)) * sL
                eq_turn0 = float(np.linalg.norm(Wl)) * sL

                b3_fit_rows.append({
                    "model": mname, "center": cid, "seed": seed, "source": src, "n": n_steps,
                    "c0": c0, "c_star_early": c_star, "c_late_opt": c_late_opt,
                    "c_star_over_c0": c_star / c0,
                    "c_late_opt_over_c0": c_late_opt / c0,
                    "rms_late_cstar": r_cstar, "rms_late_c0": r_c0,
                    "rms_late_0": r_0, "rms_late_negc0": r_negc0,
                    "rms_late_opt_lowerbound": r_opt,
                    "rms_late_Y_weight": r_cY,
                    "ratio_cstar_over_0": r_cstar / r_0,
                    "ratio_c0_over_0": r_c0 / r_0,
                    "ratio_opt_over_0": r_opt / r_0,
                    "ratio_Yweight_over_0": r_cY / r_0,
                    "pass_transfer_0p05": (r_cstar / r_0 <= 0.05),
                    "eqlen_late_direct": eq_direct, "eqlen_late_flip": eq_flip,
                    "eqlen_late_turn": eq_turn, "eqlen_late_flat": eq_flat, "eqlen_late_turn0": eq_turn0,
                })
    write_csv(OUT_DATA / "b3_timesplit_fit.csv", b3_fit_rows)

    # Paired Y vs Y-10 comparison (same center & grid, separating base-orbit displacement from tangent-map change)
    b2_map = {(r["model"], r["center"], r["n"], r["epoch"]): r for r in b2_summary_rows}
    b3_map = {(r["model"], r["center"], r["n"]): r for r in b3_fit_rows}
    paired_rows: List[Dict[str, Any]] = []
    for cid, seed, src in CENTER_META:
        t_vec, n_vec = centers[cid]["t"], centers[cid]["n"]
        for n_steps in (96000, 128000):
            rY = runs[("Y", cid, n_steps)]
            r10 = runs[("Yminus10", cid, n_steps)]
            # Base-orbit displacement at 1740 and full-window RMS
            dy_1740 = float(np.linalg.norm((r10["y_edges"][-1] - rY["y_edges"][-1]) / SC))
            dy_rms = float(math.sqrt(np.mean(np.sum(((r10["y_dense"] - rY["y_dense"]).reshape(-1, 4) / SC[None, :]) ** 2, axis=1))))
            # Tangent-map difference at 1740 and late window
            dM_1740_rel = float(np.linalg.norm(r10["M_edges"][-1] - rY["M_edges"][-1]) / np.linalg.norm(rY["M_edges"][-1]))
            TY_1740 = rY["M_edges"][-1] @ t_vec; T10_1740 = r10["M_edges"][-1] @ t_vec
            NY_1740 = rY["M_edges"][-1] @ n_vec; N10_1740 = r10["M_edges"][-1] @ n_vec
            dT_1740_rel = float(np.linalg.norm(T10_1740 - TY_1740) / np.linalg.norm(TY_1740))
            dN_1740_rel = float(np.linalg.norm(N10_1740 - NY_1740) / np.linalg.norm(NY_1740))

            gY = b2_map[("Y", cid, n_steps, "1740")]
            g10 = b2_map[("Yminus10", cid, n_steps, "1740")]
            fY = b3_map[("Y", cid, n_steps)]
            f10 = b3_map[("Yminus10", cid, n_steps)]
            paired_rows.append({
                "center": cid, "seed": seed, "source": src, "n": n_steps,
                "base_disp_norm_1740": dy_1740, "base_disp_norm_rms5120": dy_rms,
                "dM_rel_1740": dM_1740_rel, "dT_rel_1740": dT_1740_rel, "dN_rel_1740": dN_1740_rel,
                "rho_Y_1740": gY["rho"], "rho_Y10_1740": g10["rho"],
                "rho_Y10_over_Y": g10["rho"] / gY["rho"],
                "G_direct_Y_1740": gY["norm_ApB"], "G_direct_Y10_1740": g10["norm_ApB"],
                "G_direct_Y10_over_Y": g10["norm_ApB"] / gY["norm_ApB"],
                "proj2_T_Y10_1740": g10["proj2_T"], "proj2_N_Y10_1740": g10["proj2_N"],
                "cstar_Y": fY["c_star_early"], "cstar_Y10": f10["c_star_early"],
                "cstar_Y10_over_Y": f10["c_star_early"] / fY["c_star_early"],
                "late_ratio_cstar_Y": fY["ratio_cstar_over_0"],
                "late_ratio_cstar_Y10": f10["ratio_cstar_over_0"],
                "late_ratio_Yweight_on_Y10": f10["ratio_Yweight_over_0"],
            })
    write_csv(OUT_DATA / "b3_y_vs_y10_paired.csv", paired_rows)

    # Master summary JSON
    summary = {
        "timestamp_perth": perth_now_iso(),
        "total_runs": 16,
        "common_safety_violations": common_viol_total,
        "qualified_1740_of_16": sum(1 for r in qual_rows if r["epoch"] == "1740" and r["qualified"]),
        "qualified_late_of_16": sum(1 for r in qual_rows if r["epoch"] == "late_1735_1740" and r["qualified"]),
        "max_symp_defect_1740": max(r["symp_defect_max"] for r in qual_rows if r["epoch"] == "1740"),
        "max_col_vs_Mv_rel_1740": max(r["col_vs_Mv_rel"] for r in qual_rows if r["epoch"] == "1740"),
        "trough_gates": trough_gates,
        "Y_1740_rho_range": [
            min(r["rho"] for r in b2_summary_rows if r["model"] == "Y" and r["epoch"] == "1740"),
            max(r["rho"] for r in b2_summary_rows if r["model"] == "Y" and r["epoch"] == "1740"),
        ],
        "Y10_1740_rho_range": [
            min(r["rho"] for r in b2_summary_rows if r["model"] == "Yminus10" and r["epoch"] == "1740"),
            max(r["rho"] for r in b2_summary_rows if r["model"] == "Yminus10" and r["epoch"] == "1740"),
        ],
        "Y_1740_proj2_min": min(min(r["proj2_T"], r["proj2_N"]) for r in b2_summary_rows if r["model"] == "Y" and r["epoch"] == "1740"),
        "Y10_1740_proj2_min": min(min(r["proj2_T"], r["proj2_N"]) for r in b2_summary_rows if r["model"] == "Yminus10" and r["epoch"] == "1740"),
        "Y_transfer_ratio_range": [
            min(r["ratio_cstar_over_0"] for r in b3_fit_rows if r["model"] == "Y"),
            max(r["ratio_cstar_over_0"] for r in b3_fit_rows if r["model"] == "Y"),
        ],
        "Y10_transfer_ratio_range": [
            min(r["ratio_cstar_over_0"] for r in b3_fit_rows if r["model"] == "Yminus10"),
            max(r["ratio_cstar_over_0"] for r in b3_fit_rows if r["model"] == "Yminus10"),
        ],
        "Yweight_on_Y10_ratio_range": [
            min(r["ratio_Yweight_over_0"] for r in b3_fit_rows if r["model"] == "Yminus10"),
            max(r["ratio_Yweight_over_0"] for r in b3_fit_rows if r["model"] == "Yminus10"),
        ],
    }
    with open(OUT_DATA / "b_analysis_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print("Part B analysis summary:", json.dumps(summary, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["preflight", "run_96k", "run_128k", "analyze"], required=True)
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    so_path = compile_var_lib()
    lib = load_var_lib(so_path)
    if args.mode == "preflight":
        mode_preflight(lib)
    elif args.mode == "run_96k":
        mode_run_wave(so_path, 96000, args.workers)
    elif args.mode == "run_128k":
        mode_run_wave(so_path, 128000, args.workers)
    elif args.mode == "analyze":
        mode_analyze(lib)


if __name__ == "__main__":
    main()
