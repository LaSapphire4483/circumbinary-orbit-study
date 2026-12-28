#!/usr/bin/env python3
"""
Round 05 Stage 15 Part A (Neon Independent Verification & Stage 14 Errata)

Modes:
  check   : Verify Stage 14 Codex/Neon/Cross-review manifests, Stage 12 shared MANIFEST,
            and all 200 cached .cells blocks.
  a1      : Independently read ALL 16 Stage 14 raw trajectories (8 Codex + 8 Neon) at
            1, 32 (even), 32 (odd), and 64 samples/segment for BOTH canonical momentum
            and physical velocity (with exact applied momentum derivatives), using official
            anchors.bin high words at integer boundaries and ep_double at interior points.
            Never mixes unwrapped histories across cadences; checks zero winding discrepancy
            at shared integer boundaries, all returns/re-exits/durations/margins, the
            1422.765625 one-sample discrepancy, odd-32 shifts, and Y/D dense peaks.
            After independent computation, cross-checks sampling.csv & cadence-offset.csv.
  a2      : Recompute max |theta_phys - theta_can| over all boundaries 1300..1500 and
            its exact edge index directly from raw Stage 14 states for all 8 Neon paths,
            recompute X cross-grid gap at 1423 vs max through 1423, Y boundary margin,
            and boundary vs dense peaks; cross-check report-check.csv.
  all     : Run check, a1, a2 in sequence.
"""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE15_DIR = REPO_ROOT / "round-05" / "stage-15" / "neon"
DATA_DIR = STAGE15_DIR / "data"

S12_SHARED_DIR = REPO_ROOT / "round-05" / "stage-12" / "shared"
S14_CODEX_DIR = REPO_ROOT / "round-05" / "stage-14" / "codex"
S14_NEON_DIR = REPO_ROOT / "round-05" / "stage-14" / "neon"
S14_XREV_DIR = REPO_ROOT / "round-05" / "stage-14" / "cross-review"
S7_PRE_DIR = REPO_ROOT / "round-05" / "stage-7" / "neon" / "data" / "p2_states"
S8_POST_DIR = REPO_ROOT / "round-05" / "stage-8" / "neon" / "data" / "p2_states"

S14_NEON_C = S14_NEON_DIR / "src" / "factorial_rk8_s14b.c"
SCRATCH_DIR = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/"
    "46d08fae-8441-48b0-8f60-44cd57ef16d1/scratch/s15_a"
)
SCRATCH_SO = SCRATCH_DIR / "libeval_s15a.so"
DEFAULT_CACHE = Path("/tmp/s12_ephem_cache")

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
H_SEG = float.fromhex("0x1.efe62acfd4be6p+3")
SEG_1230 = 1230
SEG_1300 = 1300
N_SEGS = 200
SUB_N = 64

ARM_WEIGHTS = {
    "full":   (0.0,  0.0),
    "drop10": (-1.0, 0.0),
    "drop11": (0.0, -1.0),
    "both":   (-1.0, -1.0),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_lib() -> ctypes.CDLL:
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    if not SCRATCH_SO.exists():
        cmd = [
            "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
            "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra",
            "-shared", "-fPIC", str(S14_NEON_C), "-lm", "-o", str(SCRATCH_SO),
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
    lib.eval_harm_s14b_d.argtypes = [
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_harm_s14b_d.restype = None
    return lib


def load_common_history_and_anchors() -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Return pre-1300 history, official edge q64 (201,3,4), ref_med_rad, and edge-1300 offset_rad."""
    pre = np.load(S7_PRE_DIR / "pre1230_own_p09.npz")
    post = np.load(S8_POST_DIR / "p2_p09_L20_w11_1000_tol13.npz")
    pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    post_s, post_t = post["states"].astype(np.float64), post["time"].astype(np.float64)
    assert np.array_equal(pre_s[SEG_1230], post_s[0])
    hist_s = np.concatenate([pre_s[:SEG_1230], post_s[:71]], axis=0)  # 0..1300 inclusive (1301 points)
    hist_t = np.concatenate([pre_t[:SEG_1230], post_t[:71]], axis=0)
    assert len(hist_s) == 1301

    anchors = np.fromfile(S12_SHARED_DIR / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    assert anchors.shape == (13001, 3, 4, 2)
    q64_edges = anchors[::65, :, :, 0].copy()  # (201, 3, 4) for edges 1300..1500
    assert np.array_equal(q64_edges[0], hist_s[SEG_1300, :3, :])

    th_w, _, _ = outer_angle_wrapped(hist_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    ref_med = float(np.median(th_u[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))
    offset_1300_rad = float(th_u[SEG_1300] - ref_med)
    return hist_s, hist_t, q64_edges, ref_med, offset_1300_rad


def build_dense_background_64(cache_dir: Path, q64_edges: np.ndarray, lib: ctypes.CDLL) -> np.ndarray:
    """
    Build exact massive-body background states for all 12,801 grid points:
      index 0 -> edge 1300 (official anchors.bin high word q64_edges[0])
      index 64*s + j (j=1..63) -> interior s + j/64 via ep_double(grid, j-1, 1.0, 64, out)
      index 64*s + 64 -> edge 1300 + s + 1 (official anchors.bin high word q64_edges[s+1])
    """
    nbytes = lib.get_cells_nbytes()
    bg_all = np.empty((N_SEGS * SUB_N + 1, 3, 4), dtype=np.float64)
    bg_all[0] = q64_edges[0]
    out12 = (ctypes.c_double * 12)()
    for s in range(N_SEGS):
        buf = np.fromfile(cache_dir / f"{SEG_1300 + s}.cells", dtype=np.uint8)
        assert buf.size == nbytes
        base = s * SUB_N
        for j in range(1, SUB_N):
            # Step j-1, c=1.0 on N=64 evaluates exact polynomial at s + j/64
            lib.probe_ep_double(buf.ctypes.data, j - 1, 1.0, SUB_N, out12)
            bg_all[base + j] = np.frombuffer(out12, dtype=np.float64).reshape(3, 4)
        bg_all[base + SUB_N] = q64_edges[s + 1]
    return bg_all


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


def ramp_frac_at_seg_pos(seg_pos: float) -> float:
    """Removed fraction at continuous segment coordinate seg_pos >= 1300.0 (ramp 1300.45..1300.55)."""
    if seg_pos <= 1300.45:
        return 0.0
    if seg_pos >= 1300.55:
        return 1.0
    u = (seg_pos - 1300.45) / 0.10
    return 0.5 * (1.0 - math.cos(math.pi * u))


def apply_physical_velocity(
    bg_arr: np.ndarray, planet_arr: np.ndarray, seg_pos_arr: np.ndarray,
    dw10: float, dw11: float, lib: ctypes.CDLL
) -> np.ndarray:
    """Return full (M, 4, 4) state array with planet velocity = canonical p + applied dH_mod/dp."""
    n_pts = len(planet_arr)
    out = np.empty((n_pts, 4, 4), dtype=np.float64)
    out[:, :3, :] = bg_arr
    out[:, 3, :] = planet_arr
    if dw10 == 0.0 and dw11 == 0.0:
        return out
    hmod = ctypes.c_double(0.0)
    g = (ctypes.c_double * 4)()
    for idx in range(n_pts):
        frac = ramp_frac_at_seg_pos(float(seg_pos_arr[idx]))
        if frac == 0.0:
            continue
        st = out[idx]
        bc = 0.5 * (st[0] + st[1])
        qx, qy = float(st[3, 0] - bc[0]), float(st[3, 1] - bc[1])
        px, py = float(st[3, 2] - bc[2]), float(st[3, 3] - bc[3])
        dbx, dby = float(st[1, 0] - st[0, 0]), float(st[1, 1] - st[0, 1])
        a_b = math.hypot(dbx, dby)
        lam_b = math.atan2(dby, dbx)
        dvx, dvy = 0.0, 0.0
        if dw10 != 0.0:
            lib.eval_harm_s14b_d(qx, qy, px, py, a_b, lam_b, 10, float(dw10 * frac), ctypes.byref(hmod), None, None, g)
            dvx += float(g[2])
            dvy += float(g[3])
        if dw11 != 0.0:
            lib.eval_harm_s14b_d(qx, qy, px, py, a_b, lam_b, 11, float(dw11 * frac), ctypes.byref(hmod), None, None, g)
            dvx += float(g[2])
            dvy += float(g[3])
        out[idx, 3, 2] += dvx
        out[idx, 3, 3] += dvy
    return out


def unwrap_from_1300(th_w: np.ndarray, offset_1300_rad: float, start_idx_delta_rad: float = 0.0) -> np.ndarray:
    """Unwrap angle series starting at index 0 with exact edge-1300 offset (no mixing across cadences)."""
    inc = np.diff(th_w)
    th_u = np.concatenate([[offset_1300_rad + start_idx_delta_rad],
                           offset_1300_rad + start_idx_delta_rad + np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    return np.degrees(th_u)


def extract_crossing_events(seg_pos: np.ndarray, dth_deg: np.ndarray) -> Dict[str, object]:
    """Extract first exit, all entries (>180 deg) and returns (<=180 deg), durations, and peak."""
    above = np.abs(dth_deg) > 180.0
    hits = np.flatnonzero(above)
    pk_i = int(np.argmax(np.abs(dth_deg)))
    max_step = float(np.max(np.abs(np.diff(dth_deg)))) if len(dth_deg) > 1 else 0.0
    if len(hits) == 0:
        return {
            "crossed": False,
            "first": -1.0,
            "sign": 0,
            "entries": [],
            "returns": [],
            "n_returns": 0,
            "last_entry": -1.0,
            "return_durations_segs": [],
            "max_return_dur_segs": 0.0,
            "peak_abs_deg": float(abs(dth_deg[pk_i])),
            "peak_pos": float(seg_pos[pk_i]),
            "end_deg": float(dth_deg[-1]),
            "last_obs": float(seg_pos[-1]),
            "max_step_deg": max_step,
        }
    k0 = int(hits[0])
    cdir = 1 if dth_deg[k0] > 0.0 else -1
    entries = [float(seg_pos[k0])]
    returns: List[float] = []
    for idx in range(k0 + 1, len(above)):
        if (not above[idx]) and above[idx - 1]:
            returns.append(float(seg_pos[idx]))
        elif above[idx] and (not above[idx - 1]):
            entries.append(float(seg_pos[idx]))

    # Duration of each inside excursion = reexit - return (if re-exited)
    durs = []
    for r_idx, r_pos in enumerate(returns):
        if r_idx + 1 < len(entries):
            durs.append(round(entries[r_idx + 1] - r_pos, 10))
        else:
            durs.append(round(float(seg_pos[-1]) - r_pos, 10))
    return {
        "crossed": True,
        "first": float(seg_pos[k0]),
        "sign": cdir,
        "entries": entries,
        "returns": returns,
        "n_returns": len(returns),
        "last_entry": float(entries[-1]),
        "return_durations_segs": durs,
        "max_return_dur_segs": float(max(durs)) if durs else 0.0,
        "peak_abs_deg": float(abs(dth_deg[pk_i])),
        "peak_pos": float(seg_pos[pk_i]),
        "end_deg": float(dth_deg[-1]),
        "last_obs": float(seg_pos[-1]),
        "max_step_deg": max_step,
    }


def mode_check(cache_dir: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    checks = [
        ("s14_codex_manifest", S14_CODEX_DIR, "MANIFEST.sha256"),
        ("s14_xrev_manifest", S14_XREV_DIR, "MANIFEST.sha256"),
        ("s12_shared_manifest", S12_SHARED_DIR, "MANIFEST.sha256"),
    ]
    out = {}
    for key, cwd, fname in checks:
        subprocess.run(["sha256sum", "-c", "--quiet", fname], cwd=cwd, check=True)
        out[f"{key}_ok"] = True
        out[f"{key}_sha256"] = sha256_file(cwd / fname)
    subprocess.run(["sha256sum", "-c", "--quiet", "round-05/stage-14/neon/seal_final.txt"], cwd=REPO_ROOT, check=True)
    out["s14_neon_seal_final_ok"] = True
    out["s14_neon_seal_final_sha256"] = sha256_file(S14_NEON_DIR / "seal_final.txt")
    subprocess.run(["sha256sum", "-c", "--quiet", str(S12_SHARED_DIR / "cells.sha256")], cwd=cache_dir, check=True)
    out["s12_200_cells_ok"] = True
    out.update({
        "gcc_version": subprocess.run(["gcc", "--version"], capture_output=True, text=True, check=True).stdout.splitlines()[0],
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "pandas": pd.__version__,
    })
    (DATA_DIR / "a_archive_checks.json").write_text(json.dumps(out, indent=2) + "\n")
    print("[s15a:check] OK: Stage 14 Codex/Neon/Cross-review, Stage 12 shared MANIFEST, and 200 .cells verified!")


def mode_a1_and_a2(cache_dir: Path) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    lib = ensure_lib()
    hist_s, hist_t, q64_edges, ref_med, offset_1300_rad = load_common_history_and_anchors()
    bg64 = build_dense_background_64(cache_dir, q64_edges, lib)  # (12801, 3, 4)
    seg_pos_64 = SEG_1300 + np.arange(N_SEGS * SUB_N + 1, dtype=np.float64) / float(SUB_N)

    # Indices for each cadence (strictly independent unwrapping per cadence!)
    idx_1 = np.arange(0, N_SEGS * SUB_N + 1, SUB_N)        # 201 boundary points: 1300.0 .. 1500.0
    idx_32_even = np.arange(0, N_SEGS * SUB_N, 2)          # 6400 even points: 1300.0, 1300+2/64 .. 1499+62/64
    idx_32_odd = np.arange(1, N_SEGS * SUB_N, 2)           # 6400 odd points: 1300+1/64 .. 1499+63/64
    idx_64 = np.arange(0, N_SEGS * SUB_N + 1, 1)           # 12801 points: 1300.0 .. 1500.0

    # First evaluate all 16 paths independently
    cadence_rows = []
    edge_series: Dict[Tuple[str, int, str, str], np.ndarray] = {}  # (team, n, arm, chan) -> (201,) deg
    dense64_series: Dict[Tuple[str, int, str, str], np.ndarray] = {}
    errata_rows = []
    spot_1422_rows = []

    for team in ("C", "N"):
        for n_st in (96000, 128000):
            for arm in ("full", "drop10", "drop11", "both"):
                dw10, dw11 = ARM_WEIGHTS[arm]
                if team == "C":
                    z = np.load(S14_CODEX_DIR / "data" / f"{arm}_{n_st}.npz")
                    pe_edges = z["state"][:, :, 0].astype(np.float64)       # (201, 4)
                    pe_dense = z["dense"][:, :, :, 0].astype(np.float64)    # (200, 64, 4)
                else:
                    z = np.load(S14_NEON_DIR / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
                    pe_edges = z["planet_edges"].astype(np.float64)         # (201, 4)
                    pe_dense = z["planet_dense"].astype(np.float64)         # (200, 64, 4)

                assert pe_edges.shape == (201, 4) and pe_dense.shape == (200, 64, 4)
                assert np.array_equal(pe_edges[1:], pe_dense[:, -1, :])

                # Assemble full 12,801-point planet state array (1300.0 .. 1500.0)
                p64 = np.empty((N_SEGS * SUB_N + 1, 4), dtype=np.float64)
                p64[0] = pe_edges[0]
                p64[1:] = pe_dense.reshape(-1, 4)

                # Build canonical and physical full state arrays
                s_can_64 = np.empty((len(p64), 4, 4), dtype=np.float64)
                s_can_64[:, :3, :] = bg64
                s_can_64[:, 3, :] = p64
                s_phys_64 = apply_physical_velocity(bg64, p64, seg_pos_64, dw10, dw11, lib)

                for chan, s_arr_64 in (("canonical", s_can_64), ("velocity", s_phys_64)):
                    th_w_64, e_64, a_64 = outer_angle_wrapped(s_arr_64)

                    # Unwrap each cadence completely independently!
                    dth_1 = unwrap_from_1300(th_w_64[idx_1], offset_1300_rad)
                    dth_32e = unwrap_from_1300(th_w_64[idx_32_even], offset_1300_rad)
                    # For 32-odd, anchor index 0 (1300 + 1/64) by single unwrapped step from 1300.0
                    d0_odd = float(math.atan2(math.sin(th_w_64[1] - th_w_64[0]), math.cos(th_w_64[1] - th_w_64[0])))
                    dth_32o = unwrap_from_1300(th_w_64[idx_32_odd], offset_1300_rad, start_idx_delta_rad=d0_odd)
                    dth_64 = unwrap_from_1300(th_w_64[idx_64], offset_1300_rad)

                    edge_series[(team, n_st, arm, chan)] = dth_1
                    dense64_series[(team, n_st, arm, chan)] = dth_64

                    # Winding consistency check at all shared integer boundaries (1300..1500 for 64 vs 1; 1300..1499 for 32e vs 1)
                    wind_64_vs_1 = float(np.max(np.abs(dth_64[idx_1] - dth_1)))
                    wind_32e_vs_1 = float(np.max(np.abs(dth_32e[::32] - dth_1[:200])))

                    for rate_label, rate_num, phase_num, s_pos, dth_s, w_err in (
                        ("1_edge",   1,  0, seg_pos_64[idx_1],       dth_1,   0.0),
                        ("32_even",  32, 0, seg_pos_64[idx_32_even], dth_32e, wind_32e_vs_1),
                        ("32_odd",   32, 1, seg_pos_64[idx_32_odd],  dth_32o, float("nan")),
                        ("64_dense", 64, 0, seg_pos_64[idx_64],      dth_64,  wind_64_vs_1),
                    ):
                        ev = extract_crossing_events(s_pos, dth_s)
                        cadence_rows.append({
                            "evidence_tier": "archive_rescore",
                            "team": team,
                            "n_steps_seg": n_st,
                            "arm": arm,
                            "channel": chan,
                            "cadence_label": rate_label,
                            "rate": rate_num,
                            "phase": phase_num,
                            "last_obs": ev["last_obs"],
                            "max_boundary_winding_diff_deg": w_err,
                            "crossed": ev["crossed"],
                            "first": ev["first"],
                            "sign": ev["sign"],
                            "n_returns": ev["n_returns"],
                            "last_entry": ev["last_entry"],
                            "entries": " ".join(f"{x:.6f}" for x in ev["entries"]),
                            "returns": " ".join(f"{x:.6f}" for x in ev["returns"]),
                            "return_durations_segs": " ".join(f"{x:.6f}" for x in ev["return_durations_segs"]),
                            "max_return_dur_segs": ev["max_return_dur_segs"],
                            "peak_abs_deg": ev["peak_abs_deg"],
                            "peak_pos": ev["peak_pos"],
                            "end_deg": ev["end_deg"],
                            "max_step_deg": ev["max_step_deg"],
                            "e_peak_cadence": float(np.max(e_64[idx_1 if rate_num == 1 else (idx_32_even if rate_label == "32_even" else (idx_32_odd if rate_label == "32_odd" else idx_64))])),
                        })

                    # Inspect 1422.765625 (= 1422 + 49/64) and 1423.046875 / 1423.0625 on drop10
                    if arm == "drop10" and chan == "canonical":
                        i_765625 = (1422 - SEG_1300) * SUB_N + 49
                        i_046875 = (1423 - SEG_1300) * SUB_N + 3
                        i_062500 = (1423 - SEG_1300) * SUB_N + 4
                        spot_1422_rows.append({
                            "team": team,
                            "n_steps_seg": n_st,
                            "theta_1422_750000": float(dth_64[i_765625 - 1]),
                            "theta_1422_765625": float(dth_64[i_765625]),
                            "theta_1422_781250": float(dth_64[i_765625 + 1]),
                            "outside_at_1422_765625": bool(abs(dth_64[i_765625]) > 180.0),
                            "theta_1423_031250": float(dth_64[i_046875 - 1]),
                            "theta_1423_046875": float(dth_64[i_046875]),
                            "theta_1423_062500": float(dth_64[i_062500]),
                            "returned_at_1423_046875": bool(abs(dth_64[i_046875]) <= 180.0),
                            "reexited_at_1423_062500": bool(abs(dth_64[i_062500]) > 180.0),
                        })

                # A2: For Neon paths, recompute max |phys - can| over all boundaries 1300..1500
                if team == "N":
                    diff_pc = np.abs(edge_series[("N", n_st, arm, "velocity")] - edge_series[("N", n_st, arm, "canonical")])
                    idx_max = int(np.argmax(diff_pc))
                    errata_rows.append({
                        "n_steps_seg": n_st,
                        "arm": arm,
                        "recomputed_max_abs_phys_minus_can_deg": float(diff_pc[idx_max]),
                        "edge_of_max": int(SEG_1300 + idx_max),
                        "boundary_peak_abs_deg": float(np.max(np.abs(edge_series[("N", n_st, arm, "canonical")]))),
                        "dense64_peak_abs_deg": float(np.max(np.abs(dense64_series[("N", n_st, arm, "canonical")]))),
                    })

    df_cad = pd.DataFrame(cadence_rows)
    df_cad.to_csv(DATA_DIR / "a1_dense_cadence_audit.csv", index=False)
    df_spot = pd.DataFrame(spot_1422_rows)
    df_spot.to_csv(DATA_DIR / "a1_drop10_spot_check.csv", index=False)

    # AFTER independent computation, cross-check against Stage 14 cross-review CSVs!
    x_samp = pd.read_csv(S14_XREV_DIR / "sampling.csv")
    x_cad = pd.read_csv(S14_XREV_DIR / "cadence-offset.csv")
    x_rep = pd.read_csv(S14_XREV_DIR / "report-check.csv")
    n_ev = pd.read_csv(S14_NEON_DIR / "data" / "b_events.csv")

    # Cross-check sampling.csv (rate 32 even & 64, both channels)
    samp_matches = 0
    samp_total = 0
    max_peak_diff = 0.0
    for _, xr in x_samp.iterrows():
        sub = df_cad[
            (df_cad["team"] == xr["team"])
            & (df_cad["n_steps_seg"] == int(xr["n"]))
            & (df_cad["arm"] == xr["arm"])
            & (df_cad["channel"] == xr["channel"])
            & (df_cad["rate"] == int(xr["rate"]))
            & (df_cad["phase"] == 0)
        ]
        assert len(sub) == 1
        r = sub.iloc[0]
        samp_total += 1
        ok_cnt = int(r["n_returns"]) == int(xr["count"])
        x_first = -1.0 if pd.isna(xr["first"]) else float(xr["first"])
        ok_first = abs(float(r["first"]) - x_first) < 1e-12
        pk_diff = abs(float(r["peak_abs_deg"]) - float(xr["peak"]))
        max_peak_diff = max(max_peak_diff, pk_diff)
        if ok_cnt and ok_first and pk_diff < 1e-7:
            samp_matches += 1

    # Cross-check cadence-offset.csv (rate 32 phase 0/1 & rate 64 phase 0, canonical)
    cad_matches = 0
    cad_total = 0
    for _, xr in x_cad.iterrows():
        sub = df_cad[
            (df_cad["team"] == xr["team"])
            & (df_cad["n_steps_seg"] == int(xr["n"]))
            & (df_cad["arm"] == xr["arm"])
            & (df_cad["channel"] == "canonical")
            & (df_cad["rate"] == int(xr["rate"]))
            & (df_cad["phase"] == int(xr["phase"]))
        ]
        assert len(sub) == 1
        r = sub.iloc[0]
        cad_total += 1
        if int(r["n_returns"]) == int(xr["returns"]) and abs(float(r["first"]) - float(xr["first"])) < 1e-12:
            cad_matches += 1

    # Merge A2 errata table with Neon Stage 14 b_events.csv and report-check.csv
    df_err = pd.DataFrame(errata_rows).merge(
        n_ev[["n_steps_seg", "arm", "max_abs_phys_minus_can_deg"]].rename(columns={"max_abs_phys_minus_can_deg": "s14_neon_csv_val"}),
        on=["n_steps_seg", "arm"],
    ).merge(
        x_rep.rename(columns={"n": "n_steps_seg", "report": "s14_report_printed", "csv": "xrev_csv_val", "from_raw": "xrev_from_raw", "edge": "xrev_edge"}),
        on=["n_steps_seg", "arm"],
    )
    df_err["diff_recomp_vs_xrev_raw"] = np.abs(df_err["recomputed_max_abs_phys_minus_can_deg"] - df_err["xrev_from_raw"])
    df_err["edge_matches_xrev"] = df_err["edge_of_max"] == df_err["xrev_edge"]
    df_err["needs_report_correction"] = np.abs(df_err["s14_report_printed"] - np.round(df_err["recomputed_max_abs_phys_minus_can_deg"], 3)) > 1e-9
    df_err.to_csv(DATA_DIR / "a2_errata_audit.csv", index=False)

    # Additional 3 clarifications check
    x96 = edge_series[("N", 96000, "drop10", "canonical")]
    x128 = edge_series[("N", 128000, "drop10", "canonical")]
    dx_1300_1423 = np.abs(x128[:124] - x96[:124])
    idx_dx_max = int(np.argmax(dx_1300_1423))
    y128_peak = float(np.max(np.abs(edge_series[("N", 128000, "drop11", "canonical")])))
    y96_peak = float(np.max(np.abs(edge_series[("N", 96000, "drop11", "canonical")])))

    summary = {
        "sampling_csv_matches": f"{samp_matches}/{samp_total}",
        "sampling_csv_max_peak_diff_deg": float(max_peak_diff),
        "cadence_offset_csv_matches": f"{cad_matches}/{cad_total}",
        "all_16_edge_returns_zero": bool((df_cad[df_cad["rate"] == 1]["n_returns"] == 0).all()),
        "max_winding_diff_64_vs_1_deg": float(df_cad[df_cad["rate"] == 64]["max_boundary_winding_diff_deg"].max()),
        "max_winding_diff_32e_vs_1_deg": float(df_cad[df_cad["cadence_label"] == "32_even"]["max_boundary_winding_diff_deg"].max()),
        "drop10_cross_grid_at_1423_deg": float(abs(x128[123] - x96[123])),
        "drop10_cross_grid_max_through_1423_deg": float(dx_1300_1423[idx_dx_max]),
        "drop10_cross_grid_max_through_1423_edge": int(SEG_1300 + idx_dx_max),
        "drop11_96k_boundary_peak_deg": y96_peak,
        "drop11_128k_boundary_peak_deg": y128_peak,
        "drop11_boundary_margin_to_180_deg": float(180.0 - y128_peak),
        "errata_max_diff_vs_xrev_raw_deg": float(df_err["diff_recomp_vs_xrev_raw"].max()),
        "errata_all_edges_match_xrev": bool(df_err["edge_matches_xrev"].all()),
        "n_numeric_errata_confirmed": int(df_err["needs_report_correction"].sum()),
    }
    (DATA_DIR / "a_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print("[s15a:a1] Summary:", json.dumps(summary, indent=2))
    print("\n--- A1 Spot Check near 1422.765625 and 1423.046875 (drop10 canonical 64/seg) ---")
    print(df_spot[["team", "n_steps_seg", "theta_1422_765625", "outside_at_1422_765625", "theta_1423_046875", "theta_1423_062500", "returned_at_1423_046875", "reexited_at_1423_062500"]].to_string(index=False))
    print("\n--- A2 Six Numeric Errata Verification ---")
    print(df_err[["n_steps_seg", "arm", "s14_report_printed", "recomputed_max_abs_phys_minus_can_deg", "edge_of_max", "diff_recomp_vs_xrev_raw", "needs_report_correction"]].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 15 Part A (Neon Independent Audit & Errata)")
    parser.add_argument("--mode", choices=["check", "a1_a2", "all"], required=True)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    args = parser.parse_args()
    if args.mode in ("check", "all"):
        mode_check(args.cache)
    if args.mode in ("a1_a2", "all"):
        mode_a1_and_a2(args.cache)


if __name__ == "__main__":
    main()
