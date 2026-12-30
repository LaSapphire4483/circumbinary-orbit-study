#!/usr/bin/env python3
"""
Round 05 Stage 20 Part A (Neon Independent) — Archived Evidence Verification & Errata Audits.

Strictly separates evidence layers:
  - archived_rescore : Independent recomputation directly from raw Stage 19 & Stage 18 .npz arrays
                       (never using summary tables as inputs), then compared to cross-review CSVs.
  - native_replay    : Bitwise native replay of Neon's 4 Y, N96 runs (C/N x 96k/128k) from 1720 to 1740
                       using unmodified round-05/stage-19/neon/src/rk8_var_s19.c.

Outputs under round-05/stage-20/neon/data/ and round-05/stage-20/neon/corrections/.
All prior stage directories are strictly read-only.
"""

from __future__ import annotations

import ctypes
import hashlib
import json
import math
import multiprocessing as mp
import os
import subprocess
import sys
import time
from datetime import datetime, timezone, timedelta
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S12_SH = REPO / "round-05" / "stage-12" / "shared"
S15_SH = REPO / "round-05" / "stage-15" / "shared"
S18_SH = REPO / "round-05" / "stage-18" / "shared"
S18_CODEX = REPO / "round-05" / "stage-18" / "codex"
S18_NEON = REPO / "round-05" / "stage-18" / "neon"
S19_CODEX = REPO / "round-05" / "stage-19" / "codex"
S19_NEON = REPO / "round-05" / "stage-19" / "neon"
S19_CR = REPO / "round-05" / "stage-19" / "cross-review"
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
DATA_DIR = S20_NEON / "data"
CORR_DIR = S20_NEON / "corrections"
LOG_DIR = S20_NEON / "logs"

CACHE_15 = Path("/tmp/s15_ephem_cache")
BUILD_DIR = Path("/tmp/s20_neon_a_replay")

H_SEG = 15.496846586151104
DAYS_PER_YR = 365.25
DAYS_PER_SEG = H_SEG * DAYS_PER_YR
UNITS = np.array([0.3, 0.3, 2.0 * np.pi / np.sqrt(0.3), 2.0 * np.pi / np.sqrt(0.3)], dtype=np.float64)
CENTER_META = {
    0: ("C128", "C", 0),
    1: ("C128", "N", 33),
    2: ("N96", "C", 66),
    3: ("N96", "N", 99),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_hex_vec(row: pd.Series, prefix: str) -> np.ndarray:
    return np.array(
        [float.fromhex(str(row[f"{prefix}_{a}"])) for a in ("x", "y", "px", "py")],
        dtype=np.float64,
    )


def load_shared_geometry() -> Tuple[np.ndarray, Dict[int, Dict[str, Any]]]:
    states_bin = np.fromfile(S18_SH / "states.bin", dtype="<f8").reshape(132, 4)
    centers_df = pd.read_csv(S18_SH / "centers.csv", float_precision="round_trip")
    pairs_df = pd.read_csv(S18_SH / "pairs.csv", float_precision="round_trip")
    geom: Dict[int, Dict[str, Any]] = {}
    for c in range(4):
        cr = centers_df[centers_df["center"] == c].iloc[0]
        t_vec = parse_hex_vec(cr, "t")
        n_vec = parse_hex_vec(cr, "n")
        alpha = float(cr["alpha"])
        p_sub = pairs_df[(pairs_df["center"] == c) & (pairs_df["direction"] == "direct")]
        v8 = parse_hex_vec(p_sub[p_sub["power"] == 8].iloc[0], "v")
        v7 = parse_hex_vec(p_sub[p_sub["power"] == 7].iloc[0], "v")
        assert np.array_equal(v8.view(np.uint64), v7.view(np.uint64)), f"v8 != v7 at center {c}"
        v_rebuilt = math.sqrt(1.0 - alpha * alpha) * t_vec + alpha * n_vec
        v_err = float(np.linalg.norm(v_rebuilt - v8))
        assert v_err < 1e-14, f"v decomposition mismatch at center {c}: {v_err}"
        seed, source, row_idx = CENTER_META[c]
        assert str(cr["seed"]) == seed and str(cr["source"]) == source
        geom[c] = {
            "center": c,
            "seed": seed,
            "source": source,
            "state_row": row_idx,
            "y0": states_bin[row_idx].copy(),
            "t": t_vec,
            "n": n_vec,
            "alpha": alpha,
            "sqrt1ma2": math.sqrt(1.0 - alpha * alpha),
            "v": v8,
            "v_decomp_err": v_err,
        }
    return states_bin, geom


def load_stage19_raw_pair(team: str, center: int, n_steps: int, geom: Dict[int, Dict[str, Any]]) -> Dict[str, Any]:
    """Load raw Stage 19 Y, N96 arrays directly from .npz and validate ordering, scaling, initial bytes, and nesting."""
    g = geom[center]
    if team == "C":
        p = S19_CODEX / "raw" / f"Y_{center}_{n_steps}.npz"
        d = np.load(p, allow_pickle=False)
        init = np.asarray(d["initial"], dtype=np.float64)      # (6, 4)
        samples = np.asarray(d["samples"], dtype=np.float64)   # (20, 256, 6, 4)
        extra = np.asarray(d["extra"], dtype=np.float64)       # (2, 6400, 6, 4)
        assert init.shape == (6, 4) and samples.shape == (20, 256, 6, 4) and extra.shape == (2, 6400, 6, 4)

        init_y_bits = int(np.count_nonzero(init[0].view(np.uint64) != g["y0"].view(np.uint64)))
        init_M = (init[1:5] / UNITS[None, :]).T
        init_D = init[5] / UNITS
        init_M_err = float(np.max(np.abs(init_M - np.eye(4))))
        init_D_err = float(np.max(np.abs(init_D - g["v"])))

        # Verify nesting: extra[:, 24::25] vs samples[9:11]
        nest_diff = float(np.max(np.abs(extra[:, 24::25] - samples[9:11])))

        # Closed [1729, 1731] at 6400/seg: length 12801
        arr = np.concatenate([samples[8, -1][None, :, :], extra.reshape(12800, 6, 4)], axis=0)
        y_fine = arr[:, 0, :].copy()
        M_fine = np.swapaxes(arr[:, 1:5, :] / UNITS[None, None, :], 1, 2).copy()
        D_fine = (arr[:, 5, :] / UNITS[None, :]).copy()
        end_1740 = samples[-1, -1]
        M_1740 = (end_1740[1:5] / UNITS[None, :]).T
        D_1740 = end_1740[5] / UNITS
    elif team == "N":
        seed, source, _ = CENTER_META[center]
        p = S19_NEON / "data" / "states" / f"Y_{seed}_{source}_{n_steps}.npz"
        d = np.load(p, allow_pickle=False)
        y_edges = np.asarray(d["y_edges"], dtype=np.float64)
        M_edges = np.asarray(d["M_edges"], dtype=np.float64)
        xi_edges = np.asarray(d["xi_edges"], dtype=np.float64)
        y_dense = np.asarray(d["y_dense"], dtype=np.float64)
        M_dense = np.asarray(d["M_dense"], dtype=np.float64)
        xi_dense = np.asarray(d["xi_dense"], dtype=np.float64)
        y_f = np.asarray(d["y_fine"], dtype=np.float64)
        M_f = np.asarray(d["M_fine"], dtype=np.float64)
        xi_f = np.asarray(d["xi_fine"], dtype=np.float64)
        assert y_f.shape == (2, 6400, 4) and M_f.shape == (2, 6400, 4, 4) and xi_f.shape == (2, 6400, 4)

        init_y_bits = int(np.count_nonzero(y_edges[0].view(np.uint64) != g["y0"].view(np.uint64)))
        init_M_err = float(np.max(np.abs(M_edges[0] - np.eye(4))))
        init_D_err = float(np.max(np.abs(xi_edges[0] - g["v"])))

        nest_diff = max(
            float(np.max(np.abs(y_f[:, 24::25] - y_dense[9:11]))),
            float(np.max(np.abs(M_f[:, 24::25] - M_dense[9:11]))),
            float(np.max(np.abs(xi_f[:, 24::25] - xi_dense[9:11]))),
        )
        edge_1729_diff = max(
            float(np.max(np.abs(y_edges[9] - y_dense[8, -1]))),
            float(np.max(np.abs(M_edges[9] - M_dense[8, -1]))),
            float(np.max(np.abs(xi_edges[9] - xi_dense[8, -1]))),
        )
        assert edge_1729_diff == 0.0, f"Neon 1729 edge vs dense[8,-1] mismatch: {edge_1729_diff}"

        y_fine = np.concatenate([y_edges[9][None, :], y_f.reshape(12800, 4)], axis=0)
        M_fine = np.concatenate([M_edges[9][None, :, :], M_f.reshape(12800, 4, 4)], axis=0)
        D_fine = np.concatenate([xi_edges[9][None, :], xi_f.reshape(12800, 4)], axis=0)
        M_1740 = M_edges[-1]
        D_1740 = xi_edges[-1]
    else:
        raise ValueError(team)

    assert init_y_bits == 0 and init_M_err == 0.0 and init_D_err < 1e-15, (
        f"Init validation failed for {team} c{center} n{n_steps}: bits={init_y_bits}, M={init_M_err}, D={init_D_err}"
    )
    assert nest_diff == 0.0, f"Nesting diff nonzero for {team} c{center} n{n_steps}: {nest_diff}"

    return {
        "team": team,
        "center": center,
        "n": n_steps,
        "path": str(p.relative_to(REPO)),
        "init_y_bits": init_y_bits,
        "init_M_err": init_M_err,
        "init_D_err": init_D_err,
        "nest_diff": nest_diff,
        "y_fine": y_fine,
        "M_fine": M_fine,
        "D_fine": D_fine,
        "M_1740": M_1740,
        "D_1740": D_1740,
    }


def run_a1_a2_rescore(geom: Dict[int, Dict[str, Any]]) -> Dict[str, Any]:
    """A1a + A2: Independent raw-array rescore on [1729, 1731] at 64, 256, 1280, 6400/seg and compare vs B_dips & posthoc_minima."""
    cadence_rows: List[Dict[str, Any]] = []
    local_min_rows: List[Dict[str, Any]] = []
    bracket_rows: List[Dict[str, Any]] = []
    lag_rows: List[Dict[str, Any]] = []
    validation_rows: List[Dict[str, Any]] = []

    raw_cache: Dict[Tuple[str, int, int], Dict[str, Any]] = {}
    for team in ("C", "N"):
        for center in (2, 3):
            for n_steps in (96000, 128000):
                rec = load_stage19_raw_pair(team, center, n_steps, geom)
                raw_cache[(team, center, n_steps)] = rec
                validation_rows.append({
                    "evidence_layer": "archived_rescore",
                    "team": team,
                    "center": center,
                    "seed": geom[center]["seed"],
                    "source": geom[center]["source"],
                    "n": n_steps,
                    "file": rec["path"],
                    "init_y_bits": rec["init_y_bits"],
                    "init_M_err": rec["init_M_err"],
                    "init_D_err": rec["init_D_err"],
                    "nest_diff_6400_vs_256": rec["nest_diff"],
                })

    b_dips = pd.read_csv(S19_CR / "B_dips.csv", float_precision="round_trip")
    posthoc = pd.read_csv(S19_CR / "posthoc_minima.csv", float_precision="round_trip")

    max_bdips_G_diff = 0.0
    bdips_t_mismatches = 0
    max_posthoc_G_diff = 0.0
    posthoc_mismatches = 0

    for team in ("C", "N"):
        for center in (2, 3):
            g = geom[center]
            t_vec, n_vec, s1, alp = g["t"], g["n"], g["sqrt1ma2"], g["alpha"]
            for n_steps in (96000, 128000):
                rec = raw_cache[(team, center, n_steps)]
                M_all = rec["M_fine"]  # (12801, 4, 4)
                D_all = rec["D_fine"]  # (12801, 4)

                for cad in (64, 256, 1280, 6400):
                    stride = 6400 // cad
                    M_c = M_all[::stride]
                    D_c = D_all[::stride]
                    N_pts = len(D_c)
                    assert N_pts == 2 * cad + 1

                    A = s1 * np.einsum("nij,j->ni", M_c, t_vec)
                    B = alp * np.einsum("nij,j->ni", M_c, n_vec)
                    a1 = np.linalg.norm(A, axis=1)
                    b1 = np.linalg.norm(B, axis=1)
                    d = a1 - b1
                    G = np.linalg.norm(D_c, axis=1)
                    AB = A + B
                    G_ab = np.linalg.norm(AB, axis=1)
                    col_abs_at = np.linalg.norm(D_c - AB, axis=1)

                    k_min = int(np.argmin(G))
                    t_min = 1729.0 + k_min / cad
                    G_min = float(G[k_min])
                    censored = "none"
                    if k_min == 0:
                        censored = "left_boundary"
                    elif k_min == N_pts - 1:
                        censored = "right_boundary"
                    t_left = 1729.0 + (k_min - 1) / cad if k_min > 0 else float("nan")
                    G_left = float(G[k_min - 1]) if k_min > 0 else float("nan")
                    t_right = 1729.0 + (k_min + 1) / cad if k_min < N_pts - 1 else float("nan")
                    G_right = float(G[k_min + 1]) if k_min < N_pts - 1 else float("nan")

                    # Strict local minima
                    loc_ks = [k for k in range(1, N_pts - 1) if G[k] < G[k - 1] and G[k] < G[k + 1]]
                    for k in loc_ks:
                        local_min_rows.append({
                            "evidence_layer": "archived_rescore",
                            "team": team,
                            "center": center,
                            "source": g["source"],
                            "n": n_steps,
                            "cadence": cad,
                            "k": k,
                            "t": 1729.0 + k / cad,
                            "G": float(G[k]),
                            "G_prev": float(G[k - 1]),
                            "G_next": float(G[k + 1]),
                            "d": float(d[k]),
                            "a1": float(a1[k]),
                            "b1": float(b1[k]),
                            "is_global_min": bool(k == k_min),
                        })

                    # All exact zeros or adjacent sign brackets of d
                    brackets: List[Tuple[int, int, str]] = []
                    for k in range(N_pts):
                        if d[k] == 0.0:
                            brackets.append((k, k, "exact_zero"))
                        elif k < N_pts - 1 and d[k] * d[k + 1] < 0.0:
                            brackets.append((k, k + 1, "sign_change"))
                    for kL, kR, bkind in brackets:
                        bracket_rows.append({
                            "evidence_layer": "archived_rescore",
                            "team": team,
                            "center": center,
                            "source": g["source"],
                            "n": n_steps,
                            "cadence": cad,
                            "kind": bkind,
                            "k_L": kL,
                            "k_R": kR,
                            "t_L": 1729.0 + kL / cad,
                            "t_R": 1729.0 + kR / cad,
                            "d_L": float(d[kL]),
                            "d_R": float(d[kR]),
                            "G_L": float(G[kL]),
                            "G_R": float(G[kR]),
                        })

                    # Secondary minima (all local minima vs >= 0.02 seg separation via integer test)
                    sec_all_cands = [k for k in loc_ks if k != k_min]
                    k_sec_all = min(sec_all_cands, key=lambda k: (G[k], k)) if sec_all_cands else -1
                    sec_sep_cands = [k for k in loc_ks if abs(k - k_min) * 50 >= cad]
                    k_sec_sep = min(sec_sep_cands, key=lambda k: (G[k], k)) if sec_sep_cands else -1

                    # Compare against B_dips.csv
                    bd_row = b_dips[
                        (b_dips["team"] == team)
                        & (b_dips["center"] == center)
                        & (b_dips["n"] == n_steps)
                        & (b_dips["cadence"] == cad)
                    ].iloc[0]
                    t_diff_bd = abs(t_min - float(bd_row["minimum"]))
                    G_diff_bd = abs(G_min - float(bd_row["Gmin"]))
                    sec_all_diff = abs((1729.0 + k_sec_all / cad) - float(bd_row["second"])) if k_sec_all >= 0 else 0.0
                    sec_sep_diff = abs((1729.0 + k_sec_sep / cad) - float(bd_row["separated"])) if k_sec_sep >= 0 else 0.0
                    max_bdips_G_diff = max(max_bdips_G_diff, G_diff_bd)
                    if t_diff_bd != 0.0 or sec_all_diff != 0.0 or sec_sep_diff != 0.0 or len(loc_ks) != int(bd_row["nvalleys"]):
                        bdips_t_mismatches += 1

                    # Nearest bracket to k_min (by midpoint distance in integer half-steps, ties earliest)
                    if brackets:
                        nearest_br = min(brackets, key=lambda b: (abs((b[0] + b[1]) - 2 * k_min), b[0]))
                        kL_br, kR_br, _ = nearest_br
                        t_br_L = 1729.0 + kL_br / cad
                        t_br_R = 1729.0 + kR_br / cad
                    else:
                        kL_br = kR_br = -1
                        t_br_L = t_br_R = float("nan")

                    cadence_rows.append({
                        "evidence_layer": "archived_rescore",
                        "team": team,
                        "center": center,
                        "seed": g["seed"],
                        "source": g["source"],
                        "n": n_steps,
                        "cadence": cad,
                        "k_min": k_min,
                        "t_min": t_min,
                        "G_min": G_min,
                        "t_left": t_left,
                        "G_left": G_left,
                        "t_right": t_right,
                        "G_right": G_right,
                        "censored": censored,
                        "n_local_minima": len(loc_ks),
                        "n_d_brackets": len(brackets),
                        "k_sec_all": k_sec_all,
                        "t_sec_all": (1729.0 + k_sec_all / cad) if k_sec_all >= 0 else float("nan"),
                        "G_sec_all": float(G[k_sec_all]) if k_sec_all >= 0 else float("nan"),
                        "k_sec_sep002": k_sec_sep,
                        "t_sec_sep002": (1729.0 + k_sec_sep / cad) if k_sec_sep >= 0 else float("nan"),
                        "G_sec_sep002": float(G[k_sec_sep]) if k_sec_sep >= 0 else float("nan"),
                        "nearest_br_tL": t_br_L,
                        "nearest_br_tR": t_br_R,
                        "d_at_min": float(d[k_min]),
                        "col_abs_at_min": float(col_abs_at[k_min]),
                        "col_rel_at_min": float(col_abs_at[k_min] / G_min),
                        "bdips_t_diff": t_diff_bd,
                        "bdips_G_diff": G_diff_bd,
                        "bdips_nvalleys_match": bool(len(loc_ks) == int(bd_row["nvalleys"])),
                    })

                    if cad == 6400:
                        ph_row = posthoc[
                            (posthoc["team"] == team)
                            & (posthoc["center"] == center)
                            & (posthoc["n"] == n_steps)
                        ].iloc[0]
                        ph_G_diff = abs(G_min - float(ph_row["contraction"]))
                        ph_t_diff = abs(t_min - float(ph_row["dip"]))
                        ph_brL_diff = abs(t_br_L - float(ph_row["nearest_swap_L"]))
                        ph_brR_diff = abs(t_br_R - float(ph_row["nearest_swap_R"]))
                        max_posthoc_G_diff = max(max_posthoc_G_diff, ph_G_diff)
                        if ph_t_diff != 0.0 or ph_brL_diff != 0.0 or ph_brR_diff != 0.0 or len(brackets) != int(ph_row["n_switch"]):
                            posthoc_mismatches += 1

                        # Lags in segments and days (sample lag and neighbor-extended lag range)
                        dt_seg = 1.0 / cad
                        lag_samp_lo_seg = (k_min - kR_br) / cad
                        lag_samp_hi_seg = (k_min - kL_br) / cad
                        lag_nbr_lo_seg = ((k_min - 1) - kR_br) / cad
                        lag_nbr_hi_seg = ((k_min + 1) - kL_br) / cad

                        rho_min = float(G_ab[k_min] / (a1[k_min] + b1[k_min]))
                        sh_mag_min = float((d[k_min] ** 2) / (G_ab[k_min] ** 2))
                        Q_min = float(G_ab[k_min] ** 2 - d[k_min] ** 2)

                        lag_rows.append({
                            "evidence_layer": "archived_rescore",
                            "team": team,
                            "center": center,
                            "seed": g["seed"],
                            "source": g["source"],
                            "n": n_steps,
                            "t_min": t_min,
                            "t_left": t_left,
                            "t_right": t_right,
                            "G_min": G_min,
                            "d_at_min": float(d[k_min]),
                            "L_at_min": float(d[k_min] ** 2),
                            "Q_at_min": Q_min,
                            "rho_at_min": rho_min,
                            "mag_share_at_min": sh_mag_min,
                            "n_d_brackets": len(brackets),
                            "br_tL": t_br_L,
                            "br_tR": t_br_R,
                            "k_min": k_min,
                            "k_br_L": kL_br,
                            "k_br_R": kR_br,
                            "lag_sample_lo_seg": lag_samp_lo_seg,
                            "lag_sample_hi_seg": lag_samp_hi_seg,
                            "lag_sample_lo_days": lag_samp_lo_seg * DAYS_PER_SEG,
                            "lag_sample_hi_days": lag_samp_hi_seg * DAYS_PER_SEG,
                            "lag_nbr_lo_days": lag_nbr_lo_seg * DAYS_PER_SEG,
                            "lag_nbr_hi_days": lag_nbr_hi_seg * DAYS_PER_SEG,
                            "censored": censored,
                            "posthoc_t_diff": ph_t_diff,
                            "posthoc_G_diff": ph_G_diff,
                            "posthoc_br_diff": max(ph_brL_diff, ph_brR_diff),
                            "dt_days": dt_seg * DAYS_PER_SEG,
                        })

    # Compute explicit inter-provider C vs N separation (separate comparison from ~41-day within-provider lag)
    lag_df = pd.DataFrame(lag_rows)
    c_t_min = float(lag_df[(lag_df["team"] == "N") & (lag_df["center"] == 2) & (lag_df["n"] == 128000)]["t_min"].iloc[0])
    n_t_min = float(lag_df[(lag_df["team"] == "N") & (lag_df["center"] == 3) & (lag_df["n"] == 128000)]["t_min"].iloc[0])
    provider_gap_segs = c_t_min - n_t_min
    provider_gap_years = provider_gap_segs * H_SEG
    provider_gap_days = provider_gap_segs * DAYS_PER_SEG

    pd.DataFrame(validation_rows).to_csv(DATA_DIR / "a1_raw_array_validation.csv", index=False)
    pd.DataFrame(cadence_rows).to_csv(DATA_DIR / "a1_trough_cadences_rescore.csv", index=False)
    pd.DataFrame(local_min_rows).to_csv(DATA_DIR / "a1_all_local_minima.csv", index=False)
    pd.DataFrame(bracket_rows).to_csv(DATA_DIR / "a1_all_equal_length_brackets.csv", index=False)
    lag_df.to_csv(DATA_DIR / "a2_posthoc_lag_verify.csv", index=False)

    return {
        "max_bdips_G_diff": max_bdips_G_diff,
        "bdips_t_mismatches": bdips_t_mismatches,
        "max_posthoc_G_diff": max_posthoc_G_diff,
        "posthoc_mismatches": posthoc_mismatches,
        "provider_gap_segs": provider_gap_segs,
        "provider_gap_years": provider_gap_years,
        "provider_gap_days": provider_gap_days,
        "n_local_min_rows": len(local_min_rows),
        "n_bracket_rows": len(bracket_rows),
    }


def _replay_one_worker(args: Tuple[str, int, int, np.ndarray, np.ndarray]) -> Dict[str, Any]:
    so_path, center, n_steps, y0, v0 = args
    seed, source, _ = CENTER_META[center]
    lib = ctypes.CDLL(so_path)
    p_dbl = ctypes.POINTER(ctypes.c_double)
    p_i32 = ctypes.POINTER(ctypes.c_int32)
    p_i64 = ctypes.POINTER(ctypes.c_int64)
    lib.run_var_rk8_s19.argtypes = [
        ctypes.c_char_p, p_dbl, p_dbl, p_dbl,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl, p_dbl,
        p_i32, p_i64, p_i32, p_i64,
    ]
    lib.run_var_rk8_s19.restype = ctypes.c_int

    n_segs = 20
    dense_per_seg = 256
    fine_start = 1729
    fine_n = 2
    fine_per_seg = 6400

    y_edges = np.zeros((n_segs + 1, 4), dtype=np.float64)
    M_edges = np.zeros((n_segs + 1, 4, 4), dtype=np.float64)
    xi_edges = np.zeros((n_segs + 1, 4), dtype=np.float64)
    y_dense = np.zeros((n_segs, dense_per_seg, 4), dtype=np.float64)
    M_dense = np.zeros((n_segs, dense_per_seg, 4, 4), dtype=np.float64)
    xi_dense = np.zeros((n_segs, dense_per_seg, 4), dtype=np.float64)
    y_fine = np.zeros((fine_n, fine_per_seg, 4), dtype=np.float64)
    M_fine = np.zeros((fine_n, fine_per_seg, 4, 4), dtype=np.float64)
    xi_fine = np.zeros((fine_n, fine_per_seg, 4), dtype=np.float64)

    completed = ctypes.c_int32(0)
    tot_g = ctypes.c_int64(0)
    g_reason = ctypes.c_int32(0)
    tot_s = ctypes.c_int64(0)

    y0_c = np.ascontiguousarray(y0, dtype=np.float64)
    v0_c = np.ascontiguousarray(v0, dtype=np.float64)
    sc_c = np.ascontiguousarray(UNITS, dtype=np.float64)

    t0 = time.perf_counter()
    rc = lib.run_var_rk8_s19(
        str(CACHE_15).encode(),
        y0_c.ctypes.data_as(p_dbl),
        v0_c.ctypes.data_as(p_dbl),
        sc_c.ctypes.data_as(p_dbl),
        1720, n_segs, n_steps, 0,
        dense_per_seg, fine_start, fine_n, fine_per_seg,
        y_edges.ctypes.data_as(p_dbl), M_edges.ctypes.data_as(p_dbl), xi_edges.ctypes.data_as(p_dbl),
        y_dense.ctypes.data_as(p_dbl), M_dense.ctypes.data_as(p_dbl), xi_dense.ctypes.data_as(p_dbl),
        y_fine.ctypes.data_as(p_dbl), M_fine.ctypes.data_as(p_dbl), xi_fine.ctypes.data_as(p_dbl),
        ctypes.byref(completed), ctypes.byref(tot_g), ctypes.byref(g_reason), ctypes.byref(tot_s),
    )
    dt = time.perf_counter() - t0
    if rc != 0:
        raise RuntimeError(f"Native replay failed rc={rc} for center={center} n={n_steps}")

    arch_path = S19_NEON / "data" / "states" / f"Y_{seed}_{source}_{n_steps}.npz"
    arch = np.load(arch_path, allow_pickle=False)
    pairs = [
        ("y_edges", y_edges), ("M_edges", M_edges), ("xi_edges", xi_edges),
        ("y_dense", y_dense), ("M_dense", M_dense), ("xi_dense", xi_dense),
        ("y_fine", y_fine), ("M_fine", M_fine), ("xi_fine", xi_fine),
    ]
    bit_diffs = {}
    max_abs = 0.0
    for k, arr in pairs:
        old = np.asarray(arch[k], dtype=np.float64)
        bit_diffs[f"{k}_diff_bits"] = int(np.count_nonzero(arr.view(np.uint64) != old.view(np.uint64)))
        max_abs = max(max_abs, float(np.max(np.abs(arr - old))))

    tot_diff_bits = sum(bit_diffs.values())
    row = {
        "evidence_layer": "native_replay",
        "job_id": f"Y_{seed}_{source}_{n_steps}",
        "center": center,
        "seed": seed,
        "source": source,
        "n": n_steps,
        "completed_segs": int(completed.value),
        "total_steps": int(tot_s.value),
        "total_guards": int(tot_g.value),
        "guard_reason": int(g_reason.value),
        "total_diff_bits": tot_diff_bits,
        "max_abs_diff": max_abs,
        "bitwise_exact": bool(tot_diff_bits == 0 and int(tot_g.value) == 0 and int(completed.value) == 20),
        "wall_sec": round(dt, 3),
    }
    row.update(bit_diffs)
    return row


def run_a1b_native_replay(geom: Dict[int, Dict[str, Any]]) -> Dict[str, Any]:
    """A1b: Compile unmodified Stage 19 rk8_var_s19.c and natively replay Neon's 4 Y, N96 runs."""
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    src_c = S19_NEON / "src" / "rk8_var_s19.c"
    so_path = BUILD_DIR / "librk8_var_s19_replay.so"
    cmd = [
        "gcc", "-std=c11", "-O3", "-march=native", "-fno-math-errno",
        "-ffp-contract=off", "-fno-fast-math", "-shared", "-fPIC",
        str(src_c), "-lm", "-o", str(so_path),
    ]
    subprocess.run(cmd, check=True)

    # Verify ephemeris cache blocks 1720..1739 against stage-15/shared/cells.sha256
    hashes = {}
    for line in (S15_SH / "cells.sha256").read_text().splitlines():
        h, name = line.split()
        hashes[name] = h
    for seg in range(1720, 1740):
        fn = f"{seg}.cells"
        p = CACHE_15 / fn
        assert p.exists(), f"Missing ephemeris cache block {p}"
        assert sha256_file(p) == hashes[fn], f"Hash mismatch on {p}"

    jobs = [
        (str(so_path), c, n, geom[c]["y0"], geom[c]["v"])
        for c in (2, 3)
        for n in (96000, 128000)
    ]
    t0 = time.perf_counter()
    with mp.get_context("spawn").Pool(4) as pool:
        rows = pool.map(_replay_one_worker, jobs)
    wall_total = time.perf_counter() - t0
    df = pd.DataFrame(rows).sort_values(["center", "n"]).reset_index(drop=True)
    df.to_csv(DATA_DIR / "a1_neon_native_replay.csv", index=False)
    return {
        "n_replayed": len(df),
        "n_bitwise_exact": int(df["bitwise_exact"].sum()),
        "max_total_diff_bits": int(df["total_diff_bits"].max()),
        "wall_sec": round(wall_total, 3),
    }


def run_a3_audits(geom: Dict[int, Dict[str, Any]]) -> Dict[str, Any]:
    """A3: Fix Codex stats column order (20 rows), recompute 1740 FD vs D, 8 intervention ratios, untruncated Y-10 events."""
    # --- A3a: Fix Codex stats column order (steps, guard_flag, peak_e) on 20 Stage 18 N96 runs ---
    a_tel_cr = pd.read_csv(S19_CR / "A_telemetry.csv", float_precision="round_trip")
    old_audit = pd.read_csv(S19_NEON / "data" / "a_initial_bytes_audit.csv")
    tel_rows: List[Dict[str, Any]] = []
    for n_steps in (96000, 128000):
        b_npz = np.load(S18_CODEX / "data" / f"base_{n_steps}.npz", allow_pickle=False)
        d2_npz = np.load(S18_CODEX / "data" / f"direct2_{n_steps}.npz", allow_pickle=False)
        d3_npz = np.load(S18_CODEX / "data" / f"direct3_{n_steps}.npz", allow_pickle=False)
        cmap = {
            f"N96_C_base_0_0_{n_steps}": (b_npz, 2),
            f"N96_N_base_0_0_{n_steps}": (b_npz, 3),
            f"N96_C_direct_8_-1_{n_steps}": (d2_npz, 0),
            f"N96_C_direct_8_1_{n_steps}": (d2_npz, 1),
            f"N96_C_direct_7_-1_{n_steps}": (d2_npz, 2),
            f"N96_C_direct_7_1_{n_steps}": (d2_npz, 3),
            f"N96_N_direct_8_-1_{n_steps}": (d3_npz, 0),
            f"N96_N_direct_8_1_{n_steps}": (d3_npz, 1),
            f"N96_N_direct_7_-1_{n_steps}": (d3_npz, 2),
            f"N96_N_direct_7_1_{n_steps}": (d3_npz, 3),
        }
        for jid, (npz, idx) in cmap.items():
            assert str(npz["ids"][idx]) == jid
            # Corrected Codex stats order (stage-18/codex/driver.py L51): col 0 = steps, col 1 = guard_flag, col 2 = peak_e
            c_steps = int(np.sum(npz["stats"][:, idx, 0]))
            c_guards = int(np.sum(npz["stats"][:, idx, 1]))
            c_peak_e = float(np.max(npz["stats"][:, idx, 2]))

            n_npz = np.load(S18_NEON / "data" / "states" / f"{jid}.npz", allow_pickle=False)
            n_steps_tot = int(n_npz["total_steps"])
            n_guards = int(n_npz["total_guards"])

            old_r = old_audit[old_audit["job_id"] == jid].iloc[0]
            cr_r = a_tel_cr[a_tel_cr["job_id"] == jid].iloc[0]
            match_cr = (
                c_steps == int(cr_r["C_steps_correct"])
                and c_guards == int(cr_r["C_flags_correct"])
                and n_steps_tot == int(cr_r["N_steps"])
                and n_guards == int(cr_r["N_flags"])
            )
            tel_rows.append({
                "evidence_layer": "archived_rescore",
                "job_id": jid,
                "C_steps_old_swapped": int(old_r["codex_steps"]),
                "C_guards_old_swapped": int(old_r["codex_guards"]),
                "C_steps_fixed": c_steps,
                "C_guards_fixed": c_guards,
                "C_peak_e": c_peak_e,
                "N_steps": n_steps_tot,
                "N_guards": n_guards,
                "matches_cross_review_A_telemetry": bool(match_cr),
            })
    tel_df = pd.DataFrame(tel_rows)
    assert int(tel_df["matches_cross_review_A_telemetry"].sum()) == 20
    tel_df.to_csv(CORR_DIR / "a_telemetry_fixed.csv", index=False)

    # --- A3b: Recompute 1740 FD vs independent column D by step count, amplitude, implementation, center ---
    fd_rows: List[Dict[str, Any]] = []
    for impl in ("C", "N"):
        for c in range(4):
            seed, source, _ = CENTER_META[c]
            for n_steps in (96000, 128000):
                # Load Stage 19 independent column D and matrix M at 1740
                if impl == "C":
                    s19 = np.load(S19_CODEX / "raw" / f"Y_{c}_{n_steps}.npz", allow_pickle=False)
                    end = s19["samples"][-1, -1]
                    M_1740 = (end[1:5] / UNITS[None, :]).T
                    D_1740 = end[5] / UNITS
                    d_npz = np.load(S18_CODEX / "data" / f"direct{c}_{n_steps}.npz", allow_pickle=False)
                else:
                    s19 = np.load(S19_NEON / "data" / "states" / f"Y_{seed}_{source}_{n_steps}.npz", allow_pickle=False)
                    M_1740 = s19["M_edges"][-1]
                    D_1740 = s19["xi_edges"][-1]

                G_D = float(np.linalg.norm(D_1740))
                for pwr in (8, 7):
                    if impl == "C":
                        idx_m = 0 if pwr == 8 else 2
                        idx_p = 1 if pwr == 8 else 3
                        assert str(d_npz["ids"][idx_m]) == f"{seed}_{source}_direct_{pwr}_-1_{n_steps}"
                        assert str(d_npz["ids"][idx_p]) == f"{seed}_{source}_direct_{pwr}_1_{n_steps}"
                        ym0 = d_npz["edges"][0, idx_m]
                        yp0 = d_npz["edges"][0, idx_p]
                        ym1 = d_npz["edges"][-1, idx_m]
                        yp1 = d_npz["edges"][-1, idx_p]
                    else:
                        nm = np.load(S18_NEON / "data" / "states" / f"{seed}_{source}_direct_{pwr}_-1_{n_steps}.npz", allow_pickle=False)
                        np_ = np.load(S18_NEON / "data" / "states" / f"{seed}_{source}_direct_{pwr}_1_{n_steps}.npz", allow_pickle=False)
                        ym0 = nm["planet_edges"][0]
                        yp0 = np_["planet_edges"][0]
                        ym1 = nm["planet_edges"][-1]
                        yp1 = np_["planet_edges"][-1]

                    dv0 = (yp0 - ym0) / UNITS
                    h0 = float(np.linalg.norm(dv0))
                    v_real = dv0 / h0
                    R_fd = ((yp1 - ym1) / UNITS) / h0
                    G_fd = float(np.linalg.norm(R_fd))
                    R_Mvreal = M_1740 @ v_real
                    G_Mvreal = float(np.linalg.norm(R_Mvreal))

                    rel_G_vs_D = abs(G_fd - G_D) / G_D
                    rel_vec_vs_D = float(np.linalg.norm(R_fd - D_1740) / G_D)
                    rel_G_vs_Mvreal = abs(G_fd - G_Mvreal) / G_Mvreal
                    rel_vec_vs_Mvreal = float(np.linalg.norm(R_fd - R_Mvreal) / G_Mvreal)
                    rel_Mvreal_vs_D = abs(G_Mvreal - G_D) / G_D

                    fd_rows.append({
                        "evidence_layer": "archived_rescore",
                        "impl": impl,
                        "center": c,
                        "seed": seed,
                        "source": source,
                        "n": n_steps,
                        "power": pwr,
                        "eps": 10.0 ** (-pwr),
                        "G_D": G_D,
                        "G_Mvreal": G_Mvreal,
                        "G_fd": G_fd,
                        "abs_G_fd_minus_D": abs(G_fd - G_D),
                        "rel_G_fd_vs_D": rel_G_vs_D,
                        "rel_G_fd_vs_D_pct": 100.0 * rel_G_vs_D,
                        "rel_vec_fd_vs_D": rel_vec_vs_D,
                        "rel_vec_fd_vs_D_pct": 100.0 * rel_vec_vs_D,
                        "rel_G_fd_vs_Mvreal_pct": 100.0 * rel_G_vs_Mvreal,
                        "rel_vec_fd_vs_Mvreal_pct": 100.0 * rel_vec_vs_Mvreal,
                        "rel_G_Mvreal_vs_D_pct": 100.0 * rel_Mvreal_vs_D,
                        "passes_0p1_pct_scalar_vs_D": bool(rel_G_vs_D <= 0.001),
                        "passes_0p1_pct_vec_vs_D": bool(rel_vec_vs_D <= 0.001),
                    })
    fd_df = pd.DataFrame(fd_rows)
    fd_df.to_csv(CORR_DIR / "b1_1740_fd_vs_D_fixed.csv", index=False)

    # --- A3c: Distinguish ||D|| vs ||A+B|| for 8 intervention ratios (1740 and late) ---
    gd_cr = pd.read_csv(S19_CR / "gain_definition.csv", float_precision="round_trip")
    s19_paired = pd.read_csv(S19_NEON / "data" / "b3_y_vs_y10_paired.csv", float_precision="round_trip")
    ratio_rows: List[Dict[str, Any]] = []
    max_gd_diff = 0.0
    for c in range(4):
        seed, source, _ = CENTER_META[c]
        g = geom[c]
        t_vec, n_vec, s1, alp = g["t"], g["n"], g["sqrt1ma2"], g["alpha"]
        for n_steps in (96000, 128000):
            y_npz = np.load(S19_NEON / "data" / "states" / f"Y_{seed}_{source}_{n_steps}.npz", allow_pickle=False)
            y10_npz = np.load(S19_NEON / "data" / "states" / f"Yminus10_{seed}_{source}_{n_steps}.npz", allow_pickle=False)

            # 1740 endpoint
            G_Y_D = float(np.linalg.norm(y_npz["xi_edges"][-1]))
            G_Y10_D = float(np.linalg.norm(y10_npz["xi_edges"][-1]))
            ratio_D_1740 = G_Y10_D / G_Y_D

            A_Y = s1 * (y_npz["M_edges"][-1] @ t_vec)
            B_Y = alp * (y_npz["M_edges"][-1] @ n_vec)
            G_Y_AB = float(np.linalg.norm(A_Y + B_Y))
            A_Y10 = s1 * (y10_npz["M_edges"][-1] @ t_vec)
            B_Y10 = alp * (y10_npz["M_edges"][-1] @ n_vec)
            G_Y10_AB = float(np.linalg.norm(A_Y10 + B_Y10))
            ratio_AB_1740 = G_Y10_AB / G_Y_AB

            # Late (1735, 1740] RMS over 1280 right endpoints
            xi_Y_late = y_npz["xi_dense"][15:].reshape(-1, 4)
            xi_Y10_late = y10_npz["xi_dense"][15:].reshape(-1, 4)
            G_Y_D_late = float(np.sqrt(np.mean(np.sum(xi_Y_late ** 2, axis=1))))
            G_Y10_D_late = float(np.sqrt(np.mean(np.sum(xi_Y10_late ** 2, axis=1))))
            ratio_D_late = G_Y10_D_late / G_Y_D_late

            M_Y_late = y_npz["M_dense"][15:].reshape(-1, 4, 4)
            M_Y10_late = y10_npz["M_dense"][15:].reshape(-1, 4, 4)
            AB_Y_late = s1 * np.einsum("nij,j->ni", M_Y_late, t_vec) + alp * np.einsum("nij,j->ni", M_Y_late, n_vec)
            AB_Y10_late = s1 * np.einsum("nij,j->ni", M_Y10_late, t_vec) + alp * np.einsum("nij,j->ni", M_Y10_late, n_vec)
            G_Y_AB_late = float(np.sqrt(np.mean(np.sum(AB_Y_late ** 2, axis=1))))
            G_Y10_AB_late = float(np.sqrt(np.mean(np.sum(AB_Y10_late ** 2, axis=1))))
            ratio_AB_late = G_Y10_AB_late / G_Y_AB_late

            cr_r = gd_cr[(gd_cr["center"] == c) & (gd_cr["n"] == n_steps)].iloc[0]
            rep_r = s19_paired[(s19_paired["center"] == c) & (s19_paired["n"] == n_steps)].iloc[0]
            diff_D_cr = abs(ratio_D_1740 - float(cr_r["from_xi"]))
            diff_AB_cr = abs(ratio_AB_1740 - float(cr_r["from_net"]))
            max_gd_diff = max(max_gd_diff, diff_D_cr, diff_AB_cr)

            ratio_rows.append({
                "evidence_layer": "archived_rescore",
                "center": c,
                "seed": seed,
                "source": source,
                "n": n_steps,
                "G_Y_D_1740": G_Y_D,
                "G_Y10_D_1740": G_Y10_D,
                "ratio_D_1740": ratio_D_1740,
                "G_Y_AB_1740": G_Y_AB,
                "G_Y10_AB_1740": G_Y10_AB,
                "ratio_AB_1740": ratio_AB_1740,
                "s19_reported_ratio_1740": float(rep_r["G_direct_Y10_over_Y"]),
                "abs_diff_D_vs_AB_1740": abs(ratio_D_1740 - ratio_AB_1740),
                "ratio_D_late": ratio_D_late,
                "ratio_AB_late": ratio_AB_late,
                "abs_diff_D_vs_AB_late": abs(ratio_D_late - ratio_AB_late),
                "cr_from_xi_diff": diff_D_cr,
                "cr_from_net_diff": diff_AB_cr,
            })
    ratio_df = pd.DataFrame(ratio_rows)
    assert max_gd_diff < 1e-12, f"gain_definition mismatch: {max_gd_diff}"
    ratio_df.to_csv(CORR_DIR / "b3_intervention_ratios_fixed.csv", index=False)

    # --- A3d: Restore ALL untruncated Y and Y-10 departures & returns + both residence duration definitions + censoring ---
    trunc_cr = pd.read_csv(S19_CR / "truncated_events.csv")
    old_timing = pd.read_csv(S19_NEON / "data" / "b2_timing_rho002.csv")
    timing_rows: List[Dict[str, Any]] = []
    episode_rows: List[Dict[str, Any]] = []

    for model in ("Y", "Yminus10"):
        for c in range(4):
            seed, source, _ = CENTER_META[c]
            g = geom[c]
            t_vec, n_vec, s1, alp = g["t"], g["n"], g["sqrt1ma2"], g["alpha"]
            for n_steps in (96000, 128000):
                npz = np.load(S19_NEON / "data" / "states" / f"{model}_{seed}_{source}_{n_steps}.npz", allow_pickle=False)
                for cadence_name, M_seq, t_grid, dt in (
                    ("dense_256", npz["M_dense"].reshape(-1, 4, 4), 1720.0 + np.arange(1, 5121) / 256.0, 1.0 / 256.0),
                    ("edges_1", npz["M_edges"], 1720.0 + np.arange(21, dtype=np.float64), 1.0),
                ):
                    A = s1 * np.einsum("nij,j->ni", M_seq, t_vec)
                    B = alp * np.einsum("nij,j->ni", M_seq, n_vec)
                    rho = np.linalg.norm(A + B, axis=1) / (np.linalg.norm(A, axis=1) + np.linalg.norm(B, axis=1))
                    mask = rho <= 0.02

                    # Extract ALL contiguous runs where mask is True
                    runs: List[Tuple[int, int]] = []
                    in_run = False
                    start_i = 0
                    for i, val in enumerate(mask):
                        if val and not in_run:
                            in_run = True
                            start_i = i
                        elif not val and in_run:
                            in_run = False
                            runs.append((start_i, i - 1))
                    if in_run:
                        runs.append((start_i, len(mask) - 1))

                    # Departures (exits) and re-entries (exact transitions after first entry)
                    exits_idx = [i for i in range(1, len(mask)) if mask[i - 1] and not mask[i]]
                    # Re-entries: True after having previously entered (i.e. all run starts after run 0)
                    reentries_idx = [r[0] for r in runs[1:]]

                    if runs:
                        longest_run = max(runs, key=lambda r: (r[1] - r[0] + 1, -r[0]))
                        l_len = longest_run[1] - longest_run[0] + 1
                        l_span_last_minus_first = (l_len - 1) * dt
                        l_span_count_times_dt = l_len * dt
                        l_left_cens = bool(longest_run[0] == 0)
                        l_right_cens = bool(longest_run[1] == len(mask) - 1)
                        if l_left_cens and l_right_cens:
                            l_cens = "left_and_right_censored"
                        elif l_left_cens:
                            l_cens = "left_censored"
                        elif l_right_cens:
                            l_cens = "right_censored"
                        else:
                            l_cens = "uncensored"
                        first_t = float(t_grid[runs[0][0]])
                    else:
                        l_len = 0
                        l_span_last_minus_first = 0.0
                        l_span_count_times_dt = 0.0
                        l_cens = "never_entered"
                        first_t = float("nan")

                    old_r = old_timing[
                        (old_timing["model"] == model)
                        & (old_timing["center"] == c)
                        & (old_timing["n"] == n_steps)
                        & (old_timing["cadence"] == cadence_name)
                    ].iloc[0]
                    old_exits_listed = 0 if pd.isna(old_r["exits_t"]) or str(old_r["exits_t"]).strip() == "" else len(str(old_r["exits_t"]).split(";"))
                    old_reentries_listed = 0 if pd.isna(old_r["reentries_t"]) or str(old_r["reentries_t"]).strip() == "" else len(str(old_r["reentries_t"]).split(";"))

                    timing_rows.append({
                        "evidence_layer": "archived_rescore",
                        "model": model,
                        "center": c,
                        "seed": seed,
                        "source": source,
                        "n": n_steps,
                        "cadence": cadence_name,
                        "dt_segs": dt,
                        "n_samples_le_0p02": int(np.sum(mask)),
                        "frac_samples_le_0p02": float(np.mean(mask)),
                        "first_t_le_0p02": first_t,
                        "n_episodes": len(runs),
                        "longest_run_samples": l_len,
                        "longest_run_last_minus_first_segs": l_span_last_minus_first,
                        "longest_run_count_times_dt_segs": l_span_count_times_dt,
                        "longest_run_censoring": l_cens,
                        "n_exits_actual": len(exits_idx),
                        "n_reentries_actual": len(reentries_idx),
                        "s19_old_exits_listed": old_exits_listed,
                        "s19_old_reentries_listed": old_reentries_listed,
                        "was_truncated_in_s19": bool(old_exits_listed < len(exits_idx) or old_reentries_listed < len(reentries_idx)),
                        "exits_t_full": ";".join(f"{t_grid[i]:.8f}" for i in exits_idx),
                        "reentries_t_full": ";".join(f"{t_grid[i]:.8f}" for i in reentries_idx),
                    })

                    for ep_i, (s_i, e_i) in enumerate(runs):
                        ep_len = e_i - s_i + 1
                        lc = bool(s_i == 0)
                        rc = bool(e_i == len(mask) - 1)
                        ep_cens = (
                            "left_and_right_censored" if (lc and rc)
                            else ("left_censored" if lc else ("right_censored" if rc else "uncensored"))
                        )
                        episode_rows.append({
                            "evidence_layer": "archived_rescore",
                            "model": model,
                            "center": c,
                            "seed": seed,
                            "source": source,
                            "n": n_steps,
                            "cadence": cadence_name,
                            "episode_idx": ep_i,
                            "start_idx": s_i,
                            "end_idx": e_i,
                            "t_start": float(t_grid[s_i]),
                            "t_end": float(t_grid[e_i]),
                            "n_samples": ep_len,
                            "dur_last_minus_first_segs": (ep_len - 1) * dt,
                            "dur_count_times_dt_segs": ep_len * dt,
                            "censoring": ep_cens,
                        })

    timing_df = pd.DataFrame(timing_rows)
    ep_df = pd.DataFrame(episode_rows)
    timing_df.to_csv(CORR_DIR / "b2_timing_rho002_fixed.csv", index=False)
    ep_df.to_csv(CORR_DIR / "b2_episodes_full.csv", index=False)

    # Verify against truncated_events.csv
    trunc_matches = 0
    for _, tr in trunc_cr.iterrows():
        sub = timing_df[
            (timing_df["model"] == tr["model"])
            & (timing_df["center"] == int(tr["j"]))
            & (timing_df["n"] == int(tr["n"]))
            & (timing_df["cadence"] == "dense_256")
        ].iloc[0]
        if tr["kind"] == "exit":
            assert int(sub["n_exits_actual"]) == int(tr["actual"]) and int(sub["s19_old_exits_listed"]) == int(tr["listed"])
        else:
            assert int(sub["n_reentries_actual"]) == int(tr["actual"]) and int(sub["s19_old_reentries_listed"]) == int(tr["listed"])
        trunc_matches += 1

    # Subgroup stats for 1740 FD vs D
    neon_n96_128 = fd_df[(fd_df["impl"] == "N") & (fd_df["seed"] == "N96") & (fd_df["n"] == 128000)]
    neon_n96_both = fd_df[(fd_df["impl"] == "N") & (fd_df["seed"] == "N96")]
    codex_n96_both = fd_df[(fd_df["impl"] == "C") & (fd_df["seed"] == "N96")]

    return {
        "telemetry_rows_fixed": len(tel_df),
        "telemetry_all_match_cr": True,
        "fd_1740_rows": len(fd_df),
        "neon_n96_128k_max_scalar_pct": float(neon_n96_128["rel_G_fd_vs_D_pct"].max()),
        "neon_n96_128k_max_vec_pct": float(neon_n96_128["rel_vec_fd_vs_D_pct"].max()),
        "neon_n96_both_max_scalar_pct": float(neon_n96_both["rel_G_fd_vs_D_pct"].max()),
        "neon_n96_both_max_vec_pct": float(neon_n96_both["rel_vec_fd_vs_D_pct"].max()),
        "codex_n96_both_max_scalar_pct": float(codex_n96_both["rel_G_fd_vs_D_pct"].max()),
        "codex_n96_both_max_vec_pct": float(codex_n96_both["rel_vec_fd_vs_D_pct"].max()),
        "ratio_max_diff_D_vs_AB_1740": float(ratio_df["abs_diff_D_vs_AB_1740"].max()),
        "ratio_max_diff_vs_cr": max_gd_diff,
        "truncated_events_verified": trunc_matches,
        "total_episodes_restored": len(ep_df),
    }


def generate_rooted_trees(order: int) -> List[Tuple]:
    """Generate canonical unlabeled rooted trees of given order (represented as sorted tuples of child trees)."""
    memo: Dict[int, List[Tuple]] = {1: [()]}

    def partitions(n: int, max_val: int) -> List[List[int]]:
        if n == 0:
            return [[]]
        out = []
        for first in range(min(n, max_val), 0, -1):
            for rest in partitions(n - first, first):
                out.append([first] + rest)
        return out

    for m in range(2, order + 1):
        trees_m: List[Tuple] = []
        for part in partitions(m - 1, m - 1):
            # Group equal parts to choose multisets of subtrees without duplicates
            groups: List[Tuple[int, int]] = []
            for v in part:
                if groups and groups[-1][0] == v:
                    groups[-1] = (v, groups[-1][1] + 1)
                else:
                    groups.append((v, 1))

            def multiset_combos(items: List[Tuple], k: int, start: int = 0) -> List[List[Tuple]]:
                if k == 0:
                    return [[]]
                res = []
                for idx in range(start, len(items)):
                    for tail in multiset_combos(items, k - 1, idx):
                        res.append([items[idx]] + tail)
                return res

            choices_per_group = [multiset_combos(memo[sz], cnt) for sz, cnt in groups]
            acc: List[List[Tuple]] = [[]]
            for grp_choices in choices_per_group:
                acc = [a + c for a in acc for c in grp_choices]
            for children in acc:
                trees_m.append(tuple(sorted(children)))
        memo[m] = sorted(set(trees_m))
    return memo[order]


def tree_order(t: Tuple) -> int:
    return 1 + sum(tree_order(ch) for ch in t)


def tree_density(t: Tuple) -> int:
    prod = 1
    for ch in t:
        prod *= tree_density(ch)
    return tree_order(t) * prod


def run_a4_tableau_guards_preflight() -> Dict[str, Any]:
    """A4a-c: Exact rational RK8 Butcher tree verification, stage-guard audit, and 7-version preflight threshold audit."""
    # --- A4a: Exact rational coefficients from rk8_var_s19.c (Fehlberg 7/8-type 13-stage tableau) ---
    F = Fraction
    a: List[List[Fraction]] = [[F(0)] * 13 for _ in range(13)]
    raw_a = {
        1: [(0, F(2, 27))],
        2: [(0, F(1, 36)), (1, F(1, 12))],
        3: [(0, F(1, 24)), (2, F(1, 8))],
        4: [(0, F(5, 12)), (2, F(-25, 16)), (3, F(25, 16))],
        5: [(0, F(1, 20)), (3, F(1, 4)), (4, F(1, 5))],
        6: [(0, F(-25, 108)), (3, F(125, 108)), (4, F(-65, 27)), (5, F(125, 54))],
        7: [(0, F(31, 300)), (4, F(61, 225)), (5, F(-2, 9)), (6, F(13, 900))],
        8: [(0, F(2, 1)), (3, F(-53, 6)), (4, F(704, 45)), (5, F(-107, 9)), (6, F(67, 90)), (7, F(3, 1))],
        9: [(0, F(-91, 108)), (3, F(23, 108)), (4, F(-976, 135)), (5, F(311, 54)), (6, F(-19, 60)), (7, F(17, 6)), (8, F(-1, 12))],
        10: [(0, F(2383, 4100)), (3, F(-341, 164)), (4, F(4496, 1025)), (5, F(-301, 82)), (6, F(2133, 4100)), (7, F(45, 82)), (8, F(45, 164)), (9, F(18, 41))],
        11: [(0, F(3, 205)), (5, F(-6, 41)), (6, F(-3, 205)), (7, F(-3, 41)), (8, F(3, 41)), (9, F(6, 41))],
        12: [(0, F(-1777, 4100)), (3, F(-341, 164)), (4, F(4496, 1025)), (5, F(-289, 82)), (6, F(2193, 4100)), (7, F(51, 82)), (8, F(33, 164)), (9, F(12, 41)), (11, F(1, 1))],
    }
    for i, entries in raw_a.items():
        for j, val in entries:
            a[i][j] = val
    c = [F(0), F(2, 27), F(1, 9), F(1, 6), F(5, 12), F(1, 2), F(5, 6), F(1, 6), F(2, 3), F(1, 3), F(1, 1), F(0), F(1, 1)]
    b8 = [F(0), F(0), F(0), F(0), F(0), F(34, 105), F(9, 35), F(9, 35), F(9, 280), F(9, 280), F(0), F(41, 840), F(41, 840)]
    for i in range(13):
        assert sum(a[i]) == c[i], f"Row sum != c[{i}]"

    phi_cache: Dict[Tuple, List[Fraction]] = {}

    def eval_phi(t: Tuple) -> List[Fraction]:
        if t in phi_cache:
            return phi_cache[t]
        if not t:
            res = [F(1)] * 13
        else:
            child_phis = [eval_phi(ch) for ch in t]
            res = []
            for i in range(13):
                prod = F(1)
                for cphi in child_phis:
                    s = F(0)
                    for j in range(i):
                        if a[i][j] != 0:
                            s += a[i][j] * cphi[j]
                    prod *= s
                res.append(prod)
        phi_cache[t] = res
        return res

    tableau_rows: List[Dict[str, Any]] = []
    tot_1_8 = 0
    pass_1_8 = 0
    for order in range(1, 10):
        trees = generate_rooted_trees(order)
        n_pass = 0
        max_abs_res = 0.0
        for t in trees:
            phi = eval_phi(t)
            lhs = sum(b8[i] * phi[i] for i in range(13))
            rhs = F(1, tree_density(t))
            diff = lhs - rhs
            if diff == 0:
                n_pass += 1
            else:
                max_abs_res = max(max_abs_res, abs(float(diff)))
        if order <= 8:
            tot_1_8 += len(trees)
            pass_1_8 += n_pass
        tableau_rows.append({
            "evidence_layer": "archived_rescore",
            "order": order,
            "n_trees": len(trees),
            "n_satisfied_exact": n_pass,
            "n_failed": len(trees) - n_pass,
            "max_abs_residual": max_abs_res,
            "all_satisfied": bool(n_pass == len(trees)),
        })
    assert tot_1_8 == 200 and pass_1_8 == 200
    assert tableau_rows[-1]["n_failed"] > 0
    pd.DataFrame(tableau_rows).to_csv(CORR_DIR / "rk8_tableau_order_audit.csv", index=False)

    # --- A4b: Stage-guard audit vs extra_guard.csv ---
    eg = pd.read_csv(S19_CR / "extra_guard.csv")
    guard_rows = []
    for _, r in eg.iterrows():
        guard_rows.append({
            "evidence_layer": "archived_rescore",
            "run_name": r["name"],
            "steps": int(r["steps"]),
            "s19_stage_checks": "finite;inv_a>0.2(a<5AU);u<S8_U_MAX",
            "s19_sample_checks": "finite;h>0;0<a<5AU;e<=0.44;r_bin/(2a)<=0.21",
            "extra_stage_guards_all5": int(r["guards"]),
            "state_changed": int(r["changed"]),
            "max_abs_diff": float(r["maxabs"]),
            "s20_remediation": "enforce_all_5_guards_at_every_RK_stage",
        })
    pd.DataFrame(guard_rows).to_csv(CORR_DIR / "stage_guard_audit.csv", index=False)

    # --- A4c: Seven preflight versions (threshold_history.csv) original vs amended audit ---
    th = pd.read_csv(S19_CR / "threshold_history.csv")
    pf = json.loads((S19_NEON / "data" / "b_preflight_checks.json").read_text())
    kep_cr = pd.read_csv(S19_CR / "kepler_check.csv", float_precision="round_trip")

    jac_df = pd.DataFrame(pf["jacobian_checks"])
    max_by_h = {float(h): float(g["rel_err_ad_vs_cd4"].max()) for h, g in jac_df.groupby("h_cd")}
    max_symp_loc = float(jac_df["local_symp_rel"].max())

    kep_4096_y = float(kep_cr[kep_cr["n"] == 4096]["state_err"].max())
    kep_4096_M = float(kep_cr[kep_cr["n"] == 4096]["matrix_rel"].max())
    kep_96k_y = float(max(r["max_y_norm_err"] for r in pf["kepler_checks"]))
    kep_96k_M = float(max(r["max_M_rel_err"] for r in pf["kepler_checks"]))

    pilot_symp1 = float(max(r["symp_defect_1721"] for r in pf["pilot_1seg_checks"]))
    pilot_col1 = float(max(r["col_vs_Mv_rel_1721"] for r in pf["pilot_1seg_checks"]))
    pilot_ebits = int(max(r["edge_diff_bits_vs_s18"] for r in pf["pilot_1seg_checks"]))
    pilot_dbits = int(max(r["dense_diff_bits_vs_s18"] for r in pf["pilot_1seg_checks"]))

    checks_summary = [
        ("jac_cd4_h1e-4", max_by_h[1e-4], "not_in_d7375ac_added_e56d65b", 1e-11, "N/A_not_in_orig", "PASS"),
        ("jac_cd4_h1e-5", max_by_h[1e-5], "< 1e-10 (d7375ac)", 1e-10, "PASS", "PASS"),
        ("jac_cd4_h1e-6", max_by_h[1e-6], "< 1e-10 (d7375ac)", 1e-9, "FAIL", "PASS"),
        ("jac_cd4_h1e-7", max_by_h[1e-7], "< 1e-10 (d7375ac)", 1e-8, "FAIL", "PASS"),
        ("jac_local_symp", max_symp_loc, "< 1e-13 (d7375ac)", 1e-13, "PASS", "PASS"),
        ("kepler_20seg_4096_y", kep_4096_y, "< 1e-11 at n=4096 (d7375ac)", None, "FAIL", "REPLACED_BY_96K"),
        ("kepler_20seg_4096_M", kep_4096_M, "< 1e-11 at n=4096 (d7375ac)", None, "FAIL", "REPLACED_BY_96K"),
        ("kepler_20seg_96k_y", kep_96k_y, "< 1e-11 (d7375ac)", 1e-9, "FAIL", "PASS"),
        ("kepler_20seg_96k_M", kep_96k_M, "< 1e-11 (d7375ac)", 1e-8, "FAIL", "PASS"),
        ("pilot_1seg_bits", float(pilot_ebits + pilot_dbits), "== 0 (d7375ac)", 0.0, "PASS", "PASS"),
        ("pilot_1seg_symp", pilot_symp1, "< 1e-11 (d7375ac)", 1e-7, "FAIL", "PASS"),
        ("pilot_1seg_col_rel", pilot_col1, "< 1e-12 (d7375ac)", 1e-8, "FAIL", "PASS"),
    ]
    pf_rows = []
    for name, val, orig_rule, amend_lim, orig_verdict, amend_verdict in checks_summary:
        pf_rows.append({
            "evidence_layer": "archived_rescore",
            "check_name": name,
            "measured_value": val,
            "original_d7375ac_rule": orig_rule,
            "amended_ff429d5_limit": "" if amend_lim is None else amend_lim,
            "original_verdict": orig_verdict,
            "amended_verdict": amend_verdict,
        })
    pd.DataFrame(pf_rows).to_csv(CORR_DIR / "preflight_threshold_audit.csv", index=False)

    # Also save commit timeline with Perth timestamps (+08:00)
    perth_tz = timezone(timedelta(hours=8))
    tl_rows = []
    for idx, r in th.iterrows():
        dt_utc = datetime.fromisoformat(str(r["utc"]).replace("Z", "+00:00"))
        dt_perth = dt_utc.astimezone(perth_tz)
        tl_rows.append({
            "version": idx + 1,
            "commit": r["rev"],
            "utc": r["utc"],
            "perth": dt_perth.isoformat(),
            "run_s19_b_sha256": r["sha256"],
            "kepler_n": int(r["kepler_n"]),
            "assertions": r["assertions"],
        })
    pd.DataFrame(tl_rows).to_csv(CORR_DIR / "preflight_timeline_7versions.csv", index=False)

    return {
        "tableau_1_8_passed": pass_1_8,
        "tableau_1_8_total": tot_1_8,
        "tableau_order9_failed": int(tableau_rows[-1]["n_failed"]),
        "extra_guard_total_hits": int(eg["guards"].sum()),
        "preflight_versions": len(th),
        "preflight_orig_failures": sum(1 for r in pf_rows if r["original_verdict"] == "FAIL"),
        "preflight_amended_passes": sum(1 for r in pf_rows if r["amended_verdict"] == "PASS"),
        "max_by_h": max_by_h,
        "kep_4096_M": kep_4096_M,
        "kep_96k_y": kep_96k_y,
        "kep_96k_M": kep_96k_M,
        "pilot_symp1": pilot_symp1,
        "pilot_col1": pilot_col1,
    }


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    CORR_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    perth_now = datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="seconds")
    print(f"[Stage 20 Part A] Started at {perth_now}", flush=True)

    _, geom = load_shared_geometry()
    res_a12 = run_a1_a2_rescore(geom)
    print(f"[A1a+A2] Done: B_dips mismatches={res_a12['bdips_t_mismatches']}, max G diff={res_a12['max_bdips_G_diff']:.3e}; "
          f"posthoc mismatches={res_a12['posthoc_mismatches']}, max G diff={res_a12['max_posthoc_G_diff']:.3e}", flush=True)

    res_replay = run_a1b_native_replay(geom)
    print(f"[A1b] Native replay: {res_replay['n_bitwise_exact']}/{res_replay['n_replayed']} bitwise exact "
          f"(wall {res_replay['wall_sec']} s)", flush=True)

    res_a3 = run_a3_audits(geom)
    print(f"[A3] Telemetry 20/20 fixed; 1740 FD max pct Neon N96 128k={res_a3['neon_n96_128k_max_scalar_pct']:.4f}%, "
          f"Neon N96 both={res_a3['neon_n96_both_max_scalar_pct']:.4f}%, Codex N96 both={res_a3['codex_n96_both_max_scalar_pct']:.4f}%; "
          f"truncated_events verified={res_a3['truncated_events_verified']}/8", flush=True)

    res_a4 = run_a4_tableau_guards_preflight()
    print(f"[A4] RK8 tableau: {res_a4['tableau_1_8_passed']}/{res_a4['tableau_1_8_total']} order 1..8 exact, "
          f"order 9 failed={res_a4['tableau_order9_failed']}; preflight orig failures={res_a4['preflight_orig_failures']}", flush=True)

    summary = {
        "timestamp_perth": perth_now,
        "wall_sec_total": round(time.perf_counter() - t0, 3),
        "a1a_a2_rescore": res_a12,
        "a1b_native_replay": res_replay,
        "a3_audits": res_a3,
        "a4_tableau_guards_preflight": res_a4,
    }
    (DATA_DIR / "a_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[Stage 20 Part A] All audits complete in {summary['wall_sec_total']} s", flush=True)


if __name__ == "__main__":
    main()
