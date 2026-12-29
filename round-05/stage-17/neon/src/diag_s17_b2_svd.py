#!/usr/bin/env python3
"""
Supplementary post-hoc SVD & early-segment quality-gate diagnostic for Stage 17 Part B2.
Strictly read-only with respect to all preregistered Part B outputs (run_s17_b.py & rk8_s17b.c remain sealed).
"""

from __future__ import annotations

import math
from pathlib import Path
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[4]
S17_SHARED = REPO_ROOT / "round-05" / "stage-17" / "shared"
S15_SHARED = REPO_ROOT / "round-05" / "stage-15" / "shared"
DATA_DIR = REPO_ROOT / "round-05" / "stage-17" / "neon" / "data"

G_ASTRO = float.fromhex("0x1.3bd3cc9be45dep+5")
R0 = 0.3
V0 = 2.0 * math.pi / math.sqrt(R0)
SC = np.array([R0, R0, V0, V0], dtype=np.float64)


def elem_at_1720(y: np.ndarray, bc: np.ndarray):
    q = y[:2] - bc[:2]
    p = y[2:] - bc[2:]
    r = math.hypot(q[0], q[1])
    v2 = p[0] * p[0] + p[1] * p[1]
    inv_a = 2.0 / r - v2 / G_ASTRO
    a = 1.0 / inv_a
    h = q[0] * p[1] - q[1] * p[0]
    ex = (p[1] * h) / G_ASTRO - q[0] / r
    ey = -(p[0] * h) / G_ASTRO - q[1] / r
    eta = math.sqrt(max(1.0 - ex * ex - ey * ey, 0.0))
    beta = 1.0 / (1.0 + eta)
    Se = (q[0] * p[0] + q[1] * p[1]) / math.sqrt(G_ASTRO * a)
    lam = math.atan2(q[1] * inv_a + ey + beta * Se * ex, q[0] * inv_a + ex - beta * Se * ey) - Se
    return a, ex, ey, lam


def main() -> None:
    starts = np.frombuffer((S17_SHARED / "starts.bin").read_bytes(), dtype="<f8").reshape(8, 4)
    a15 = np.fromfile(S15_SHARED / "anchors.bin", dtype="<f8").reshape(-1, 3, 4, 2)
    bc1720 = 0.5 * (a15[220 * 65, 0, :, 0] + a15[220 * 65, 1, :, 0])

    # 1. SVD alignment & 1720 orbital-element gap diagnostic
    svd_rows = []
    for seed, iC, iN in [("C128", 0, 1), ("N96", 2, 3)]:
        delta = (starts[iC] - starts[iN]) / SC
        dnorm = float(np.linalg.norm(delta))
        v = delta / dnorm
        aC, exC, eyC, lamC = elem_at_1720(starts[iC], bc1720)
        aN, exN, eyN, lamN = elem_at_1720(starts[iN], bc1720)
        da = abs(aC - aN)
        de = math.hypot(exC - exN, eyC - eyN)
        dlam_deg = abs(math.degrees(math.atan2(math.sin(lamC - lamN), math.cos(lamC - lamN))))
        for source in ("C", "N"):
            for n in (96000, 128000):
                for eps_str in ("1e-08", "1e-07"):
                    M = np.zeros((4, 4), dtype=np.float64)
                    for j, ax in enumerate(["x", "y", "px", "py"]):
                        ep = np.load(DATA_DIR / "b2_states" / f"{seed}_1720_{source}_{ax}_{eps_str}_p_{n}.npz", allow_pickle=False)["planet_edges"]
                        em = np.load(DATA_DIR / "b2_states" / f"{seed}_1720_{source}_{ax}_{eps_str}_m_{n}.npz", allow_pickle=False)["planet_edges"]
                        dz_in = float((ep[0, j] - em[0, j]) / SC[j])
                        M[:, j] = ((ep[-1] - em[-1]) / SC) / dz_in
                    _, sv, Vt = np.linalg.svd(M)
                    proj = np.abs(Vt @ v)
                    contrib = sv * proj
                    svd_rows.append({
                        "seed": seed, "source": source, "steps_per_seg": n, "epsilon": float(eps_str),
                        "delta_1720_norm": dnorm,
                        "abs_da_1720_au": da, "rel_da_1720": da / aC,
                        "de_vec_1720": de, "abs_dlam_1720_deg": dlam_deg,
                        "sigma_1": float(sv[0]), "sigma_2": float(sv[1]),
                        "sigma_3": float(sv[2]), "sigma_4": float(sv[3]),
                        "proj_1": float(proj[0]), "proj_2": float(proj[1]),
                        "proj_3": float(proj[2]), "proj_4": float(proj[3]),
                        "contrib_1": float(contrib[0]), "contrib_2": float(contrib[1]),
                        "contrib_3": float(contrib[2]), "contrib_4": float(contrib[3]),
                        "G_from_svd": float(np.linalg.norm(contrib)),
                        "det_M": float(np.linalg.det(M)),
                    })
    df_svd = pd.DataFrame(svd_rows)
    df_svd.to_csv(DATA_DIR / "b2_svd_diagnostic.csv", index=False)

    # 2. Edge-by-edge quality gate pass tracker across 1721..1740
    df_e = pd.read_csv(DATA_DIR / "b2_response_all_edges.csv")
    early_rows = []
    for seed in ("C128", "N96"):
        for source in ("C", "N"):
            for edge in range(1721, 1741):
                sub = df_e[(df_e["seed"] == seed) & (df_e["source"] == source) & (df_e["edge"] == edge)]
                s_sz, g_sz, s_gr, g_gr = [], [], [], []
                for n in (96000, 128000):
                    sn = sub[sub["steps_per_seg"] == n]
                    s_sz.append(float(sn["S_rms_gain"].max() / sn["S_rms_gain"].min()))
                    g_sz.append(float(sn["G_dir_gain"].max() / sn["G_dir_gain"].min()))
                for eps in (1e-8, 1e-7):
                    se = sub[np.isclose(sub["epsilon"], eps)]
                    s_gr.append(float(se["S_rms_gain"].max() / se["S_rms_gain"].min()))
                    g_gr.append(float(se["G_dir_gain"].max() / se["G_dir_gain"].min()))
                max_mid = float(sub["max_axis_mid_ratio"].max())
                max_res = float(sub["recon_residual"].max())
                res_1e8 = float(sub[np.isclose(sub["epsilon"], 1e-8)]["recon_residual"].max())
                res_1e7 = float(sub[np.isclose(sub["epsilon"], 1e-7)]["recon_residual"].max())
                p_mid = max_mid <= 0.10
                p_sz = max(s_sz) <= 1.10 and max(g_sz) <= 1.10
                p_gr = max(s_gr) <= 1.10 and max(g_gr) <= 1.10
                p_rec = max_res <= 0.20
                early_rows.append({
                    "seed": seed, "source": source, "edge": edge,
                    "S_1e8_128k": float(sub[(sub["steps_per_seg"] == 128000) & np.isclose(sub["epsilon"], 1e-8)]["S_rms_gain"].iloc[0]),
                    "G_1e8_128k": float(sub[(sub["steps_per_seg"] == 128000) & np.isclose(sub["epsilon"], 1e-8)]["G_dir_gain"].iloc[0]),
                    "G_1e7_128k": float(sub[(sub["steps_per_seg"] == 128000) & np.isclose(sub["epsilon"], 1e-7)]["G_dir_gain"].iloc[0]),
                    "S_size_ratio": max(s_sz), "G_size_ratio": max(g_sz),
                    "S_grid_ratio": max(s_gr), "G_grid_ratio": max(g_gr),
                    "max_mid": max_mid, "recon_1e8": res_1e8, "recon_1e7": res_1e7,
                    "pass_all_gates": bool(p_mid and p_sz and p_gr and p_rec),
                    "pass_1e8_only_recon_0p20": bool(p_mid and p_gr and res_1e8 <= 0.20),
                })
    df_early = pd.DataFrame(early_rows)
    df_early.to_csv(DATA_DIR / "b2_early_gates_edges.csv", index=False)

    print("=== B1 C128 1720 step_count (top rows) ===")
    df_c = pd.read_csv(DATA_DIR / "b1_contrasts.csv")
    print(df_c[(df_c["seed"] == "C128") & (df_c["start_seg"] == 1720) & (df_c["contrast_type"] == "step_count_128k_minus_96k")][
        ["fixed_factor", "window", "end_d4_norm", "rms_d4_256", "peak_abs_dth_can_deg", "peak_dth_can_edge", "peak_abs_dlam_p_deg", "peak_abs_da_au", "peak_de_vec"]
    ].to_string(index=False))

    print("\n=== SVD ALIGNMENT AT 1740 (128k) ===")
    print(df_svd[df_svd["steps_per_seg"] == 128000][
        ["seed", "source", "epsilon", "abs_da_1720_au", "rel_da_1720", "proj_1", "contrib_1", "contrib_2", "contrib_3", "contrib_4", "G_from_svd", "det_M"]
    ].to_string(index=False))

    print("\n=== N96 EARLY GATES (source C) ===")
    print(df_early[(df_early["seed"] == "N96") & (df_early["source"] == "C")][
        ["edge", "S_1e8_128k", "G_1e8_128k", "G_1e7_128k", "G_size_ratio", "recon_1e8", "recon_1e7", "pass_all_gates", "pass_1e8_only_recon_0p20"]
    ].to_string(index=False))

    print("\n=== N96 EARLY GATES (source N) ===")
    print(df_early[(df_early["seed"] == "N96") & (df_early["source"] == "N")][
        ["edge", "S_1e8_128k", "G_1e8_128k", "G_1e7_128k", "G_size_ratio", "recon_1e8", "recon_1e7", "pass_all_gates", "pass_1e8_only_recon_0p20"]
    ].to_string(index=False))


if __name__ == "__main__":
    main()
