#!/usr/bin/env python3
"""Generate Stage 14 Part A Audit Figure (figures/fig1_s14_partA_audit.png)."""

from __future__ import annotations

import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE14_DIR = REPO_ROOT / "round-05" / "stage-14" / "neon"
DATA_DIR = STAGE14_DIR / "data"
FIG_DIR = STAGE14_DIR / "figures"

sys.path.insert(0, str(STAGE14_DIR / "src"))
import run_s14_a as a_mod


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    lib = a_mod.ensure_eval_lib()
    hs, ht, q64 = a_mod.load_common_history_and_edges()

    def load_dth(receiver: str, n_st: int, seed: str, add: str) -> np.ndarray:
        if receiver == "codex":
            st = np.load(a_mod.S13_CODEX_DIR / "data" / f"{seed}_{add}_{n_st}.npz")["state"].astype(np.float64)
        else:
            st = np.load(a_mod.S13_NEON_DIR / "data" / "b_states" / f"b13_{seed}_{n_st}_to_{add}.npz")["planet_edges"].astype(np.float64)
        sc = a_mod.score_edge1301_path(hs, ht, q64, st, lib)
        return np.asarray(sc["dth_post"], dtype=np.float64)

    df_did = pd.read_csv(DATA_DIR / "a1_crossover_did.csv").set_index("n_steps_seg")
    a3 = json.loads((DATA_DIR / "a3_k_sets.json").read_text())

    dth_cp96_np = load_dth("neon", 96000, "CP", "P")
    dth_np96_np = load_dth("neon", 96000, "NP", "P")
    dth_cp96_nk = load_dth("neon", 96000, "CP", "K")
    dth_cp96_cp = load_dth("codex", 96000, "CP", "P")

    dth_nk128_ck = load_dth("codex", 128000, "NK", "K")
    dth_nk128_nk = load_dth("neon", 128000, "NK", "K")

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.4,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
    })
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.0), constrained_layout=True)

    # Panel (a): Complete 2x2 Ordinary Crossover (theta_1423 & DiD)
    ax = axes[0]
    cats = ["128k CP", "128k NP", "96k CP", "96k NP"]
    x = np.arange(len(cats))
    w = 0.35
    r128 = df_did.loc[128000]
    r96 = df_did.loc[96000]
    codex_vals = [r128["theta1423_CP_Codex_P"], r128["theta1423_NP_Codex_P"],
                  r96["theta1423_CP_Codex_P"], r96["theta1423_NP_Codex_P"]]
    neon_vals = [r128["theta1423_CP_Neon_P"], r128["theta1423_NP_Neon_P"],
                 r96["theta1423_CP_Neon_P"], r96["theta1423_NP_Neon_P"]]
    codex_T = [int(r128["T_CP_Codex_P"]), int(r128["T_NP_Codex_P"]),
               int(r96["T_CP_Codex_P"]), int(r96["T_NP_Codex_P"])]
    neon_T = [int(r128["T_CP_Neon_P"]), int(r128["T_NP_Neon_P"]),
              int(r96["T_CP_Neon_P"]), int(r96["T_NP_Neon_P"])]

    b1 = ax.bar(x - w / 2, [-v for v in codex_vals], width=w, color="#1f77b4", edgecolor="0.25", lw=0.6, label="Codex DOP853 plain (P)")
    b2 = ax.bar(x + w / 2, [-v for v in neon_vals], width=w, color="#ff7f0e", edgecolor="0.25", lw=0.6, label="Neon RK8 plain (P)")
    ax.axhline(180.0, color="crimson", ls="--", lw=1.3, label="$180^\\circ$ crossing threshold")
    ax.axvline(1.5, color="0.5", ls=":", lw=1.0)

    for bars, ts in ((b1, codex_T), (b2, neon_T)):
        for bar, tv in zip(bars, ts):
            h = bar.get_height()
            col = "#b30000" if tv != 1423 else "0.15"
            wt = "bold" if tv != 1423 else "normal"
            ax.text(bar.get_x() + bar.get_width() / 2.0, h + 3.0, f"{tv}\n({h:.1f}°)",
                    ha="center", va="bottom", fontsize=7.2, color=col, fontweight=wt)

    ax.text(0.5, 250.0, "128k DiD (NP−CP):\n+1 seg / +104.08°", ha="center", va="top", fontsize=7.7,
            bbox=dict(boxstyle="round,pad=0.25", fc="#f0f7ff", ec="#1f77b4", lw=0.7))
    ax.text(2.5, 250.0, "96k DiD (NP−CP):\n−3 segs / −135.56°", ha="center", va="top", fontsize=7.7,
            bbox=dict(boxstyle="round,pad=0.25", fc="#fff4ec", ec="#d62728", lw=0.7))

    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylim(0, 265)
    ax.set_title(r"(a) A1 Complete 2×2 Ordinary Crossover ($-\Delta\theta_{1423}$)")
    ax.set_ylabel(r"$-\Delta\theta_{\mathrm{out}}$ at edge 1423 (deg, $>180^\circ \Rightarrow T=1423$)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    # Panel (b): A2 Closer Starts Counterexample (96k Neon P: CP vs NP)
    ax = axes[1]
    edges = np.arange(1420, 1429)
    idx = edges - 1301
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, alpha=0.85, label="$-180^\\circ$ threshold")
    ax.axvline(1423, color="0.55", ls=":", lw=1.0)
    ax.axvline(1426, color="#d62728", ls=":", lw=1.0)
    ax.plot(edges, dth_cp96_np[idx], color="#d62728", lw=2.3, marker="D", ms=4.8, label="Neon 96k P from CP (T=1426)")
    ax.plot(edges, dth_np96_np[idx], color="#1f77b4", lw=2.1, marker="o", ms=4.2, label="Neon 96k P from NP (T=1423)")
    ax.plot(edges, dth_cp96_nk[idx], color="#2ca02c", lw=1.7, ls="--", label="Neon 96k K from CP (T=1423)")
    ax.plot(edges, dth_cp96_cp[idx], color="#ff7f0e", lw=1.5, ls="-.", label="Codex 96k P from CP (T=1423)")

    ax.annotate(
        "Edge 1301 CP vs NP:\n$\\Delta q = 3.603\\times 10^{-12}$ AU\n$\\Delta p = 1.644\\times 10^{-10}$ AU/yr\n$\\Rightarrow$ 3-seg gap (46.49 yr)",
        xy=(1426, dth_cp96_np[1426 - 1301]),
        xytext=(1423.8, -112.0),
        fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec="#d62728", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0),
    )
    ax.set_title("(b) A2 Closer-Starts Counterexample (96k, Edges 1420–1428)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1420, 1428)
    ax.set_ylim(-365, 10)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    # Panel (c): A3 Compensation Limits (128k NK K-to-K winding divergence 1415..1500)
    ax = axes[2]
    edges_c = np.arange(1415, 1501)
    idx_c = edges_c - 1301
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.0, alpha=0.8)
    ax.axvline(1423, color="0.5", ls=":", lw=1.0)
    ax.plot(edges_c, dth_nk128_ck[idx_c], color="#1f77b4", lw=2.1, label="Codex 128k K from NK (1500: $-988.8^\\circ$)")
    ax.plot(edges_c, dth_nk128_nk[idx_c], color="#2ca02c", lw=2.1, label="Neon 128k K from NK (1500: $-1817.3^\\circ$)")
    ax.fill_between(edges_c, dth_nk128_ck[idx_c], dth_nk128_nk[idx_c], color="#1f77b4", alpha=0.10)

    ax.annotate(
        "Edge 1500:\nUnwrapped diff = 828.49°\n(2.30 turns)\nCircular dist = 108.49°",
        xy=(1500, 0.5 * (dth_nk128_ck[-1] + dth_nk128_nk[-1])),
        xytext=(1456, -1620),
        fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.25", fc="#f4f8ff", ec="#1f77b4", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
    )
    s6, s8, s16 = a3["sets"]
    box_txt = (
        "Edge-1423 K spreads:\n"
        f"• Orig 6 K→K: {s6['spread_1423_deg']:.2f}°\n"
        f"• All 8 K→K: {s8['spread_1423_deg']:.2f}°\n"
        f"• All 16 →K: {s16['spread_1423_deg']:.2f}°\n"
        f"• Min overshoot: {s16['min_overshoot_past_neg180_deg']:.2f}°"
    )
    ax.text(1417, -960, box_txt, fontsize=7.4, va="top",
            bbox=dict(boxstyle="round,pad=0.28", fc="#f6fbf6", ec="#2ca02c", lw=0.8))

    ax.set_title("(c) A3 Compensation Boundaries (128k NK K→K, 1415–1500)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1415, 1502)
    ax.set_ylim(-1950, 50)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    out_png = FIG_DIR / "fig1_s14_partA_audit.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s14_a] Saved {out_png}")


if __name__ == "__main__":
    main()
