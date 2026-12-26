"""
Round 05 Stage 6 (Part 1, Neon Independent) — Publication Figure for Group 4 Native IAS15 Adjudication.
"""

from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S6_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S6_DATA = os.path.join(S6_DIR, "data")
S6_FIG = os.path.join(S6_DIR, "figures")

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.3,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.28,
})


def main() -> None:
    df_d = pd.read_csv(os.path.join(S6_DATA, "s6_p1_restarted_dense_4pairs.csv"))
    df_s = pd.read_csv(os.path.join(S6_DATA, "s6_p1_static_dense_control.csv"))
    df_c = pd.read_csv(os.path.join(S6_DATA, "s6_p1_group4_critical_windows_adjudication.csv"))
    df_p = pd.read_csv(os.path.join(S6_DATA, "s6_p1_persistence_4pairs_and_static.csv"))
    summ = json.load(open(os.path.join(S6_DATA, "s6_p1_group4_summary.json")))

    fig, axes = plt.subplots(1, 3, figsize=(15.8, 5.0), constrained_layout=True)

    # Panel A: Zoomed Pre-Unlock Trajectory for Group 4 (IAS15 -1e-10) & WHFast -1e-10 Counterexample + Static
    ax = axes[0]
    g4 = df_d[(df_d["pair"] == "ias15_minus1e10") & (df_d["segment"] >= 1335)].sort_values("segment")
    wm = df_d[(df_d["pair"] == "whfast_dt_minus1e10") & (df_d["segment"] >= 1335)].sort_values("segment")
    st = df_s[df_s["segment"] >= 1335].sort_values("segment")

    ax.plot(g4["t_start_yr"] / 1e3, g4["G_pct"], "-o", color="#2ca02c", ms=4.8, lw=1.7, label="Group 4: IAS15 −1e-10 (native)")
    ax.plot(wm["t_start_yr"] / 1e3, wm["G_pct"], "--s", color="#ff7f0e", ms=4.5, lw=1.5, label="Counterexample: WHFast dt −1e-10")
    ax.plot(st["t_start_yr"] / 1e3, st["G_pct"], ":", color="#666666", lw=1.6, label="Static 4-body dense (≤8.9e-5%)")
    ax.axhline(1.0, color="#d62728", ls="--", lw=1.3, label="G = 1.0% threshold")
    ax.axvline(21.1222, color="#2ca02c", ls=":", lw=1.2, alpha=0.8)
    ax.axvline(21.0912, color="#ff7f0e", ls=":", lw=1.2, alpha=0.8)

    ax.annotate("seg 1344\n1.18%", xy=(20.8278, 1.18), xytext=(20.75, 4.2),
                arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.0), fontsize=8.0, color="#1b5e20", ha="center")
    ax.annotate("seg 1356 dip\n0.98% (IAS15)\n0.068% (WHFast)", xy=(21.0137, 0.068), xytext=(20.84, 0.008),
                arrowprops=dict(arrowstyle="->", color="#cc5500", lw=1.0), fontsize=7.8,
                bbox=dict(boxstyle="round,pad=0.22", fc="#fff8e1", ec="#ff7f0e"))
    ax.annotate("1357–1361:\n5 consecutive\n(ends 11 yr pre-cut)", xy=(21.0912, 21.62), xytext=(20.92, 16.0),
                arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.0), fontsize=7.8,
                bbox=dict(boxstyle="round,pad=0.22", fc="#e8f5e9", ec="#2ca02c"))

    ax.set_yscale("log")
    ax.set_ylim(2e-5, 55)
    ax.set_xlim(20.68, 21.15)
    ax.set_xlabel("20-yr Window Start Time (kyr)")
    ax.set_ylabel("Co-Rotating Profile Difference G (%)")
    ax.set_title("(A) Native IAS15 Group 4 vs WHFast −1e-10 Dip")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.92)

    # Panel B: 8 Critical Windows Numerical Replication Audit (Log Discrepancy in Percentage Points)
    ax = axes[1]
    segs = df_c["segment"].astype(str).tolist()
    xb = np.arange(len(segs))
    w = 0.26
    d_64 = np.maximum(df_c["abs_diff_vs_dense64k_pp"].to_numpy(), 1e-12)
    d_dp = np.maximum(df_c["abs_diff_vs_dop853_pp"].to_numpy(), 1e-12)
    d_rc = np.maximum(df_c["abs_diff_rest_vs_cont_pp"].to_numpy(), 1e-12)

    ax.bar(xb - w, d_64, width=w, color="#1f77b4", edgecolor="black", lw=0.45, label="|Native IAS15 − dense64k|")
    ax.bar(xb, d_dp, width=w, color="#2ca02c", edgecolor="black", lw=0.45, label="|Native IAS15 − DOP853|")
    ax.bar(xb + w, d_rc, width=w, color="#9467bd", edgecolor="black", lw=0.45, label="|Restarted − Continuous IAS15|")
    ax.axhline(0.01, color="#d62728", ls="--", lw=1.5, label="Frozen 0.01 pp tolerance")

    ax.set_yscale("log")
    ax.set_ylim(1e-12, 0.25)
    ax.set_xticks(xb)
    ax.set_xticklabels(segs)
    ax.set_xlabel("Archived Segment Boundary Index")
    ax.set_ylabel("Absolute Difference |ΔG| (percentage points)")
    ax.set_title("(B) Critical 8-Window Accuracy (8/8 Pass & Class Match)")
    ax.text(0.03, 0.96,
            f"Max vs dense64k: {summ['max_abs_diff_vs_dense64k_pp']:.2e} pp\n"
            f"Max vs DOP853:   {summ['max_abs_diff_vs_dop853_pp']:.2e} pp\n"
            f"Rest vs Cont:    {summ['max_abs_diff_restarted_vs_continuous_pp']:.2e} pp\n"
            f"seg 1356 (ε=1e-11, dt=0.001): 0.9816%",
            transform=ax.transAxes, va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#bbb", alpha=0.92))
    ax.legend(loc="lower right", fontsize=7.3, framealpha=0.92)

    # Panel C: Persistence Sensitivity Across Pre-Unlock Buffers {0, 15.5, 50, 100} yr (All 4 Migrating Pairs)
    ax = axes[2]
    pairs = ["ias15_minus1e10", "whfast_dt_minus1e10", "ias15_plus1e10", "whfast_dt_plus1e10"]
    plabs = ["IAS15 −1e-10\n(Group 4)", "WHFast −1e-10\n(Counterex.)", "IAS15 +1e-10", "WHFast +1e-10"]
    bufs = [0.0, 15.5, 50.0, 100.0]
    blabs = ["0 yr", "15.5 yr", "50 yr", "100 yr"]

    # Encode 4-level persistence score per (pair, buffer):
    # 0 = no hit, 1 = any_hit only, 2 = three_disjoint only, 3 = both three_disjoint & five_consecutive
    mat = np.zeros((len(pairs), len(bufs)), dtype=int)
    ann = [["" for _ in bufs] for _ in pairs]
    for i, pr in enumerate(pairs):
        for j, bf in enumerate(bufs):
            row = df_p[(df_p["pair"] == pr) & (df_p["buffer_yr"] == bf)].iloc[0]
            a, d3, f5 = int(row["any_hit_count"]), int(row["three_disjoint_count"]), int(row["five_consecutive_count"])
            if f5 > 0:
                mat[i, j] = 3
            elif d3 > 0:
                mat[i, j] = 2
            elif a > 0:
                mat[i, j] = 1
            else:
                mat[i, j] = 0
            ann[i][j] = f"any:{a}\n3d:{d3} | 5c:{f5}"

    cmap = matplotlib.colors.ListedColormap(["#f0f0f0", "#fff3cd", "#ffe0b2", "#c8e6c9"])
    ax.imshow(mat, cmap=cmap, vmin=0, vmax=3, aspect="auto")
    for i in range(len(pairs)):
        for j in range(len(bufs)):
            ax.text(j, i, ann[i][j], ha="center", va="center", fontsize=8.0, fontweight="bold", color="#222")
    ax.set_xticks(np.arange(len(bufs)))
    ax.set_xticklabels(blabs)
    ax.set_yticks(np.arange(len(pairs)))
    ax.set_yticklabels(plabs, fontsize=8.5)
    ax.set_xlabel("Pre-Unlock Safety Buffer B")
    ax.set_title("(C) Persistence Matrix (Static = 0/0/0 at All B)")
    ax.grid(False)
    for k in range(len(pairs) - 1):
        ax.axhline(k + 0.5, color="#888", lw=0.8)
    for k in range(len(bufs) - 1):
        ax.axvline(k + 0.5, color="#888", lw=0.8)

    fig.savefig(os.path.join(S6_FIG, "fig1_group4_native_ias15_adjudication.png"), bbox_inches="tight")
    plt.close(fig)
    print("Generated fig1_group4_native_ias15_adjudication.png cleanly!")


if __name__ == "__main__":
    main()
