"""Generate Stage 11 Part 2 publication figures (fig2 phase landscape & controls; fig3 mechanistic traceability)."""

from __future__ import annotations

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S11_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S11_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
P1_STATES_DIR = os.path.join(DATA_DIR, "p1_states")
FIG_DIR = os.path.join(S11_DIR, "figures")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s11_p1 import SEG_START, load_p09_joined, score_outer_s11  # noqa: E402


def _cap(edge: int, cap: float = 1514.0) -> float:
    return float(edge) if edge > 0 else cap


def plot_fig2() -> str:
    d = pd.read_csv(os.path.join(DATA_DIR, "p2_switch_diagnostics.csv"))

    plt.rcParams.update({
        "font.size": 9.4,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.4,
        "legend.fontsize": 7.7,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    fig, axes = plt.subplots(1, 2, figsize=(16.4, 5.8), dpi=180, gridspec_kw={"width_ratios": [1.38, 1.0]})

    # --- Panel A: High-res timing landscape across [0.4970, 0.5030] ---
    ax = axes[0]
    p2a = d[d["block"].isin(["P2A_scan", "P2A_holdout", "P2A_bisect"])].sort_values("dt_from_m050_days")

    # Shaded windows
    ax.axvspan(-8.6, 0.2, color="#1f77b4", alpha=0.10, label="Locked Window #1 (5/5 conv.)")
    ax.axvspan(2.6, 8.7, color="#d62728", alpha=0.09, label="Crossing Channel (4/4 conv.)")
    ax.axvspan(11.1, 14.55, color="#1f77b4", alpha=0.14, label="Locked Window #2 (3/3 conv.)")
    ax.axhline(1384, color="#444444", ls=":", lw=1.2, label="Paired base control (1384)")
    ax.axhline(1500, color="#222222", ls="--", lw=1.0, label="Cutoff 1500 (locked >1500)")

    dt = p2a["dt_from_m050_days"].values
    y96 = [_cap(int(v)) for v in p2a["T_rk8_96k"].values]
    y128 = [_cap(int(v)) for v in p2a["T_rk8_128k"].values]

    ax.plot(dt, y128, color="#d62728", lw=1.1, alpha=0.50, zorder=2)
    ax.scatter(dt - 0.14, y96, marker="s", s=38, color="#1f77b4", alpha=0.88, zorder=4, label="rk8_96k")
    ax.scatter(dt + 0.14, y128, marker="^", s=44, color="#d62728", alpha=0.90, zorder=5, label="rk8_128k")

    # Highlight rk8_160k tightest bracket endpoints & held-out diamonds
    sub160 = p2a[p2a["T_rk8_160k"] != -999]
    ax.scatter(sub160["dt_from_m050_days"], [_cap(int(v)) for v in sub160["T_rk8_160k"]],
               marker="*", s=135, color="#e6ab02", edgecolors="#222222", lw=0.7, zorder=7, label="rk8_160k (8.5-hr bracket)")

    # Highlight split points
    spl = p2a[p2a["status_96_128"] == "unresolved_split"]
    for _, r in spl.iterrows():
        x0 = float(r["dt_from_m050_days"])
        ax.plot([x0, x0], [_cap(int(r["T_rk8_96k"])), _cap(int(r["T_rk8_128k"]))], color="#7570b3", lw=2.0, ls="-", zorder=3)

    ax.annotate("Unresolved splits:\n0.4970 (>1500/1433)\n0.4980 (1434/1406)",
                xy=(-11.32, 1420), xytext=(-17.2, 1363), fontsize=7.3, color="#542788",
                bbox=dict(boxstyle="round,pad=0.22", fc="#f7f4fb", ec="#b2abd2"),
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#542788"))
    ax.annotate("U-shaped trough\n1459 -> 1381 -> 1376 -> 1380",
                xy=(7.08, 1376), xytext=(-2.6, 1360), fontsize=7.4, fontweight="bold", color="#b2182b",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#b2182b"))
    ax.annotate("8.49-hr cliff (3/3):\n.5025625 (>1500) -> .5026250 (1386)",
                xy=(14.86, 1386), xytext=(2.8, 1468), fontsize=7.5, fontweight="bold", color="#996b00",
                bbox=dict(boxstyle="round,pad=0.24", fc="#fffbe6", ec="#e6ab02"),
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#996b00"))
    ax.annotate("1416", xy=(15.57, 1416), xytext=(15.9, 1430), fontsize=7.3, color="#333333")
    ax.annotate("1375", xy=(16.98, 1375), xytext=(15.4, 1358), fontsize=7.5, fontweight="bold", color="#b2182b",
                arrowprops=dict(arrowstyle="->", lw=0.75, color="#b2182b"))

    ax.set_xlim(-18.2, 18.2)
    ax.set_ylim(1350, 1538)
    ax.set_xlabel("Switch Timing Offset Relative to m = 0.500 (days)")
    ax.set_ylabel("First Crossing Edge T")
    ax.set_title("A. Disjoint Converged Windows & 8.49-Hour Cliff Across [-17 d, +17 d]")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=4, frameon=True, framealpha=0.95, fontsize=7.2)

    # --- Panel B: 3-Way Mechanistic Disentanglement & +/-1 Planet-Orbit Recurrence ---
    ax = axes[1]
    ax.axhline(1384, color="#444444", ls=":", lw=1.2)
    ax.axhline(1500, color="#222222", ls="--", lw=1.0)
    ax.axvline(5.6, color="#666666", ls="-.", lw=1.0)

    ctrl_order = [
        ("scan_m5000", "w=0\n.500"),
        ("scan_m5030", "w=0\n.503"),
        ("smooth_w0002_m0500", "w=.002\n.500"),
        ("smooth_w0002_m0503", "w=.002\n.503"),
        ("smooth_w002_m0500", "w=.02\n.500"),
        ("smooth_w002_m0503", "w=.02\n.503"),
        ("step_m04925", "-42.5d\n.4925"),
        ("step_m05075", "+42.5d\n.5075"),
        ("step_m05105", "+59.4d\n.5105"),
    ]
    xs = np.array([0.0, 0.85, 2.0, 2.85, 4.0, 4.85, 6.3, 7.25, 8.2])
    d_idx = d.set_index("arm")
    y96_c = [_cap(int(d_idx.loc[a, "T_rk8_96k"])) for a, _ in ctrl_order]
    y128_c = [_cap(int(d_idx.loc[a, "T_rk8_128k"])) for a, _ in ctrl_order]

    # Pair connectors for 17-day shifts
    for i0, i1, col in ((0, 1, "#d62728"), (2, 3, "#1f77b4"), (4, 5, "#1b7837")):
        ax.plot([xs[i0], xs[i1]], [y128_c[i0], y128_c[i1]], color=col, lw=2.0, alpha=0.75, zorder=3)

    ax.scatter(xs - 0.09, y96_c, marker="s", s=42, color="#1f77b4", zorder=5, label="rk8_96k (7/7 exact)")
    ax.scatter(xs + 0.09, y128_c, marker="^", s=48, color="#d62728", zorder=6, label="rk8_128k (7/7 exact)")

    ax.text(0.42, 1445, "<-125 segs\n(17d cliff)", ha="center", fontsize=7.3, fontweight="bold", color="#b2182b")
    ax.text(2.42, 1490, "11.3d smooth\n(Delta-v=0):\ncliff ERASED!", ha="center", va="top", fontsize=7.3, fontweight="bold", color="#1f77b4",
            bbox=dict(boxstyle="round,pad=0.2", fc="#eef5fb", ec="#9ecae1"))
    ax.text(4.42, 1425, "+13 segs\n(opposite\nsign!)", ha="center", fontsize=7.3, fontweight="bold", color="#1b7837")
    ax.text(7.25, 1455, "1391\n(similar psi_10\nto locked .4985!)", ha="center", fontsize=7.1, color="#333333",
            bbox=dict(boxstyle="round,pad=0.2", fc="#f7f7f7", ec="#cccccc"))
    ax.annotate("", xy=(8.2, 1394), xytext=(7.8, 1435), arrowprops=dict(arrowstyle="->", lw=0.75, color="#555555"))

    ax.text(2.4, 1529, "17-Day Pair (.500 vs .503) Across Switch Widths", ha="center", fontsize=7.6, color="#333333")
    ax.text(7.25, 1529, "+/-1 Orbit Steps", ha="center", fontsize=7.6, color="#333333")

    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for _, lbl in ctrl_order], fontsize=7.2)
    ax.set_ylim(1350, 1540)
    ax.set_ylabel("First Crossing Edge T")
    ax.set_title("B. Mechanistic Controls: Velocity Jump vs Localized Phase")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.6)

    fig.suptitle("Stage 11 Part 2 (V1 Phase 9, Edge 1300): Fine Phase-Window Structure & Disentanglement Controls",
                 fontsize=11.5, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0.055, 1, 0.945])
    os.makedirs(FIG_DIR, exist_ok=True)
    out = os.path.join(FIG_DIR, "fig2_s11_p2_phase_windows.png")
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def plot_fig3() -> str:
    full_s, full_t, _ = load_p09_joined()
    d = pd.read_csv(os.path.join(DATA_DIR, "p2_switch_diagnostics.csv"))

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.4,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.6,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    fig, axes = plt.subplots(2, 2, figsize=(15.4, 9.6), dpi=180)
    segs = np.arange(SEG_START, 1501)

    def _load_dth(path: str) -> np.ndarray:
        z = np.load(path)
        return score_outer_s11(full_s, full_t, z["states"], z["time"], SEG_START)["dth_post"]

    # --- Panel A: Long-term outer angle across 8.49-hr cliff & smooth controls ---
    ax = axes[0, 0]
    traces = [
        (os.path.join(P1_STATES_DIR, "p1_1300_base_rk8_128k.npz"), "base (1384)", "#222222", "-", 1.7),
        (os.path.join(STATES_DIR, "p2_1300_scan_m5000_rk8_128k.npz"), "step .5000 (>1500)", "#1f77b4", "--", 1.5),
        (os.path.join(STATES_DIR, "p2_1300_scan_m5030_rk8_128k.npz"), "step .5030 (1375)", "#d62728", "-", 1.6),
        (os.path.join(STATES_DIR, "p2_1300_bisect_m5025625_rk8_128k.npz"), "bisect .5025625 (>1500)", "#17becf", "--", 1.5),
        (os.path.join(STATES_DIR, "p2_1300_bisect_m5026250_rk8_128k.npz"), "bisect .5026250 (1386, +8.5h)", "#e6ab02", "-", 1.7),
        (os.path.join(STATES_DIR, "p2_1300_smooth_w0002_m0503_rk8_128k.npz"), "smooth w=.002 .503 (>1500)", "#2ca02c", ":", 1.8),
        (os.path.join(STATES_DIR, "p2_1300_smooth_w002_m0500_rk8_128k.npz"), "smooth w=.02 .500 (1389)", "#9467bd", "-", 1.4),
        (os.path.join(STATES_DIR, "p2_1300_smooth_w002_m0503_rk8_128k.npz"), "smooth w=.02 .503 (1402)", "#8c564b", "-", 1.4),
    ]
    dth_map = {}
    for path, lbl, col, ls, lw in traces:
        y = _load_dth(path)
        dth_map[lbl] = y
        ax.plot(segs, y, color=col, ls=ls, lw=lw, label=lbl)
    ax.axhline(-180, color="#b2182b", ls="--", lw=0.9, alpha=0.8)
    ax.axhline(+180, color="#b2182b", ls="--", lw=0.9, alpha=0.8)
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-580, 250)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("Unwrapped Outer Angle Offset (deg)")
    ax.set_title("A. Outer-Angle Trajectories Across 8.49-hr Cliff & Smooth Controls (128k)")
    ax.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.92, fontsize=7.0)

    # --- Panel B: Pairwise angular divergence growth (log) ---
    ax = axes[0, 1]
    pairs = [
        ("bisect .5025625 (>1500)", "bisect .5026250 (1386, +8.5h)", "#e6ab02", "-", 1.8, "8.49-hr cliff (.5025625 vs .5026250)"),
        ("step .5030 (1375)", "smooth w=.002 .503 (>1500)", "#2ca02c", "-", 1.8, "11.3d smoothing at .503 (w=0 vs w=.002)"),
        ("step .5000 (>1500)", "step .5030 (1375)", "#d62728", "--", 1.5, "17-day step cliff (.500 vs .503)"),
        ("smooth w=.02 .500 (1389)", "smooth w=.02 .503 (1402)", "#9467bd", "-.", 1.5, "17-day smooth w=.02 (.500 vs .503)"),
    ]
    for k1, k2, col, ls, lw, lbl in pairs:
        ad = np.maximum(np.abs(dth_map[k1] - dth_map[k2]), 1e-6)
        ax.semilogy(segs[1:], ad[1:], color=col, ls=ls, lw=lw, label=lbl)
    for thr, txt in ((1.0, "1 deg"), (10.0, "10 deg"), (90.0, "90 deg")):
        ax.axhline(thr, color="#555555", ls=":", lw=0.8)
        ax.text(1302, thr * 1.25, txt, fontsize=7.2, color="#444444")
    ax.set_xlim(1300, 1440)
    ax.set_ylim(1e-2, 2e3)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("|Delta-theta Pairwise Difference| (deg, log)")
    ax.set_title("B. Amplification of Sub-Degree Switch Differences into Separatrix Split")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.5)

    # --- Panel C: Pre-switch psi_10 vs Delta-e across all 22 w=0 steps ---
    ax = axes[1, 0]
    steps = d[d["w_seg"] == 0.0].copy()
    status_style = {
        "locked_converged": ("#1f77b4", "o", "Locked >1500 (conv.)"),
        "crossed_converged": ("#d62728", "^", "Crossed (conv.)"),
        "unresolved_split": ("#7570b3", "X", "Unresolved split"),
    }
    for st, (col, mk, lbl) in status_style.items():
        sub = steps[steps["status_96_128"] == st]
        ax.scatter(sub["psi10_pre_deg"], sub["de_jump"] * 1e3, s=62, marker=mk, color=col,
                   edgecolors="#222222", lw=0.7, zorder=5, label=lbl)

    # Annotate key similar-phase / opposite-outcome counterexamples
    ce_ann = [
        ("bisect_m5025625", ".5025625 (>1500)", (-95, -24)),
        ("bisect_m5026250", ".5026250 (1386, +8.5h)", (-112, 16)),
        ("scan_m4985", ".4985 (>1500)", (10, -18)),
        ("step_m05105", ".5105 (1391, dpsi=0.2°!)", (14, 26)),
        ("scan_m5030", ".5030 (1375)", (-82, 18)),
        ("step_m05075", ".5075 (>1500)", (-28, -18)),
        ("step_m04925", ".4925 (>1500)", (-42, 14)),
    ]
    st_idx = steps.set_index("arm")
    for arm, txt, (ox, oy) in ce_ann:
        if arm not in st_idx.index:
            continue
        x0 = float(st_idx.loc[arm, "psi10_pre_deg"])
        y0 = float(st_idx.loc[arm, "de_jump"]) * 1e3
        ax.annotate(txt, xy=(x0, y0), xytext=(ox, oy), textcoords="offset points",
                    fontsize=7.2, color="#222222",
                    arrowprops=dict(arrowstyle="-", lw=0.65, color="#777777"))

    ax.axhline(0, color="#666666", ls=":", lw=0.9)
    ax.set_xlim(-195, 198)
    ax.set_ylim(-4.1, 2.65)
    ax.set_xlabel("Pre-Switch 10:2 Resonant Angle psi_10 (deg)")
    ax.set_ylabel("Instantaneous Eccentricity Jump Delta-e (x 10^-3)")
    ax.set_title("C. Similar-Phase / Opposite-Outcome Counterexamples Across 22 Steps")
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.5)

    # --- Panel D: Direct Short-to-Long Traceability (dth_1303 vs T_rk8_128k) ---
    ax = axes[1, 1]
    ax.axhline(1500, color="#222222", ls="--", lw=1.0)
    ax.axhline(1384, color="#444444", ls=":", lw=1.1)

    for _, r in d.iterrows():
        x0 = float(r["dth_1303_deg"])
        y0 = _cap(int(r["T_rk8_128k"]))
        st = str(r["status_96_128"])
        is_sm = float(r["w_seg"]) > 0.0
        col = "#1b7837" if is_sm else ("#1f77b4" if st == "locked_converged" else ("#d62728" if st == "crossed_converged" else "#7570b3"))
        mk = "D" if is_sm else ("o" if st == "locked_converged" else ("^" if st == "crossed_converged" else "X"))
        ax.scatter(x0, y0, s=64 if is_sm else 54, marker=mk, color=col, edgecolors="#222222", lw=0.7, zorder=5)

    # Annotate key points cleanly
    d_idx = d.set_index("arm")
    p_ann = [
        ("smooth_w002_m0500", "w=.02 .500\n(1389)", (-32, -26)),
        ("smooth_w002_m0503", "w=.02 .503\n(1402)", (-38, 16)),
        ("smooth_w0002_m0503", "w=.002 .503\n(>1500)", (-62, -46)),
        ("scan_m5030", "step .503\n(1375)", (-38, -16)),
        ("bisect_m5026250", ".502625\n(1386)", (8, 8)),
        ("scan_m5005", ".5005\n(1459)", (-34, 8)),
    ]
    for arm, txt, (ox, oy) in p_ann:
        x0 = float(d_idx.loc[arm, "dth_1303_deg"])
        y0 = _cap(int(d_idx.loc[arm, "T_rk8_128k"]))
        ax.annotate(txt, xy=(x0, y0), xytext=(ox, oy), textcoords="offset points",
                    fontsize=7.2, color="#222222",
                    arrowprops=dict(arrowstyle="-", lw=0.65, color="#777777"))

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#1f77b4", markeredgecolor="#222", markersize=7, label="Step locked >1500 (conv.)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#d62728", markeredgecolor="#222", markersize=7, label="Step crossed (conv.)"),
        Line2D([0], [0], marker="X", color="w", markerfacecolor="#7570b3", markeredgecolor="#222", markersize=7, label="Step split (96k vs 128k)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#1b7837", markeredgecolor="#222", markersize=7, label="Smooth controls (w=.002, .02)"),
    ]
    ax.set_xlim(42, 70.5)
    ax.set_ylim(1352, 1536)
    ax.set_xlabel("Edge-1303 Outer Angle Offset dth_1303 (deg, same 128k run)")
    ax.set_ylabel("Long-Term First Crossing Edge T (rk8_128k)")
    ax.set_title("D. Short-to-Long Folding: Nearly Identical Edge-1303 States Diverge")
    ax.legend(handles=handles, loc="lower left", frameon=True, framealpha=0.93, fontsize=7.3)

    fig.suptitle("Stage 11 Part 2: Trajectory Divergence, Phase Counterexamples & Short-to-Long Traceability",
                 fontsize=11.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out = os.path.join(FIG_DIR, "fig3_s11_p2_mechanistic_trace.png")
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def main() -> None:
    p2 = plot_fig2()
    p3 = plot_fig3()
    print(f"Generated:\n  {p2}\n  {p3}")


if __name__ == "__main__":
    main()
