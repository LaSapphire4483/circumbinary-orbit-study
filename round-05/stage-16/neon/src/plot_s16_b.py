#!/usr/bin/env python3
"""Generate Stage 16 Part B Figures:
  - figures/fig2_s16_partB_attribution.png
  - figures/fig3_s16_partB_swaps_windows.png
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE16_DIR = REPO_ROOT / "round-05" / "stage-16" / "neon"
DATA_DIR = STAGE16_DIR / "data"
FIG_DIR = STAGE16_DIR / "figures"


def make_fig2_attribution() -> None:
    tr = pd.read_csv(DATA_DIR / "b_edge_trajectories.csv")
    e = tr["edge"].values

    plt.rcParams.update({
        "font.size": 9.1, "axes.titlesize": 10.0, "axes.labelsize": 9.1,
        "legend.fontsize": 7.4, "xtick.labelsize": 8.3, "ytick.labelsize": 8.3,
    })
    fig, axes = plt.subplots(2, 2, figsize=(15.8, 9.6), sharex=True, constrained_layout=True)

    panels = [
        (axes[0, 0], "D", "C", "(a) D (both), Codex Starts (C96/C128): Inherited Start Dominates by 7 Orders"),
        (axes[0, 1], "D", "N", "(b) D (both), Neon Starts (N96/N128): Future Grid $\\leq 9.3\\times10^{-8\\circ}$"),
        (axes[1, 0], "Y", "C", "(c) Y (drop11), Codex Starts (C96/C128): Late Future-Grid Eruption (b-a, I)"),
        (axes[1, 1], "Y", "N", "(d) Y (drop11), Neon Starts (N96/N128): Late d-c & I Eruption vs Quiet b-a"),
    ]

    floor = 1e-10
    for ax, arm, orig, title in panels:
        a = tr[f"{arm}_{orig}96_fut96k_can"].values
        b = tr[f"{arm}_{orig}96_fut128k_can"].values
        c = tr[f"{arm}_{orig}128_fut96k_can"].values
        d = tr[f"{arm}_{orig}128_fut128k_can"].values

        ba = np.maximum(np.abs(b - a), floor)
        dc = np.maximum(np.abs(d - c), floor)
        ca = np.maximum(np.abs(c - a), floor)
        db = np.maximum(np.abs(d - b), floor)
        inter = np.maximum(np.abs(d - c - b + a), floor)
        da = np.maximum(np.abs(d - a), floor)

        ax.axhline(1.0, color="0.6", ls=":", lw=0.9)
        ax.axhline(10.0, color="0.45", ls="--", lw=0.9)
        ax.semilogy(e, da, color="#111111", lw=1.9, label=f"$|d-a|$ total (peak {np.max(np.abs(d-a)):.2f}°)")
        ax.semilogy(e, ca, color="#1f77b4", lw=1.35, ls="--", label=f"$|c-a|$ hist@96k (peak {np.max(np.abs(c-a)):.2f}°)")
        ax.semilogy(e, db, color="#17becf", lw=1.1, ls=":", label=f"$|d-b|$ hist@128k (peak {np.max(np.abs(d-b)):.2f}°)")
        ax.semilogy(e, ba, color="#d62728", lw=1.3, label=f"$|b-a|$ fut@h96 (peak {np.max(np.abs(b-a)):.2e}°)")
        ax.semilogy(e, dc, color="#ff7f0e", lw=1.3, ls="-.", label=f"$|d-c|$ fut@h128 (peak {np.max(np.abs(d-c)):.2e}°)")
        ax.semilogy(e, inter, color="#9467bd", lw=1.25, ls=":", label=f"$|I|$ interaction (peak {np.max(np.abs(d-c-b+a)):.2e}°)")

        ax.set_title(title)
        ax.set_xlim(1500, 1900)
        ax.set_ylim(5e-11, 150)
        ax.set_ylabel(r"Canonical boundary $|\Delta\theta|$ (deg)")
        ax.grid(True, which="both", alpha=0.22)
        ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.93, fontsize=7.0)

    axes[1, 0].set_xlabel("Segment index (1500–1900; Neon RK8+Kahan)")
    axes[1, 1].set_xlabel("Segment index (1500–1900; Neon RK8+Kahan)")

    out_png = FIG_DIR / "fig2_s16_partB_attribution.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s16_b] Saved {out_png}")


def make_fig3_swaps_and_windows() -> None:
    att = pd.read_csv(DATA_DIR / "b_attribution_summary.csv")
    w100 = pd.read_csv(DATA_DIR / "b_attribution_windows100.csv")
    tr = pd.read_csv(DATA_DIR / "b_edge_trajectories.csv")
    e = tr["edge"].values

    plt.rcParams.update({
        "font.size": 9.1, "axes.titlesize": 10.0, "axes.labelsize": 9.1,
        "legend.fontsize": 7.6, "xtick.labelsize": 8.3, "ytick.labelsize": 8.3,
    })
    fig, axes = plt.subplots(1, 2, figsize=(15.8, 5.4), constrained_layout=True)

    # Panel (a): Peak magnitude comparison (log scale) — Future Grid vs Hist Start vs Interaction across 4 blocks
    ax = axes[0]
    sub = att[(att["rate"] == "1_edge") & (att["obs"] == "canonical")]
    blocks = [("D", "N", "D · N starts"), ("D", "C", "D · C starts"), ("Y", "C", "Y · C starts"), ("Y", "N", "Y · N starts")]
    x = np.arange(len(blocks))
    w = 0.24
    v_hist, v_fut_early, v_fut_all, v_inter = [], [], [], []
    wsub = w100[(w100["rate"] == "1_edge") & (w100["obs"] == "canonical")]
    for arm, orig, _ in blocks:
        sb = sub[(sub["arm"] == arm) & (sub["origin"] == orig)].set_index("contrast")
        v_hist.append(max(sb.loc["c-a", "peak_val"], sb.loc["d-b", "peak_val"]))
        v_fut_all.append(max(sb.loc["b-a", "peak_val"], sb.loc["d-c", "peak_val"]))
        v_inter.append(sb.loc["I=d-c-b+a", "peak_val"])
        wb = wsub[(wsub["arm"] == arm) & (wsub["origin"] == orig) & (wsub["contrast"].isin(["b-a", "d-c"])) & (wsub["window"] != "1800-1900")]
        v_fut_early.append(wb["peak_val"].max())

    b1 = ax.bar(x - 1.5 * w / 1.0, v_hist, width=w * 0.9, color="#1f77b4", label="Inherited start max(|c-a|,|d-b|) [1500–1900]")
    b2 = ax.bar(x - 0.5 * w / 1.0, v_fut_early, width=w * 0.9, color="#ffbb78", edgecolor="#cc6600", lw=0.7, label="Future grid max(|b-a|,|d-c|) [1500–1800]")
    b3 = ax.bar(x + 0.5 * w / 1.0, v_fut_all, width=w * 0.9, color="#d62728", label="Future grid max(|b-a|,|d-c|) [1500–1900]")
    b4 = ax.bar(x + 1.5 * w / 1.0, v_inter, width=w * 0.9, color="#9467bd", label="Pointwise interaction |I| [1500–1900]")
    ax.set_yscale("log")
    ax.set_ylim(1e-9, 1.2e4)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, _, lbl in blocks])
    ax.set_ylabel("Peak canonical boundary difference (deg, log scale)")
    ax.set_title("(a) Attribution Summary: Inherited Start vs Future Grid vs Interaction")
    ax.grid(True, which="both", axis="y", alpha=0.22)
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.0)

    # Panel (b): Origin-program swaps (|N - C| at fixed hist_steps & fut_steps)
    ax = axes[1]
    swaps = [
        ("Y", 96,  96,  "#1f77b4", "-",  1.6, "Y: N96–C96 (fut 96k, peak 72.18°)"),
        ("Y", 96,  128, "#6baed6", "--", 1.3, "Y: N96–C96 (fut 128k, peak 79.49°)"),
        ("Y", 128, 96,  "#2ca02c", "-",  1.5, "Y: N128–C128 (fut 96k, peak 37.59°)"),
        ("Y", 128, 128, "#98df8a", "--", 1.3, "Y: N128–C128 (fut 128k, peak 41.15°)"),
        ("D", 96,  96,  "#d62728", "-",  1.6, "D: N96–C96 (fut 96k=128k, peak 32.90°)"),
        ("D", 128, 96,  "#ff7f0e", "-",  1.5, "D: N128–C128 (fut 96k=128k, peak 32.15°)"),
    ]
    for arm, hn, fn, col, ls, lw, lbl in swaps:
        diff = np.abs(tr[f"{arm}_N{hn}_fut{fn}k_can"].values - tr[f"{arm}_C{hn}_fut{fn}k_can"].values)
        ax.plot(e, diff, color=col, ls=ls, lw=lw, label=lbl)
    ax.set_xlim(1500, 1900)
    ax.set_ylim(0, 88)
    ax.set_xlabel("Segment index (1500–1900; Neon RK8+Kahan)")
    ax.set_ylabel(r"Origin-swap $|\theta_{\mathrm{N\text{-}start}} - \theta_{\mathrm{C\text{-}start}}|$ (deg)")
    ax.set_title("(b) Origin-Program Swaps (N vs C Starts at Matched Grids)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.3)

    out_png = FIG_DIR / "fig3_s16_partB_swaps_windows.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s16_b] Saved {out_png}")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig2_attribution()
    make_fig3_swaps_and_windows()


if __name__ == "__main__":
    main()
