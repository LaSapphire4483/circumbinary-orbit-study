#!/usr/bin/env python3
"""Generate Stage 13 Part B Figures:
  - figures/fig2_s13_partB_crossover.png
  - figures/fig3_s13_partB_divergence.png
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE13_DIR = REPO_ROOT / "round-05" / "stage-13" / "neon"
DATA_DIR = STAGE13_DIR / "data"
STATES_DIR = DATA_DIR / "b_states"
FIG_DIR = STAGE13_DIR / "figures"

sys.path.insert(0, str(STAGE13_DIR / "src"))
import run_s13_b as b_mod


def load_all_series():
    lib = b_mod.ensure_lib(False)
    hs, ht, q64 = b_mod.load_common_history_and_edges()
    series = {}
    for n_st in (96000, 128000):
        for src in ("CP", "CK", "NP", "NK"):
            for cont in ("P", "K"):
                rid = f"{src}_{n_st}_to_{cont}"
                z = np.load(STATES_DIR / f"b13_{rid}.npz")
                pe = z["planet_edges"].astype(np.float64)
                sc = b_mod.score_restart_path(hs, ht, q64, pe, lib, -1.0)
                series[rid] = (pe, np.asarray(sc["dth_1301_1500"], dtype=np.float64), int(sc["raw"]))
        for add in ("P", "K"):
            z = np.load(b_mod.S12_CODEX_DIR / "data" / f"{add}_{n_st}.npz")
            pe = z["state"][1:, :, 0].astype(np.float64)
            sc = b_mod.score_restart_path(hs, ht, q64, pe, lib, -1.0)
            series[f"CodexArch_C{add}_{n_st}"] = (pe, np.asarray(sc["dth_1301_1500"], dtype=np.float64), int(sc["raw"]))
    return series


def make_fig2(series) -> None:
    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.3,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
    })
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.2), constrained_layout=True)
    edges = np.arange(1418, 1431)
    idx = edges - 1301

    # Panel (a): 128,000 steps/H crossover window
    ax = axes[0]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, alpha=0.85)
    ax.axvline(1423, color="0.55", ls=":", lw=1.0)
    ax.axvline(1424, color="0.55", ls=":", lw=1.0)

    ax.plot(edges, series["CodexArch_CP_128000"][1][idx], color="#d62728", lw=2.3, marker="D", ms=4.5,
            label="Codex S12 CP→P (1424, $-122.3^\\circ$)")
    ax.plot(edges, series["NP_128000_to_P"][1][idx], color="#ff7f0e", lw=2.0, marker="^", ms=4.2,
            label="Neon NP→P [native] (1423, $-185.1^\\circ$)")
    ax.plot(edges, series["NK_128000_to_P"][1][idx], color="#e377c2", lw=1.6, ls="--", marker="v", ms=3.5,
            label="Neon NK→P (1423, $-186.0^\\circ$)")
    ax.plot(edges, series["CP_128000_to_P"][1][idx], color="#1f77b4", lw=2.2, marker="o", ms=4.2,
            label="Neon CP→P (1423, $-202.7^\\circ$)")
    ax.plot(edges, series["CK_128000_to_P"][1][idx], color="#8c564b", lw=1.4, ls="-.",
            label="Neon CK→P (1423, $-204.4^\\circ$)")
    ax.plot(edges, series["NP_128000_to_K"][1][idx], color="#9467bd", lw=1.5, ls="--",
            label="Neon NP→K (1423, $-205.3^\\circ$)")
    ax.plot(edges, series["CP_128000_to_K"][1][idx], color="#2ca02c", lw=2.0, ls="-",
            label="Neon CP→K (1423, $-207.6^\\circ$)")
    ax.plot(edges, series["NK_128000_to_K"][1][idx], color="#17becf", lw=1.7, ls=":",
            label="Neon NK→K / CK→K / Codex CK (~$-209.2^\\circ$)")

    ax.annotate(
        "Same CP_128k state:\nCodex P = 1424\nNeon P/K = 1423\n($80.4^\\circ$–$85.3^\\circ$ shift)",
        xy=(1423, series["CP_128000_to_P"][1][1423 - 1301]),
        xytext=(1424.7, -110.0),
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.25", fc="#f0f8ff", ec="#1f77b4", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
    )
    ax.set_title("(a) 128k Crossover Window (Edges 1418–1430)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1418, 1430)
    ax.set_ylim(-380, 10)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93)

    # Panel (b): 96,000 steps/H crossover window (highlighting CP_96000_to_P -> 1426!)
    ax = axes[1]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, alpha=0.85)
    ax.axvline(1423, color="0.55", ls=":", lw=1.0)
    ax.axvline(1426, color="#d62728", ls=":", lw=1.0)

    ax.plot(edges, series["CP_96000_to_P"][1][idx], color="#d62728", lw=2.4, marker="D", ms=4.8,
            label="Neon CP→P (1426, 1423=$-70.2^\\circ$)")
    ax.plot(edges, series["CodexArch_CP_96000"][1][idx], color="#ff7f0e", lw=1.8, ls="--", marker="^", ms=3.8,
            label="Codex S12 CP→P (1423, $-203.0^\\circ$)")
    ax.plot(edges, series["CK_96000_to_P"][1][idx], color="#8c564b", lw=1.6, ls="-.",
            label="Neon CK→P (1423, $-203.6^\\circ$)")
    ax.plot(edges, series["CP_96000_to_K"][1][idx], color="#2ca02c", lw=2.0, marker="o", ms=3.5,
            label="Neon CP→K (1423, $-208.4^\\circ$)")
    ax.plot(edges, series["NP_96000_to_P"][1][idx], color="#9467bd", lw=1.5, ls="--",
            label="Neon NP→P [native] (1423, $-208.4^\\circ$)")
    ax.plot(edges, series["NK_96000_to_K"][1][idx], color="#17becf", lw=1.7, ls=":",
            label="Neon NK→K / CK→K / NP→K / NK→P (~$-209.2^\\circ$)")

    ax.annotate(
        "Neon CP_96k→P:\n1425 = $-175.3^\\circ$\n1426 = $-231.9^\\circ$\n($+138.2^\\circ$ vs CP_96k→K)",
        xy=(1426, series["CP_96000_to_P"][1][1426 - 1301]),
        xytext=(1424.3, -92.0),
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec="#d62728", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0),
    )
    ax.set_title("(b) 96k Crossover Window (Edges 1418–1430)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1418, 1430)
    ax.set_ylim(-380, 10)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93)

    # Panel (c): Lag at edge 1423 vs NK_128000_to_K (-209.24 deg) separating Kahan vs Plain
    ax = axes[2]
    ref = series["NK_128000_to_K"][1][1423 - 1301]  # -209.2398 deg
    margin = -180.0 - ref  # +29.24 deg needed to delay past edge 1423

    labels = [
        "128k CP→K", "128k NP→K", "128k CK→K",
        "96k CP→K",  "96k NP→K",
        "128k CP→P", "128k CK→P", "128k NP→P", "128k NK→P",
        "Codex 128k CP", "96k CP→P",
    ]
    keys = [
        "CP_128000_to_K", "NP_128000_to_K", "CK_128000_to_K",
        "CP_96000_to_K",  "NP_96000_to_K",
        "CP_128000_to_P", "CK_128000_to_P", "NP_128000_to_P", "NK_128000_to_P",
        "CodexArch_CP_128000", "CP_96000_to_P",
    ]
    vals = [series[k][1][1423 - 1301] - ref for k in keys]
    colors = (
        ["#2ca02c"] * 5
        + ["#ff7f0e"] * 4
        + ["#d62728", "#8b0000"]
    )
    y_pos = np.arange(len(labels))
    bars = ax.barh(y_pos, vals, color=colors, height=0.68, edgecolor="0.25", lw=0.6)
    ax.axvline(margin, color="crimson", ls="--", lw=1.3, label=f"Edge-1423 delay threshold (+{margin:.1f}°)")
    ax.axhline(4.5, color="0.45", ls=":", lw=1.0)

    for bar, v, k in zip(bars, vals, keys):
        t_cross = series[k][2]
        suffix = f" ({t_cross})" if t_cross != 1423 else ""
        ax.text(v + 2.2, bar.get_y() + bar.get_height() / 2.0, f"+{v:.1f}°{suffix}",
                va="center", ha="left", fontsize=7.5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels)
    ax.set_ylim(len(labels) + 0.65, -0.7)
    ax.set_xlim(0, 190)
    ax.set_title(r"(c) Edge-1423 Lag $\Delta\theta_{1423}$ vs NK_128k→K")
    ax.set_xlabel(r"Lag relative to NK_128k→K ($-209.24^\circ$) (deg)")
    ax.text(105, 1.9, "Kahan cont.\n(pure 1301 state:\n≤ +4.0°)", fontsize=7.6, color="#1b6e1b",
            bbox=dict(boxstyle="round,pad=0.25", fc="#f2fbf2", ec="#2ca02c", lw=0.7))
    ax.text(105, 6.7, "Plain cont.\n(post-1301 drift:\nup to +139°)", fontsize=7.6, color="#a03000",
            bbox=dict(boxstyle="round,pad=0.25", fc="#fff6ee", ec="#ff7f0e", lw=0.7))
    ax.grid(True, axis="x", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.95)

    out_png = FIG_DIR / "fig2_s13_partB_crossover.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s13_b] Saved {out_png}")


def make_fig3(series) -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.6,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.0), constrained_layout=True)
    edges = np.arange(1301, 1451)
    sl = slice(0, 150)  # edges 1301..1450

    pairs = [
        ("CodexArch_CP_128000", "CP_128000_to_P", "#d62728", "-",  2.3, "128k same CP, plain: Codex DOP853 vs Neon RK8 (1424 vs 1423)"),
        ("CP_96000_to_P",       "CP_96000_to_K",  "#8b0000", "--", 2.2, "96k same CP: Neon plain vs Kahan (1426 vs 1423)"),
        ("NK_128000_to_P",      "NK_128000_to_K", "#ff7f0e", "-",  1.9, "128k same NK: Neon plain vs Kahan (+23.3° at 1423)"),
        ("CP_128000_to_P",      "CP_128000_to_K", "#1f77b4", "--", 1.7, "128k same CP: Neon plain vs Kahan (+4.9° at 1423)"),
        ("NP_128000_to_K",      "NK_128000_to_K", "#9467bd", "-.", 1.7, "128k Kahan cont.: inherited NP vs NK (+4.0° at 1423)"),
        ("CP_128000_to_K",      "CK_128000_to_K", "#2ca02c", "-",  1.8, "128k Kahan cont.: inherited CP vs CK (+1.6° at 1423)"),
        ("CodexArch_CK_128000", "CK_128000_to_K", "#17becf", ":",  1.8, "128k same CK, Kahan: Codex DOP853 vs Neon RK8 (-0.08°)"),
        ("CK_128000_to_K",      "NK_128000_to_K", "0.35",    ":",  1.6, "128k Kahan cont.: inherited CK vs NK (+0.06° at 1423)"),
    ]

    # Panel (a): Position difference ||dq||
    ax = axes[0]
    ax.axvspan(1345, 1405, color="gold", alpha=0.14, label="Local 1345–1405 amplification window")
    ax.axvline(1423, color="crimson", ls="--", lw=1.0, alpha=0.8)
    for k1, k2, col, ls, lw, lab in pairs:
        dq = series[k1][0][sl, :2] - series[k2][0][sl, :2]
        dist = np.hypot(dq[:, 0], dq[:, 1])
        dist_plot = np.where(dist > 0, dist, np.nan)
        ax.plot(edges, dist_plot, color=col, ls=ls, lw=lw, label=lab)

    ax.set_yscale("log")
    ax.set_xlim(1301, 1450)
    ax.set_ylim(1e-14, 2.0)
    ax.set_title("(a) Post-1301 Position Divergence $\\|\\Delta\\mathbf{q}\\|$ (AU)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Position separation $\|\Delta\mathbf{q}\|$ (AU)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)

    # Panel (b): Outer-angle difference |dtheta|
    ax = axes[1]
    ax.axvspan(1345, 1405, color="gold", alpha=0.14)
    ax.axvline(1423, color="crimson", ls="--", lw=1.0, alpha=0.8)
    for thr, txt in ((1.0, "1°"), (10.0, "10°"), (90.0, "90°")):
        ax.axhline(thr, color="0.5", ls=":", lw=0.9)
        ax.text(1303, thr * 1.18, txt, fontsize=7.6, color="0.35")

    for k1, k2, col, ls, lw, lab in pairs:
        adth = np.abs(series[k1][1][sl] - series[k2][1][sl])
        adth_plot = np.where(adth > 0, adth, np.nan)
        ax.plot(edges, adth_plot, color=col, ls=ls, lw=lw, label=lab)

    ax.text(1423.8, 3e-11, "Edge 1423", fontsize=8.0, color="crimson", rotation=90, va="bottom")
    ax.set_yscale("log")
    ax.set_xlim(1301, 1450)
    ax.set_ylim(1e-11, 1e3)
    ax.set_title(r"(b) Post-1301 Outer-Angle Divergence $|\Delta\theta_{\mathrm{out}}|$ (deg)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"$|\Delta\theta_{\mathrm{out}}|$ (deg)")
    ax.grid(True, which="both", alpha=0.22)

    out_png = FIG_DIR / "fig3_s13_partB_divergence.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s13_b] Saved {out_png}")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    series = load_all_series()
    make_fig2(series)
    make_fig3(series)


if __name__ == "__main__":
    main()
