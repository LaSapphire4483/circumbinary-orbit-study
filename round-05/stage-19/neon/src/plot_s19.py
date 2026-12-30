#!/usr/bin/env python3
"""
Round 05 Stage 19 (Neon Independent) Publication Figure Generator.
Reads only verified CSV/NPZ outputs under round-05/stage-19/neon/data/
and writes three multi-panel PNG figures under round-05/stage-19/neon/figures/.
"""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[4]
NEON = ROOT / "round-05" / "stage-19" / "neon"
DATA = NEON / "data"
STATES = DATA / "states"
FIGS = NEON / "figures"

C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_VERM = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_DARK = "#222222"
C_GRAY = "#7F7F7F"


def load_csv(path: Path) -> List[Dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def style_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, which="major", linestyle="--", linewidth=0.5, alpha=0.35)


def make_fig1() -> Path:
    """B1: 6400/seg variational trough in [1729, 1731] & Seg 1730 discrepancy decomposition."""
    d_c2 = np.load(STATES / "Y_N96_C_128000.npz")
    d_c3 = np.load(STATES / "Y_N96_N_128000.npz")
    decomp = load_csv(DATA / "b1_1730_1740_decompose.csv")
    a_edges = load_csv(DATA / "a_n96_edges_and_rms.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.0, 5.5), dpi=220)
    fig.subplots_adjust(wspace=0.27, left=0.06, right=0.98, top=0.86, bottom=0.15)

    # Panel (a): 6400/seg G_xi(t) over [1729.1, 1730.2]
    t64 = 1729.0 + np.arange(12801, dtype=np.float64) / 6400.0
    xi_c2 = np.vstack([d_c2["xi_edges"][9:10], d_c2["xi_fine"].reshape(-1, 4)])
    xi_c3 = np.vstack([d_c3["xi_edges"][9:10], d_c3["xi_fine"].reshape(-1, 4)])
    g_c2 = np.linalg.norm(xi_c2, axis=1)
    g_c3 = np.linalg.norm(xi_c3, axis=1)

    mask = (t64 >= 1729.10) & (t64 <= 1730.20)
    ax1.plot(t64[mask], g_c2[mask], color=C_BLUE, lw=1.6, label=r"Y, N96_C ($G_\xi$, 6400/seg)")
    ax1.plot(t64[mask], g_c3[mask], color=C_GREEN, lw=1.5, ls="--", label=r"Y, N96_N ($G_\xi$, 6400/seg)")
    ax1.axvline(1730.0, color=C_VERM, ls=":", lw=1.3, label="Disputed edge t = 1730.0")
    ax1.axvline(1729.60547, color=C_ORANGE, ls="-.", lw=1.2, label=r"Actual gap $\Delta$ min (t = 1729.605)")

    # Mark exact 6400/seg troughs
    ax1.scatter([1729.981875], [0.0002617], color=C_BLUE, s=48, zorder=5)
    ax1.scatter([1729.2653125], [0.0003041], color=C_GREEN, s=48, zorder=5)
    ax1.annotate(
        "N96_C min:\n2.62e-4 @ 1729.9819\n(96k vs 128k: Δt=0,\nrel diff = 2.26e-9)",
        xy=(1729.981875, 0.0002617),
        xytext=(1729.66, 0.00045),
        fontsize=7.6, fontweight="bold", color=C_BLUE,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=C_BLUE, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.0),
    )
    ax1.annotate(
        "N96_N min:\n3.04e-4 @ 1729.2653\n(Δt=0, rel=4.86e-8)",
        xy=(1729.2653125, 0.0003041),
        xytext=(1729.31, 0.0022),
        fontsize=7.5, fontweight="bold", color=C_GREEN,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=C_GREEN, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.0),
    )

    ax1.set_yscale("log")
    ax1.set_xlim(1729.10, 1730.20)
    ax1.set_ylim(1.5e-4, 0.55)
    ax1.xaxis.get_major_formatter().set_useOffset(False)
    ax1.set_xlabel("Epoch (segment edge units)", fontsize=10)
    ax1.set_ylabel(r"Continuous variational gain $G_\xi(t)$", fontsize=10)
    ax1.set_title("(a) B1: 6,400/seg Variational Troughs in [1729.1, 1730.2]", fontsize=11, fontweight="bold")
    style_axes(ax1)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.93)

    # Panel (b): Seg 1730.0 (N96_C) decomposition comparing variational vs realized vs FD (96k & 128k)
    dc2_128 = [r for r in decomp if r["center"] == "2" and r["n"] == "128000" and r["epoch"] == "1730"][0]
    dc2_96 = [r for r in decomp if r["center"] == "2" and r["n"] == "96000" and r["epoch"] == "1730"][0]
    cod_map = {(r["n"], r["power"]): float(r["G"]) for r in a_edges
               if r["team"] == "C" and r["center"] == "2" and r["epoch"] == "1730"}

    cats = [
        "Var ξ\n(planned v)",
        "M · v_real\n(1e-8 bytes)",
        "M · v_real\n(1e-7 bytes)",
        "Neon FD\n(1e-8)",
        "Neon FD\n(1e-7)",
        "Codex FD\n(1e-8)",
        "Codex FD\n(1e-7)",
    ]
    v96 = [
        float(dc2_96["G_xi_planned"]), float(dc2_96["G_M_vreal8"]), float(dc2_96["G_M_vreal7"]),
        float(dc2_96["G_fd_1e8"]), float(dc2_96["G_fd_1e7"]), cod_map[("96000", "8")], cod_map[("96000", "7")],
    ]
    v128 = [
        float(dc2_128["G_xi_planned"]), float(dc2_128["G_M_vreal8"]), float(dc2_128["G_M_vreal7"]),
        float(dc2_128["G_fd_1e8"]), float(dc2_128["G_fd_1e7"]), cod_map[("128000", "8")], cod_map[("128000", "7")],
    ]

    x = np.arange(len(cats))
    w = 0.35
    ax2.axhline(float(dc2_128["G_xi_planned"]), color=C_DARK, ls="--", lw=1.0, alpha=0.8,
                label=r"Continuous linear $G_\xi(1730) = 0.001892$")
    b1 = ax2.bar(x - w / 2, v96, width=w, color=C_SKY, label="n = 96,000 steps/seg")
    b2 = ax2.bar(x + w / 2, v128, width=w, color=C_BLUE, label="n = 128,000 steps/seg")

    ax2.set_yscale("log")
    ax2.set_ylim(5e-4, 7.5e-2)
    ax2.set_xticks(x)
    ax2.set_xticklabels(cats, fontsize=8.0)
    ax2.set_ylabel("Gain G at seg 1730.0 (Y, N96_C)", fontsize=10)
    ax2.set_title("(b) B1: Seg 1730.0 Decomposition (|A|≈|B|≈21.39, ρ=4e-5)", fontsize=11, fontweight="bold")
    style_axes(ax2)

    for bar in b2:
        hv = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2.0, hv * 1.13, f"{hv:.4f}",
                 ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_BLUE)
    ax2.annotate(
        "Disputed 2.13x gap\n(0.000936 vs 0.001990)\non steep wall next to\n1729.982 trough",
        xy=(6 + w / 2, v128[6]),
        xytext=(3.85, 1.95e-2),
        fontsize=7.5, fontweight="bold", color=C_VERM,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF6F0", edgecolor=C_VERM, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.0),
    )
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.93)

    fig.suptitle(
        "Stage 19 (Neon Independent) Part B1: High-Cadence Variational Trough & Seg 1730 Discrepancy Resolution",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    out = FIGS / "fig1_s19_b1_trough_1730.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def make_fig2() -> Path:
    """B2: Cancellation ratio rho(t) evolution, phase-flow dominance, and nonnegative residual shares."""
    edges = load_csv(DATA / "b2_geometry_edges.csv")
    summ = load_csv(DATA / "b2_geometry_summary.csv")
    kep = load_csv(DATA / "b2_kepler_control.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.8, 5.4), dpi=220)
    fig.subplots_adjust(wspace=0.27, left=0.05, right=0.985, top=0.85, bottom=0.16)

    # Panel (a): Edge-by-edge rho(t) over 1720..1740 (source C, 128k)
    emap: Dict[tuple, List[tuple]] = {}
    for r in edges:
        if r["n"] == "128000" and r["source"] == "C":
            emap.setdefault((r["model"], r["seed"]), []).append((int(r["edge"]), float(r["rho"])))

    styles = [
        ("Y", "C128", C_BLUE, "-", "Y · C128_C (1740: 0.0112)"),
        ("Y", "N96", C_GREEN, "-", "Y · N96_C (1740: 0.0089)"),
        ("Yminus10", "C128", C_ORANGE, "--", "Y−10 · C128_C (1740: 0.0175)"),
        ("Yminus10", "N96", C_VERM, "--", "Y−10 · N96_C (1740: 0.1328)"),
    ]
    for m, sd, col, ls, lbl in styles:
        pts = sorted(emap[(m, sd)])
        ax1.plot([p[0] for p in pts], [p[1] for p in pts], color=col, ls=ls, lw=1.9, marker="o", ms=2.8, label=lbl)

    ax1.axhline(0.02, color=C_DARK, ls=":", lw=1.2, label=r"Near-cancellation gate $\rho = 0.02$")
    ax1.axhline(0.9996, color=C_GRAY, ls="-.", lw=1.1, label="Analytic Kepler (ρ ≈ 1.000)")
    ax1.set_yscale("log")
    ax1.set_xlim(1720, 1740)
    ax1.set_ylim(2e-5, 3.0)
    ax1.set_xticks([1720, 1725, 1730, 1735, 1740])
    ax1.set_xlabel("Segment edge", fontsize=10)
    ax1.set_ylabel(r"Cancellation ratio $\rho = \|A+B\|/(\|A\|+\|B\|)$", fontsize=10)
    ax1.set_title(r"(a) B2: $\rho(t)$ Evolution (Y vs Y−10 vs Kepler)", fontsize=11, fontweight="bold")
    style_axes(ax1)
    ax1.legend(loc="lower left", fontsize=7.1, frameon=True, framealpha=0.93)

    # Panel (b): Singular-value ratio sigma1/sigma2 of [T, N] & phase-flow projection at 1740
    smap = {(r["model"], r["center"]): r for r in summ if r["n"] == "128000" and r["epoch"] == "1740"}
    kmap = {r["center"]: r for r in kep if r["epoch"] == "1740"}

    groups = [
        ("Y\nC128_C", smap[("Y", "0")]),
        ("Y\nN96_C", smap[("Y", "2")]),
        ("Y−10\nC128_C", smap[("Yminus10", "0")]),
        ("Y−10\nN96_C", smap[("Yminus10", "2")]),
        ("Kepler\nC128_C", kmap["0"]),
        ("Kepler\nN96_C", kmap["2"]),
    ]
    xg = np.arange(len(groups))
    sv_ratios = [float(g[1]["sigma_ratio_TN"]) for g in groups]
    cols_b = [C_BLUE, C_GREEN, C_ORANGE, C_VERM, C_GRAY, C_GRAY]
    bars = ax2.bar(xg, sv_ratios, width=0.58, color=cols_b, alpha=0.90)
    ax2.set_yscale("log")
    ax2.set_ylim(1e3, 8e9)
    ax2.set_xticks(xg)
    ax2.set_xticklabels([g[0] for g in groups], fontsize=8.3)
    ax2.set_ylabel(r"Singular-value ratio $\sigma_1 / \sigma_2$ of $[T, N]$", fontsize=10)
    ax2.set_title(r"(b) B2: Rank-1 Collapse & Phase Flow (seg 1740)", fontsize=11, fontweight="bold")
    style_axes(ax2)

    for i, bar in enumerate(bars):
        p2t = float(groups[i][1]["proj2_T"]) * 100.0
        hv = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width() / 2.0, hv * 1.25,
                 f"{hv:.1e}\np²={p2t:.2f}%", ha="center", va="bottom", fontsize=6.8, fontweight="bold")

    ax2.text(
        0.50, 0.04,
        "All models satisfy proj²(T), proj²(N) ≥ 99.18% (gate ≥ 90%)\nBoth T and N shear along Kepler phase flow f_K = unit(p, −r/|r|³)",
        transform=ax2.transAxes, ha="center", va="bottom", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F4F6F9", edgecolor=C_BLUE, lw=0.9),
    )

    # Panel (c): Nonnegative decomposition shares (magnitude mismatch vs angular misalignment)
    smap_all = {(r["model"], r["center"], r["epoch"]): r for r in summ if r["n"] == "128000"}
    items_c = [
        ("Y C128\n1740", smap_all[("Y", "0", "1740")]),
        ("Y C128\nfull5120", smap_all[("Y", "0", "full_5120")]),
        ("Y N96\n1740", smap_all[("Y", "2", "1740")]),
        ("Y N96\nlate", smap_all[("Y", "2", "late_1735_1740")]),
        ("Y N96\nfull5120", smap_all[("Y", "2", "full_5120")]),
        ("Y−10 N96\n1740", smap_all[("Yminus10", "2", "1740")]),
    ]
    xc = np.arange(len(items_c))
    smag = [float(it[1]["share_mag"]) * 100.0 for it in items_c]
    sang = [float(it[1]["share_ang"]) * 100.0 for it in items_c]

    ax3.bar(xc, smag, width=0.56, color=C_BLUE, label=r"Magnitude mismatch $(\|A\|-\|B\|)^2 / \|A+B\|^2$")
    ax3.bar(xc, sang, bottom=smag, width=0.56, color=C_ORANGE, label=r"Angular misalignment $\|A\|\|B\|\|\hat{A}+\hat{B}\|^2 / \|A+B\|^2$")
    ax3.set_ylim(0, 128)
    ax3.set_xticks(xc)
    ax3.set_xticklabels([it[0] for it in items_c], fontsize=8.0)
    ax3.set_ylabel("Residual energy share (%)", fontsize=10)
    ax3.set_title("(c) B2: Nonnegative Residual Decomposition", fontsize=11, fontweight="bold")
    style_axes(ax3)
    for i in range(len(items_c)):
        ax3.text(i, 102.0, f"{smag[i]:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=C_BLUE)
    ax3.annotate(
        "Sign crossing of\n‖A‖−‖B‖ at 1729.98\nshifts stacked share",
        xy=(4, 65.0), xytext=(2.45, 50.0),
        fontsize=7.3, fontweight="bold", color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF9EE", edgecolor=C_ORANGE, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_DARK, lw=0.9),
    )
    ax3.legend(loc="upper center", fontsize=7.0, frameon=True, framealpha=0.94)

    fig.suptitle(
        "Stage 19 (Neon Independent) Part B2: Rank-1 Phase-Flow Collapse, Cancellation Timing & Residual Anatomy",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    out = FIGS / "fig2_s19_b2_geometry_timing.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def make_fig3() -> Path:
    """B3: Early-to-late time-split transfer, weight shift anatomy, and paired Y vs Y-10 comparison."""
    b3 = load_csv(DATA / "b3_timesplit_fit.csv")
    paired = load_csv(DATA / "b3_y_vs_y10_paired.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.8, 5.4), dpi=220)
    fig.subplots_adjust(wspace=0.28, left=0.05, right=0.985, top=0.85, bottom=0.16)

    b3m = {(r["model"], r["center"]): r for r in b3 if r["n"] == "128000"}

    # Panel (a): Late-window RMS(c) / RMS(0) for c*, c0, c_late_opt, and Y-weight on Y-10
    groups = [("Y", "0", "Y\nC128_C"), ("Y", "2", "Y\nN96_C"), ("Yminus10", "0", "Y−10\nC128_C"), ("Yminus10", "2", "Y−10\nN96_C")]
    x = np.arange(len(groups))
    w = 0.20
    r_cstar = [float(b3m[(m, c)]["ratio_cstar_over_0"]) for m, c, _ in groups]
    r_c0 = [float(b3m[(m, c)]["ratio_c0_over_0"]) for m, c, _ in groups]
    r_opt = [float(b3m[(m, c)]["ratio_opt_over_0"]) for m, c, _ in groups]
    r_cY = [float(b3m[(m, c)]["ratio_Yweight_over_0"]) for m, c, _ in groups]

    ax1.axhline(0.05, color=C_VERM, ls="--", lw=1.2, label="Transfer gate RMS(c*)/RMS(0) = 0.05")
    ax1.bar(x - 1.5 * w, r_cstar, width=w, color=C_BLUE, label="Early-fit c* (1720,1725]")
    ax1.bar(x - 0.5 * w, r_c0, width=w, color=C_SKY, label="Actual direct c₀")
    ax1.bar(x + 0.5 * w, r_cY, width=w, color=C_ORANGE, label="Y weight c*_Y transferred")
    ax1.bar(x + 1.5 * w, r_opt, width=w, color=C_GREEN, label="Late opt lower bound")

    ax1.set_yscale("log")
    ax1.set_ylim(1e-4, 7.5)
    ax1.set_xticks(x)
    ax1.set_xticklabels([g[2] for g in groups], fontsize=8.8)
    ax1.set_ylabel(r"Late-window $(1735,1740]$ $\mathrm{RMS}(c)/\mathrm{RMS}(0)$", fontsize=10)
    ax1.set_title("(a) B3: Early-to-Late Time-Split Transfer", fontsize=11, fontweight="bold")
    style_axes(ax1)
    for i, val in enumerate(r_cstar):
        ax1.text(x[i] - 1.5 * w, val * 1.18, f"{val:.3f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=C_BLUE)
    ax1.legend(loc="upper left", ncol=2, fontsize=6.6, frameon=True, framealpha=0.94)

    # Panel (b): Weight shift c / c0 (early c* vs late c_opt for Y vs Y-10)
    x2 = np.arange(4)
    c_early_r = [float(b3m[(m, c)]["c_star_over_c0"]) for m, c, _ in groups]
    c_late_r = [float(b3m[(m, c)]["c_late_opt_over_c0"]) for m, c, _ in groups]
    w2 = 0.34
    ax2.axhline(1.0, color=C_DARK, ls="--", lw=1.0, label=r"Actual $c_0 = \alpha/\sqrt{1-\alpha^2}$")
    ax2.axhspan(0.8, 1.25, color=C_GRAY, alpha=0.14, label="Close band [0.80, 1.25]")
    b_e = ax2.bar(x2 - w2 / 2, c_early_r, width=w2, color=C_BLUE, label="Early-fit c* / c₀")
    b_l = ax2.bar(x2 + w2 / 2, c_late_r, width=w2, color=C_VERM, label="Late-opt c_opt / c₀")

    ax2.set_ylim(0.75, 1.48)
    ax2.set_xticks(x2)
    ax2.set_xticklabels([g[2] for g in groups], fontsize=8.8)
    ax2.set_ylabel(r"Normalized weight ratio $c / c_0$", fontsize=10)
    ax2.set_title("(b) B3: Weight Drift & 10∶2 Removal Shift", fontsize=11, fontweight="bold")
    style_axes(ax2)
    for bars, col in [(b_e, C_BLUE), (b_l, C_VERM)]:
        for bar in bars:
            hv = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2.0, hv + 0.012, f"{hv:.3f}",
                     ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=col)
    ax2.legend(loc="upper left", fontsize=7.2, frameon=True, framealpha=0.94)

    # Panel (c): Paired Y vs Y-10 structural shifts (128k, all 4 centers)
    p128 = [r for r in paired if r["n"] == "128000"]
    p128.sort(key=lambda r: int(r["center"]))
    x3 = np.arange(4)
    w3 = 0.20
    dy = [float(r["base_disp_norm_1740"]) for r in p128]
    dM = [float(r["dM_rel_1740"]) for r in p128]
    rrho = [float(r["rho_Y10_over_Y"]) for r in p128]
    rG = [float(r["G_direct_Y10_over_Y"]) for r in p128]

    ax3.axhline(1.0, color=C_DARK, ls="--", lw=0.9)
    ax3.bar(x3 - 1.5 * w3, dy, width=w3, color=C_SKY, label=r"Base disp $\|y_{Y-10}-y_Y\|$")
    ax3.bar(x3 - 0.5 * w3, dM, width=w3, color=C_BLUE, label=r"Tangent map $\Delta M / \|M_Y\|$")
    ax3.bar(x3 + 0.5 * w3, rrho, width=w3, color=C_ORANGE, label=r"$\rho(Y-10)/\rho(Y)$")
    ax3.bar(x3 + 1.5 * w3, rG, width=w3, color=C_VERM, label=r"$G_{\mathrm{direct}}(Y-10)/G(Y)$")

    ax3.set_yscale("log")
    ax3.set_ylim(0.7, 65.0)
    ax3.set_xticks(x3)
    ax3.set_xticklabels([f"{r['seed']}_{r['source']}" for r in p128], fontsize=9.0)
    ax3.set_ylabel("Ratio / normalized magnitude at seg 1740", fontsize=10)
    ax3.set_title("(c) B3: Paired Y vs Y−10 Orbit & Map Shifts", fontsize=11, fontweight="bold")
    style_axes(ax3)
    for i in range(4):
        ax3.text(x3[i] + 1.5 * w3, rG[i] * 1.15, f"{rG[i]:.1f}x", ha="center", va="bottom",
                 fontsize=7.3, fontweight="bold", color=C_VERM)
    ax3.legend(loc="upper left", fontsize=7.1, frameon=True, framealpha=0.94)

    fig.suptitle(
        "Stage 19 (Neon Independent) Part B3: Time-Split Transferability & Paired Removal of the Specified 10∶2 Term",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    out = FIGS / "fig3_s19_b3_timesplit_y10.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def main() -> None:
    FIGS.mkdir(parents=True, exist_ok=True)
    for fn in (make_fig1, make_fig2, make_fig3):
        out = fn()
        print(f"Wrote {out} ({out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
