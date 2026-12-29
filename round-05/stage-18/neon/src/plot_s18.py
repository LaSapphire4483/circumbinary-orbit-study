#!/usr/bin/env python3
"""
Stage 18 (Neon Independent) Publication Figure Generator.
Reads only verified CSV outputs under round-05/stage-18/neon/{data,corrections}/
and writes three multi-panel PNG figures under round-05/stage-18/neon/figures/.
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
NEON = ROOT / "round-05" / "stage-18" / "neon"
DATA = NEON / "data"
CORR = NEON / "corrections"
FIGS = NEON / "figures"

# Colorblind-safe Okabe-Ito inspired palette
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
    """Part A: Direct-perturbation verification (A1/A2) & persist3 errata (A3)."""
    a2 = load_csv(DATA / "a2_neon_direct_1740.csv")
    p3 = load_csv(CORR / "persist3_16rows_diff.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 5.4), dpi=220)
    fig.subplots_adjust(wspace=0.28, left=0.06, right=0.98, top=0.86, bottom=0.16)

    # Panel (a): E_rel (%) at n=128000 for 4 centers x 2 eps (8 groups)
    rows128 = [r for r in a2 if r["n"] == "128000"]
    rows128.sort(key=lambda r: (int(r["center"]), -int(r["power"])))  # 1e-8 then 1e-7

    labels = []
    e_s17 = []
    e_neon = []
    e_codex = []
    for r in rows128:
        lbl = f"{r['seed']}_{r['source']}\n1e-{r['power']}"
        labels.append(lbl)
        e_s17.append(float(r["s17_neon_4axis_E"]) * 100.0)
        e_neon.append(float(r["E_rel_neon"]) * 100.0)
        e_codex.append(float(r["codex_diag_E"]) * 100.0)

    x = np.arange(len(labels))
    w = 0.26
    ax1.bar(x - w, e_s17, width=w, color=C_VERM, alpha=0.88, label="Stage 17 Neon 4-axis M")
    ax1.bar(x, e_neon, width=w, color=C_BLUE, alpha=0.92, label="Stage 18 Neon RK8 direct")
    ax1.bar(x + w, e_codex, width=w, color=C_GREEN, alpha=0.88, label="Stage 17 Codex DOP853 direct")

    ax1.set_yscale("log")
    ax1.set_ylim(0.08, 260.0)
    ax1.axhline(20.0, color=C_DARK, linestyle=":", linewidth=1.1, label="Quality gate E = 20%")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.5)
    ax1.set_ylabel("Relative vector residual E at seg 1740 (%)", fontsize=10)
    ax1.set_title("(a) Part A1/A2: Direct Perturbation vs 4-Axis M (n = 128k)", fontsize=11, fontweight="bold")
    style_axes(ax1)

    # Annotate the 7.3x and 9.2x drops on N96 1e-7
    for idx, drop_txt in [(5, "7.3x drop\n(77.3%→10.6%)"), (7, "9.2x drop\n(97.9%→10.6%)")]:
        ax1.annotate(
            drop_txt,
            xy=(idx - w, e_s17[idx]),
            xytext=(idx - 0.55, 130.0 if idx == 5 else 150.0),
            fontsize=7.8,
            fontweight="bold",
            color=C_VERM,
            ha="center",
            arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.0),
        )
    ax1.legend(loc="upper left", fontsize=8.0, frameon=True, framealpha=0.92)

    # Panel (b): Part A3 persist3 16-row endpoint correction (1900 old vs 1898 corrected)
    # Sort neatly by start_seg, seed, source, steps
    p3_sorted = sorted(
        p3,
        key=lambda r: (int(r["start_seg"]), r["seed"], r["source"], int(r["steps_per_seg"])),
    )
    y_pos = np.arange(len(p3_sorted))
    old_v = np.array([float(r["old_final_deg_1900"]) for r in p3_sorted])
    new_v = np.array([float(r["new_final_deg_1898"]) for r in p3_sorted])
    cr_v = np.array([float(r["cross_review_at_1898"]) for r in p3_sorted])
    ylabs = [
        f"{r['seed']} s{r['start_seg']} {r['source']} {int(r['steps_per_seg'])//1000}k"
        for r in p3_sorted
    ]

    for i in range(len(p3_sorted)):
        ax2.plot([old_v[i], new_v[i]], [y_pos[i], y_pos[i]], color=C_GRAY, lw=1.4, zorder=1)
    ax2.scatter(old_v, y_pos, color=C_VERM, marker="o", s=34, zorder=3, label="Stage 17 old final_deg (seg 1900)")
    ax2.scatter(new_v, y_pos, color=C_BLUE, marker="s", s=36, zorder=4, label="Stage 18 corrected (valid seg 1898)")
    ax2.scatter(cr_v, y_pos, facecolors="none", edgecolors=C_GREEN, marker="D", s=64, lw=1.3, zorder=5,
                label="Cross-review at_1898 (diff ≤ 3.3e-11°)")

    ax2.axvline(0.0, color=C_DARK, lw=0.8, alpha=0.5)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(ylabs, fontsize=7.8)
    ax2.set_xlim(-62.0, 42.0)
    ax2.set_xlabel("Final persist3 resonance angle (deg)", fontsize=10)
    ax2.set_title("(b) Part A3: Stage 17 persist3 16-Row Endpoint Errata", fontsize=11, fontweight="bold")
    style_axes(ax2)
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)

    fig.suptitle(
        "Stage 18 Part A (Neon Independent): Direct-Perturbation Verification & Stage 17 persist3 Endpoint Fix",
        fontsize=12.5,
        fontweight="bold",
        y=0.96,
    )
    out = FIGS / "fig1_s18_partA_direct.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def make_fig2() -> Path:
    """Part B: Q1 anti-parallel cancellation & Q2 C128/N96 ordering reversal + edge curves."""
    q1 = load_csv(DATA / "b_q1_superposition.csv")
    q2 = load_csv(DATA / "b_q2_c128_over_n96.csv")
    edges = load_csv(DATA / "b_pairs_edges.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.8, 5.4), dpi=220)
    fig.subplots_adjust(wspace=0.27, left=0.05, right=0.985, top=0.85, bottom=0.16)

    # Panel (a): Q1 Anti-Parallel Cancellation on C128_C and N96_C (128k, 1e-8)
    q1_lookup = {}
    for r in q1:
        if r["n"] == "128000" and r["power"] == "8":
            q1_lookup[(r["center"], r["target_dir"])] = r

    groups = [("0", "C128 (C)"), ("2", "N96 (C)")]
    xg = np.arange(len(groups))
    w = 0.18
    t_vals = [float(q1_lookup[(c, "direct")]["norm_tan_term"]) for c, _ in groups]
    n_vals = [float(q1_lookup[(c, "direct")]["norm_norm_term"]) for c, _ in groups]
    d_vals = [float(q1_lookup[(c, "direct")]["G_obs"]) for c, _ in groups]
    f_vals = [float(q1_lookup[(c, "flip")]["G_obs"]) for c, _ in groups]

    b1 = ax1.bar(xg - 1.5 * w, t_vals, width=w, color=C_SKY, label=r"$|\sqrt{1-\alpha^2}\,R_{\mathrm{flat}}|$")
    b2 = ax1.bar(xg - 0.5 * w, n_vals, width=w, color=C_ORANGE, label=r"$|\alpha\,R_{\mathrm{normal}}|$")
    b3 = ax1.bar(xg + 0.5 * w, d_vals, width=w, color=C_BLUE, label=r"$G(\mathrm{direct})$ (180.00° cancel)")
    b4 = ax1.bar(xg + 1.5 * w, f_vals, width=w, color=C_VERM, label=r"$G(\mathrm{flip})$ (0.00° add)")

    ax1.set_yscale("log")
    ax1.set_ylim(0.25, 4.5e4)
    ax1.set_xticks(xg)
    ax1.set_xticklabels([g[1] for g in groups], fontsize=10)
    ax1.set_ylabel("Dimensionless gain magnitude at seg 1740", fontsize=10)
    ax1.set_title("(a) Q1: ~98.9% Anti-Parallel Cancellation", fontsize=11, fontweight="bold")
    style_axes(ax1)

    # Bar value labels
    for bars in (b1, b2, b3, b4):
        for bar in bars:
            v = bar.get_height()
            txt = f"{v:.1f}" if v >= 10 else f"{v:.2f}"
            ax1.text(
                bar.get_x() + bar.get_width() / 2.0,
                v * 1.16,
                txt,
                ha="center",
                va="bottom",
                fontsize=7.6,
                fontweight="bold",
            )

    ax1.text(
        0.52,
        0.60,
        "80/80 linear superpositions pass\nmax residual = 0.634% (gate ≤ 20%)\ncancel: 88.9x (C128), 112.2x (N96)",
        transform=ax1.transAxes,
        ha="left",
        va="bottom",
        fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F4F6F9", edgecolor=C_BLUE, lw=0.9),
    )
    ax1.legend(loc="upper right", fontsize=7.4, frameon=True, framealpha=0.93)

    # Panel (b): Q2 C128 / N96 gain ratio across all 8 directions (n=128k, 1e-8)
    dirs_order = ["direct", "flat", "flip", "turn0", "turn", "normal", "swap", "swaprev"]
    q2_C = {r["direction"]: float(r["ratio_1740"]) for r in q2 if r["n"] == "128000" and r["power"] == "8" and r["source"] == "C"}
    q2_N = {r["direction"]: float(r["ratio_1740"]) for r in q2 if r["n"] == "128000" and r["power"] == "8" and r["source"] == "N"}

    xd = np.arange(len(dirs_order))
    wd = 0.34
    rC = [q2_C[d] for d in dirs_order]
    rN = [q2_N[d] for d in dirs_order]

    ax2.axhspan(0.5, 2.0, color=C_GRAY, alpha=0.14, label="Neutral band [0.5, 2.0]")
    ax2.axhline(1.0, color=C_DARK, lw=0.9, ls="--")
    ax2.axhline(2.0, color=C_BLUE, lw=0.9, ls=":")
    ax2.axhline(0.5, color=C_VERM, lw=0.9, ls=":")

    colors_C = [C_VERM if v < 0.5 else C_BLUE for v in rC]
    colors_N = [C_ORANGE if v < 0.5 else C_SKY for v in rN]
    ax2.bar(xd - wd / 2, rC, width=wd, color=colors_C, edgecolor="none", label="Source C (blue ≥2x / red ≤0.5x)")
    ax2.bar(xd + wd / 2, rN, width=wd, color=colors_N, edgecolor="none", label="Source N (sky ≥2x / orange ≤0.5x)")

    ax2.set_yscale("log")
    ax2.set_ylim(0.12, 110.0)
    ax2.set_xticks(xd)
    ax2.set_xticklabels(dirs_order, rotation=28, ha="right", fontsize=8.8)
    ax2.set_ylabel(r"$G(\mathrm{C128}) / G(\mathrm{N96})$ at seg 1740", fontsize=10)
    ax2.set_title("(b) Q2: C128 / N96 Ordering Reversal on swap", fontsize=11, fontweight="bold")
    style_axes(ax2)

    for i, d in enumerate(dirs_order):
        v = rC[i]
        ax2.text(i, v * 1.18, f"{v:.2f}x" if v < 10 else f"{v:.1f}x", ha="center", va="bottom", fontsize=7.5, fontweight="bold")

    ax2.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.93)

    # Panel (c): Edge-by-edge G(edge) over 1720..1740 (source C, 128k, 1e-8)
    ed_map: Dict[tuple, List[tuple]] = {}
    for r in edges:
        if r["n"] == "128000" and r["power"] == "8" and r["source"] == "C":
            key = (r["seed"], r["direction"])
            ed_map.setdefault(key, []).append((int(r["edge"]), float(r["G"])))

    plot_dirs = [
        ("direct", C_BLUE, "direct"),
        ("flat", C_GREEN, "flat"),
        ("swap", C_VERM, "swap"),
        ("turn", C_PURPLE, "turn"),
        ("normal", C_ORANGE, "normal"),
    ]
    for dname, col, lbl in plot_dirs:
        pts_c = sorted(ed_map[("C128", dname)])
        pts_n = sorted(ed_map[("N96", dname)])
        ax3.plot([p[0] for p in pts_c], [p[1] for p in pts_c], color=col, ls="-", lw=1.8, label=lbl)
        ax3.plot([p[0] for p in pts_n], [p[1] for p in pts_n], color=col, ls="--", lw=1.5, alpha=0.85)

    # Add dummy line for dashed legend
    ax3.plot([], [], color=C_DARK, ls="-", lw=1.6, label="Solid = C128")
    ax3.plot([], [], color=C_DARK, ls="--", lw=1.5, label="Dashed = N96")

    ax3.set_yscale("log")
    ax3.set_xlim(1720, 1740)
    ax3.set_ylim(0.05, 2.2e5)
    ax3.set_xticks([1720, 1725, 1730, 1735, 1740])
    ax3.set_xlabel("Segment edge", fontsize=10)
    ax3.set_ylabel("Gain G(edge)", fontsize=10)
    ax3.set_title("(c) Edge Evolution 1720→1740 (Source C, 128k)", fontsize=11, fontweight="bold")
    style_axes(ax3)
    ax3.legend(loc="lower right", ncol=2, fontsize=7.2, frameon=True, framealpha=0.93)

    fig.suptitle(
        "Stage 18 Part B (Neon Independent): Q1 Linear Superposition Cancellation & Q2 C128/N96 Ordering Reversal",
        fontsize=12.5,
        fontweight="bold",
        y=0.96,
    )
    out = FIGS / "fig2_s18_partB_q1_q2.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def make_fig3() -> Path:
    """Part B: Q3 tangential effect vs pure 2-body Kepler & Stage 17 4-axis M error scaling."""
    kvr = load_csv(DATA / "b_kepler_vs_fullY_ratios.csv")
    kep = load_csv(DATA / "b_kepler_control_1740.csv")
    p1740 = load_csv(DATA / "b_pairs_1740.csv")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.8, 5.4), dpi=220)
    fig.subplots_adjust(wspace=0.28, left=0.05, right=0.985, top=0.85, bottom=0.16)

    # Panel (a): Q3 turn/direct and turn0/flat in Full Y vs Pure 2-Body Kepler (power=8)
    scopes = ["C128_C", "C128_N", "N96_C", "N96_N"]
    kvr_map = {(r["metric"], r["scope"]): (float(r["fullY_128k_ratio"]), float(r["kepler_ratio"]))
               for r in kvr if r["power"] == "8"}

    x = np.arange(len(scopes))
    w = 0.19
    td_full = [kvr_map[("turn_over_direct", s)][0] for s in scopes]
    td_kep = [kvr_map[("turn_over_direct", s)][1] for s in scopes]
    t0_full = [kvr_map[("turn0_over_flat", s)][0] for s in scopes]
    t0_kep = [kvr_map[("turn0_over_flat", s)][1] for s in scopes]

    ax1.axhline(1.0, color=C_DARK, lw=0.9, ls="--")
    ax1.axhspan(0.5, 2.0, color=C_GRAY, alpha=0.13)
    ax1.bar(x - 1.5 * w, td_full, width=w, color=C_BLUE, label="Full Y: turn / direct (52–65x)")
    ax1.bar(x - 0.5 * w, td_kep, width=w, color=C_SKY, label="Kepler: turn / direct (~1.0x)")
    ax1.bar(x + 0.5 * w, t0_full, width=w, color=C_VERM, label="Full Y: turn0 / flat (0.17–0.27x)")
    ax1.bar(x + 1.5 * w, t0_kep, width=w, color=C_ORANGE, label="Kepler: turn0 / flat (0.79–1.27x)")

    ax1.set_yscale("log")
    ax1.set_ylim(0.08, 650.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(scopes, fontsize=9.2)
    ax1.set_ylabel("Within-center gain ratio at seg 1740", fontsize=10)
    ax1.set_title("(a) Q3: Tangential Effect (Full Y vs 2-Body Kepler)", fontsize=11, fontweight="bold")
    style_axes(ax1)
    ax1.legend(loc="upper left", fontsize=7.3, frameon=True, framealpha=0.94)

    # Panel (b): Full Y vs Kepler G(1740) ratio (G_fullY / G_kepler) across all 8 directions (C128_C & N96_C, 1e-8)
    dirs_order = ["direct", "flat", "turn0", "flip", "turn", "swap", "swaprev", "normal"]
    kep_map = {(r["seed"], r["direction"]): float(r["ratio_fullY_over_kepler"])
               for r in kep if r["power"] == "8" and r["source"] == "C"}

    xd = np.arange(len(dirs_order))
    wd = 0.35
    rc = [kep_map[("C128", d)] for d in dirs_order]
    rn = [kep_map[("N96", d)] for d in dirs_order]

    ax2.axhline(1.0, color=C_DARK, lw=1.0, ls="--", label="Full Y = Kepler (ratio = 1)")
    ax2.bar(xd - wd / 2, rc, width=wd, color=C_BLUE, label="C128_C (1e-8)")
    ax2.bar(xd + wd / 2, rn, width=wd, color=C_GREEN, label="N96_C (1e-8)")

    ax2.set_yscale("log")
    ax2.set_ylim(0.002, 5500.0)
    ax2.set_xticks(xd)
    ax2.set_xticklabels(dirs_order, rotation=28, ha="right", fontsize=8.8)
    ax2.set_ylabel(r"$G_{\mathrm{full\,Y}} / G_{\mathrm{Kepler}}$ at seg 1740", fontsize=10)
    ax2.set_title("(b) Full Y vs Pure 2-Body Kepler Gain Ratio", fontsize=11, fontweight="bold")
    style_axes(ax2)

    ax2.annotate("1211x", xy=(1 - wd / 2, rc[1]), xytext=(1 - wd / 2, rc[1] * 1.4),
                 ha="center", fontsize=7.6, fontweight="bold", color=C_BLUE)
    ax2.annotate("262x", xy=(2 - wd / 2, rc[2]), xytext=(2 - wd / 2, rc[2] * 1.4),
                 ha="center", fontsize=7.6, fontweight="bold", color=C_BLUE)
    ax2.annotate(
        "0.006x",
        xy=(0 - wd / 2, rc[0]),
        xytext=(0 - wd / 2 + 0.15, 0.065),
        ha="center",
        fontsize=7.5,
        fontweight="bold",
        color=C_BLUE,
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9),
    )
    ax2.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.92)

    # Panel (c): Stage 17 Neon 4-axis M relative vector error vs G_1740 (all 4 centers x 8 dirs x 2 eps, n=128k)
    g8, e8, g7, e7 = [], [], [], []
    for r in p1740:
        if r["n"] != "128000":
            continue
        gv = float(r["G_1740"])
        ev = float(r["s17_M_rel_vec_err"])
        if r["power"] == "8":
            g8.append(gv); e8.append(ev)
        else:
            g7.append(gv); e7.append(ev)

    g_ref = np.logspace(-0.3, 5.0, 200)
    ax3.plot(g_ref, 5e-3 / g_ref, color=C_BLUE, ls=":", lw=1.1, alpha=0.7, label=r"$\propto 1/G$ guide ($10^{-8}$)")
    ax3.plot(g_ref, 6e-1 / g_ref, color=C_VERM, ls=":", lw=1.1, alpha=0.7, label=r"$\propto 1/G$ guide ($10^{-7}$)")
    ax3.scatter(g8, e8, color=C_BLUE, marker="o", s=34, alpha=0.85, label="1e-8 (all 32 cells)")
    ax3.scatter(g7, e7, color=C_VERM, marker="^", s=38, alpha=0.85, label="1e-7 (all 32 cells)")

    ax3.axhline(0.20, color=C_DARK, ls="--", lw=0.9, alpha=0.7, label="20% gate")
    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlim(0.4, 1.3e5)
    ax3.set_ylim(1e-7, 2.5)
    ax3.set_xlabel("Observed gain G at seg 1740", fontsize=10)
    ax3.set_ylabel("Stage 17 4-axis M relative vector error", fontsize=10)
    ax3.set_title("(c) Stage 17 4-Axis M Cancellation Scaling (~1/G)", fontsize=11, fontweight="bold")
    style_axes(ax3)

    ax3.annotate(
        "N96 direct 1e-7\n(G=0.67–0.83, E=77–98%)",
        xy=(0.75, 0.90),
        xytext=(5.5, 0.62),
        fontsize=7.6,
        fontweight="bold",
        color=C_VERM,
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.0),
    )
    ax3.annotate(
        "N96 turn0 1e-7\n(G=6.3, E=9.4%)",
        xy=(6.3, 0.094),
        xytext=(40.0, 0.055),
        fontsize=7.4,
        color=C_VERM,
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9),
    )
    ax3.legend(loc="lower left", fontsize=7.3, frameon=True, framealpha=0.93)

    fig.suptitle(
        "Stage 18 Part B (Neon Independent): Q3 Tangential Shear vs Pure 2-Body Kepler & Stage 17 4-Axis M Error Audit",
        fontsize=12.5,
        fontweight="bold",
        y=0.96,
    )
    out = FIGS / "fig3_s18_partB_q3_kepler_M.png"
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
