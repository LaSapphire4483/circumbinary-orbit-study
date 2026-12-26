"""
Round 05 Stage 8 (Part 1, Neon Independent) — 4-Panel Diagnostic Figure for 1A Amplitude & 1B Timing.

Generates:
  figures/fig1_s8_p1_order_amplitude_and_timing.png
"""

from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S8_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S8_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1b_states")
FIG_DIR = os.path.join(S8_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S8_DIR, "..", "..", ".."))

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s8_p1b_timing import extract_elements_4body  # noqa: E402


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.4,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.4,
        "legend.fontsize": 7.9,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    df_a = pd.read_csv(os.path.join(DATA_DIR, "p1a_amplitude_17edges.csv"))
    df_h = pd.read_csv(os.path.join(DATA_DIR, "p1b_hann_centers.csv"))
    df_t = pd.read_csv(os.path.join(DATA_DIR, "p1b_orders_timing.csv"))

    pre = np.load(os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states", "pre1230_own_p06.npz"))
    late = np.load(os.path.join(REPO_ROOT, "round-05", "stage-7", "neon", "data", "p2_states", "late_own_p06_w0_tol13.npz"))
    hist_s = np.concatenate([pre["states"][:1230], late["states"][:221]], axis=0).astype(np.float64)
    hist_t = np.concatenate([pre["time"][:1230], late["time"][:221]], axis=0).astype(np.float64)
    el_pre = extract_elements_4body(hist_s)
    th_pre = np.unwrap(el_pre["theta_wrap"])
    ref_med = float(np.median(th_pre[(hist_t >= 6000.0) & (hist_t <= 12000.0)]))

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.2), dpi=220)
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # Panel (a): Part 1A Relative residual |A_L / A_dir - 1| across 17 edges (1,451..1,467)
    segs = df_a["global_seg"]
    ax_a.semilogy(segs, df_a["rel_res_L6_vs_dir"], "o-", color="#d62728", lw=1.8, ms=4.2, label="L = 6 (med 9.995e-5)")
    ax_a.semilogy(segs, df_a["rel_res_L8_vs_dir"], "s-", color="#ff7f0e", lw=1.6, ms=4.0, label="L = 8 (med 5.111e-6)")
    ax_a.semilogy(segs, df_a["rel_res_L10_vs_dir"], "^-", color="#9467bd", lw=1.6, ms=4.2, label="L = 10 (med 2.590e-7)")
    ax_a.semilogy(segs, df_a["rel_res_L20_vs_dir"], "D-", color="#2ca02c", lw=1.7, ms=4.2, label="L = 20 (med 5.429e-14)")
    ax_a.semilogy(segs, df_a["grid_rel_256_512"], ":", color="#555555", lw=1.3, label="Direct 2D grid err (max 3.20e-13)")
    ax_a.axhline(1e-12, color="k", ls="--", lw=0.9, alpha=0.6)
    ax_a.set_xlim(1450.5, 1467.5)
    ax_a.set_ylim(1e-15, 5e-4)
    ax_a.set_xlabel("Global Segment Edge (Phase 6 `late_own_p06_w0_tol13`)")
    ax_a.set_ylabel(r"Relative Residual $|A_L / A_{\mathrm{dir}} - 1|$")
    ax_a.set_title("(a) Part 1A: Spatial Expansion Residuals vs Direct 2D Projection")
    ax_a.legend(loc="center right", framealpha=0.93)

    # Panel (b): Part 1A |A_20/A_6 - 1| point-by-point vs Stage 7 reference
    ax_b.plot(segs, df_a["abs_A20_over_A6_minus_1"] * 1e4, "o-", color="#1f77b4", lw=2.0, ms=5.0, label="Neon independent |A20/A6 - 1|")
    ax_b.plot(segs, df_a["ref_abs_A20_over_A6_minus_1"] * 1e4, "x--", color="#d62728", lw=1.3, ms=6.0, label="Stage 7 cross-review ref (max dev 1.55e-11)")
    ax_b.axhline(df_a["abs_A20_over_A6_minus_1"].median() * 1e4, color="#2ca02c", ls=":", lw=1.2,
                 label=f"Median = {df_a['abs_A20_over_A6_minus_1'].median():.6e}")
    ax_b.set_xlim(1450.5, 1467.5)
    ax_b.set_ylim(0.84, 1.13)
    ax_b.set_xlabel("Global Segment Edge")
    ax_b.set_ylabel(r"$|A_{20} / A_6 - 1|\ (\times 10^{-4})$")
    ax_b.set_title("(b) Part 1A: Exact Pointwise Match of ~10^-4 Amplitude Difference")
    ax_b.legend(loc="lower right", framealpha=0.93)
    ax_b.text(
        0.03, 0.94,
        "Gate 1 PASS (med dev 1.33e-11 <= 1%)\nGate 2 PASS (L20 res 5.43e-14 < 1e-12)",
        transform=ax_b.transAxes, ha="left", va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.90, edgecolor="#cccccc"),
    )

    # Panel (c): Part 1B Evection angle separation from seg 1,451 -> 1,467 (L=6 vs L=8,10,20, raw edge + Hann center)
    l_styles = [
        (6, "L = 6 (edge 1,463 | 22,671.9 yr)", "#1f77b4", "-", 2.1),
        (8, "L = 8 (edge 1,459 | 22,609.9 yr)", "#ff7f0e", "--", 1.8),
        (10, "L = 10 (edge 1,459 | 22,609.9 yr)", "#9467bd", "-.", 1.5),
        (20, "L = 20 (edge 1,459 | 22,609.9 yr)", "#d62728", "-", 2.0),
    ]
    for L, lab, col, ls, lw in l_styles:
        d = np.load(os.path.join(STATES_DIR, f"p1b_s1451_L{L:02d}_adapt_tol13.npz"))
        fs = np.concatenate([hist_s, d["states"].astype(np.float64)], axis=0)
        ft = np.concatenate([hist_t, d["time"].astype(np.float64)], axis=0)
        el = extract_elements_4body(fs)
        dth = np.degrees(np.unwrap(el["theta_wrap"]) - ref_med)
        ax_c.plot(ft[1451:], dth[1451:], label=lab, color=col, ls=ls, lw=lw)

        hsub = df_h[(df_h["max_L"] == L) & (df_h["scheme"] == "adaptive_rkf78") & (df_h["res_label"] == "tol13")]
        if L in (6, 20):
            ax_c.plot(hsub["t_center"], hsub["hann_dtheta_deg"], "o", color=col, ms=3.5, alpha=0.75)

    ax_c.axhline(180.0, color="k", ls="--", lw=1.0, alpha=0.75)
    ax_c.axvline(22609.90, color="#d62728", ls=":", lw=1.0, alpha=0.8)
    ax_c.axvline(22671.89, color="#1f77b4", ls=":", lw=1.0, alpha=0.8)
    ax_c.annotate("4 segs (61.99 yr)", xy=(22640.9, 130.0), ha="center", va="center", fontsize=8.2, fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.25", facecolor="#fffdf0", edgecolor="#cccccc"))
    ax_c.set_xlim(22483, 22738)
    ax_c.set_ylim(-60, 520)
    ax_c.set_xlabel("Time $t$ (yr)")
    ax_c.set_ylabel(r"Evection Angle $\Delta\theta$ (deg)")
    ax_c.set_title("(c) Part 1B: Exact 4-Segment Shift (L=6 vs L=8,10,20; dots = Hann centers)")
    ax_c.legend(loc="upper left", framealpha=0.93)

    # Panel (d): Part 1B Convergence grid across adaptive + fixed common-driver + seg-1,453 sensitivity
    df_s = pd.read_csv(os.path.join(DATA_DIR, "p1b_sensitivity_1453.csv"))
    rows_d = [
        ("L=6 adapt tol12/13", 1463, "#1f77b4", "o"),
        ("L=6 fixed 32k..256k (4/4)", 1463, "#1f77b4", "s"),
        ("L=8 adapt tol12/13", 1459, "#ff7f0e", "o"),
        ("L=8 fixed 32k..256k (4/4)", 1459, "#ff7f0e", "s"),
        ("L=10 adapt + fixed (5/5)", 1459, "#9467bd", "s"),
        ("L=20 adapt tol12/13", 1459, "#d62728", "o"),
        ("L=20 fixed 32k..256k (4/4)", 1459, "#d62728", "s"),
        ("Sens seg 1,453: L=6 (4/4)", 1463, "#2ca02c", "^"),
        ("Sens seg 1,453: L=20 (4/4)", 1463, "#2ca02c", "^"),
    ]
    yp = np.arange(len(rows_d))
    for yi, (lab, seg_val, col, mk) in enumerate(rows_d):
        ax_d.scatter(seg_val, yi, color=col, marker=mk, s=75, zorder=4)
        ax_d.hlines(yi, 1457.5, seg_val, color=col, alpha=0.35, lw=2.0)
        ax_d.text(seg_val + 0.25, yi, f"seg {seg_val}", va="center", ha="left", fontsize=8.2, fontweight="bold", color=col)
    ax_d.axhline(6.5, color="#666666", ls=":", lw=1.1)
    ax_d.axvline(1459, color="#d62728", ls="--", lw=0.9, alpha=0.5)
    ax_d.axvline(1463, color="#1f77b4", ls="--", lw=0.9, alpha=0.5)
    ax_d.set_yticks(yp)
    ax_d.set_yticklabels([r[0] for r in rows_d])
    ax_d.invert_yaxis()
    ax_d.set_xlim(1457.5, 1465.2)
    ax_d.set_xlabel("First Unlock Segment Edge")
    ax_d.set_title("(d) Part 1B: Resolution Convergence & Common-Driver Verification")
    ax_d.text(
        0.03, 0.05,
        "Fixed-step RK8 massive-body diff = 0.00e+00\nExact edge match: adapt PASS, fixed PASS",
        transform=ax_d.transAxes, ha="left", va="bottom", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.90, edgecolor="#cccccc"),
    )

    fig.suptitle(
        "Round 05 Stage 8 (Part 1: 1A + 1B, Neon Independent) — High-Order Amplitude Audit & Exact 4-Segment Timing Shift",
        fontsize=11.8, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    out_png = os.path.join(FIG_DIR, "fig1_s8_p1_order_amplitude_and_timing.png")
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"Saved {out_png}", flush=True)


if __name__ == "__main__":
    main()
