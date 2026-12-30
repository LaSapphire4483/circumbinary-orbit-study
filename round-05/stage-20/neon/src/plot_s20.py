#!/usr/bin/env python3
"""
Round 05 Stage 20 (Neon Independent) — Publication-Grade Figures for B1 and B2.

Generates:
  - figures/fig1_s20_b1_trough_formation.png
  - figures/fig2_s20_b2_strength_sweep.png
  - figures/fig3_s20_b2_twopath_decomp.png
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[4]
S20_NEON = REPO / "round-05" / "stage-20" / "neon"
DATA_DIR = S20_NEON / "data"
STATES_DIR = DATA_DIR / "states"
FIG_DIR = S20_NEON / "figures"

H_SEG = 15.496846586151104
DAYS_PER_SEG = H_SEG * 365.25

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 160,
    "savefig.dpi": 220,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def extract_b1_scalars(yABD: np.ndarray, k_start: int, n_steps: int):
    t = 1729.0 + (k_start + np.arange(len(yABD))) / n_steps
    y = yABD[:, 0:4]
    A = yABD[:, 4:8]
    B = yABD[:, 8:12]
    D = yABD[:, 12:16]
    a1 = np.linalg.norm(A, axis=1)
    b1 = np.linalg.norm(B, axis=1)
    d = a1 - b1
    L = d * d
    Q = a1 * b1 * np.sum((A / a1[:, None] + B / b1[:, None]) ** 2, axis=1)
    G = np.linalg.norm(D, axis=1)
    r_approx = np.linalg.norm(y[:, 0:2], axis=1)
    return t, G, d, L, Q, a1, b1, r_approx


def make_fig1() -> None:
    dN = np.load(STATES_DIR / "L0_N96_N_128000.npz", allow_pickle=False)
    dC = np.load(STATES_DIR / "L0_N96_C_128000.npz", allow_pickle=False)
    b1_df = pd.read_csv(DATA_DIR / "b1_trough_formation.csv")
    anat_df = pd.read_csv(DATA_DIR / "b1_trough_anatomy_points.csv")

    tN, GN, dN_s, LN, QN, a1N, _, rN = extract_b1_scalars(dN["win1_yABD"], int(dN["win1_start_step"]), 128000)
    tC, GC, dC_s, LC, QC, _, _, _ = extract_b1_scalars(dC["win2_yABD"], int(dC["win2_start_step"]), 128000)

    rN_info = b1_df[(b1_df["provider"] == "N") & (b1_df["n"] == 128000) & (b1_df["resolution"] != "grid_32000")].iloc[0]
    rC_info = b1_df[(b1_df["provider"] == "C") & (b1_df["n"] == 128000) & (b1_df["resolution"] != "grid_32000")].iloc[0]

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8))

    # Panel (a): N96_N two-trough ranking switch (G, |d|, sqrt(Q))
    ax = axes[0, 0]
    t0_N = float(rN_info["t_br_L"])
    days_N = (tN - t0_N) * DAYS_PER_SEG
    mN = (days_N >= -8.0) & (days_N <= 52.0)
    ax.plot(days_N[mN], GN[mN] * 1e3, color="#0b3c5d", lw=2.0, label=r"$G = \|D\|$")
    ax.plot(days_N[mN], np.abs(dN_s[mN]) * 1e3, color="#d95f02", lw=1.4, ls="--", label=r"$\sqrt{L} = |\|A\|-\|B\||$")
    ax.plot(days_N[mN], np.sqrt(QN[mN]) * 1e3, color="#1b9e77", lw=1.4, ls="-.", label=r"$\sqrt{Q} = \sqrt{a_1 b_1}\|\hat{A}+\hat{B}\|$")

    d_near = (float(rN_info["t_near"]) - t0_N) * DAYS_PER_SEG
    d_peak = (float(rN_info["t_peak"]) - t0_N) * DAYS_PER_SEG
    d_min = (float(rN_info["t_min"]) - t0_N) * DAYS_PER_SEG
    ax.scatter([d_near, d_peak, d_min],
               [float(rN_info["G_near"]) * 1e3, float(rN_info["G_peak"]) * 1e3, float(rN_info["G_min"]) * 1e3],
               c=["#e6ab02", "#e41a1c", "#006d84"], s=55, zorder=6, edgecolor="black", lw=0.7)
    ax.axvline(0.0, color="#666666", lw=1.0, ls=":", label="Equal-length bracket (0 d)")
    ax.annotate(f"Equal-length trough\n0.13 d, G={rN_info['G_near']*1e3:.3f}e-3",
                xy=(d_near, rN_info["G_near"] * 1e3), xytext=(4.0, 0.14),
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#555555"), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.22", fc="#fff8dc", ec="#c79b00", lw=0.8))
    ax.annotate(f"Intervening peak (+219.2%)\n{d_peak:.1f} d, G={rN_info['G_peak']*1e3:.3f}e-3",
                xy=(d_peak, rN_info["G_peak"] * 1e3), xytext=(22.0, 1.38),
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#b2182b"), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.22", fc="#fde8e8", ec="#b2182b", lw=0.8))
    ax.annotate(f"Global minimum\n+{d_min:.2f} d, G={rN_info['G_min']*1e3:.3f}e-3",
                xy=(d_min, rN_info["G_min"] * 1e3), xytext=(27.5, 0.56),
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#006d84"), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.22", fc="#e5f4f3", ec="#006d84", lw=0.8))
    ax.set_xlim(-8, 52)
    ax.set_ylim(0, 1.68)
    ax.set_xlabel("Days since equal-length crossing (1729.258016 seg)")
    ax.set_ylabel(r"Linear Response Amplitude ($\times 10^{-3}$)")
    ax.set_title("(a) N96 · N (128k native): Two-Trough Ranking Switch (+41.4 d)")
    ax.legend(loc="upper left", framealpha=0.92)

    # Panel (b): N96_N log(L, Q, G^2) + orbital radius / amplitude modulation
    ax = axes[0, 1]
    ax.semilogy(days_N[mN], (GN[mN] ** 2), color="#0b3c5d", lw=2.0, label=r"$G^2 \approx L + Q$")
    ax.semilogy(days_N[mN], np.maximum(LN[mN], 1e-16), color="#d95f02", lw=1.4, ls="--", label=r"$L = d^2$")
    ax.semilogy(days_N[mN], QN[mN], color="#1b9e77", lw=1.5, ls="-.", label=r"$Q = a_1 b_1 \|\hat{A}+\hat{B}\|^2$")
    ax.axvline(0.0, color="#666666", lw=0.9, ls=":")
    ax.axvline(d_peak, color="#e41a1c", lw=0.9, ls=":")
    ax.axvline(d_min, color="#006d84", lw=0.9, ls=":")
    ax.set_xlim(-8, 52)
    ax.set_ylim(1e-12, 1e-5)
    ax.set_xlabel("Days since equal-length crossing")
    ax.set_ylabel(r"Squared Components $G^2, L, Q$")
    ax.set_title("(b) N96 · N: L/Q Trade-off & Orbital Radius Modulation")
    ax2 = ax.twinx()
    ax2.plot(days_N[mN], rN[mN], color="#7570b3", lw=1.2, alpha=0.65, label=r"Approx. planet $r$ (AU)")
    ax2.set_ylabel("Planet Distance r (AU)", color="#5a5396")
    ax2.tick_params(axis="y", labelcolor="#5a5396")
    ax2.set_ylim(0.18, 0.43)
    ax2.grid(False)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="lower right", framealpha=0.92, fontsize=7.6)

    # Panel (c): N96_C contrast (NO ranking switch, lag ~ 0 d)
    ax = axes[1, 0]
    t0_C = float(rC_info["t_br_L"])
    days_C = (tC - t0_C) * DAYS_PER_SEG
    mC = (days_C >= -20.0) & (days_C <= 20.0)
    ax.plot(days_C[mC], GC[mC] * 1e3, color="#0b3c5d", lw=2.0, label=r"$G = \|D\|$")
    ax.plot(days_C[mC], np.abs(dC_s[mC]) * 1e3, color="#d95f02", lw=1.4, ls="--", label=r"$\sqrt{L} = |d|$")
    ax.plot(days_C[mC], np.sqrt(QC[mC]) * 1e3, color="#1b9e77", lw=1.4, ls="-.", label=r"$\sqrt{Q}$")
    ax.axvline(0.0, color="#666666", lw=1.0, ls=":", label="Equal-length crossing (0 d)")
    ax.scatter([0.0], [float(rC_info["G_min"]) * 1e3], color="#006d84", s=55, zorder=6, edgecolor="black")
    ax.annotate(f"Single global min at equal length\nlag = -0.04 to 0.00 d\nG = {rC_info['G_min']*1e3:.3f}e-3 (Q already low)",
                xy=(0.0, float(rC_info["G_min"]) * 1e3), xytext=(4.5, 0.72),
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#006d84"), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.22", fc="#e5f4f3", ec="#006d84", lw=0.8))
    ax.set_xlim(-20, 20)
    ax.set_ylim(0, 1.5)
    ax.set_xlabel("Days since equal-length crossing (1729.981945 seg)")
    ax.set_ylabel(r"Linear Response Amplitude ($\times 10^{-3}$)")
    ax.set_title("(c) N96 · C (128k native): Coincident Minimum (No Switch)")
    ax.legend(loc="upper left", framealpha=0.92)

    # Panel (d): Multi-cadence lag convergence (6400 -> 32000 -> 96k native -> 128k native)
    ax = axes[1, 1]
    a2_df = pd.read_csv(DATA_DIR / "a2_posthoc_lag_verify.csv")
    s19_N = a2_df[(a2_df["team"] == "N") & (a2_df["center"] == 3) & (a2_df["n"] == 128000)].iloc[0]
    s19_C = a2_df[(a2_df["team"] == "N") & (a2_df["center"] == 2) & (a2_df["n"] == 128000)].iloc[0]
    g32_N = b1_df[(b1_df["provider"] == "N") & (b1_df["n"] == 128000) & (b1_df["resolution"] == "grid_32000")].iloc[0]
    g32_C = b1_df[(b1_df["provider"] == "C") & (b1_df["n"] == 128000) & (b1_df["resolution"] == "grid_32000")].iloc[0]
    gn96_N = b1_df[(b1_df["provider"] == "N") & (b1_df["n"] == 96000) & (b1_df["resolution"] != "grid_32000")].iloc[0]
    gn96_C = b1_df[(b1_df["provider"] == "C") & (b1_df["n"] == 96000) & (b1_df["resolution"] != "grid_32000")].iloc[0]

    labels = ["6,400/seg\n(S19 rescore)", "32,000/seg\n(S20 common)", "96k native\n(0.059 d/step)", "128k native\n(0.044 d/step)"]
    y_pos = np.arange(len(labels))
    N_mids = [0.5 * (r["lag_sample_lo_days"] + r["lag_sample_hi_days"]) for r in (s19_N, g32_N, gn96_N, rN_info)]
    N_errs = [0.5 * (r["lag_nbr_hi_days"] - r["lag_nbr_lo_days"]) for r in (s19_N, g32_N, gn96_N, rN_info)]
    C_mids = [0.5 * (r["lag_sample_lo_days"] + r["lag_sample_hi_days"]) for r in (s19_C, g32_C, gn96_C, rC_info)]
    C_errs = [0.5 * (r["lag_nbr_hi_days"] - r["lag_nbr_lo_days"]) for r in (s19_C, g32_C, gn96_C, rC_info)]

    ax.axvspan(35.0, 47.0, color="#d9f0e8", alpha=0.65, label="35–47 d retention gate")
    ax.axvline(0.0, color="#666666", lw=0.9, ls=":")
    ax.errorbar(N_mids, y_pos + 0.12, xerr=N_errs, fmt="o", color="#006d84", ecolor="#006d84", capsize=4, lw=1.6, ms=6, label="N96 · N (with neighbor range)")
    ax.errorbar(C_mids, y_pos - 0.12, xerr=C_errs, fmt="s", color="#d95f02", ecolor="#d95f02", capsize=4, lw=1.6, ms=5.5, label="N96 · C (with neighbor range)")
    for yi, nm in zip(y_pos, N_mids):
        ax.text(nm - 1.8, yi + 0.12, f"{nm:.2f} d", fontsize=8.0, color="#004d5e", ha="right", va="center")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.55, 3.55)
    ax.set_xlim(-6, 51)
    ax.set_xlabel("Lag from Equal-Length Bracket to Global Minimum (days)")
    ax.set_title("(d) Lag Convergence Across Resolutions (C vs N: 11.10 yr separate)")
    ax.legend(loc="center", framealpha=0.92, fontsize=7.8)

    fig.suptitle("Stage 20 Part B1: Trough Formation & Orbital-Phase Two-Trough Ranking Switch (Y, N96)", fontsize=12.0, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(FIG_DIR / "fig1_s20_b1_trough_formation.png")
    plt.close(fig)


def make_fig2() -> None:
    sm = pd.read_csv(DATA_DIR / "b2_strength_metrics.csv")
    mid = pd.read_csv(DATA_DIR / "b2_strength_midpoint.csv")
    sm128 = sm[sm["n"] == 128000]
    mid128 = mid[mid["n"] == 128000]

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.6))
    lams = [0.0, 0.5, 1.0]

    # Panel (a): Normalized progress (q(lam) - q(0)) / (q(1) - q(0)) vs lambda
    ax = axes[0]
    ax.plot([0, 1], [0, 1], color="#777777", ls="--", lw=1.2, label="Linear interpolation")
    styles = [
        (0, "1740", "C128 · C (1740)", "#1f78b4", "o", "-"),
        (0, "late_1735_1740", "C128 · C (late)", "#1f78b4", "^", ":"),
        (2, "1740", "N96 · C (1740)", "#d95f02", "s", "-"),
        (2, "late_1735_1740", "N96 · C (late)", "#d95f02", "D", ":"),
    ]
    for c, w, lab, col, mk, ls in styles:
        r = mid128[(mid128["center"] == c) & (mid128["window"] == w)].iloc[0]
        vals = [0.0, float(r["frac_progress_at_05"]), 1.0]
        ax.plot(lams, vals, color=col, marker=mk, ls=ls, lw=1.8, ms=6.5, label=f"{lab}: {vals[1]*100:.1f}% at 0.5")
    ax.set_xticks(lams)
    ax.set_xlabel(r"10∶2 Removal Strength $\lambda$")
    ax.set_ylabel(r"Fractional Shift $[q(\lambda)-q(0)] / [q(1)-q(0)]$")
    ax.set_title("(a) Concave Nonlinearity in q = ln(a1/b1)")
    ax.set_ylim(-0.04, 1.08)
    ax.legend(loc="lower right", framealpha=0.92, fontsize=7.6)

    # Panel (b): rho(lambda) vs lambda with 0.02 threshold
    ax = axes[1]
    ax.axhline(0.02, color="#b2182b", ls="--", lw=1.3, label=r"Near-cancellation gate $\rho = 0.02$")
    for c, w, lab, col, mk, ls in styles:
        r = mid128[(mid128["center"] == c) & (mid128["window"] == w)].iloc[0]
        rhos = [float(r["rho_0"]), float(r["rho_05"]), float(r["rho_1"])]
        ax.plot(lams, rhos, color=col, marker=mk, ls=ls, lw=1.8, ms=6.5, label=lab)
    ax.set_xticks(lams)
    ax.set_xlabel(r"10∶2 Removal Strength $\lambda$")
    ax.set_ylabel(r"Residual Ratio $\rho = \|A+B\| / (a_1 + b_1)$")
    ax.set_title(r"(b) $\rho(\lambda)$ Threshold Crossing at $\lambda = 0.5$")
    ax.set_ylim(0.0, 0.165)
    ax.legend(loc="center right", bbox_to_anchor=(0.98, 0.44), framealpha=0.92, fontsize=7.8)

    # Panel (c): Non-monotonic raw amplitudes a1(lam), b1(lam) normalized to lam=0 at 1740
    ax = axes[2]
    for c, lab_pref, col in ((0, "C128 · C", "#1f78b4"), (2, "N96 · C", "#d95f02")):
        sub = sm128[(sm128["center"] == c) & (sm128["window"] == "1740")].sort_values("lam")
        a_norm = sub["a1"].to_numpy() / float(sub["a1"].iloc[0])
        b_norm = sub["b1"].to_numpy() / float(sub["b1"].iloc[0])
        ax.plot(lams, a_norm, color=col, marker="o", ls="-", lw=1.9, ms=6.5, label=f"{lab_pref}: a1(λ)/a1(0)")
        ax.plot(lams, b_norm, color=col, marker="x", ls="--", lw=1.6, ms=7.0, label=f"{lab_pref}: b1(λ)/b1(0)")
    ax.axhline(1.0, color="#777777", lw=0.9, ls=":")
    ax.set_xticks(lams)
    ax.set_xlabel(r"10∶2 Removal Strength $\lambda$")
    ax.set_ylabel(r"Normalized Amplitude at Seg 1740")
    ax.set_title("(c) Non-Monotonic Raw Lengths vs Monotonic q")
    ax.legend(loc="upper left", framealpha=0.92, fontsize=7.8)

    fig.suptitle(r"Stage 20 Part B2: Strength Sweep ($\lambda = 0, 0.5, 1$, 128k; 96k & Provider N Identical)", fontsize=11.8, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(FIG_DIR / "fig2_s20_b2_strength_sweep.png")
    plt.close(fig)


def make_fig3() -> None:
    edges = pd.read_csv(DATA_DIR / "b2_twopath_edges.csv")
    verd = pd.read_csv(DATA_DIR / "b2_twopath_verdicts.csv")
    e128 = edges[edges["n"] == 128000]

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 5.1))

    # Panel (a) & (b): 1721..1740 symlog evolution of dq_E, dq_P on r=0 and r=1
    legend_handles = None
    legend_labels = None
    for ax, c, title_p in (
        (axes[0], 2, "(a) N96 · C (128k): Giant Opposing E & P (1721–1740)"),
        (axes[1], 0, "(b) C128 · C (128k): Giant Opposing E & P (1721–1740)"),
    ):
        sub0 = e128[(e128["center"] == c) & (e128["path_r"] == 0)].sort_values("epoch")
        sub1 = e128[(e128["center"] == c) & (e128["path_r"] == 1)].sort_values("epoch")
        ep = sub0["epoch"].to_numpy()
        ax.plot(ep, sub0["dq_E"], color="#d95f02", lw=1.7, marker="o", ms=3.8, label=r"Path $r=0$: $\Delta q_E$")
        ax.plot(ep, sub0["dq_P"], color="#1f78b4", lw=1.7, ls="--", marker="s", ms=3.5, label=r"Path $r=0$: $\Delta q_P$")
        ax.plot(ep, sub1["dq_E"], color="#e7298a", lw=1.3, alpha=0.85, marker="^", ms=3.5, label=r"Path $r=1$: $\Delta q_E$")
        ax.plot(ep, sub1["dq_P"], color="#1b9e77", lw=1.3, ls=":", marker="v", ms=3.5, label=r"Path $r=1$: $\Delta q_P$")
        ax.plot(ep, sub0["dq_net"], color="black", lw=2.2, zorder=6, label=r"Net $\Delta q = \Delta q_E + \Delta q_P$")
        ax.set_yscale("symlog", linthresh=0.1 if c == 2 else 0.02)
        ax.axhline(0.0, color="#555555", lw=0.8)
        ax.set_xlabel("Segment Edge Epoch")
        ax.set_ylabel(r"Signed Contribution to $\Delta q$ (symlog)")
        ax.set_title(title_p)
        if legend_handles is None:
            legend_handles, legend_labels = ax.get_legend_handles_labels()

    # Panel (c): Primary summary (1740 & late) showing path-sign reversal & 99.9%+ cancellation
    ax = axes[2]
    prim = verd[verd["window"].isin(["1740", "late_1735_1740"]) & verd["center"].isin([0, 2])].copy()
    prim["lbl"] = [
        f"{r['seed']}\n{'1740' if r['window']=='1740' else 'late'}"
        for _, r in prim.iterrows()
    ]
    x = np.arange(len(prim))
    w = 0.19
    ax.bar(x - 1.5 * w, prim["r0_dq_E_128k"], width=w, color="#d95f02")
    ax.bar(x - 0.5 * w, prim["r0_dq_P_128k"], width=w, color="#1f78b4")
    ax.bar(x + 0.5 * w, prim["r1_dq_E_128k"], width=w, color="#e7298a")
    ax.bar(x + 1.5 * w, prim["r1_dq_P_128k"], width=w, color="#1b9e77")
    ax.scatter(x, prim["dq_net_128k"], color="black", s=46, zorder=7)
    ax.set_yscale("symlog", linthresh=0.05)
    ax.axhline(0.0, color="#444444", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(prim["lbl"])
    ax.set_ylabel(r"Signed $\Delta q$ Components (symlog)")
    ax.set_title("(c) Primary Windows: All Mixed (Closure ≤ 4.9e-7)")

    fig.legend(legend_handles, legend_labels, loc="lower center", ncol=5, frameon=True, framealpha=0.95, fontsize=8.8, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle(r"Stage 20 Part B2: Two-Path Explicit ($E$) vs Orbit-Change ($P$) Decomposition ($\lambda=0 \to 1$)", fontsize=11.8, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0.08, 1, 0.94])
    fig.savefig(FIG_DIR / "fig3_s20_b2_twopath_decomp.png")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    print("[Plot] Generated all 3 publication-grade figures under figures/", flush=True)


if __name__ == "__main__":
    main()
