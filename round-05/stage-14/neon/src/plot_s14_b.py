#!/usr/bin/env python3
"""Generate Stage 14 Part B Figures:
  - figures/fig2_s14_partB_factorial.png
  - figures/fig3_s14_partB_harmonics_grid.png
"""

from __future__ import annotations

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


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    tr = pd.read_csv(DATA_DIR / "b_trajectories.csv")
    hm = pd.read_csv(DATA_DIR / "b_harmonics.csv")

    t128 = tr[tr["n_steps_seg"] == 128000].sort_values("edge")
    t96 = tr[tr["n_steps_seg"] == 96000].sort_values("edge")
    edges = t128["edge"].values

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.4,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
    })

    # =========================================================================
    # Figure 2: 2x2 Factorial Outer Angle, Bounded-Arm Zoom, and Pre-1384 Interaction
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.0), constrained_layout=True)

    # Panel (a): Full range 1300..1500 (128k solid, 96k dashed)
    ax = axes[0]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.1, alpha=0.85, label="$-180^\\circ$ threshold")
    ax.axvline(1384, color="#d62728", ls=":", lw=0.9, alpha=0.8)
    ax.axvline(1423, color="#ff7f0e", ls=":", lw=0.9, alpha=0.8)

    arm_styles = [
        ("theta_F_deg", "full (T=1384, −1)",          "#d62728", 2.1),
        ("theta_X_deg", "drop10 (T=1423, −1)",        "#ff7f0e", 2.1),
        ("theta_Y_deg", "drop11 (>1500, peak 77.0°)", "#1f77b4", 2.1),
        ("theta_D_deg", "both (>1500, peak 47.7°)",   "#2ca02c", 2.1),
    ]
    for col, lab, c, lw in arm_styles:
        ax.plot(edges, t128[col].values, color=c, lw=lw, label=lab + " [128k]")
        ax.plot(edges, t96[col].values, color=c, lw=1.1, ls="--", alpha=0.75)

    ax.annotate("X−F = +39 segs\n(+604.4 yr)", xy=(1423, -209.2), xytext=(1430, -900),
                fontsize=7.6, bbox=dict(boxstyle="round,pad=0.25", fc="#fff6ec", ec="#ff7f0e", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#ff7f0e", lw=1.0))
    ax.annotate("Y−F > +116 segs\nD−X > +77 segs\n(both censored >1500)", xy=(1465, 20), xytext=(1308, -1620),
                fontsize=7.5, bbox=dict(boxstyle="round,pad=0.25", fc="#f2f8ff", ec="#1f77b4", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9, connectionstyle="arc3,rad=-0.16"))
    ax.set_title("(a) 2×2 Outer-Angle Evolution (1300–1500; dashed=96k)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-3300, 220)
    ax.grid(True, alpha=0.24)
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.0)

    # Panel (b): Bounded-arm & crossing-window zoom [-260, +115]
    ax = axes[1]
    ax.axhline(180.0, color="crimson", ls="--", lw=1.0, alpha=0.7)
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, alpha=0.85, label="$-180^\\circ$ threshold")
    ax.axvline(1384, color="#d62728", ls=":", lw=1.0, alpha=0.8)
    ax.axvline(1423, color="#ff7f0e", ls=":", lw=1.0, alpha=0.8)

    ax.plot(edges, t128["theta_F_deg"].values, color="#d62728", lw=1.9, alpha=0.85, label="full (1384)")
    ax.plot(edges, t128["theta_X_deg"].values, color="#ff7f0e", lw=1.9, alpha=0.9, label="drop10 (1423)")
    ax.plot(edges, t128["theta_Y_deg"].values, color="#1f77b4", lw=2.0, label="drop11 (peak 77.0°)")
    ax.plot(edges, t128["theta_D_deg"].values, color="#2ca02c", lw=2.0, label="both (peak 47.7°)")

    ax.text(1364.5, -245, "1384", fontsize=7.8, color="#d62728")
    ax.text(1403.5, -245, "1423", fontsize=7.8, color="#ff7f0e")
    ax.set_title("(b) Bounded-Arm & Crossing-Window Zoom (128k)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-260, 115)
    ax.grid(True, alpha=0.24)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94)

    # Panel (c): Pre-earliest-crossing contrasts & interaction trajectory I_theta (1300..1384)
    ax = axes[2]
    pre = t128[t128["edge"] <= 1384]
    ep = pre["edge"].values
    ax.axhline(0.0, color="0.4", ls="-", lw=0.8)
    ax.axvline(1384, color="#d62728", ls=":", lw=1.0)
    ax.plot(ep, pre["X_minus_F_deg"].values, color="#ff7f0e", lw=1.8, label=r"$\theta_X - \theta_F$ (drop10 − full)")
    ax.plot(ep, pre["Y_minus_F_deg"].values, color="#1f77b4", lw=1.8, label=r"$\theta_Y - \theta_F$ (drop11 − full)")
    ax.plot(ep, pre["D_minus_F_deg"].values, color="#2ca02c", lw=1.8, ls="--", label=r"$\theta_D - \theta_F$ (both − full)")
    ax.plot(ep, pre["I_theta_deg"].values,   color="#9467bd", lw=2.3, label=r"$I_\theta = \theta_D - \theta_X - \theta_Y + \theta_F$")

    ax.annotate("Edge 1383 (pre-cross):\n$I_\\theta = -198.4^\\circ$",
                xy=(1383, pre.loc[pre["edge"] == 1383, "I_theta_deg"].iloc[0]),
                xytext=(1335, -240),
                fontsize=7.6, bbox=dict(boxstyle="round,pad=0.25", fc="#f8f2ff", ec="#9467bd", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#9467bd", lw=1.0))
    ax.set_title("(c) Pre-Earliest-Crossing Contrasts & $I_\\theta$ (1300–1384)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel("Angle contrast / interaction (deg)")
    ax.set_xlim(1300, 1385)
    ax.set_ylim(-285, 305)
    ax.grid(True, alpha=0.24)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.2)

    out2 = FIG_DIR / "fig2_s14_partB_factorial.png"
    fig.savefig(out2, dpi=220)
    plt.close(fig)
    print(f"[plot_s14_b] Saved {out2}")

    # =========================================================================
    # Figure 3: Eccentricity, Harmonic Envelopes (10:2 vs 11:2), and 96k-vs-128k Convergence
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.9), constrained_layout=True)
    h128 = hm[hm["n_steps_seg"] == 128000]
    arm_cols = [("full", "#d62728"), ("drop10", "#ff7f0e"), ("drop11", "#1f77b4"), ("both", "#2ca02c")]

    # Panel (a): Eccentricity e_p(s) across all 4 arms (128k)
    ax = axes[0]
    ax.axvline(1384, color="#d62728", ls=":", lw=0.9, alpha=0.75)
    ax.axvline(1423, color="#ff7f0e", ls=":", lw=0.9, alpha=0.75)
    for arm, col in arm_cols:
        sub = h128[h128["arm"] == arm].sort_values("edge")
        pk = sub["e_p"].max()
        ax.plot(sub["edge"].values, sub["e_p"].values, color=col, lw=1.8, label=f"{arm} (max {pk:.3f})")
    ax.set_title("(a) Planet Eccentricity $e_p$ (1300–1500, 128k)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel("Eccentricity $e_p$")
    ax.set_xlim(1300, 1500)
    ax.set_ylim(0.08, 0.38)
    ax.grid(True, alpha=0.24)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)

    # Panel (b): Harmonic envelope strengths |H_10,env| and |H_11,env| (128k, log scale)
    ax = axes[1]
    ax.axvline(1384, color="#d62728", ls=":", lw=0.9, alpha=0.75)
    ax.axvline(1423, color="#ff7f0e", ls=":", lw=0.9, alpha=0.75)
    s_full = h128[h128["arm"] == "full"].sort_values("edge")
    s_d11 = h128[h128["arm"] == "drop11"].sort_values("edge")
    s_both = h128[h128["arm"] == "both"].sort_values("edge")
    ax.plot(s_full["edge"], s_full["env_10_AU2yr2"], color="#d62728", lw=1.7, label="full: 10:2 env (active)")
    ax.plot(s_full["edge"], s_full["env_11_AU2yr2"], color="#d62728", lw=1.4, ls="--", label="full: 11:2 env (active)")
    ax.plot(s_d11["edge"],  s_d11["env_10_AU2yr2"],  color="#1f77b4", lw=1.9, label="drop11: 10:2 env (active)")
    ax.plot(s_d11["edge"],  s_d11["env_11_AU2yr2"],  color="#1f77b4", lw=1.3, ls=":", label="drop11: 11:2 formal (deleted)")
    ax.plot(s_both["edge"], s_both["env_10_AU2yr2"], color="#2ca02c", lw=1.4, ls="-.", label="both: 10:2 formal (deleted)")

    ax.set_yscale("log")
    ax.set_xlim(1300, 1500)
    ax.set_ylim(1e-6, 3e-1)
    ax.set_title(r"(b) $L=20$ Harmonic Envelopes $|H_{k,\mathrm{env}}|$ (128k)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Envelope strength (AU$^2$/yr$^2$)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.0)

    # Panel (c): Internal grid convergence |theta(128k) - theta(96k)| per arm
    ax = axes[2]
    ax.axvline(1384, color="#d62728", ls=":", lw=0.9, alpha=0.75)
    ax.axvline(1423, color="#ff7f0e", ls=":", lw=0.9, alpha=0.75)
    for (col_name, arm_label, col) in (
        ("theta_F_deg", "full (max 287°)",   "#d62728"),
        ("theta_X_deg", "drop10 (max 610°)", "#ff7f0e"),
        ("theta_Y_deg", "drop11 (max 0.61°)", "#1f77b4"),
        ("theta_D_deg", "both (max 0.021°)", "#2ca02c"),
    ):
        diff = np.abs(t128[col_name].values - t96[col_name].values)
        diff_p = np.where(diff > 0, diff, np.nan)
        ax.plot(edges, diff_p, color=col, lw=1.9, label=arm_label)
    ax.axhline(1.0, color="0.5", ls="--", lw=0.9)
    ax.text(1304, 1.4, "1°", fontsize=7.8, color="0.35")
    ax.set_yscale("log")
    ax.set_xlim(1300, 1500)
    ax.set_ylim(1e-13, 2e3)
    ax.set_title(r"(c) Internal Grid Convergence $|\Delta\theta(128\mathrm{k}-96\mathrm{k})|$")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"$|\theta_{128\mathrm{k}} - \theta_{96\mathrm{k}}|$ (deg)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)

    out3 = FIG_DIR / "fig3_s14_partB_harmonics_grid.png"
    fig.savefig(out3, dpi=220)
    plt.close(fig)
    print(f"[plot_s14_b] Saved {out3}")


if __name__ == "__main__":
    main()
