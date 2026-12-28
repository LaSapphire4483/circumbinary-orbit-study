#!/usr/bin/env python3
"""Generate Stage 15 Part B Figures:
  - figures/fig2_s15_partB1_returns.png
  - figures/fig3_s15_partB2_extended.png
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE15_DIR = REPO_ROOT / "round-05" / "stage-15" / "neon"
DATA_DIR = STAGE15_DIR / "data"
FIG_DIR = STAGE15_DIR / "figures"


def make_fig2_b1() -> None:
    tr = pd.read_csv(DATA_DIR / "b1_traces_2k.csv")
    cad = pd.read_csv(DATA_DIR / "b1_cadence_convergence.csv")
    spec = pd.read_csv(DATA_DIR / "b1_spectrum_summary.csv")

    plt.rcParams.update({
        "font.size": 9.2, "axes.titlesize": 10.2, "axes.labelsize": 9.2,
        "legend.fontsize": 7.6, "xtick.labelsize": 8.4, "ytick.labelsize": 8.4,
    })
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 9.4), constrained_layout=True)

    # Panel (a): F (full, 128k) raw vs 1 P0 & 5 P0 boxcar
    ax = axes[0, 0]
    tf = tr[(tr["arm"] == "full") & (tr["seg_pos"] >= 1382.9) & (tr["seg_pos"] <= 1383.75)]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, label="$-180^\\circ$ threshold")
    ax.plot(tf["seg_pos"], tf["theta_can_deg"], color="#6baed6", lw=0.75, alpha=0.85,
            label="Raw 32k/seg (plotted @2k): 91 returns, max inside 0.99 $P_0$")
    ax.plot(tf["seg_pos"], tf["theta_1P0_deg"], color="#ff7f0e", lw=1.6,
            label="Centered 1 $P_0$ boxcar (339 pts): 5 returns (margin $\\leq 0.82^\\circ$)")
    ax.plot(tf["seg_pos"], tf["theta_5P0_deg"], color="#08306b", lw=2.1,
            label="Centered 5 $P_0$ boxcar (1697 pts): 2 grazes (margin $\\leq 0.27^\\circ$)")
    ax.set_title("(a) B1 Full Gravity F (128k, Canonical): Fast Oscillation vs Boxcar Mean")
    ax.set_xlabel("Segment coordinate ($H = 15.497$ yr)")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1382.9, 1383.75)
    ax.set_ylim(-235, -135)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    # Panel (b): X (drop10, 128k) raw vs 1 P0 & 5 P0 boxcar
    ax = axes[0, 1]
    tx = tr[(tr["arm"] == "drop10") & (tr["seg_pos"] >= 1422.3) & (tr["seg_pos"] <= 1423.25)]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, label="$-180^\\circ$ threshold")
    ax.plot(tx["seg_pos"], tx["theta_can_deg"], color="#74c476", lw=0.75, alpha=0.85,
            label="Raw 32k/seg (plotted @2k): 102 returns, max inside 0.98 $P_0$")
    ax.plot(tx["seg_pos"], tx["theta_1P0_deg"], color="#ff7f0e", lw=1.6,
            label="Centered 1 $P_0$ boxcar (339 pts): 0 returns (monotonic)")
    ax.plot(tx["seg_pos"], tx["theta_5P0_deg"], color="#00441b", lw=2.1,
            label="Centered 5 $P_0$ boxcar (1697 pts): 0 returns (monotonic)")
    ax.set_title("(b) B1 Drop10 X (128k, Canonical): Fast Oscillation vs Boxcar Mean")
    ax.set_xlabel("Segment coordinate ($H = 15.497$ yr)")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1422.3, 1423.25)
    ax.set_ylim(-240, -135)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    # Panel (c): Cadence convergence across 64 -> 32,000/seg (count + longest inside in P0)
    ax = axes[1, 0]
    rates = [64, 2000, 8000, 16000, 32000]
    x = np.arange(len(rates))
    c_f = cad[(cad["arm"] == "full") & (cad["n_steps_seg"] == 128000) & (cad["channel"] == "canonical")].set_index("rate").loc[rates]
    c_x = cad[(cad["arm"] == "drop10") & (cad["n_steps_seg"] == 128000) & (cad["channel"] == "canonical")].set_index("rate").loc[rates]
    w = 0.34
    b1 = ax.bar(x - w / 2, c_f["n_returns"].values, width=w, color="#1f77b4", alpha=0.85, label="F (full) return count")
    b2 = ax.bar(x + w / 2, c_x["n_returns"].values, width=w, color="#2ca02c", alpha=0.85, label="X (drop10) return count")
    for bars in (b1, b2):
        for bar in bars:
            v = int(bar.get_height())
            ax.text(bar.get_x() + bar.get_width() / 2.0, v + 1.8, f"{v}", ha="center", va="bottom", fontsize=7.6)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r:,}" for r in rates])
    ax.set_xlabel("Sampling cadence (samples / segment)")
    ax.set_ylabel("Raw return count (128k canonical)", color="#1f3b5c")
    ax.set_ylim(0, 125)
    ax.grid(True, axis="y", alpha=0.25)

    ax2 = ax.twinx()
    ax2.plot(x, c_f["longest_inside_P0"].values, color="#d62728", marker="o", lw=1.8, ls="-", label="F longest inside ($P_0$)")
    ax2.plot(x, c_x["longest_inside_P0"].values, color="#9467bd", marker="s", lw=1.6, ls="--", label="X longest inside ($P_0$)")
    ax2.axhline(1.0, color="0.4", ls=":", lw=1.1, label="1.0 $P_0$ diagnostic line")
    ax2.set_ylabel("Longest continuous inside duration ($P_0$)", color="#8b1e24")
    ax2.set_ylim(0, 3.55)
    ax.set_title("(c) Cadence Convergence: 64/seg Aliasing vs Resolved <1 $P_0$ Duration")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", ncol=2, frameon=True, framealpha=0.94, fontsize=7.2)

    # Panel (d): Dominant residual oscillation periods (Hann FFT of raw_32k - boxcar_5P0)
    ax = axes[1, 1]
    sf = spec[(spec["arm"] == "full") & (spec["n_steps_seg"] == 128000) & (spec["channel"] == "canonical")].sort_values("rank")
    sx = spec[(spec["arm"] == "drop10") & (spec["n_steps_seg"] == 128000) & (spec["channel"] == "canonical")].sort_values("rank")
    rx = np.arange(3)
    lbls = [
        f"Rank 1: $P \\approx 60.9$ d\n(1.014 $P_0$, planet orbit)",
        f"Rank 2: $P \\approx 8.70$ d\n(0.145 $P_0$, $2\\lambda_b$ upper)",
        f"Rank 3: $P \\approx 10.15$ d\n(0.169 $P_0$, $2\\lambda_b$ lower)",
    ]
    bf = ax.bar(rx - w / 2, sf["hann_amp_deg"].values, width=w, color="#1f77b4", alpha=0.88, label="F (full, 128k canonical)")
    bx = ax.bar(rx + w / 2, sx["hann_amp_deg"].values, width=w, color="#2ca02c", alpha=0.88, label="X (drop10, 128k canonical)")
    for bars in (bf, bx):
        for bar in bars:
            v = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2.0, v + 0.18, f"{v:.2f}°", ha="center", va="bottom", fontsize=7.6)
    ax.set_xticks(rx)
    ax.set_xticklabels(lbls)
    ax.set_ylim(0, 12.6)
    ax.set_ylabel("Hann-windowed FFT amplitude (deg)")
    ax.set_title(r"(d) Residual Spectrum ($\theta_{\mathrm{32k}} - \theta_{\mathrm{5P_0}}$): Driving Fast Frequencies")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)
    ax.text(
        0.52, 0.56,
        "Residual RMS: F 9.33°, X 9.22°\n"
        "Max |residual|: F 20.35°, X 21.41°\n"
        "Mean drift: F -3.37°/yr, X -3.33°/yr\n"
        "$f_2 - f_3 = 6.000$ cyc/yr $= f_1$\n"
        "Smooth elements (no jump):\n"
        "  F: $e \\in [0.192, 0.327]$, $a \\in [0.298, 0.334]$ AU\n"
        "  X: $e \\in [0.206, 0.339]$, $a \\in [0.297, 0.336]$ AU",
        transform=ax.transAxes, fontsize=7.6, va="center",
        bbox=dict(boxstyle="round,pad=0.35", fc="#f8f9fa", ec="0.65", lw=0.8),
    )

    out_png = FIG_DIR / "fig2_s15_partB1_returns.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s15_b] Saved {out_png}")


def make_fig3_b2() -> None:
    tr = pd.read_csv(DATA_DIR / "b2_trajectories.csv")

    plt.rcParams.update({
        "font.size": 9.2, "axes.titlesize": 10.2, "axes.labelsize": 9.2,
        "legend.fontsize": 7.8, "xtick.labelsize": 8.4, "ytick.labelsize": 8.4,
    })
    fig, axes = plt.subplots(3, 1, figsize=(14.6, 10.2), sharex=True, constrained_layout=True)

    e = tr["edge"].values

    # Panel (a): Outer-angle evolution 1300..1900 for Y and D (96k and 128k)
    ax = axes[0]
    ax.axhline(180.0, color="crimson", ls="--", lw=1.1, label="$\\pm 180^\\circ$ crossing threshold")
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.1)
    ax.axvline(1500, color="0.35", ls=":", lw=1.3, label="Segment 1500 (start of model-extrapolated extension)")
    ax.axvline(1384, color="#7f7f7f", ls="-.", lw=1.0, alpha=0.75)
    ax.axvline(1423, color="#bcbd22", ls="-.", lw=1.0, alpha=0.85)
    ax.text(1384, 152, "F=1384", rotation=90, va="top", ha="right", fontsize=7.6, color="#555555")
    ax.text(1423, 152, "X=1423", rotation=90, va="top", ha="left", fontsize=7.6, color="#7a7a14")
    ax.plot(e, tr["Y_128k_deg"], color="#1f77b4", lw=1.5, label="Y (drop11, 128k): uncrossed, peak 77.00° (@1343), 1500–1900 peak 59.79° (256/seg)")
    ax.plot(e, tr["Y_96k_deg"], color="#6baed6", lw=1.0, ls="--", alpha=0.88, label="Y (drop11, 96k): uncrossed, dephases inside $\\pm 60^\\circ$ well after ~1507")
    ax.plot(e, tr["D_128k_deg"], color="#2ca02c", lw=1.5, label="D (both, 128k): uncrossed, peak 47.67° (@1431), 1500–1900 peak 45.86° (256/seg)")
    ax.plot(e, tr["D_96k_deg"], color="#98df8a", lw=1.0, ls="--", alpha=0.88, label="D (both, 96k): tightly phase-locked with 128k ($\\max\\Delta \\leq 1.93^\\circ$)")
    ax.set_ylim(-205, 205)
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_title("(a) B2 Extended Outer-Angle Evolution (Segments 1300–1900; 20,146–29,444 yr): Both Y and D Remain Uncrossed")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.94, fontsize=7.3)

    # Panel (b): Eccentricity evolution 1300..1900 with common-check (0.44) & internal-guard (0.50) lines
    ax = axes[1]
    ax.axvline(1500, color="0.35", ls=":", lw=1.3)
    ax.axhline(0.44, color="#d62728", ls="--", lw=1.2, label="Stage 15 common check $e = 0.44$ (0 violations)")
    ax.axhline(0.50, color="0.2", ls="-.", lw=1.0, label="Neon internal RK-stage guard $e = 0.50$ (0 hits)")
    ax.plot(e, tr["Y_128k_e"], color="#1f77b4", lw=1.4, label="Y (drop11, 128k): $e_{\\max}$ = 0.355 (edges) / 0.369 (256/seg)")
    ax.plot(e, tr["D_128k_e"], color="#2ca02c", lw=1.4, label="D (both, 128k): $e_{\\max}$ = 0.295 (edges) / 0.307 (256/seg)")
    ax.set_ylim(0.05, 0.54)
    ax.set_ylabel("Osculating eccentricity $e_p$")
    ax.set_title("(b) Eccentricity Boundedness Across 1300–1900: Zero Common-Check Violations and Zero Guards")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.94)

    # Panel (c): Log-scale cross-grid divergence |theta_128k - theta_96k|
    ax = axes[2]
    ax.axvline(1500, color="0.35", ls=":", lw=1.3)
    ax.axhline(5.0, color="#ff7f0e", ls="--", lw=1.1, label="Preregistered P-B2b benchmark (5°)")
    ax.axhline(10.0, color="crimson", ls=":", lw=1.1, label="Preregistered P-B2b falsifier (10°)")
    y_diff = np.maximum(tr["Y_grid_diff_deg"].values, 1e-8)
    d_diff = np.maximum(tr["D_grid_diff_deg"].values, 1e-8)
    ax.semilogy(e, y_diff, color="#1f77b4", lw=1.5, label="Y (drop11): crosses 1° @1507, 5° @1533, 10° @1549, max 58.85° @1899")
    ax.semilogy(e, d_diff, color="#2ca02c", lw=1.5, label="D (both): stays $\\leq 1.93^\\circ$ (max @1873; 0.081° @1900)")
    ax.set_xlim(1300, 1900)
    ax.set_ylim(1e-6, 150)
    ax.set_xlabel("Segment index (Segment 1900 $\\approx$ 29,444.01 yr; contraction >1500 is model extrapolation)")
    ax.set_ylabel(r"$|\theta_{128\mathrm{k}} - \theta_{96\mathrm{k}}|$ (deg)")
    ax.set_title("(c) Cross-Grid Step Sensitivity: Intra-Island Phase Dephasing in Y (10:2 Active) vs Coherence in D (Both Removed)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.94)

    out_png = FIG_DIR / "fig3_s15_partB2_extended.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s15_b] Saved {out_png}")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig2_b1()
    make_fig3_b2()


if __name__ == "__main__":
    main()
