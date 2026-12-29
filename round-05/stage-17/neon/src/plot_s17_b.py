#!/usr/bin/env python3
"""Generate Figures 2 & 3 for Stage 17 Part B1 (State Exchange) & Part B2 (4-Axis Response)."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S17_NEON = Path(__file__).resolve().parents[1]
DATA_DIR = S17_NEON / "data"
FIG_DIR = S17_NEON / "figures"


def plot_b1() -> None:
    df_t = pd.read_csv(DATA_DIR / "b1_edge_trajectories.csv")
    df_c = pd.read_csv(DATA_DIR / "b1_contrasts.csv")
    df_f = pd.read_csv(DATA_DIR / "b1_factorial_2x2.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.6), dpi=200)
    fig.suptitle(
        "Stage 17 Part B1 (Neon RK8): Controlled State Exchange at Edges 1720 & 1800 (Arm Y)",
        fontsize=12.4, fontweight="bold", y=0.985,
    )

    # Panel (a): C128 trajectories from 1720 & 1800 (C vs N source, 96k vs 128k)
    ax = axes[0, 0]
    sub = df_t[(df_t["seed"] == "C128") & (df_t["start_seg"] == 1720)]
    for src, col, lbl_s in [("C", "#c0392b", "C-source (1720)"), ("N", "#2980b9", "N-source (1720)")]:
        for n, ls, lw in [(128000, "-", 1.8), (96000, "--", 1.1)]:
            s = sub[(sub["source"] == src) & (sub["steps_per_seg"] == n)].sort_values("edge")
            ax.plot(s["edge"], s["theta_can_deg"], color=col, ls=ls, lw=lw, label=f"{lbl_s}, {n//1000}k")
    sub18 = df_t[(df_t["seed"] == "C128") & (df_t["start_seg"] == 1800) & (df_t["steps_per_seg"] == 128000)]
    for src, col in [("C", "#e67e22"), ("N", "#16a085")]:
        s = sub18[sub18["source"] == src].sort_values("edge")
        ax.plot(s["edge"], s["theta_can_deg"], color=col, ls=":", lw=1.6, label=f"{src}-source (1800, 128k)")
    ax.axvline(1800, color="#666", ls=":", lw=0.9)
    ax.axvline(1884, color="#333", ls="--", lw=0.9, alpha=0.7)
    ax.annotate("Edge 1884: 36.68° gap", xy=(1884, 14.3), xytext=(1812, 56),
                arrowprops=dict(arrowstyle="->", color="#333", lw=1.0), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#bbb", alpha=0.95))
    ax.set_xlim(1720, 1900)
    ax.set_ylim(-64, 67)
    ax.set_xlabel("Segment Edge")
    ax.set_ylabel(r"Unwrapped Canonical Angle $\Delta\theta_{\mathrm{can}}$ (deg)")
    ax.set_title("(a) C128 Trajectories: Inherited C vs N Branch Split")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", ncol=2, fontsize=7.5, frameon=True, framealpha=0.93)

    # Panel (b): Pointwise |Delta theta_can| for C vs N source swap vs 128k-96k step count (1720 start)
    ax = axes[0, 1]
    for seed, col_src, col_st in [("C128", "#c0392b", "#e67e22"), ("N96", "#2980b9", "#16a085")]:
        s17 = df_t[(df_t["seed"] == seed) & (df_t["start_seg"] == 1720)]
        c128 = s17[(s17["source"] == "C") & (s17["steps_per_seg"] == 128000)].sort_values("edge")
        n128 = s17[(s17["source"] == "N") & (s17["steps_per_seg"] == 128000)].sort_values("edge")
        c96 = s17[(s17["source"] == "C") & (s17["steps_per_seg"] == 96000)].sort_values("edge")
        edges = c128["edge"].to_numpy()
        g_src = np.maximum(np.abs(c128["theta_can_deg"].to_numpy() - n128["theta_can_deg"].to_numpy()), 1e-13)
        g_stp = np.maximum(np.abs(c128["theta_can_deg"].to_numpy() - c96["theta_can_deg"].to_numpy()), 1e-13)
        ax.semilogy(edges, g_src, color=col_src, lw=1.8, label=f"{seed}: Source swap |C - N| (128k)")
        ax.semilogy(edges, g_stp, color=col_st, lw=1.3, ls="--", label=f"{seed}: Step count |128k - 96k| (C)")
    for thr in (1.0, 10.0, 30.0):
        ax.axhline(thr, color="#777", ls=":", lw=0.8, alpha=0.7)
    ax.set_xlim(1720, 1900)
    ax.set_ylim(1e-12, 100.0)
    ax.set_xlabel("Segment Edge")
    ax.set_ylabel(r"Pointwise $|\Delta\theta_{\mathrm{can}}|$ (deg)")
    ax.set_title("(b) Source Swap vs Step-Count Effect (1720 -> 1900)")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.9)

    # Panel (c): Multi-observable peak comparison for C vs N source swap (1720-1900, 128k)
    ax = axes[1, 0]
    rc = df_c[(df_c["contrast_type"] == "handoff_source_C_minus_N") & (df_c["start_seg"] == 1720) &
              (df_c["fixed_factor"] == "grid_128000") & (df_c["window"] == "1720-1900")]
    r_c128 = rc[rc["seed"] == "C128"].iloc[0]
    r_n96 = rc[rc["seed"] == "N96"].iloc[0]
    obs_cols = ["peak_abs_dth_can_deg", "peak_abs_dlam_p_deg", "peak_d4_norm", "peak_de_vec", "peak_abs_da_au"]
    obs_lbls = [r"$|\Delta\theta_{\mathrm{can}}|$ (deg)", r"$|\Delta\lambda_p|$ (deg)",
                r"$\max d_{4\mathrm{D}}$", r"$\|\Delta\mathbf{e}\|$", r"$|\Delta a_p|$ (AU)"]
    x = np.arange(len(obs_cols))
    w = 0.35
    v_c = [r_c128[k] for k in obs_cols]
    v_n = [r_n96[k] for k in obs_cols]
    ax.bar(x - w / 2, v_c, w, color="#c0392b", label="C128 (C vs N, 1720-1900)")
    ax.bar(x + w / 2, v_n, w, color="#2980b9", label="N96 (C vs N, 1720-1900)")
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 200.0)
    ax.set_xticks(x)
    ax.set_xticklabels(obs_lbls, fontsize=8.3)
    ax.set_ylabel("Peak Difference (log scale)")
    ax.set_title("(c) Multi-Observable Peaks: Phase vs Orbital Shape")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel (d): Fixed-solver 2x2 factorial summary (1720-1900 & 1800-1900)
    ax = axes[1, 1]
    f_sub = df_f[df_f["window"].isin(["1720-1900", "1800-1900"])]
    cases = [("C128", 1720, "1720-1900"), ("C128", 1800, "1800-1900"),
             ("N96", 1720, "1720-1900"), ("N96", 1800, "1800-1900")]
    lbls = ["C128\n1720", "C128\n1800", "N96\n1720", "N96\n1800"]
    xf = np.arange(len(cases))
    wf = 0.24
    src_v = [f_sub[(f_sub["seed"] == s) & (f_sub["start_seg"] == st) & (f_sub["window"] == wn)]["peak_src_bd_deg"].iloc[0] for s, st, wn in cases]
    stp_v = [f_sub[(f_sub["seed"] == s) & (f_sub["start_seg"] == st) & (f_sub["window"] == wn)]["peak_step_ab_deg"].iloc[0] for s, st, wn in cases]
    int_v = [f_sub[(f_sub["seed"] == s) & (f_sub["start_seg"] == st) & (f_sub["window"] == wn)]["peak_I_deg"].iloc[0] for s, st, wn in cases]
    ax.bar(xf - wf, src_v, wf, color="#2c3e50", label="Source effect |b-d|")
    ax.bar(xf, stp_v, wf, color="#e67e22", label="Step effect |a-b|")
    ax.bar(xf + wf, int_v, wf, color="#8e44ad", label="Interaction |I|")
    ax.set_yscale("log")
    ax.set_ylim(1e-7, 200.0)
    ax.set_xticks(xf)
    ax.set_xticklabels(lbls)
    ax.set_ylabel("Peak Canonical Gap (deg, log scale)")
    ax.set_title("(d) Fixed-Solver 2x2 Factorial (Source x Step Count)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = FIG_DIR / "fig2_s17_partB1_exchange.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def plot_b2() -> None:
    df_e = pd.read_csv(DATA_DIR / "b2_response_all_edges.csv")
    df_k = pd.read_csv(DATA_DIR / "b2_kepler_control_edges.csv")
    df_svd = pd.read_csv(DATA_DIR / "b2_svd_diagnostic.csv")
    df_eg = pd.read_csv(DATA_DIR / "b2_early_gates_edges.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.6), dpi=200)
    fig.suptitle(
        "Stage 17 Part B2 (Neon RK8): Local 4x4 Response M(t), S vs A Decomposition & Kepler Shear Control",
        fontsize=12.2, fontweight="bold", y=0.985,
    )

    # Panel (a): Isotropic RMS gain S(t) on 1720..1740 (Full Y vs Pure Kepler)
    ax = axes[0, 0]
    for seed, col, lbl in [("C128", "#c0392b", "C128 full Y (128k, 1e-8)"),
                           ("N96", "#2980b9", "N96 full Y (128k, 1e-8)")]:
        s = df_e[(df_e["seed"] == seed) & (df_e["source"] == "C") &
                 (df_e["steps_per_seg"] == 128000) & np.isclose(df_e["epsilon"], 1e-8)].sort_values("edge")
        ax.plot(s["edge"], s["S_rms_gain"] / 1e3, color=col, lw=2.0, label=lbl)
    for seed, col, lbl in [("C128", "#e67e22", "C128 pure Kepler"),
                           ("N96", "#16a085", "N96 pure Kepler")]:
        sk = df_k[(df_k["seed"] == seed) & (df_k["source"] == "C") & np.isclose(df_k["epsilon"], 1e-8)].sort_values("edge")
        ax.plot(sk["edge"], sk["S_kepler"] / 1e3, color=col, lw=1.4, ls="--", label=lbl)
    ax.text(1720.6, 37.5, "At edge 1740 (full Y):\nS(N96) = 36.95k\nS(C128) = 15.48k\nRatio = 0.419 (reversed!)",
            fontsize=7.8, bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#bbb", alpha=0.95))
    ax.set_xlim(1720, 1740.5)
    ax.set_ylim(-2, 70)
    ax.set_xlabel("Segment Edge (1720 -> 1740)")
    ax.set_ylabel(r"Isotropic RMS Gain $S = \|M\|_F / 2$ ($\times 10^3$)")
    ax.set_title("(a) Isotropic Sensitivity S(t): N96 Exceeds C128 by 2.39x")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.93)

    # Panel (b): Directional gain G(t) vs actual B1 |Delta(t)|/|delta(1720)| (1e-8 vs 1e-7)
    ax = axes[0, 1]
    for seed, col8, col7 in [("C128", "#c0392b", "#f39c12"), ("N96", "#2980b9", "#8e44ad")]:
        s8 = df_e[(df_e["seed"] == seed) & (df_e["source"] == "C") &
                  (df_e["steps_per_seg"] == 128000) & np.isclose(df_e["epsilon"], 1e-8)].sort_values("edge")
        s7 = df_e[(df_e["seed"] == seed) & (df_e["source"] == "C") &
                  (df_e["steps_per_seg"] == 128000) & np.isclose(df_e["epsilon"], 1e-7)].sort_values("edge")
        d0 = s8["Delta_norm"].iloc[0]
        ax.semilogy(s8["edge"], s8["G_dir_gain"], color=col8, lw=1.9, label=f"{seed} linear G (1e-8)")
        ax.semilogy(s7["edge"], s7["G_dir_gain"], color=col7, lw=1.3, ls="--", label=f"{seed} linear G (1e-7)")
        ax.semilogy(s8["edge"], s8["Delta_norm"] / d0, color=col8, lw=0.0, marker="o", ms=3.4, mfc="none",
                    label=f"{seed} actual B1 ||Δ||/||δ||")
    ax.axvspan(1720, 1726, color="#d4efdf", alpha=0.45, label="All 4 cells pass gates (1721-1726)")
    ax.set_xlim(1720, 1740.5)
    ax.set_ylim(3e-3, 50.0)
    ax.set_xlabel("Segment Edge (1720 -> 1740)")
    ax.set_ylabel(r"Directional Gain $G = \|Mv\|$ & Actual $\|\Delta\|/\|\delta\|$")
    ax.set_title("(b) Directional Gain G(t) & N96 Cubic-Truncation Split at 1e-7")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="lower right", ncol=2, fontsize=6.9, frameon=True, framealpha=0.92)

    # Panel (c): SVD projection & mode contributions at 1740 (128k, source C)
    ax = axes[1, 0]
    sv128 = df_svd[(df_svd["source"] == "C") & (df_svd["steps_per_seg"] == 128000)]
    modes = [1, 2, 3, 4]
    xm = np.arange(4)
    w = 0.2
    specs = [
        ("C128", 1e-8, "#c0392b", "C128 (1e-8)"),
        ("C128", 1e-7, "#e67e22", "C128 (1e-7)"),
        ("N96", 1e-8, "#2980b9", "N96 (1e-8)"),
        ("N96", 1e-7, "#8e44ad", "N96 (1e-7)"),
    ]
    for idx, (seed, eps, col, lbl) in enumerate(specs):
        row = sv128[(sv128["seed"] == seed) & np.isclose(sv128["epsilon"], eps)].iloc[0]
        vals = [row[f"contrib_{m}"] for m in modes]
        ax.bar(xm + (idx - 1.5) * w, vals, w, color=col, label=lbl)
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 60.0)
    ax.set_xticks(xm)
    ax.set_xticklabels([r"Mode 1 ($\sigma_1$)", r"Mode 2 ($\sigma_2$)", r"Mode 3 ($\sigma_3$)", r"Mode 4 ($\sigma_4$)"])
    ax.set_ylabel(r"SVD Mode Contribution $\sigma_i |v_i^T v|$ at 1740")
    ax.set_title("(c) SVD Mechanism: Rank-1 Projection & O(ε²) Mode-4 Bias")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.9)

    # Panel (d): C128 / N96 ratios for S and A across 1721..1740
    ax = axes[1, 1]
    sc = df_eg[(df_eg["seed"] == "C128") & (df_eg["source"] == "C")].sort_values("edge")
    sn = df_eg[(df_eg["seed"] == "N96") & (df_eg["source"] == "C")].sort_values("edge")
    edges = sc["edge"].to_numpy()
    s_rat = sc["S_1e8_128k"].to_numpy() / sn["S_1e8_128k"].to_numpy()
    a_rat8 = (sc["G_1e8_128k"].to_numpy() / sc["S_1e8_128k"].to_numpy()) / (sn["G_1e8_128k"].to_numpy() / sn["S_1e8_128k"].to_numpy())
    g_rat8 = sc["G_1e8_128k"].to_numpy() / sn["G_1e8_128k"].to_numpy()
    ax.semilogy(edges, a_rat8, color="#8e44ad", lw=2.0, marker="s", ms=3.5, label=r"$A(\mathrm{C128})/A(\mathrm{N96})$ (1e-8)")
    ax.semilogy(edges, g_rat8, color="#c0392b", lw=1.7, marker="o", ms=3.2, label=r"$G(\mathrm{C128})/G(\mathrm{N96})$ (1e-8)")
    ax.semilogy(edges, s_rat, color="#2980b9", lw=2.0, marker="^", ms=3.8, label=r"$S(\mathrm{C128})/S(\mathrm{N96})$ (passes all gates)")
    ax.axhline(2.0, color="#333", ls="--", lw=1.0, label="Frozen 2x effect threshold")
    ax.axhline(0.5, color="#333", ls=":", lw=1.0, label="0.5x (2x reversed)")
    ax.axvspan(1721, 1726, color="#d4efdf", alpha=0.45, label="All gates pass (1721-1726)")
    ax.axvspan(1727, 1740, color="#fadbd8", alpha=0.25, label="N96 G/A 2-size unresolved")
    ax.set_xlim(1720.5, 1740.5)
    ax.set_ylim(0.08, 1.5e4)
    ax.set_xlabel("Segment Edge (1721 -> 1740)")
    ax.set_ylabel("C128 / N96 Ratio (log scale)")
    ax.set_title("(d) S vs A Ratios Across 1721-1740 (Source C, 128k)")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="upper right", ncol=2, fontsize=6.6, frameon=True, framealpha=0.93)

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = FIG_DIR / "fig3_s17_partB2_response.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    plot_b1()
    plot_b2()


if __name__ == "__main__":
    main()
