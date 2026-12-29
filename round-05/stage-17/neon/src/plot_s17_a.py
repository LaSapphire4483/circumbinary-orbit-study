#!/usr/bin/env python3
"""Generate Figure 1: Stage 17 Part A Independent Verification Audit (A1 + A2 + A3)."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S17_NEON = Path(__file__).resolve().parents[1]
DATA_DIR = S17_NEON / "data"
FIG_DIR = S17_NEON / "figures"


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    df_e = pd.read_csv(DATA_DIR / "a1_edges_d.csv")
    df_w = pd.read_csv(DATA_DIR / "a1_window_table.csv")
    df_a2 = pd.read_csv(DATA_DIR / "a2_step_count_gaps.csv")
    df_a3 = pd.read_csv(DATA_DIR / "a3_p5_all_edges.csv")

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), dpi=200)
    fig.suptitle(
        "Stage 17 Part A (Neon Independent): Archival Rescoring & Independent RK8 P5 Audit",
        fontsize=12.5, fontweight="bold", y=0.985,
    )

    # Panel (a): A1 C128 vs N96 normalized distance d(t) on 1500..1900 (128k) with 1700-1740 highlight
    ax = axes[0, 0]
    sub128 = df_e[df_e["steps_per_seg"] == 128000]
    sub96 = df_e[df_e["steps_per_seg"] == 96000]
    ax.semilogy(sub128["edge"], sub128["d_C128"], color="#c0392b", lw=1.8, label="C128 (128k)")
    ax.semilogy(sub128["edge"], sub128["d_N96"], color="#2980b9", lw=1.8, label="N96 (128k)")
    ax.semilogy(sub96["edge"], sub96["d_C128"], color="#e67e22", lw=1.1, ls="--", alpha=0.85, label="C128 (96k)")
    ax.semilogy(sub96["edge"], sub96["d_N96"], color="#16a085", lw=1.1, ls="--", alpha=0.85, label="N96 (96k)")
    ax.axvspan(1700, 1720, color="#bdc3c7", alpha=0.28, label="1700-1720")
    ax.axvspan(1720, 1740, color="#f9e79f", alpha=0.45, label="1720-1740 (~16x)")
    ax.axvline(1720, color="#555", ls=":", lw=1.0)
    ax.axvline(1740, color="#555", ls=":", lw=1.0)
    ax.set_xlim(1500, 1900)
    ax.set_ylim(1e-11, 10)
    ax.set_xlabel("Segment Edge")
    ax.set_ylabel(r"Cross-Solver State Distance $d = \|z_C - z_N\|$")
    ax.set_title("(a) A1: Cross-Solver State Distance (Y, 1500-1900)")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.9)

    # Panel (b): A1 C128/N96 ratio across cadences & RMS vs Median in 1720-1740 (128k)
    ax = axes[0, 1]
    w128 = df_w[(df_w["steps_per_seg"] == 128000) & (df_w["region"] == "1720-1740")]
    cadences = ["edges_right20", "edges_incl21", "64_per_seg_right", "256_per_seg_right"]
    labels = ["Edges\n(right 20)", "Edges\n(incl 21)", "64/seg\n(right)", "256/seg\n(right)"]
    x = np.arange(len(cadences))
    rms_d = [w128[(w128["cadence"] == c) & (w128["stat"] == "rms")]["ratio_d"].iloc[0] for c in cadences]
    rms_r = [w128[(w128["cadence"] == c) & (w128["stat"] == "rms")]["ratio_dr"].iloc[0] for c in cadences]
    rms_p = [w128[(w128["cadence"] == c) & (w128["stat"] == "rms")]["ratio_dp"].iloc[0] for c in cadences]
    med_d = [w128[(w128["cadence"] == c) & (w128["stat"] == "median")]["ratio_d"].iloc[0] for c in cadences]
    w = 0.19
    ax.bar(x - 1.5 * w, rms_d, w, color="#c0392b", label="RMS 4D (d)")
    ax.bar(x - 0.5 * w, rms_r, w, color="#e67e22", label="RMS pos (d_r)")
    ax.bar(x + 0.5 * w, rms_p, w, color="#8e44ad", label="RMS mom (d_p)")
    ax.bar(x + 1.5 * w, med_d, w, color="#2980b9", label="Median 4D (d)")
    ax.axhline(15.846, color="#333", ls="--", lw=1.0, label="Target 256/seg RMS (15.846)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 21.0)
    ax.set_ylabel("C128 / N96 Ratio (1720-1740, 128k)")
    ax.set_title("(b) A1: 1720-1740 Ratio by Cadence, Component & Stat")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.9)

    # Panel (c): A2 Fixed-seed future-grid peak gap (Y) & P4 10-deg line
    ax = axes[1, 0]
    y_a2 = df_a2[df_a2["arm"] == "Y"]
    seeds = ["C96", "C128", "N96", "N128"]
    xc = np.arange(len(seeds))
    c_vals = [y_a2[(y_a2["solver"] == "C") & (y_a2["seed"] == s)]["peak_edge_gap_deg"].iloc[0] for s in seeds]
    n_vals = [y_a2[(y_a2["solver"] == "N") & (y_a2["seed"] == s)]["peak_edge_gap_deg"].iloc[0] for s in seeds]
    bw = 0.34
    bars_c = ax.bar(xc - bw / 2, c_vals, bw, color="#2c3e50", label="Codex DOP853 (P4: 3/4)")
    bars_n = ax.bar(xc + bw / 2, n_vals, bw, color="#1abc9c", label="Neon RK8 (retro P4: 2/4)")
    ax.axhline(10.0, color="#c0392b", ls="--", lw=1.2, label="Codex P4 threshold (10 deg)")
    for b, val in list(zip(bars_c, c_vals)) + list(zip(bars_n, n_vals)):
        txt = f"{val:.2f}°" if val >= 0.1 else f"{val:.4f}°"
        ax.text(b.get_x() + b.get_width() / 2, val + 0.7, txt, ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(xc)
    ax.set_xticklabels(seeds)
    ax.set_ylim(0, 38.0)
    ax.set_ylabel("Peak Edge Canonical Gap |128k - 96k| (deg)")
    ax.set_title("(c) A2: Y Fixed-Seed Step-Count Gap & Codex P4 Audit")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper center", frameon=True, framealpha=0.9)

    # Panel (d): A3 P5 Gain G(t) on 1500..1520 comparing L1 Codex DOP853 vs L3 Neon RK8
    ax = axes[1, 1]
    sub_c = df_a3[(df_a3["evidence_layer"] == "L1_codex_archived_rescore") & (df_a3["steps_per_seg"] == 128000) & (df_a3["power"] == 7)]
    sub_n = df_a3[(df_a3["evidence_layer"] == "L3_neon_independent_rk8_rerun") & (df_a3["steps_per_seg"] == 128000) & (df_a3["power"] == 7)]
    styles = [
        ("D", "radial_mom", "#2980b9", "D radial_mom (resolved, G=10343)"),
        ("Y", "radial_mom", "#c0392b", "Y radial_mom (resolved, G=4156)"),
        ("D", "radial_pos", "#16a085", "D radial_pos (G=110436)"),
        ("Y", "radial_pos", "#e67e22", "Y radial_pos (mid=0.148, unres.)"),
    ]
    for arm, axis, col, lbl in styles:
        dc = sub_c[(sub_c["arm"] == arm) & (sub_c["axis"] == axis)].sort_values("edge")
        dn = sub_n[(sub_n["arm"] == arm) & (sub_n["axis"] == axis)].sort_values("edge")
        ax.semilogy(dc["edge"], dc["gain_G"], color=col, lw=2.0, alpha=0.85, label=f"L1 Codex: {lbl}")
        ax.semilogy(dn["edge"], dn["gain_G"], color=col, lw=0.0, marker="o", ms=3.5, mfc="none", mew=1.0)
    ax.plot([], [], color="#333", lw=0.0, marker="o", ms=4.0, mfc="none", label="L3 Neon RK8 rerun (circles)")
    ax.set_xlim(1500, 1520.5)
    ax.set_ylim(0.8, 3e5)
    ax.set_xlabel("Segment Edge (1500 -> 1520)")
    ax.set_ylabel("Pair Separation Gain G(t)")
    ax.set_title("(d) A3: P5 Counterexample (L1 Codex vs L3 Neon RK8, 128k, 1e-7)")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.4, frameon=True, framealpha=0.9)

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = FIG_DIR / "fig1_s17_partA_audit.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    main()
