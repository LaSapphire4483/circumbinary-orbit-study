"""
Round 05 Stage 4 (Neon Independent) — Analysis, Publication Figures, and Complete Run Log.
Generates:
  - figures/fig1_p7_phase_vs_geometry.png
  - figures/fig2_variational_ftle_and_convergence.png
  - figures/fig3_ias15_d2_and_fd_cancellation_audit.png
  - data/run_log_r5s4.json
"""

from __future__ import annotations

import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S4_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S4_DATA = os.path.join(S4_DIR, "data")
S4_TS = os.path.join(S4_DATA, "timeseries")
S4_FIG = os.path.join(S4_DIR, "figures")
os.makedirs(S4_FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.28,
})


def make_fig1() -> None:
    """Fig 1: Phase 7 Phase Drift vs. Phase-Removed Orbital Geometry (Osculating, Averaged, Matched-Azimuth)."""
    df_cp = pd.read_csv(os.path.join(S4_DATA, "s4_p7_burst_geometry.csv"))
    df_sum = pd.read_csv(os.path.join(S4_DATA, "s4_p7_unrenorm_summary.csv"))

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1))

    # Panel A: IAS15 (+1e-10) decomposition of dr_inst vs phase-removed geometry vs Kepler floor
    ax = axes[0]
    sub = df_cp[(df_cp["group"] == "4body_ias15") & (df_cp["pert"] > 0)].sort_values("t_yr")
    kep = df_cp[(df_cp["group"] == "kepler_ias15") & (df_cp["pert"] > 0)].sort_values("t_yr")
    t_k = sub["t_yr"] / 1000.0
    tk_k = kep["t_yr"] / 1000.0

    ax.semilogy(t_k, sub["dr_inst_au"], "o-", color="#d62728", lw=2.0, ms=3.5, label="4-body $\\Delta r_{\\mathrm{inst}}$ (total, AU)")
    ax.semilogy(t_k, sub["de_vec_20yr"], "s-", color="#1f77b4", lw=2.0, ms=3.5, label="4-body $\\|\\Delta\\bar{\\mathbf{e}}\\|_{20\\mathrm{yr}}$ (phase-free)")
    ax.semilogy(t_k, sub["dr_geom_20yr_au"], "^-", color="#2ca02c", lw=1.8, ms=3.5, label="4-body $\\Delta r_{\\mathrm{geom}}(\\phi)$ (matched $\\phi$, AU)")
    ax.semilogy(t_k, sub["dag_20yr_au"], "d--", color="#9467bd", lw=1.4, ms=3.0, label="4-body $|\\Delta\\bar{a}_g|_{20\\mathrm{yr}}$ (AU)")
    ax.semilogy(tk_k, kep["dr_inst_au"], ":", color="#555555", lw=1.6, label="Kepler $\\Delta r_{\\mathrm{inst}}$ (linear shear)")
    ax.semilogy(tk_k, kep["dr_geom_20yr_au"], "-.", color="#8c564b", lw=1.5, label="Kepler $\\Delta r_{\\mathrm{geom}}(\\phi)$ (~$2.1\\times10^{-10}$)")

    ax.axvline(12.0, color="#7f7f7f", ls=":", lw=1.1)
    ax.axvline(21.184, color="#d62728", ls="--", lw=1.2, alpha=0.8)
    ax.text(12.2, 2e-10, "Chaos onset\n(~12 kyr)", fontsize=8, color="#444444")
    ax.text(17.1, 4e-10, "Unlock\n(21.2 kyr)", fontsize=8, color="#b22222")
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel("Separation / Geometry Difference (AU or dimless)")
    ax.set_title("(A) IAS15 p=7 (+1e-10 AU): Phase vs. Geometry")
    ax.set_ylim(1e-11, 2.0)
    ax.legend(loc="upper left", fontsize=7.6, framealpha=0.92)

    # Panel B: Cross-integrator reproducibility of phase-removed eccentricity vector ||Delta e_bar||_20yr
    ax = axes[1]
    styles = [
        ("4body_ias15", 1, "#d62728", "-", "IAS15 (+1e-10)"),
        ("4body_ias15", -1, "#ff7f0e", "--", "IAS15 (-1e-10)"),
        ("4body_whfast_dt2", 1, "#1f77b4", "-", "WHFast dt/2 (+1e-10)"),
        ("4body_whfast_dt2", -1, "#17becf", "--", "WHFast dt/2 (-1e-10)"),
        ("4body_whfast_dt", 1, "#2ca02c", "-", "WHFast dt (+1e-10)"),
        ("4body_whfast_dt", -1, "#8c564b", "--", "WHFast dt (-1e-10)"),
        ("kepler_ias15", 1, "#333333", ":", "Regular Kepler (IAS15 & WHFast)"),
    ]
    for grp, sgn, col, ls, lab in styles:
        s2 = df_cp[(df_cp["group"] == grp) & (df_cp["pert"] * sgn > 0)].sort_values("t_yr")
        ax.semilogy(s2["t_yr"] / 1000.0, s2["de_vec_20yr"], color=col, ls=ls, lw=1.7, label=lab)
    ax.axhline(0.005, color="#b22222", ls=":", lw=1.1, alpha=0.8)
    ax.text(0.5, 0.0068, "Preregistered B1 threshold (0.005)", fontsize=8, color="#b22222")
    ax.axvline(21.1, color="#555555", ls="--", lw=1.0, alpha=0.7)
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel("Smoothed Eccentricity-Vector Diff $\\|\\Delta\\bar{\\mathbf{e}}\\|_{20\\mathrm{yr}}$")
    ax.set_title("(B) Reproducibility Across 3 Integrators & ± Perturbations")
    ax.set_ylim(1e-11, 0.2)
    ax.legend(loc="lower right", fontsize=7.6, framealpha=0.92)

    # Panel C: Osculating vs 5-yr vs 20-yr vs Matched-Azimuth Ratio (Phase Amplification Factor)
    ax = axes[2]
    sub_i = df_cp[(df_cp["group"] == "4body_ias15") & (df_cp["pert"] > 0)].sort_values("t_yr")
    tk = sub_i["t_yr"] / 1000.0
    ax.semilogy(tk, sub_i["de_vec_osc"], ":", color="#ff7f0e", lw=1.4, label="Osculating $\\|\\Delta\\mathbf{e}_{\\mathrm{osc}}\\|$")
    ax.semilogy(tk, sub_i["de_vec_5yr"], "--", color="#1f77b4", lw=1.6, label="5-yr avg $\\|\\Delta\\bar{\\mathbf{e}}\\|_{5\\mathrm{yr}}$")
    ax.semilogy(tk, sub_i["de_vec_20yr"], "-", color="#1f77b4", lw=2.2, label="20-yr avg $\\|\\Delta\\bar{\\mathbf{e}}\\|_{20\\mathrm{yr}}$")
    ax.semilogy(tk, sub_i["dr_geom_rev0_au"], ":", color="#2ca02c", lw=1.3, label="Single-rev matched-$\\phi$ $\\Delta r_{\\mathrm{rev0}}$")
    ax.semilogy(tk, sub_i["dr_geom_20yr_au"], "-", color="#2ca02c", lw=2.0, label="20-yr matched-$\\phi$ $\\Delta r_{\\mathrm{geom}}(\\phi)$")

    # Inset text explaining phase-to-geometry ratio ~10^3 during 15-19 kyr
    ax.text(
        0.03, 0.04,
        "During 15-19 kyr (before unlock):\n"
        "• Total $\\Delta r_{\\mathrm{inst}} \\sim 0.05\\text{--}0.57$ AU\n"
        "  (dominated by $\\Delta\\lambda \\sim 0.2\\text{--}2.5$ rad)\n"
        "• Matched-$\\phi$ $\\Delta r_{\\mathrm{geom}} \\sim 10^{-4}$ AU (~10$^3\\times$ smaller)\n"
        "• Yet geometry grows $10^6\\text{--}10^8\\times$ above Kepler!\n"
        "• 5-yr vs 20-yr avg agree closely (non-artifactual).",
        transform=ax.transAxes, fontsize=7.7, va="bottom",
        bbox=dict(boxstyle="round,pad=0.35", fc="#f8f9fa", ec="#aaaaaa", alpha=0.94),
    )
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel("Difference (AU or dimless)")
    ax.set_title("(C) Osculating vs. Averaged (5/20 yr) & Matched-$\\phi$")
    ax.set_ylim(1e-11, 0.2)
    ax.legend(loc="upper left", fontsize=7.5, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(S4_FIG, "fig1_p7_phase_vs_geometry.png"), dpi=160)
    plt.close(fig)


def make_fig2() -> None:
    """Fig 2: Exact Variational Benettin FTLE Time Evolution, Convergence Resolution, & Tangent Geometry Projection."""
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.1))

    # Helper to compute rolling 2000-yr windowed local FTLE from cum_log
    def load_windowed(fname: str, key_prefix: str = "var_d1e0_s32_ex"):
        d = np.load(os.path.join(S4_TS, fname))
        t = d[f"{key_prefix}_t"]
        cl = d[f"{key_prefix}_cum_log"]
        fo = d[f"{key_prefix}_frac_orth"]
        bins = [(0, 4000), (4000, 8000), (8000, 12000), (12000, 15000), (15000, 17000), (17000, 19000), (19000, 21000), (21000, 23246)]
        tm, gm = [], []
        for ta, tb in bins:
            i0 = np.searchsorted(t, ta, side="right") - 1
            i1 = np.searchsorted(t, tb, side="right") - 1
            c0 = cl[i0] if i0 >= 0 else 0.0
            t0 = t[i0] if i0 >= 0 else 0.0
            c1, t1 = cl[i1], t[i1]
            tm.append(0.5 * (ta + tb) / 1000.0)
            gm.append(max((c1 - c0) / max(t1 - t0, 1e-9), 1e-6))
        return np.array(tm), np.array(gm), t / 1000.0, cl, fo

    # Panel A: Windowed local FTLE across integrators & convergence checks
    ax = axes[0]
    curves = [
        ("s4_varftle_p7_kepler_ias15.npz", "var_d1e0_s32_ex", "#333333", "o:", "Regular Kepler (IAS15 & WHFast)"),
        ("s4_varftle_p7_ias15.npz", "var_d1e0_s32_ex", "#d62728", "s-", "p=7 IAS15 ($\\varepsilon=10^{-9}$)"),
        ("s4_varftle_p7_ias15_eps1e11.npz", "var_d1e0_s32_ex", "#9467bd", "D-", "p=7 IAS15 ($\\varepsilon=10^{-11}$, 100× tighter)"),
        ("s4_varftle_p7_ias15_shadow_plus1e10.npz", "var_d1e0_s32_ex", "#ff7f0e", "^--", "p=7 IAS15 ($+10^{-10}$ AU shadow)"),
        ("s4_varftle_p7_whfast_dt2.npz", "var_d1e0_s32_ex", "#1f77b4", "v-", "p=7 WHFast dt/2"),
        ("s4_varftle_p7_whfast_dt.npz", "var_d1e0_s32_ex", "#2ca02c", "P--", "p=7 WHFast dt"),
        ("s4_varftle_p7_ias15_fd_safe.npz", "fd_d1e-7_s32_ex", "#17becf", "x:", "p=7 IAS15 FD-safe ($\\delta_0=10^{-7}$)"),
    ]
    for fn, kp, col, fmt, lab in curves:
        tm, gm, _, _, _ = load_windowed(fn, kp)
        ax.semilogy(tm, gm, fmt, color=col, lw=1.7, ms=4.5, label=lab)

    ax.axvline(12.0, color="#666666", ls=":", lw=1.1)
    ax.axvline(21.1, color="#b22222", ls="--", lw=1.1)
    ax.set_xlabel("Window Midpoint Time (kyr)")
    ax.set_ylabel("Windowed Local FTLE $\\gamma_{\\mathrm{loc}}$ (yr$^{-1}$)")
    ax.set_title("(A) Two-Stage Chaos Onset Across Integrators")
    ax.set_ylim(1e-5, 8e-2)
    ax.legend(loc="lower left", fontsize=7.2, framealpha=0.92)

    # Panel B: Bar chart of onset [12k,19k] & full-mission FTLE across p=7 convergence + exploratory p=0, 15
    ax = axes[1]
    df_b2 = pd.read_csv(os.path.join(S4_DATA, "s4_p7_ftle_summary.csv"))
    df_2b = pd.read_csv(os.path.join(S4_DATA, "s4_batch2b_conv_and_exploratory.csv"))
    df_all = pd.concat([df_b2, df_2b], ignore_index=True)

    bar_specs = [
        ("Kepler\n(Reg.)", (df_all["tag"] == "kepler_ias15") & (df_all["phase_idx"] == 7)),
        ("WHF\ndt", (df_all["tag"] == "whfast_dt") & (df_all["phase_idx"] == 7)),
        ("WHF\ndt/2", (df_all["tag"] == "whfast_dt2") & (df_all["phase_idx"] == 7)),
        ("IAS15\n1e-9", (df_all["tag"] == "ias15") & (df_all["phase_idx"] == 7)),
        ("IAS15\n1e-11", (df_all["tag"] == "ias15_eps1e11") & (df_all["phase_idx"] == 7)),
        ("IAS15\n+1e-10", (df_all["tag"] == "ias15_shadow_plus1e10") & (df_all["phase_idx"] == 7)),
        ("FD\n1e-7,8", (df_all["tag"] == "ias15_fd_safe") & (df_all["phase_idx"] == 7)),
        ("p=0*\nWHF", (df_all["tag"] == "whfast_dt") & (df_all["phase_idx"] == 0)),
        ("p=15*\nWHF", (df_all["tag"] == "whfast_dt") & (df_all["phase_idx"] == 15)),
    ]
    labels, onset_v, full_v = [], [], []
    for lb, mask in bar_specs:
        labels.append(lb)
        onset_v.append(float(df_all.loc[mask, "ftle_onset_12k_19k"].median()) * 1e3)
        full_v.append(float(df_all.loc[mask, "ftle_full_0_end"].median()) * 1e3)

    x = np.arange(len(labels))
    w = 0.37
    ax.bar(x - w / 2, onset_v, width=w, color="#1f77b4", edgecolor="k", lw=0.6, label="Onset [12, 19] kyr (pre-unlock)")
    ax.bar(x + w / 2, full_v, width=w, color="#d62728", alpha=0.82, edgecolor="k", lw=0.6, label="Full [0, 23.2] kyr")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylabel("FTLE ($\\times 10^{-3}$ yr$^{-1}$)")
    ax.set_title("(B) Convergence & Realization Variance (*Exploratory p=0,15)")
    ax.set_ylim(0, 7.1)
    ax.legend(loc="upper center", ncol=2, fontsize=7.6, framealpha=0.92)
    ax.text(
        0.50, 0.87,
        "IAS15 $\\varepsilon=10^{-11}$ (3.31) matches WHF dt (3.42, 3.5%) & dt/2 (2.78, 17%).\n"
        "Same IAS15 $+10^{-10}$ shadow shifts 4.79$\\to$2.93 (48% realization spread).",
        transform=ax.transAxes, fontsize=7.4, va="top", ha="center",
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8f9fa", ec="#aaaaaa", alpha=0.92),
    )

    # Panel C: Tangent-vector flow-orthogonal (geometric) fraction over time
    ax = axes[2]
    for fn, kp, col, ls, lab in [
        ("s4_varftle_p7_ias15.npz", "var_d1e0_s32_ex", "#d62728", "-", "p=7 IAS15 ($\\varepsilon=10^{-9}$)"),
        ("s4_varftle_p7_ias15_eps1e11.npz", "var_d1e0_s32_ex", "#9467bd", "--", "p=7 IAS15 ($\\varepsilon=10^{-11}$)"),
        ("s4_varftle_p7_whfast_dt2.npz", "var_d1e0_s32_ex", "#1f77b4", "-", "p=7 WHFast dt/2"),
        ("s4_varftle_p7_whfast_dt.npz", "var_d1e0_s32_ex", "#2ca02c", "--", "p=7 WHFast dt"),
        ("s4_varftle_p7_kepler_ias15.npz", "var_d1e0_s32_ex", "#333333", ":", "Regular Kepler (IAS15 & WHFast)"),
    ]:
        _, _, t_kyr, _, fo = load_windowed(fn, kp)
        ax.semilogy(t_kyr, np.maximum(fo, 1e-8), color=col, ls=ls, lw=1.6, label=lab)
    ax.axvline(12.0, color="#666666", ls=":", lw=1.1)
    ax.axvline(21.1, color="#b22222", ls="--", lw=1.1)
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel("Flow-Orthogonal Tangent Fraction $\\|\\mathbf{u}_{\\perp}\\|$")
    ax.set_title("(C) Unstable Eigenvector Geometry Component")
    ax.set_ylim(1e-7, 1.0)
    ax.legend(loc="lower right", fontsize=7.6, framealpha=0.92)
    ax.text(
        0.04, 0.96,
        "4-body unstable mode: ~5.3–6.0% orthogonal\n"
        "(55,000× Kepler's 9.6×10$^{-7}$); ~94% along flow.",
        transform=ax.transAxes, fontsize=7.6, va="top",
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8f9fa", ec="#aaaaaa", alpha=0.92),
    )

    fig.tight_layout()
    fig.savefig(os.path.join(S4_FIG, "fig2_variational_ftle_and_convergence.png"), dpi=160)
    plt.close(fig)


def make_fig3() -> None:
    """Fig 3: (A) Backfilled Stage 3 D2 Phase 7 IAS15 Two-Angle Timing; (B) IEEE 754 FD Cancellation Audit."""
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.9))

    # Panel A: Backfilled IAS15 p=7 two-angle series on [19,000, 23,245] yr
    ax = axes[0]
    d2 = np.load(os.path.join(S4_DATA, "s4_p7_ias15_d2_angles.npz"))
    t_kyr = d2["t_yr"] / 1000.0
    psi_cyc = (d2["psi_deg"] - d2["psi_deg"][0]) / 360.0
    m_base = (d2["t_yr"] >= 19000.0) & (d2["t_yr"] <= 20000.0)
    th_rel = d2["theta_deg"] - float(np.median(d2["theta_deg"][m_base]))

    ax2 = ax.twinx()
    l1 = ax.plot(t_kyr, th_rel, color="#1f77b4", lw=1.7, label="Outer evection $\\theta - \\theta_0$ (deg, left)")
    l2 = ax2.plot(t_kyr, psi_cyc, color="#d62728", lw=1.7, ls="--", label="Inner 11:2 $\\psi - \\psi_0$ (cycles, right)")
    ax.axhline(180.0, color="#1f77b4", ls=":", lw=1.0, alpha=0.7)
    ax.axhline(-180.0, color="#1f77b4", ls=":", lw=1.0, alpha=0.7)
    ax.axvline(21.3483, color="#1f77b4", ls="-.", lw=1.2, alpha=0.85)
    ax.axvline(21.340, color="#d62728", ls=":", lw=1.3, alpha=0.85)
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel("Outer Angle $\\theta - \\theta_0$ (deg)", color="#1f77b4")
    ax2.set_ylabel("Inner Angle $\\psi - \\psi_0$ (cycles)", color="#d62728")
    ax.set_title("(A) Backfilled Stage 3 D2: p=7 IAS15 (1,500 seg) Two-Angle Timing")
    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], loc="upper left", fontsize=8.0, framealpha=0.92)
    ax.text(
        0.52, 0.05,
        "IAS15 ($\\varepsilon=10^{-9}$, 1,500 seg, $dt=0.01$ yr):\n"
        "• $t_{\\theta,\\mathrm{unlock}}(180^\\circ) = 21,348.3$ yr\n"
        "• $t_{\\psi,\\mathrm{turn}}$ = 21,340 ($W=100$) / 21,390 ($W=50$)\n"
        "• Lag: +8.3 yr ($W=100$) / $-$41.7 yr ($W=50$)\n"
        "• Codex 100-yr bin lag: $-$100 yr.",
        transform=ax.transAxes, fontsize=7.6, va="bottom", ha="center",
        bbox=dict(boxstyle="round,pad=0.32", fc="#f8f9fa", ec="#aaaaaa", alpha=0.94),
    )

    # Panel B: Methodological Audit — IEEE 754 Cancellation Artifact in FD Benettin vs Exact Variational
    ax = axes[1]
    df_ca = pd.read_csv(os.path.join(S4_DATA, "s4_fd_cancellation_audit.csv"))
    df_b2 = pd.read_csv(os.path.join(S4_DATA, "s4_p7_ftle_summary.csv"))

    cats = [
        "Kepler Var\n(IAS15/WHF)",
        "Kepler FD\n$10^{-10}$, 496y",
        "Kepler FD\n$10^{-10}$, 93y",
        "Kepler FD\n$10^{-12}$, 496y",
        "Kepler FD\n$10^{-12}$, 93y",
        "Kepler WHF\n$10^{-12}$, 93y",
    ]
    vals = [
        float(df_b2[df_b2["tag"] == "kepler_ias15"]["ftle_full_0_end"].median()),
        float(df_ca[(df_ca["tag"] == "kepler_ias15") & (df_ca["probe_id"].str.contains("d1e-10_s32"))]["ftle_cum_end_yr_inv"].median()),
        float(df_ca[(df_ca["tag"] == "kepler_ias15") & (df_ca["probe_id"].str.contains("d1e-10_s6"))]["ftle_cum_end_yr_inv"].median()),
        float(df_ca[(df_ca["tag"] == "kepler_ias15") & (df_ca["probe_id"].str.contains("d1e-12_s32"))]["ftle_cum_end_yr_inv"].median()),
        float(df_ca[(df_ca["tag"] == "kepler_ias15") & (df_ca["probe_id"].str.contains("d1e-12_s6"))]["ftle_cum_end_yr_inv"].median()),
        float(df_ca[(df_ca["tag"] == "kepler_whfast_dt") & (df_ca["probe_id"].str.contains("d1e-12_s6"))]["ftle_cum_end_yr_inv"].median()),
    ]
    colors = ["#2ca02c"] + ["#e07a5f"] * 4 + ["#b22222"]
    bars = ax.bar(np.arange(len(cats)), vals, color=colors, edgecolor="k", lw=0.7)
    ax.set_yscale("log")
    ax.set_ylim(2e-4, 2e-1)
    ax.set_xticks(np.arange(len(cats)))
    ax.set_xticklabels(cats, fontsize=8.0)
    ax.set_ylabel("Apparent Full-Mission FTLE on Regular Kepler (yr$^{-1}$)")
    ax.set_title("(B) Logged Audit: IEEE-754 Cancellation Artifact in FD Benettin")
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 1.15, f"{v:.1e}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.text(
        0.03, 0.96,
        "Subtracting $10^{-12}$ from 0.3 AU leaves only 4 digits:\n"
        "rounding noise $\\sim 10^{-16}$ sheared by Kepler $S\\sim 5300$\n"
        "creates fake positive FTLE up to $6.3\\times 10^{-2}$ yr$^{-1}$!\n"
        "Solved cleanly by exact variational eqs (green bar = analytic).",
        transform=ax.transAxes, fontsize=7.6, va="top",
        bbox=dict(boxstyle="round,pad=0.32", fc="#fff8e6", ec="#c99a2e", alpha=0.95),
    )

    fig.tight_layout()
    fig.savefig(os.path.join(S4_FIG, "fig3_ias15_d2_and_fd_cancellation_audit.png"), dpi=160)
    plt.close(fig)


def write_run_log() -> None:
    with open(os.path.join(S4_DATA, "s4_batch1_meta.json")) as f:
        b1 = json.load(f)
    with open(os.path.join(S4_DATA, "s4_batch2_meta.json")) as f:
        b2 = json.load(f)
    with open(os.path.join(S4_DATA, "s4_batch2b_meta.json")) as f:
        b2b = json.load(f)

    total_sec = float(b1["wall_sec"]) + float(b2["wall_sec"]) + float(b2b["wall_sec"])
    run_log = {
        "stage": "Round-05-Stage-4-Neon-Independent",
        "prereg_version": "v1.0-r5s4-neon-prereg",
        "prereg_commit": "d51811673e2143da959d99985571df0400d5106e",
        "stage3_baseline_commit": "87e755e6bcd4424442a0dce040cc6d8b83556319",
        "budget_cap_min": 24.0,
        "stopping_line_min": 21.0,
        "productive_wall_sec": total_sec,
        "productive_wall_min": total_sec / 60.0,
        "budget_within_cap": (total_sec / 60.0) <= 24.0,
        "batch_wall_sec": {
            "batch1_p7_unrenorm_and_ias15_d2": float(b1["wall_sec"]),
            "batch2_p7_variational_and_fdsafe": float(b2["wall_sec"]),
            "batch2b_a3_convergence_and_exploratory_p0_p15": float(b2b["wall_sec"]),
        },
        "failures_and_fixes_logged": [
            {
                "script": "run_s4_batch2_p7_ftle.py (sealed in Commit 1)",
                "issue": "Default sim.N_active = -1 caused REBOUND to evaluate pairwise 0.0/r_ij^3 gravity between co-located massless test particles; pure-velocity probe e_vy (dx=dy=0) triggered 0.0/0.0 = NaN on step 1.",
                "resolution": "Preserved sealed script untouched; created standalone run_s4_batch2_p7_ftle_nactive.py using N_active=3 (4-body) / N_active=1 (Kepler) with sim.testparticle_type=0 (0 NaNs, exact kick Jacobian err=0.0)."
            },
            {
                "script": "run_s4_batch2_p7_ftle_nactive.py (finite-difference Benettin at delta_0 in {1e-10, 1e-12})",
                "issue": "Regular Kepler control exposed severe IEEE-754 catastrophic subtraction cancellation: subtracting 1e-12 from 0.3 AU leaves only 4 mantissa digits, re-injecting ~1e-16 energy noise at every renormalization which Keplerian shear (S ~ 5300/93 yr) amplified into spurious positive FTLE = 2e-3 to 6.3e-2 yr^-1 even on an integrable 2-body orbit.",
                "resolution": "Logged full audit in s4_fd_cancellation_audit.csv, canceled remaining finite-difference cancellation workers, and built standalone run_s4_batch2_p7_ftle_variational.py using exact first-order REBOUND variational equations (sim.add_variation(), Rein & Tamayo 2016) plus cancellation-free nonlinear finite-difference cross-check at delta_0 in {1e-7, 1e-8}."
            },
        ],
        "deferred_or_unfinished_items": [
            "Full IAS15 unrenormalized burst-copy suite and IAS15 variational FTLE on phases 0 and 15: deferred per preregistered stopping rule because verbatim Phase 7 A3 flagged 55% full-mission spread (subsequently resolved in Batch 2B via IAS15 eps=1e-11 and +1e-10 shadow realization-variance controls) and cumulative compute reached 22.28 min > 21.0 min stopping line. Exploratory WHFast dt variational FTLE on phases 0 and 15 WAS completed in Batch 2B."
        ],
    }
    with open(os.path.join(S4_DATA, "run_log_r5s4.json"), "w") as f:
        json.dump(run_log, f, indent=2)
    print("Wrote all 3 figures and run_log_r5s4.json cleanly!", flush=True)
    print(f"Total productive wall time: {total_sec:.1f} s ({total_sec/60.0:.2f} min / 24.0 min cap)")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    write_run_log()
