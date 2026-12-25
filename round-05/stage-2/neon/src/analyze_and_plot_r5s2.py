"""
Round 05 Stage 2 (Neon Independent) — Analysis, Publication Figures, and Run Log Generator.
Generates 4 publication-quality figures under round-05/stage-2/neon/figures/
plus run_log_r5s2.json and summary_tables_r5s2.txt under round-05/stage-2/neon/data/.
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_r5s2 import PREREG_S2_VERSION, S2_DATA, S2_FIG, S2_TS

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 180,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def plot_fig1_v1_summary() -> None:
    df_sum = pd.read_csv(os.path.join(S2_DATA, "v1_summary_table.csv"))
    df_all = pd.read_csv(os.path.join(S2_DATA, "v1_full_comparison.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2))

    # Left: Sustained & Ever-Captured fractions with 95% Wilson CIs
    order = ["M0_emp1D_r4", "M2_emp2D_nonsep", "M1_emp1D_unclamped", "M_quad_ode", "M4_4body_direct"]
    labels = ["M0 (1D R4)\n[Primary]", "M2 (2D Non-sep)\n[Primary]", "M1 (1D Ext)\n[Control]", "Quad ODE\n[Control]", "M4 (4-Body)\n[Direct]"]
    colors = ["#4c78a8", "#e45756", "#72b7b2", "#b279a2", "#2ca02c"]
    sub = df_sum.set_index("model").loc[order]
    x = np.arange(len(order))

    p_sust = sub["P_sust"].to_numpy()
    err_lo = p_sust - sub["P_sust_wilson_lo"].to_numpy()
    err_hi = sub["P_sust_wilson_hi"].to_numpy() - p_sust
    p_ever = sub["n_ever"].to_numpy() / 16.0

    ax1.bar(x - 0.17, p_ever, width=0.32, color=colors, alpha=0.35, edgecolor="k", lw=0.8, label="Ever captured (sust + temp)")
    ax1.bar(x + 0.17, p_sust, width=0.32, color=colors, alpha=0.92, edgecolor="k", lw=0.8, label="Sustained capture (95% Wilson CI)")
    ax1.errorbar(x + 0.17, p_sust, yerr=[err_lo, err_hi], fmt="none", ecolor="k", elinewidth=1.4, capsize=4)

    for xi, pe, ps in zip(x, p_ever, p_sust):
        ax1.text(xi - 0.17, min(pe + 0.03, 1.04), f"{int(round(pe*16))}/16", ha="center", va="bottom", fontsize=8, color="#333333")
        ax1.text(xi + 0.17, min(ps + 0.03, 1.04) if ps < 0.9 else 0.72, f"{int(round(ps*16))}/16", ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    ax1.annotate(
        "P-R5-5b FALSIFIED:\nM2 16/16 vs M4 0/16\n(|ΔP_sust| = 1.00,\ndisjoint 95% Wilson CIs)",
        xy=(1.17, 0.92), xytext=(2.15, 0.80),
        arrowprops=dict(arrowstyle="->", color="#b22222", lw=1.3),
        fontsize=8.2, fontweight="bold", color="#b22222",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff0f0", edgecolor="#b22222", alpha=0.96),
    )
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.5)
    ax1.set_ylim(0.0, 1.28)
    ax1.set_ylabel("Fraction of 16 Sealed Phases")
    ax1.set_title("V1 (4.0 AU): Capture Fractions (Sealed ODE vs Direct 4-Body)")
    ax1.legend(loc="upper right", framealpha=0.94)

    # Right: Per-phase terminal eccentricity comparison
    m4 = df_all[df_all["model"] == "M4_4body_direct"].sort_values("phase_idx")
    m2 = df_all[df_all["model"] == "M2_emp2D_nonsep"].sort_values("phase_idx")
    m0 = df_all[df_all["model"] == "M0_emp1D_r4"].sort_values("phase_idx")
    m1 = df_all[df_all["model"] == "M1_emp1D_unclamped"].sort_values("phase_idx")
    pidx = m4["phase_idx"].to_numpy()

    ax2.plot(pidx, m4["e_max"], "o--", color="#2ca02c", alpha=0.45, ms=4.5, lw=1.1, label=f"M4 peak e_max (mean {m4['e_max'].mean():.3f})")
    ax2.plot(pidx, m4["e_final"], "s-", color="#2ca02c", ms=6, lw=1.8, label=f"M4 e_final (mean {m4['e_final'].mean():.3f}, 0/16 sust)")
    ax2.plot(pidx, m2["e_final"], "D-", color="#e45756", ms=5.5, lw=1.7, label=f"M2 e_final (mean {m2['e_final'].mean():.3f}, MAE={np.mean(np.abs(m2['e_final'].to_numpy()-m4['e_final'].to_numpy())):.3f})")
    ax2.plot(pidx, m1["e_final"], "^:", color="#72b7b2", ms=5, lw=1.3, label=f"M1 control e_final (mean {m1['e_final'].mean():.3f})")
    ax2.plot(pidx, m0["e_final"], "x-", color="#4c78a8", ms=5.5, lw=1.2, alpha=0.85, label=f"M0 e_final (mean {m0['e_final'].mean():.3f}, clamped)")

    ax2.set_xticks(pidx)
    ax2.set_xlabel("Sealed Phase Index (SEED = 2026122455)")
    ax2.set_ylabel("Eccentricity")
    ax2.set_ylim(0.10, 0.72)
    ax2.set_title("V1 (4.0 AU): Per-Phase Terminal Eccentricity (16/16 Common Endpoint)")
    ax2.legend(loc="upper right", fontsize=7.8, framealpha=0.94)
    ax2.text(
        0.02, 0.03,
        "P-R5-5c Pass: |Δ⟨e_final⟩| = 0.0190 ≤ 0.04 (M4 stays locked ~18.5 kyr, unlocks late at ~21.3 kyr)",
        transform=ax2.transAxes, fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f4f8ff", edgecolor="#4c78a8", alpha=0.95),
    )

    fig.tight_layout()
    fig.savefig(os.path.join(S2_FIG, "fig1_v1_predictions_vs_4body.png"))
    plt.close(fig)


def plot_fig2_v1_trajectories_and_surface() -> None:
    z_m2 = np.load(os.path.join(S2_TS, "v1_M2_emp2D_nonsep_p0.npz"))
    z_m4 = np.load(os.path.join(S2_TS, "v1_M4_p0.npz"))
    z_ias = np.load(os.path.join(S2_TS, "v1_conv_p0_ias15_eps1e9.npz"))
    z_dt2 = np.load(os.path.join(S2_TS, "v1_conv_p0_whfast_dt_half.npz"))
    z_c4 = np.load(os.path.join(S2_TS, "v1_conv_p0_cadence_4x.npz"))

    z_p7 = np.load(os.path.join(S2_TS, "v1_M4_p7.npz"))
    z_p7_dt2 = np.load(os.path.join(S2_TS, "v1_conv_p7_whfast_dt_half.npz"))
    z_p7_c4 = np.load(os.path.join(S2_TS, "v1_conv_p7_cadence_4x.npz"))

    df_s = pd.read_csv(os.path.join(S2_DATA, "v1_2d_surface.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 9.2))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # Top-left: p=0 eccentricity evolution
    ax1.plot(z_m4["t_yr"] / 1e3, z_m4["e"], color="#2ca02c", lw=1.2, alpha=0.85, label="M4 WHFast (dt=1.25e-4)")
    ax1.plot(z_ias["t_yr"] / 1e3, z_ias["e"], color="#1f77b4", lw=1.1, alpha=0.75, label="IAS15 (eps=1e-9)")
    ax1.plot(z_m2["t_yr"] / 1e3, z_m2["e"], color="#e45756", lw=2.0, label="M2 2D ODE (sealed)")
    ax1.axvline(21.3, color="k", ls="--", lw=1.1, alpha=0.7, label="Late unlocking (~21.3 kyr, a_b≈0.0970)")
    ax1.set_xlabel("Time (kyr)")
    ax1.set_ylabel("Eccentricity e")
    ax1.set_title("V1 p=0: Eccentricity Growth & Late-Sweep Divergence")
    ax1.legend(loc="upper left", fontsize=8)

    # Bottom-left: p=0 unwrapped evection angle theta_unw (shifted to 0 at t=10 kyr for visual clarity)
    def shift10(z):
        idx = int(np.argmin(np.abs(z["t_yr"] - 10000.0)))
        return z["theta_unw_deg"] - z["theta_unw_deg"][idx]

    ax3.plot(z_m2["t_yr"] / 1e3, shift10(z_m2), color="#e45756", lw=2.0, label="M2 2D ODE (sustained)")
    ax3.plot(z_m4["t_yr"] / 1e3, shift10(z_m4), color="#2ca02c", lw=1.5, label="M4 WHFast (temp)")
    ax3.plot(z_ias["t_yr"] / 1e3, shift10(z_ias), color="#1f77b4", lw=1.5, ls="--", label="IAS15 eps=1e-9 (temp)")
    ax3.plot(z_dt2["t_yr"] / 1e3, shift10(z_dt2), color="#ff7f0e", lw=1.3, ls=":", label="WHFast dt/2 (temp)")
    ax3.plot(z_c4["t_yr"] / 1e3, shift10(z_c4), color="#9467bd", lw=1.2, ls="-.", label="Cadence 4x (temp)")
    ax3.axvline(21.3, color="k", ls="--", lw=1.0, alpha=0.7)
    ax3.set_xlim(10.0, 23.5)
    ax3.set_ylim(-3200, 450)
    ax3.set_xlabel("Time (kyr)")
    ax3.set_ylabel("Unwrapped θ(t) − θ(10 kyr) (deg)")
    ax3.set_title("V1 p=0: All 4 Direct Convergences Confirm Late Unlocking")
    ax3.legend(loc="lower left", fontsize=8)

    # Top-right: V1 2D surface slices highlighting the anomalous 11:2 spike at a_b=0.096937
    cmap = plt.cm.viridis(np.linspace(0.05, 0.92, len(df_s["a_b"].unique())))
    for c, (ab, g) in zip(cmap, df_s.groupby("a_b")):
        ok = g[np.isfinite(g["w_4b"])].sort_values("e_free")
        w0 = float(ok["w_4b"].iloc[0])
        rel = 100.0 * (ok["w_4b"].to_numpy() / w0 - 1.0)
        is_spike = abs(ab - 0.096937) < 1e-4
        ax2.plot(
            ok["e_free"], rel,
            marker="o" if is_spike else ".",
            lw=2.4 if is_spike else 1.3,
            color="#d62728" if is_spike else c,
            label=f"a_b={ab:.5f} (a_p/a_b={float(ok['ap_over_ab'].iloc[0]):.3f})" + (" [11:2 spike!]" if is_spike else ""),
        )
    ax2.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax2.annotate(
        "+9.27% upper-branch\nspike at a_b=0.09694\n(ap/ab=3.095, 11:2 zone)\nkeeps M2 locked!",
        xy=(0.225, 9.27), xytext=(0.06, 6.4),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.3),
        fontsize=8.2, fontweight="bold", color="#d62728",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor="#d62728"),
    )
    ax2.set_xlabel("Target Free Eccentricity e_free")
    ax2.set_ylabel("Δω_4b / ω_4b(e=0.005) (%)")
    ax2.set_title("V1 (4.0 AU): 2D Precession Surface Slices & Late-Sweep 11:2 Spike")
    ax2.legend(loc="lower left", fontsize=7.5, ncol=1, framealpha=0.9)

    # Bottom-right: p=7 convergence boundary sensitivity (cadence_4x label flip!)
    ax4.plot(z_p7["t_yr"] / 1e3, shift10(z_p7), color="#2ca02c", lw=1.6, label="p=7 M4 WHFast (temp, unlocks ~21.1 kyr)")
    ax4.plot(z_p7_dt2["t_yr"] / 1e3, shift10(z_p7_dt2), color="#ff7f0e", lw=1.5, ls="--", label="p=7 WHFast dt/2 (temp, unlocks ~21.6 kyr)")
    ax4.plot(z_p7_c4["t_yr"] / 1e3, shift10(z_p7_c4), color="#9467bd", lw=2.0, label="p=7 Cadence 4x (FLIPS to sustained!)")
    ax4.axvline(21.3, color="k", ls="--", lw=1.0, alpha=0.7)
    ax4.set_xlim(15.0, 23.5)
    ax4.set_ylim(-3800, 500)
    ax4.set_xlabel("Time (kyr)")
    ax4.set_ylabel("Unwrapped θ(t) − θ(10 kyr) (deg)")
    ax4.set_title("V1 p=7: Separatrix Chaos Causes Cadence-4x Label Flip")
    ax4.legend(loc="lower left", fontsize=8)
    ax4.text(
        0.03, 0.25,
        "S2-V1-2 Audit:\n• p=0: 4/4 temp (IAS15 confirmed)\n• p=15: 3/3 temp\n• p=7: 1/3 flip (cadence_4x → sustained)\n  due to chaotic 11:2 separatrix crossing",
        transform=ax4.transAxes, fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#faf5ff", edgecolor="#9467bd", alpha=0.94),
    )

    fig.tight_layout()
    fig.savefig(os.path.join(S2_FIG, "fig2_v1_trajectories_and_convergence.png"))
    plt.close(fig)


def plot_fig3_i2_replay_and_fold() -> None:
    df1 = pd.read_csv(os.path.join(S2_DATA, "i2_part1_state_replay.csv"))
    df_sc = pd.read_csv(os.path.join(S2_DATA, "i2_part2_branch_scan.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.4))

    # Left: Identical-state replay across 4 integrators & 3 estimators (288 yr window)
    sub = df1[df1["t_win_yr"] == 288.0].copy()
    cfgs = ["whfast_1p25e4", "whfast_6p25e5", "ias15_1e9", "ias15_1e11"]
    cfg_lab = ["WHFast\n1.25e-4", "WHFast\n6.25e-5", "IAS15\n1e-9", "IAS15\n1e-11"]
    x = np.arange(len(cfgs))

    for seed, col, mk, offset in [("Neon", "#e45756", "o", -0.08), ("Codex", "#4c78a8", "s", +0.08)]:
        g = sub[sub["seed"] == seed].set_index("integrator_cfg").loc[cfgs]
        ax1.plot(x + offset, g["w_fft_hann"], mk + "-", color=col, ms=7, lw=1.6, label=f"{seed} w_FFT (Hann)")
        ax1.plot(x + offset, g["w_unw_ols"], "^", color=col, ms=5, alpha=0.65, label=f"{seed} w_unw / w_phasor")

    ax1.annotate(
        "Neon as_is:\nC_J = 1498.9785 (drift 1.5e-15)\na_g = 0.30940, e_free = 0.2337\nω = 0.74722 ± 6e-6 rad/yr\nψ span = 398.8° (separatrix edge)",
        xy=(1.9, 0.7472), xytext=(0.45, 0.713),
        arrowprops=dict(arrowstyle="->", color="#e45756", lw=1.2),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor="#e45756"),
    )
    ax1.annotate(
        "Codex as_is:\nC_J = 1497.8969 (drift 1.1e-15)\na_g = 0.30975, e_free = 0.2390\nω = 0.65691 ± 9e-6 rad/yr\nψ span = 243.4° (deep 11:2 island)",
        xy=(2.1, 0.6569), xytext=(0.45, 0.668),
        arrowprops=dict(arrowstyle="->", color="#4c78a8", lw=1.2),
        fontsize=8.0, bbox=dict(boxstyle="round,pad=0.3", facecolor="#f2f7ff", edgecolor="#4c78a8"),
    )
    ax1.set_xticks(x)
    ax1.set_xticklabels(cfg_lab)
    ax1.set_ylim(0.640, 0.768)
    ax1.set_ylabel("Measured Precession Rate ω (rad/yr)")
    ax1.set_title("I2 (4.3 AU, e=0.225): Invariance Across Integrators & Estimators")
    ax1.legend(loc="center right", fontsize=7.8, framealpha=0.92)

    # Right: 1D Neon->Codex branch fold across the 11:2 libration island!
    al = df_sc["alpha_neon_to_codex"].to_numpy()
    res_ag_pct = 100.0 * df_sc["short50_rel_ag"].to_numpy()
    w_long = df_sc["w_fft_288yr"].to_numpy()
    psi_sp = df_sc["psi_span_deg"].to_numpy()

    ax2_r = ax2.twinx()
    l1 = ax2.plot(al, res_ag_pct, "o-", color="#1f77b4", lw=2.0, ms=4.5, label="50-orbit short-window Δa_g / a_p (%)")
    ax2.axhline(0.0, color="#1f77b4", ls="--", lw=1.0, alpha=0.6)
    ax2.axvline(0.0, color="#e45756", ls=":", lw=1.3)
    ax2.axvline(1.0, color="#4c78a8", ls=":", lw=1.3)
    l2 = ax2_r.plot(al, w_long, "s-", color="#d62728", lw=1.8, ms=4.2, label="288-yr precession ω_FFT (rad/yr)")

    # Shade 11:2 libration island (psi_span < 420 deg)
    in_island = psi_sp < 420.0
    if np.any(in_island):
        ax2.axvspan(al[in_island][0], al[in_island][-1], color="#ffe5b4", alpha=0.35, label="11:2 libration island (ψ span < 420°)")

    ax2.text(0.00, 0.45, "Neon\n(α=0)", color="#e45756", fontweight="bold", ha="center", fontsize=8.5,
             bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#e45756", alpha=0.9))
    ax2.text(1.00, 0.45, "Codex\n(α=1)", color="#4c78a8", fontweight="bold", ha="center", fontsize=8.5,
             bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#4c78a8", alpha=0.9))
    ax2_r.annotate(
        "11:2 island center\n(ψ span = 186°,\nω_min = 0.6419)",
        xy=(0.75, 0.6419), xytext=(0.40, 0.688),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.1),
        fontsize=8.0, color="#8b0000",
    )

    ax2.set_xlabel("Interpolation Parameter α along Neon (0) → Codex (1) Line")
    ax2.set_ylabel("50-Orbit Short-Window Residual Δa_g / a_p (%)", color="#1f77b4")
    ax2_r.set_ylabel("288-yr Precession Rate ω_FFT (rad/yr)", color="#d62728")
    ax2.set_ylim(-0.85, 0.60)
    ax2_r.set_ylim(0.625, 0.812)
    ax2.set_title("11:2 Island Folds Short-Window Map Into Two Distinct Roots")
    lines = l1 + l2
    labs = [l.get_label() for l in lines]
    ax2.legend(lines, labs, loc="lower left", fontsize=8, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(S2_FIG, "fig3_i2_state_replay_and_invariants.png"))
    plt.close(fig)


def plot_fig4_i2_11to2_causality() -> None:
    df3a = pd.read_csv(os.path.join(S2_DATA, "i2_part3_11to2_controls.csv"))
    df3b = pd.read_csv(os.path.join(S2_DATA, "i2_part3_psi_phase_sweep.csv"))
    zmig = np.load(os.path.join(S2_TS, "i2_migrating_p0_psi_zoom.npz"))

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.2, 5.0))

    # Left: 3-radius non-resonant bracketing curves (converged e in [0.10, 0.20])
    styles = {
        "ref_inner_nonres": ("ref_inner (0.1008 AU, non-res)", "#2ca02c", "^-"),
        "target_11to2": ("target_11to2 (0.099606 AU, 11:2)", "#d62728", "o-"),
        "ref_outer_nonres": ("ref_outer (0.0984 AU, non-res)", "#1f77b4", "s-"),
    }
    for rlab, (txt, col, sty) in styles.items():
        g = df3a[df3a["radius_label"] == rlab].sort_values("e_target")
        g_ok = g[g["e_target"] <= 0.201]
        w10 = float(g_ok[np.isclose(g_ok["e_target"], 0.10)]["w_fft_hann"].iloc[0])
        rel = 100.0 * (g_ok["w_fft_hann"].to_numpy() / w10 - 1.0)
        ax1.plot(g_ok["e_target"], rel, sty, color=col, lw=2.0, ms=6, label=txt)
    ax1.axhline(0.0, color="k", lw=0.7, alpha=0.5)
    ax1.annotate(
        "Localized 11:2 notch:\nψ locks (199°–251°)\nONLY at 0.099606 AU!",
        xy=(0.20, -1.77), xytext=(0.112, -1.65),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.3),
        fontsize=8.2, fontweight="bold", color="#d62728",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor="#d62728"),
    )
    ax1.set_xlabel("Target Free Eccentricity e_free (Converged Range)")
    ax1.set_ylabel("Δω_FFT / ω_FFT(e=0.10) (%)")
    ax1.set_title("(A) 3-Radius Non-Resonant Bracketing Control")
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    # Middle: 4-phase psi_0 spread on log scale
    radii_ord = ["ref_inner_nonres", "target_11to2", "ref_outer_nonres"]
    r_short = ["ref_inner\n0.1008", "target 11:2\n0.099606", "ref_outer\n0.0984"]
    x = np.arange(3)
    w_bar = 0.34
    sp175, sp200 = [], []
    for rlab in radii_ord:
        for ev, lst in [(0.175, sp175), (0.200, sp200)]:
            g = df3b[(df3b["radius_label"] == rlab) & np.isclose(df3b["e_target"], ev)]
            lst.append(float(g["w_fft_hann"].max() - g["w_fft_hann"].min()))

    b1 = ax2.bar(x - w_bar / 2, sp175, width=w_bar, color="#4c78a8", edgecolor="k", lw=0.8, label="e = 0.175")
    b2 = ax2.bar(x + w_bar / 2, sp200, width=w_bar, color="#e45756", edgecolor="k", lw=0.8, label="e = 0.200")
    ax2.set_yscale("log")
    ax2.set_ylim(3e-5, 0.70)
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h * 1.22, f"{h:.4f}", ha="center", va="bottom", fontsize=7.6)
    ax2.text(
        0.50, 0.87, "75×–300× causal phase splitting at 11:2 target!",
        transform=ax2.transAxes, ha="center", fontsize=8.0, fontweight="bold", color="#b22222",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff0f0", edgecolor="#b22222", alpha=0.96),
    )
    ax2.set_xticks(x)
    ax2.set_xticklabels(r_short)
    ax2.set_ylabel("4-Phase ψ₀ Precession Spread Δω (rad/yr)")
    ax2.set_title("(B) 4-Phase ψ₀ Spread Across All 3 Radii")
    ax2.legend(loc="lower right", fontsize=8.2)

    # Right: Migrating 4-body I2 p=0 zoom across a_b = 0.099606 AU (t=2800..3100 yr)
    tz = zmig["t_zoom"]
    psi_cyc = (zmig["psi_zoom_unw_deg"] - zmig["psi_zoom_unw_deg"][0]) / 360.0
    ez = zmig["e_zoom"]
    # 2-yr rolling mean of e to show clean secular trend without obscuring psi(t)
    w_sm = 50
    e_sm = np.convolve(ez, np.ones(w_sm) / w_sm, mode="valid")
    t_sm = tz[w_sm // 2 : w_sm // 2 + len(e_sm)]

    ax3_r = ax3.twinx()
    ax3_r.fill_between(tz, np.maximum(0.0, ez), color="#ff7f0e", alpha=0.14, zorder=1)
    l2 = ax3_r.plot(t_sm, e_sm, color="#e66101", lw=2.0, zorder=2, label="2-yr mean e(t) (faint: osc. envelope)")
    l1 = ax3.plot(tz, psi_cyc, color="#1f77b4", lw=2.0, zorder=4, label="Inner ψ(t) = 11λ_p−2λ_b−9ϖ_p (cycles)")
    ax3.axvline(2931.2, color="k", ls="--", lw=1.0, alpha=0.7, zorder=3)
    ax3_r.set_ylim(0.0, 0.085)
    ax3.set_ylim(-145, 22)
    ax3.text(
        0.03, 0.04,
        "Migrating I2 p=0 (IAS15): crosses a_b=0.099606 at e≈0.02;\nψ circulates −91.6 cycles in 300 yr (NO 11:2 libration!)",
        transform=ax3.transAxes, fontsize=7.6, zorder=10,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#1f77b4", alpha=0.96),
    )
    ax3.set_xlabel("Time t (yr) across a_b = 0.099606 AU")
    ax3.set_ylabel("Unwrapped Inner Angle ψ(t) (cycles)", color="#1f77b4")
    ax3_r.set_ylabel("Planet Eccentricity e(t)", color="#e66101")
    ax3.set_title("(C) Migrating 4-Body I2 p=0: No 11:2 Libration")
    lines = l1 + l2
    ax3.legend(lines, [l.get_label() for l in lines], loc="upper right", fontsize=7.4, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(os.path.join(S2_FIG, "fig4_i2_11to2_causality_controls.png"))
    plt.close(fig)


def write_run_log_and_summary() -> None:
    metas = {}
    for name in ("v1_ode_meta.json", "v1_4body_main_meta.json", "v1_4body_conv_meta.json", "i2_mechanism_meta.json"):
        p = os.path.join(S2_DATA, name)
        with open(p) as f:
            metas[name] = json.load(f)
    total_sec = sum(float(m["wall_sec"]) for m in metas.values())
    with open(os.path.join(S2_DATA, "v1_scoring_summary.json")) as f:
        scoring = json.load(f)
    with open(os.path.join(S2_DATA, "v1_surface_audit.json")) as f:
        saudit = json.load(f)

    run_log = {
        "stage": "Round-05-Stage-2-Neon-Independent",
        "prereg_version": PREREG_S2_VERSION,
        "budget_cap_min": 24.0,
        "early_stop_margin_min": 4.0,
        "actual_wall_sec": total_sec,
        "actual_wall_min": total_sec / 60.0,
        "budget_within_cap": bool(total_sec / 60.0 <= 24.0),
        "unrun_items": [],
        "stage_timings_sec": {k: float(v["wall_sec"]) for k, v in metas.items()},
        "v1_surface_audit_counts": {
            "n_total": saudit["n_total_knots"],
            "n_missing_raw": saudit["n_missing_raw"],
            "n_internal_interp": saudit["n_internal_interp"],
            "n_trailing_extrap": saudit["n_trailing_extrap"],
        },
        "v1_scoring_summary": scoring,
    }
    with open(os.path.join(S2_DATA, "run_log_r5s2.json"), "w") as f:
        json.dump(run_log, f, indent=2)

    # Human-readable summary tables
    df_v1s = pd.read_csv(os.path.join(S2_DATA, "v1_summary_table.csv"))
    df_cc = pd.read_csv(os.path.join(S2_DATA, "v1_convergence_comparison.csv"))
    df_p1 = pd.read_csv(os.path.join(S2_DATA, "i2_part1_state_replay.csv"))
    df_p2 = pd.read_csv(os.path.join(S2_DATA, "i2_part2_longwindow_rematch.csv"))
    df_p3a = pd.read_csv(os.path.join(S2_DATA, "i2_part3_11to2_controls.csv"))
    df_p3b = pd.read_csv(os.path.join(S2_DATA, "i2_part3_psi_phase_sweep.csv"))

    lines = [
        f"Round 05 Stage 2 (Neon Independent) — Summary Tables ({PREREG_S2_VERSION})",
        f"Total Compute Wall Time: {total_sec:.1f} s ({total_sec/60.0:.2f} min / 24.0 min cap)",
        "",
        "=== 1. V1 (4.0 AU) 16-Phase Model Comparison ===",
        df_v1s.to_string(index=False),
        "",
        "=== 2. V1 Convergence Checks (p=0, 7, 15) ===",
        df_cc.to_string(index=False),
        "",
        "=== 3. I2 Part 1: Exact State Replay at t_win=288 yr ===",
        df_p1[df_p1["t_win_yr"] == 288.0][
            ["seed", "integrator_cfg", "C_J_0", "C_J_max_rel_drift", "a_g", "e_free_derot", "w_fft_hann", "w_unw_ols", "w_phasor_fit", "psi_span_deg"]
        ].to_string(index=False),
        "",
        "=== 4. I2 Part 2: Long-Window (100 yr) Rematching ===",
        df_p2[
            ["case_label", "converged_long", "long_err_ag_rel", "long_err_e_vec", "C_J_0", "a_g_288yr", "e_free_288yr", "w_fft_288yr", "psi_span_288yr_deg"]
        ].to_string(index=False),
        "",
        "=== 5. I2 Part 3A: 3-Radius Bracketing Control ===",
        df_p3a[
            ["radius_label", "a_b", "e_target", "short50_res_ag_rel", "short50_res_e", "w_fft_hann", "psi_span_deg", "psi_net_cycles"]
        ].to_string(index=False),
        "",
        "=== 6. I2 Part 3B: 4-Phase psi_0 Sweep ===",
        df_p3b[
            ["radius_label", "e_target", "lambda_b0_deg", "C_J_0", "w_fft_hann", "psi_span_deg"]
        ].to_string(index=False),
    ]
    with open(os.path.join(S2_DATA, "summary_tables_r5s2.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Generated 4 figures, run_log_r5s2.json (total {total_sec/60.0:.2f} min), and summary_tables_r5s2.txt.", flush=True)


if __name__ == "__main__":
    plot_fig1_v1_summary()
    plot_fig2_v1_trajectories_and_surface()
    plot_fig3_i2_replay_and_fold()
    plot_fig4_i2_11to2_causality()
    write_run_log_and_summary()
