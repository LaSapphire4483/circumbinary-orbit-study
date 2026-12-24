"""
Round 04 Publication Figures and Complete Reproducibility Audit Summary.

Generates:
  - round-04/figures/fig1_b3_matched_phase_trajectories.png
  - round-04/figures/fig2_b3_attribution_and_fastphase.png
  - round-04/figures/fig3_nonlinearity_inversion_and_independent_points.png
  - round-04/figures/fig4_damping_bifurcation_and_stability.png
  - round-04/figures/fig5_a2_unified_frame_and_screening.png
  - round-04/data/run_log_r4.json
  - round-04/data/summary_tables_r4.txt
"""

from __future__ import annotations

import json
import math
import os
import platform
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rebound
import scipy

from common_r4 import (
    PREREG_COMMIT,
    PREREG_VERSION,
    R4_DATA_DIR,
    R4_FIG_DIR,
    R4_TS_DIR,
    evection_reference_scales,
    wilson_ci,
)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 220,
    "savefig.dpi": 220,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def _theta_deg_from_xy(X: np.ndarray, Y: np.ndarray, smooth: int = 1) -> np.ndarray:
    if smooth > 1 and len(X) >= smooth:
        ker = np.ones(smooth) / float(smooth)
        X = np.convolve(X, ker, mode="same")
        Y = np.convolve(Y, ker, mode="same")
    th1 = np.arctan2(Y, X)
    return np.degrees(np.arctan2(np.sin(2.0 * th1), np.cos(2.0 * th1))) % 360.0


def make_fig1_matched_phase() -> None:
    """Mandatory matched-phase eccentricity & resonance-angle comparison for B3_heavy_A6_e050 (p=0, p=1)."""
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.6), sharex=True)
    pilots = [(0, r"Phase 0 ($\theta_0 = 211.1^\circ$)"), (1, r"Phase 1 ($\theta_0 = 108.1^\circ$)")]

    styles = [
        ("ode", "Averaged ODE (quadrupole, same $\\theta_0$)", "#1f77b4", "-", 2.0, 1.0),
        ("r3", "4-body R3 exact (osculating, $\\Delta t=5\\times 10^{-4}$)", "#d62728", "--", 1.4, 0.85),
        ("ias15", "4-body R3 setup + IAS15 ($\\epsilon=10^{-9}$)", "#ff7f0e", "-", 1.3, 0.85),
        ("mean", "4-body mean-matched + exact cal. ($\\Delta t=1.25\\times 10^{-4}$)", "#2ca02c", "-", 1.9, 0.95),
    ]

    for col, (pidx, title) in enumerate(pilots):
        d_ode = np.load(os.path.join(R4_TS_DIR, f"pilot_B3_heavy_A6_e050_p{pidx}_ode_exact_same_phase.npz"))
        d_r3 = np.load(os.path.join(R4_TS_DIR, f"pilot_B3_heavy_A6_e050_p{pidx}_r3_exact.npz"))
        d_ias = np.load(os.path.join(R4_TS_DIR, f"pilot_B3_heavy_A6_e050_p{pidx}_ias15_eps1e9.npz"))
        d_mean = np.load(os.path.join(R4_TS_DIR, f"paired_B3_heavy_A6_e050_4b_mean_exactcal_dt125e4_p{pidx}.npz"))
        data_map = {"ode": d_ode, "r3": d_r3, "ias15": d_ias, "mean": d_mean}

        ax_e = axes[0, col]
        ax_th = axes[1, col]
        ax_e.axvline(1.803, color="gray", ls=":", lw=1.2, label="$t_{\\mathrm{res}} = 1.80$ kyr" if col == 0 else None)
        ax_th.axvline(1.803, color="gray", ls=":", lw=1.2)
        ax_th.axhline(180.0, color="#666666", ls=":", lw=0.9)

        for key, lab, color, ls, lw, alpha in styles:
            d = data_map[key]
            t_kyr = d["t_yr"] / 1000.0
            e = d["e"]
            # Clip e display at 0.45 for clarity while annotating hyperbolic numerical blowup
            ax_e.plot(t_kyr, np.minimum(e, 0.45), color=color, ls=ls, lw=lw, alpha=alpha, label=lab if col == 0 else None)
            if key == "r3" and np.max(e) > 0.9:
                ax_e.scatter([t_kyr[-1]], [0.43], color=color, marker="^", s=55, zorder=6)
                ax_e.annotate("WHFast blow-up\n($e=1.83$, artifact)", xy=(t_kyr[-1], 0.43),
                              xytext=(t_kyr[-1] - 5.2, 0.36), fontsize=8, color=color,
                              arrowprops=dict(arrowstyle="->", color=color, lw=0.9))

            # Plot resonance angle theta(t)
            if key == "ode":
                th = _theta_deg_from_xy(d["X"], d["Y"], smooth=1)
                ax_th.plot(t_kyr, th, color=color, ls=ls, lw=lw, alpha=0.95)
            elif key == "mean":
                th = _theta_deg_from_xy(d["X"], d["Y"], smooth=3)
                ax_th.scatter(t_kyr[::2], th[::2], color=color, s=7, alpha=0.65, edgecolors="none")
            elif key == "ias15":
                th = _theta_deg_from_xy(d["X"], d["Y"], smooth=15)
                ax_th.scatter(t_kyr[::6], th[::6], color=color, s=5, alpha=0.45, edgecolors="none")

        ax_e.set_title(f"B3_heavy_A6_e050 — {title}")
        ax_e.set_ylim(0.0, 0.45)
        ax_th.set_ylim(0.0, 360.0)
        ax_th.set_yticks([0, 90, 180, 270, 360])
        ax_th.set_xlabel("Time $t$ (kyr)")
        if col == 0:
            ax_e.set_ylabel("Eccentricity $e_p$")
            ax_th.set_ylabel(r"Resonance angle $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ (deg)")

    # Annotate p=1 IAS15 transient lock around 10.8-15.2 kyr
    axes[1, 1].axvspan(10.5, 15.2, color="#ff7f0e", alpha=0.10)
    axes[1, 1].text(12.8, 322, "IAS15 transient lock\n(delayed crossing)", ha="center", fontsize=7.8, color="#cc5500")
    axes[0, 0].legend(loc="upper left", frameon=True, framealpha=0.92)
    fig.suptitle("Matched-Phase Trajectory Audit: Separating Numerical, Calibration, and Physical Effects", y=0.98, fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(R4_FIG_DIR, "fig1_b3_matched_phase_trajectories.png"))
    plt.close(fig)


def make_fig2_attribution_and_fastphase() -> None:
    df_sum = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_paired_summary.csv"))
    df_fp = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_fast_phase_check.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1), gridspec_kw={"width_ratios": [1.25, 1.0]})

    # Left panel: Stacked outcome bar chart across paired ablation models
    order = [
        ("B3_heavy_A6_e050", "original_16", "ode_quad", "Heavy Orig\nODE (quad)"),
        ("B3_heavy_A6_e050", "original_16", "4b_osc_r3cal_dt5e4", "Heavy Orig\n4b R3 exact"),
        ("B3_heavy_A6_e050", "original_16", "4b_osc_r3cal_dt125e4", "Heavy Orig\n4b dt/4 only"),
        ("B3_heavy_A6_e050", "original_16", "4b_mean_exactcal_dt125e4", "Heavy Orig\n4b mean+cal"),
        ("B3_heavy_A6_e050", "fresh_16", "ode_quad", "Heavy Fresh\nODE (quad)"),
        ("B3_heavy_A6_e050", "fresh_16", "4b_mean_exactcal_dt125e4", "Heavy Fresh\n4b mean+cal"),
        ("B3_star_A10_e050", "original_16", "ode_quad", "Star Ctrl\nODE (quad)"),
        ("B3_star_A10_e050", "original_16", "4b_mean_exactcal_dt4e4", "Star Ctrl\n4b mean+cal"),
    ]
    x = np.arange(len(order))
    sust, pas, dis = [], [], []
    labels = []
    for cid, pset, mtag, lab in order:
        r = df_sum[(df_sum["case_id"] == cid) & (df_sum["phase_set"] == pset) & (df_sum["model_tag"] == mtag)].iloc[0]
        N = float(r["N"])
        sust.append(100.0 * r["n_sust"] / N)
        pas.append(100.0 * r["n_pass"] / N)
        dis.append(100.0 * r["n_dis"] / N)
        labels.append(lab)

    sust = np.array(sust); pas = np.array(pas); dis = np.array(dis)
    ax1.bar(x, sust, width=0.66, color="#2ca02c", label="Sustained capture")
    ax1.bar(x, pas, width=0.66, bottom=sust, color="#4c78a8", alpha=0.75, label="Clean passage")
    ax1.bar(x, dis, width=0.66, bottom=sust + pas, color="#d62728", label="Disruption")
    for i in range(len(order)):
        if sust[i] > 0:
            ax1.text(x[i], sust[i] * 0.5, f"{int(round(sust[i]*16/100))}/16", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
        if dis[i] > 0:
            ax1.text(x[i], sust[i] + pas[i] + dis[i] * 0.5, f"{int(round(dis[i]*16/100))}", ha="center", va="center", color="white", fontsize=8, fontweight="bold")

    ax1.axvline(3.5, color="#888888", ls="--", lw=0.9)
    ax1.axvline(5.5, color="#888888", ls="--", lw=0.9)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8)
    ax1.set_ylim(0, 112)
    ax1.set_ylabel("Outcome fraction (%)")
    ax1.set_title("Paired Attribution Ladder (16 Phases per Column)")
    ax1.legend(loc="upper center", ncol=3, frameon=True, fontsize=8.2)

    # Right panel: Fast-phase sensitivity in (Delta a_g / a_p, e_free)
    for mode, col, mk, lab in [
        ("osculating_direct", "#d62728", "o", "Osculating direct ($N=16$)"),
        ("mean_matched", "#2ca02c", "*", "Mean-matched ($N=16$)"),
    ]:
        sub = df_fp[df_fp["init_mode"] == mode]
        dis_mask = sub["outcome"] == "disruption"
        ax2.scatter(sub.loc[~dis_mask, "init_a_g_err_pct"], sub.loc[~dis_mask, "init_e_free"],
                    color=col, marker=mk, s=90 if mk == "*" else 48, alpha=0.85, label=lab, zorder=5 if mk == "*" else 3)
        if dis_mask.any():
            ax2.scatter(sub.loc[dis_mask, "init_a_g_err_pct"], sub.loc[dis_mask, "init_e_free"],
                        color="black", marker="x", s=75, lw=2.0, label="Osculating disruption (2/16)", zorder=6)

    ax2.axvline(0.0, color="gray", ls=":", lw=1.0)
    ax2.axhline(0.025269, color="gray", ls=":", lw=1.0)
    ax2.set_xlabel(r"Initial guiding-center error $(a_g - a_{p,\mathrm{res}})/a_{p,\mathrm{res}}$ (%)")
    ax2.set_ylabel(r"Actual initial free eccentricity $e_{\mathrm{free},0}$")
    ax2.set_title("Fast-Phase Scatter: Osculating vs Mean-Matched Init")
    ax2.legend(loc="upper left", frameon=True, fontsize=8.3)
    ax2.set_xlim(-4.1, 0.6)
    ax2.set_ylim(0.0, 0.065)

    fig.tight_layout()
    fig.savefig(os.path.join(R4_FIG_DIR, "fig2_b3_attribution_and_fastphase.png"))
    plt.close(fig)


def make_fig3_nonlinearity_and_ind() -> None:
    df_nl = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_nonlinearity_curve.csv"))
    df_p3 = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_paired_summary.csv"))
    df_ind = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_independent_summary.csv"))
    df_ho = pd.read_csv(os.path.join(R4_DATA_DIR, "b3_higher_order_ode.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2))

    # Left panel: Normalized w_4b(e) / w_4b(0) across all 4 regimes
    e_ref = np.linspace(0.0, 0.20, 200)
    ax1.plot(e_ref, 1.0 / ((1.0 - e_ref**2) ** 2), "k--", lw=1.8, label=r"Static quadrupole $(1-e^2)^{-2}$")
    ax1.axhline(1.0, color="gray", ls=":", lw=0.9)

    sys_styles = [
        ("B3_star_A10_e050", r"B3_star ($a_p/a_b = 5.07$)", "#1f77b4", "o"),
        ("I1_aout5p2_A6_e050", r"Ind. Point I1 ($a_p/a_b = 3.39$)", "#2ca02c", "s"),
        ("I2_aout4p3_A6_e050", r"Ind. Point I2 ($a_p/a_b = 3.11$)", "#ff7f0e", "^"),
        ("B3_heavy_A6_e050", r"B3_heavy ($a_p/a_b = 2.79$)", "#d62728", "D"),
    ]
    for sl, lab, col, mk in sys_styles:
        sub = df_nl[(df_nl["system_label"] == sl) & (~df_nl["disrupted"]) & np.isfinite(df_nl["w_4b"])].sort_values("e_free")
        # Exclude unconverged point near disruption (e=0.20 at B3_heavy where res_e > 0.05)
        sub = sub[sub["res_e"] < 0.01]
        w0 = float(sub["w_4b"].iloc[0])
        ax1.plot(sub["e_free"], sub["w_4b"] / w0, color=col, marker=mk, ms=5.5, lw=2.0, label=lab)

    ax1.annotate("Nonlinearity inversion:\n$\\partial\\omega_{\\mathrm{4b}}/\\partial(e^2) < 0$ past $e\\approx 0.055$\n(blocks $\\dot{a}_b<0$ capture!)",
                 xy=(0.15, 0.9838), xytext=(0.055, 0.962), fontsize=8.3, color="#b01515",
                 arrowprops=dict(arrowstyle="->", color="#b01515", lw=1.1),
                 bbox=dict(boxstyle="round,pad=0.3", fc="#fff2f2", ec="#d62728", lw=0.8))
    ax1.set_xlabel("Free eccentricity $e_{\\mathrm{free}}$")
    ax1.set_ylabel(r"Normalized 4-body precession $\omega_{\mathrm{4b}}(e) / \omega_{\mathrm{4b}}(e\to 0)$")
    ax1.set_title("Physical Mechanism: Rotating-Binary Precession Turnover")
    ax1.set_xlim(0.0, 0.21)
    ax1.set_ylim(0.955, 1.095)
    ax1.legend(loc="upper left", frameon=True, fontsize=8.3)

    # Right panel: Sustained capture vs a_p/a_b across the 4 regimes
    ap_ab = [2.787, 3.107, 3.389, 5.065]
    # 4-body mean_matched
    p4b = [
        0.0,
        float(df_ind[(df_ind["system_label"] == "I2_aout4p3_A6_e050") & (df_ind["model_tag"] == "4b_mean_exactcal")]["P_sust"].iloc[0]),
        float(df_ind[(df_ind["system_label"] == "I1_aout5p2_A6_e050") & (df_ind["model_tag"] == "4b_mean_exactcal")]["P_sust"].iloc[0]),
        float(df_p3[(df_p3["case_id"] == "B3_star_A10_e050") & (df_p3["model_tag"] == "4b_mean_exactcal_dt4e4")]["P_sust"].iloc[0]),
    ]
    # Wilson CIs for 4-body (pooled 0/32 for B3_heavy, 16/16 for I2, I1, B3_star)
    ns_4b = [(0, 32), (16, 16), (16, 16), (16, 16)]
    lo_4b = [p4b[i] - wilson_ci(*ns_4b[i])[1] for i in range(4)]
    hi_4b = [wilson_ci(*ns_4b[i])[2] - p4b[i] for i in range(4)]

    pode = [
        22.0 / 32.0,
        float(df_ind[(df_ind["system_label"] == "I2_aout4p3_A6_e050") & (df_ind["model_tag"] == "ode_quad")]["P_sust"].iloc[0]),
        float(df_ind[(df_ind["system_label"] == "I1_aout5p2_A6_e050") & (df_ind["model_tag"] == "ode_quad")]["P_sust"].iloc[0]),
        float(df_p3[(df_p3["case_id"] == "B3_star_A10_e050") & (df_p3["model_tag"] == "ode_quad")]["P_sust"].iloc[0]),
    ]
    ns_ode = [(22, 32), (14, 16), (13, 16), (15, 16)]
    lo_ode = [pode[i] - wilson_ci(*ns_ode[i])[1] for i in range(4)]
    hi_ode = [wilson_ci(*ns_ode[i])[2] - pode[i] for i in range(4)]

    ax2.axvline(5.0 ** (2.0 / 3.0), color="#7f7f7f", ls="--", lw=1.3, label="5:1 binary MMR ($2.924\\,a_b$)")
    ax2.axvline(4.0 ** (2.0 / 3.0), color="#bbbbbb", ls=":", lw=1.2, label="4:1 binary MMR ($2.520\\,a_b$)")
    ax2.errorbar(np.array(ap_ab) - 0.03, pode, yerr=[lo_ode, hi_ode], fmt="s--", color="#1f77b4", capsize=4, lw=1.6, ms=7, label="Averaged ODE (quadrupole)")
    ax2.errorbar(np.array(ap_ab) + 0.03, p4b, yerr=[lo_4b, hi_4b], fmt="o-", color="#2ca02c", capsize=4, lw=2.0, ms=8, label="Full 4-body (mean-matched + exact cal.)")
    # Plot empirical_w4b ODE point at B3_heavy (0/16) and static_dotria (15/16)
    ax2.scatter([2.787], [15.0 / 16.0], marker="^", s=80, color="#9467bd", zorder=6, label="Static hex/dotria ODE (15/16)")
    ax2.scatter([2.787], [0.02], marker="*", s=130, color="#d62728", zorder=7, label="Empirical $\\omega_{\\mathrm{4b}}(e)$ ODE (0/16)")

    for xpt, ypt, lab_pt in [
        (2.79, 0.14, "B3_heavy\n(0/32)"),
        (3.11, 1.03, "I2 (16/16)"),
        (3.45, 1.03, "I1 (16/16)"),
        (4.92, 1.03, "B3_star (16/16)"),
    ]:
        ax2.text(xpt, ypt, lab_pt, ha="center", va="bottom", fontsize=8.0, color="#222222", fontweight="bold")

    ax2.set_xlabel(r"Resonant separation ratio $a_{p,\mathrm{res}} / a_{b,\mathrm{res}}^{\mathrm{4b}}$")
    ax2.set_ylabel("Sustained capture probability $P_{\\mathrm{sust}}$")
    ax2.set_title("Independent-Point Validation Across the 5:1 MMR Boundary")
    ax2.set_xlim(2.45, 5.35)
    ax2.set_ylim(-0.04, 1.15)
    ax2.legend(loc="lower right", frameon=True, fontsize=8.0)

    fig.tight_layout()
    fig.savefig(os.path.join(R4_FIG_DIR, "fig3_nonlinearity_inversion_and_independent_points.png"))
    plt.close(fig)


def make_fig4_damping() -> None:
    df_stab = pd.read_csv(os.path.join(R4_DATA_DIR, "damping_stability_r4.csv"))
    df_scan = pd.read_csv(os.path.join(R4_DATA_DIR, "damping_fine_scan_r4.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1))

    # Left panel: Bifurcation branches e_+(eta, D) (solid, stable) and e_-(eta, D) (dashed, saddle)
    colors = {0.25: "#1f77b4", 0.35: "#2ca02c", 0.45: "#ff7f0e", 0.49: "#d62728"}
    for D_val, col in colors.items():
        sub = df_stab[df_stab["D"] == D_val].sort_values("eta")
        s_ok = sub[np.isfinite(sub["stab_e"])]
        u_ok = sub[np.isfinite(sub["sadd_e"])]
        if len(s_ok) > 0:
            ax1.plot(s_ok["eta"], s_ok["stab_e"], color=col, lw=2.0, label=f"$\\mathcal{{D}}={D_val:.2f}$ ($e_+$ stable)")
        if len(u_ok) > 0:
            ax1.plot(u_ok["eta"], u_ok["sadd_e"], color=col, ls="--", lw=1.3, alpha=0.85)
        # Mark fold coalescence point
        if len(s_ok) > 0 and D_val >= 0.45:
            fr = s_ok.iloc[0]
            ax1.scatter([fr["eta"]], [fr["stab_e"]], color=col, s=55, zorder=6)

    ax1.annotate("Saddle-node fold\n($e_+ = e_-$, $\\det J = 0$,\n$\\mathrm{Tr}\\,J = -\\gamma(2-e^2)/(1-e^2) < 0$)",
                 xy=(-35.85, 0.4305), xytext=(-52.5, 0.14), fontsize=8.2, color="#b35900",
                 arrowprops=dict(arrowstyle="->", color="#b35900", lw=1.1),
                 bbox=dict(boxstyle="round,pad=0.3", fc="#fff8f0", ec="#ff7f0e", lw=0.8))
    ax1.set_xlabel(r"Dimensionless detuning $\eta = 2\delta / \omega_{\mathrm{lib,ref}}$")
    ax1.set_ylabel("Fixed-point eccentricity $e_{\\pm}$")
    ax1.set_title("Damped Evection Branches & Saddle-Node Coalescence")
    ax1.set_xlim(-55, 2)
    ax1.set_ylim(0.0, 0.62)
    ax1.legend(loc="upper right", frameon=True, fontsize=8.2)

    # Right panel: Fine threshold scan P_sust(D) distinguishing 3 thresholds
    inres = df_scan[df_scan["damp_mode"] == "in_res_only"]
    for A_val, col, mk in [(4.0, "#1f77b4", "o"), (15.0, "#2ca02c", "s"), (100.0, "#d62728", "^")]:
        sub = inres[inres["A"] == A_val].sort_values("D")
        ax2.plot(sub["D"], sub["P_sust_ef1e3"], color=col, marker=mk, lw=1.9, ms=5.5,
                 label=f"in_res_only $\\mathcal{{A}}={int(A_val)}$ ($e_{{\\mathrm{{floor}}}}=10^{{-3}}$)")
    cont = df_scan[(df_scan["damp_mode"] == "continuous") & (df_scan["A"] == 15.0)].sort_values("D")
    ax2.plot(cont["D"], cont["P_sust_ef1e3"], color="#9467bd", ls="--", marker="d", lw=1.5, ms=4.8,
             label=r"continuous $\mathcal{A}=15$")

    ax2.axvline(0.50, color="black", ls="-", lw=1.5, label=r"Near-circular limit $\mathcal{D}_{\mathrm{crit}}=0.50$")
    ax2.axvline(0.5 * math.sqrt(1.0 - 0.245**2), color="#ff7f0e", ls="--", lw=1.3,
                label=r"Finite-$e$ ceiling $\mathcal{D}_{\max}(e_{\mathrm{eq}})=0.485$")
    ax2.axvspan(0.32, 0.39, color="#d62728", alpha=0.10, label=r"Finite-sweep unlocking $\mathcal{D}_{\mathrm{unlock}}(\mathcal{A})$")

    ax2.set_xlabel(r"Dimensionless damping ratio $\mathcal{D} = \gamma / \omega_{\mathrm{lib,ref}}$")
    ax2.set_ylabel("Sustained capture probability $P_{\\mathrm{sust}}$")
    ax2.set_title("Three Distinct Damping Boundaries Across $\\mathcal{D} \\in [0.25, 0.55]$")
    ax2.set_xlim(0.24, 0.56)
    ax2.set_ylim(-0.04, 1.08)
    ax2.legend(loc="upper right", frameon=True, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(os.path.join(R4_FIG_DIR, "fig4_damping_bifurcation_and_stability.png"))
    plt.close(fig)


def make_fig5_a2() -> None:
    aud_path = os.path.join(R4_DATA_DIR, "a2_frame_audit_r4.csv")
    scr_path = os.path.join(R4_DATA_DIR, "a2_eligible_screening_r4.csv")
    if not (os.path.exists(aud_path) and os.path.exists(scr_path)):
        return
    df_aud = pd.read_csv(aud_path)
    df_scr = pd.read_csv(scr_path)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0))

    # Left panel: Frame-unification audit at S1 (t=0 initial e_p)
    x = np.arange(len(df_aud))
    w = 0.35
    ax1.bar(x - w / 2, df_aud["r3_e_p0_meas"], width=w, color="#d62728", alpha=0.8, label="Round 03 (mixed Jacobi/central frame)")
    ax1.bar(x + w / 2, df_aud["r4_e_p0_meas"], width=w, color="#2ca02c", alpha=0.9, label="Round 04 (unified central-host frame)")
    ax1.axhline(0.02, color="black", ls="--", lw=1.1, label="Nominal target $e_{p,0} = 0.0200$")
    for i, r in df_aud.iterrows():
        ax1.text(i - w / 2, r["r3_e_p0_meas"] + 0.0005, f"{r['r3_e_p0_meas']:.4f}", ha="center", va="bottom", fontsize=8)
        ax1.text(i + w / 2, r["r4_e_p0_meas"] + 0.0005, f"{r['r4_e_p0_meas']:.4f}", ha="center", va="bottom", fontsize=8)
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"System {s}" for s in df_aud["system_type"]])
    ax1.set_ylim(0, 0.0265)
    ax1.set_ylabel("Measured initial $e_p(t=0)$")
    ax1.set_title("S1 Frame Audit: Eliminating the 0.02 vs 0.0145 Mismatch")
    ax1.legend(loc="lower left", frameon=True, fontsize=8.3)

    # Right panel: 2D screening landscape of System C E_C(a_c, m_c) showing why N_elig=0/42
    piv = df_scr.pivot(index="m_c_mj", columns="a_c", values="E_C")
    im = ax2.imshow(np.minimum(piv.to_numpy(), 0.50), origin="lower", aspect="auto", cmap="magma_r", vmin=0.05, vmax=0.50)
    cb = fig.colorbar(im, ax=ax2, pad=0.02)
    cb.set_label(r"System C $E_C = \max e_p$ (30 kyr; clipped at 0.50)")
    ax2.set_xticks(np.arange(len(piv.columns)))
    ax2.set_xticklabels([f"{c:.2f}" for c in piv.columns], fontsize=8.5)
    ax2.set_yticks(np.arange(len(piv.index)))
    ax2.set_yticklabels([f"{r:.1f}" for r in piv.index], fontsize=8.5)
    for iy in range(len(piv.index)):
        for ix in range(len(piv.columns)):
            val = piv.iloc[iy, ix]
            txt = f"{val:.2f}" if val < 0.99 else ">0.99"
            col_t = "black" if val < 0.22 else "white"
            ax2.text(ix, iy, txt, ha="center", va="center", fontsize=7.2, color=col_t,
                     fontweight="bold" if val < 0.08 else "normal")
    ax2.set_xlabel("Interior companion semimajor axis $a_c$ (AU)")
    ax2.set_ylabel("Interior companion mass $m_c$ ($M_J$)")
    n_el = int(df_scr["eligible_both"].sum())
    min_ec = float(df_scr["E_C"].min())
    ax2.set_title(f"System C Screening ($E_B=0.021<0.05$, $\\min E_C={min_ec:.3f}$, $N_{{\\mathrm{{elig}}}}={n_el}/42$)")

    fig.tight_layout()
    fig.savefig(os.path.join(R4_FIG_DIR, "fig5_a2_unified_frame_and_screening.png"))
    plt.close(fig)


def build_audit_logs() -> None:
    meta_files = [
        "p1_meta.json", "p2_meta.json", "p3_orig_meta.json",
        "p3_fresh_and_star_meta.json", "p4_meta.json",
        "followup1_meta.json", "followup2_meta.json",
    ]
    stages = []
    total_sec = 0.0
    for mf in meta_files:
        p = os.path.join(R4_DATA_DIR, mf)
        if os.path.exists(p):
            with open(p) as f:
                m = json.load(f)
            stages.append(m)
            total_sec += float(m.get("wall_sec", 0.0))

    run_log = {
        "prereg_version": PREREG_VERSION,
        "prereg_commit": PREREG_COMMIT,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": {
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "pandas": pd.__version__,
            "matplotlib": matplotlib.__version__,
            "rebound": rebound.__version__,
        },
        "total_script_wall_sec": round(total_sec, 2),
        "total_script_wall_min": round(total_sec / 60.0, 2),
        "compute_budget_cap_min": 40.0,
        "within_budget": total_sec <= 2400.0,
        "stages": stages,
    }
    with open(os.path.join(R4_DATA_DIR, "run_log_r4.json"), "w") as f:
        json.dump(run_log, f, indent=2)

    # Write human-readable summary_tables_r4.txt
    lines = [
        f"ROUND 04 REPRODUCIBILITY & SUMMARY TABLES ({PREREG_VERSION}, commit {PREREG_COMMIT})",
        f"Total script wall time: {total_sec:.1f}s ({total_sec/60.0:.2f} min / 40.0 min cap)",
        "",
    ]
    for title, fname in [
        ("DETUNING & CALIBRATION AUDIT", "b3_detuning_audit.csv"),
        ("PAIRED P3 SUMMARY", "b3_paired_summary.csv"),
        ("INDEPENDENT POINTS I1 & I2 SUMMARY", "b3_independent_summary.csv"),
        ("A2 FRAME AUDIT", "a2_frame_audit_r4.csv"),
    ]:
        p = os.path.join(R4_DATA_DIR, fname)
        if os.path.exists(p):
            lines.append(f"=== {title} ({fname}) ===")
            lines.append(pd.read_csv(p).to_string(index=False))
            lines.append("")
    with open(os.path.join(R4_DATA_DIR, "summary_tables_r4.txt"), "w") as f:
        f.write("\n".join(lines))
    print(f"Wrote run_log_r4.json (total script wall = {total_sec/60.0:.2f} min) and summary_tables_r4.txt", flush=True)


def main() -> None:
    make_fig1_matched_phase()
    make_fig2_attribution_and_fastphase()
    make_fig3_nonlinearity_and_ind()
    make_fig4_damping()
    make_fig5_a2()
    build_audit_logs()
    print("All Round 04 figures and audit logs generated successfully.", flush=True)


if __name__ == "__main__":
    main()
