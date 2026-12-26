"""
Round 05 Stage 6 (Part 2, Neon Independent) — Publication Figures:
  - fig2_11to2_angles_and_prevalidation.png : 2A alias-free co-rotating angles/detuning + 2B V1/V2/V3/V4 pre-validation
  - fig3_11to2_causal_interventions.png     : 2C 3-observable causal verdict strictly separating rtol=1e-12 & rtol=1e-13
"""

from __future__ import annotations

import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S6_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S6_DIR, "data")
FIG_DIR = os.path.join(S6_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 220,
})


def _tol_mask(series: pd.Series, tol: float) -> pd.Series:
    return np.isclose(series.values, tol, rtol=1e-3, atol=0.0)


def make_fig2() -> str:
    df_tr = pd.read_csv(os.path.join(DATA_DIR, "s6_p2_angles_trace_10yr.csv"))
    df_sens = pd.read_csv(os.path.join(DATA_DIR, "s6_p2_angles_sensitivity.csv"))
    row100 = df_sens[(df_sens["dt_yr"] == 0.025) & (df_sens["W_yr"] == 100.0)].iloc[0]
    with open(os.path.join(DATA_DIR, "s6_p2_prevalidation_v1_v4.json")) as f:
        pv = json.load(f)

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 8.8))
    fig.subplots_adjust(left=0.07, right=0.925, top=0.90, bottom=0.09, wspace=0.30, hspace=0.38)

    # Panel A: Alias-free inner resonant frequency detuning dpsi/dt
    ax = axes[0, 0]
    tk = df_tr["t_yr"] / 1000.0
    ax.axhline(0.0, color="#222222", lw=1.0, ls="--", zorder=1)
    ax.axhspan(-0.5, 0.5, color="#FDEBD0", alpha=0.75, label=r"$|\dot{\psi}| < 0.5$ rad/yr band")
    ax.plot(tk, df_tr["dpsi_10to2_rad_yr"], color="#7F8C8D", lw=1.1, alpha=0.85, label=r"$\dot{\psi}_{10:2}$ (0 yr res.)")
    ax.plot(tk, df_tr["dpsi_12to2_rad_yr"], color="#2980B9", lw=1.1, alpha=0.85, label=r"$\dot{\psi}_{12:2}$ (0 yr res.)")
    ax.plot(tk, df_tr["dpsi_11to2_rad_yr"], color="#C0392B", lw=1.6, label=rf"$\dot{{\psi}}_{{11:2}}$ ({row100['res_11to2_abs_lt_0p5_yr']:.0f} yr res.)")
    t_cross_k = float(row100["t_first_11to2_crossing_yr"]) / 1000.0
    ax.axvline(t_cross_k, color="#C0392B", ls=":", lw=1.2)
    ax.axvline(21.06, color="#34495E", ls="-.", lw=1.1)
    ax.annotate(
        f"1st 11:2 zero-crossing\n({t_cross_k:.2f} kyr) & unlock (21.06 kyr)",
        xy=(t_cross_k, 0.0), xytext=(11.5, 29.0),
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.1),
        fontsize=8.0, color="#C0392B", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#C0392B", alpha=0.92),
    )
    ax.set_xlim(0.0, 23.3)
    ax.set_ylim(-52.0, 55.0)
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel(r"Smoothed $\dot{\psi}_{k:2}$ (rad/yr, $W=100$ yr)")
    ax.set_title("(a) Alias-Free Inner Harmonic Detuning (Phase 7, 4.0 AU)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, ncol=2)
    ax.grid(alpha=0.22)

    # Panel B: Outer evection lock (<varpi_dot> vs n_out) + e_p(t)
    ax = axes[0, 1]
    ax.plot(tk, df_tr["varpi_dot_rad_yr"], color="#1F618D", lw=1.4, label=r"Co-rotating $\dot{\varpi}_p$ (rad/yr)")
    ax.plot(tk, df_tr["n_out_rad_yr"], color="#117A65", lw=1.5, ls="--", label=r"Outer $n_{\mathrm{out}}$ (lock: $\langle\dot{\varpi}_p\rangle \approx n_{\mathrm{out}}$)")
    ax.set_xlim(0.0, 23.3)
    ax.set_ylim(0.55, 1.05)
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel(r"Frequency (rad/yr)", color="#1F618D")
    ax.tick_params(axis="y", labelcolor="#1F618D")
    ax.axvspan(0.0, 3.0, color="#EAECEE", alpha=0.8)
    ax.text(1.5, 1.01, "Low-$e$\n($e<0.05$)", ha="center", va="top", fontsize=7.8, color="#34495E",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#BDC3C7", alpha=0.92))

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(tk, df_tr["e_p"], color="#D35400", lw=1.2, alpha=0.82, label=r"Planet eccentricity $e_p$")
    ax2.set_ylabel(r"Planet eccentricity $e_p$", color="#D35400")
    ax2.tick_params(axis="y", labelcolor="#D35400")
    ax2.set_ylim(0.0, 0.42)
    ax.set_title(r"(b) Outer Evection Lock ($\theta=2(\varpi_p-\lambda_{\mathrm{out}})$) & $e_p(t)$")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper right", frameon=True, framealpha=0.94)
    ax.grid(alpha=0.22)

    # Panel C: V1 & V2 Pre-Validation Bar Chart (log10 relative error)
    ax = axes[1, 0]
    labels_v = [
        "V1: Canonical\n$w=0$ Jacobi",
        "V1: force_only\nJacobi drift",
        "V2: recon_w1\nmed $|\\Delta V|/V_{m=2}$",
        "V2: recon_w1\nmax $|\\Delta V|/(G/r)$",
        "V4: recon_w1\n6-11 kyr $\\dot{\\varpi}_p$",
    ]
    vals_v = [
        pv["V1"]["canonical_w0"]["rel_drift_CJ_mod"],
        pv["V1"]["force_only_w0"]["rel_drift_CJ_mod"],
        pv["V2"]["median_rel_Vm2_err"],
        pv["V2"]["max_rel_total_grav_err"],
        pv["V4"]["drift_vs_baseline"]["recon_w1"]["varpi_dot_rel_drift_pct"] / 100.0,
    ]
    colors_v = ["#1E8449", "#C0392B", "#2471A3", "#2E86C1", "#148F77"]
    x_pos = np.arange(len(labels_v))
    bars = ax.bar(x_pos, vals_v, color=colors_v, edgecolor="#1B2631", lw=0.7, width=0.56)
    ax.set_yscale("log")
    ax.set_ylim(1e-13, 3e-2)
    ax.axhline(1e-11, color="#1E8449", ls="--", lw=0.95, label="V1 frozen gate ($10^{-11}$)")
    ax.axhline(1e-7, color="#2471A3", ls=":", lw=1.0, label="V2 total-grav gate ($10^{-7}$)")
    for b, v in zip(bars, vals_v):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 1.9, f"{v:.1e}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels_v, fontsize=8.0)
    ax.set_ylabel("Relative error / drift (log scale)")
    ax.set_title("(c) Canonical Conservation (V1) & Full-Sum Fidelity (V2/V4)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)
    ax.grid(axis="y", alpha=0.22)

    # Panel D: V3 Spectral Isolation across 9:2 .. 13:2
    ax = axes[1, 1]
    ks = ["9:2", "10:2", "11:2", "12:2", "13:2"]
    xk = np.arange(len(ks))
    w = 0.21
    r_w05 = [pv["V3"]["exact_2d_ratio_vs_baseline"]["target_11to2_w0p5"][k] for k in ks]
    r_w0 = [max(pv["V3"]["exact_2d_ratio_vs_baseline"]["target_11to2_w0"][k], 1e-6) for k in ks]
    r_w0_orb = [max(pv["V3"]["along_orbit_lstsq_ratio_vs_baseline"]["target_11to2_w0"][k], 1e-6) for k in ks]
    r_w2 = [pv["V3"]["exact_2d_ratio_vs_baseline"]["target_11to2_w2"][k] for k in ks]

    ax.bar(xk - 1.5 * w, r_w0, width=w, color="#C0392B", edgecolor="#1B2631", lw=0.6, label=r"$w=0$ (2D exact: $9.5\times10^{-25}$)")
    ax.bar(xk - 0.5 * w, r_w0_orb, width=w, color="#E67E22", edgecolor="#1B2631", lw=0.6, label=r"$w=0$ (along-orbit: $8.4\times10^{-10}$)")
    ax.bar(xk + 0.5 * w, r_w05, width=w, color="#2E86C1", edgecolor="#1B2631", lw=0.6, label=r"$w=0.5$ (exact: $0.2500$)")
    ax.bar(xk + 1.5 * w, r_w2, width=w, color="#117A65", edgecolor="#1B2631", lw=0.6, label=r"$w=2.0$ (exact: $4.0000$)")
    ax.axhline(1.0, color="#222222", ls="--", lw=0.9)
    ax.set_xticks(xk)
    ax.set_xticklabels([f"[{k}](2)" for k in ks])
    ax.set_ylim(0.0, 4.65)
    ax.set_ylabel("Power ratio relative to baseline")
    ax.set_title("(d) V3 Single-Harmonic Spectral Attenuation & Sideband Fidelity")
    ax.text(3.45, 2.35, "Sidebands 9:2, 10:2,\n12:2, 13:2:\n0.000% leakage", ha="center", va="center", fontsize=8.0, color="#1B2631",
            bbox=dict(boxstyle="round,pad=0.3", fc="#FDEDEC", ec="#C0392B", alpha=0.94))
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.6)
    ax.grid(axis="y", alpha=0.22)

    fig.suptitle(
        "Stage 6 Part 2A & 2B: Alias-Free 11:2 Detuning/Residence and Canonical Pre-Validation Gates (V1–V4)",
        fontsize=12.0, fontweight="bold", y=0.965,
    )
    out = os.path.join(FIG_DIR, "fig2_11to2_angles_and_prevalidation.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


def make_fig3() -> str:
    df_all = pd.read_csv(os.path.join(DATA_DIR, "s6_p2_causal_all_runs.csv"))
    df_geom = pd.read_csv(os.path.join(DATA_DIR, "s6_p2_causal_geometry.csv"))

    arm_order = [
        ("target_11to2_w0", "11:2\nw=0"),
        ("target_11to2_w0p5", "11:2\nw=0.5"),
        ("baseline_4body", "Base\n(w=1)"),
        ("target_11to2_w2", "11:2\nw=2"),
        ("ctrl_10to2_w0", "Ctrl\n10:2"),
        ("ctrl_12to2_w0", "Ctrl\n12:2"),
        ("sham_offres_11to2", "Sham\n+2.5"),
        ("target_11to2_w0_force_only", "Force\nonly"),
        ("family_m2_w0", "Whole\nm=2"),
    ]
    arm_keys = [a[0] for a in arm_order]
    arm_labels = [a[1] for a in arm_order]

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.6))
    fig.subplots_adjust(left=0.055, right=0.985, top=0.83, bottom=0.17, wspace=0.26)

    # Panel A: Observable 1 — Perturbation Growth (strictly separating rtol=1e-12 vs rtol=1e-13!)
    ax = axes[0]
    x = np.arange(len(arm_keys))
    for tol, marker, dx_off, lab_t in [(1e-12, "o", -0.15, "rtol=1e-12"), (1e-13, "s", +0.15, "rtol=1e-13")]:
        sub = df_all[_tol_mask(df_all["rtol"], tol)]
        xs_l, ys_l, xs_m, ys_m = [], [], [], []
        for idx_a, ak in enumerate(arm_keys):
            s_arm = sub[sub["arm"] == ak]
            if len(s_arm):
                xs_l.append(idx_a + dx_off)
                ys_l.append(max(float(s_arm["rate_1230_1500"].median()), 5e-5))
                xs_m.append(idx_a + dx_off)
                ys_m.append(max(float(s_arm["rate_780_1224"].median()), 5e-5))
        ax.scatter(xs_l, ys_l, marker=marker, s=56, color="#C0392B", edgecolors="#1B2631", lw=0.6, zorder=4, label=f"Late 1230-1500 ({lab_t})")
        ax.scatter(xs_m, ys_m, marker=marker, s=48, facecolors="none", edgecolors="#1F618D", lw=1.35, zorder=4, label=f"Mid 780-1224 ({lab_t})")

    # Connect monotonic dose-response w=0 -> 0.5 -> 1 -> 2 for BOTH tolerances on late FTLE
    for tol, dx_off, ls_c in [(1e-12, -0.15, "-"), (1e-13, +0.15, "--")]:
        sub_t = df_all[_tol_mask(df_all["rtol"], tol)]
        dose_y = [float(sub_t[sub_t["arm"] == ak]["rate_1230_1500"].median()) for ak in arm_keys[:4]]
        ax.plot(np.arange(4) + dx_off, dose_y, color="#C0392B", lw=1.5, ls=ls_c, alpha=0.8, zorder=3)

    ax.axhline(6.45e-5, color="#117A65", ls="--", lw=1.0, label="Static 4-body control (6.4e-5)")
    ax.set_yscale("log")
    ax.set_ylim(4e-5, 0.42)
    ax.set_xticks(x)
    ax.set_xticklabels(arm_labels, fontsize=7.8)
    ax.set_ylabel("Median FTLE (1/yr, log scale)")
    ax.set_title("(a) Obs. 1: Perturbation Growth\n[Verdict: AMPLIFIER]", fontweight="bold", color="#1B2631")
    ax.legend(loc="lower left", fontsize=6.9, frameon=True, framealpha=0.94)
    ax.grid(axis="y", alpha=0.22)

    # Panel B: Observable 2 — First Pre-Unlock Co-Rotating G_rot >= 1% Epoch
    ax = axes[1]
    geom_arms = [
        ("target_11to2_w0", "11:2\nw=0"),
        ("target_11to2_w0p5", "11:2\nw=0.5"),
        ("baseline_4body", "Base\n(w=1)"),
        ("target_11to2_w2", "11:2\nw=2"),
        ("ctrl_10to2_w0", "Ctrl\n10:2"),
        ("ctrl_12to2_w0", "Ctrl\n12:2"),
        ("sham_offres_11to2", "Sham\n+2.5"),
    ]
    xg = np.arange(len(geom_arms))
    for i, (ak, _) in enumerate(geom_arms):
        s12 = df_geom[(df_geom["arm"] == ak) & _tol_mask(df_geom["rtol"], 1e-12)]
        s13 = df_geom[(df_geom["arm"] == ak) & _tol_mask(df_geom["rtol"], 1e-13)]
        if len(s12):
            vals = s12["first_G_rot_1pct_yr"].values / 1000.0
            ax.scatter(np.full_like(vals, i - 0.14), vals, marker="o", s=60, color="#D35400", edgecolors="#1B2631", lw=0.6, zorder=4, label="rtol=1e-12 (±1e-10 AU)" if i == 0 else None)
        if len(s13):
            vals = s13["first_G_rot_1pct_yr"].values / 1000.0
            ax.scatter(np.full_like(vals, i + 0.14), vals, marker="s", s=56, color="#2471A3", edgecolors="#1B2631", lw=0.6, zorder=4, label="rtol=1e-13 (+1e-10 AU)" if i == 0 else None)

    ax.axhspan(20.47, 20.97, color="#D5F5E3", alpha=0.55, label="Baseline onset band (20.5–21.0 kyr)")
    ax.annotate(
        "+1.5–2.0 kyr delay\n(still hits ≥1% at 22.45 kyr)",
        xy=(0.08, 22.45), xytext=(1.55, 22.55),
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.15),
        fontsize=7.7, color="#C0392B", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#C0392B", alpha=0.92),
    )
    ax.set_xticks(xg)
    ax.set_xticklabels([g[1] for g in geom_arms], fontsize=8.0)
    ax.set_ylim(16.8, 23.4)
    ax.set_ylabel("First pre-unlock $G_{\\mathrm{rot}} \\geq 1\\%$ epoch (kyr)")
    ax.set_title("(b) Obs. 2: Co-Rotating Shape Divergence\n[Verdict: AMPLIFIER]", fontweight="bold", color="#1B2631")
    ax.legend(loc="lower left", fontsize=7.4, frameon=True, framealpha=0.94)
    ax.grid(axis="y", alpha=0.22)

    # Panel C: Observable 3 — Outer Evection Unlock Fraction & t_unlock across ALL 9 Arms
    ax = axes[2]
    ax.axhspan(21.06, 21.62, color="#D5F5E3", alpha=0.55, label="Baseline unlock band (21.1–21.6 kyr)")
    ax.axhline(23.245, color="#1E8449", ls="--", lw=1.2, label="Run end (sustained capture, 23.25 kyr)")
    for i, (ak, _) in enumerate(arm_order):
        s_all = df_all[df_all["arm"] == ak]
        n_tot = len(s_all)
        n_un = int((s_all["outcome"] == "temporary_capture").sum())
        for tol, mk, off, col in [(1e-12, "o", -0.15, "#8E44AD"), (1e-13, "s", +0.15, "#16A085")]:
            st = s_all[_tol_mask(s_all["rtol"], tol)]
            for _, row in st.iterrows():
                yval = row["t_unlock_yr"] / 1000.0 if np.isfinite(row["t_unlock_yr"]) else 23.245
                is_sus = not np.isfinite(row["t_unlock_yr"])
                ax.scatter(
                    i + off, yval, marker="^" if is_sus else mk, s=64 if is_sus else 48,
                    color="#1E8449" if is_sus else col, edgecolors="#1B2631", lw=0.6, zorder=5,
                )
        ax.text(i, 4.45, f"{n_un}/{n_tot}", ha="center", va="bottom", fontsize=7.9,
                fontweight="bold", color="#1E8449" if n_un == 0 else "#1B2631")

    ax.scatter([], [], marker="o", s=48, color="#8E44AD", edgecolors="#1B2631", label="Unlocked (rtol=1e-12)")
    ax.scatter([], [], marker="s", s=48, color="#16A085", edgecolors="#1B2631", label="Unlocked (rtol=1e-13)")
    ax.scatter([], [], marker="^", s=64, color="#1E8449", edgecolors="#1B2631", label="Sustained capture (0 unlocks)")
    ax.set_xticks(x)
    ax.set_xticklabels(arm_labels, fontsize=7.8)
    ax.set_ylim(3.9, 24.6)
    ax.set_ylabel("Outer evection unlock epoch $t_{\\mathrm{unlock}}$ (kyr)")
    ax.set_title("(c) Obs. 3: Outer Evection Unlock (unlocks / runs)\n[Verdict: DECISIVE TRIGGER]", fontweight="bold", color="#1B2631")
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.44), fontsize=7.1, frameon=True, framealpha=0.94)
    ax.grid(axis="y", alpha=0.22)

    fig.suptitle(
        "Stage 6 Part 2C: Canonical [11:2](2) Single-Harmonic Causal Suite (48 Runs across rtol=1e-12 & 1e-13)",
        fontsize=12.0, fontweight="bold", y=0.96,
    )
    out = os.path.join(FIG_DIR, "fig3_11to2_causal_interventions.png")
    fig.savefig(out, dpi=220)
    plt.close(fig)
    return out


if __name__ == "__main__":
    p2 = make_fig2()
    p3 = make_fig3()
    print("Generated:", p2)
    print("Generated:", p3)
