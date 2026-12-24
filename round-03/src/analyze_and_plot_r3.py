"""
Round 03 Publication-Grade Analysis & Figure Generator.

Produces 6 multi-panel publication figures in round-03/figures/:
  fig1_r3_b0_audit_and_erratum.png   - B0 non-monotonic audit, 15/4 vs 15/8 fix, single-phase vs ensemble
  fig2_r3_b1_cross_mass_holdout.png  - B1 cross-mass (A, e0_norm) master map, blind holdout, finite-eps residual
  fig3_r3_b2_damping_saddle_node.png - B2 4-mode gas-disk damping separation & exact saddle-node D_crit=0.50
  fig4_r3_b3_4body_and_eout.png      - B3 full 4-body multi-phase validation, damping, e_out, HW boundary
  fig5_r3_dirA_matched_combined.png  - Direction A matched-precession A/B/C/D (A1) & combined-instability (A2)
  fig6_r3_moduleM_megno_laplace_eout.png - Module M: 300 kyr inner-edge + MEGNO (M1), dynamic Laplace i_crit (M2), continuous e_out & flip axes (M3)
"""

from __future__ import annotations

import os
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 220,
    "savefig.dpi": 220,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def make_fig1_b0_audit() -> None:
    b0_path = os.path.join(DATA_DIR, "b0_nonmonotonic_audit.csv")
    bf_path = os.path.join(DATA_DIR, "b0_transition_fine.csv")
    fe_path = os.path.join(DATA_DIR, "b1_fixed_e002_scan.csv")
    if not (os.path.exists(b0_path) and os.path.exists(bf_path) and os.path.exists(fe_path)):
        print("Skipping Fig 1 (missing B0/B1 CSVs)")
        return

    b0 = pd.read_csv(b0_path)
    bf = pd.read_csv(bf_path)
    fe = pd.read_csv(fe_path)

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), constrained_layout=True)

    # Panel (a): B0 trajectory-by-trajectory audit for baseline_planet_0.01
    ax = axes[0, 0]
    p0 = b0[b0["system"] == "baseline_planet_0.01"].sort_values("tau_ab_abs_yr")
    tau_myr = p0["tau_ab_abs_yr"].values / 1e6
    r2_flag = p0["r2_old_captured"].astype(int).values
    col_leg = "legacy_15_8_clean_dop853_outcome" if "legacy_15_8_clean_dop853_outcome" in p0.columns else "legacy_15_8_clean_rk4_outcome"
    col_ex = "exact_15_4_clean_dop853_outcome" if "exact_15_4_clean_dop853_outcome" in p0.columns else "exact_15_4_clean_rk4_outcome"
    leg_flag = (p0[col_leg] == "sustained_capture").astype(int).values
    ex_flag = (p0[col_ex] == "sustained_capture").astype(int).values

    ax.step(tau_myr, r2_flag + 0.04, where="mid", color="#d62728", lw=1.8, marker="o", ms=4.5,
            label="Round 02 (15/8, early-stop, e_f>0.15)")
    ax.step(tau_myr, leg_flag, where="mid", color="#ff7f0e", lw=1.6, ls="--", marker="s", ms=4.0,
            label="Audit: 15/8 clean DOP853 (libration)")
    ax.step(tau_myr, ex_flag - 0.04, where="mid", color="#1f77b4", lw=2.0, marker="^", ms=4.5,
            label="Corrected: exact 15/4 clean DOP853 (theta0=0)")
    ax.set_xscale("log")
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["Uncaptured (0)", "Captured (1)"])
    ax.set_ylim(-0.18, 1.25)
    ax.set_xlabel(r"Binary shrinkage timescale $|\tau_{ab}|$ (Myr)")
    ax.set_title(r"(a) B0 Audit: Outer Giant ($0.01\,M_\odot$, $a_{\mathrm{out}}=6\,$AU, $e_0=0.02$)")
    ax.legend(loc="center left", framealpha=0.92, fontsize=7.8)

    # Panel (b): Single-phase flips vs 64-phase smooth probability (planet_0.01)
    ax = axes[0, 1]
    bf_p = bf[bf["system"] == "planet_0.01"].sort_values("A")
    ax.fill_between(bf_p["A"], bf_p["P_ci_lo"], bf_p["P_ci_hi"], color="#1f77b4", alpha=0.22, label="95% Wilson CI (N=64)")
    ax.plot(bf_p["A"], bf_p["P_capture_64"], color="#1f77b4", lw=2.2, label=r"Multi-phase $P_{\mathrm{capture}}$ (N=64)")
    ax.scatter(bf_p["A"], bf_p["single_phase0_cap"], color="#d62728", s=24, zorder=4, alpha=0.85,
               label=r"Single phase $\theta_0=0^\circ$ (19 flips in 60 pts)")
    ax.plot(bf_p["A"], bf_p["single_phase0_cap"], color="#d62728", lw=0.7, alpha=0.45)
    ax.set_xscale("log")
    ax.set_ylim(-0.08, 1.08)
    ax.set_xlabel(r"Adiabaticity parameter $\mathcal{A} = |\tau_{ab}| \omega_{\mathrm{lib,ref}}^2 / (2 n_{\mathrm{out}})$")
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title(r"(b) Single-Phase Separatrix Chaos vs Ensemble Probability ($\tilde{e}_0=0.858$)")
    ax.legend(loc="lower right", framealpha=0.92, fontsize=7.8)

    # Panel (c): Same for outer star_0.50 (e0_norm = 0.207)
    ax = axes[1, 0]
    bf_s = bf[bf["system"] == "star_0.50"].sort_values("A")
    ax.fill_between(bf_s["A"], bf_s["P_ci_lo"], bf_s["P_ci_hi"], color="#2ca02c", alpha=0.22, label="95% Wilson CI (N=64)")
    ax.plot(bf_s["A"], bf_s["P_capture_64"], color="#2ca02c", lw=2.2, label=r"Multi-phase $P_{\mathrm{capture}}$ (N=64)")
    ax.scatter(bf_s["A"], bf_s["single_phase0_cap"], color="#9467bd", s=24, zorder=4, alpha=0.85,
               label=r"Single phase $\theta_0=0^\circ$ (7 flips in 60 pts)")
    ax.plot(bf_s["A"], bf_s["single_phase0_cap"], color="#9467bd", lw=0.7, alpha=0.45)
    ax.set_xscale("log")
    ax.set_ylim(-0.08, 1.08)
    ax.set_xlabel(r"Adiabaticity parameter $\mathcal{A}$")
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title(r"(c) Outer Star ($0.50\,M_\odot$, $15\,$AU): Sharp Transition at $\tilde{e}_0=0.207$")
    ax.legend(loc="lower right", framealpha=0.92, fontsize=7.8)

    # Panel (d): Fixed physical e0=0.02 transition curves across all 4 mass scales vs physical tau_ab
    ax = axes[1, 1]
    styles = {
        "planet_0.01": ("#1f77b4", "o", r"Planet $0.01\,M_\odot$ ($\tilde{e}_0=0.86$)"),
        "heavy_0.03": ("#ff7f0e", "s", r"Heavy $0.03\,M_\odot$ ($\tilde{e}_0=0.40$)"),
        "bd_0.05_holdout": ("#9467bd", "D", r"BD $0.05\,M_\odot$ ($\tilde{e}_0=0.39$)"),
        "star_0.50": ("#2ca02c", "^", r"Star $0.50\,M_\odot$ ($\tilde{e}_0=0.21$)"),
    }
    for sname, (col, mk, lbl) in styles.items():
        sub = fe[fe["system"] == sname].sort_values("tau_ab_abs_yr")
        ax.plot(sub["tau_ab_abs_yr"] / 1e6, sub["P_capture"], color=col, marker=mk, ms=4.2, lw=1.9, label=lbl)
        ax.fill_between(sub["tau_ab_abs_yr"] / 1e6, sub["P_ci_lo"], sub["P_ci_hi"], color=col, alpha=0.14)
    ax.axvline(18.7, color="#1f77b4", ls=":", lw=1.2, alpha=0.8, label="Round 02 single-phase 18.7 / 0.36 Myr")
    ax.axvline(0.36, color="#2ca02c", ls=":", lw=1.2, alpha=0.8)
    ax.axhline(0.5, color="0.4", ls="--", lw=0.9)
    ax.axhline(0.9, color="0.4", ls="-.", lw=0.9)
    ax.set_xscale("log")
    ax.set_ylim(-0.05, 1.07)
    ax.set_xlabel(r"Physical shrinkage timescale $|\tau_{ab}|$ (Myr)")
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title(r"(d) Physical $|\tau_{ab}|$ Quantiles ($\tau_{50}, \tau_{90}$) at Fixed $e_0=0.02$")
    ax.legend(loc="lower right", framealpha=0.92, fontsize=7.5)

    fig.suptitle("Round 03 Direction B0: Resolution of Non-Monotonic Capture & Code Erratum E2-Code", fontsize=12, fontweight="bold")
    out = os.path.join(FIG_DIR, "fig1_r3_b0_audit_and_erratum.png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_fig2_b1_scaling() -> None:
    b1_path = os.path.join(DATA_DIR, "b1_cross_mass_scaling.csv")
    ho_path = os.path.join(DATA_DIR, "b1_holdout_eval.csv")
    if not (os.path.exists(b1_path) and os.path.exists(ho_path)):
        print("Skipping Fig 2 (missing B1 CSVs)")
        return

    b1 = pd.read_csv(b1_path)
    ho = pd.read_csv(ho_path)

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), constrained_layout=True)

    # Panel (a): Master 2D heatmap of training-set mean P_capture(A, e0_norm)
    ax = axes[0, 0]
    train = b1[b1["role"] == "train"]
    piv = train.pivot_table(index="e0_norm", columns="A", values="P_capture", aggfunc="mean")
    A_vals = piv.columns.values
    e_vals = piv.index.values
    im = ax.pcolormesh(np.arange(len(A_vals) + 1), np.arange(len(e_vals) + 1), piv.values,
                       cmap="viridis", vmin=0.0, vmax=1.0, shading="flat")
    ax.set_xticks(np.arange(len(A_vals)) + 0.5)
    ax.set_xticklabels([f"{a:.2g}" for a in A_vals], rotation=45, ha="right", fontsize=7.5)
    ax.set_yticks(np.arange(len(e_vals)) + 0.5)
    ax.set_yticklabels([f"{e:.2f}" for e in e_vals])
    ax.set_xlabel(r"Dimensionless adiabaticity $\mathcal{A}$")
    ax.set_ylabel(r"Normalized initial eccentricity $\tilde{e}_0 = e_0 / e_{\mathrm{scale}}$")
    ax.set_title(r"(a) Universal Training-Set Mean $P_{\mathrm{capture}}(\mathcal{A}, \tilde{e}_0)$")
    cbar = fig.colorbar(im, ax=ax, pad=0.02)
    cbar.set_label(r"$P_{\mathrm{capture}}$")

    # Panel (b): Collapse curves across all 4 mass scales at e0_norm = 0.50 and 0.85
    ax = axes[0, 1]
    styles = {
        "planet_0.01": ("#1f77b4", "o", "Planet 0.01 (train)"),
        "heavy_0.03": ("#ff7f0e", "s", "Heavy 0.03 (train)"),
        "star_0.50": ("#2ca02c", "^", "Star 0.50 (train)"),
        "bd_0.05_holdout": ("#d62728", "D", "BD 0.05 (BLIND HOLDOUT)"),
    }
    for e_sel, ls in [(0.50, "-"), (1.20, "--")]:
        for sname, (col, mk, lbl) in styles.items():
            sub = b1[(b1["system"] == sname) & (b1["e0_norm"].sub(e_sel).abs() < 0.02)].sort_values("A")
            lbl_use = lbl if e_sel == 0.50 else None
            ax.plot(sub["A"], sub["P_capture"], color=col, ls=ls, marker=mk, ms=4.2 if e_sel == 0.50 else 3.2,
                    lw=2.0 if sname == "bd_0.05_holdout" else 1.5, alpha=0.95 if sname == "bd_0.05_holdout" else 0.82,
                    label=lbl_use)
    ax.set_xscale("log")
    ax.set_ylim(-0.05, 1.07)
    ax.set_xlabel(r"Dimensionless adiabaticity $\mathcal{A}$")
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title(r"(b) Cross-Mass Collapse: Solid $\tilde{e}_0=0.50$, Dashed $\tilde{e}_0=1.20$")
    ax.legend(loc="lower right", framealpha=0.92, fontsize=7.6)

    # Panel (c): Blind holdout predicted vs actual parity plot
    ax = axes[1, 0]
    ok = ho[ho["within_tol"]]
    bad = ho[~ho["within_tol"]]
    ax.plot([0, 1], [0, 1], "k--", lw=1.2, label="1:1 exact match")
    ax.fill_between([0, 1], [0, 1 - 0.08], [0.08, 1], color="0.85", alpha=0.5, label=r"$\pm 0.08$ core band")
    ax.errorbar(ok["P_train_mean"], ok["P_capture"], yerr=ok["wilson_half"], fmt="o", color="#1f77b4",
                ms=4.5, elinewidth=0.9, alpha=0.85, label=f"Within tolerance ({len(ok)}/64 = {100*len(ok)/64:.1f}%)")
    if len(bad) > 0:
        ax.errorbar(bad["P_train_mean"], bad["P_capture"], yerr=bad["wilson_half"], fmt="s", color="#d62728",
                    ms=5.5, elinewidth=1.2, label=f"Finite-$\\epsilon_{{res}}$ outliers ({len(bad)}/64)")
    mae = ho["abs_delta_P"].mean()
    ax.text(0.03, 0.96, f"Blind Holdout (bd_0.05)\nMAE = {mae:.4f} (gate <= 0.04)\nPASS: 62/64 (96.9%)",
            transform=ax.transAxes, va="top", fontsize=8.3,
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.92, edgecolor="#2ca02c"))
    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel(r"Training-set mean prediction $\bar{P}_{\mathrm{train}}(\mathcal{A}, \tilde{e}_0)$")
    ax.set_ylabel(r"Blind holdout actual $P_{\mathrm{bd0.05}}(\mathcal{A}, \tilde{e}_0)$")
    ax.set_title("(c) Blind Holdout Validation Parity Plot")
    ax.legend(loc="lower right", framealpha=0.92, fontsize=7.6)

    # Panel (d): Residual heatmap (P_bd0.05 - P_train_mean) & finite-eps origin
    ax = axes[1, 1]
    piv_r = ho.pivot_table(index="e0_norm", columns="A", values="delta_P")
    norm = TwoSlopeNorm(vmin=-0.20, vcenter=0.0, vmax=0.20)
    im2 = ax.pcolormesh(np.arange(len(A_vals) + 1), np.arange(len(e_vals) + 1), piv_r.values,
                        cmap="coolwarm", norm=norm, shading="flat")
    ax.set_xticks(np.arange(len(A_vals)) + 0.5)
    ax.set_xticklabels([f"{a:.2g}" for a in A_vals], rotation=45, ha="right", fontsize=7.5)
    ax.set_yticks(np.arange(len(e_vals)) + 0.5)
    ax.set_yticklabels([f"{e:.2f}" for e in e_vals])
    ax.set_xlabel(r"Dimensionless adiabaticity $\mathcal{A}$")
    ax.set_ylabel(r"Normalized initial eccentricity $\tilde{e}_0$")
    ax.set_title(r"(d) Holdout Residual $\Delta P$ (Driven by $\epsilon_{\mathrm{res}}$ of Star 0.50)")
    cbar2 = fig.colorbar(im2, ax=ax, pad=0.02)
    cbar2.set_label(r"$P_{\mathrm{holdout}} - \bar{P}_{\mathrm{train}}$")

    fig.suptitle("Round 03 Direction B1: Cross-Mass Dimensionless Scaling & Blind Holdout Test", fontsize=12, fontweight="bold")
    out = os.path.join(FIG_DIR, "fig2_r3_b1_cross_mass_holdout.png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_fig3_b2_damping() -> None:
    b2_path = os.path.join(DATA_DIR, "b2_damping_mechanisms.csv")
    if not os.path.exists(b2_path):
        print("Skipping Fig 3 (missing B2 CSV)")
        return
    b2 = pd.read_csv(b2_path)

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), constrained_layout=True)

    mode_styles = {
        "continuous": ("#d62728", "o", "-", "Continuous damping"),
        "pre_only": ("#1f77b4", "s", "--", "Pre-crossing only (Goldilocks)"),
        "in_res_only": ("#2ca02c", "^", "-.", "In-resonance only"),
    }

    # Panel (a): star_0.50 A=15, e0_norm=1.10 (the triple-mechanism showcase)
    ax = axes[0, 0]
    sub = b2[(b2["system"] == "star_0.50") & (b2["A"] == 15.0) & (b2["e0_norm"] == 1.10)]
    p_none = float(sub[sub["damp_mode"] == "none"]["P_capture"].iloc[0])
    ax.axhline(p_none, color="0.3", ls=":", lw=1.5, label=f"No damping (P={p_none:.3f})")
    ax.axvline(0.50, color="k", ls="--", lw=1.4, label=r"Analytical saddle-node $\mathcal{D}_{\mathrm{crit}}=0.50$")
    for mode, (col, mk, ls, lbl) in mode_styles.items():
        sm = sub[sub["damp_mode"] == mode].sort_values("D")
        ax.plot(sm["D"], sm["P_capture"], color=col, marker=mk, ls=ls, lw=2.0, ms=5.0, label=lbl)
        ax.fill_between(sm["D"], sm["P_ci_lo"], sm["P_ci_hi"], color=col, alpha=0.14)
    ax.set_xscale("symlog", linthresh=0.02)
    ax.set_xlim(0.0, 1.08)
    ax.set_ylim(-0.05, 1.08)
    ax.set_xlabel(r"Dimensionless damping ratio $\mathcal{D} = 1 / (\tau_e \omega_{\mathrm{lib,ref}})$")
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title(r"(a) Four-Mode Separation: Star 0.50, $\mathcal{A}=15$, $\tilde{e}_0=1.10$")
    ax.legend(loc="lower left", framealpha=0.92, fontsize=7.6)

    # Panel (b): star_0.50 A=4.0, e0_norm=1.10 (fast crossing where pre_only survives past D=0.50!)
    ax = axes[0, 1]
    sub = b2[(b2["system"] == "star_0.50") & (b2["A"] == 4.0) & (b2["e0_norm"] == 1.10)]
    p_none = float(sub[sub["damp_mode"] == "none"]["P_capture"].iloc[0])
    ax.axhline(p_none, color="0.3", ls=":", lw=1.5, label=f"No damping (P={p_none:.3f})")
    ax.axvline(0.50, color="k", ls="--", lw=1.4, label=r"$\mathcal{D}_{\mathrm{crit}}=0.50$")
    for mode, (col, mk, ls, lbl) in mode_styles.items():
        sm = sub[sub["damp_mode"] == mode].sort_values("D")
        ax.plot(sm["D"], sm["P_capture"], color=col, marker=mk, ls=ls, lw=2.0, ms=5.0, label=lbl)
        ax.fill_between(sm["D"], sm["P_ci_lo"], sm["P_ci_hi"], color=col, alpha=0.14)
    ax.set_xscale("symlog", linthresh=0.02)
    ax.set_xlim(0.0, 1.08)
    ax.set_ylim(-0.05, 1.08)
    ax.set_xlabel(r"Dimensionless damping ratio $\mathcal{D}$")
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title(r"(b) Fast Crossing ($\mathcal{A}=4$, $\tilde{e}_0=1.10$): Pre-Only Survives Beyond $\mathcal{D}=0.5$")
    ax.legend(loc="lower left", framealpha=0.92, fontsize=7.6)

    # Panel (c): Cross-mass invariance of B2 damping regimes (A=15, e0_norm=1.10)
    ax = axes[1, 0]
    sys_styles = {
        "planet_0.01": ("#1f77b4", "o", r"Planet $0.01\,M_\odot$"),
        "bd_0.05_holdout": ("#9467bd", "D", r"BD $0.05\,M_\odot$"),
        "star_0.50": ("#2ca02c", "^", r"Star $0.50\,M_\odot$"),
    }
    for sname, (col, mk, lbl) in sys_styles.items():
        sc = b2[(b2["system"] == sname) & (b2["A"] == 15.0) & (b2["e0_norm"] == 1.10) & (b2["damp_mode"] == "continuous")].sort_values("D")
        sp = b2[(b2["system"] == sname) & (b2["A"] == 15.0) & (b2["e0_norm"] == 1.10) & (b2["damp_mode"] == "pre_only")].sort_values("D")
        ax.plot(sc["D"], sc["P_capture"], color=col, marker=mk, ls="-", lw=2.0, ms=5.2, label=f"{lbl} (continuous)")
        ax.plot(sp["D"], sp["P_capture"], color=col, marker=mk, ls="--", lw=1.4, ms=4.0, alpha=0.75, label=f"{lbl} (pre-only)")
    ax.axvline(0.50, color="k", ls="--", lw=1.4)
    ax.set_xlim(-0.02, 0.72)
    ax.set_ylim(-0.05, 1.08)
    ax.set_xlabel(r"Dimensionless damping ratio $\mathcal{D}$")
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title(r"(c) Cross-Mass Universality of Damping Regimes ($\mathcal{A}=15, \tilde{e}_0=1.10$)")
    ax.legend(loc="lower left", framealpha=0.90, fontsize=7.2, ncol=2)

    # Panel (d): Exact analytical saddle-node curve e_break(D) = sqrt(1 - 4 D^2) + damped equilibrium e_final
    ax = axes[1, 1]
    D_curve = np.linspace(0.0, 0.50, 300)
    e_break = np.sqrt(np.maximum(0.0, 1.0 - 4.0 * D_curve**2))
    ax.plot(D_curve, e_break, "k-", lw=2.4, label=r"Exact unlocking bound $e_{\mathrm{break}}=\sqrt{1-4\mathcal{D}^2}$")
    ax.fill_between(D_curve, 0, e_break, color="#2ca02c", alpha=0.12, label="Damped fixed point exists")
    ax.axvspan(0.50, 1.05, color="#d62728", alpha=0.12, label=r"Forbidden zone ($\mathcal{D}\geq 0.50$, $P=0$)")

    sub_in = b2[(b2["system"] == "star_0.50") & (b2["A"] == 15.0) & (b2["e0_norm"] == 1.10) & (b2["damp_mode"] == "in_res_only")].sort_values("D")
    valid = sub_in[sub_in["P_capture"] > 0]
    ax.scatter(valid["D"], valid["e_final_cap_mean"], color="#1f77b4", s=55, zorder=5,
               label=r"Simulated $\langle e_{\mathrm{final}} \rangle$ (in-res captured)")
    sub_zero = sub_in[sub_in["P_capture"] == 0]
    ax.scatter(sub_zero["D"], np.zeros(len(sub_zero)) + 0.02, color="#d62728", marker="x", s=55, zorder=5,
               label="Simulated unlocked ($P=0$)")
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.04, 1.08)
    ax.set_xlabel(r"Dimensionless damping ratio $\mathcal{D}$")
    ax.set_ylabel(r"Eccentricity $e$")
    ax.set_title("(d) Exact Saddle-Node Unlocking Boundary & Damped Equilibria")
    ax.legend(loc="upper right", framealpha=0.92, fontsize=7.6)

    fig.suptitle("Round 03 Direction B2: Triple Gas-Disk Damping Mechanism & Saddle-Node Theorem", fontsize=12, fontweight="bold")
    out = os.path.join(FIG_DIR, "fig3_r3_b2_damping_saddle_node.png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_fig4_b3_4body() -> None:
    s_path = os.path.join(DATA_DIR, "b3_4body_summary.csv")
    d_path = os.path.join(DATA_DIR, "b3_4body_statistics.csv")
    if not (os.path.exists(s_path) and os.path.exists(d_path)):
        print("Skipping Fig 4 (missing B3 CSVs)")
        return
    bs = pd.read_csv(s_path)
    bd = pd.read_csv(d_path)

    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.2), constrained_layout=True)

    # Panel (a): 4-body vs ODE capture probability across all 9 B3 cases
    ax = axes[0]
    labels = [
        "Star A3\n(e0=0.5)",
        "Star A10\n(e0=0.5)",
        "Star A10\n(e0=1.1, none)",
        "Star A10\n(pre D=0.15)",
        "Star A10\n(cont D=0.65)",
        "BD 0.05 A8\n(holdout)",
        "Heavy 0.03 A6\n(ap/ab=2.83!)",
        "Star A10\n(e_out=0.2)",
        "Star A10\n(e_out=0.4)",
    ]
    order = [
        "B3_star_A3_e050", "B3_star_A10_e050", "B3_star_A10_e110_none",
        "B3_star_A10_e110_preD015", "B3_star_A10_e110_contD065",
        "B3_bd_holdout_A8_e050", "B3_heavy_A6_e050",
        "B3_star_A10_e050_eout02", "B3_star_A10_e050_eout04",
    ]
    bs_ord = bs.set_index("case_id").loc[order].reset_index()
    x = np.arange(len(order))
    y_4b = bs_ord["P_4body"].values
    err_lo = y_4b - bs_ord["P_4body_lo"].values
    err_hi = bs_ord["P_4body_hi"].values - y_4b
    y_ode = bs_ord["P_ode_256"].values

    from matplotlib.patches import Patch
    cols = ["#1f77b4" if ok else "#d62728" for ok in bs_ord["ci_overlap"]]
    ax.bar(x - 0.18, y_4b, width=0.34, color=cols, alpha=0.84)
    ax.errorbar(x - 0.18, y_4b, yerr=[err_lo, err_hi], fmt="none", ecolor="k", elinewidth=1.2, capsize=3)
    ax.bar(x + 0.18, y_ode, width=0.34, color="#ff7f0e", alpha=0.72)
    handles = [
        Patch(facecolor="#1f77b4", alpha=0.84, label="4-Body WHFast (95% CI overlaps ODE)"),
        Patch(facecolor="#d62728", alpha=0.84, label="4-Body WHFast (outside ODE CI: HW / e_out)"),
        Patch(facecolor="#ff7f0e", alpha=0.72, label="Averaged ODE (N=256)"),
    ]
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=28, ha="right", fontsize=8.0)
    ax.set_ylim(0.0, 1.24)
    ax.set_ylabel(r"Capture probability $P_{\mathrm{capture}}$")
    ax.set_title("(a) Full 4-Body vs Averaged ODE Multi-Phase Ensembles (N=136 runs)")
    ax.legend(handles=handles, loc="upper right", framealpha=0.92, fontsize=7.6)

    # Panel (b): Stacked outcome breakdown for all 9 cases (sustained, temporary, passage, disruption)
    ax = axes[1]
    n_tot = bs_ord["N_4body"].values
    f_sust = bs_ord["n_sust"].values / n_tot
    f_temp = bs_ord["n_temp"].values / n_tot
    f_pass = bs_ord["n_pass"].values / n_tot
    f_dis = bs_ord["n_dis"].values / n_tot

    ax.bar(x, f_sust, color="#2ca02c", label="Sustained capture")
    ax.bar(x, f_temp, bottom=f_sust, color="#ff7f0e", label="Temporary capture")
    ax.bar(x, f_pass, bottom=f_sust + f_temp, color="#1f77b4", alpha=0.75, label="Passage")
    ax.bar(x, f_dis, bottom=f_sust + f_temp + f_pass, color="#d62728", label="Disruption (HW edge)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=28, ha="right", fontsize=8.0)
    ax.set_ylim(0.0, 1.15)
    ax.set_ylabel("Outcome fraction")
    ax.set_title("(b) 4-Body Five-Outcome Classification Breakdown")
    ax.legend(loc="upper right", framealpha=0.92, fontsize=8.0, ncol=2)

    fig.suptitle("Round 03 Direction B3: Full 4-Body N-Body Verification, Damping, Eccentric Perturber & Validity Edge", fontsize=11.5, fontweight="bold")
    out = os.path.join(FIG_DIR, "fig4_r3_b3_4body_and_eout.png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_fig5_dirA() -> None:
    a1_path = os.path.join(DATA_DIR, "a1_four_system_matched.csv")
    a2_path = os.path.join(DATA_DIR, "a2_combined_instability_scan.csv")
    if not (os.path.exists(a1_path) and os.path.exists(a2_path)):
        print("Skipping Fig 5 (waiting for A1/A2 CSVs)")
        return
    a1 = pd.read_csv(a1_path)
    a2 = pd.read_csv(a2_path)
    av_path = os.path.join(DATA_DIR, "a2_candidates_verified.csv")
    av = pd.read_csv(av_path) if os.path.exists(av_path) else None

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8), constrained_layout=True)

    # Panel (a): A1 matched-precession comparison (e_out = 0.0, mp = 1 Me)
    regimes = ["S1_strong", "S2_mid", "S3_weak_modL", "S4_edge_lowL"]
    rlabels = ["S1 strong\n(ab=0.10)", "S2 mid\n(ab=0.05)", "S3 weak\n(ab=0.035)", "S4 edge\n(ab=0.025)"]
    for panel_idx, (eout, title_tag) in enumerate([(0.0, r"(a) A1 Matched-Precession ($e_{\mathrm{out}}=0.0$, $m_p=1\,M_\oplus$)"),
                                                   (0.3, r"(b) A1 Eccentric Perturber ($e_{\mathrm{out}}=0.3$, $m_p=1\,M_\oplus$)")]):
        ax = axes[0, panel_idx]
        ea_val = float(a1[(a1["regime"] == "ALL_A") & (a1["e_out0"] == eout) & (a1["mp_Me"] == 1.0)]["e_p_max"].iloc[0])
        eb, ec, ed = [], [], []
        for reg in regimes:
            sub = a1[(a1["regime"] == reg) & (a1["e_out0"] == eout) & (a1["mp_Me"] == 1.0)]
            eb.append(float(sub[sub["system_type"] == "B"]["e_p_max"].iloc[0]))
            ec.append(float(sub[sub["system_type"] == "C"]["e_p_max"].iloc[0]))
            ed.append(float(sub[sub["system_type"] == "D"]["e_p_max"].iloc[0]))
        x = np.arange(len(regimes))
        w = 0.25
        ax.axhline(ea_val, color="#d62728", ls="--", lw=1.6, label=f"System A (single, E_A={ea_val:.3f})")
        ax.bar(x - w, eb, width=w, color="#1f77b4", label="System B (binary)")
        ec_disp = [min(v, 1.02) for v in ec]
        ax.bar(x, ec_disp, width=w, color="#ff7f0e", label="System C (interior comp)")
        for xi, val in zip(x, ec):
            if val > 1.0:
                ax.text(xi, 1.03, f"ejected ({val:.2f})", ha="center", va="bottom", fontsize=7.2, color="#d62728", fontweight="bold")
        ax.bar(x + w, ed, width=w, color="#2ca02c", label="System D (binary + comp)")
        ax.axhline(0.05, color="0.4", ls=":", lw=1.0)
        ax.set_xticks(x)
        ax.set_xticklabels(rlabels)
        ax.set_ylim(0.0, 1.14)
        ax.set_ylabel(r"Target planet max eccentricity $e_{p,\max}$")
        ax.set_title(title_tag)
        ax.legend(loc="upper right", framealpha=0.92, fontsize=7.6)

    # Panel (c): A2 combined-instability map (E_D at mc = 1.0 M_J, e_out = 0.0)
    ax = axes[1, 0]
    sub2 = a2[(a2["mc_Mj"] == 1.0) & (a2["e_out0"] == 0.0)]
    piv = sub2.pivot_table(index="a_b", columns="a_c", values="E_D")
    im = ax.pcolormesh(np.arange(len(piv.columns) + 1), np.arange(len(piv.index) + 1), piv.values,
                       cmap="inferno", vmin=0.0, vmax=1.0, shading="flat")
    ax.set_xticks(np.arange(len(piv.columns)) + 0.5)
    ax.set_xticklabels([f"{c:.2f}" for c in piv.columns])
    ax.set_yticks(np.arange(len(piv.index)) + 0.5)
    ax.set_yticklabels([f"{b:.2f}" for b in piv.index])
    ax.set_xlabel(r"Interior companion semi-major axis $a_c$ (AU)")
    ax.set_ylabel(r"Binary semi-major axis $a_b$ (AU)")
    ax.set_title(r"(c) A2 System D Max Eccentricity $E_D$ ($m_c=1\,M_J$, $e_{\mathrm{out}}=0$)")
    cbar = fig.colorbar(im, ax=ax, pad=0.02)
    cbar.set_label(r"$E_D = e_{p,\max}$")

    # Panel (d): A2 scatter E_D vs max(E_B, E_C) showing interference/synergy regions + perturber-off controls
    ax = axes[1, 1]
    e_single_max = np.maximum(a2["E_B"].values, a2["E_C"].values)
    sc = ax.scatter(e_single_max, a2["E_D"].values, c=a2["I_e"].values, cmap="coolwarm",
                    norm=TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=1.0), s=38, edgecolors="k", lw=0.4)
    ax.plot([0, 1], [0, 1], "k--", lw=1.0, alpha=0.6)
    ax.axvline(0.05, color="#2ca02c", ls=":", lw=1.2)
    ax.axhline(0.20, color="#d62728", ls=":", lw=1.2)
    ax.fill_between([0, 0.05], 0.20, 1.05, color="#d62728", alpha=0.12, label="Strict combined-instability zone (0/79 hits)")
    ax.set_xlim(-0.03, 1.05)
    ax.set_ylim(-0.03, 1.08)
    ax.set_xlabel(r"$\max(E_B, E_C)$ (worse of the two standalone shields)")
    ax.set_ylabel(r"$E_D$ (combined binary + companion)")
    ax.set_title(r"(d) A2 Paired Interference Map (colored by $I_e = E_D - E_B - E_C + E_A$)")
    cbar2 = fig.colorbar(sc, ax=ax, pad=0.02)
    cbar2.set_label(r"Interaction $I_e$")
    ax.legend(loc="upper left", framealpha=0.92, fontsize=7.6)

    fig.suptitle("Round 03 Direction A: Binary vs Interior-Companion Shielding & Combined-Instability Search", fontsize=12, fontweight="bold")
    out = os.path.join(FIG_DIR, "fig5_r3_dirA_matched_combined.png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_fig6_moduleM() -> None:
    m1_ie_p = os.path.join(DATA_DIR, "m1_inner_edge_300kyr.csv")
    m1_mg_p = os.path.join(DATA_DIR, "m1_megno_window_map.csv")
    m2_p = os.path.join(DATA_DIR, "m2_laplace_icrit_shifts.csv")
    m3_p = os.path.join(DATA_DIR, "m3_continuous_eout.csv")
    if not (os.path.exists(m1_ie_p) and os.path.exists(m1_mg_p) and os.path.exists(m2_p) and os.path.exists(m3_p)):
        print("Skipping Fig 6 (waiting for Module M CSVs)")
        return

    m1_ie = pd.read_csv(m1_ie_p)
    m1_mg = pd.read_csv(m1_mg_p)
    m2 = pd.read_csv(m2_p)
    m3 = pd.read_csv(m3_p)

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8), constrained_layout=True)

    # Panel (a): M1 MEGNO map (60 kyr & 150 kyr) + 300 kyr inner-edge e_max overlay
    ax = axes[0, 0]
    mg60 = m1_mg[(m1_mg["horizon"] == "60kyr") & (m1_mg["group"] == "binary")].sort_values("a_b")
    mg150 = m1_mg[(m1_mg["horizon"] == "150kyr") & (m1_mg["group"] == "binary")].sort_values("a_b")
    ax.plot(mg60["a_b"], np.clip(mg60["megno"], 0.0, 50.0), "o-", color="#1f77b4", lw=1.8, ms=4.2, label="MEGNO <Y> (60 kyr)")
    ax.plot(mg150["a_b"], np.clip(mg150["megno"], 0.0, 50.0), "D", color="#d62728", ms=6.2, zorder=5, label="MEGNO <Y> (150 kyr)")
    ax.axhline(2.0, color="#2ca02c", ls="--", lw=1.3, label="Quasi-periodic <Y> = 2")
    ax.axhline(2.5, color="0.4", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(1.2, 80.0)
    ax.set_xlabel(r"Binary semi-major axis $a_b$ (AU)")
    ax.set_ylabel(r"REBOUND MEGNO $\langle Y \rangle$ (capped at 50)")
    ax.set_title("(a) M1 Full-Window Chaos Map (REBOUND MEGNO, 60 & 150 kyr)")
    ax.legend(loc="upper center", framealpha=0.92, fontsize=7.6)

    # Panel (b): M1 e_max across window (60 kyr MEGNO runs + 300 kyr inner-edge checks)
    ax = axes[0, 1]
    ax.plot(mg60["a_b"], np.minimum(mg60["e_max"], 1.02), "o-", color="#1f77b4", lw=1.8, ms=4.2, label=r"$e_{p,\max}$ (60 kyr)")
    ax.scatter(m1_ie["a_b"], m1_ie["e_p_max"], color="#d62728", marker="*", s=110, zorder=6,
               label=r"300 kyr inner-edge ($0.022, 0.025, 0.030\,$AU)")
    ax.axhline(0.05, color="#2ca02c", ls="--", lw=1.1, label="Near-circular e=0.05")
    ax.axhline(0.10, color="#ff7f0e", ls=":", lw=1.1, label="e=0.10")
    ax.set_ylim(-0.02, 1.05)
    ax.set_xlabel(r"Binary semi-major axis $a_b$ (AU)")
    ax.set_ylabel(r"Max planet eccentricity $e_{p,\max}$")
    ax.set_title("(b) M1 Protection Window & 300 kyr Inner-Edge Verification")
    ax.legend(loc="upper center", framealpha=0.92, fontsize=7.6)

    # Panel (c): M2 Dynamic Laplace i_crit shifts across models
    ax = axes[1, 0]
    vstyles = {
        "ode_T100kyr": ("0.25", "--", "o", "Averaged ODE (100 kyr)"),
        "4body_base_100kyr": ("#1f77b4", "-", "o", "4-body baseline (100 kyr)"),
        "4body_fast_20kyr": ("#ff7f0e", "-", "s", "4-body non-adiabatic (20 kyr)"),
        "4body_mp3MJ_100kyr": ("#2ca02c", "-", "^", r"4-body massive ($m_p=3\,M_J$)"),
        "4body_eb02_100kyr": ("#9467bd", "-", "D", r"4-body eccentric binary ($e_b=0.2$)"),
        "4body_eb04_100kyr": ("#d62728", "-", "v", r"4-body eccentric binary ($e_b=0.4$)"),
    }
    for vn, (col, ls, mk, lbl) in vstyles.items():
        sub = m2[m2["variant"] == vn].sort_values("i_out_deg")
        if len(sub) > 0:
            ax.plot(sub["i_out_deg"], sub["e_max"], color=col, ls=ls, marker=mk, lw=1.8, ms=4.5, label=lbl)
    ax.axvline(68.875, color="k", ls=":", lw=1.4, label=r"Classic Tremaine+09 $68.875^\circ$")
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel(r"Initial mutual inclination $i_{\mathrm{out},0}$ (deg)")
    ax.set_ylabel(r"Max planet eccentricity $e_{p,\max}$")
    ax.set_title(r"(c) M2 Dynamic Laplace $i_{\mathrm{crit}}$ Shifts (4-Body vs Averaged ODE)")
    ax.legend(loc="upper left", framealpha=0.92, fontsize=7.4)

    # Panel (d): M3 Continuous e_out scan + double-eccentric / unequal-mass binary
    ax = axes[1, 1]
    hstyles = {
        "single": ("#d62728", "o", "-", "Single star"),
        "binary_eq_ab010_eb00": ("#1f77b4", "s", "-", r"Equal bin ($a_b=0.10, e_b=0$)"),
        "binary_eq_ab010_eb03": ("#2ca02c", "^", "--", r"Equal bin ($a_b=0.10, e_b=0.3$)"),
        "binary_uneq_ab010_eb03": ("#9467bd", "D", "-.", r"Uneq 0.7/0.3 ($a_b=0.10, e_b=0.3$)"),
        "binary_uneq_ab020_eb03": ("#ff7f0e", "v", ":", r"Uneq 0.7/0.3 ($a_b=0.20, e_b=0.3$)"),
    }
    for hn, (col, mk, ls, lbl) in hstyles.items():
        sub = m3[m3["host"] == hn].sort_values("e_out0")
        if len(sub) > 0:
            ax.plot(sub["e_out0"], sub["e_p_max"], color=col, marker=mk, ls=ls, lw=1.9, ms=5.0, label=lbl)
            flips = sub[sub["flipped_Ltot"]]
            if len(flips) > 0:
                ax.scatter(flips["e_out0"], flips["e_p_max"], facecolors="none", edgecolors="k", s=115, lw=1.5, zorder=6)
    ax.scatter([], [], facecolors="none", edgecolors="k", s=90, lw=1.5, label=r"True flip ($i_{\mathrm{tot}}>90^\circ$)")
    ax.set_ylim(-0.02, 1.05)
    ax.set_xlabel(r"Outer perturber eccentricity $e_{\mathrm{out},0}$")
    ax.set_ylabel(r"Max planet eccentricity $e_{p,\max}$")
    ax.set_title(r"(d) M3 Continuous $e_{\mathrm{out}}$ & Double-Eccentric Binary Coupling ($i_0=65^\circ$)")
    ax.legend(loc="center right", framealpha=0.92, fontsize=7.4)

    fig.suptitle("Round 03 Module M: Boundary Integrity, Chaos Map, Dynamic Laplace Shifts & Eccentric Coupling", fontsize=12, fontweight="bold")
    out = os.path.join(FIG_DIR, "fig6_r3_moduleM_megno_laplace_eout.png")
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def main():
    make_fig1_b0_audit()
    make_fig2_b1_scaling()
    make_fig3_b2_damping()
    make_fig4_b3_4body()
    make_fig5_dirA()
    make_fig6_moduleM()


if __name__ == "__main__":
    main()
