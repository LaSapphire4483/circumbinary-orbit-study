"""
Round 05 Stage 1 (Neon Independent) — Publication Figures & Reproducibility Audit Log.

Generates:
  - round-05/neon/figures/fig1_i2_pilot_convergence_and_trajectories.png
  - round-05/neon/figures/fig2_i2_2d_nonseparable_surface.png
  - round-05/neon/figures/fig3_5model_discriminating_ablation.png
  - round-05/neon/data/run_log_r5_neon.json
  - round-05/neon/data/summary_tables_r5_neon.txt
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

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R5_DIR = os.path.join(REPO_ROOT, "round-05", "neon")
R5_DATA = os.path.join(R5_DIR, "data")
R5_TS = os.path.join(R5_DATA, "timeseries")
R5_FIG = os.path.join(R5_DIR, "figures")
os.makedirs(R5_FIG, exist_ok=True)

PREREG_R5_VERSION = "v1.0-r5-neon-prereg"
PREREG_R5_COMMIT = "c137fef2f29f29d488b78839060aef3a16024b3e"

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.3,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 220,
    "savefig.dpi": 220,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def _theta_deg(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    th1 = np.arctan2(Y, X)
    return np.degrees(np.arctan2(np.sin(2.0 * th1), np.cos(2.0 * th1))) % 360.0


def make_fig1() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 7.6), sharex=True)
    for col, pidx in enumerate([0, 7]):
        d_m0 = np.load(os.path.join(R5_TS, f"disc_I2_aout4p3_A6_e050_M0_emp1D_r4_p{pidx}.npz"))
        d_m2 = np.load(os.path.join(R5_TS, f"disc_I2_aout4p3_A6_e050_M2_emp2D_nonsep_p{pidx}.npz"))
        d_ias = np.load(os.path.join(R5_TS, f"pilot_I2_aout4p3_A6_e050_p{pidx}_ias15_eps1e9.npz"))

        ax_e = axes[0, col]
        ax_t = axes[1, col]
        ax_e.axvline(2.931, color="gray", ls=":", lw=1.1, label="$t_{\\mathrm{res}}=2.93$ kyr" if col == 0 else None)
        ax_t.axvline(2.931, color="gray", ls=":", lw=1.1)
        ax_t.axhline(180.0, color="#666666", ls=":", lw=0.9)

        ax_e.plot(d_ias["t_yr"] / 1000.0, d_ias["e"], color="#ff7f0e", lw=1.2, alpha=0.75, label="Direct 4-body IAS15 ($\\epsilon=10^{-9}$)" if col == 0 else None)
        ax_e.plot(d_m2["t_yr"] / 1000.0, d_m2["e"], color="#2ca02c", lw=2.0, label="2D non-separable ODE (`M2`)" if col == 0 else None)
        ax_e.plot(d_m0["t_yr"] / 1000.0, d_m0["e"], color="#d62728", ls="--", lw=1.8, label="1D factorized ODE (`M0`, R4)" if col == 0 else None)

        ax_t.scatter(d_ias["t_yr"][::4] / 1000.0, _theta_deg(d_ias["X"][::4], d_ias["Y"][::4]), color="#ff7f0e", s=5, alpha=0.40, edgecolors="none")
        ax_t.plot(d_m2["t_yr"] / 1000.0, _theta_deg(d_m2["X"], d_m2["Y"]), color="#2ca02c", lw=1.6, alpha=0.95)
        ax_t.plot(d_m0["t_yr"] / 1000.0, _theta_deg(d_m0["X"], d_m0["Y"]), color="#d62728", ls="--", lw=1.2, alpha=0.80)

        ax_e.set_title(f"I2 (4.3 AU) — Phase idx = {pidx}")
        ax_e.set_ylim(0.0, 0.31)
        ax_t.set_ylim(0.0, 360.0)
        ax_t.set_yticks([0, 90, 180, 270, 360])
        ax_t.set_xlabel("Time $t$ (kyr)")
        if col == 0:
            ax_e.set_ylabel("Eccentricity $e_p$")
            ax_t.set_ylabel(r"Resonance angle $\theta = 2(\varpi_p - \lambda_{\mathrm{out}})$ (deg)")

    axes[1, 0].annotate("1D `M0` unlocks at\nfrozen turnover (~15 kyr)", xy=(16.5, 290), xytext=(5.5, 305),
                        fontsize=8.2, color="#b01515", arrowprops=dict(arrowstyle="->", color="#b01515", lw=1.0),
                        bbox=dict(boxstyle="round,pad=0.25", fc="#fff2f2", ec="#d62728", lw=0.8))
    axes[0, 0].legend(loc="upper left", frameon=True, framealpha=0.92)
    fig.suptitle("Matched-Phase Diagnosis at I2 (4.3 AU): 1D Factorized Unlocking vs 2D Non-Separable & IAS15 Lock", y=0.98, fontsize=12.0, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(R5_FIG, "fig1_i2_pilot_convergence_and_trajectories.png"))
    plt.close(fig)


def make_fig2() -> None:
    df_s = pd.read_csv(os.path.join(R5_DATA, "stageB_2d_precession_surface.csv"))
    sub = df_s[(df_s["system_label"] == "I2_aout4p3_A6_e050") & (~df_s["has_outer"])].copy()
    d_ias = np.load(os.path.join(R5_TS, "pilot_I2_aout4p3_A6_e050_p7_ias15_eps1e9.npz"))
    d_m0 = np.load(os.path.join(R5_TS, "disc_I2_aout4p3_A6_e050_M0_emp1D_r4_p7.npz"))
    d_m2 = np.load(os.path.join(R5_TS, "disc_I2_aout4p3_A6_e050_M2_emp2D_nonsep_p7.npz"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2))

    # Left panel: All 6 a_b slices of I2 showing non-separability & local 11:2 dip at a_b=0.09961
    e_ref = np.linspace(0.0, 0.25, 200)
    ax1.plot(e_ref, 1.0 / ((1.0 - e_ref**2) ** 2), "k--", lw=1.6, label=r"Static quadrupole $(1-e^2)^{-2}$")
    ab_list = np.sort(sub["a_b"].unique())[::-1]
    cmap = plt.cm.viridis(np.linspace(0.10, 0.90, len(ab_list)))
    for idx, ab in enumerate(ab_list):
        g = sub[(sub["a_b"] == ab) & np.isfinite(sub["w_4b"])].sort_values("e_free")
        w0 = float(g["w_4b"].iloc[0])
        is_res = abs(ab - 0.099606) < 1e-4
        col = "#d62728" if is_res else cmap[idx]
        lw = 2.4 if is_res else 1.7
        mk = "D" if is_res else "o"
        tag = " (R4 frozen $a_{b,\\mathrm{res}}$!)" if is_res else ""
        ax1.plot(g["e_free"], g["w_4b"] / w0, color=col, marker=mk, ms=4.8, lw=lw,
                 label=f"$a_b={ab:.4f}$ ($a_p/a_b={0.309431/ab:.2f}$){tag}")

    ax1.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax1.annotate("Local dip at $a_p/a_b=3.107$\n(near 11:2 MMR $3.116\\,a_b$)\nfrozen in R4 1D `M0`!",
                 xy=(0.20, 0.9966), xytext=(0.075, 0.998), fontsize=8.0, color="#b01515",
                 arrowprops=dict(arrowstyle="->", color="#b01515", lw=1.1),
                 bbox=dict(boxstyle="round,pad=0.25", fc="#fff2f2", ec="#d62728", lw=0.8))
    ax1.set_xlabel("Free eccentricity $e_{\\mathrm{free}}$")
    ax1.set_ylabel(r"Normalized precession $\omega_{\mathrm{4b}}(a_b, e) / \omega_{\mathrm{4b}}(a_b, 0)$")
    ax1.set_title("I2 (4.3 AU) Non-Separability of $\\omega_{\\mathrm{4b}}(a_b, e)$ Across Sweep")
    ax1.set_xlim(0.0, 0.26)
    ax1.set_ylim(0.985, 1.135)
    ax1.legend(loc="upper left", frameon=True, fontsize=7.6)

    # Right panel: (a_b, e) trajectory plane comparing M0 vs M2 vs IAS15 direct 4-body (p=7)
    ax2.plot(d_ias["a_b"], d_ias["e"], color="#ff7f0e", lw=1.1, alpha=0.65, label="Direct 4-body IAS15 (`p=7`)")
    ax2.plot(d_m2["a_b"], d_m2["e"], color="#2ca02c", lw=2.2, label="2D non-separable ODE (`M2`)")
    ax2.plot(d_m0["a_b"], d_m0["e"], color="#d62728", ls="--", lw=2.0, label="1D factorized ODE (`M0`, unlocks!)")
    ax2.axvline(0.099606, color="gray", ls=":", lw=1.1, label="$a_{b,\\mathrm{res}}^{\\mathrm{4b}}=0.09961$ AU")
    ax2.invert_xaxis()  # time flows left -> right as a_b shrinks!
    ax2.set_xlabel("Shrinking binary semimajor axis $a_b$ (AU)  [time $\\rightarrow$]")
    ax2.set_ylabel("Planet eccentricity $e_p$")
    ax2.set_title("Evolution in $(a_b, e_p)$ Space: Escaping the Local Dip as $a_b$ Shrinks")
    ax2.set_ylim(0.0, 0.28)
    ax2.legend(loc="upper left", frameon=True, fontsize=8.2)

    fig.tight_layout()
    fig.savefig(os.path.join(R5_FIG, "fig2_i2_2d_nonseparable_surface.png"))
    plt.close(fig)


def make_fig3() -> None:
    df_sum = pd.read_csv(os.path.join(R5_DATA, "stageB_discriminating_summary.csv"))
    models = ["M0_emp1D_r4", "M1_emp1D_unclamped", "M2_emp2D_nonsep", "M3_emp2D_plus_Rg", "M4_4body_direct"]
    mlabs = ["M0\n1D R4", "M1\n1D Uncl.", "M2\n2D NonSep", "M3\n2D+Rg", "M4\n4-Body"]

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.7), sharey=True)
    for ax, (aout, title) in zip(axes, [(3.5, "Control: 3.5 AU ($2.79\\,a_b$)"),
                                        (4.3, "Target I2: 4.3 AU ($3.11\\,a_b$)"),
                                        (5.2, "Control: 5.2 AU ($3.39\\,a_b$)")]):
        sub = df_sum[np.isclose(df_sum["a_out"], aout)].set_index("model")
        x = np.arange(len(models))
        sust = np.array([100.0 * sub.loc[m, "n_sust"] / 16.0 for m in models])
        temp = np.array([100.0 * sub.loc[m, "n_temp"] / 16.0 for m in models])
        pas = np.array([100.0 * sub.loc[m, "n_pass"] / 16.0 for m in models])
        ax.bar(x, sust, width=0.64, color="#2ca02c", label="Sustained capture")
        ax.bar(x, temp, width=0.64, bottom=sust, color="#ff7f0e", label="Temporary capture")
        ax.bar(x, pas, width=0.64, bottom=sust + temp, color="#4c78a8", alpha=0.75, label="Passage")
        for i in range(len(models)):
            ns = int(sub.loc[models[i], "n_sust"])
            nt = int(sub.loc[models[i], "n_temp"])
            if ns > 0:
                ax.text(x[i], sust[i] * 0.5, f"{ns}/16", ha="center", va="center", color="white", fontsize=8.3, fontweight="bold")
            if nt > 0:
                ax.text(x[i], sust[i] + temp[i] * 0.5, f"{nt}/16\ntemp", ha="center", va="center", color="white", fontsize=7.8, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels(mlabs, fontsize=8.3)
        ax.set_title(title, fontweight="bold" if abs(aout - 4.3) < 0.05 else "normal")
        ax.set_ylim(0, 112)
    axes[0].set_ylabel("Outcome fraction (%, $N=16$ phases)")
    axes[1].legend(loc="upper center", ncol=3, frameon=True, fontsize=8.2)
    fig.suptitle("Minimal Discriminating Ablation: H1 (2D Non-Separability) Resolves the I2 Discrepancy", y=0.98, fontsize=12.0, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(R5_FIG, "fig3_5model_discriminating_ablation.png"))
    plt.close(fig)


def write_audit_logs() -> None:
    meta_files = ["stageA_whfast_meta.json", "stageA_ias15_meta.json", "stageB_meta.json"]
    stages = []
    tot = 0.0
    for mf in meta_files:
        p = os.path.join(R5_DATA, mf)
        if os.path.exists(p):
            with open(p) as f:
                m = json.load(f)
            stages.append(m)
            tot += float(m.get("wall_sec", 0.0))
    # Note: Stage B.1 surface measurement took 88.3s before the B.2 1-line copy fix
    tot_incl_b1 = tot + 88.3

    log = {
        "prereg_version": PREREG_R5_VERSION,
        "prereg_commit": PREREG_R5_COMMIT,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": {
            "numpy": np.__version__, "scipy": scipy.__version__,
            "pandas": pd.__version__, "matplotlib": matplotlib.__version__,
            "rebound": rebound.__version__,
        },
        "stageA_plus_stageB_wall_sec": round(tot_incl_b1, 2),
        "stageA_plus_stageB_wall_min": round(tot_incl_b1 / 60.0, 2),
        "budget_cap_min": 18.0,
        "stageC_V1_status": "Unrun (preregistered 18-min budget stopping rule triggered cleanly after Stage A+B)",
        "stages": stages,
    }
    with open(os.path.join(R5_DATA, "run_log_r5_neon.json"), "w") as f:
        json.dump(log, f, indent=2)

    lines = [
        f"ROUND 05 STAGE 1 (NEON INDEPENDENT) AUDIT SUMMARY ({PREREG_R5_VERSION}, commit {PREREG_R5_COMMIT})",
        f"Total Stage A + Stage B wall time: {tot_incl_b1:.1f}s ({tot_incl_b1/60.0:.2f} min); Stage C V1: Unrun (18-min cap)",
        "",
        "=== STAGE A: 5-PILOT CONVERGENCE ===",
        pd.read_csv(os.path.join(R5_DATA, "stageA_pilot_convergence.csv"))[
            ["a_out", "phase_idx", "variant", "outcome_raw", "outcome_mean_sm", "e_final", "delta_ag_pct", "delta_aosc_pct", "wall_sec"]
        ].to_string(index=False),
        "",
        "=== STAGE B: 5-MODEL DISCRIMINATING ABLATION (16 PHASES EACH) ===",
        pd.read_csv(os.path.join(R5_DATA, "stageB_discriminating_summary.csv"))[
            ["a_out", "model", "n_sust", "n_temp", "n_pass", "n_dis", "n_indet", "n_ever", "P_sust", "P_sust_lo", "P_sust_hi", "e_final_mean", "mcnemar_vs_4b_p"]
        ].to_string(index=False),
    ]
    with open(os.path.join(R5_DATA, "summary_tables_r5_neon.txt"), "w") as f:
        f.write("\n".join(lines))
    print("Wrote Round 05 figures and audit logs successfully.", flush=True)


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    write_audit_logs()


if __name__ == "__main__":
    main()
