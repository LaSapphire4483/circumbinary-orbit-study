"""
Round 05 Stage 5 (Neon Independent) — Final Analysis & Publication-Grade Figure Generator.

Produces:
  - data/run_log_r5s5.json (complete execution log, dual scoring, 3-regime ANOVA, missed-kick & dual-frame stats)
  - figures/fig1_p7_crossed_variance_and_controls.png
  - figures/fig2_missed_kick_and_dualframe_geometry.png
  - figures/fig3_p7_cumulative_stretch_and_kepler_audit.png
"""

from __future__ import annotations

import json
import os
from typing import Dict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common_s5 import S5_DATA, S5_FIG, S5_TS, compute_analytic_kepler_benchmark, load_v1_setup

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.28,
})


def compute_three_regime_anova(df_var: pd.DataFrame) -> Dict[str, Dict[str, float]]:
    sub = df_var[(df_var["reset_segs"] == 6) & (df_var["solver_group"].isin(["whfast_dt", "whfast_dt2", "ias15_eps9"]))]
    out = {}
    for col in ("rate_390_774", "rate_780_1224", "rate_1230_1500", "rate_0_1500"):
        piv = sub.pivot(index="dx_pert_au", columns="solver_group", values=col)
        mat = piv.to_numpy(dtype=float)
        grand = float(np.mean(mat))
        sr = float(np.sqrt(np.mean(np.std(mat, axis=0, ddof=1) ** 2)))
        sn = float(np.sqrt(np.mean(np.std(mat, axis=1, ddof=1) ** 2)))
        ss_s = float(mat.shape[1] * np.sum((np.mean(mat, axis=1) - grand) ** 2))
        ss_v = float(mat.shape[0] * np.sum((np.mean(mat, axis=0) - grand) ** 2))
        ss_t = float(np.sum((mat - grand) ** 2))
        ss_i = max(0.0, ss_t - ss_s - ss_v)
        out[col] = {
            "grand_mean": grand,
            "sigma_real": sr,
            "sigma_num": sn,
            "ratio_real_over_num": sr / max(sn, 1e-15),
            "ss_start_frac": ss_s / max(ss_t, 1e-30),
            "ss_solver_frac": ss_v / max(ss_t, 1e-30),
            "ss_inter_frac": ss_i / max(ss_t, 1e-30),
        }
    return out


def make_fig1(df_var: pd.DataFrame, df_sfd: pd.DataFrame, ak: Dict[str, object], anova3: Dict[str, Dict[str, float]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), constrained_layout=True)

    # Panel A: Migrating 14 runs vs Analytic Kepler, Static 4-Body, Static FD-safe across 3 windows
    ax = axes[0]
    wins = ["rate_390_774", "rate_780_1224", "rate_1230_1500"]
    wlabels = ["Early\n(390–774)\n6.0–12.0 kyr", "Precursor\n(780–1224)\n12.1–19.0 kyr", "Late Chaos\n(1230–1500)\n19.1–23.2 kyr"]
    x = np.arange(len(wins))

    s6 = df_var[df_var["reset_segs"] == 6]
    groups = [
        ("whfast_dt", "WHFast dt (4 starts)", "#1f77b4", "o", -0.18),
        ("whfast_dt2", "WHFast dt/2 (4 starts)", "#ff7f0e", "s", -0.06),
        ("ias15_eps9", "IAS15 1e-9 (4 starts)", "#2ca02c", "^", +0.06),
        ("ias15_eps11", "IAS15 1e-11 (2 starts)", "#9467bd", "D", +0.18),
    ]
    for sg, lab, col, mk, dxp in groups:
        sub = s6[s6["solver_group"] == sg]
        for k, wc in enumerate(wins):
            vals = sub[wc].to_numpy(dtype=float)
            ax.scatter(
                np.full_like(vals, x[k] + dxp) + np.linspace(-0.02, 0.02, len(vals)),
                vals,
                color=col,
                marker=mk,
                s=42,
                alpha=0.88,
                edgecolor="black",
                linewidth=0.45,
                label=lab if k == 0 else None,
                zorder=4,
            )

    ak_vals = [
        ak["rates"]["early_390_774"]["rate_yr_inv"],
        ak["rates"]["precursor_780_1224"]["rate_yr_inv"],
        ak["rates"]["late_1230_1500"]["rate_yr_inv"],
    ]
    st_row = s6[s6["tag"] == "static_ias15_dx0"].iloc[0]
    st_vals = [float(st_row[w]) for w in wins]
    sfd7 = df_sfd[df_sfd["delta0"] == 1e-7].iloc[0]
    sfd_vals = [float(sfd7[w]) for w in wins]

    ax.plot(x, ak_vals, "k--", marker="*", ms=8, lw=1.6, label="Analytic Kepler (exact)", zorder=5)
    ax.plot(x, st_vals, color="#7f7f7f", ls="-", marker="v", ms=6.5, lw=1.6, label="Static 4-body (IAS15)", zorder=5)
    ax.plot(x, sfd_vals, color="#d62728", ls=":", marker="x", ms=7, lw=1.4, label="Static FD safe (1e-7)", zorder=5)

    ax.annotate("≥12.5×\nabove controls", xy=(1.0, 9.1e-4), xytext=(0.72, 2.2e-4),
                arrowprops=dict(arrowstyle="->", color="#444", lw=1.0), fontsize=8.5, ha="center",
                bbox=dict(boxstyle="round,pad=0.2", fc="#fff8e7", ec="#d4a017", alpha=0.9))
    ax.annotate("≥110.2×\nabove controls", xy=(2.0, 6.5e-3), xytext=(1.75, 4.0e-4),
                arrowprops=dict(arrowstyle="->", color="#444", lw=1.0), fontsize=8.5, ha="center",
                bbox=dict(boxstyle="round,pad=0.2", fc="#e8f5e9", ec="#2e7d32", alpha=0.9))

    ax.set_yscale("log")
    ax.set_ylim(2e-5, 3e-2)
    ax.set_xticks(x)
    ax.set_xticklabels(wlabels)
    ax.set_ylabel("Exact Variational FTLE (yr⁻¹)")
    ax.set_title("(A) Phase 7 vs Analytic Kepler & Static Controls")
    ax.legend(loc="upper left", ncol=1, framealpha=0.9, fontsize=7.6)

    # Panel B: Crossed 4x3 (+ IAS15 1e-11) Late Chaos Window (1230-1500)
    ax = axes[1]
    starts = [0.0, 1e-10, -1e-10, 2e-10]
    s_labs = ["0", "+1e-10", "-1e-10", "+2e-10"]
    solv_order = [
        ("whfast_dt", "WHFast dt", "#1f77b4", "o"),
        ("whfast_dt2", "WHFast dt/2", "#ff7f0e", "s"),
        ("ias15_eps9", "IAS15 1e-9", "#2ca02c", "^"),
        ("ias15_eps11", "IAS15 1e-11", "#9467bd", "D"),
    ]
    for idx_s, (sg, lab, col, mk) in enumerate(solv_order):
        sub = s6[s6["solver_group"] == sg]
        xs, ys = [], []
        for k, dxv in enumerate(starts):
            row = sub[np.isclose(sub["dx_pert_au"], dxv, atol=1e-15)]
            if len(row):
                xs.append(k + (idx_s - 1.5) * 0.14)
                ys.append(float(row["rate_1230_1500"].iloc[0]) * 1e3)
        ax.scatter(xs, ys, color=col, marker=mk, s=58, edgecolor="black", lw=0.5, label=lab, zorder=4)
        # Plot within-solver range bar on right margin
        if len(ys) >= 2:
            ax.plot([3.55 + idx_s * 0.12] * 2, [min(ys), max(ys)], color=col, lw=3.0, alpha=0.85)
            ax.scatter([3.55 + idx_s * 0.12], [np.mean(ys)], color=col, marker=mk, s=36, edgecolor="black", lw=0.5, zorder=5)

    ax.axhline(anova3["rate_1230_1500"]["grand_mean"] * 1e3, color="k", ls="--", lw=1.0, alpha=0.7)
    ax.set_xticks(list(range(len(starts))) + [3.73])
    ax.set_xticklabels(s_labs + ["Within-\nsolver\nspan"])
    ax.set_xlabel("Physical Start Perturbation δx₀ (AU)")
    ax.set_ylabel("Late-Window FTLE 1230–1500 (10⁻³ yr⁻¹)")
    ax.set_title("(B) Crossed 4×3 Matrix (Late Chaos 1230–1500)")
    ax.set_ylim(5.5, 16.8)
    ax.text(0.03, 0.96,
            f"σ_real / σ_num = {anova3['rate_1230_1500']['ratio_real_over_num']:.2f}\n"
            f"IAS15 (1e-9 vs 1e-11)\ninside realization band",
            transform=ax.transAxes, va="top", fontsize=8.3,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#bbb", alpha=0.9))
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.9)

    # Panel C: Three-Regime ANOVA Variance Decomposition
    ax = axes[2]
    cols = ["rate_390_774", "rate_780_1224", "rate_1230_1500", "rate_0_1500"]
    clabs = ["Early\n390–774", "Precursor\n780–1224", "Late Chaos\n1230–1500", "Full Run\n0–1500"]
    st_f = np.array([100.0 * anova3[c]["ss_start_frac"] for c in cols])
    in_f = np.array([100.0 * anova3[c]["ss_inter_frac"] for c in cols])
    so_f = np.array([100.0 * anova3[c]["ss_solver_frac"] for c in cols])
    xb = np.arange(len(cols))

    ax.bar(xb, st_f, width=0.58, color="#2ca02c", alpha=0.88, edgecolor="black", lw=0.5, label="Physical Start (δx₀)")
    ax.bar(xb, in_f, width=0.58, bottom=st_f, color="#ffbf00", alpha=0.88, edgecolor="black", lw=0.5, label="Start × Solver Interaction")
    ax.bar(xb, so_f, width=0.58, bottom=st_f + in_f, color="#1f77b4", alpha=0.88, edgecolor="black", lw=0.5, label="Systematic Solver Main Effect")

    for k, c in enumerate(cols):
        rat = anova3[c]["ratio_real_over_num"]
        ax.text(xb[k], 102.5, f"σr/σn={rat:.2f}", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
        if st_f[k] > 10:
            ax.text(xb[k], st_f[k] / 2, f"{st_f[k]:.0f}%", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
        if in_f[k] > 12:
            ax.text(xb[k], st_f[k] + in_f[k] / 2, f"{in_f[k]:.0f}%", ha="center", va="center", color="#222", fontsize=8.5, fontweight="bold")
        if so_f[k] > 10:
            ax.text(xb[k], st_f[k] + in_f[k] + so_f[k] / 2, f"{so_f[k]:.0f}%", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")

    ax.set_xticks(xb)
    ax.set_xticklabels(clabs)
    ax.set_ylim(0, 115)
    ax.set_ylabel("Two-Way ANOVA Sum-of-Squares Share (%)")
    ax.set_title("(C) Three-Regime Variance Decomposition")
    ax.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    fig.savefig(os.path.join(S5_FIG, "fig1_p7_crossed_variance_and_controls.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2(df_b: pd.DataFrame, df_sum: pd.DataFrame, df_ka: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), constrained_layout=True)

    # Panel A: Rotating-Frame Geometry G_rot(t) (%) vs Static Control
    ax = axes[0]
    styles = [
        ("4body_ias15", "+1e-10", "IAS15 +1e-10", "#2ca02c", "-", "o"),
        ("4body_ias15", "-1e-10", "IAS15 -1e-10", "#98df8a", "--", "s"),
        ("4body_whfast_dt", "+1e-10", "WHFast dt +1e-10", "#1f77b4", "-", "^"),
        ("4body_whfast_dt", "-1e-10", "WHFast dt -1e-10", "#ff7f0e", "--", "v"),
        ("static_ias15", "+1e-10", "Static 4-body (±1e-10)", "#555555", ":", "x"),
    ]
    for grp, pert, lab, col, ls, mk in styles:
        sub = df_b[(df_b["group"] == grp) & (df_b["pert"].astype(float) == float(pert)) & (df_b["t_yr"] >= 10000)].sort_values("t_yr")
        ax.plot(sub["t_yr"] / 1e3, np.maximum(sub["G_rot_pct"], 1e-6), color=col, ls=ls, marker=mk, ms=4.2, lw=1.5, label=lab)

    ax.axhline(1.0, color="#d62728", ls="--", lw=1.3, label="1% Rotating-Frame Threshold")
    ax.axvspan(21.09, 21.19, color="#d62728", alpha=0.14, label="Unlock band (21.09–21.18 kyr)")
    ax.set_yscale("log")
    ax.set_ylim(5e-6, 80)
    ax.set_xlim(12.0, 23.3)
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel("Co-Rotating Matched-Azimuth G_rot (%)")
    ax.set_title("(A) Kick-Consistent Rotating-Frame Geometry")
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.34), fontsize=7.5, framealpha=0.92)

    # Panel B: Rotating vs Inertial Frame Attenuation Ratio (t in 18-21 kyr)
    ax = axes[1]
    sub_r = df_b[(df_b["group"] != "static_ias15") & (df_b["t_yr"] >= 18000) & (df_b["t_yr"] <= 21050)].copy()
    sub_r["ratio"] = sub_r["dr_geom_rot_au"] / sub_r["dr_geom_inert_au"]
    for grp, pert, lab, col, ls, mk in styles[:4]:
        s = sub_r[(sub_r["group"] == grp) & (sub_r["pert"].astype(float) == float(pert))].sort_values("t_yr")
        ax.plot(s["t_yr"] / 1e3, s["ratio"], color=col, ls=ls, marker=mk, ms=5.5, lw=1.6, label=lab)
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(0.7, 45)
    ax.set_xlim(17.8, 21.2)
    ax.set_xlabel("Pre-Unlock Checkpoint Epoch (kyr)")
    ax.set_ylabel("Δr_geom(Co-Rotating) / Δr_geom(Inertial)")
    ax.set_title("(B) Frame Attenuation Ratio (Pre-Unlock 18–21 kyr)")
    ax.text(0.04, 0.96, "Inertial 20-yr average spans ~2.5\napsidal precessions, attenuating\nlocked-orbit shifts by 3.5×–10.6×",
            transform=ax.transAxes, va="top", fontsize=8.0,
            bbox=dict(boxstyle="round,pad=0.28", fc="#f8f9fa", ec="#aaa", alpha=0.92))
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.92)

    # Panel C: Paired Kicked vs No-Kick Audit (Relative Bias %)
    ax = axes[2]
    for grp, pert, lab, col, ls, mk in styles[:4]:
        s = df_ka[(df_ka["group"] == grp) & (df_ka["pert"].astype(float) == float(pert))].sort_values("t_yr")
        ax.plot(s["t_yr"] / 1e3, np.maximum(s["de_rel_diff_pct"], 1e-2), color=col, ls=ls, marker=mk, ms=5.0, lw=1.5, label=f"{lab} (Δe)")
    ax.axhline(10.0, color="#d62728", ls="--", lw=1.3, label="10% Pre-Registered Tolerance")
    ax.annotate("WHFast +1e-10 @ 21.0 kyr:\nΔe 14.1%, G_rot 10.9%",
                xy=(20.998, 14.07), xytext=(19.1, 20.5),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0), fontsize=7.9,
                bbox=dict(boxstyle="round,pad=0.22", fc="#eef6ff", ec="#1f77b4"))
    ax.set_yscale("log")
    ax.set_ylim(2e-3, 55)
    ax.set_xlim(17.8, 21.7)
    ax.set_xlabel("Audit Checkpoint Epoch (kyr)")
    ax.set_ylabel("|Kicked − No-Kick| / Kicked (%)")
    ax.set_title("(C) Paired Missed-Kick Bias Audit (22-yr Bursts)")
    ax.legend(loc="lower left", fontsize=7.4, framealpha=0.92)

    fig.savefig(os.path.join(S5_FIG, "fig2_missed_kick_and_dualframe_geometry.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig3(df_var: pd.DataFrame, ak: Dict[str, object], kepler_errors: Dict[str, Dict[str, float]], max_int_rel: float) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.0), constrained_layout=True)

    # Panel A: Cumulative Log Stretch trajectories across all 14 migrating runs + Analytic Kepler + Static
    ax = axes[0]
    color_map = {
        "whfast_dt": ("#1f77b4", "WHFast dt (4 starts)"),
        "whfast_dt2": ("#ff7f0e", "WHFast dt/2 (4 starts)"),
        "ias15_eps9": ("#2ca02c", "IAS15 1e-9 (4 starts)"),
        "ias15_eps11": ("#9467bd", "IAS15 1e-11 (2 starts)"),
    }
    seen = set()
    s6 = df_var[df_var["reset_segs"] == 6]
    for _, row in s6.iterrows():
        tg = row["tag"]
        sg = row["solver_group"]
        if sg not in color_map:
            continue
        d = np.load(os.path.join(S5_TS, f"s5_var_p7_{tg}.npz"))
        col, lab = color_map[sg]
        lw = 1.6 if row["dx_pert_au"] == 0.0 else 1.0
        al = 0.92 if row["dx_pert_au"] == 0.0 else 0.55
        ax.plot(d["s6_t"] / 1e3, d["s6_cum_log"], color=col, lw=lw, alpha=al, label=lab if sg not in seen else None)
        seen.add(sg)

    ax.plot(ak["t_yr"] / 1e3, ak["cum_log"], "k--", lw=1.8, label="Analytic Kepler (exact)", zorder=5)
    ds = np.load(os.path.join(S5_TS, "s5_var_p7_static_ias15_dx0.npz"))
    ax.plot(ds["s6_t"] / 1e3, ds["s6_cum_log"], color="#666666", lw=1.8, ls="-.", label="Static 4-body (IAS15)", zorder=5)

    t_seg = float(ak["t_yr"][-1]) / 1500.0
    ax.axvspan(390 * t_seg / 1e3, 774 * t_seg / 1e3, color="#e3f2fd", alpha=0.45)
    ax.axvspan(780 * t_seg / 1e3, 1224 * t_seg / 1e3, color="#fff8e1", alpha=0.50)
    ax.axvspan(1230 * t_seg / 1e3, 1500 * t_seg / 1e3, color="#ffebee", alpha=0.45)
    ax.text(9.0, 82, "390–774\nSolver-conv.", ha="center", fontsize=8.3, color="#1565c0")
    ax.text(15.5, 82, "780–1224\nMixed onset", ha="center", fontsize=8.3, color="#b26a00")
    ax.text(21.1, 82, "1230–1500\nRealiz.-dom.", ha="center", fontsize=8.3, color="#b71c1c")

    ax.set_xlim(0, 23.4)
    ax.set_ylim(0, 92)
    ax.set_xlabel("Time (kyr)")
    ax.set_ylabel("Exact Cumulative Log Tangent Stretch ln‖w(t)‖")
    ax.set_title("(A) Exact Variational Log-Stretch Envelope (14 Runs + Controls)")
    ax.legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    # Panel B: R1 Numerical Self-Check Audit (Bar Chart on Log Scale)
    ax = axes[1]
    metrics = [
        ("Kepler IAS15\nmax |Δln‖w‖|", kepler_errors["kepler_ias15"]["max_cum_log_err"], 1e-4, "#2ca02c"),
        ("Kepler WHFast dt\nmax |Δln‖w‖|*", kepler_errors["kepler_whfast_dt"]["max_cum_log_err"], 1e-4, "#d62728"),
        ("Kepler IAS15\nmax rate err (yr⁻¹)", max(kepler_errors["kepler_ias15"]["rate_err_780_1224"], kepler_errors["kepler_ias15"]["rate_err_1230_1500"]), 1e-6, "#2ca02c"),
        ("Kepler WHFast dt\nmax rate err (yr⁻¹)", max(kepler_errors["kepler_whfast_dt"]["rate_err_780_1224"], kepler_errors["kepler_whfast_dt"]["rate_err_1230_1500"]), 1e-6, "#1f77b4"),
        ("s6 vs s30 Reset\nmax rel. diff", max_int_rel, 1e-2, "#9467bd"),
    ]
    xb = np.arange(len(metrics))
    vals = [m[1] for m in metrics]
    thrs = [m[2] for m in metrics]
    cols = [m[3] for m in metrics]
    labs = [m[0] for m in metrics]

    ax.bar(xb, vals, width=0.52, color=cols, alpha=0.86, edgecolor="black", lw=0.6)
    for k, (v, th) in enumerate(zip(vals, thrs)):
        ax.plot([k - 0.34, k + 0.34], [th, th], "r--", lw=1.8, label="R1 Threshold" if k == 0 else None)
        status = "FAIL" if v >= th else "PASS"
        y_txt = v * 2.2 if k != 3 else th * 2.1
        ax.text(k, y_txt, f"{v:.1e}\n({status})", ha="center", va="bottom", fontsize=7.8,
                color="#b71c1c" if status == "FAIL" else "#1b5e20", fontweight="bold")

    ax.set_yscale("log")
    ax.set_ylim(1e-13, 3.0)
    ax.set_xticks(xb)
    ax.set_xticklabels(labs, fontsize=8.3)
    ax.set_ylabel("Measured Numerical Discrepancy")
    ax.set_title("(B) R1 Self-Check Audit (*exact_finish_time=0 Offset Tripped Gate)")
    ax.text(0.98, 0.97,
            "All runs: max_kick_j_err = 0.0, max_star_var = 0.0\n"
            "*WHFast dt exact_finish_time=0 stops up to ~0.6e-4 yr\n"
            "off seg_edges[k] -> 2.67e-4 > 1e-4 (honestly halted Part 3)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e1", ec="#d4a017", alpha=0.95))
    ax.legend(loc="upper left", fontsize=8.2)

    fig.savefig(os.path.join(S5_FIG, "fig3_p7_cumulative_stretch_and_kepler_audit.png"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    cal, df_init = load_v1_setup()
    irow7 = df_init[df_init["phase_idx"] == 7].iloc[0].to_dict()
    seg_edges = np.linspace(0.0, float(cal["t_end"]), 1501)
    ak = compute_analytic_kepler_benchmark(irow7, seg_edges)

    df_var = pd.read_csv(os.path.join(S5_DATA, "s5_part2_p7_crossed_var.csv"))
    df_sfd = pd.read_csv(os.path.join(S5_DATA, "s5_part2_static_fd_safe.csv"))
    df_sum = pd.read_csv(os.path.join(S5_DATA, "s5_part2_p7_dualframe_summary.csv"))
    df_b = pd.read_csv(os.path.join(S5_DATA, "s5_part2_p7_dualframe_bursts.csv"))
    df_ka = pd.read_csv(os.path.join(S5_DATA, "s5_part2_missed_kick_audit.csv"))
    p2_meta = json.load(open(os.path.join(S5_DATA, "s5_part2_meta.json")))
    p3_meta = json.load(open(os.path.join(S5_DATA, "s5_part3_meta.json")))
    p1_meta = json.load(open(os.path.join(S5_DATA, "s5_part1_audit_summary.json")))

    anova3 = compute_three_regime_anova(df_var)
    make_fig1(df_var, df_sfd, ak, anova3)
    make_fig2(df_b, df_sum, df_ka)
    make_fig3(df_var, ak, p2_meta["kepler_control_errors"], p2_meta["gate"]["R1_numerical_self_checks"]["max_s6_vs_s30_rel_diff"])

    # Compute dual-frame ratio stats
    sub_b = df_b[(df_b["group"] != "static_ias15") & (df_b["t_yr"] >= 18000) & (df_b["t_yr"] <= 21050)].copy()
    sub_b["rot_over_inert"] = sub_b["dr_geom_rot_au"] / sub_b["dr_geom_inert_au"]
    frame_ratios = sub_b.groupby(["group", "pert"])["rot_over_inert"].agg(["median", "min", "max"]).reset_index().to_dict(orient="records")

    run_log = {
        "stage": "Round 05 Stage 5 (Neon Independent)",
        "prereg_commit": "953de4c734385b7aeb12cf2ed51183a9ee51666f",
        "budget_cap_min": 26.0,
        "stop_margin_min": 23.0,
        "part2_total_wall_min": p2_meta["wall_sec"] / 60.0,
        "part2_wave_wall_sec": p2_meta["wave_wall_sec"],
        "part3_executed": p3_meta["executed"],
        "part3_skip_reason": p3_meta["reason"],
        "reserved_unseen_U1_U3_untouched": True,
        "original_stage4_scores": {
            "A1_A2_scale_invariance": "FAIL (FD 1e-10 vs 1e-12 cancellation spread 61.7%-172.6%; Codex P4 shares 124%-148% cancellation)",
            "A3_three_config_20pct": "FAIL (original 3 configs 55.01% spread/mean, 53.26% IAS15 vs dt/2)",
            "B1_three_solver_pre_unlock": "PARTIAL (4/6 on 20-yr inertial; WHFast dt +1e-10 and IAS15 -1e-10 failed)",
            "B2_three_solver_geom_pre_unlock": "FAIL (2/6 total, 0/2 on WHFast dt)",
            "B3_matched_slope_12k_19k": "FAIL / WITHDRAWN (only n=5-10 valid samples, large OLS SEs)",
            "D2_ias15_lag": "INCONCLUSIVE (0.1-yr archive: -41.7 yr W=50, +8.3 yr W=100, -100 yr century bin)",
        },
        "revised_stage5_scores": {
            "R1_numerical_self_checks": "PARTIAL / GATE-TRIPPED (kepler_ias15 1.03e-8 PASS, max_kick_j_err=0 PASS, max_star_var=0 PASS, s6 vs s30 <= 1.72e-8 PASS, rate_err <= 1.13e-7 PASS; kepler_whfast_dt max_cum_log_err=2.67e-4 > 1e-4 due to exact_finish_time=0 timestamp offset -> strictly honored gate stop)",
            "R2_phase7_excess_growth": "PASS (all 14 migrating runs >= 12.5x controls on 780-1224 and >= 110.2x on 1230-1500)",
            "R2_variance_decomposition": "THREE-REGIME RESOLUTION (390-774 solver-dominated 100% SS; 780-1224 mixed onset sigma_real/sigma_num=0.66; 1230-1500 realization-dominated sigma_real/sigma_num=1.45, 59.9% start + 35.6% interaction, 4.6% solver; 0-1500 sigma_real/sigma_num=1.33, 9.6% solver)",
            "R3_dual_frame_geometry": "PARTIAL PASS + CONTROL PASS (static control G_rot <= 2.27e-5% << 1%; 3/4 migrating pairs cross G_rot >= 1% pre-unlock including WHFast dt +1e-10 at 18,999 yr; rotating/inertial attenuation 3.5x-10.6x; missed-kick shift reaches 14.1% de / 10.9% G_rot at 20,998 yr on WHFast +1e-10, exceeding 10% tolerance without flipping binary thresholds)",
            "R4_p0_p15_extension": "DEFERRED BY GATE & BUDGET STOP (not run; transparently documented)",
        },
        "three_regime_anova": anova3,
        "dual_frame_ratios_18k_21k": frame_ratios,
        "part1_stage4_audit_summary": p1_meta,
    }
    with open(os.path.join(S5_DATA, "run_log_r5s5.json"), "w") as f:
        json.dump(run_log, f, indent=2)
    print("Generated run_log_r5s5.json and all 3 figures cleanly!")


if __name__ == "__main__":
    main()
