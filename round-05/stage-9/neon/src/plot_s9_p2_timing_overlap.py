"""
Round 05 Stage 9 (Part 2, Neon Independent) — Publication-Grade Figures.

Generates:
  1. figures/fig2_s9_p2_timing_ramp_sham.png
  2. figures/fig3_s9_p2_corrected_overlap.png
"""

from __future__ import annotations

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S9_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S9_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
FIG_DIR = os.path.join(S9_DIR, "figures")

plt.rcParams.update({
    "font.size": 9.8,
    "axes.titlesize": 10.8,
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "figure.dpi": 220,
})


def make_fig2() -> None:
    df_int = pd.read_csv(os.path.join(DATA_DIR, "p2_interaction_by_start.csv"))
    df_rmp = pd.read_csv(os.path.join(DATA_DIR, "p2_ramp_vs_abrupt.csv"))
    df_shm = pd.read_csv(os.path.join(DATA_DIR, "p2_sham_controls.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(14.6, 9.8))
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    starts = [1230, 1300, 1360, 1381]
    xs = np.arange(len(starts))
    s_labs = ["1230\n(−2402 yr)", "1300\n(−1317 yr)", "1360\n(−387 yr)", "1381\n(−62 yr)"]

    # Panel A: no10 vs base across all 4 start edges (abrupt & ramp1, tol12 & tol13)
    axA.axhline(0.0, color="#333333", lw=1.0)
    axA.axhspan(-950, 0.0, color="#fef2f2", alpha=0.45, zorder=0)
    axA.axhspan(0.0, 950, color="#ecfdf5", alpha=0.45, zorder=0)

    ab12 = [float(df_int[(df_int["start_edge"] == s) & (df_int["rtag"] == "tol12")].iloc[0]["drtl_no10"]) for s in starts]
    ab13 = [float(df_int[(df_int["start_edge"] == s) & (df_int["rtag"] == "tol13")].iloc[0]["drtl_no10"]) for s in starts]
    rm12 = [float(df_rmp[(df_rmp["start_edge"] == s) & (df_rmp["arm"] == "no10") & (df_rmp["rtag"] == "tol12")].iloc[0]["ramp_drtl"]) for s in starts]
    rm13 = [float(df_rmp[(df_rmp["start_edge"] == s) & (df_rmp["arm"] == "no10") & (df_rmp["rtag"] == "tol13")].iloc[0]["ramp_drtl"]) for s in starts]

    axA.plot(xs, ab12, color="#2563eb", lw=1.3, ls="--", marker="o", mfc="white", ms=6, label="Abrupt no10 (tol12)")
    axA.plot(xs, ab13, color="#1d4ed8", lw=2.2, ls="-",  marker="s", ms=6.5, label="Abrupt no10 (tol13)")
    axA.plot(xs, rm12, color="#16a34a", lw=1.3, ls="--", marker="^", mfc="white", ms=6, label="1-seg C¹ ramp no10 (tol12)")
    axA.plot(xs, rm13, color="#15803d", lw=2.2, ls="-",  marker="D", ms=6.0, label="1-seg C¹ ramp no10 (tol13)")

    # Highlight single med3 return discrepancy on 1230 ramp1 tol13
    axA.scatter([0.0], [186.0], marker="*", s=110, color="#dc2626", zorder=6, label="1230 ramp1 tol13 (med3 = +186 yr)")
    axA.annotate(
        "1-seg return spike:\nseg=−294 yr, med3=+186 yr",
        xy=(0.0, 186.0), xytext=(0.45, 340),
        fontsize=7.6, color="#991b1b",
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff5f5", edgecolor="#fca5a5"),
    )
    axA.text(0.08, -860, "Early switch:\naccelerates loss", fontsize=8.0, color="#991b1b", fontweight="bold")
    axA.text(2.15, 760, "Late switch:\ndelays loss (+62 to +713 yr)", fontsize=8.0, color="#166534", fontweight="bold")

    axA.set_xticks(xs)
    axA.set_xticklabels(s_labs)
    axA.set_ylim(-950, 950)
    axA.set_ylabel(r"$\Delta t(\mathrm{no10} - \mathrm{base})$  (yr)")
    axA.set_xlabel("Switch Start Edge (time before archived loss edge 1385)")
    axA.set_title("A. Phase 9 Sign Reversal of 10:2 Removal Across Switch Epochs", fontweight="bold")
    axA.grid(True, alpha=0.28)
    axA.legend(loc="lower right", frameon=True, fontsize=7.6)

    # Panel B: Core arms + Interaction I_RTL across all 4 start edges (tol13 bars + tol12 markers)
    w = 0.20
    axB.axhline(0.0, color="#333333", lw=0.9)
    series_b = [
        ("drtl_no10", None, "no10 − base", "#2563eb"),
        (None, "T", "half11 − base", "#d97706"),
        (None, "D", "no10+half11 − base", "#0f766e"),
        ("I_rtl", None, "Interaction I_RTL", "#7c3aed"),
    ]
    for j, (col_key, code, lab, clr) in enumerate(series_b):
        v13, v12, cens13 = [], [], []
        for s in starts:
            r13 = df_int[(df_int["start_edge"] == s) & (df_int["rtag"] == "tol13")].iloc[0]
            r12 = df_int[(df_int["start_edge"] == s) & (df_int["rtag"] == "tol12")].iloc[0]
            if col_key is not None:
                v13.append(float(r13[col_key]))
                v12.append(float(r12[col_key]))
                cens13.append(col_key == "I_rtl" and str(r13["I_actual_status"]) == "lower_bound")
            elif code == "T":
                v13.append(float(r13["rtl_T"] - r13["rtl_B"]))
                v12.append(float(r12["rtl_T"] - r12["rtl_B"]))
                cens13.append(False)
            else:
                v13.append(float(r13["rtl_D"] - r13["rtl_B"]))
                v12.append(float(r12["rtl_D"] - r12["rtl_B"]))
                cens13.append(str(r13["dt_both_vs_base"]).startswith(">"))
        pos = xs + (j - 1.5) * w
        axB.bar(pos, v13, width=w, color=clr, alpha=0.86, edgecolor="#111111", lw=0.6, label=f"{lab} (tol13)")
        axB.scatter(pos, v12, marker="o", s=22, facecolors="white", edgecolors="#111111", lw=0.9, zorder=5, label="tol12" if j == 0 else None)
        for i in range(len(starts)):
            if cens13[i]:
                axB.text(pos[i], v13[i] + 55, "▲", ha="center", va="bottom", fontsize=7.5, color=clr)

    axB.set_xticks(xs)
    axB.set_xticklabels(s_labs)
    axB.set_ylim(-950, 3050)
    axB.set_ylabel(r"$\Delta\mathrm{RTL}$ / Interaction $I_{\mathrm{RTL}}$  (yr)")
    axB.set_xlabel("Switch Start Edge")
    axB.set_title("B. Positive Interaction $I = (D-N)-(T-B)$ Persists at All 4 Starts", fontweight="bold")
    axB.grid(True, axis="y", alpha=0.28)
    axB.legend(loc="upper right", ncol=2, frameon=True, fontsize=7.5)

    # Panel C: Abrupt vs 1-segment C1 ramp at earliest (1230) and latest (1381) starts
    cats_c = ["1230\nno10", "1230\nhalf11", "1230\nboth", "1381\nno10", "1381\nhalf11", "1381\nboth"]
    pairs_c = [(1230, "no10"), (1230, "half11"), (1230, "no10_half11"), (1381, "no10"), (1381, "half11"), (1381, "no10_half11")]
    xc = np.arange(len(cats_c))
    wc = 0.34
    ab_c13, rm_c13, ab_c12, rm_c12 = [], [], [], []
    ab_lck, rm_lck = [], []
    for s0, arm in pairs_c:
        r13 = df_rmp[(df_rmp["start_edge"] == s0) & (df_rmp["arm"] == arm) & (df_rmp["rtag"] == "tol13")].iloc[0]
        r12 = df_rmp[(df_rmp["start_edge"] == s0) & (df_rmp["arm"] == arm) & (df_rmp["rtag"] == "tol12")].iloc[0]
        ab_c13.append(float(r13["abrupt_drtl"])); rm_c13.append(float(r13["ramp_drtl"]))
        ab_c12.append(float(r12["abrupt_drtl"])); rm_c12.append(float(r12["ramp_drtl"]))
        ab_lck.append(str(r13["abrupt_dt"]).startswith(">")); rm_lck.append(str(r13["ramp_dt"]).startswith(">"))

    axC.axhline(0.0, color="#333333", lw=0.9)
    axC.axvline(2.5, color="#64748b", lw=1.0, ls="--")
    axC.bar(xc - wc / 2, ab_c13, width=wc, color="#3b82f6", alpha=0.88, edgecolor="#1e3a8a", label="Abrupt switch (tol13)")
    axC.bar(xc + wc / 2, rm_c13, width=wc, color="#10b981", alpha=0.88, edgecolor="#065f46", label="1-seg C¹ ramp (tol13)")
    axC.scatter(xc - wc / 2, ab_c12, marker="o", s=24, facecolors="white", edgecolors="#111111", lw=1.0, zorder=5, label="tol12 marker")
    axC.scatter(xc + wc / 2, rm_c12, marker="o", s=24, facecolors="white", edgecolors="#111111", lw=1.0, zorder=5)
    for i in range(len(cats_c)):
        if ab_lck[i]:
            axC.text(xc[i] - wc / 2, ab_c13[i] + 55, "▲", ha="center", va="bottom", fontsize=7.8, color="#1e3a8a")
        if rm_lck[i]:
            axC.text(xc[i] + wc / 2, rm_c13[i] + 55, "▲", ha="center", va="bottom", fontsize=7.8, color="#065f46")
    axC.set_xticks(xc)
    axC.set_xticklabels(cats_c, fontsize=8.6)
    axC.set_ylim(-1000, 2250)
    axC.set_ylabel(r"$\Delta\mathrm{RTL}$ vs Baseline (yr)")
    axC.set_title("C. Abrupt Switch vs 1-Segment Smooth C¹ Ramp (1230 vs 1381)", fontweight="bold")
    axC.grid(True, axis="y", alpha=0.28)
    axC.legend(loc="upper left", frameon=True, fontsize=8.0)

    # Panel D: Amplitude-matched detuned sham controls (1230 vs 1381, abrupt & ramp1)
    cats_d = ["1230\nsham10", "1230\nsham11h", "1381\nsham10", "1381\nsham11h"]
    pairs_d = [(1230, "sham_amp10"), (1230, "sham_amp11h"), (1381, "sham_amp10"), (1381, "sham_amp11h")]
    xd = np.arange(len(cats_d))
    sab13, srm13, sab12, srm12 = [], [], [], []
    for s0, arm in pairs_d:
        ra13 = df_shm[(df_shm["start_edge"] == s0) & (df_shm["arm"] == arm) & (df_shm["mode"] == "abrupt") & (df_shm["rtag"] == "tol13")].iloc[0]
        rr13 = df_shm[(df_shm["start_edge"] == s0) & (df_shm["arm"] == arm) & (df_shm["mode"] == "ramp1") & (df_shm["rtag"] == "tol13")].iloc[0]
        ra12 = df_shm[(df_shm["start_edge"] == s0) & (df_shm["arm"] == arm) & (df_shm["mode"] == "abrupt") & (df_shm["rtag"] == "tol12")].iloc[0]
        rr12 = df_shm[(df_shm["start_edge"] == s0) & (df_shm["arm"] == arm) & (df_shm["mode"] == "ramp1") & (df_shm["rtag"] == "tol12")].iloc[0]
        sab13.append(float(ra13["delta_rtl"])); srm13.append(float(rr13["delta_rtl"]))
        sab12.append(float(ra12["delta_rtl"])); srm12.append(float(rr12["delta_rtl"]))

    axD.axhline(0.0, color="#333333", lw=1.0)
    axD.axvline(1.5, color="#64748b", lw=1.0, ls="--")
    axD.bar(xd - wc / 2, sab13, width=wc, color="#ef4444", alpha=0.82, edgecolor="#991b1b", label="Detuned sham abrupt (tol13)")
    axD.bar(xd + wc / 2, srm13, width=wc, color="#f97316", alpha=0.82, edgecolor="#9a3412", label="Detuned sham ramp1 (tol13)")
    axD.scatter(xd - wc / 2, sab12, marker="o", s=24, facecolors="white", edgecolors="#111111", lw=1.0, zorder=5, label="tol12 marker")
    axD.scatter(xd + wc / 2, srm12, marker="o", s=24, facecolors="white", edgecolors="#111111", lw=1.0, zorder=5)
    axD.text(2.5, 110, "At 1381: sham gives\n−15.5 to 0.0 yr\n(zero lock delay!)", ha="center", va="bottom", fontsize=8.0, color="#991b1b",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#fff5f5", edgecolor="#fca5a5"))
    axD.set_xticks(xd)
    axD.set_xticklabels(cats_d, fontsize=8.8)
    axD.set_ylim(-1300, 420)
    axD.set_ylabel(r"$\Delta\mathrm{RTL}$ vs Baseline (yr)")
    axD.set_title("D. Amplitude-Matched Detuned Switching Controls (1230 vs 1381)", fontweight="bold")
    axD.grid(True, axis="y", alpha=0.28)
    axD.legend(loc="lower right", frameon=True, fontsize=8.0)

    fig.suptitle("Stage 9 Part 2 (V1 Phase 9, L = 20): Switch-Timing Reversal, 10:2×11:2 Synergy, Smooth Ramps, and Sham Controls", fontsize=12.6, fontweight="bold", y=0.988)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    out_p = os.path.join(FIG_DIR, "fig2_s9_p2_timing_ramp_sham.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Saved {out_p}")


def make_fig3() -> None:
    df_ov = pd.read_csv(os.path.join(DATA_DIR, "p2_overlap_audit.csv"))
    df_vel = pd.read_csv(os.path.join(DATA_DIR, "p2_velocity_jumps_p9.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(14.6, 9.6))
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    # Panel A: Bare vs Actual Retained Pre-Loss Max S10_11 and S11_12 across all 10 dense arms
    order_a = [
        "1230_base", "1230_no10", "1230_no10_ramp1", "1230_half11", "1230_no10_half11",
        "1230_no11", "1381_no10", "1381_no10_ramp1", "1381_half11", "1381_no10_half11",
    ]
    short_a = [
        "1230\nbase", "1230\nno10*", "1230\nno10r*", "1230\nhalf11", "1230\nboth",
        "1230\nno11\n(LOCK)", "1381\nno10", "1381\nno10r", "1381\nhalf11", "1381\nboth\n(LOCK)",
    ]
    ov_map = {r["label"]: r for _, r in df_ov.iterrows()}
    xa = np.arange(len(order_a))
    wa = 0.27
    b10 = [float(ov_map[k]["S1011_bare_pre_max"]) for k in order_a]
    r10 = [float(ov_map[k]["S1011_ret_pre_max"]) for k in order_a]
    r12 = [float(ov_map[k]["S1112_ret_pre_max"]) for k in order_a]

    axA.axhline(1.0, color="#b91c1c", lw=1.2, ls="--", label="Chirikov S = 1")
    axA.bar(xa - wa, b10, width=wa, color="#cbd5e1", edgecolor="#475569", lw=0.6, label="Bare $S_{10,11}$ (unscaled ref)")
    axA.bar(xa,      r10, width=wa, color="#2563eb", alpha=0.88, edgecolor="#1e3a8a", lw=0.6, label="Retained $S_{10,11}^{\\mathrm{ret}}$ ($\\sqrt{w_k}$)")
    axA.bar(xa + wa, r12, width=wa, color="#14b8a6", alpha=0.88, edgecolor="#0f766e", lw=0.6, label="Retained $S_{11,12}^{\\mathrm{ret}}$ ($\\sqrt{w_k}$)")

    axA.annotate(
        "Counterexample:\nunlocks with BOTH\nS_ret ≤ 0.81!",
        xy=(2.0, 0.82), xytext=(0.15, 1.82),
        fontsize=7.6, color="#991b1b",
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff5f5", edgecolor="#fca5a5"),
    )
    axA.annotate(
        "Non-unlocking\nstill hits 1.01",
        xy=(5.0, 1.01), xytext=(6.2, 1.72),
        fontsize=7.5, color="#065f46",
        arrowprops=dict(arrowstyle="->", color="#065f46", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#ecfdf5", edgecolor="#6ee7b7"),
    )
    axA.set_xticks(xa)
    axA.set_xticklabels(short_a, fontsize=7.6)
    axA.set_ylim(0.0, 2.52)
    axA.set_ylabel("Pre-Loss Peak Overlap Ratio $S$")
    axA.set_title("A. Bare vs Actual Retained Pre-Loss Overlap ($\\sqrt{w_k}$ Corrected)", fontweight="bold")
    axA.grid(True, axis="y", alpha=0.28)
    axA.legend(loc="upper right", ncol=2, frameon=True, fontsize=7.4)

    # Panel B: Time series of S1011_ret for 1230_base, 1230_no10 (counterexample), 1230_no11 (locked control)
    d_base = np.load(os.path.join(STATES_DIR, "dense_1230_base.npz"))
    d_no10 = np.load(os.path.join(STATES_DIR, "dense_1230_no10.npz"))
    d_no11 = np.load(os.path.join(STATES_DIR, "dense_1230_no11.npz"))

    axB.axhline(1.0, color="#b91c1c", lw=1.1, ls="--")
    axB.plot(d_base["t"] / 1000.0, d_base["S1011_ret"], color="#111111", lw=1.1, alpha=0.85, label="1230 base ($S_{10,11}^{\\mathrm{ret}}$)")
    axB.plot(d_no11["t"] / 1000.0, d_no11["S1011_ret"], color="#059669", lw=1.1, alpha=0.80, label="1230 no11 — LOCKED ($w_{11}=0$)")
    axB.plot(d_no10["t"] / 1000.0, d_no10["S1011_ret"], color="#2563eb", lw=1.2, alpha=0.92, label="1230 no10 — UNLOCKS early ($w_{10}=0$)")

    t_loss_b = float(d_base["t_loss"]) / 1000.0
    t_loss_n = float(d_no10["t_loss"]) / 1000.0
    axB.axvline(t_loss_b, color="#111111", lw=1.2, ls=":")
    axB.axvline(t_loss_n, color="#2563eb", lw=1.2, ls=":")
    axB.text(t_loss_n + 0.05, 1.15, "no10 loss\n(S_ret ≤ 0.66)", ha="left", fontsize=7.6, color="#1d4ed8", fontweight="bold")
    axB.text(t_loss_b + 0.06, 1.50, "base loss\n(peak 1.66\nis post-loss!)", ha="left", fontsize=7.6, color="#111111", fontweight="bold")

    axB.set_xlim(19.05, 23.26)
    axB.set_ylim(0.0, 1.85)
    axB.set_xlabel("Time $t$ (kyr)")
    axB.set_ylabel(r"Retained Overlap $S_{10,11}^{\mathrm{ret}}(t)$")
    axB.set_title("B. Pre-Loss vs Post-Loss $S_{10,11}^{\\mathrm{ret}}(t)$ (dt = 11.3 days)", fontweight="bold")
    axB.grid(True, alpha=0.28)
    axB.legend(loc="upper left", frameon=True, fontsize=7.8)

    # Panel C: Pre-loss longest contiguous S_ret > 1 episode (days) & fraction of time (%)
    xc = np.arange(len(order_a))
    dur10 = [float(ov_map[k]["S1011_ret_pre_longest_gt1_days"]) for k in order_a]
    dur12 = [float(ov_map[k]["S1112_ret_pre_longest_gt1_days"]) for k in order_a]
    frac10 = [100.0 * float(ov_map[k]["S1011_ret_pre_frac_gt1"]) for k in order_a]
    frac12 = [100.0 * float(ov_map[k]["S1112_ret_pre_frac_gt1"]) for k in order_a]

    axC.bar(xc - 0.18, dur10, width=0.34, color="#2563eb", alpha=0.86, edgecolor="#1e3a8a", label="Longest pre-loss $S_{10,11}^{\\mathrm{ret}}>1$ (days)")
    axC.bar(xc + 0.18, dur12, width=0.34, color="#14b8a6", alpha=0.86, edgecolor="#0f766e", label="Longest pre-loss $S_{11,12}^{\\mathrm{ret}}>1$ (days)")
    for i in range(len(order_a)):
        fmax = max(frac10[i], frac12[i])
        if fmax > 0:
            flab = "<0.01%" if fmax < 0.01 else f"{fmax:.2f}%"
            axC.text(xc[i], max(dur10[i], dur12[i]) + 0.5, flab, ha="center", va="bottom", fontsize=7.3, color="#334155")
        else:
            axC.text(xc[i], 0.4, "0 d", ha="center", va="bottom", fontsize=7.3, color="#991b1b", fontweight="bold")

    axC.set_xticks(xc)
    axC.set_xticklabels(short_a, fontsize=7.6)
    axC.set_ylim(0.0, 16.5)
    axC.set_ylabel("Longest Contiguous Pre-Loss Episode (days)")
    axC.set_title("C. Pre-Loss $S^{\\mathrm{ret}} > 1$ Duration (≤ 11.3 days; ≤ 0.20% time)", fontweight="bold")
    axC.grid(True, axis="y", alpha=0.28)
    axC.legend(loc="upper right", frameon=True, fontsize=7.8)

    # Panel D: Canonical switch physical velocity jump |Δv|/v across all 4 starts (abrupt; ramp1 = 0)
    starts = [1230, 1300, 1360, 1381]
    xd = np.arange(len(starts))
    arms_v = [("no10", "#2563eb"), ("half11", "#d97706"), ("no10_half11", "#0f766e"), ("sham_amp10", "#ef4444"), ("sham_amp11h", "#f97316")]
    wd = 0.15
    for j, (arm, clr) in enumerate(arms_v):
        vals = [1e3 * float(df_vel[(df_vel["start_edge"] == s) & (df_vel["arm"] == arm)].iloc[0]["dv_over_v"]) for s in starts]
        axD.bar(xd + (j - 2) * wd, vals, width=wd, color=clr, alpha=0.86, edgecolor="#222222", lw=0.5, label=arm)
    axD.set_xticks(xd)
    axD.set_xticklabels([f"seg {s}" for s in starts], fontsize=8.8)
    axD.set_ylabel(r"Abrupt Switch $|\Delta\mathbf{v}| / |\mathbf{v}|$  ($\times 10^{-3}$)")
    axD.set_ylim(0.0, 1.92)
    axD.text(0.03, 0.85, "Smooth 1-seg C¹ ramp: |Δv(t₀)| = 0 identically\nMax osculating |Δθ| across all arms ≤ 1.14° (≪ 180°)",
             transform=axD.transAxes, fontsize=7.6,
             bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#cbd5e1"))
    axD.set_title("D. Canonical Switch Velocity Jump Audit (Fixed Canonical p)", fontweight="bold")
    axD.grid(True, axis="y", alpha=0.28)
    axD.legend(loc="upper right", ncol=2, frameon=True, fontsize=7.6)

    fig.suptitle("Stage 9 Part 2 (V1 Phase 9, L = 20): Corrected Retained-Width Resonance Overlap & Active Falsification", fontsize=12.6, fontweight="bold", y=0.988)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    out_p = os.path.join(FIG_DIR, "fig3_s9_p2_corrected_overlap.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Saved {out_p}")


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    make_fig2()
    make_fig3()


if __name__ == "__main__":
    main()
