"""
Round 05 Stage 8 (Part 2, Neon Independent) — Publication-Grade Figures.

Generates:
  1. figures/fig2_s8_p2_strength_response.png
  2. figures/fig3_s8_p2_competition_and_resonance.png
"""

from __future__ import annotations

import ctypes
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
S8_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S8_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
FIG_DIR = os.path.join(S8_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S8_DIR, "..", "..", ".."))
CAL_JSON = os.path.join(REPO_ROOT, "round-05", "stage-7", "codex", "inputs", "v1_calibration.json")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s8_p1a_amplitude import bind_s8, compile_s8  # noqa: E402
from run_s8_p2_strength_competition import SEG_START, extract_full_elements  # noqa: E402


plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 220,
})


def make_fig2() -> None:
    df_str = pd.read_csv(os.path.join(DATA_DIR, "p2_strength_curve.csv"))
    df_ord = pd.read_csv(os.path.join(DATA_DIR, "p2_p06_L6_vs_L20.csv"))
    with open(os.path.join(DATA_DIR, "p2_summary.json"), "r", encoding="utf-8") as f:
        summ = json.load(f)

    fig = plt.figure(figsize=(14.5, 9.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1.0], hspace=0.36, wspace=0.26)

    phase_meta = [
        (1, "Phase 1 (Non-Monotonic Folded Pocket)", "#1f77b4"),
        (6, "Phase 6 (Mid-Dip + Sharp Low-w Lock)", "#d95f02"),
        (9, "Phase 9 (Smooth Strictly Monotonic)", "#1b9e77"),
    ]

    # Top row: 3 strength-response curves
    for col, (p, title, col_main) in enumerate(phase_meta):
        ax = fig.add_subplot(gs[0, col])
        sub = df_str[df_str["phase"] == p].sort_values("w11")
        ws = sub["w11"].to_numpy()
        y12 = sub["drtl_12"].to_numpy()
        y13 = sub["drtl_13"].to_numpy()
        c12 = sub["censor_12"].to_numpy()
        c13 = sub["censor_13"].to_numpy()
        ref = sub["is_refined"].to_numpy()
        esc = sub["any_escaped"].to_numpy()

        ax.axhline(0.0, color="#666666", lw=0.9, ls=":")
        ax.axhline(1500.0, color="#888888", lw=1.0, ls="--", label="+1,500 yr threshold" if col == 0 else None)

        ax.plot(ws, y12, color="#6baed6", lw=1.3, ls="--", alpha=0.85, zorder=2, label="tol 1e-12" if col == 0 else None)
        ax.plot(ws, y13, color=col_main, lw=2.0, ls="-", zorder=3, label="tol 1e-13" if col == 0 else None)

        # Plot markers distinguishing exact, right-censored (locked), refined 1/16, and e>=0.50 scattering
        for i in range(len(ws)):
            # tol12
            m12 = "^" if str(c12[i]).startswith("lower_bound") else "o"
            ax.scatter(ws[i], y12[i], marker=m12, s=36, facecolors="white", edgecolors="#2171b5", lw=1.2, zorder=4)
            # tol13
            m13 = "^" if str(c13[i]).startswith("lower_bound") else "s"
            sz = 62 if ref[i] else 46
            ec = "#000000" if ref[i] else col_main
            ax.scatter(ws[i], y13[i], marker=m13, s=sz, facecolors=col_main, edgecolors=ec, lw=1.2, zorder=5)
            if esc[i]:
                ax.scatter(ws[i], min(y12[i], y13[i]) - 140, marker="x", s=28, color="#c0392b", lw=1.3, zorder=6)

        # Highlight refined 1/16 x-positions softly
        for wm in ws[ref]:
            ax.axvspan(wm - 0.015, wm + 0.015, color="#f1c40f", alpha=0.22, zorder=1)

        ms = summ["strength_monotonicity"][f"p{p:02d}"]
        box_txt = (
            f"Spearman ρ₁₂={ms['spearman_rho_tol12']:+.2f}\n"
            f"Spearman ρ₁₃={ms['spearman_rho_tol13']:+.2f}\n"
            f"Inversions ≥300 yr: {ms['n_inversions_ge300yr_tol13']}"
        )
        loc_y = 0.04 if p == 1 else (0.74 if p == 6 else 0.74)
        loc_x = 0.03 if p == 1 else (0.50 if p == 6 else 0.44)
        ax.text(
            loc_x, loc_y, box_txt, transform=ax.transAxes, fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cccccc", alpha=0.94),
        )

        if p == 1:
            ax.annotate(
                "Locked pocket\nw₁₁=0.875 (>+2,263 yr)\n0.0 yr tol spread",
                xy=(0.875, 2262.5), xytext=(0.38, 2120),
                fontsize=7.8, color="#0b4f6c",
                arrowprops=dict(arrowstyle="->", color="#0b4f6c", lw=1.0),
                bbox=dict(boxstyle="round,pad=0.25", facecolor="#eef6fb", edgecolor="#7fb3d5"),
            )
            ax.annotate(
                "Early unlock\nw₁₁=0.75 (-372 yr)",
                xy=(0.75, -371.9), xytext=(0.48, -820),
                fontsize=7.6, color="#7f1d1d",
                arrowprops=dict(arrowstyle="->", color="#7f1d1d", lw=0.9),
            )
        elif p == 6:
            ax.annotate(
                "1/16 lock cliff\nw₁₁=0.1875 (locked)",
                xy=(0.1875, 2711.9), xytext=(0.30, 2600),
                fontsize=7.8, color="#9a3412",
                arrowprops=dict(arrowstyle="->", color="#9a3412", lw=1.0),
                bbox=dict(boxstyle="round,pad=0.25", facecolor="#fff7ed", edgecolor="#fdba74"),
            )

        ax.set_title(title, fontweight="bold")
        ax.set_xlabel("Retained 11:2 Harmonic Weight  $w_{11}$")
        if col == 0:
            ax.set_ylabel(r"$\Delta\mathrm{RTL} = \mathrm{RTL}(w_{11}) - \mathrm{RTL}(1)$  (yr)")
        ax.set_xlim(-0.05, 1.05)
        ax.set_ylim(-950, 3150)
        ax.grid(True, alpha=0.28)

    # Shared compact legend above top row
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], color="#333333", lw=2.0, marker="s", markersize=6, label="tol 1e-13 (exact unlock)"),
        Line2D([0], [0], color="#2171b5", lw=1.3, ls="--", marker="o", mfc="white", markersize=5.5, label="tol 1e-12 (exact unlock)"),
        Line2D([0], [0], color="none", marker="^", mfc="#333333", mec="#333333", markersize=7, label="Right-censored (locked > 23,245 yr)"),
        Line2D([0], [0], color="#f1c40f", lw=6, alpha=0.4, label="Frozen 1/16 refinement midpoint"),
        Line2D([0], [0], color="none", marker="x", mec="#c0392b", markersize=6, label="Post-unlock / e≥0.50 scattering stop"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=5, frameon=True, fontsize=8.3)

    # Bottom-Left (col 0..1 spanning 1.5 cols -> use gs[1, :2]): Paired Δe_max vs w11 (tol13, non-escaped runs)
    ax_e = fig.add_subplot(gs[1, :2])
    ax_e.axhline(0.0, color="#666666", lw=0.9, ls=":")
    for p, _, col_main in phase_meta:
        sub = df_str[(df_str["phase"] == p) & (~df_str["any_escaped"])].sort_values("w11")
        ax_e.plot(sub["w11"], sub["de_max_13"], marker="o", lw=1.8, ms=5.5, color=col_main, label=f"Phase {p} (healthy full-window tol13)")
    ax_e.set_title("D. Paired Post-Restart Peak Eccentricity Shift $\\Delta e_{\\max}(w_{11})$ (Healthy Full-Window Runs)", fontweight="bold")
    ax_e.set_xlabel("Retained 11:2 Harmonic Weight  $w_{11}$")
    ax_e.set_ylabel(r"$\Delta e_{\max} = e_{\max}(w_{11}) - e_{\max}(1)$")
    ax_e.set_xlim(-0.05, 1.05)
    ax_e.grid(True, alpha=0.28)
    ax_e.legend(loc="upper right", frameon=True)

    # Bottom-Right (col 2): Separate p06 L=6 vs L=20 comparison from seg 1,230
    ax_o = fig.add_subplot(gs[1, 2])
    arms_order = ["w11_1000", "w11_0500", "w11_0000", "only_10_off", "only_12_off"]
    labels_o = ["base\n(w₁₁=1)", "w₁₁=0.5", "w₁₁=0\n(locked)", "only 10:2\noff", "only 12:2\noff"]
    x = np.arange(len(arms_order))
    w = 0.34
    t0_s = 19061.1213
    t_end = 23245.2699
    rtl_l6, rtl_l20 = [], []
    c_l6, c_l20 = [], []
    for a in arms_order:
        r13 = df_ord[(df_ord["arm"] == a) & (df_ord["rtag"] == "tol13")].iloc[0]
        rtl_l6.append((r13["L6_t_unlock"] if r13["L6_unlocked"] else t_end) - t0_s)
        rtl_l20.append((r13["L20_t_unlock"] if r13["L20_unlocked"] else t_end) - t0_s)
        c_l6.append(not bool(r13["L6_unlocked"]))
        c_l20.append(not bool(r13["L20_unlocked"]))

    b1 = ax_o.bar(x - w / 2, rtl_l6, width=w, color="#94a3b8", edgecolor="#334155", label="L = 6 (tol13)")
    b2 = ax_o.bar(x + w / 2, rtl_l20, width=w, color="#d95f02", edgecolor="#7c2d12", label="L = 20 (tol13)")
    for i in range(len(arms_order)):
        if c_l6[i]:
            ax_o.text(x[i] - w / 2, rtl_l6[i] + 70, "locked", ha="center", va="bottom", fontsize=7.2, rotation=90, color="#334155")
        if c_l20[i]:
            ax_o.text(x[i] + w / 2, rtl_l20[i] + 70, "locked", ha="center", va="bottom", fontsize=7.2, rotation=90, color="#9a3412")
    ax_o.set_xticks(x)
    ax_o.set_xticklabels(labels_o, fontsize=8.3)
    ax_o.set_ylabel("Restricted Time Locked RTL (yr)")
    ax_o.set_ylim(0, 4900)
    ax_o.set_title("E. Phase 6 Order Check: L=6 vs L=20\n(from seg 1,230; tol13)", fontweight="bold")
    ax_o.grid(True, axis="y", alpha=0.28)
    ax_o.legend(loc="upper left", frameon=True, fontsize=8.0)

    fig.suptitle("Stage 8 Part 2 (V1, L = 20): 11:2 Strength-Response Curves Across Purposive Phases p01, p06, p09", fontsize=13, fontweight="bold", y=0.992)
    fig.subplots_adjust(top=0.89, bottom=0.07, left=0.065, right=0.98)
    out_p = os.path.join(FIG_DIR, "fig2_s8_p2_strength_response.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Saved {out_p}")


def _sample_psi11_trace(phase: int, seg_pick: int, dw11: float, n_segs: int = 4) -> tuple[np.ndarray, np.ndarray]:
    with open(CAL_JSON, "r", encoding="utf-8") as f:
        cal = json.load(f)
    seg_dt = float(cal["t_end"]) / 1500.0
    tau_ab = float(cal["tau_ab_4b_cal"])
    fname = f"p2_p{phase:02d}_L20_{'w11_1000' if dw11 == 0.0 else 'w11_0000'}_tol13.npz"
    d = np.load(os.path.join(STATES_DIR, fname))
    idx0 = seg_pick - SEG_START
    y0 = d["states"][idx0].reshape(16).copy()
    t0 = float(d["time"][idx0])

    sub = 16000
    n_pts = n_segs * sub + 1
    out_s = np.empty((n_pts, 16), dtype=np.float64)
    out_t = np.empty(n_pts, dtype=np.float64)
    gh = ctypes.c_int64(0); na = ctypes.c_int64(0); nr = ctypes.c_int64(0)
    lib = bind_s8()
    lib.run_segments_s8(
        y0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        t0, n_segs, seg_dt, tau_ab, 1e-13, 1e-15, 20,
        0.0, dw11, 0.0, 0.0, 11, 0.0, 0, sub,
        out_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(gh), ctypes.byref(na), ctypes.byref(nr),
    )
    el = extract_full_elements(out_s.reshape(n_pts, 4, 4))
    psi11 = np.unwrap(el["psi"][11])
    psi11 = (psi11 - psi11[0]) / (2.0 * math.pi)
    # Downsample to ~1,200 points cleanly AFTER unwrapping
    step = max(1, n_pts // 1200)
    return out_t[::step] - out_t[0], psi11[::step]


def make_fig3() -> None:
    df_comp = pd.read_csv(os.path.join(DATA_DIR, "p2_competition_factorial.csv"))
    df_sham = pd.read_csv(os.path.join(DATA_DIR, "p2_sham_separate.csv"))
    df_runs = pd.read_csv(os.path.join(DATA_DIR, "p2_all_runs.csv"))
    with open(os.path.join(DATA_DIR, "p2_resonance_diagnostics.json"), "r", encoding="utf-8") as f:
        rd = json.load(f)

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2))
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    # Panel A: Grouped ΔRTL bars for tol13 across key competition & separate sham arms
    arms = ["w11_0000", "w11_0500", "only_10_off", "half11_10off", "only_12_off", "half11_12off", "sham_amp11"]
    arm_labels = ["w₁₁=0\n(only 11 off)", "w₁₁=0.5\n(half 11)", "only 10:2\noff", "w₁₁=0.5 +\n10:2 off", "only 12:2\noff", "w₁₁=0.5 +\n12:2 off", "sham\n(detuned)"]
    x = np.arange(len(arms))
    w = 0.25
    colors = {1: "#1f77b4", 6: "#d95f02", 9: "#1b9e77"}
    t_end = 23245.2699

    axA.axhline(0.0, color="#333333", lw=0.9)
    axA.axvspan(5.55, 6.45, color="#fee2e2", alpha=0.45, zorder=0)
    axA.axvline(5.55, color="#b91c1c", lw=1.0, ls="--")

    for j, p in enumerate((1, 6, 9)):
        sub_p = df_runs[(df_runs["phase"] == p) & (df_runs["max_L"] == 20)]
        base13 = sub_p[(sub_p["arm"] == "w11_1000") & (sub_p["rtag"] == "tol13")].iloc[0]
        base12 = sub_p[(sub_p["arm"] == "w11_1000") & (sub_p["rtag"] == "tol12")].iloc[0]
        tb13 = float(base13["t_unlock_seg"])
        tb12 = float(base12["t_unlock_seg"])
        vals13, vals12, locked13 = [], [], []
        for a in arms:
            r13 = sub_p[(sub_p["arm"] == a) & (sub_p["rtag"] == "tol13")].iloc[0]
            r12 = sub_p[(sub_p["arm"] == a) & (sub_p["rtag"] == "tol12")].iloc[0]
            tc13 = min(float(base13["t_valid_end"]), float(r13["t_valid_end"]))
            tc12 = min(float(base12["t_valid_end"]), float(r12["t_valid_end"]))
            t13 = float(r13["t_unlock_seg"]) if (bool(r13["unlocked"]) and float(r13["t_unlock_seg"]) <= tc13) else tc13
            t12 = float(r12["t_unlock_seg"]) if (bool(r12["unlocked"]) and float(r12["t_unlock_seg"]) <= tc12) else tc12
            tb13_c = tb13 if tb13 <= tc13 else tc13
            tb12_c = tb12 if tb12 <= tc12 else tc12
            vals13.append(t13 - tb13_c)
            vals12.append(t12 - tb12_c)
            locked13.append((not bool(r13["unlocked"])) and (not bool(r13["escaped"])))

        pos = x + (j - 1) * w
        axA.bar(pos, vals13, width=w, color=colors[p], alpha=0.88, edgecolor="#222222", lw=0.6, label=f"Phase {p} (tol13)")
        axA.scatter(pos, vals12, marker="o", s=24, facecolors="white", edgecolors="#111111", lw=1.0, zorder=5, label="tol12 marker" if j == 0 else None)
        for i in range(len(arms)):
            if locked13[i]:
                axA.text(pos[i], vals13[i] + 65, "▲", ha="center", va="bottom", fontsize=7.5, color=colors[p])

    axA.text(6.0, 2550, "Separate\ncontrol", ha="center", va="top", fontsize=8.0, color="#991b1b", fontweight="bold")
    axA.set_xticks(x)
    axA.set_xticklabels(arm_labels, fontsize=8.2)
    axA.set_ylabel(r"$\Delta\mathrm{RTL}$ vs Baseline (yr)")
    axA.set_ylim(-1900, 3150)
    axA.set_title("A. Neighbouring Competition (k=10, 12) & Separate Matched Sham", fontweight="bold")
    axA.grid(True, axis="y", alpha=0.28)
    axA.legend(loc="lower left", ncol=2, frameon=True, fontsize=8.0)

    # Panel B: Half-strength interaction I_half11_RTL (uncensored synergy!) across (phase, neighbour_k)
    cats = ["p01\nk=10", "p01\nk=12", "p06\nk=10", "p06\nk=12", "p09\nk=10", "p09\nk=12"]
    xb = np.arange(len(cats))
    i_h12, i_h13, i_f13 = [], [], []
    for p in (1, 6, 9):
        for nk in (10, 12):
            r12 = df_comp[(df_comp["phase"] == p) & (df_comp["neighbour_k"] == nk) & (df_comp["rtag"] == "tol12")].iloc[0]
            r13 = df_comp[(df_comp["phase"] == p) & (df_comp["neighbour_k"] == nk) & (df_comp["rtag"] == "tol13")].iloc[0]
            i_h12.append(float(r12["interaction_half11_rtl"]))
            i_h13.append(float(r13["interaction_half11_rtl"]))
            i_f13.append(float(r13["interaction_I_rtl"]))

    axB.axhline(0.0, color="#333333", lw=0.9)
    wb = 0.34
    axB.bar(xb - wb / 2, i_h12, width=wb, color="#a6cee3", edgecolor="#1f78b4", label=r"Half-strength $I_{0.5,\mathrm{RTL}}$ (tol12)")
    axB.bar(xb + wb / 2, i_h13, width=wb, color="#1f78b4", edgecolor="#08306b", label=r"Half-strength $I_{0.5,\mathrm{RTL}}$ (tol13)")
    axB.scatter(xb, i_f13, marker="D", s=45, color="#e31a1c", zorder=5, label=r"Full-removal $I_{\mathrm{RTL}}$ (tol13, ceiling-capped)")
    for i, val in enumerate(i_h13):
        if abs(val) > 350:
            x_off = xb[i] + wb * 0.62 if i in (3, 4) else xb[i] + wb / 2
            axB.text(x_off, val + (75 if val > 0 else -140), f"{val:+.0f}", ha="center", va="bottom" if val > 0 else "top", fontsize=7.8, fontweight="bold", color="#08306b")
    axB.set_xticks(xb)
    axB.set_xticklabels(cats, fontsize=8.8)
    axB.set_ylabel("Interaction Term $I$ (yr)")
    axB.set_ylim(-2750, 2750)
    axB.set_title("B. Synergy vs Saturation: Half-Strength $I_{0.5,\\mathrm{RTL}}$ & Full $I_{\\mathrm{RTL}}$", fontweight="bold")
    axB.grid(True, axis="y", alpha=0.28)
    axB.legend(loc="lower right", frameon=True, fontsize=8.0)

    # Panel C: Direct alias-free psi_11(t) / 2pi over 62 yr pre-unlock window (p06 & p09)
    t6_b, p6_b = _sample_psi11_trace(6, 1318, 0.0, 4)
    t6_0, p6_0 = _sample_psi11_trace(6, 1318, -1.0, 4)
    t9_b, p9_b = _sample_psi11_trace(9, 1376, 0.0, 4)
    t9_0, p9_0 = _sample_psi11_trace(9, 1376, -1.0, 4)

    axC.axhline(0.0, color="#888888", lw=0.8, ls=":")
    axC.plot(t6_0, p6_0, color="#fdba74", lw=1.8, ls="--", label="p06 w₁₁=0 (+31.2 turns, f>0=1.00)")
    axC.plot(t9_0, p9_0, color="#6ee7b7", lw=1.8, ls="--", label="p09 w₁₁=0 (+31.0 turns, f>0=1.00)")
    axC.plot(t6_b, p6_b, color="#d95f02", lw=2.0, label="p06 base (+0.12 net turns, p2p=450°)")
    axC.plot(t9_b, p9_b, color="#1b9e77", lw=2.0, label="p09 base (+0.26 net turns, p2p=481°)")

    axC.set_xlabel("Elapsed Time in 62-yr Pre-Unlock Window (yr)")
    axC.set_ylabel(r"Unwrapped $\Delta\psi_{11}(t) / 2\pi$  (turns)")
    axC.set_title("C. Direct Alias-Free $\\psi_{11}(t)$: Coherent Libration vs Free Circulation", fontweight="bold")
    axC.grid(True, alpha=0.28)
    axC.legend(loc="upper left", frameon=True, fontsize=8.2)
    # Inset zooming in on base p06 & p09 oscillations around 0
    ax_in = axC.inset_axes([0.50, 0.16, 0.46, 0.40])
    ax_in.axhline(0.0, color="#888888", lw=0.7, ls=":")
    ax_in.plot(t6_b, p6_b, color="#d95f02", lw=1.1)
    ax_in.plot(t9_b, p9_b, color="#1b9e77", lw=1.1)
    ax_in.set_title("Zoom: ~10 coherent 6.2-yr libration cycles", fontsize=7.6)
    ax_in.set_ylim(-0.95, 1.35)
    ax_in.tick_params(labelsize=7.2)
    ax_in.grid(True, alpha=0.25)

    # Panel D: Chirikov overlap S_{10,11} & S_{11,12} (median vs peak) + residence times
    rd_map = {(r["phase"], r["arm"]): r for r in rd}
    labs_d = ["p01\nbase", "p06\nbase", "p09\nbase", "p01\nw₁₁=0", "p06\nw₁₁=0", "p09\nw₁₁=0"]
    keys_d = [(1, "base"), (6, "base"), (9, "base"), (1, "w11_0000"), (6, "w11_0000"), (9, "w11_0000")]
    xd = np.arange(len(keys_d))
    s10_med = [rd_map[k]["chirikov_S_10_11_med"] for k in keys_d]
    s10_max = [rd_map[k]["chirikov_S_10_11_max"] for k in keys_d]
    s12_med = [rd_map[k]["chirikov_S_11_12_med"] for k in keys_d]
    s12_max = [rd_map[k]["chirikov_S_11_12_max"] for k in keys_d]

    wd = 0.34
    axD.axhline(1.0, color="#b91c1c", lw=1.2, ls="--", label="Chirikov overlap S = 1")
    axD.bar(xd - wd / 2, s10_max, width=wd, color="#6366f1", alpha=0.45, edgecolor="#3730a3", label="Peak $S_{10,11}$")
    axD.bar(xd - wd / 2, s10_med, width=wd, color="#3730a3", alpha=0.92, label="Median $S_{10,11}$")
    axD.bar(xd + wd / 2, s12_max, width=wd, color="#14b8a6", alpha=0.45, edgecolor="#0f766e", label="Peak $S_{11,12}$")
    axD.bar(xd + wd / 2, s12_med, width=wd, color="#0f766e", alpha=0.92, label="Median $S_{11,12}$")

    for i, k in enumerate(keys_d):
        res11 = rd_map[k]["harmonics"]["k11"]["residence_yr_within_1width"]
        y_top = max(s10_max[i], s12_max[i], 1.03) + 0.04
        axD.text(xd[i], y_top, f"res₁₁\n{res11:.0f}y", ha="center", va="bottom", fontsize=7.5, color="#1e293b")

    axD.axvline(2.5, color="#64748b", lw=0.9, ls=":")
    axD.set_xticks(xd)
    axD.set_xticklabels(labs_d, fontsize=8.6)
    axD.set_ylabel("Chirikov Overlap Ratio  $S_{k,k+1}$")
    axD.set_ylim(0.0, 2.15)
    axD.set_title("D. Transient Chirikov Overlap ($S_{10,11}, S_{11,12}$) & 11:2 Residence Time", fontweight="bold")
    axD.grid(True, axis="y", alpha=0.28)
    axD.legend(loc="upper left", ncol=2, frameon=True, fontsize=7.8)

    fig.suptitle("Stage 8 Part 2 (V1, L = 20): Neighbouring-Harmonic Competition (k=10, 12), Synergy, and Direct Resonance Diagnostics", fontsize=13, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    out_p = os.path.join(FIG_DIR, "fig3_s8_p2_competition_and_resonance.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Saved {out_p}")


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    compile_s8()
    make_fig2()
    make_fig3()


if __name__ == "__main__":
    main()
