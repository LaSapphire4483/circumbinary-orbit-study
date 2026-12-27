"""
Round 05 Stage 10 (Part 1, Neon Strictly Blinded) — Figure 1: Edge 1360 Half-Cosine Fade Counterexample.

Generates: figures/fig1_s10_p1_1360_counterexample.png
"""

from __future__ import annotations

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S10_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S10_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1_states")
FIG_DIR = os.path.join(S10_DIR, "figures")

plt.rcParams.update({
    "font.size": 9.6,
    "axes.titlesize": 10.6,
    "axes.labelsize": 9.6,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "figure.dpi": 220,
})


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    df_o = pd.read_csv(os.path.join(DATA_DIR, "p1_1360_overlap_windows.csv"))
    df_c = pd.read_csv(os.path.join(DATA_DIR, "p1_1360_cadence_offset.csv"))
    df_e = pd.read_csv(os.path.join(DATA_DIR, "p1_1360_events.csv"))

    tr_r = np.load(os.path.join(STATES_DIR, "trace_p1_1360_no10_ramp1_tol13_s16k.npz"))
    tr_b = np.load(os.path.join(STATES_DIR, "trace_p1_1360_base_tol13_s16k.npz"))

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.4))
    axA, axB = axes[0, 0], axes[0, 1]
    axC, axD = axes[1, 0], axes[1, 1]

    # Panel A: Active S_{10,11} (active only over [1360,1361]) & S_{11,12} on no10_ramp1 (tol13_s16k)
    t_r = tr_r["t"] / 1000.0
    t_prev = float(tr_r["t_prev_loss"]) / 1000.0
    t_loss = float(tr_r["t_loss"]) / 1000.0
    axA.axhline(1.0, color="#b91c1c", lw=1.2, ls="--", label="Chirikov S = 1")
    axA.axvspan(t_r[0], (tr_r["t"][0] + 15.4968466) / 1000.0, color="#dbeafe", alpha=0.65, label="(10,11) active ramp [1360,1361]")
    axA.axvspan(t_prev, t_loss, color="#fee2e2", alpha=0.65, label="Crossing seg [1415,1416]")
    axA.plot(t_r, tr_r["S1112_act"], color="#0f766e", lw=1.1, label="Active $S_{11,12}^{\\mathrm{ret}}(t)$ (max 0.753)")
    axA.plot(t_r, tr_r["S1011_act"], color="#2563eb", lw=1.5, label="Active $S_{10,11}^{\\mathrm{ret}}(t)$ (max 0.497, then N/A)")
    axA.text(21.45, 1.04, "ZERO samples > 1 & ZERO joint occupancy (dt = 0.354 d)", fontsize=8.0, color="#991b1b", fontweight="bold")
    axA.set_xlim(t_r[0] - 0.02, t_loss + 0.03)
    axA.set_ylim(0.0, 1.25)
    axA.set_xlabel("Time $t$ (kyr)")
    axA.set_ylabel("Active Retained Overlap Ratio $S$")
    axA.set_title("A. 1360 Half-Cosine Fade (tol13, sub=16k): Active $S(t)$ Through Loss 1416", fontweight="bold")
    axA.grid(True, alpha=0.28)
    axA.legend(loc="upper left", frameon=True, fontsize=7.6)

    # Panel B: Same-integration comparison across 3 settings (tol12, tol13, rk8_64k) for base vs no10_ramp1
    cats = ["base\n(10,11)\nstrict_pre", "base\n(11,12)\nstrict_pre", "base\n(11,12)\nincl_cross",
            "ramp1\n(10,11)\n[1360–61]", "ramp1\n(11,12)\nstrict_pre", "ramp1\n(11,12)\nincl_cross"]
    specs = [
        ("base", "10_11", "strict_pre"),
        ("base", "11_12", "strict_pre"),
        ("base", "11_12", "incl_cross"),
        ("no10_ramp1", "10_11", "strict_pre"),
        ("no10_ramp1", "11_12", "strict_pre"),
        ("no10_ramp1", "11_12", "incl_cross"),
    ]
    xb = np.arange(len(cats))
    wb = 0.25
    axB.axhline(1.0, color="#b91c1c", lw=1.2, ls="--")
    axB.axvline(2.5, color="#64748b", lw=1.0, ls="--")
    cfg_meta = [("tol12_s16k", "#60a5fa", "tol12 (sub=16k)"), ("tol13_s16k", "#1d4ed8", "tol13 (sub=16k)"), ("rk8_64k_s16k", "#0f766e", "RK8 64k (sub=16k)")]
    for j, (cn, clr, lab) in enumerate(cfg_meta):
        vals = [float(df_o[(df_o["arm"] == a) & (df_o["cfg_name"] == cn) & (df_o["pair"] == pr) & (df_o["window"] == wn)].iloc[0]["S_peak"]) for a, pr, wn in specs]
        axB.bar(xb + (j - 1) * wb, vals, width=wb, color=clr, alpha=0.88, edgecolor="#111111", lw=0.6, label=lab)
    axB.text(3.95, 1.08, "no10_ramp1:\nAll 3 resolutions < 0.87\n(tol13 & RK8 ≤ 0.753!)", ha="center", fontsize=7.9, color="#065f46",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#ecfdf5", edgecolor="#6ee7b7"))
    axB.set_xticks(xb)
    axB.set_xticklabels(cats, fontsize=7.9)
    axB.set_ylim(0.0, 1.72)
    axB.set_ylabel("Peak Active Overlap $S_{\\max}$")
    axB.set_title("B. Peak Active Overlap Across 3 Resolutions (Strict Pre vs Incl. Crossing)", fontweight="bold")
    axB.grid(True, axis="y", alpha=0.28)
    axB.legend(loc="upper right", frameon=True, fontsize=7.8)

    # Panel C: Fixed-trajectory cadence & offset sensitivity (NO reintegration!) on no10_ramp1 (tol13 & rk8_64k)
    strides = [1, 4, 16, 32, 64]
    dt_vals = [0.354, 1.415, 5.660, 11.320, 22.641]
    xc = np.arange(len(strides))
    axC.axhline(1.0, color="#b91c1c", lw=1.1, ls="--", label="Chirikov S = 1")
    for cn, pr, clr, mkr, lab in (
        ("tol13_s16k",   "11_12", "#0f766e", "s", "tol13 (11,12) incl_cross"),
        ("rk8_64k_s16k", "11_12", "#14b8a6", "o", "RK8 64k (11,12) incl_cross"),
        ("tol13_s16k",   "10_11", "#2563eb", "^", "tol13 (10,11) active [1360–61]"),
    ):
        mins, maxs, meds = [], [], []
        for st in strides:
            sub = df_c[(df_c["cfg_name"] == cn) & (df_c["pair"] == pr) & (df_c["window"] == "incl_cross") & (df_c["stride"] == st)]
            mins.append(float(sub["S_peak"].min())); maxs.append(float(sub["S_peak"].max())); meds.append(float(sub["S_peak"].median()))
        axC.fill_between(xc, mins, maxs, color=clr, alpha=0.22)
        axC.plot(xc, meds, color=clr, lw=1.8, marker=mkr, ms=5.5, label=lab)
    axC.set_xticks(xc)
    axC.set_xticklabels([f"×{s}\n({dt:.2f} d)" for s, dt in zip(strides, dt_vals)], fontsize=8.3)
    axC.set_ylim(0.22, 1.12)
    axC.set_xlabel("Sub-Sampling Stride & Cadence on Fixed Trajectory (zero reintegration)")
    axC.set_ylabel("Peak Active $S$ (min–max band across offsets)")
    axC.set_title("C. Fixed-Trajectory Cadence & Offset Sensitivity (Zero > 1 at All Offsets)", fontweight="bold")
    axC.grid(True, alpha=0.28)
    axC.legend(loc="lower left", frameon=True, fontsize=7.8)

    # Panel D: Reintegration check (sub=1 vs sub=16k) & Canonical vs Physical-velocity outer crossing edges
    labs_d = ["base\ntol12", "base\ntol13", "base\nRK8 64k", "ramp1\ntol12", "ramp1\ntol13", "ramp1\nRK8 64k"]
    xd = np.arange(len(labs_d))
    wd = 0.34
    s1_edges, s16_edges = [], []
    for arm, base_c in (("base", "tol12"), ("base", "tol13"), ("base", "rk8_64k"), ("no10_ramp1", "tol12"), ("no10_ramp1", "tol13"), ("no10_ramp1", "rk8_64k")):
        r1 = df_e[(df_e["arm"] == arm) & (df_e["cfg_name"] == f"{base_c}_s1")].iloc[0]
        r16 = df_e[(df_e["arm"] == arm) & (df_e["cfg_name"] == f"{base_c}_s16k")].iloc[0]
        s1_edges.append(int(r1["first_cross_edge"]))
        s16_edges.append(int(r16["first_cross_edge"]))

    axD.axvline(2.5, color="#64748b", lw=1.0, ls="--")
    axD.axhline(1416, color="#0f766e", lw=1.0, ls=":", label="Stage 9 ramp1 crossing (1416)")
    axD.axhline(1385, color="#334155", lw=1.0, ls=":", label="Archived base crossing (1385)")
    axD.bar(xd - wd / 2, [v - 1360 for v in s1_edges], width=wd, bottom=1360, color="#93c5fd", edgecolor="#1e40af", label="sub = 1 (coarse output)")
    axD.bar(xd + wd / 2, [v - 1360 for v in s16_edges], width=wd, bottom=1360, color="#1d4ed8", edgecolor="#1e3a8a", label="sub = 16,000 (same-int dense)")
    for i in range(len(labs_d)):
        axD.text(xd[i] - wd / 2, s1_edges[i] + 0.8, str(s1_edges[i]), ha="center", va="bottom", fontsize=7.6, color="#1e40af")
        axD.text(xd[i] + wd / 2, s16_edges[i] + 0.8, str(s16_edges[i]), ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1e3a8a")
    axD.set_xticks(xd)
    axD.set_xticklabels(labs_d, fontsize=8.3)
    axD.set_ylim(1360, 1428)
    axD.set_ylabel("First Outer-Angle Crossing Edge (global seg)")
    axD.set_title("D. Reintegration Check (sub=1 vs 16k; 12/12 Phys = Can Edge)", fontweight="bold")
    axD.grid(True, axis="y", alpha=0.28)
    axD.legend(loc="upper left", frameon=True, fontsize=7.6)

    fig.suptitle("Stage 10 Part 1 (Neon Strictly Blinded, V1 Phase 9, L = 20): Edge 1360 Half-Cosine Fade Counterexample", fontsize=12.4, fontweight="bold", y=0.988)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    out_p = os.path.join(FIG_DIR, "fig1_s10_p1_1360_counterexample.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Saved {out_p}")


if __name__ == "__main__":
    main()
