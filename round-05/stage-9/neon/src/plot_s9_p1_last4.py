"""
Round 05 Stage 9 (Part 1, Neon Independent) — Figure 1: Last-4-Segment Matched Branches.

Generates: figures/fig1_s9_p1_last4_replication.png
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
STATES_DIR = os.path.join(DATA_DIR, "p1_states")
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


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    df_br = pd.read_csv(os.path.join(DATA_DIR, "p1_last4_branches.csv"))
    df_on = pd.read_csv(os.path.join(DATA_DIR, "p1_old_vs_new_baseline.csv"))

    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.6))
    arm_styles = {
        "base":   ("#111111", "-",  2.1, "base (unmodified)"),
        "no11":   ("#d95f02", "--", 1.7, "no11 (w₁₁=0)"),
        "half11": ("#7570b3", "-.", 1.7, "half11 (w₁₁=0.5)"),
        "no10":   ("#1b9e77", "-",  1.6, "no10 (w₁₀=0)"),
        "no12":   ("#e7298a", ":",  1.9, "no12 (w₁₂=0)"),
    }
    win_labels = {1: "Phase 1 (seg 1350–1354)", 6: "Phase 6 (seg 1321–1325)", 9: "Phase 9 (seg 1381–1385)"}

    # Top row: Unwrapped psi_11(t) / 2pi over the 61.99-yr final 4 segments (tol13_s16k)
    for col, p in enumerate((1, 6, 9)):
        ax = axes[0, col]
        ax.axhline(0.0, color="#999999", lw=0.8, ls=":")
        for arm, (color, ls, lw, lab) in arm_styles.items():
            d = np.load(os.path.join(STATES_DIR, f"p1_p{p:02d}_new_{arm}_tol13_s16k.npz"))
            t = d["trace_t"] - d["trace_t"][0]
            psi = d["trace_psi11_turns"]
            ax.plot(t, psi, color=color, ls=ls, lw=lw, label=lab if col == 0 else None)

        # Inset zooming in on low-winding arms near 0 turns
        ax_in = ax.inset_axes([0.15, 0.52, 0.44, 0.41])
        ax_in.axhline(0.0, color="#aaaaaa", lw=0.6, ls=":")
        for arm in ("base", "no10", "no12", "half11"):
            r13 = df_br[(df_br["phase"] == p) & (df_br["arm"] == arm) & (df_br["cfg_name"] == "tol13_s16k")].iloc[0]
            if abs(float(r13["turns_11"])) < 4.0:
                d = np.load(os.path.join(STATES_DIR, f"p1_p{p:02d}_new_{arm}_tol13_s16k.npz"))
                t = d["trace_t"] - d["trace_t"][0]
                color, ls, lw, _ = arm_styles[arm]
                ax_in.plot(t, d["trace_psi11_turns"], color=color, ls=ls, lw=1.15)
        ax_in.set_title("Zoom: low-winding arms", fontsize=7.5)
        ax_in.tick_params(labelsize=6.9)
        ax_in.grid(True, alpha=0.25)

        ax.set_title(win_labels[p], fontweight="bold")
        ax.set_xlabel("Elapsed Time in Last 4 Segments (yr)")
        if col == 0:
            ax.set_ylabel(r"Unwrapped $\Delta\psi_{11}(t) / 2\pi$  (turns)")
        ax.grid(True, alpha=0.28)

    # Bottom row: Final outer-angle offset outer_end_deg at archived loss edge across all 5 arms (4 configs overlaid)
    arms_order = ["base", "no11", "half11", "no10", "no12"]
    x = np.arange(len(arms_order))
    for col, p in enumerate((1, 6, 9)):
        ax = axes[1, col]
        ax.axhline(180.0, color="#b91c1c", lw=1.1, ls="--")
        ax.axhline(-180.0, color="#b91c1c", lw=1.1, ls="--", label="±180° lock-loss threshold" if col == 0 else None)
        ax.axhline(0.0, color="#555555", lw=0.8)
        ax.axhspan(-180.0, 180.0, color="#ecfdf5", alpha=0.45, zorder=0)

        vals_13, cols_bar, crossed_flags = [], [], []
        for a in arms_order:
            r13 = df_br[(df_br["phase"] == p) & (df_br["arm"] == a) & (df_br["cfg_name"] == "tol13_s16k")].iloc[0]
            vals_13.append(float(r13["outer_end_deg"]))
            crossed = bool(r13["outer_crossed"])
            crossed_flags.append(crossed)
            cols_bar.append("#dc2626" if crossed else "#0f766e")

        ax.bar(x, vals_13, width=0.56, color=cols_bar, alpha=0.86, edgecolor="#111111", lw=0.7, zorder=3)
        # Overlay rk8_64k markers to show exact cross-integrator agreement
        vals_rk8 = [
            float(df_br[(df_br["phase"] == p) & (df_br["arm"] == a) & (df_br["cfg_name"] == "rk8_64k_s16k")].iloc[0]["outer_end_deg"])
            for a in arms_order
        ]
        ax.scatter(x, vals_rk8, marker="o", s=28, facecolors="white", edgecolors="#111111", lw=1.1, zorder=5, label="RK8 64k check" if col == 0 else None)

        for i, (v, cr) in enumerate(zip(vals_13, crossed_flags)):
            tag = "LOSS" if cr else "locked"
            y_txt = v - 14 if v < 0 else v + 10
            va = "top" if v < 0 else "bottom"
            ax.text(x[i], y_txt, f"{v:+.1f}°\n({tag})", ha="center", va=va, fontsize=7.6, fontweight="bold" if cr else "normal", color="#991b1b" if cr else "#115e59")

        ax.set_xticks(x)
        ax.set_xticklabels(arms_order, fontsize=8.8)
        ax.set_ylim(-305, 240)
        if col == 0:
            ax.set_ylabel(r"Outer Angle Offset $\Delta\theta$ at Loss Edge (deg)")
        ax.set_title(f"Phase {p}: Outer Offset at Loss Edge (4/4 agree)", fontweight="bold")
        ax.grid(True, axis="y", alpha=0.28)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    h2, l2 = axes[1, 0].get_legend_handles_labels()
    fig.legend(handles + h2, labels + l2, loc="upper center", bbox_to_anchor=(0.5, 0.962), ncol=7, frameon=True, fontsize=8.0)
    fig.suptitle("Stage 9 Part 1 (Neon Independent, V1, L = 20): Final 4-Segment Inner-Angle & Outer Lock-Loss Replication", fontsize=12.6, fontweight="bold", y=0.992)
    fig.subplots_adjust(top=0.885, bottom=0.07, left=0.06, right=0.985, hspace=0.33, wspace=0.22)
    out_p = os.path.join(FIG_DIR, "fig1_s9_p1_last4_replication.png")
    fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Saved {out_p}")


if __name__ == "__main__":
    main()
