#!/usr/bin/env python3
"""Generate Stage 16 Part A Figure: figures/fig1_s16_partA_fivehour_audit.png."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE16_DIR = REPO_ROOT / "round-05" / "stage-16" / "neon"
DATA_DIR = STAGE16_DIR / "data"
FIG_DIR = STAGE16_DIR / "figures"


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pl = pd.read_csv(DATA_DIR / "a3_post_late_verify.csv")
    off = pd.read_csv(DATA_DIR / "a3_offset_sweep.csv")
    sep = pd.read_csv(DATA_DIR / "a4_yd_separation_audit.csv")

    plt.rcParams.update({
        "font.size": 9.1, "axes.titlesize": 10.0, "axes.labelsize": 9.1,
        "legend.fontsize": 7.5, "xtick.labelsize": 8.3, "ytick.labelsize": 8.3,
    })
    fig, axes = plt.subplots(1, 3, figsize=(16.6, 5.1), constrained_layout=True)

    # Panel (a): Every-step velocity angle around 1423.1009 across all 4 X paths
    ax = axes[0]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, label="$-180^\\circ$ threshold")
    styles = [
        ("N", 128000, "#1f77b4", "-", "o", 4.5, "Neon 128k vel (5 inside steps, depth 0.0256°)"),
        ("N", 96000,  "#6baed6", "--", "s", 3.2, "Neon 96k vel (stays outside, peak -180.039°)"),
        ("C", 96000,  "#2ca02c", "-.", "^", 3.2, "Codex 96k vel (stays outside, peak -180.133°)"),
        ("C", 128000, "#ff7f0e", ":", "v", 3.2, "Codex 128k vel (stays outside, peak -180.452°)"),
    ]
    for team, n_st, col, ls, mk, ms, lbl in styles:
        sub = pl[(pl["team"] == team) & (pl["n"] == n_st) & (pl["obs"] == "velocity")].sort_values("t")
        x_hr = (sub["t"].values - 1423.1009375) * 15.496846586151104 * 365.25 * 24.0
        ax.plot(x_hr, sub["neon_indep_theta"].values, color=col, ls=ls, lw=1.6 if team == "N" and n_st == 128000 else 1.25,
                marker=mk, ms=ms, label=lbl)
    # Highlight the 32k singleton & 8k miss points on N 128k
    sub_n128 = pl[(pl["team"] == "N") & (pl["n"] == 128000) & (pl["obs"] == "velocity")].sort_values("t")
    x_n128 = (sub_n128["t"].values - 1423.1009375) * 15.496846586151104 * 365.25 * 24.0
    m_in = sub_n128["inside_flag"].values
    ax.axvspan(x_n128[m_in][0], x_n128[m_in][-1], color="#1f77b4", alpha=0.14, label="Inside span: 4.25–6.37 hr bracket")
    ax.scatter([0.0], [-179.9788], color="#d62728", s=65, zorder=6, marker="D", label="32k/16k singleton @1423.1009375")
    ax.set_title("(a) A3 Five-Hour Grazing Visit (X Velocity @1423.1009)")
    ax.set_xlabel("Time relative to 1423.1009375 (hours)")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out,vel}}$ (deg)")
    ax.set_xlim(-13.5, 13.5)
    ax.set_ylim(-181.25, -179.88)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower center", frameon=True, framealpha=0.94, fontsize=7.0)

    # Panel (b): Origin-offset detection sweep on Neon 128k X velocity
    ax = axes[1]
    rates = [32000, 16000, 8000, 2000]
    fracs = []
    det_lbls = []
    std_colors = []
    for r in rates:
        sub = off[off["rate"] == r]
        n_det = int(sub["detects_5hr_visit"].sum())
        n_tot = len(sub)
        std_hit = bool(sub[sub["is_standard_right_endpoint"]]["detects_5hr_visit"].iloc[0])
        fracs.append(100.0 * n_det / n_tot)
        det_lbls.append(f"{n_det}/{n_tot}\n(std: {'HIT' if std_hit else 'MISS'})")
        std_colors.append("#2ca02c" if std_hit else "#d62728")
    x = np.arange(len(rates))
    bars = ax.bar(x, fracs, width=0.52, color=std_colors, alpha=0.86, edgecolor="0.2", lw=0.8)
    for bar, lbl in zip(bars, det_lbls):
        ax.text(bar.get_x() + bar.get_width() / 2.0, bar.get_height() + 2.5, lbl,
                ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r:,}/seg\n(stride {128000//r})" for r in rates])
    ax.set_ylim(0, 122)
    ax.set_ylabel("Origin offsets detecting 5-hr visit (%)")
    ax.set_title("(b) A3 Origin-Offset Sweep: Why 8k Misses & 32k Hits")
    ax.grid(True, axis="y", alpha=0.25)
    ax.text(
        0.52, 0.54,
        "5 consecutive inside steps\n"
        "  • stride 4 (32k): 4/4 hit\n"
        "  • stride 8 (16k): 5/8 hit\n"
        "  • stride 16 (8k): 5/16 hit\n"
        "  • std 8k misses → last exit\n"
        "    jumps by 243.39 d (3-rate)\n"
        "    or 243.21 d (8k vs 32k)",
        transform=ax.transAxes, fontsize=7.5, va="center",
        bbox=dict(boxstyle="round,pad=0.35", fc="#fff8f0", ec="#cc7a00", lw=0.8),
    )

    # Panel (c): A4 Y & D cross-grid & cross-code separation (boundary vs 256/seg)
    ax = axes[2]
    pairs = [
        ("Y", "N96", "N128", "Y\nN96–N128"),
        ("Y", "C96", "C128", "Y\nC96–C128"),
        ("Y", "C96", "N96",  "Y\nC96–N96"),
        ("D", "N96", "N128", "D\nN96–N128"),
        ("D", "C96", "C128", "D\nC96–C128"),
        ("D", "C96", "N96",  "D\nC96–N96"),
    ]
    e_vals, d_vals, lbls = [], [], []
    for arm_c, l, r, lbl in pairs:
        s1 = sep[(sep["arm"] == arm_c) & (sep["obs"] == "canonical") & (sep["left"] == l) & (sep["right"] == r) & (sep["rate"] == 1)]["peak_deg"].iloc[0]
        s256 = sep[(sep["arm"] == arm_c) & (sep["obs"] == "canonical") & (sep["left"] == l) & (sep["right"] == r) & (sep["rate"] == 256)]["peak_deg"].iloc[0]
        e_vals.append(s1); d_vals.append(s256); lbls.append(lbl)
    x3 = np.arange(len(pairs))
    w = 0.36
    be = ax.bar(x3 - w / 2, e_vals, width=w, color="#4c78a8", label="Boundary (1/seg) peak")
    bd = ax.bar(x3 + w / 2, d_vals, width=w, color="#f58518", label="Dense (256/seg) peak")
    for bar in be:
        v = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 1.2, f"{v:.1f}°", ha="center", va="bottom", fontsize=6.9)
    for bar in bd:
        v = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 1.2, f"{v:.1f}°", ha="center", va="bottom", fontsize=6.9)
    ax.set_xticks(x3)
    ax.set_xticklabels(lbls, fontsize=7.6)
    ax.set_ylim(0, 108)
    ax.set_ylabel(r"Max $|\Delta\theta_{\mathrm{can}}|$ on 1500–1900 (deg)")
    ax.set_title("(c) A4 Y & D Separation: Edges vs 256/seg (D Fails 10:2 Claim)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    out_png = FIG_DIR / "fig1_s16_partA_fivehour_audit.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s16_a] Saved {out_png}")


if __name__ == "__main__":
    main()
