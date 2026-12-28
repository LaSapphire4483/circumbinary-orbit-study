#!/usr/bin/env python3
"""Generate Stage 15 Part A Figure (figures/fig1_s15_partA_returns_errata.png)."""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE15_DIR = REPO_ROOT / "round-05" / "stage-15" / "neon"
DATA_DIR = STAGE15_DIR / "data"
FIG_DIR = STAGE15_DIR / "figures"

sys.path.insert(0, str(STAGE15_DIR / "src"))
import run_s15_a as a_mod


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    lib = a_mod.ensure_lib()
    hist_s, hist_t, q64_edges, _, off1300 = a_mod.load_common_history_and_anchors()
    bg64 = a_mod.build_dense_background_64(a_mod.DEFAULT_CACHE, q64_edges, lib)
    seg64 = 1300.0 + np.arange(len(bg64), dtype=np.float64) / 64.0

    def load_dth64(team: str, n_st: int, arm: str) -> np.ndarray:
        if team == "C":
            z = np.load(a_mod.S14_CODEX_DIR / "data" / f"{arm}_{n_st}.npz")
            pe = z["state"][:, :, 0].astype(np.float64)
            pdn = z["dense"][:, :, :, 0].astype(np.float64)
        else:
            z = np.load(a_mod.S14_NEON_DIR / "data" / "b_states" / f"b14_{arm}_rk8_kahan_{n_st}.npz")
            pe = z["planet_edges"].astype(np.float64)
            pdn = z["planet_dense"].astype(np.float64)
        p64 = np.empty((len(bg64), 4), dtype=np.float64)
        p64[0] = pe[0]
        p64[1:] = pdn.reshape(-1, 4)
        s64 = np.empty((len(bg64), 4, 4), dtype=np.float64)
        s64[:, :3, :] = bg64
        s64[:, 3, :] = p64
        th_w, _, _ = a_mod.outer_angle_wrapped(s64)
        return a_mod.unwrap_from_1300(th_w, off1300)

    f_n128 = load_dth64("N", 128000, "full")
    x_n128 = load_dth64("N", 128000, "drop10")
    x_c128 = load_dth64("C", 128000, "drop10")
    df_err = pd.read_csv(DATA_DIR / "a2_errata_audit.csv")

    plt.rcParams.update({
        "font.size": 9.3, "axes.titlesize": 10.2, "axes.labelsize": 9.3,
        "legend.fontsize": 7.4, "xtick.labelsize": 8.4, "ytick.labelsize": 8.4,
    })
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.9), constrained_layout=True)

    # Panel (a): F (full) brief returns around 1383.1..1383.7 (64/seg vs 32_even vs 1_edge)
    ax = axes[0]
    m = (seg64 >= 1383.0) & (seg64 <= 1384.0)
    s_m, y_m = seg64[m], f_n128[m]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, label="$-180^\\circ$ threshold")
    ax.plot(s_m, y_m, color="#1f77b4", lw=1.5, marker=".", ms=4.5, label="64/seg (6 returns, first 1383.21875)")
    ax.plot(s_m[::2], y_m[::2], color="#ff7f0e", lw=0.0, marker="o", mfc="none", ms=6.0, mew=1.2, label="32/seg even (2 returns)")
    ax.plot([1383.0, 1384.0], [f_n128[(1383-1300)*64], f_n128[(1384-1300)*64]], color="#d62728", lw=0.0, marker="D", ms=6.5, label="1/seg boundaries (0 returns)")
    ax.set_title("(a) A1 Full Gravity F Brief Returns (1383.0–1384.0)")
    ax.set_xlabel("Segment coordinate")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1383.0, 1384.0)
    ax.set_ylim(-255, -125)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94)

    # Panel (b): X (drop10) brief returns 1422.5..1423.25 highlighting 1422.765625 & 1423.046875
    ax = axes[1]
    m2 = (seg64 >= 1422.5) & (seg64 <= 1423.25)
    s2, yn2, yc2 = seg64[m2], x_n128[m2], x_c128[m2]
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, label="$-180^\\circ$ threshold")
    ax.plot(s2, yn2, color="#1f77b4", lw=1.6, marker=".", ms=4.5, label="Neon 128k X (64/seg, 8 returns)")
    ax.plot(s2, yc2, color="#2ca02c", lw=1.3, ls="--", marker="x", ms=4.0, label="Codex 128k X (64/seg, 8 returns)")
    ax.annotate("1422.765625:\nCodex $-180.37^\\circ$\nNeon $-179.76^\\circ$",
                xy=(1422.765625, -180.0), xytext=(1422.53, -242.0), fontsize=7.4,
                bbox=dict(boxstyle="round,pad=0.22", fc="#f4f9ff", ec="#1f77b4", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9))
    ax.annotate("Return 1423.046875\nRe-exit 1423.0625",
                xy=(1423.046875, -179.5), xytext=(1422.92, -138.0), fontsize=7.4,
                bbox=dict(boxstyle="round,pad=0.22", fc="#fff5f5", ec="#d62728", lw=0.8),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.9))
    ax.set_title("(b) A1 Drop10 X Brief Returns (1422.5–1423.25)")
    ax.set_xlabel("Segment coordinate")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1422.5, 1423.25)
    ax.set_ylim(-260, -115)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94)

    # Panel (c): Six numeric errata comparison (printed vs recomputed from raw)
    ax = axes[2]
    sub_e = df_err[df_err["needs_report_correction"]].copy()
    labels = [f"{int(r['n_steps_seg'])//1000}k\n{r['arm']}" for _, r in sub_e.iterrows()]
    x = np.arange(len(labels))
    w = 0.36
    b1 = ax.bar(x - w / 2, sub_e["s14_report_printed"].values, width=w, color="#ff9896", edgecolor="#d62728", lw=0.8, label="Stage 14 printed (erroneous)")
    b2 = ax.bar(x + w / 2, sub_e["recomputed_max_abs_phys_minus_can_deg"].values, width=w, color="#1f77b4", edgecolor="0.2", lw=0.7, label="Recomputed from raw (corrected)")
    for bar, (_, r) in zip(b2, sub_e.iterrows()):
        v = r["recomputed_max_abs_phys_minus_can_deg"]
        e_idx = int(r["edge_of_max"])
        ax.text(bar.get_x() + bar.get_width() / 2.0, v + 0.08, f"{v:.3f}°\n(@{e_idx})",
                ha="center", va="bottom", fontsize=7.0, color="#0d3b66")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 5.1)
    ax.set_title(r"(c) A2 Six Errata: $\max|\theta_{\mathrm{phys}}-\theta_{\mathrm{can}}|$ (1300–1500)")
    ax.set_ylabel("Max absolute angle difference (deg)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    out_png = FIG_DIR / "fig1_s15_partA_returns_errata.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s15_a] Saved {out_png}")


if __name__ == "__main__":
    main()
