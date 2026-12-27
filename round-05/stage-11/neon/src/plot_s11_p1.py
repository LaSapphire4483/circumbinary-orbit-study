"""Generate Stage 11 Part 1 verification figure (fig1_s11_p1_verification.png)."""

from __future__ import annotations

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S11_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S11_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p1_states")
FIG_DIR = os.path.join(S11_DIR, "figures")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s11_p1 import SEG_START, load_p09_joined, score_outer_s11  # noqa: E402


def _cap(edge: int, cap: float = 1512.0) -> float:
    return float(edge) if edge > 0 else cap


def main() -> None:
    ev = pd.read_csv(os.path.join(DATA_DIR, "p1_events.csv"))
    p1a = pd.read_csv(os.path.join(DATA_DIR, "p1a_smooth_pair_summary.csv"))
    full_s, full_t, _ = load_p09_joined()

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.4,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.7,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.5), dpi=180, gridspec_kw={"width_ratios": [1.05, 1.15, 1.12]})

    # --- Panel A: Part 1A 403-yr smooth-pair across 7 resolutions ---
    ax = axes[0]
    cfg7 = ["tol12", "tol13", "tol14", "rk8_64k", "rk8_96k", "rk8_128k", "rk8_160k"]
    sub_a = p1a.set_index("cfg").loc[cfg7]
    x = np.arange(len(cfg7))
    ax.plot(x, sub_a["T_quarter_025"], "o-", color="#d62728", lw=1.8, ms=6.5, label="(0.50, 0.25) quarter ramp")
    ax.plot(x, sub_a["T_base"], "s--", color="#333333", lw=1.6, ms=6.0, label="Paired base control")
    ax.plot(x, sub_a["T_half_050"], "^-", color="#1b7837", lw=1.8, ms=7.0, label="(0.50, 0.50) half ramp")

    ax.annotate("5/6 high-res exact:\n1380 / 1384 / 1406\ngap = 26 segs (402.9 yr)",
                xy=(4.0, 1406), xytext=(2.4, 1421), fontsize=7.6, fontweight="bold", color="#1b7837",
                bbox=dict(boxstyle="round,pad=0.25", fc="#eef8ef", ec="#a8d5ad"),
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#1b7837"))
    ax.annotate("tol13:\n1380/1385/1407\n(gap=27)", xy=(1.0, 1407), xytext=(0.45, 1391),
                fontsize=7.2, color="#1f77b4",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#1f77b4"))
    ax.annotate("tol12:\n1435", xy=(0.0, 1435), xytext=(0.45, 1434), fontsize=7.4, color="#666666")

    ax.set_xticks(x)
    ax.set_xticklabels(cfg7, rotation=28, ha="right", fontsize=8.0)
    ax.set_ylim(1372, 1445)
    ax.set_ylabel("First Crossing Edge T")
    ax.set_title("A. Part 1A: 403-Year Smooth-Ramp Gap (m = 0.50)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.6)

    # --- Panel B: Part 1B Discrepancies convergence ladder (all 9 settings) ---
    ax = axes[1]
    cfg9 = ["tol12", "tol13", "tol14", "tol145", "rk8_64k", "rk8_96k", "rk8_128k", "rk8_160k", "rk8_192k"]
    ax.axhline(1500, color="#444444", ls="--", lw=1.0, label="Cutoff 1500 (locked >1500)")
    ax.axhline(1425, color="#1f77b4", ls=":", lw=1.0, alpha=0.7)

    arm_meta = [
        ("ramp050_m025", "(0.25, 0.50) half ramp", "o-", "#1f77b4", 6.5),
        ("ramp010_m050", "(0.50, 0.10) 0.1-seg ramp", "D-", "#d95f02", 6.2),
        ("step_m025", "(0.25, 0.00) matched step", "s--", "#7570b3", 5.8),
    ]
    for arm, lbl, fmt, col, ms in arm_meta:
        xs, ys = [], []
        for idx, c in enumerate(cfg9):
            m = ev[(ev["arm"] == arm) & (ev["cfg"] == c)]
            if len(m) == 0:
                continue
            xs.append(idx)
            ys.append(_cap(int(m["first_cross_edge"].iloc[0])))
        ax.plot(xs, ys, fmt, color=col, lw=1.6, ms=ms, label=lbl)

    ax.annotate("96k-192k lock\non 1425 (4/4)", xy=(6.5, 1425), xytext=(4.8, 1468),
                fontsize=7.6, fontweight="bold", color="#1f77b4",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#1f77b4"))
    ax.annotate("96k-160k: 1423\n192k shifts -> 1429", xy=(8.0, 1429), xytext=(4.9, 1392),
                fontsize=7.4, fontweight="bold", color="#b34700",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#b34700"))
    ax.annotate("step_m025 >1500\n(6/6 high-res)", xy=(4.0, 1512), xytext=(0.4, 1522),
                fontsize=7.4, color="#542788",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#542788"))

    ax.set_xticks(np.arange(len(cfg9)))
    ax.set_xticklabels(cfg9, rotation=28, ha="right", fontsize=7.8)
    ax.set_ylim(1382, 1536)
    ax.set_ylabel("First Crossing Edge T")
    ax.set_title("B. Part 1B: Resolution Ladder on Disputed Arms")
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.4)

    # --- Panel C: Angular divergence |Delta-theta| vs rk8_160k on ramp050_m025 & ramp010_m050 ---
    ax = axes[2]
    segs = np.arange(SEG_START, 1501)
    ref_25 = np.load(os.path.join(STATES_DIR, "p1_1300_ramp050_m025_rk8_160k.npz"))
    d_ref_25 = score_outer_s11(full_s, full_t, ref_25["states"], ref_25["time"], SEG_START)["dth_post"]
    ref_10 = np.load(os.path.join(STATES_DIR, "p1_1300_ramp010_m050_rk8_160k.npz"))
    d_ref_10 = score_outer_s11(full_s, full_t, ref_10["states"], ref_10["time"], SEG_START)["dth_post"]

    curves = [
        ("ramp050_m025", "tol14", d_ref_25, "#9ecae1", "--", 1.3, "(0.25,0.5) tol14"),
        ("ramp050_m025", "rk8_64k", d_ref_25, "#4292c6", "-", 1.4, "(0.25,0.5) 64k"),
        ("ramp050_m025", "rk8_128k", d_ref_25, "#084594", "-", 1.6, "(0.25,0.5) 128k"),
        ("ramp050_m025", "rk8_192k", d_ref_25, "#1b7837", "-", 1.6, "(0.25,0.5) 192k"),
        ("ramp010_m050", "tol14", d_ref_10, "#fdae6b", "--", 1.3, "(0.5,0.1) tol14"),
        ("ramp010_m050", "rk8_64k", d_ref_10, "#f16913", "-", 1.4, "(0.5,0.1) 64k"),
        ("ramp010_m050", "rk8_128k", d_ref_10, "#a63603", "-", 1.6, "(0.5,0.1) 128k"),
        ("ramp010_m050", "rk8_192k", d_ref_10, "#d62728", ":", 1.8, "(0.5,0.1) 192k"),
    ]
    for arm, cfg, d_ref, col, ls, lw, lbl in curves:
        d = np.load(os.path.join(STATES_DIR, f"p1_1300_{arm}_{cfg}.npz"))
        dc = score_outer_s11(full_s, full_t, d["states"], d["time"], SEG_START)["dth_post"]
        ad = np.maximum(np.abs(dc - d_ref), 1e-13)
        ax.semilogy(segs[1:], ad[1:], color=col, ls=ls, lw=lw, label=lbl)

    for thr, txt in ((1.0, "1 deg"), (10.0, "10 deg"), (90.0, "90 deg")):
        ax.axhline(thr, color="#555555", ls=":", lw=0.8, alpha=0.75)
        ax.text(1302, thr * 1.28, txt, fontsize=7.0, color="#444444")

    ax.axvline(1425, color="#1f77b4", ls="--", lw=0.9, alpha=0.6)
    ax.axvline(1423, color="#d95f02", ls="--", lw=0.9, alpha=0.6)
    ax.set_xlim(1300, 1465)
    ax.set_ylim(1e-12, 2e3)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("|Delta-theta vs rk8_160k| (deg, log)")
    ax.set_title("C. Divergence Growth vs rk8_160k (Lyapunov + FP64 Floor)")
    ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.92, fontsize=6.8)

    fig.suptitle("Stage 11 Part 1 (Neon Blinded Verdict): 403-Year Gap Replication & Disputed-Path Convergence",
                 fontsize=11.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.945])
    os.makedirs(FIG_DIR, exist_ok=True)
    out = os.path.join(FIG_DIR, "fig1_s11_p1_verification.png")
    fig.savefig(out, dpi=180)
    plt.close(fig)
    print(f"Generated {out}")


if __name__ == "__main__":
    main()
