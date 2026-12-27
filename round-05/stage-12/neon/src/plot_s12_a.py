#!/usr/bin/env python3
"""
Stage 12 Part A (Neon Independent) — 4-Panel Verification Figure (fig1_s12_partA_verification.png)
  A. A1 Layer 2 (Codex 128k scratch replay): mass (+1477) vs both (>1500) on bitwise-identical background
  B. A1 Layer 3 (Neon independent RK8 128k): 4 Kahan modes all cross negatively at 1423 yet diverge >450 deg
  C. A2 Matched Shape Curves F_eps(u) and Derivatives dF_eps/du (shared area 0.5, shared max slope pi/2)
  D. A2 14/14 Exact 0-Edge Replication of the 247.95-yr Shape Effect (96k & 128k vs Codex Targets)
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from run_s12_a import load_cal_and_history, outer_angle_wrapped, SEG_START

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE_DIR = REPO_ROOT / "round-05" / "stage-12" / "neon"
DATA_DIR = STAGE_DIR / "data"
FIG_DIR = STAGE_DIR / "figures"


def unwrap_dth(hist_s: np.ndarray, hist_t: np.ndarray, post_s: np.ndarray, seg_dt: float) -> np.ndarray:
    post_t = seg_dt * np.arange(SEG_START, SEG_START + len(post_s), dtype=np.float64)
    full_s = np.concatenate([hist_s[:SEG_START], post_s], axis=0)
    full_t = np.concatenate([hist_t[:SEG_START], post_t], axis=0)
    th_w, _, _ = outer_angle_wrapped(full_s)
    inc = np.diff(th_w)
    th_u = np.concatenate([[0.0], np.cumsum(np.arctan2(np.sin(inc), np.cos(inc)))])
    ref = float(np.median(th_u[(full_t >= 6000.0) & (full_t <= 12000.0)]))
    return np.degrees(th_u - ref)[SEG_START:]


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    cal, hist_s, hist_t = load_cal_and_history()
    seg_dt = cal["seg_dt"]
    segs = np.arange(SEG_START, 1501)

    plt.rcParams.update({
        "font.size": 8.6,
        "axes.titlesize": 9.8,
        "axes.labelsize": 8.8,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.8), dpi=180)

    # --- Panel A: Codex Scratch Replay (128k & 96k mass vs both) ---
    ax = axes[0, 0]
    curves_a = [
        ("codex_replay_mass_128000.npz", "Codex replay 128k mass (T=1477, +1)", "#d62728", "-", 2.0),
        ("codex_replay_both_128000.npz", "Codex replay 128k both (>1500)", "#1f77b4", "--", 1.8),
        ("codex_replay_mass_96000.npz",  "Codex replay 96k mass (>1500)", "#ff7f0e", ":", 1.4),
        ("codex_replay_both_96000.npz",  "Codex replay 96k both (>1500)", "#2ca02c", "-.", 1.4),
    ]
    for fn, lbl, col, ls, lw in curves_a:
        st = np.load(DATA_DIR / "a1_replay_states" / fn)["states"]
        dth = unwrap_dth(hist_s, hist_t, st, seg_dt)
        ax.plot(segs, dth, color=col, ls=ls, lw=lw, label=lbl)
    ax.axhline(180.0, color="#555555", ls="--", lw=0.9)
    ax.axhline(-180.0, color="#555555", ls="--", lw=0.9)
    ax.axvline(1477, color="#d62728", ls=":", lw=1.0)
    ax.annotate("Edge 1477 (+1)\n+174.87° → +207.52°\n(bitwise = archive)",
                xy=(1477, 207.52), xytext=(1398, 345),
                fontsize=7.6, color="#8b0000",
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#d62728"),
                bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec="#d62728", lw=0.7))
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-230, 610)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("Unwrapped Outer-Angle Offset Δθ (deg)")
    ax.set_title("A. A1 Layer 2: Exact Scratch Replay of Codex mass vs both (Bitwise = Archive)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.5)

    # --- Panel B: Neon Independent RK8 (128k, 4 Kahan modes) ---
    ax = axes[0, 1]
    curves_b = [
        ("a1_neon_ordinary_128000.npz", "Neon RK8 128k ordinary (T=1423, -1)", "#111111", "-", 1.9),
        ("a1_neon_planet_128000.npz",   "Neon RK8 128k planet (T=1423, -1; same bg as ord)", "#1f77b4", "--", 1.7),
        ("a1_neon_mass_128000.npz",     "Neon RK8 128k mass (T=1423, -1)", "#d62728", "-", 1.9),
        ("a1_neon_both_128000.npz",     "Neon RK8 128k both (T=1423, -1; same bg as mass)", "#2ca02c", "-.", 1.7),
    ]
    for fn, lbl, col, ls, lw in curves_b:
        st = np.load(DATA_DIR / "a1_neon_states" / fn)["states"]
        dth = unwrap_dth(hist_s, hist_t, st, seg_dt)
        ax.plot(segs, dth, color=col, ls=ls, lw=lw, label=lbl)
    ax.axhline(180.0, color="#555555", ls="--", lw=0.9)
    ax.axhline(-180.0, color="#555555", ls="--", lw=0.9)
    ax.axvline(1423, color="#333333", ls=":", lw=1.0)
    ax.annotate("All 8 Neon RK8 runs\ncross negatively at 1423;\nmass vs both split >455° later",
                xy=(1423, -180), xytext=(1312, -960),
                fontsize=7.6, color="#222222",
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#333333"),
                bbox=dict(boxstyle="round,pad=0.25", fc="#f7f7f7", ec="#666666", lw=0.7))
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-1460, 240)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("Unwrapped Outer-Angle Offset Δθ (deg)")
    ax.set_title("B. A1 Layer 3: Independent Neon RK8 (128k) — Same T=1423 (-1), >455° Split Later")
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.3)

    # --- Panel C: A2 Matched Shape Curves and Derivatives ---
    ax = axes[1, 0]
    u = np.linspace(0.0, 1.0, 1001)
    x = 0.5 * (1.0 - np.cos(np.pi * u))
    y = 2.0 * x - 1.0
    z = y ** 2
    ax2 = ax.twinx()
    styles = [
        (-0.30, "ε = -0.30 (steeper tails)", "#1f77b4", "-"),
        ( 0.00, "ε =  0.00 (standard cosine)", "#111111", "--"),
        (+0.30, "ε = +0.30 (flatter tails)", "#d62728", "-."),
    ]
    h1, h2 = [], []
    for eps, lbl, col, ls in styles:
        F = x + eps * x * (1.0 - x) * y ** 3
        dF = 0.5 * np.pi * np.sqrt(np.maximum(0.0, 1.0 - z)) * (1.0 + 0.5 * eps * z * (3.0 - 5.0 * z))
        l1, = ax.plot(u, F, color=col, ls=ls, lw=1.9, label=f"F(u): {lbl}")
        l2, = ax2.plot(u, dF, color=col, ls=":", lw=1.4, alpha=0.85, label=f"F'(u): ε={eps:+.2f}")
        h1.append(l1); h2.append(l2)
    ax.plot([0.5], [0.5], "ko", ms=5)
    ax2.plot([0.5], [0.5 * np.pi], "ks", ms=5)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.04, 1.08)
    ax2.set_ylim(-0.08, 1.80)
    ax2.grid(False)
    ax.set_xlabel("Normalized Transition Progress u")
    ax.set_ylabel("Removed Fraction F_ε(u)")
    ax2.set_ylabel("Slope dF_ε/du (max = π/2 at u = 0.5)")
    ax.set_title("C. A2 Verified Shape Family: Identical Area (0.5), Zero End Slopes & Max Rate π/2")
    ax.legend(handles=h1, loc="upper left", frameon=True, framealpha=0.93, fontsize=7.5)
    ax.text(0.54, 0.14, "Shared for all ε:\n• F(0)=0, F(0.5)=0.5, F(1)=1\n• F'(0)=F'(1)=0, max F'=π/2\n• ∫F du = 0.500000 (exact)",
            fontsize=7.5, bbox=dict(boxstyle="round,pad=0.25", fc="#fafafa", ec="#999999", lw=0.7))

    # --- Panel D: A2 14/14 Exact 0-Edge Replication ---
    ax = axes[1, 1]
    ev2 = pd.read_csv(DATA_DIR / "a2_neon_events.csv")
    order = ["base", "qminus", "qcos", "qplus", "hminus", "hcos", "hplus"]
    labels = ["base\n(unmod)", "qminus\nw=.25\nε=-.30", "qcos\nw=.25\nε=0", "qplus\nw=.25\nε=+.30",
              "hminus\nw=.50\nε=-.30", "hcos\nw=.50\nε=0", "hplus\nw=.50\nε=+.30"]
    xs = np.arange(len(order))
    e96 = ev2[ev2["n_steps_seg"] == 96000].set_index("arm")
    e128 = ev2[ev2["n_steps_seg"] == 128000].set_index("arm")
    y96 = [int(e96.loc[a, "raw"]) for a in order]
    y128 = [int(e128.loc[a, "raw"]) for a in order]
    ytgt = [int(e128.loc[a, "codex_target_T"]) for a in order]

    ax.bar(xs - 0.16, y96, width=0.30, color="#4c78a8", edgecolor="#222222", lw=0.7, label="Neon RK8 96k (exact 7/7)")
    ax.bar(xs + 0.16, y128, width=0.30, color="#f58518", edgecolor="#222222", lw=0.7, label="Neon RK8 128k (exact 7/7)")
    ax.scatter(xs, ytgt, marker="D", s=46, color="#111111", zorder=6, label="Codex Stage 11 target")

    for i, val in enumerate(y128):
        ax.text(xs[i], val + 0.9, f"{val}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    # Bracket annotating -16 H (-247.95 yr) advance for both hminus and hplus vs hcos
    ax.annotate("", xy=(4.0, 1393.5), xytext=(5.0, 1405.0),
                arrowprops=dict(arrowstyle="<->", color="#d62728", lw=1.3))
    ax.annotate("", xy=(6.0, 1393.5), xytext=(5.0, 1405.0),
                arrowprops=dict(arrowstyle="<->", color="#d62728", lw=1.3))
    ax.text(5.0, 1411.2, "Both long deformations: −16 H (−247.95 yr)\n6/6 within-duration directions match Codex",
            ha="center", va="bottom", fontsize=7.6, color="#8b0000",
            bbox=dict(boxstyle="round,pad=0.22", fc="#fff5f5", ec="#d62728", lw=0.7))

    ax.axhline(1384, color="#555555", ls=":", lw=1.0)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(1372, 1419.5)
    ax.set_ylabel("First Negative Crossing Edge T (all 4 clocks identical)")
    ax.set_title("D. A2 Independent Replication: 14/14 Exact 0-Edge Match & −247.95 yr Shape Effect")
    ax.legend(loc="upper left", frameon=True, framealpha=0.93, fontsize=7.5)

    fig.suptitle("Stage 12 Part A (Neon Independent): A1 Final-Addition Verification & A2 248-Year Shape Effect",
                 fontsize=11.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out = FIG_DIR / "fig1_s12_partA_verification.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    print(f"Generated {out}")


if __name__ == "__main__":
    main()
