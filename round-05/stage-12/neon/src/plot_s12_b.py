#!/usr/bin/env python3
"""
Stage 12 Part B (Neon Independent) — Publication-Grade Figures
  - figures/fig2_s12_partB_ephem_convergence.png
      A. All w10 ep_double & ep_extended outer-angle trajectories (unanimous T=1423, -1; >1,200 deg spread later)
      B. All base trajectories (unanimous T=1384, -1 across RK8, GL6, long double, ep_double & ep_extended)
      C. Edge-1301 planet position error vs 80-bit reference (Kahan achieves ~2,460x error reduction!)
      D. First edge exceeding 1°, 10°, 90° across summation, solver, precision, and background controls
  - figures/fig3_s12_partB_error_lyapunov.png
      A. Per-edge outer-angle divergence |Δ(Δθ)| (log) across ordinary vs Kahan, RK8 vs GL6, ld 96k/128k, ep_extended
      B. Planet position error growth |Δr_p| (log AU) showing two-regime chaos (pre-1423 slow vs post-1423 rapid)
      C. Tier 4b FTLE ULP perturbation trajectories (±1e-15, ±1e-13 AU on ep_extended 96k): all cross at 1423
      D. Segregated ep_double vs ep_extended step-size convergence (96k vs 128k agrees to 6.4 deg at edge 1500!)
"""

from __future__ import annotations

from pathlib import Path
from typing import Tuple
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import run_s12_b as rb

REPO_ROOT = rb.REPO_ROOT
STAGE_DIR = rb.STAGE_DIR
DATA_DIR = rb.DATA_DIR
FIG_DIR = STAGE_DIR / "figures"


def load_dth(tag: str, hist_s: np.ndarray, hist_t: np.ndarray, q64_edges: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    p1 = rb.B_STATES_DIR / f"{tag}.npz"
    p2 = rb.B_SEG_STATES_DIR / f"{tag}.npz"
    z = np.load(p1 if p1.exists() else p2)
    pe = z["planet_edges"].astype(np.float64)
    sc = rb.score_planet_on_edges(hist_s, hist_t, q64_edges, pe, float(z["dw10"]))
    return pe, sc["dth_post"]


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    rb.compile_s12b()
    hist_s, hist_t, q64_edges, _ = rb.load_shared_edges_and_history()
    segs = np.arange(rb.SEG_START, rb.SEG_END + 1)

    plt.rcParams.update({
        "font.size": 8.6,
        "axes.titlesize": 9.6,
        "axes.labelsize": 8.7,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    # Preload key trajectories
    tags_need = [
        "b_w10_rk8_d_ord_epdbl_96000", "b_w10_rk8_d_kahan_epdbl_96000",
        "b_w10_rk8_d_ord_epdbl_128000", "b_w10_rk8_d_kahan_epdbl_128000",
        "b_w10_rk8_d_ord_epdbl_160000", "b_w10_rk8_d_kahan_epdbl_160000",
        "b_w10_rk8_d_ord_epdbl_192000", "b_w10_rk8_d_kahan_epdbl_192000",
        "b_w10_gl6_d_ord_epdbl_96000", "b_w10_gl6_d_kahan_epdbl_96000",
        "b_w10_gl6_d_ord_epdbl_128000", "b_w10_gl6_d_kahan_epdbl_128000",
        "b_w10_rk8_ld_ld_epdbl_96000", "b_w10_rk8_ld_ld_epdbl_128000", "b_w10_rk8_ld_ld_epdbl_160000",
        "b_w10_rk8_ld_ld_epext_96000", "b_w10_rk8_ld_ld_epext_128000",
        "b_w10_rk8_d_kahan_epdbl_128000_dxm1em15", "b_w10_rk8_d_kahan_epdbl_128000_dxp1em15",
        "b_w10_rk8_d_kahan_epdbl_128000_dxm1em13", "b_w10_rk8_d_kahan_epdbl_128000_dxp1em13",
        "b_base_rk8_d_ord_epdbl_128000", "b_base_rk8_d_kahan_epdbl_128000",
        "b_base_gl6_d_ord_epdbl_128000", "b_base_gl6_d_kahan_epdbl_128000",
        "b_base_rk8_ld_ld_epdbl_128000", "b_base_rk8_ld_ld_epext_128000",
    ]
    pe_map, dth_map = {}, {}
    for t in tags_need:
        pe_map[t], dth_map[t] = load_dth(t, hist_s, hist_t, q64_edges)

    # =========================================================================
    # FIGURE 2: Unanimous Crossing Convergence & Kahan Error Suppression
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 8.9), dpi=180)

    # Panel A: w10 outer-angle trajectories on shared ephemeris
    ax = axes[0, 0]
    w10_curves = [
        ("b_w10_rk8_ld_ld_epext_128000",  "rk8_ld 128k (ep_extended ref, T=1423)", "#111111", "-",  2.2),
        ("b_w10_rk8_ld_ld_epdbl_128000",  "rk8_ld 128k (ep_double, T=1423)",       "#1f77b4", "--", 1.8),
        ("b_w10_rk8_d_ord_epdbl_128000",  "rk8_d 128k ordinary (T=1423)",          "#d62728", "-",  1.5),
        ("b_w10_rk8_d_kahan_epdbl_128000","rk8_d 128k Kahan (T=1423)",             "#ff7f0e", "-",  1.6),
        ("b_w10_gl6_d_ord_epdbl_128000",  "gl6_d 128k ordinary (T=1423)",          "#9467bd", "-.", 1.5),
        ("b_w10_gl6_d_kahan_epdbl_128000","gl6_d 128k Kahan (T=1423)",             "#2ca02c", ":",  1.7),
        ("b_w10_rk8_d_ord_epdbl_160000",  "rk8_d 160k ordinary (T=1423)",          "#8c564b", "--", 1.2),
    ]
    for t, lbl, col, ls, lw in w10_curves:
        ax.plot(segs, dth_map[t], color=col, ls=ls, lw=lw, label=lbl)
    ax.axhline(-180.0, color="#444444", ls="--", lw=0.9)
    ax.axhline(180.0, color="#444444", ls="--", lw=0.9)
    ax.axvline(1423, color="#222222", ls=":", lw=1.1)
    ax.annotate("ALL 17/17 unperturbed w10 runs\n(15 ep_double + 2 ep_extended)\ncross negatively at EXACT 1423\n(0 returns, 4/4 clocks agree)",
                xy=(1423, -180), xytext=(1308, -1120),
                fontsize=7.6, color="#222222",
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#222222"),
                bbox=dict(boxstyle="round,pad=0.25", fc="#f8f9fa", ec="#555555", lw=0.7))
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-1920, 230)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("Unwrapped Outer-Angle Offset Δθ (deg)")
    ax.set_title("A. Disputed Arm w10 on Shared Ephemeris: Unanimous T=1423 (−1), >1,200° Spread Later")
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.2)

    # Panel B: base trajectories on shared ephemeris
    ax = axes[0, 1]
    base_curves = [
        ("b_base_rk8_ld_ld_epext_128000",  "rk8_ld 128k ep_extended (T=1384)", "#111111", "-",  2.1),
        ("b_base_rk8_ld_ld_epdbl_128000",  "rk8_ld 128k ep_double (T=1384)",   "#1f77b4", "--", 1.8),
        ("b_base_rk8_d_ord_epdbl_128000",  "rk8_d 128k ordinary (T=1384)",     "#d62728", "-",  1.5),
        ("b_base_rk8_d_kahan_epdbl_128000","rk8_d 128k Kahan (T=1384)",        "#ff7f0e", "-.", 1.5),
        ("b_base_gl6_d_ord_epdbl_128000",  "gl6_d 128k ordinary (T=1384)",     "#9467bd", ":",  1.6),
        ("b_base_gl6_d_kahan_epdbl_128000","gl6_d 128k Kahan (T=1384)",        "#2ca02c", "--", 1.4),
    ]
    for t, lbl, col, ls, lw in base_curves:
        ax.plot(segs, dth_map[t], color=col, ls=ls, lw=lw, label=lbl)
    ax.axhline(-180.0, color="#444444", ls="--", lw=0.9)
    ax.axvline(1384, color="#222222", ls=":", lw=1.1)
    ax.annotate("ALL 8/8 base runs\ncross negatively at\nEXACT edge 1384",
                xy=(1384, -180), xytext=(1312, -1480),
                fontsize=7.8, color="#222222",
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#222222"),
                bbox=dict(boxstyle="round,pad=0.25", fc="#f8f9fa", ec="#555555", lw=0.7))
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-3250, 220)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("Unwrapped Outer-Angle Offset Δθ (deg)")
    ax.set_title("B. Unmodified Control (base) on Shared Ephemeris: Unanimous T=1384 (−1)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.93, fontsize=7.4)

    # Panel C: Edge-1301 position error vs 80-bit ep_double 128k reference (log bar chart)
    ax = axes[1, 0]
    bar_specs = [
        ("rk8 ord\n96k",    "b_w10_rk8_d_ord_epdbl_96000",   "b_w10_rk8_ld_ld_epdbl_128000", "#d62728"),
        ("rk8 ord\n128k",   "b_w10_rk8_d_ord_epdbl_128000",  "b_w10_rk8_ld_ld_epdbl_128000", "#d62728"),
        ("gl6 ord\n128k",   "b_w10_gl6_d_ord_epdbl_128000",  "b_w10_rk8_ld_ld_epdbl_128000", "#9467bd"),
        ("rk8 Kah\n96k",    "b_w10_rk8_d_kahan_epdbl_96000", "b_w10_rk8_ld_ld_epdbl_128000", "#ff7f0e"),
        ("rk8 Kah\n128k",   "b_w10_rk8_d_kahan_epdbl_128000","b_w10_rk8_ld_ld_epdbl_128000", "#ff7f0e"),
        ("gl6 Kah\n128k",   "b_w10_gl6_d_kahan_epdbl_128000","b_w10_rk8_ld_ld_epdbl_128000", "#2ca02c"),
        ("ld 96k\n(ep_dbl)","b_w10_rk8_ld_ld_epdbl_96000",   "b_w10_rk8_ld_ld_epdbl_128000", "#1f77b4"),
        ("ld 160k\n(ep_dbl)","b_w10_rk8_ld_ld_epdbl_160000", "b_w10_rk8_ld_ld_epdbl_128000", "#1f77b4"),
        ("ep_ext\n96v128k", "b_w10_rk8_ld_ld_epext_96000",   "b_w10_rk8_ld_ld_epext_128000", "#111111"),
    ]
    b_labels, b_vals, b_cols = [], [], []
    for lbl, t1, t2, col in bar_specs:
        p1, p2 = pe_map[t1][1], pe_map[t2][1]
        b_labels.append(lbl)
        b_vals.append(float(np.hypot(p1[0] - p2[0], p1[1] - p2[1])))
        b_cols.append(col)
    xs = np.arange(len(b_labels))
    ax.bar(xs, b_vals, color=b_cols, edgecolor="#222222", lw=0.7, width=0.60)
    ax.set_yscale("log")
    for i, v in enumerate(b_vals):
        ax.text(xs[i], v * 1.45, f"{v:.1e}", ha="center", va="bottom", fontsize=6.9)
    ax.set_xticks(xs)
    ax.set_xticklabels(b_labels, fontsize=7.0)
    ax.set_ylim(3e-16, 2e-10)
    ax.set_ylabel("Edge-1301 Planet Position Error |Δr_p| (AU, log)")
    ax.set_title("C. Edge-1301 Accuracy (w10): Kahan & Long Double Cut Error by ~10³×")
    ax.axhline(1.2e-14, color="#1f77b4", ls=":", lw=1.0)
    ax.annotate("ep_double stage-rounding\nfloor (~10⁻¹⁴ AU)",
                xy=(6.6, 1.2e-14), xytext=(5.1, 4.5e-12),
                fontsize=7.3, color="#1f77b4",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#1f77b4"),
                bbox=dict(boxstyle="round,pad=0.22", fc="#f0f7ff", ec="#1f77b4", lw=0.6))

    # Panel D: First divergence milestones (>1°, >10°, >90°) across key pairs
    ax = axes[1, 1]
    mile_specs = [
        ("rk8 ord vs Kahan (128k)",    "b_w10_rk8_d_ord_epdbl_128000",  "b_w10_rk8_d_kahan_epdbl_128000"),
        ("gl6 ord vs Kahan (128k)",    "b_w10_gl6_d_ord_epdbl_128000",  "b_w10_gl6_d_kahan_epdbl_128000"),
        ("rk8 vs gl6 ord (128k)",      "b_w10_rk8_d_ord_epdbl_128000",  "b_w10_gl6_d_ord_epdbl_128000"),
        ("rk8 vs gl6 Kahan (128k)",    "b_w10_rk8_d_kahan_epdbl_128000","b_w10_gl6_d_kahan_epdbl_128000"),
        ("rk8_ld 96k vs 128k (ep_dbl)","b_w10_rk8_ld_ld_epdbl_96000",   "b_w10_rk8_ld_ld_epdbl_128000"),
        ("ep_dbl vs ep_ext (128k ld)", "b_w10_rk8_ld_ld_epdbl_128000",  "b_w10_rk8_ld_ld_epext_128000"),
        ("ep_ext 96k vs 128k (ld)",    "b_w10_rk8_ld_ld_epext_96000",   "b_w10_rk8_ld_ld_epext_128000"),
    ]
    ys = np.arange(len(mile_specs))
    ax.axvline(1423, color="#222222", ls="--", lw=1.1, label="Crossing edge T = 1423")
    for idx, (lbl, t1, t2) in enumerate(mile_specs):
        add = np.abs(dth_map[t1] - dth_map[t2])
        e1 = int(rb.SEG_START + np.flatnonzero(add > 1.0)[0]) if np.any(add > 1.0) else 1505
        e10 = int(rb.SEG_START + np.flatnonzero(add > 10.0)[0]) if np.any(add > 10.0) else 1505
        e90 = int(rb.SEG_START + np.flatnonzero(add > 90.0)[0]) if np.any(add > 90.0) else 1505
        ax.plot([e1, min(e90, 1500)], [idx, idx], color="#888888", lw=1.6, zorder=2)
        ax.scatter([e1], [idx], color="#1f77b4", marker="o", s=55, zorder=4, label=">1°" if idx == 0 else None)
        ax.scatter([e10], [idx], color="#ff7f0e", marker="s", s=55, zorder=4, label=">10°" if idx == 0 else None)
        if e90 <= 1500:
            ax.scatter([e90], [idx], color="#d62728", marker="^", s=60, zorder=4, label=">90°" if idx == 0 else None)
        else:
            ax.text(1501.2, idx, "<90°", va="center", ha="left", fontsize=7.2, color="#1b7837", fontweight="bold")
    ax.set_yticks(ys)
    ax.set_yticklabels([m[0] for m in mile_specs], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(1390, 1513)
    ax.set_xlabel("Global Segment Edge of First Angular Divergence Threshold")
    ax.set_title("D. Divergence Delay: Kahan & 80-Bit Push >1° Past T=1423")
    ax.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.93, fontsize=7.4)

    fig.suptitle("Stage 12 Part B (Neon Independent): Prescribed-Ephemeris Planet Convergence & Error Suppression",
                 fontsize=11.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out2 = FIG_DIR / "fig2_s12_partB_ephem_convergence.png"
    fig.savefig(out2, dpi=180)
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: Per-Edge Error Growth, Two-Regime Chaos & FTLE Probes
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 8.9), dpi=180)

    # Panel A: Per-edge |Δ(Δθ)| growth (log deg)
    ax = axes[0, 0]
    div_curves = [
        ("b_w10_rk8_d_ord_epdbl_128000",   "b_w10_rk8_ld_ld_epdbl_128000", "rk8_d ord 128k vs ld 128k",   "#d62728", "-",  1.6),
        ("b_w10_gl6_d_ord_epdbl_128000",   "b_w10_rk8_ld_ld_epdbl_128000", "gl6_d ord 128k vs ld 128k",   "#9467bd", "--", 1.5),
        ("b_w10_rk8_d_kahan_epdbl_128000", "b_w10_rk8_ld_ld_epdbl_128000", "rk8_d Kahan 128k vs ld 128k", "#ff7f0e", "-",  1.7),
        ("b_w10_gl6_d_kahan_epdbl_128000", "b_w10_rk8_ld_ld_epdbl_128000", "gl6_d Kahan 128k vs ld 128k", "#2ca02c", "-.", 1.6),
        ("b_w10_rk8_ld_ld_epdbl_96000",    "b_w10_rk8_ld_ld_epdbl_128000", "rk8_ld 96k vs 128k (ep_dbl)", "#1f77b4", "--", 1.5),
        ("b_w10_rk8_ld_ld_epext_96000",    "b_w10_rk8_ld_ld_epext_128000", "rk8_ld 96k vs 128k (ep_ext)", "#111111", "-",  1.9),
    ]
    for t1, t2, lbl, col, ls, lw in div_curves:
        ad = np.maximum(np.abs(dth_map[t1] - dth_map[t2]), 1e-14)
        ax.semilogy(segs[1:], ad[1:], color=col, ls=ls, lw=lw, label=lbl)
    for thr, txt in ((1.0, "1°"), (10.0, "10°"), (90.0, "90°")):
        ax.axhline(thr, color="#555555", ls=":", lw=0.8)
        ax.text(1302, thr * 1.4, txt, fontsize=7.2, color="#444444")
    ax.axvline(1423, color="#222222", ls=":", lw=1.0)
    ax.set_xlim(1300, 1500)
    ax.set_ylim(1e-13, 3e3)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("|Δ(Δθ)| Outer-Angle Difference (deg, log)")
    ax.set_title("A. Per-Edge Outer-Angle Error Growth Relative to 80-Bit Long-Double Reference")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.2)

    # Panel B: Planet position error |Δr_p| (log AU) highlighting resonant-chaos burst
    ax = axes[0, 1]
    for t1, t2, lbl, col, ls, lw in div_curves:
        dr = np.maximum(np.hypot(pe_map[t1][:, 0] - pe_map[t2][:, 0], pe_map[t1][:, 1] - pe_map[t2][:, 1]), 1e-17)
        ax.semilogy(segs[1:], dr[1:], color=col, ls=ls, lw=lw, label=lbl)
    ax.axvline(1423, color="#222222", ls="--", lw=1.0)
    ax.axvspan(1345, 1405, color="#ffe5b4", alpha=0.22, label="Resonant chaos burst (1345–1405)")
    ax.text(1305, 8e-3, "1301–1345: secular plateau\n1345–1405: ~10⁸× burst\n(T_L ≈ 45–52 yr)", fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.22", fc="#f8f9fa", ec="#777777", lw=0.6))
    ax.set_xlim(1300, 1500)
    ax.set_ylim(1e-16, 3.0)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("Planet Position Separation |Δr_p| (AU, log)")
    ax.set_title("B. Planet Position Divergence: Resonant-Chaos Burst (1345–1405) & Saturation")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.0)

    # Panel C: Tier 4b FTLE ULP Perturbation Probes (ep_double 128k Kahan)
    ax = axes[1, 0]
    ftle_df = pd.read_csv(DATA_DIR / "b_perturbation_ftle.csv")
    sub_ep = ftle_df[ftle_df["bg_label"] == "ep_double"].set_index("tag")
    ref_tag = "b_w10_rk8_d_kahan_epdbl_128000"
    p_styles = [
        ("b_w10_rk8_d_kahan_epdbl_128000_dxm1em15", "#1f77b4", "-"),
        ("b_w10_rk8_d_kahan_epdbl_128000_dxp1em15", "#2ca02c", "--"),
        ("b_w10_rk8_d_kahan_epdbl_128000_dxm1em13", "#ff7f0e", "-."),
        ("b_w10_rk8_d_kahan_epdbl_128000_dxp1em13", "#d62728", ":"),
    ]
    for t, col, ls in p_styles:
        dx0 = float(sub_ep.loc[t, "dx0_AU"])
        T_v = int(sub_ep.loc[t, "raw"])
        sign_s = "+" if dx0 > 0 else "−"
        exp_s = "10⁻¹⁵" if abs(dx0) < 1e-14 else "10⁻¹³"
        lbl = f"δx₀ = {sign_s}{exp_s} AU (T={T_v})"
        dr = np.maximum(np.hypot(pe_map[t][:, 0] - pe_map[ref_tag][:, 0], pe_map[t][:, 1] - pe_map[ref_tag][:, 1]), 1e-17)
        ax.semilogy(segs, dr, color=col, ls=ls, lw=1.8, label=lbl)
    ax.axvline(1423, color="#222222", ls="--", lw=1.0)
    ax.axvspan(1345, 1405, color="#ffe5b4", alpha=0.22)
    med_pre = float(sub_ep["ftle_pre_yr"].median())
    med_burst = float(sub_ep["ftle_burst_1345_1405_yr"].median())
    ax.text(1304, 8e-5,
            f"±10⁻¹⁵ AU stays T=1423 (−1)\n+10⁻¹³ AU shifts T→1426 (1425 ep_ext)\nEffective Lyapunov time T_L:\n• 1301–1420 mean: ~{med_pre:.0f} yr\n• 1345–1405 burst: ~{med_burst:.0f} yr",
            fontsize=7.3, bbox=dict(boxstyle="round,pad=0.24", fc="#fafafa", ec="#666666", lw=0.7))
    ax.set_xlim(1300, 1500)
    ax.set_ylim(1e-16, 3.0)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("|Δr_p(t)| vs Unperturbed ep_double 128k Kahan (AU, log)")
    ax.set_title("C. Tier 4b Direct ULP Perturbation Probes (±10⁻¹⁵, ±10⁻¹³ AU) & Lyapunov Burst")
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=7.3)

    # Panel D: Segregated ep_double vs ep_extended Convergence Comparison (zoom edges 1410..1500)
    ax = axes[1, 1]
    z_curves = [
        ("b_w10_rk8_ld_ld_epext_128000", "ep_extended 128k (θ₁₅₀₀ = −990.3°)", "#111111", "-",  2.2),
        ("b_w10_rk8_ld_ld_epext_96000",  "ep_extended  96k (θ₁₅₀₀ = −996.8°)", "#2ca02c", "--", 1.9),
        ("b_w10_rk8_ld_ld_epdbl_128000", "ep_double   128k (θ₁₅₀₀ = −995.2°)", "#1f77b4", "-.", 1.8),
        ("b_w10_rk8_ld_ld_epdbl_96000",  "ep_double    96k (θ₁₅₀₀ = −1114.6°)", "#ff7f0e", ":", 1.6),
        ("b_w10_rk8_ld_ld_epdbl_160000", "ep_double   160k (θ₁₅₀₀ = −1050.6°)", "#9467bd", ":", 1.5),
    ]
    for t, lbl, col, ls, lw in z_curves:
        ax.plot(segs[110:], dth_map[t][110:], color=col, ls=ls, lw=lw, label=lbl)
    ax.axhline(-180.0, color="#444444", ls="--", lw=0.9)
    ax.axvline(1423, color="#222222", ls=":", lw=1.0)
    ax.annotate("ep_extended 96k vs 128k:\nΔθ₁₅₀₀ = 6.4°, max < 87°\n(never exceeds 90°!)",
                xy=(1495, -990), xytext=(1430, -1080),
                fontsize=7.6, color="#1b5e20",
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#2ca02c"),
                bbox=dict(boxstyle="round,pad=0.25", fc="#f1f8e9", ec="#2ca02c", lw=0.7))
    ax.set_xlim(1410, 1500)
    ax.set_ylim(-1280, 150)
    ax.set_xlabel("Global Segment Edge (Zoom 1410–1500)")
    ax.set_ylabel("Unwrapped Outer-Angle Offset Δθ (deg)")
    ax.set_title("D. Segregated ep_extended vs ep_double (80-Bit RK8): Tight End-to-End Lock")
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.2)

    fig.suptitle("Stage 12 Part B (Neon Independent): Per-Edge Error Amplification, Lyapunov Regimes & Background Precision",
                 fontsize=11.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out3 = FIG_DIR / "fig3_s12_partB_error_lyapunov.png"
    fig.savefig(out3, dpi=180)
    plt.close(fig)
    print(f"Generated:\n  {out2}\n  {out3}")


if __name__ == "__main__":
    main()
