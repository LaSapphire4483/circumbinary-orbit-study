#!/usr/bin/env python3
"""
Round 05 Stage 21 (Neon Independent) — Publication-Grade Figures (4 PNGs).
Reads solely from round-05/stage-21/neon/data/*.csv and writes to round-05/stage-21/neon/figures/.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S21_NEON = Path(__file__).resolve().parents[1]
DATA_DIR = S21_NEON / "data"
FIG_DIR = S21_NEON / "figures"

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 160,
    "savefig.dpi": 180,
    "axes.grid": True,
    "grid.alpha": 0.28,
})


def make_fig1_a1_audit() -> None:
    df = pd.read_csv(DATA_DIR / "a1_twopath_sign_reversal_summary.csv")
    sub = df[(df["impl"] == "Neon") & (df["window_group"] == "primary4")].copy()
    centers = ["C128 · C", "C128 · N", "N96 · C", "N96 · N"]
    wins = ["1730", "1740", "late", "full"]

    mat_flip = np.zeros((4, 4), dtype=int)
    mat_min_c = np.zeros((4, 4), dtype=float)
    labels = [["" for _ in range(4)] for _ in range(4)]
    for _, r in sub.iterrows():
        ci = int(r["center"])
        wi = wins.index(str(r["window"]))
        mat_flip[ci, wi] = 1 if bool(r["both_flip_across_paths"]) else 0
        cmin = min(float(r["proj_cancel_r0_pct"]), float(r["proj_cancel_r1_pct"]))
        mat_min_c[ci, wi] = cmin
        s0, s1 = str(r["sign_E_r0"]), str(r["sign_E_r1"])
        labels[ci][wi] = f"{'FLIP' if mat_flip[ci, wi] else 'SAME'}\nE: {s0}→{s1}\nmin {cmin:.2f}%"

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0), constrained_layout=True)

    # Panel A: Sign reversal 4x4 grid
    ax = axes[0]
    cmap = matplotlib.colors.ListedColormap(["#f4d06f", "#4a90d9"])
    ax.imshow(mat_flip, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(4), wins)
    ax.set_yticks(range(4), centers)
    ax.set_title("(a) Cross-Path Sign Reversal (128k, Neon & Codex Identical)\nExactly 10/16 Flip Both E & P; 6/16 Keep Same Sign")
    ax.set_xlabel("Window")
    ax.grid(False)
    for i in range(4):
        for j in range(4):
            ax.text(j, i, labels[i][j], ha="center", va="center", fontsize=8.5,
                    color="white" if mat_flip[i, j] == 1 else "#222222", fontweight="bold")

    # Panel B: Projected cancellation vs Vector cancellation vs rho on 128k primary4
    ax = axes[1]
    all_df = pd.read_csv(DATA_DIR / "a1_twopath_rescore_all.csv")
    p4 = all_df[(all_df["impl"] == "Neon") & (all_df["n"] == 128000) & (all_df["window_group"] == "primary4")].copy()
    p4["one_minus_Cproj_pct"] = 100.0 - p4["proj_cancel_pct"]
    p4["one_minus_Cvec_pct"] = 100.0 - 0.5 * (p4["vec_cancel_A_pct"] + p4["vec_cancel_B_pct"])

    for seed, color, marker in (("C128", "#1f77b4", "o"), ("N96", "#d62728", "s")):
        sp = p4[p4["seed"] == seed]
        ax.scatter(sp["one_minus_Cvec_pct"], sp["one_minus_Cproj_pct"], c=color, marker=marker, s=55, alpha=0.85, label=f"{seed} (r=0,1)")

    ax.axhline(0.1, color="#555555", ls="--", lw=1.2, label="99.9% projected cancellation (0.1% remaining)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(2.5e-3, 18.0)
    ax.set_xlabel("Channel Vector Remaining 100% − C_vec (%) [log]")
    ax.set_ylabel("Projected Δq Remaining 100% − C_proj (%) [log]")
    ax.set_title("(b) Projected vs Vector Cancellation (128k)\nC128·C 1740 r=1: C_proj = 94.45% vs C_vec = 99.98%")

    # Annotate the two <99.9% counterexamples with clean spacing
    for _, r in p4[p4["proj_cancel_pct"] < 99.9].iterrows():
        lbl = f"{r['seed']}·{r['source']} 1740 r=1\nC_proj={r['proj_cancel_pct']:.2f}%"
        xy_off = (-115, 2) if r["source"] == "C" else (-115, -24)
        ax.annotate(lbl, (r["one_minus_Cvec_pct"], r["one_minus_Cproj_pct"]),
                    xytext=xy_off, textcoords="offset points", fontsize=8,
                    arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9),
                    bbox=dict(boxstyle="round,pad=0.22", fc="#fff8e7", ec="#cc8800", lw=0.8))
    ax.legend(loc="lower left")

    fig.savefig(FIG_DIR / "fig1_s21_a1_twopath_audit.png")
    plt.close(fig)


def make_fig2_b1_strength_curvature() -> None:
    mdf = pd.read_csv(DATA_DIR / "b_metrics_all.csv")
    cv = pd.read_csv(DATA_DIR / "b1_curvature_decomp.csv")
    er = pd.read_csv(DATA_DIR / "b1_endpoint_residuals.csv")

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.2), constrained_layout=True)

    # (a) q(lambda) on 7-point grid for 1740 & late
    ax = axes[0, 0]
    styles = [
        ("j1_ref", "1740", "C128·N (1740)", "#1f77b4", "-", "o"),
        ("j1_ref", "late", "C128·N (late)", "#6baed6", "--", "^"),
        ("j3_ref", "1740", "N96·N (1740)", "#d62728", "-", "s"),
        ("j3_ref", "late", "N96·N (late)", "#fb6a4a", "--", "D"),
    ]
    for sid, w, lbl, col, ls, mk in styles:
        sub = mdf[(mdf["id"] == sid) & (mdf["window"] == w) & (mdf["n"] == 128000) & (mdf["arm"].str.startswith("r"))].sort_values("lam")
        ax.plot(sub["lam"], sub["q"], color=col, ls=ls, marker=mk, ms=5.5, lw=1.8, label=lbl)
    ax.axhline(0.0, color="black", lw=0.8, alpha=0.5)
    ax.set_xlabel("Removal strength λ")
    ax.set_ylabel("Log-length ratio q = ln(a₁/b₁)")
    ax.set_title("(a) 7-Point Strength Curve q(λ) (128k): Non-Monotonic on Both Histories\nC128 dips to −0.031 at λ=1/32 & peaks at 1/8; N96 dips from 1/4→1/2")
    ax.legend(loc="center right")

    # (b) rho(lambda) with rho = 0.02 threshold
    ax = axes[0, 1]
    for sid, w, lbl, col, ls, mk in styles:
        sub = mdf[(mdf["id"] == sid) & (mdf["window"] == w) & (mdf["n"] == 128000) & (mdf["arm"].str.startswith("r"))].sort_values("lam")
        ax.plot(sub["lam"], sub["rho"], color=col, ls=ls, marker=mk, ms=5.5, lw=1.8, label=lbl)
    ax.axhline(0.02, color="#222222", ls=":", lw=1.5, label="Near-cancellation threshold ρ = 0.02")
    ax.set_xlabel("Removal strength λ")
    ax.set_ylabel("Response residual ρ = ||A+B|| / (||A||+||B||)")
    ax.set_title("(b) Response Residual ρ(λ): C128 Breaks ρ ≤ 0.02 on [1/8, 1/4]\nN96 crosses ρ = 0.02 already on [0, 1/32]; C128 crosses twice")
    ax.set_ylim(0.0, 0.148)
    ax.annotate("C128 ρ=0.0353 > 0.02\nat λ=1/8 (r04)", (0.125, 0.0353), xytext=(0.22, 0.055),
                fontsize=8.2, arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.0),
                bbox=dict(boxstyle="round,pad=0.2", fc="#eef6fc", ec="#1f77b4", lw=0.8))
    ax.legend(loc="upper left")

    # (c) Curvature decomposition: C(q) = dC_len + dC_log (normalized share + raw values)
    ax = axes[1, 0]
    csub = cv[(cv["id"].isin(["j0_ref", "j1_ref", "j2_ref", "j3_ref"])) & (cv["window"].isin(["1740", "late"]))].copy()
    csub["lbl"] = csub["history"] + "·" + csub["provider"] + "\n" + csub["window"]
    x = np.arange(len(csub))
    w_bar = 0.36
    len_pct = 100.0 * csub["dC_len"] / csub["C_q"]
    log_pct = 100.0 * csub["dC_log"] / csub["C_q"]
    ax.bar(x - w_bar / 2, len_pct, w_bar, color="#2b8cbe", label="Actual-length curvature share ΔC_len / C(q)")
    ax.bar(x + w_bar / 2, log_pct, w_bar, color="#e34a33", label="Log-transform curvature share ΔC_log / C(q)")
    ax.axhline(70.0, color="#444444", ls="--", lw=1.0, label="Preregistered 70% threshold")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(x, csub["lbl"], fontsize=8)
    ax.set_ylabel("Percentage share of C(q) (%)")
    ax.set_title("(c) Curvature Source Decomposition C(q) = ΔC_len + ΔC_log\nLength curvature: 82.6–108.4% on late, 56.7–68.8% on 1740")
    ax.legend(loc="upper left", fontsize=8)

    # (d) Endpoint-line residuals R_lin(lambda) at all 5 interior lambdas
    ax = axes[1, 1]
    for sid, w, lbl, col, ls, mk in styles:
        sub = er[(er["id"] == sid) & (er["window"] == w)].sort_values("lam")
        ax.plot(sub["lam"], sub["resid_q_128k"], color=col, ls=ls, marker=mk, ms=5.5, lw=1.8, label=lbl)
    ax.axhline(0.0, color="black", lw=0.9)
    ax.set_xlabel("Interior removal strength λ")
    ax.set_ylabel("Endpoint-line residual R_lin(λ) = q(λ) − [(1−λ)q(0) + λq(1)]")
    ax.set_title("(d) Endpoint-Line Residuals R_lin(λ) Across All 5 Interior λ\nPeak positive residual at λ=1/4 (N96) & negative dip at λ=1/32 (C128)")
    ax.legend(loc="upper right")

    fig.savefig(FIG_DIR / "fig2_s21_b1_strength_curvature.png")
    plt.close(fig)


def make_fig3_b1_timing() -> None:
    edges = pd.read_csv(DATA_DIR / "b_edges_all.csv")
    ti = pd.read_csv(DATA_DIR / "b1_timing_interaction.csv")

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.6), constrained_layout=True)

    arms_style = [
        ("r00", "retained (r00)", "#444444", ":", "o"),
        ("early", "early [g(s)−g(s−10)]", "#d62728", "-", "s"),
        ("late", "late [g(s−10)]", "#2ca02c", "--", "^"),
        ("r32", "full (r32)", "#1f77b4", "-", "D"),
    ]

    # Top row: q(t) boundary evolution on epochs 1721..1740 (zoomed past initial t=1720)
    for col_i, (sid, title_tag) in enumerate((("j1_ref", "C128 · N (j1_ref)"), ("j3_ref", "N96 · N (j3_ref)"))):
        ax = axes[0, col_i]
        for arm, lbl, col, ls, mk in arms_style:
            sub = edges[(edges["id"] == sid) & (edges["n"] == 128000) & (edges["arm"] == arm) & (edges["epoch"] >= 1721)].sort_values("epoch")
            ax.plot(sub["epoch"], sub["q"], color=col, ls=ls, marker=mk, ms=4.5, lw=1.8, label=lbl)
        ax.axvline(1730.5, color="#888888", ls="-.", lw=1.1, label="Switch midpoint 1730.5")
        ax.axhline(0.0, color="black", lw=0.7, alpha=0.5)
        ax.set_xlabel("Segment boundary (1721–1740)")
        ax.set_ylabel("q = ln(a₁/b₁)")
        ax.set_title(f"({'a' if col_i==0 else 'b'}) {title_tag}: Post-Ramp q(t) Under Timing Arms\nearly==full & late==retained over 1720–1730 (≤6.9e-11)")
        ax.legend(loc="best", fontsize=8)

    # Bottom-left: rho(t) on N96·N (1721..1740)
    ax = axes[1, 0]
    for arm, lbl, col, ls, mk in arms_style:
        sub = edges[(edges["id"] == "j3_ref") & (edges["n"] == 128000) & (edges["arm"] == arm) & (edges["epoch"] >= 1721)].sort_values("epoch")
        ax.plot(sub["epoch"], sub["rho"], color=col, ls=ls, marker=mk, ms=4.5, lw=1.8, label=lbl)
    ax.axhline(0.02, color="#222222", ls=":", lw=1.4, label="ρ = 0.02 threshold")
    ax.axvline(1730.5, color="#888888", ls="-.", lw=1.1)
    ax.set_yscale("log")
    ax.set_xlabel("Segment boundary (1721–1740)")
    ax.set_ylabel("Response residual ρ [log]")
    ax.set_title("(c) N96 · N: ρ(t) Across Timing Arms (1721–1740)\nlate stays ≤ 0.011; early surges to ρ = 0.682 at 1740")
    ax.legend(loc="lower left", fontsize=8)

    # Bottom-right: Simple effects & interaction I(q) bar chart
    ax = axes[1, 1]
    tsub = ti[(ti["metric"] == "q") & (ti["window"].isin(["1740", "late"]))].copy()
    tsub["lbl"] = tsub["history"] + "·N\n" + tsub["window"]
    x = np.arange(len(tsub))
    wb = 0.2
    ax.bar(x - 1.5 * wb, tsub["E_early"], wb, color="#d62728", label="E_early = early − ret")
    ax.bar(x - 0.5 * wb, tsub["E_late"], wb, color="#2ca02c", label="E_late = late − ret")
    ax.bar(x + 0.5 * wb, tsub["E_full"], wb, color="#1f77b4", label="E_full = full − ret")
    ax.bar(x + 1.5 * wb, tsub["interaction_I"], wb, color="#9467bd", label="Interaction I = full−early−late+ret")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(x, tsub["lbl"])
    ax.set_ylabel("Δq and Interaction I(q)")
    ax.set_title("(d) Timing Simple Effects & Interaction I(q) (128k)\nN96 1740: E_early=−0.390 → I=+0.647 (+); late: I=−0.047 (−)")
    ax.legend(loc="upper left", fontsize=8)

    fig.savefig(FIG_DIR / "fig3_s21_b1_timing_interaction.png")
    plt.close(fig)


def make_fig4_b2_phase() -> None:
    b2 = pd.read_csv(DATA_DIR / "b2_phase_shifts_and_curvature.csv")
    p2 = pd.read_csv(DATA_DIR / "b2_matched_phi10_pairs.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.8, 5.2), constrained_layout=True)
    order = ["ref", "mS-", "mS+", "mL-", "w-", "mL+", "w+"]
    x = np.arange(len(order))

    # (a) Small vs Large phase shifts on C128·N and N96·N (rho at lambda=0, 1 at 1740)
    ax = axes[0]
    w_bar = 0.21
    s1 = b2[(b2["center"] == 1) & (b2["window"] == "1740")].set_index("phase").loc[order]
    s3 = b2[(b2["center"] == 3) & (b2["window"] == "1740")].set_index("phase").loc[order]
    ax.bar(x - 1.5 * w_bar, s1["rho0"].fillna(0), w_bar, color="#6baed6", label="C128·N ρ(0)")
    ax.bar(x - 0.5 * w_bar, s1["rho1"].fillna(0), w_bar, color="#08519c", label="C128·N ρ(1)")
    ax.bar(x + 0.5 * w_bar, s3["rho0"].fillna(0), w_bar, color="#fc9272", label="N96·N ρ(0)")
    ax.bar(x + 1.5 * w_bar, s3["rho1"].fillna(0), w_bar, color="#cb181d", label="N96·N ρ(1)")
    ax.axhline(0.02, color="#222222", ls=":", lw=1.3, label="ρ = 0.02")
    ax.set_xticks(x, order)
    ax.set_ylabel("Response residual ρ (1740, 128k)")
    ax.set_title("(a) Phase Sensitivity of ρ(0) & ρ(1) at 1740\nC128 breaks ρ≤0.02 at ±0.01°; j1_w− hits guard/chaos")
    ax.annotate("j1_w−:\nr00 guard (e>0.44)\nr16/32 chaotic\n(unqualified)", (4 - 0.5 * w_bar, 0.99), xytext=(0.4, 0.48),
                fontsize=7.6, arrowprops=dict(arrowstyle="->", color="#08519c", lw=1.0, connectionstyle="arc3,rad=-0.18"),
                bbox=dict(boxstyle="round,pad=0.25", fc="#fff2f2", ec="#cb181d", lw=0.8))
    ax.legend(loc="upper left", fontsize=7.5)

    # (b) Matched dphi10 = +-90 deg pairs (mL vs w) at 1740 & late
    ax = axes[1]
    psub = p2[p2["window"].isin(["1740", "late"])].copy()
    psub["lbl"] = psub["history"] + "\nΔφ=" + psub["dphi10_deg"].astype(str) + "°\n" + psub["window"]
    xp = np.arange(len(psub))
    wb = 0.34
    ax.bar(xp - wb / 2, psub["dq_mL"].fillna(0), wb, color="#1f77b4", label="ΔM = ±9° (mL)")
    ax.bar(xp + wb / 2, psub["dq_w"].fillna(0), wb, color="#ff7f0e", label="Δϖ = ±45° (w)")
    for idx_r, (_, r) in enumerate(psub.iterrows()):
        if not np.isfinite(r["dq_w"]):
            ax.text(idx_r + wb / 2, 0.08, "guard\nstop", ha="center", va="bottom", fontsize=7.5, color="#cc0000", fontweight="bold")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(xp, psub["lbl"], fontsize=7.5)
    ax.set_ylabel("Net shift Δq = q(1) − q(0) (128k)")
    ax.set_title("(b) Matched Δφ₁₀ = ±90° Pairs: ΔM vs Δϖ\nNon-equivalent across every pair (φ₁₀ insufficient)")
    ax.legend(loc="upper right", fontsize=8)

    # (c) Primary transported (A, B) vs Fixed-v0 direction control (A', B')
    ax = axes[2]
    b1740 = b2[(b2["window"] == "1740") & (b2["dq"].notna())].copy()
    offsets = {
        ("C128", "mS+"): (-52, -14),
        ("C128", "mL-"): (-46, -16),
        ("C128", "mL+"): (-58, 12),
        ("C128", "w+"): (-52, -4),
        ("N96", "mL-"): (10, -14),
        ("N96", "mL+"): (12, -2),
        ("N96", "w-"): (10, -12),
        ("N96", "w+"): (10, 6),
    }
    for hist, col, mk in (("C128", "#1f77b4", "o"), ("N96", "#d62728", "s")):
        sh = b1740[b1740["history"] == hist]
        ax.scatter(sh["dq"], sh["ctrl_dq"], c=col, marker=mk, s=55, alpha=0.9, label=f"{hist}·N (1740)")
        for _, r in sh.iterrows():
            key = (hist, str(r["phase"]))
            if key in offsets:
                ax.annotate(f"{hist[0]}:{r['phase']}", (r["dq"], r["ctrl_dq"]),
                            xytext=offsets[key], textcoords="offset points", fontsize=7.6,
                            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6))
    ax.set_xlim(-0.55, 1.85)
    ax.set_ylim(-0.55, 1.55)
    ax.plot([-0.55, 1.55], [-0.55, 1.55], ls="--", color="#666666", lw=1.0, label="y = x (exact invariance)")
    ax.axhline(0.0, color="black", lw=0.7, alpha=0.5)
    ax.axvline(0.0, color="black", lw=0.7, alpha=0.5)
    ax.set_xlabel("Primary transported basis Δq")
    ax.set_ylabel("Fixed-v₀ direction control Δq'")
    ax.set_title("(c) Direction Control: Primary Δq vs Fixed-v₀ Δq'\nExact at ±0.01°; sign flips on large shifts")
    ax.legend(loc="upper left", fontsize=8)

    fig.savefig(FIG_DIR / "fig4_s21_b2_phase_sensitivity.png")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1_a1_audit()
    make_fig2_b1_strength_curvature()
    make_fig3_b1_timing()
    make_fig4_b2_phase()
    print("[OK] Generated 4 Stage 21 figures under round-05/stage-21/neon/figures/.")


if __name__ == "__main__":
    main()
