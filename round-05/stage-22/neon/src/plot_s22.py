#!/usr/bin/env python3
"""
Round 05 Stage 22 (Neon Independent) — Publication-Grade Figures (fig1..fig4).
All figures saved under round-05/stage-22/neon/figures/ at 300 DPI.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[4]
S22_NEON = REPO / "round-05" / "stage-22" / "neon"
DATA_DIR = S22_NEON / "data"
FIG_DIR = S22_NEON / "figures"

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "savefig.dpi": 300,
})

COLORS = {"T": "#1f77b4", "W": "#d62728", "J": "#2ca02c", "F": "#9467bd"}
MARKERS = {"T": "o", "W": "s", "J": "^", "F": "D"}
LS = {"T": "-", "W": "-", "J": "--", "F": "--"}


def make_fig1() -> None:
    df_a2 = pd.read_csv(DATA_DIR / "a2_j3ms_minus_contrasts.csv")
    df_cr = pd.read_csv(DATA_DIR / "a1_2pct_crossings.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

    # Panel (a): j3_mS- late 4-direction rho across r00, r16, r32 (Neon solid, Codex hollow)
    ax = axes[0]
    x_pos = np.array([0.0, 0.5, 1.0])
    sub_n = df_a2[(df_a2["team"] == "Neon") & (df_a2["window"] == "late")].set_index("direction")
    sub_c = df_a2[(df_a2["team"] == "Codex") & (df_a2["window"] == "late")].set_index("direction")
    for d in ("T", "J", "W", "F"):
        yn = [sub_n.loc[d, "rho_r00_pct"], sub_n.loc[d, "rho_r16_pct"], sub_n.loc[d, "rho_r32_pct"]]
        yc = [sub_c.loc[d, "rho_r00_pct"], sub_c.loc[d, "rho_r16_pct"], sub_c.loc[d, "rho_r32_pct"]]
        lbl = {"T": "T=(t,α) carried", "J": "J=(u,α) tangent-only", "W": "W=(t,β) weight-only", "F": "F=(u,β) fixed v₀"}[d]
        ax.plot(x_pos, yn, color=COLORS[d], linestyle=LS[d], marker=MARKERS[d], ms=6.5, lw=2.0, label=f"{lbl} (Neon)")
        ax.plot(x_pos, yc, color=COLORS[d], linestyle="none", marker=MARKERS[d], ms=9.5, mfc="none", mew=1.2)
    ax.axhline(2.0, color="k", ls=":", lw=1.3, label="2% threshold")
    ax.set_xticks([0.0, 0.5, 1.0])
    ax.set_xticklabels(["r00 (λ=0)", "r16 (λ=0.5)", "r32 (λ=1)"])
    ax.set_ylabel("Residual ρ (%) — late window (1735, 1740]")
    ax.set_ylim(-0.6, 17.8)
    ax.set_title("(a) Part A2: N96·N ΔM=−0.01° reversal (Neon filled, Codex open)")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94)
    ax.annotate("Weight +29.03% shifts q by −0.2549\n(Δq > 0 fixed; Δρ & ΔG both reverse)",
                xy=(0.5, 6.2), xytext=(0.44, 6.2), fontsize=8.1,
                bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e1", ec="#b08900", lw=0.8))

    # Panel (b): 2% crossings inventory on Neon (exact match with Codex)
    ax = axes[1]
    sub_cr = df_cr[(df_cr["team"] == "Neon") & (df_cr["window"] == "late") & (df_cr["crossed_2pct"] == 1)].copy()
    sub_cr["label"] = sub_cr["id"] + " · " + sub_cr["arm"]
    y_idx = np.arange(len(sub_cr))
    bar_h = 0.35
    ax.barh(y_idx + bar_h / 2, 100.0 * sub_cr["rho_T_128"], height=bar_h, color=COLORS["T"], label="Transported T")
    ax.barh(y_idx - bar_h / 2, 100.0 * sub_cr["rho_F_128"], height=bar_h, color=COLORS["F"], label="Fixed original F")
    ax.axvline(2.0, color="k", ls=":", lw=1.3, label="2% threshold")
    ax.set_xscale("log")
    ax.set_xlim(0.3, 620.0)
    ax.set_ylim(-0.65, len(sub_cr) + 0.15)
    ax.set_yticks(y_idx)
    ax.set_yticklabels(sub_cr["label"])
    ax.set_xlabel("Residual ρ (%, log scale) — late window")
    ax.set_title("(b) Part A1: All 5/33 eligible nonzero 2% crossings (4/33 at 1740)")
    for i, (_, r) in enumerate(sub_cr.iterrows()):
        tag = f" {r['transition']} (late only)" if r["id"] == "j1_mL+" else f" {r['transition']} (1740 & late)"
        xmax = max(100.0 * r["rho_T_128"], 100.0 * r["rho_F_128"])
        ax.text(xmax * 1.12, i, tag, va="center", fontsize=7.8)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_s22_a_j3ms_and_crossings.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    df_con = pd.read_csv(DATA_DIR / "b_contrasts_4dir.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.6), sharex=True)

    for row_i, (hist, prefix) in enumerate([("C128", "j1"), ("N96", "j3")]):
        sub = df_con[(df_con["history"] == hist) & (df_con["window"] == "late")].sort_values("tick")
        for col_i, (metric, ylabel, title_m) in enumerate([
            ("drho_128", "Δρ = ρ(r32) − ρ(r00)", "Cancellation change Δρ (late)"),
            ("normG_128", "(G₁ − G₀) / (G₁ + G₀)", "Normalized gain contrast (late)"),
        ]):
            ax = axes[row_i, col_i]
            for d in ("T", "J", "W", "F"):
                sd = sub[sub["direction"] == d].sort_values("tick")
                ax.plot(sd["dM_deg"], sd[metric], color=COLORS[d], ls=LS[d], marker=MARKERS[d], ms=5.5, lw=1.8, label=d)
            ax.axhline(0.0, color="k", ls="--", lw=1.0)
            ax.axvline(0.0, color="#888888", ls=":", lw=0.9)
            # Highlight held-out region ticks (-3..-1, +1..+3)
            ax.axvspan(-0.00875, -0.00125, color="#e8f4f8", alpha=0.45, zorder=0)
            ax.axvspan(0.00125, 0.00875, color="#e8f4f8", alpha=0.45, zorder=0)
            ax.set_title(f"{hist}·N — {title_m}")
            ax.set_ylabel(ylabel)
            if row_i == 1:
                ax.set_xlabel("Mean anomaly shift ΔM (deg)  [shaded = 6 held-out phases]")
            if row_i == 0 and col_i == 0:
                ax.legend(loc="upper left", ncol=2, frameon=True, title="Direction (4 direct cols)")
                ax.annotate("j1_p3: +0.84% wt\nflips Δρ (−→+)", xy=(0.0075, 0.0082), xytext=(0.0018, 0.025),
                            arrowprops=dict(arrowstyle="->", lw=1.0, color="#d62728"), fontsize=8.0, color="#a00000")
            if row_i == 0 and col_i == 1:
                ax.annotate("j1_p4: +1.13% wt\nflips normG (−→+)", xy=(0.01, 0.093), xytext=(0.0012, 0.35),
                            arrowprops=dict(arrowstyle="->", lw=1.0, color="#d62728"), fontsize=8.0, color="#a00000")
            if row_i == 1 and col_i == 0:
                ax.annotate("j3_m3, m4:\nW & F reverse Δρ", xy=(-0.0075, -0.053), xytext=(-0.0040, -0.096),
                            arrowprops=dict(arrowstyle="->", lw=1.0, color="#d62728"), fontsize=8.0, color="#a00000")
            if row_i == 1 and col_i == 1:
                ax.annotate("j3_m2: W=+0.003,\nF=+0.010 (near root)", xy=(-0.005, 0.010), xytext=(-0.0032, -0.45),
                            arrowprops=dict(arrowstyle="->", lw=1.0, color="#555555"), fontsize=8.0)

    fig.suptitle("Stage 22 Part B: Four Independently Propagated Columns (T, W, J, F) Across ΔM = i/400°", y=0.995, fontsize=11.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_s22_b_4dir_factorial.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3() -> None:
    df_cur = pd.read_csv(DATA_DIR / "b1_weight_curves_grid.csv")
    df_b1 = pd.read_csv(DATA_DIR / "b1_weight_roots.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.4))

    # Panel (a): N96 j3_m4 (late, tangent t) weight sweep curves rho0, rho1 and normG vs s
    ax = axes[0]
    csub = df_cur[(df_cur["id"] == "j3_m4") & (df_cur["window"] == "late") & (df_cur["tangent"] == "t")]
    ax.plot(csub["s"], 100.0 * csub["rho0"], color="#1f77b4", lw=2.0, label="ρ₀(s) retained [%]")
    ax.plot(csub["s"], 100.0 * csub["rho1"], color="#ff7f0e", lw=2.0, label="ρ₁(s) removed [%]")
    ax.axhspan(0.0, 2.0, color="#2ca02c", alpha=0.12, label="ρ ≤ 2% band")
    ax.axhline(2.0, color="#2ca02c", ls=":", lw=1.1)
    # Mark roots on j3_m4 late t
    rsub = df_b1[(df_b1["id"] == "j3_m4") & (df_b1["window"] == "late") & (df_b1["tangent"] == "t")].set_index("equation")
    s_er = float(rsub.loc["equal_rho", "s_root1_128"])
    s_eg = float(rsub.loc["equal_G", "s_root1_128"])
    ax.axvline(s_eg, color="#9467bd", ls="--", lw=1.3, label=f"equal G (s={s_eg:.3f})")
    ax.axvline(s_er, color="#d62728", ls="-.", lw=1.3, label=f"equal ρ (s={s_er:.3f})")
    ax.axvline(1.0, color="k", ls=":", lw=1.0, alpha=0.6)
    ax.axvline(float(rsub.loc["equal_rho", "s_beta"]), color="#111111", ls="-", lw=1.3, label="s_β (j3_m4=1.290)")
    ax.set_xlim(0.65, 1.45)
    ax.set_ylim(-1.0, 32.0)
    ax.set_xlabel("Dimensionless weight ratio s = x / x(α)")
    ax.set_ylabel("Residual ρ (%)")
    ax.set_title("(a) B1: N96·N (j3_m4, late) separated roots")
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (b): N96 root trajectories vs dM alongside s_beta(dM)
    ax = axes[1]
    b_n96 = df_b1[(df_b1["history"] == "N96") & (df_b1["window"] == "late") & (df_b1["tangent"] == "t")]
    for eq, col, ls, lbl in [
        ("equal_rho", "#d62728", "-", "equal ρ root"),
        ("equal_G", "#9467bd", "--", "equal G root"),
        ("rho0_2pct", "#1f77b4", ":", "ρ₀ = 2% band"),
        ("rho1_2pct", "#ff7f0e", ":", "ρ₁ = 2% band"),
    ]:
        s_eq = b_n96[b_n96["equation"] == eq].sort_values("tick")
        if eq in ("rho0_2pct", "rho1_2pct"):
            ax.fill_between(s_eq["dM_deg"], s_eq["s_root1_128"], s_eq["s_root2_128"], color=col, alpha=0.18, label=lbl)
        else:
            ax.plot(s_eq["dM_deg"], s_eq["s_root1_128"], color=col, ls=ls, lw=2.0, label=lbl)
    sb_n96 = b_n96.drop_duplicates("id").sort_values("tick")
    ax.plot(sb_n96["dM_deg"], sb_n96["s_beta"], "ko-", lw=2.0, ms=5.0, label="actual s_β(ΔM)")
    ax.axhline(1.0, color="#666666", ls=":", lw=0.9)
    ax.set_ylim(0.68, 1.40)
    ax.set_xlabel("Mean anomaly shift ΔM (deg)")
    ax.set_ylabel("Weight ratio s")
    ax.set_title("(b) N96·N (late): Flat roots, sweeping s_β")
    ax.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (c): C128 root trajectories vs dM alongside s_beta(dM)
    ax = axes[2]
    b_c128 = df_b1[(df_b1["history"] == "C128") & (df_b1["window"] == "late") & (df_b1["tangent"] == "t")]
    for eq, col, ls, lbl in [
        ("equal_rho", "#d62728", "-", "equal ρ root"),
        ("equal_G", "#9467bd", "--", "equal G root (lower)"),
        ("rho0_2pct", "#1f77b4", ":", "ρ₀ = 2% band"),
        ("rho1_2pct", "#ff7f0e", ":", "ρ₁ = 2% band"),
    ]:
        s_eq = b_c128[b_c128["equation"] == eq].sort_values("tick")
        if eq in ("rho0_2pct", "rho1_2pct"):
            ax.fill_between(s_eq["dM_deg"], s_eq["s_root1_128"], s_eq["s_root2_128"], color=col, alpha=0.18, label=lbl)
        else:
            ax.plot(s_eq["dM_deg"], s_eq["s_root1_128"], color=col, ls=ls, lw=2.0, label=lbl)
    sb_c = b_c128.drop_duplicates("id").sort_values("tick")
    ax.plot(sb_c["dM_deg"], sb_c["s_beta"], "ko-", lw=2.0, ms=5.0, label="actual s_β(ΔM)")
    ax.axhline(1.0, color="#666666", ls=":", lw=0.9)
    ax.set_ylim(0.88, 1.11)
    ax.set_xlabel("Mean anomaly shift ΔM (deg)")
    ax.set_ylabel("Weight ratio s")
    ax.set_title("(c) C128·N (late): Sweeping roots, narrow s_β")
    ax.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_s22_b1_weight_roots.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4() -> None:
    df_ev = pd.read_csv(DATA_DIR / "b2_forecast_eval.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.4), sharex=True)

    for row_i, hist in enumerate(("N96", "C128")):
        for col_i, (metric, ylabel, title_m) in enumerate([
            ("drho", "Δρ(F) = ρ₁(F) − ρ₀(F)", "Δρ(F) forecast vs observed"),
            ("normG", "Normalized gain contrast (F)", "Gain contrast (F) forecast vs observed"),
        ]):
            ax = axes[row_i, col_i]
            sub = df_ev[(df_ev["history"] == hist) & (df_ev["window"] == "late") & (df_ev["metric"] == metric)].sort_values("tick")
            ho = sub[sub["is_held_out"] == 1]
            ct = sub[sub["is_held_out"] == 0]

            ax.plot(sub["dM_deg"], sub["pred_val_128"], "o--", color="#ff7f0e", lw=1.9, ms=5.5, label="Frozen zero-shift weight forecast")
            ax.plot(sub["dM_deg"], sub["obs_F_val_128"], "s-", color="#1f77b4", lw=2.0, ms=5.5, label="Observed direct F column")

            # Mark reversals on held-out points
            rev = ho[ho["forecast_outcome"] == "reversal"]
            if len(rev) > 0:
                ax.scatter(rev["dM_deg"], rev["obs_F_val_128"], s=130, facecolors="none", edgecolors="#d62728", linewidths=2.0, zorder=6, label="Held-out sign reversal")
            ax.scatter(ct["dM_deg"], ct["obs_F_val_128"], s=55, marker="x", color="#444444", zorder=7, label="Known controls (±0.01°, 0°)")

            ax.axhline(0.0, color="k", ls=":", lw=1.1)
            ax.axvspan(-0.00875, -0.00125, color="#e8f4f8", alpha=0.45, zorder=0)
            ax.axvspan(0.00125, 0.00875, color="#e8f4f8", alpha=0.45, zorder=0)

            hits = int((ho["forecast_outcome"] == "hit").sum())
            bhits = int((ho["baseline_outcome"] == "hit").sum())
            mae = float(ho["abs_err"].mean())
            ax.set_title(f"{hist}·N (late) — {title_m}\nHeld-out: {hits}/6 hits (baseline {bhits}/6), MAE={mae:.4g}")
            ax.set_ylabel(ylabel)
            if row_i == 1:
                ax.set_xlabel("Mean anomaly shift ΔM (deg)  [shaded = 6 held-out phases]")
            if row_i == 0 and col_i == 0:
                ax.legend(loc="lower right", fontsize=7.8, frameon=True, framealpha=0.92)
            elif row_i == 1 and col_i == 0:
                ax.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.suptitle("Stage 22 Part B2: Frozen Zero-Shift Weight Forecast vs Independently Propagated F Column (late window)", y=0.995, fontsize=11.3, fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_s22_b2_forecast_eval.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated 4 Stage 22 figures OK.")


if __name__ == "__main__":
    main()
