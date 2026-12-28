#!/usr/bin/env python3
"""Generate Stage 13 Part A Audit Figure (figures/fig1_s13_partA_audit.png)."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[4]
STAGE13_DIR = REPO_ROOT / "round-05" / "stage-13" / "neon"
DATA_DIR = STAGE13_DIR / "data"
FIG_DIR = STAGE13_DIR / "figures"

import sys
sys.path.insert(0, str(STAGE13_DIR / "src"))
import run_s13_a as a_mod


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    hist_s, hist_t, q64_edges, _ = a_mod.load_common_history_and_edges()

    # Load angle series for key 128k trajectories over edges 1418..1430
    def get_dth_codex(arm: str, n_st: int) -> np.ndarray:
        z = np.load(a_mod.S12_CODEX_DIR / "data" / f"{arm}_{n_st}.npz")
        sc = a_mod.score_planet_path(hist_s, hist_t, q64_edges, z["state"][:, :, 0].astype(np.float64), -1.0)
        return np.asarray(sc["dth_post"], dtype=np.float64)

    def get_dth_neon(fname: str) -> np.ndarray:
        z = np.load(a_mod.S12_NEON_DIR / "data" / "b_states" / fname)
        sc = a_mod.score_planet_path(hist_s, hist_t, q64_edges, z["planet_edges"].astype(np.float64), -1.0)
        return np.asarray(sc["dth_post"], dtype=np.float64)

    dth_cp128 = get_dth_codex("P", 128000)
    dth_ck128 = get_dth_codex("K", 128000)
    dth_cw128 = get_dth_codex("W", 128000)
    dth_cp96 = get_dth_codex("P", 96000)
    dth_np128 = get_dth_neon("b_w10_rk8_d_ord_epdbl_128000.npz")
    dth_nk128 = get_dth_neon("b_w10_rk8_d_kahan_epdbl_128000.npz")
    dth_nld128 = get_dth_neon("b_w10_rk8_ld_ld_epdbl_128000.npz")

    df_t = pd.read_csv(DATA_DIR / "a2_threshold_audit.csv")
    df_p = pd.read_csv(DATA_DIR / "a2_perturbation_audit.csv")

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), constrained_layout=True)

    # Panel A: Crossing window 1418..1430 for 128k + Codex 96k P
    ax = axes[0]
    edges = np.arange(1418, 1431)
    idx = edges - 1300
    ax.axhline(-180.0, color="crimson", ls="--", lw=1.2, alpha=0.85, label="$-180^\\circ$ threshold")
    ax.axvline(1423, color="0.55", ls=":", lw=1.0)
    ax.axvline(1424, color="0.55", ls=":", lw=1.0)

    ax.plot(edges, dth_cw128[idx], color="#1f77b4", lw=2.4, alpha=0.85, label="Codex 128k W (1423)")
    ax.plot(edges, dth_ck128[idx], color="#2ca02c", lw=1.6, ls="--", marker="o", ms=3.5, label="Codex 128k K (1423)")
    ax.plot(edges, dth_nld128[idx], color="#9467bd", lw=1.6, ls=":", marker="s", ms=3.0, label="Neon 128k ld (1423)")
    ax.plot(edges, dth_nk128[idx], color="#17becf", lw=1.3, ls="-.", label="Neon 128k Kahan (1423)")
    ax.plot(edges, dth_cp96[idx], color="#8c564b", lw=1.4, ls="--", alpha=0.85, label="Codex 96k P (1423)")
    ax.plot(edges, dth_np128[idx], color="#ff7f0e", lw=2.0, marker="^", ms=4.5, label="Neon 128k ord (1423, $-185.1^\\circ$)")
    ax.plot(edges, dth_cp128[idx], color="#d62728", lw=2.3, marker="D", ms=5.0, label="Codex 128k P (1424, $-122.3^\\circ$)")

    ax.annotate(
        "Codex 128k P:\n1423 = $-122.3^\\circ$\n1424 = $-183.0^\\circ$",
        xy=(1424, dth_cp128[1424 - 1300]),
        xytext=(1425.1, -110.0),
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec="#d62728", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0),
    )
    ax.set_title("(a) Stage 12 Crossing Window (Edges 1418–1430)")
    ax.set_xlabel("Segment edge index")
    ax.set_ylabel(r"Unwrapped $\Delta\theta_{\mathrm{out}}$ (deg)")
    ax.set_xlim(1418, 1430)
    ax.set_ylim(-380, 10)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, ncol=1)

    # Panel B: Edge-1301 4-component gap vs crossing outcome (falsifying < 2e-11 AU exact-edge guarantee)
    ax = axes[1]
    pos_g = df_t["pos_gap_1301_AU"].values
    mom_g = df_t["mom_gap_1301_AUyr"].values
    same = df_t["same_exact_edge"].values
    ce = df_t["counterexample_to_2e11_exact_edge_claim"].values

    ax.axvline(2.0e-11, color="crimson", ls="--", lw=1.3, label=r"S12 claimed $2\times 10^{-11}$ AU")
    ax.axvspan(1e-13, 2.0e-11, color="crimson", alpha=0.06)

    m_same = same
    m_ce = ce
    m_other = (~same) & (~ce)
    ax.scatter(pos_g[m_same], mom_g[m_same], c="#1f77b4", s=55, marker="o", zorder=4, label="Same exact edge (1423 = 1423)")
    ax.scatter(pos_g[m_ce], mom_g[m_ce], c="#d62728", s=95, marker="X", zorder=6, label="Counterexample (<2e-11, 1424 vs 1423)")
    ax.scatter(pos_g[m_other], mom_g[m_other], c="#ff7f0e", s=75, marker="D", zorder=5, label="Diff edge & >2e-11 (CP vs NP 128k)")

    label_offsets = {
        "CP_128k_vs_CK_128k": (-110, 14),
        "NP_128k_vs_NK_128k": (-145, 42),
        "CP_128k_vs_NP_128k": (-70, 26),
        "CK_128k_vs_CW_128k": (10, -14),
        "NK_128k_vs_NLD_128k": (10, 8),
        "CP_96k_vs_CK_96k": (-88, -14),
    }
    short_names = {
        "CP_128k_vs_CK_128k": "CP–CK 128k\n(1.13e-11, CE)",
        "NP_128k_vs_NK_128k": "NP–NK 128k\n(1.94e-11)",
        "CP_128k_vs_NP_128k": "CP–NP 128k\n(3.22e-11)",
        "CK_128k_vs_CW_128k": "CK–CW 128k",
        "NK_128k_vs_NLD_128k": "NK–NLD 128k",
        "CP_96k_vs_CK_96k": "CP–CK 96k",
    }
    for _, row in df_t.iterrows():
        pk = row["pair"]
        if pk in label_offsets:
            dx_pt, dy_pt = label_offsets[pk]
            col = "#d62728" if row["counterexample_to_2e11_exact_edge_claim"] else "0.2"
            ax.annotate(
                short_names[pk],
                xy=(row["pos_gap_1301_AU"], row["mom_gap_1301_AUyr"]),
                xytext=(dx_pt, dy_pt),
                textcoords="offset points",
                fontsize=7.6,
                color=col,
                arrowprops=dict(arrowstyle="->", color=col, lw=0.75, alpha=0.85),
            )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(8e-14, 8e-11)
    ax.set_ylim(3e-12, 6e-9)
    ax.set_title("(b) Edge-1301 Position vs Momentum Gap")
    ax.set_xlabel(r"Position gap $\|\Delta \mathbf{q}_{1301}\|$ (AU)")
    ax.set_ylabel(r"Momentum gap $\|\Delta \mathbf{p}_{1301}\|$ (AU/yr)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.2)

    # Panel C: Audit of Neon Stage 12 exploratory perturbations (realized ULPs vs crossing edge & 1345-1405 fit)
    ax = axes[2]
    df_epd = df_p[df_p["bg_label"] == "ep_double"].sort_values("realized_dx0_ulps")
    df_epe = df_p[df_p["bg_label"] == "ep_extended"].sort_values("realized_dx0_ulps")
    x_pos = np.arange(4)
    w = 0.34
    b1 = ax.bar(x_pos - w / 2, df_epd["T_raw"].values, width=w, color="#1f77b4", label="ep_double 128k Kahan (exploratory)")
    b2 = ax.bar(x_pos + w / 2, df_epe["T_raw"].values, width=w, color="#2ca02c", label="ep_extended 96k ld (exploratory)")
    ax.axhline(1423, color="0.4", ls="--", lw=1.0, label="Unperturbed ref edge (1423)")

    for bars, sub_df in ((b1, df_epd), (b2, df_epe)):
        for bar, (_, r) in zip(bars, sub_df.iterrows()):
            t_val = int(r["T_raw"])
            fit_yr = r["local_fit_1345_1405_yr"]
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                t_val + 0.12,
                f"{t_val}\n({fit_yr:.1f}y)",
                ha="center", va="bottom", fontsize=7.2,
            )

    ax.set_xticks(x_pos)
    ax.set_xticklabels(["$-1801$ ULP\n($-10^{-13}$)", "$-18$ ULP\n($-10^{-15}$)", "$+18$ ULP\n($+10^{-15}$)", "$+1801$ ULP\n($+10^{-13}$)"])
    ax.set_ylim(1421.5, 1427.6)
    ax.set_title("(c) S12 Exploratory Perturbations (Realized ULPs)")
    ax.set_xlabel(r"Realized binary64 $\Delta x_0$ at edge 1300 ($\mathrm{ulp}=5.55\times10^{-17}$ AU)")
    ax.set_ylabel("First crossing edge $T_{\\mathrm{raw}}$ (labels: 1345–1405 fit)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.4)

    out_png = FIG_DIR / "fig1_s13_partA_audit.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"[plot_s13_a] Saved {out_png}")


if __name__ == "__main__":
    main()
