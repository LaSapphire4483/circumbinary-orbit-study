"""Generate Stage 10 Part 2 publication figures (fig2 decomposition & probes; fig3 switch-window diagnostics)."""

from __future__ import annotations

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S10_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S10_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
FIG_DIR = os.path.join(S10_DIR, "figures")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s10_p1_1360 import load_p09_joined, score_outer_full  # noqa: E402

SEG_START = 1300


def _y_capped(edge: int, cap: float = 1515.0) -> float:
    return float(edge) if edge > 0 else cap


def _smooth_ma(y: np.ndarray, win: int = 33) -> np.ndarray:
    """Centered moving average (~1 planet orbit = 0.19 yr -> ~33 samples at 1000 pts/seg)."""
    if win <= 1 or len(y) < win:
        return y
    k = np.ones(win, dtype=np.float64) / float(win)
    pad = win // 2
    yp = np.pad(y, (pad, pad), mode="edge")
    return np.convolve(yp, k, mode="valid")[:len(y)]


def plot_fig2() -> str:
    ev = pd.read_csv(os.path.join(DATA_DIR, "p2_1300_events.csv"))
    pr = pd.read_csv(os.path.join(DATA_DIR, "p2_probe_events.csv"))

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.9), dpi=180, gridspec_kw={"width_ratios": [1.22, 1.08, 1.15]})

    # --- Panel A: Primary 10-arm matrix T(m, w) ---
    ax = axes[0]
    ax.axhspan(1384, 1387, color="#888888", alpha=0.18, label="base (1384-1387)")
    ax.axhline(1500, color="#444444", ls="--", lw=1.0, label="Cutoff 1500 (locked >1500)")

    cfg_style = {
        "tol12": ("o", "#7f8c8d", -0.024, 5.5, 0.72),
        "tol13": ("s", "#1f77b4", 0.0, 6.2, 0.92),
        "rk8_64k": ("^", "#d62728", +0.024, 6.5, 0.92),
    }

    sub_rk = ev[ev["cfg"] == "rk8_64k"].set_index("arm")
    m_step = [0.0, 0.25, 0.50, 0.75, 1.0]
    y_step_rk = [_y_capped(int(sub_rk.loc[a, "first_cross_edge"])) for a in
                 ["step_m000", "step_m025", "step_m050", "step_m075", "step_m100"]]
    ax.plot(m_step, y_step_rk, color="#d62728", lw=1.2, ls="-", alpha=0.45, zorder=2)

    m_r05 = [0.25, 0.50, 0.75]
    y_r05_rk = [_y_capped(int(sub_rk.loc[a, "first_cross_edge"])) for a in
                ["ramp05_m025", "ramp05_m050", "ramp05_m075"]]
    ax.plot(m_r05, y_r05_rk, color="#2ca02c", lw=1.6, ls="--", alpha=0.65, zorder=2)

    for cfg, (mk, col, dx, ms, alp) in cfg_style.items():
        sub = ev[ev["cfg"] == cfg].set_index("arm")
        xs = [m + dx for m in m_step]
        ys = [_y_capped(int(sub.loc[a, "first_cross_edge"])) for a in
              ["step_m000", "step_m025", "step_m050", "step_m075", "step_m100"]]
        ax.scatter(xs, ys, marker=mk, s=ms**2, color=col, alpha=alp, zorder=4,
                   label=f"w=0 ({cfg})")
        xr = [m + dx for m in m_r05]
        yr = [_y_capped(int(sub.loc[a, "first_cross_edge"])) for a in
              ["ramp05_m025", "ramp05_m050", "ramp05_m075"]]
        ax.scatter(xr, yr, marker=mk, s=(ms + 1.0)**2, facecolors="none", edgecolors="#1b7837",
                   linewidths=1.5, alpha=alp, zorder=5,
                   label="w=0.5 (hollow green)" if cfg == "tol13" else None)
        y10 = _y_capped(int(sub.loc["ramp10_m050", "first_cross_edge"]))
        ax.scatter([0.50 + dx], [y10], marker="D", s=46, color="#e6ab02", edgecolors="#333333",
                   linewidths=0.7, zorder=6,
                   label="w=1.0 (gold diamond)" if cfg == "tol13" else None)

    ax.annotate("(0,0): 1377\n(3/3 exact)", xy=(0.0, 1377), xytext=(0.05, 1358),
                fontsize=7.8, fontweight="bold", color="#333333",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#555555"))
    ax.annotate("(0.5,1): 1390\n(3/3 exact)", xy=(0.50, 1388), xytext=(0.35, 1358),
                fontsize=7.8, fontweight="bold", color="#996b00",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#996b00"))
    ax.annotate("(0.75,0): 1391\n(3/3 exact)", xy=(0.75, 1390), xytext=(0.74, 1358),
                fontsize=7.6, color="#333333",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#555555"))
    ax.annotate("w=0 locked >1500\n(m=0.25* & m=0.50)", xy=(0.48, 1515), xytext=(0.06, 1528),
                fontsize=7.5, color="#b2182b",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#b2182b"))
    ax.annotate("w=0.5 locked >1500\n(m=0.75, 3/3)", xy=(0.75, 1515), xytext=(0.64, 1528),
                fontsize=7.5, color="#1b7837",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#1b7837"))

    ax.set_xlim(-0.10, 1.12)
    ax.set_ylim(1350, 1546)
    ax.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax.set_xlabel("Removal Midpoint m (segments after edge 1300)")
    ax.set_ylabel("First Crossing Edge T(m, w)")
    ax.set_title("A. Primary 10-Arm Crossing Matrix (1300 -> 1500)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=True, framealpha=0.95, fontsize=7.3)

    # --- Panel B: Censored Decomposition & Matched-Midpoint Duration Contrasts ---
    ax = axes[1]
    labels = [
        "Total\nT(0.5,1)-T(0,0)",
        "Midpoint\nT(0.5,0)-T(0,0)",
        "Duration\nT(0.5,1)-T(0.5,0)",
        "Matched m=0.25\nT(0.25,0.5)-T(0.25,0)",
        "Matched m=0.50\nT(0.5,0.5)-T(0.5,0)",
        "Matched m=0.75\nT(0.75,0.5)-T(0.75,0)",
    ]
    y_pos = np.arange(len(labels))
    vals_t13 = [13, 123, -110, -86, -93, 109]
    vals_rk = [13, 123, -110, -54, -94, 109]
    is_cens = [False, True, True, True, True, True]
    colors = ["#444444", "#2166ac", "#b2182b", "#d6604d", "#b2182b", "#1b7837"]

    h = 0.34
    for i in range(len(labels)):
        v1, v2 = vals_t13[i], vals_rk[i]
        c = colors[i]
        ax.barh(y_pos[i] - h / 2, v1, height=h, color=c, alpha=0.88, edgecolor="#222222", lw=0.6,
                label="tol13" if i == 0 else None)
        ax.barh(y_pos[i] + h / 2, v2, height=h, color=c, alpha=0.45, edgecolor="#222222", lw=0.6, hatch="//",
                label="rk8_64k" if i == 0 else None)
        if is_cens[i]:
            sgn = 1 if v1 > 0 else -1
            tip = v1 if abs(v1) >= abs(v2) else v2
            ax.annotate("", xy=(tip + sgn * 16, y_pos[i]), xytext=(tip, y_pos[i]),
                        arrowprops=dict(arrowstyle="-|>", lw=1.4, color=c))
            txt = f">{v1:+d}" if sgn > 0 else (f"<{v1:+d}\n(<{v2:+d})" if v1 != v2 else f"<{v1:+d}")
            tx = tip + sgn * 19
            ha = "left" if sgn > 0 else "right"
            ax.text(tx, y_pos[i], txt, va="center", ha=ha, fontsize=7.6, fontweight="bold", color=c)
        else:
            ax.text(v1 + 6, y_pos[i], "+13 (+201.5 yr)", va="center", ha="left", fontsize=7.6, fontweight="bold", color="#222222")

    ax.axvline(0, color="#222222", lw=0.9)
    ax.axhline(2.5, color="#888888", ls=":", lw=1.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(-192, 198)
    ax.set_xlabel("Crossing-Time Difference (segments; arrows = censored)")
    ax.set_title("B. Opposite-Sign Cancellation & Sign Flip")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=8.0)

    # --- Panel C: Follow-Up Probes at m = 0.50 (Micro-Phase vs Duration) ---
    ax = axes[2]
    ax.axhspan(1384, 1387, color="#888888", alpha=0.18, label="base (1384-1387)")
    ax.axhline(1500, color="#444444", ls="--", lw=1.0)

    x_labels = [
        "-34d\n.494", "-17d\n.497", "0d\n.500", "+17d\n.503", "+34d\n.506",
        "w=.02\n(113d)", "w=.10\n(566d)", "w=.50\n(7.7y)", "w=1.0\n(15.5y)"
    ]
    x_pos = np.array([0, 1, 2, 3, 4, 5.4, 6.4, 7.4, 8.4])
    ax.axvline(4.7, color="#666666", ls="-.", lw=1.0)

    def _get_edge(arm_name: str, cfg: str) -> int:
        src = ev if arm_name in ev["arm"].values else pr
        return int(src[(src["arm"] == arm_name) & (src["cfg"] == cfg)]["first_cross_edge"].iloc[0])

    probe_order = [
        "probe_step_m0494", "probe_step_m0497", "step_m050", "probe_step_m0503", "probe_step_m0506",
        "probe_ramp002_m050", "probe_ramp010_m050", "ramp05_m050", "ramp10_m050",
    ]
    y_t13 = [_y_capped(_get_edge(a, "tol13")) for a in probe_order]
    y_rk = [_y_capped(_get_edge(a, "rk8_64k")) for a in probe_order]

    ax.plot(x_pos[:5], y_t13[:5], color="#1f77b4", lw=1.2, alpha=0.5)
    ax.plot(x_pos[:5], y_rk[:5], color="#d62728", lw=1.2, alpha=0.5)
    ax.plot(x_pos[5:], y_t13[5:], color="#1f77b4", lw=1.2, ls="--", alpha=0.5)
    ax.plot(x_pos[5:], y_rk[5:], color="#d62728", lw=1.2, ls="--", alpha=0.5)

    ax.scatter(x_pos - 0.10, y_t13, marker="s", s=42, color="#1f77b4", label="tol13", zorder=5)
    ax.scatter(x_pos + 0.10, y_rk, marker="^", s=46, color="#d62728", label="rk8_64k", zorder=5)

    ax.text(2.0, 1534, "Micro-phase steps (w=0)\naround m=0.50", ha="center", va="center", fontsize=7.5, color="#333333",
            bbox=dict(boxstyle="round,pad=0.2", fc="#f7f7f7", ec="#cccccc"))
    ax.text(6.9, 1534, "Smooth ramps at m=0.50\n(zero Delta-v jump)", ha="center", va="center", fontsize=7.5, color="#1b7837",
            bbox=dict(boxstyle="round,pad=0.2", fc="#eef8ef", ec="#a8d5ad"))
    ax.annotate("1375\n(2/2)", xy=(3.0, 1375), xytext=(2.8, 1358), ha="center", fontsize=7.6, fontweight="bold", color="#b2182b",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#b2182b"))
    ax.annotate("1389\n(2/2)", xy=(5.4, 1389), xytext=(5.35, 1363), ha="center", fontsize=7.6, fontweight="bold", color="#1b7837",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#1b7837"))
    ax.annotate("split:\n1434 vs >1500", xy=(6.45, 1434), xytext=(7.65, 1468), ha="center", fontsize=7.3, color="#7f3b08",
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#7f3b08"))

    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=7.2)
    ax.set_ylim(1350, 1548)
    ax.set_ylabel("First Crossing Edge")
    ax.set_title("C. Conditional Probes at Fixed m = 0.50")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)

    fig.suptitle("Stage 10 Part 2 (V1 Phase 9, Edge 1300): Midpoint vs Duration Decomposition & Phase-Lottery Probes",
                 fontsize=11.5, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0.06, 1, 0.945])
    os.makedirs(FIG_DIR, exist_ok=True)
    out_path = os.path.join(FIG_DIR, "fig2_s10_p2_1300_decomposition.png")
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def plot_fig3() -> str:
    full_s, full_t, _ = load_p09_joined()
    jumps_main = pd.read_csv(os.path.join(DATA_DIR, "p2_switch_jumps.csv"))
    jumps_main = jumps_main[jumps_main["cfg"] == "rk8_64k"].copy()
    jumps_probe = pd.read_csv(os.path.join(DATA_DIR, "p2_probe_jumps.csv"))

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.8,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })
    fig, axes = plt.subplots(2, 2, figsize=(15.2, 9.6), dpi=180)

    # --- Panel A: Long-term outer angle (rk8_64k, 1300 -> 1500) ---
    ax = axes[0, 0]
    plot_arms = [
        ("base", "base (1384)", "#222222", "-", 1.8),
        ("step_m000", "step (0,0) -> 1377", "#d62728", "-", 1.5),
        ("ramp10_m050", "ramp (0.5,1) -> 1390", "#e6ab02", "-", 1.7),
        ("step_m050", "step (0.5,0) -> >1500", "#1f77b4", "--", 1.6),
        ("ramp05_m050", "ramp (0.5,0.5) -> 1406", "#2ca02c", "-", 1.4),
        ("step_m075", "step (0.75,0) -> 1391", "#9467bd", ":", 1.5),
        ("ramp05_m075", "ramp (0.75,0.5) -> >1500", "#17becf", "--", 1.6),
    ]
    segs = np.arange(SEG_START, 1501)
    for arm, lbl, col, ls, lw in plot_arms:
        d = np.load(os.path.join(STATES_DIR, f"p2_1300_{arm}_rk8_64k.npz"))
        sc = score_outer_full(full_s, full_t, d["states"], d["time"], SEG_START)
        ax.plot(segs, sc["dth_post"], color=col, ls=ls, lw=lw, label=lbl)
    ax.axhline(-180, color="#b2182b", ls="--", lw=1.0, alpha=0.8)
    ax.axhline(+180, color="#b2182b", ls="--", lw=1.0, alpha=0.8)
    ax.set_xlim(1300, 1500)
    ax.set_ylim(-600, 260)
    ax.set_xlabel("Global Segment Edge")
    ax.set_ylabel("Unwrapped Outer Angle Offset (deg)")
    ax.set_title("A. Long-Term Outer Angle Evolution (rk8_64k, 1300 -> 1500)")
    ax.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.92, fontsize=7.4)

    # --- Panel B: Orbit-Averaged Switch-Window Outer Angle (1299 -> 1303, rk8_64k) ---
    ax = axes[0, 1]
    pre = np.load(os.path.join(STATES_DIR, "swtrace_pre1299_rk8_64k.npz"))
    win_ma = 33  # ~0.51 yr (~2.6 planet orbits) smooths fast synodic ripples cleanly
    ax.plot(pre["seg"], _smooth_ma(pre["dth_can_deg"], win_ma), color="#333333", lw=2.0, label="pre-switch base (1299-1300)")

    sw_styles = [
        ("base", "base (1384)", "#222222", "-", 2.0),
        ("step_m000", "step m=0.00 (1377)", "#d62728", "-", 1.5),
        ("step_m025", "step m=0.25 (>1500)", "#ff7f0e", "-", 1.5),
        ("step_m050", "step m=0.50 (>1500)", "#1f77b4", "-", 1.5),
        ("step_m075", "step m=0.75 (1391)", "#9467bd", "-", 1.5),
        ("step_m100", "step m=1.00 (1417)", "#8c564b", "-", 1.5),
        ("ramp05_m025", "ramp05 m=0.25 (1446)", "#74c476", "--", 1.7),
        ("ramp05_m050", "ramp05 m=0.50 (1406)", "#238b45", "--", 1.8),
        ("ramp05_m075", "ramp05 m=0.75 (>1500)", "#005a32", "--", 1.7),
        ("ramp10_m050", "ramp10 m=0.50 (1390)", "#e6ab02", ":", 2.3),
    ]
    for arm, lbl, col, ls, lw in sw_styles:
        tr = np.load(os.path.join(STATES_DIR, f"swtrace_{arm}_rk8_64k.npz"))
        ax.plot(tr["seg"], _smooth_ma(tr["dth_can_deg"], win_ma), color=col, ls=ls, lw=lw, label=lbl)
    ax.axvspan(1300, 1301, color="#fee08b", alpha=0.20, zorder=0)
    ax.set_xlim(1299.0, 1303.05)
    ax.set_ylim(5, 82)
    ax.set_xlabel("Segment Coordinate (Switch Window 1299 -> 1303)")
    ax.set_ylabel("Orbit-Smoothed Outer Angle Offset (deg)")
    ax.set_title("B. Switch-Window Outer Angle (Smoothed): Scattered Steps vs Tight Ramps")
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.92, fontsize=6.9)

    # --- Panel C: Orbit-Averaged Switch-Window Eccentricity (1299 -> 1303, rk8_64k) ---
    ax = axes[1, 0]
    ax.plot(pre["seg"], _smooth_ma(pre["e"], win_ma), color="#333333", lw=2.0, label="pre-switch")
    for arm, lbl, col, ls, lw in sw_styles:
        tr = np.load(os.path.join(STATES_DIR, f"swtrace_{arm}_rk8_64k.npz"))
        ax.plot(tr["seg"], _smooth_ma(tr["e"], win_ma), color=col, ls=ls, lw=lw, label=lbl)
    ax.axvspan(1300, 1301, color="#fee08b", alpha=0.20, zorder=0)
    ax.set_xlim(1299.0, 1303.05)
    ax.set_ylim(0.197, 0.224)
    ax.set_xlabel("Segment Coordinate (Switch Window 1299 -> 1303)")
    ax.set_ylabel("Orbit-Smoothed Eccentricity e")
    ax.set_title("C. Switch-Window Eccentricity (Smoothed): Phase Jumps vs Ramp Manifold")
    ax.text(1301.08, 0.2155,
            "At seg 1303 (exact osculating):\n"
            "• Steps scatter: e = 0.1819-0.1903\n"
            "• Ramps cluster: e = 0.1835-0.1844\n"
            "• ramp05 vs ramp10 (m=0.5): 0.0001 diff",
            fontsize=7.5, bbox=dict(boxstyle="round,pad=0.3", fc="#ffffff", ec="#bbbbbb", alpha=0.94))

    # --- Panel D: Instantaneous Step Kick Delta-e vs psi_10 & Long-Term Outcome ---
    ax = axes[1, 1]
    ev_m = pd.read_csv(os.path.join(DATA_DIR, "p2_1300_events.csv"))
    ev_m_rk = ev_m[ev_m["cfg"] == "rk8_64k"].set_index("arm")

    all_j = []
    for _, r in jumps_main.iterrows():
        t_e = int(ev_m_rk.loc[r["arm"], "first_cross_edge"])
        all_j.append({
            "lbl": r["arm"].replace("step_", ""),
            "psi10": float(r["psi10_pre_deg"]),
            "de": float(r["de_jump"]) * 1e3,
            "edge": t_e,
            "is_probe": False,
        })
    for _, r in jumps_probe.iterrows():
        if r["arm"] == "step_m050":
            continue
        t_str = str(r["T_rk8_64k"])
        t_e = -1 if t_str.startswith(">") else int(t_str)
        all_j.append({
            "lbl": r["arm"].replace("probe_step_", ""),
            "psi10": float(r["psi10_pre_deg"]),
            "de": float(r["de_jump"]) * 1e3,
            "edge": t_e,
            "is_probe": True,
        })

    # Hand-tuned collision-free offsets (points)
    offsets = {
        "m000": (-24, 16),
        "m025": (-68, -14),
        "m050": (10, -14),
        "m075": (-4, 16),
        "m100": (12, 8),
        "m0494": (-28, 18),
        "m0497": (12, -10),
        "m0503": (-66, -16),
        "m0506": (-64, -18),
    }

    for item in all_j:
        e_val = item["edge"]
        if e_val < 0:
            col = "#1f77b4"
        elif e_val < 1384:
            col = "#d62728"
        else:
            col = "#e6ab02"
        mk = "D" if item["is_probe"] else "o"
        ax.scatter(item["psi10"], item["de"], s=68, marker=mk, color=col, edgecolors="#222222", lw=0.8, zorder=5)
        ox, oy = offsets.get(item["lbl"], (8, 8))
        t_txt = ">1500" if e_val < 0 else str(e_val)
        ax.annotate(f"{item['lbl']} ({t_txt})", xy=(item["psi10"], item["de"]),
                    xytext=(ox, oy), textcoords="offset points", fontsize=7.4, color="#222222",
                    arrowprops=dict(arrowstyle="-", lw=0.65, color="#777777"))

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#d62728", markeredgecolor="#222", markersize=7, label="Early (< base: 1375, 1377)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#e6ab02", markeredgecolor="#222", markersize=7, label="Late (1391-1417)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#1f77b4", markeredgecolor="#222", markersize=7, label="Locked (>1500)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#cccccc", markeredgecolor="#222", markersize=6.5, label="Primary step (m=0..1)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#cccccc", markeredgecolor="#222", markersize=6.5, label="Micro-phase probe (m=0.5+/-dt)"),
    ]
    ax.axhline(0, color="#666666", ls=":", lw=0.9)
    ax.set_xlim(-195, 198)
    ax.set_ylim(-1.85, 2.55)
    ax.set_xlabel("Pre-Switch 10:2 Resonant Angle psi_10 (deg)")
    ax.set_ylabel("Instantaneous Eccentricity Jump Delta-e (x 10^-3)")
    ax.set_title("D. Instantaneous Step Kick Delta-e vs psi_10 & Long-Term Outcome")
    ax.legend(handles=handles, loc="upper left", frameon=True, framealpha=0.92, fontsize=7.2)

    fig.suptitle("Stage 10 Part 2: Switch-Window Trajectory Diagnostics & Phase-Kick Structure (V1 Phase 9, Edge 1300)",
                 fontsize=11.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_path = os.path.join(FIG_DIR, "fig3_s10_p2_switch_diagnostics.png")
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def main() -> None:
    p2 = plot_fig2()
    p3 = plot_fig3()
    print(f"Generated:\n  {p2}\n  {p3}")


if __name__ == "__main__":
    main()
