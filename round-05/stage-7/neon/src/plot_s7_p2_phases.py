"""
Round 05 Stage 7 (Part 2, Neon Independent) — Multi-Phase Causal Generalization Figures.

Generates:
  figures/fig2_s7_p2_primary_p0_p15.png
  figures/fig3_s7_p2_16phase_delay_map.png
"""

from __future__ import annotations

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S7_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
DATA_DIR = os.path.join(S7_DIR, "data")
STATES_DIR = os.path.join(DATA_DIR, "p2_states")
FIG_DIR = os.path.join(S7_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S7_DIR, "..", "..", ".."))
CODEX_S5_DIR = os.path.join(REPO_ROOT, "round-05", "stage-5", "codex", "results")

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s7_p2_multiphase import SEG_START_LATE, extract_elements  # noqa: E402


def _load_full_dtheta(src: str, arm: str, rtag: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if src.startswith("own_p"):
        pre = np.load(os.path.join(STATES_DIR, f"pre1230_{src}.npz"))
        pre_s, pre_t = pre["states"].astype(np.float64), pre["time"].astype(np.float64)
    else:
        cmap = {
            "codex_p0_32k": "p0_32000.npz",
            "codex_p0_64k": "p0_64000.npz",
            "codex_p15_32k": "p15_32000.npz",
            "codex_p15_64k": "p15_64000.npz",
        }
        cd = np.load(os.path.join(CODEX_S5_DIR, cmap[src]))
        pre_s = cd["states"][: SEG_START_LATE + 1, :4, :].astype(np.float64)
        pre_t = cd["t"][: SEG_START_LATE + 1].astype(np.float64)

    post = np.load(os.path.join(STATES_DIR, f"late_{src}_{arm}_{rtag}.npz"))
    full_s = np.concatenate([pre_s[:SEG_START_LATE], post["states"].astype(np.float64)], axis=0)
    full_t = np.concatenate([pre_t[:SEG_START_LATE], post["time"].astype(np.float64)], axis=0)

    el = extract_elements(full_s)
    finite_ok = np.all(np.isfinite(full_s), axis=(1, 2)) & np.isfinite(el["a_p"]) & (el["a_p"] > 0) & (el["a_p"] < 5.0) & (el["e_p"] < 0.99)
    bad = np.where(~finite_ok)[0]
    end_idx = (int(bad[0]) - 1) if len(bad) > 0 else (len(full_t) - 1)
    sl = slice(0, end_idx + 1)
    t_v = full_t[sl]
    th_unw = np.unwrap(el["theta_wrap"][sl])
    mask_ref = (t_v >= 6000.0) & (t_v <= 12000.0)
    dth = np.degrees(th_unw - float(np.median(th_unw[mask_ref])))
    return t_v[SEG_START_LATE:], dth[SEG_START_LATE:], el["e_p"][sl][SEG_START_LATE:]


def make_fig2() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.4), dpi=220)
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # Panel (a): Primary Phase 0 (own_p00 & codex_p0_32k/64k, tol13)
    specs_a = [
        ("own_p00", "base", "tol13", "own_p00 base (21.39 kyr)", "#1f77b4", "-", 1.8),
        ("codex_p0_32k", "base", "tol13", "codex_p0_32k base (21.14 kyr)", "#17becf", "--", 1.3),
        ("own_p00", "w0", "tol13", "own_p00 w=0 (locked > 23.25 kyr)", "#2ca02c", "-", 2.0),
        ("codex_p0_64k", "w0", "tol13", "codex_p0_64k w=0 (locked)", "#8c564b", "-.", 1.3),
        ("own_p00", "w0p5", "tol13", "own_p00 w=0.5 (21.39 kyr, null)", "#ff7f0e", ":", 1.6),
        ("own_p00", "ctrl_10to2_w0", "tol13", "own_p00 ctrl_10:2 (21.60 kyr)", "#9467bd", "--", 1.3),
        ("own_p00", "sham", "tol13", "own_p00 sham (20.52 kyr, early)", "#d62728", "-", 1.4),
    ]
    for src, arm, rt, lab, col, ls, lw in specs_a:
        t, dth, _ = _load_full_dtheta(src, arm, rt)
        ax_a.plot(t / 1000.0, dth, label=lab, color=col, ls=ls, lw=lw)
    ax_a.axhline(180, color="k", ls="--", lw=0.9, alpha=0.65)
    ax_a.axhline(-180, color="k", ls="--", lw=0.9, alpha=0.65)
    ax_a.set_xlim(19.05, 23.28)
    ax_a.set_ylim(-360, 420)
    ax_a.set_xlabel("Time $t$ (kyr)")
    ax_a.set_ylabel(r"Evection Angle $\Delta\theta$ (deg)")
    ax_a.set_title("(a) Primary Phase 0 (tol13): Own History & Codex Archives")
    ax_a.legend(loc="upper left", fontsize=7.5, framealpha=0.92)

    # Panel (b): Primary Phase 15 (own_p15 & codex_p15_32k/64k, showing tol-split on codex_p15_64k)
    specs_b = [
        ("own_p15", "base", "tol13", "own_p15 base (21.18 kyr)", "#1f77b4", "-", 1.8),
        ("own_p15", "w0", "tol13", "own_p15 w=0 (locked > 23.25 kyr)", "#2ca02c", "-", 2.0),
        ("own_p15", "w0p5", "tol13", "own_p15 w=0.5 (21.09 kyr, null)", "#ff7f0e", ":", 1.6),
        ("own_p15", "sham", "tol13", "own_p15 sham (20.70 kyr)", "#d62728", "-", 1.3),
        ("codex_p15_64k", "base", "tol12", "codex_p15_64k base tol12 (22.25 kyr)", "#9467bd", "--", 1.5),
        ("codex_p15_64k", "base", "tol13", "codex_p15_64k base tol13 (locked!)", "#8c564b", "-.", 1.6),
    ]
    for src, arm, rt, lab, col, ls, lw in specs_b:
        t, dth, _ = _load_full_dtheta(src, arm, rt)
        ax_b.plot(t / 1000.0, dth, label=lab, color=col, ls=ls, lw=lw)
    ax_b.axhline(180, color="k", ls="--", lw=0.9, alpha=0.65)
    ax_b.axhline(-180, color="k", ls="--", lw=0.9, alpha=0.65)
    ax_b.set_xlim(19.05, 23.28)
    ax_b.set_ylim(-360, 420)
    ax_b.set_xlabel("Time $t$ (kyr)")
    ax_b.set_ylabel(r"Evection Angle $\Delta\theta$ (deg)")
    ax_b.set_title("(b) Primary Phase 15: Strong Delay + codex_p15_64k Tol-Split")
    ax_b.legend(loc="upper left", fontsize=7.5, framealpha=0.92)

    # Panel (c): Two genuine late-unlock counterexamples under w0 (own_p01 tol12 & own_p06 tol13)
    specs_c = [
        ("own_p01", "base", "tol12", "p01 base tol12 (unlock 20.98 kyr)", "#1f77b4", "--", 1.5),
        ("own_p01", "w0", "tol12", "p01 w=0 tol12 (late unlock 22.95 kyr, +1,968 yr)", "#d62728", "-", 2.0),
        ("own_p06", "base", "tol13", "p06 base tol13 (unlock 20.53 kyr)", "#17becf", "--", 1.5),
        ("own_p06", "w0", "tol13", "p06 w=0 tol13 (late unlock 22.67 kyr, +2,139 yr)", "#ff7f0e", "-", 2.0),
    ]
    for src, arm, rt, lab, col, ls, lw in specs_c:
        t, dth, _ = _load_full_dtheta(src, arm, rt)
        ax_c.plot(t / 1000.0, dth, label=lab, color=col, ls=ls, lw=lw)
    ax_c.axhline(180, color="k", ls="--", lw=0.9, alpha=0.65)
    ax_c.axhline(-180, color="k", ls="--", lw=0.9, alpha=0.65)
    ax_c.set_xlim(19.05, 23.28)
    ax_c.set_ylim(-420, 480)
    ax_c.set_xlabel("Time $t$ (kyr)")
    ax_c.set_ylabel(r"Evection Angle $\Delta\theta$ (deg)")
    ax_c.set_title("(c) Multi-Phase Late-Unlock Counterexamples Under w=0 (Not Permanent Lock)")
    ax_c.legend(loc="upper left", fontsize=7.5, framealpha=0.92)
    ax_c.text(
        0.98, 0.05,
        "Consistent with Part 1A:\nw=0 delays unlock by ~2 kyr\nbut does not permanently lock",
        transform=ax_c.transAxes, ha="right", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.90, edgecolor="#cccccc"),
    )

    # Panel (d): Separate Full-Run (0 -> 1,500) suite on Primary Phases 0 & 15
    df_full = pd.read_csv(os.path.join(DATA_DIR, "p2_fullrun_p0_p15.csv"))
    arms_order = ["base", "w0p5", "w0", "ctrl_10to2_w0", "sham"]
    arm_labels = ["base", "w=0.5", "w=0", "ctrl 10:2", "sham"]
    x = np.arange(len(arms_order))
    w = 0.18
    T_END = 23.24527

    offsets = [(-1.5 * w, 0, "tol12", "p0 tol12", "#1f77b4", None),
               (-0.5 * w, 0, "tol13", "p0 tol13", "#aec7e8", None),
               (+0.5 * w, 15, "tol12", "p15 tol12", "#2ca02c", None),
               (+1.5 * w, 15, "tol13", "p15 tol13", "#98df8a", None)]

    for dx, ph, rt, lab, col, _ in offsets:
        vals = []
        locked_flags = []
        for a in arms_order:
            sub = df_full[(df_full["phase"] == ph) & (df_full["arm"] == a) & (df_full["rtag"] == rt)]
            if len(sub) == 0:
                vals.append(0.0)
                locked_flags.append(False)
            else:
                r = sub.iloc[0]
                if bool(r["unlocked"]) and np.isfinite(r["t_unlock_seg"]):
                    vals.append(float(r["t_unlock_seg"]) / 1000.0)
                    locked_flags.append(False)
                else:
                    vals.append(T_END)
                    locked_flags.append(True)
        bars = ax_d.bar(x + dx, vals, width=w, color=col, edgecolor="#333333", linewidth=0.5, label=lab)
        for bi, (bar, is_lk) in enumerate(zip(bars, locked_flags)):
            if is_lk:
                bar.set_hatch("///")
                ax_d.text(bar.get_x() + bar.get_width() / 2.0, T_END + 0.15, ">", ha="center", va="bottom", fontsize=7.5, fontweight="bold")

    ax_d.axhline(T_END, color="k", ls="--", lw=0.9, alpha=0.7, label="Run end 23.25 kyr (censored >)")
    ax_d.set_xticks(x)
    ax_d.set_xticklabels(arm_labels)
    ax_d.set_ylim(18.0, 24.4)
    ax_d.set_ylabel("Unlock Time $t_{\\mathrm{unlock}}$ (kyr)")
    ax_d.set_title("(d) Separate Full-Run (0 -> 1,500) Suite on Primary p0 & p15")
    ax_d.legend(loc="lower right", fontsize=7.3, ncol=2, framealpha=0.92)

    fig.suptitle(
        "Round 05 Stage 7 (Part 2, Neon Independent) — Primary Phases p0/p15, Late-Unlock Counterexamples & Full-Run Suite",
        fontsize=11.8, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    out_png = os.path.join(FIG_DIR, "fig2_s7_p2_primary_p0_p15.png")
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"Saved {out_png}", flush=True)


def make_fig3() -> None:
    df = pd.read_csv(os.path.join(DATA_DIR, "p2_late_paired_summary.csv"))

    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(14.4, 7.6), dpi=220, gridspec_kw={"width_ratios": [1.55, 1.0]})

    # Panel (a): Paired unlock delay across all 15 new phases (p0..p6, p8..p15) + calibration p7 separated
    phases_order = [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 15, 7]
    y_pos = np.arange(len(phases_order))
    y_labels = [f"p{p:02d} (primary)" if p in (0, 15) else (f"p{p:02d} (CAL ONLY)" if p == 7 else f"p{p:02d}") for p in phases_order]

    arm_styles = [
        ("w0", "w=0 (11:2 removed)", "#2ca02c", +0.24),
        ("w0p5", "w=0.5 (half 11:2)", "#ff7f0e", +0.08),
        ("ctrl_10to2_w0", "ctrl_10:2 (neighbor)", "#9467bd", -0.08),
        ("sham", "sham (off-res)", "#d62728", -0.24),
    ]

    ax_l.axvspan(-300, 300, color="#eeeeee", alpha=0.75, label="Tiny/Null zone (+/-300 yr)")
    ax_l.axvline(0.0, color="k", lw=0.9)
    ax_l.axvline(1500.0, color="#1b6b1b", ls="--", lw=1.1, label="Strong-delay line (+1,500 yr)")
    ax_l.axhline(14.5, color="#666666", ls=":", lw=1.1)

    for arm, lab, col, dy in arm_styles:
        first_leg = True
        for yi, p in enumerate(phases_order):
            src = f"own_p{p:02d}"
            sub = df[(df["source"] == src) & (df["arm"] == arm)]
            if len(sub) == 0:
                continue
            r = sub.iloc[0]
            for rt_col, cens_col, mkr, mfill in (("dt_12", "censor_12", "o", col), ("dt_13", "censor_13", "s", "white")):
                val = float(r[rt_col])
                cens = str(r[cens_col])
                if not np.isfinite(val):
                    continue
                if cens.startswith("lower_bound"):
                    mk = ">"
                elif cens.startswith("upper_bound"):
                    mk = "<"
                else:
                    mk = mkr
                ax_l.scatter(
                    val, yi + dy,
                    marker=mk, s=36 if mk in (">", "<") else 28,
                    facecolors=mfill if mk not in (">", "<") else (col if rt_col == "dt_12" else "white"),
                    edgecolors=col, linewidths=1.1,
                    label=lab if first_leg else None,
                    zorder=4,
                )
                first_leg = False

    ax_l.set_yticks(y_pos)
    ax_l.set_yticklabels(y_labels)
    ax_l.invert_yaxis()
    ax_l.set_xlim(-2550, 2950)
    ax_l.set_xlabel(r"Paired Unlock Delay $\Delta t = t_{\mathrm{unlock}}(\mathrm{arm}) - t_{\mathrm{unlock}}(\mathrm{base})$ (yr)")
    ax_l.set_title("(a) 16-Phase Paired Delay Map (filled = tol12, hollow = tol13; > = lower bound, < = upper bound)")
    ax_l.legend(loc="lower left", fontsize=7.6, framealpha=0.94)

    # Panel (b): Stacked category counts across the 15 NEW V1 phases (excluding calibration p7)
    own15 = df[(df["source"].str.startswith("own_p")) & (df["phase"] != 7)]
    arms_b = ["w0", "w0p5", "ctrl_10to2_w0", "sham"]
    arms_b_labels = ["w=0\n(11:2 off)", "w=0.5\n(half 11:2)", "ctrl 10:2\n(neighbor)", "sham\n(off-res)"]
    cats = [
        ("strong_delay", "Strong Delay (>= +1,500 yr)", "#1b7837"),
        ("moderate_delay", "Moderate Delay (+300..1,500 yr)", "#7fbf7b"),
        ("tiny_null", "Tiny / Null (|dt| < 300 yr)", "#cccccc"),
        ("tol_split", "Tolerance-Split / Undecidable", "#fdae61"),
        ("reversed", "Reversed (<= -300 yr)", "#d7191c"),
    ]

    x_b = np.arange(len(arms_b))
    bottom = np.zeros(len(arms_b))
    for ckey, clab, ccol in cats:
        counts = []
        for a in arms_b:
            sub = own15[own15["arm"] == a]["combined_cat"]
            if ckey == "tol_split":
                cnt = int(sub.str.startswith("tol_split").sum() + (sub == "undecidable").sum())
            else:
                cnt = int((sub == ckey).sum())
            counts.append(cnt)
        counts_arr = np.array(counts, dtype=float)
        bars = ax_r.bar(x_b, counts_arr, bottom=bottom, width=0.58, color=ccol, edgecolor="#333333", lw=0.6, label=clab)
        for xi, (cnt, btm) in enumerate(zip(counts, bottom)):
            if cnt > 0:
                ax_r.text(xi, btm + cnt / 2.0, f"{cnt}/15", ha="center", va="center", fontsize=8.5, fontweight="bold",
                          color="white" if ckey in ("strong_delay", "reversed") else "#111111")
        bottom += counts_arr

    ax_r.set_xticks(x_b)
    ax_r.set_xticklabels(arms_b_labels)
    ax_r.set_ylim(0, 20.6)
    ax_r.set_ylabel("Number of New V1 Phases (out of 15, excl. p7)")
    ax_r.set_title("(b) Phase-Generalization Outcome Distribution (N = 15 New Phases)")
    ax_r.legend(loc="upper center", ncol=2, fontsize=7.4, framealpha=0.95)
    ax_r.text(
        0.50, 0.77,
        "w=0: 15/15 delayed (sign-test p = 6.1e-5) | w=0.5: nonlinear threshold",
        transform=ax_r.transAxes, ha="center", va="center", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fffdf0", edgecolor="#cccccc"),
    )

    fig.suptitle(
        "Round 05 Stage 7 (Part 2, Neon Independent) — Multi-Phase Generalization of [11:2](2) Removal Across All 16 V1 Phases",
        fontsize=11.8, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out_png = os.path.join(FIG_DIR, "fig3_s7_p2_16phase_delay_map.png")
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"Saved {out_png}", flush=True)


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })
    make_fig2()
    make_fig3()


if __name__ == "__main__":
    main()
