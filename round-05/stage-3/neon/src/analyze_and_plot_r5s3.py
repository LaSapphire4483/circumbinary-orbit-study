"""
Round 05 Stage 3 (Neon Independent) — Publication Figures, Run Log, and Summary Tables.
"""

from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
S3_DIR = os.path.abspath(os.path.join(SRC_DIR, ".."))
S3_DATA = os.path.join(S3_DIR, "data")
S3_TS = os.path.join(S3_DATA, "timeseries")
S3_FIG = os.path.join(S3_DIR, "figures")
os.makedirs(S3_FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.8,
    "axes.labelsize": 10,
    "legend.fontsize": 8.0,
    "figure.dpi": 180,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def plot_fig1_taskB() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2))

    # Left: p=7 unwrapped theta across 1500/2000 WHFast and all 4 IAS15 / dt/2 controls
    def unwrap_shift(z):
        t = z["t_yr"]
        th1 = np.arctan2(z["Y"], z["X"])
        th = np.degrees(np.unwrap(np.arctan2(np.sin(2.0 * th1), np.cos(2.0 * th1))))
        i10 = int(np.argmin(np.abs(t - 10000.0)))
        return t / 1e3, th - th[i10]

    curves = [
        ("taskB_p7_whfast_seg1500.npz", "WHFast 1.25e-4, 1500 seg (temp)", "#2ca02c", "-", 1.6),
        ("taskB_p7_whfast_seg2000.npz", "WHFast 1.25e-4, 2000 seg (ONLY FLIP: sust!)", "#9467bd", "-", 2.2),
        ("taskB_b3_p7_ias15_seg1500.npz", "IAS15 1e-9, 1500 seg (temp)", "#1f77b4", "--", 1.7),
        ("taskB_b3_p7_ias15_seg2000.npz", "IAS15 1e-9, 2000 seg (temp)", "#17becf", "-.", 1.7),
        ("taskB_b3_p7_whfast_dt2_seg1500.npz", "WHFast dt/2, 1500 seg (temp)", "#ff7f0e", ":", 1.6),
        ("taskB_b3_p7_whfast_dt2_seg2000.npz", "WHFast dt/2, 2000 seg (temp)", "#d62728", "--", 1.4),
    ]
    for fn, lab, col, ls, lw in curves:
        z = np.load(os.path.join(S3_TS, fn))
        t_k, dth = unwrap_shift(z)
        ax1.plot(t_k, dth, color=col, ls=ls, lw=lw, label=lab)
    ax1.axvline(21.3, color="k", ls="--", lw=0.9, alpha=0.6)
    ax1.set_xlim(18.0, 23.4)
    ax1.set_ylim(-3800, 450)
    ax1.set_xlabel("Time (kyr)")
    ax1.set_ylabel("Unwrapped θ(t) − θ(10 kyr) (deg)")
    ax1.set_title("(A) 4.0 AU p=7: All 4 High-Accuracy Controls Stay Temporary")
    ax1.legend(loc="lower left", framealpha=0.94, fontsize=7.8)

    # Right: Independent shadow-orbit Lyapunov divergence (fixed 1500 kicks, dx0 = +-1e-10 AU)
    sh_specs = [
        (7, "shadow_plus1e10", "p=7 (+1e-10 AU)", "#d62728", "-"),
        (7, "shadow_minus1e10", "p=7 (−1e-10 AU)", "#ff7f0e", "--"),
        (0, "shadow_plus1e10", "p=0 (+1e-10 AU)", "#1f77b4", "-."),
        (15, "shadow_plus1e10", "p=15 (+1e-10 AU)", "#2ca02c", ":"),
    ]
    for pidx, vtag, lab, col, ls in sh_specs:
        z_ref = np.load(os.path.join(S3_TS, f"taskB_b3_p{pidx}_shadow_ref.npz"))
        z_cl = np.load(os.path.join(S3_TS, f"taskB_b3_p{pidx}_{vtag}.npz"))
        dr = np.hypot(z_cl["px"] - z_ref["px"], z_cl["py"] - z_ref["py"])
        amp = np.log10(np.maximum(dr, 1e-16) / 1e-10)
        ax2.plot(z_ref["t_yr"] / 1e3, amp, color=col, ls=ls, lw=1.7, label=lab)
    ax2.axhline(9.78, color="k", ls=":", lw=1.0, alpha=0.65, label="Orbital diameter 2a_p (~0.6 AU, 10^9.8×)")
    ax2.set_xlim(0.0, 23.4)
    ax2.set_ylim(-0.5, 11.2)
    ax2.set_xlabel("Time (kyr)")
    ax2.set_ylabel("Shadow Amplification log₁₀(δr(t) / 10⁻¹⁰ AU)")
    ax2.set_title("(B) Fixed-1500-Kick Shadow Divergence Proves Physical Chaos")
    ax2.legend(loc="lower right", framealpha=0.94, fontsize=8.0)
    ax2.text(
        0.03, 0.80,
        "Independent of kick schedule:\nδx₀ = ±10⁻¹⁰ AU amplifies 10⁹·⁵–10⁹·⁷×\nto ~0.5 AU BEFORE 21 kyr unlocking!",
        transform=ax2.transAxes, fontsize=8.0, fontweight="bold", color="#8b0000",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff4f4", edgecolor="#d62728", alpha=0.95),
    )

    fig.tight_layout()
    fig.savefig(os.path.join(S3_FIG, "fig1_taskB_separation_and_chaos.png"))
    plt.close(fig)


def plot_fig2_taskC_and_D1() -> None:
    df_c = pd.read_csv(os.path.join(S3_DATA, "taskC_spike_64runs.csv"))
    df_raw = pd.read_csv(os.path.join(S3_DATA, "taskD_d1_raw_subsampling.csv"))
    df_mean = pd.read_csv(os.path.join(S3_DATA, "taskD_d1_mean_angles.csv"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2))

    # Left: Task C single-spike 4 rules (all 16/16 sustained, 0.000e+00 match with Codex peak.csv)
    r_styles = [
        ("baseline", "Baseline (w=0.8233, mean 0.2038, 16/16 sust)", "#e45756", "o-"),
        ("linear_e2", "Linear in e² (w=0.8052*, mean 0.2150, 16/16 sust)", "#ff7f0e", "s--"),
        ("flat_e020", "Flat e=0.20 (w=0.7984, mean 0.2283, 16/16 sust)", "#4c78a8", "^-."),
        ("linear_ab", "Linear in a_b (w=0.7965, mean 0.2319, 16/16 sust)", "#2ca02c", "D:"),
    ]
    for rname, lab, col, sty in r_styles:
        g = df_c[df_c["rule"] == rname].sort_values("phase_idx")
        ax1.plot(g["phase_idx"], g["e_final"], sty, color=col, lw=1.6, ms=5.0, label=lab)
    ax1.axhline(0.225, color="k", ls="--", lw=0.9, alpha=0.55)
    ax1.text(
        0.02, 0.04,
        "Exact 0.000e+00 match vs Codex peak.csv across all 64 runs.\nRemoving spike raises e_final (+0.011 to +0.028) but keeps 16/16 locked.\n*e=0.25 knot flagged: res_e = 1.155e-2 (sensitivity test only).",
        transform=ax1.transAxes, fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f4f8ff", edgecolor="#4c78a8", alpha=0.95),
    )
    ax1.set_xticks(range(16))
    ax1.set_ylim(0.165, 0.268)
    ax1.set_xlabel("Phase Index (4.0 AU)")
    ax1.set_ylabel("M2 Terminal Eccentricity e_final")
    ax1.set_title("(A) Task C: Single-Spike Removal Cannot Fix M2 16/16 Lock Error")
    ax1.legend(loc="upper right", fontsize=7.6, framealpha=0.94)

    # Right: Task D.1 raw osculating unwrap(psi) aliasing vs Gaussian nonsingular mean convergence
    x_raw = np.arange(len(df_raw))
    bars = ax2.bar(x_raw, df_raw["raw_psi_net_cycles"], width=0.55, color="#e45756", alpha=0.82, edgecolor="k", lw=0.8, label="Raw osculating unwrap(ψ) [ALIASED]")
    ax2.axhline(-37.283, color="#1f77b4", lw=2.4, ls="--", label="Nonsingular Gaussian mean (σ=0.1/0.2/0.4 yr): −37.283 cycles")
    ax2.axhline(0.0, color="k", lw=0.7)
    for b, val in zip(bars, df_raw["raw_psi_net_cycles"]):
        y_off = 90 if val >= 0 else -180
        ax2.text(b.get_x() + b.get_width() / 2, val + y_off, f"{val:+.0f}", ha="center", va="bottom" if val >= 0 else "top", fontsize=8.0, fontweight="bold")
    ax2.set_xticks(x_raw)
    ax2.set_xticklabels([f"dt={v:g} yr" for v in df_raw["dt_yr"]])
    ax2.set_ylim(-850, 3250)
    ax2.set_ylabel("Net Inner Angle ψ Winding (cycles, 2800–3100 yr)")
    ax2.set_title("(B) Task D.1 (4.3 AU p=0): Low-e Aliasing vs Mean-Angle Convergence")
    ax2.legend(loc="upper left", fontsize=7.8, framealpha=0.94)
    ax2.text(
        0.03, 0.56,
        "Raw e_min = 1.4×10⁻⁵ (600 pts e < 0.002)\nviolates Itoh |Δφ| < π → raw counts diverge!\nMean ψ converges to −37.283 cycles\n(min 50-yr span 5.54 cyc, 0 reversals;\nCodex zoom.csv: −37.237 cycles).",
        transform=ax2.transAxes, fontsize=7.7,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f4f8ff", edgecolor="#1f77b4", alpha=0.95),
    )

    fig.tight_layout()
    fig.savefig(os.path.join(S3_FIG, "fig2_taskC_spike_and_taskD1_aliasing.png"))
    plt.close(fig)


def plot_fig3_taskD2_and_D3() -> None:
    df_cj = pd.read_csv(os.path.join(S3_DATA, "taskD_d3_matched_cj_4phase.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2))

    # Left: Task D.2 4.0 AU p=0, 7, 15 (1500 kicks) + p=15 (2000 kicks) late inner psi & outer theta (2-panel inset-like split via twinx? Better: plot theta & psi normalized/cleanly or two stacked axes? Let's use clean dual-axis or subplot spec!)
    plt.close(fig)
    fig = plt.figure(figsize=(13.8, 5.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], hspace=0.14, wspace=0.25)
    ax_psi = fig.add_subplot(gs[0, 0])
    ax_th = fig.add_subplot(gs[1, 0], sharex=ax_psi)
    ax_cj = fig.add_subplot(gs[:, 1])

    d2_specs = [
        ("taskD_d2_p0_seg1500.npz", "p=0 (1500 seg, bin lag 0 yr)", "#1f77b4", "-"),
        ("taskD_d2_p7_seg1500.npz", "p=7 (1500 seg, bin lag −200 yr)", "#2ca02c", "-"),
        ("taskD_d2_p15_seg1500.npz", "p=15 (1500 seg, bin lag +200 yr)", "#d62728", "-"),
        ("taskD_d2_p15_seg2000.npz", "p=15 (2000 seg, bin lag +400 yr)", "#ff7f0e", "--"),
    ]
    for fn, lab, col, ls in d2_specs:
        z = np.load(os.path.join(S3_TS, fn))
        t = z["t_yr"]
        m = t >= 20500.0
        tm = t[m] / 1e3
        psi_c = (z["psi_deg"][m] - z["psi_deg"][m][0]) / 360.0
        th_c = (z["theta_deg"][m] - z["theta_deg"][m][0]) / 360.0
        ax_psi.plot(tm, psi_c, color=col, ls=ls, lw=1.6, label=lab)
        ax_th.plot(tm, th_c, color=col, ls=ls, lw=1.6)

    ax_psi.set_ylabel("Inner ψ(t) (turns)")
    ax_psi.set_title("(A) Task D.2 (4.0 AU): Timing Lag Varies With Trajectory & Definition")
    ax_psi.legend(loc="lower right", fontsize=7.4, framealpha=0.94)
    plt.setp(ax_psi.get_xticklabels(), visible=False)

    ax_th.set_ylabel("Outer θ(t) (turns)")
    ax_th.set_xlabel("Time (kyr)")
    ax_th.text(
        0.02, 0.08,
        "p=15 lag: 800 yr (Codex) → 200 yr (1500) / 400 yr (2000);\np=7 unlocks BEFORE ψ turns negative (−200 yr)!",
        transform=ax_th.transAxes, fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fff8ee", edgecolor="#ff7f0e", alpha=0.95),
    )

    # Right: Task D.3 exact matched-C_J static 4-phase control (refutes Codex C_J-drift objection!)
    radii_ord = ["ref_inner_nonres", "target_11to2", "ref_outer_nonres"]
    r_lab = ["ref_inner\n0.1008 AU", "target 11:2\n0.099606 AU", "ref_outer\n0.0984 AU"]
    x = np.arange(3)
    w_bar = 0.34
    sp175, sp200 = [], []
    for r in radii_ord:
        for ev, lst in [(0.175, sp175), (0.200, sp200)]:
            g = df_cj[(df_cj["radius_label"] == r) & np.isclose(df_cj["e_target"], ev)]
            lst.append(float(g["w_fft_hann"].max() - g["w_fft_hann"].min()))

    b1 = ax_cj.bar(x - w_bar / 2, sp175, width=w_bar, color="#4c78a8", edgecolor="k", lw=0.8, label="e = 0.175 (max|ΔC_J| ≤ 4.6×10⁻¹³)")
    b2 = ax_cj.bar(x + w_bar / 2, sp200, width=w_bar, color="#e45756", edgecolor="k", lw=0.8, label="e = 0.200 (max|ΔC_J| ≤ 4.6×10⁻¹³)")
    ax_cj.set_yscale("log")
    ax_cj.set_ylim(5e-5, 0.70)
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax_cj.text(bar.get_x() + bar.get_width() / 2, h * 1.20, f"{h:.5f}", ha="center", va="bottom", fontsize=7.5)
    ax_cj.set_xticks(x)
    ax_cj.set_xticklabels(r_lab)
    ax_cj.set_ylabel("Matched-C_J 4-Phase Precession Spread Δω (rad/yr)")
    ax_cj.set_title("(B) Task D.3 (4.3 AU Static): Exact Fixed-C_J Splitting (43×–254×)")
    ax_cj.legend(loc="lower right", fontsize=7.6, framealpha=0.94)
    ax_cj.text(
        0.50, 0.84,
        "Refutes Codex C_J-drift critique on static slice:\nAt identical C_J (to 10⁻¹³), 11:2 splitting INCREASES\nto 0.02152 (179×) & 0.06089 rad/yr (43×–254×)!",
        transform=ax_cj.transAxes, ha="center", fontsize=7.8, fontweight="bold", color="#8b0000",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff0f0", edgecolor="#b22222", alpha=0.96),
    )

    fig.subplots_adjust(left=0.07, right=0.98, top=0.92, bottom=0.12)
    fig.savefig(os.path.join(S3_FIG, "fig3_taskD2_timing_and_D3_matched_cj.png"))
    plt.close(fig)


def write_run_log() -> None:
    metas = {}
    for fn in ("taskB_b2_meta.json", "taskB_b3_meta.json", "taskC_vs_codex_peak.json", "taskD_d1_summary.json", "taskD_d2_meta.json", "taskD_d3_meta.json"):
        p = os.path.join(S3_DATA, fn)
        if os.path.exists(p):
            with open(p) as f:
                metas[fn] = json.load(f)
    wall_map = {k: float(v.get("wall_sec", 0.0)) for k, v in metas.items()}
    total_sec = sum(wall_map.values())
    run_log = {
        "stage": "Round-05-Stage-3-Neon-Independent",
        "prereg_version": "v1.0-r5s3-neon-prereg",
        "baseline_commit": "1f7931ede54d0733a30119cff8d757476959a58a",
        "budget_cap_min": 20.0,
        "early_stop_margin_min": 3.0,
        "actual_wall_sec": total_sec,
        "actual_wall_min": total_sec / 60.0,
        "budget_within_cap": bool(total_sec / 60.0 <= 20.0),
        "unrun_items": [],
        "failures_and_fixes_logged": [
            {
                "script": "run_taskC_spike.py",
                "issue": "Post-run comparison block looked for column 'e_final' whereas Codex peak.csv named it 'end' (all 64 ODE runs completed and saved cleanly prior to comparison).",
                "resolution": "Preserved sealed run_taskC_spike.py untouched and ran exact row-by-row comparison saving taskC_vs_codex_peak.json (0.000e+00 max diff across all 64 runs).",
            },
            {
                "script": "run_taskD_11to2.py (Part D3)",
                "issue": "vy_from_cj used the '+' quadratic root (n_b*x + sqrt(disc) ~ 111 AU/yr, unbound) instead of the physical circumbinary '-' root (v_y < n_b*x), causing 24/24 disruptions.",
                "resolution": "Preserved sealed run_taskD_11to2.py untouched and executed standalone run_taskD3_matched_cj.py with the physical '-' root (max|ΔC_J| <= 4.55e-13).",
            },
        ],
        "stage_timings_sec": wall_map,
    }
    with open(os.path.join(S3_DATA, "run_log_r5s3.json"), "w") as f:
        json.dump(run_log, f, indent=2)
    print(f"Generated 3 Stage 3 figures and run_log_r5s3.json (total {total_sec/60.0:.2f} min).")


if __name__ == "__main__":
    plot_fig1_taskB()
    plot_fig2_taskC_and_D1()
    plot_fig3_taskD2_and_D3()
    write_run_log()
