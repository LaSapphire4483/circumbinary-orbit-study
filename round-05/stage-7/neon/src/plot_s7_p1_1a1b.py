"""
Round 05 Stage 7 (Part 1, Neon Independent) — Publication-Grade 4-Panel Diagnostic Figure for 1A + 1B.

Generates:
  figures/fig1_s7_p1_late_unlock_and_whfast_clock.png
"""

from __future__ import annotations

import json
import math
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
STATES_DIR = os.path.join(DATA_DIR, "p1a_states")
FIG_DIR = os.path.join(S7_DIR, "figures")
REPO_ROOT = os.path.abspath(os.path.join(S7_DIR, "..", "..", ".."))

if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

from run_s7_p1a_late_unlock import analyze_full_history, extract_elements_from_states  # noqa: E402


def main() -> None:
    os.makedirs(FIG_DIR, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    coarse = np.load(os.path.join(REPO_ROOT, "round-05", "stage-6", "codex", "inputs", "coarse.npz"))
    pre_s = coarse["states"][:, :4, :].astype(np.float64)
    pre_t = coarse["t"].astype(np.float64)
    off12_ref = np.load(os.path.join(REPO_ROOT, "round-05", "stage-6", "cross-review", "replays", "coarse_off_12.npz"))

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.2), dpi=220)
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # --- Panel (a): Part 1A.1 + 1A.3 Long-range arrival sensitivity on Archive A (coarse) ---
    curves_a = [
        ("Codex saved off12 (unlock 23,121 yr)", off12_ref["states"], off12_ref["time"], "#d62728", "-", 1.9),
        ("Neon s6ref base tol12 (unlock 21,045 yr)", np.load(os.path.join(STATES_DIR, "s6ref_coarse_base_tol12.npz"))["states"],
         np.load(os.path.join(STATES_DIR, "s6ref_coarse_base_tol12.npz"))["time"], "#1f77b4", "--", 1.5),
        ("Neon s6ref off tol12 (locked)", np.load(os.path.join(STATES_DIR, "s6ref_coarse_off_tol12.npz"))["states"],
         np.load(os.path.join(STATES_DIR, "s6ref_coarse_off_tol12.npz"))["time"], "#2ca02c", "-", 1.6),
        ("Neon s6ref off tol13 (locked)", np.load(os.path.join(STATES_DIR, "s6ref_coarse_off_tol13.npz"))["states"],
         np.load(os.path.join(STATES_DIR, "s6ref_coarse_off_tol13.npz"))["time"], "#9467bd", "-.", 1.4),
        ("Neon fixed-driver RK8 off (dlam_b=0, locked)", np.load(os.path.join(STATES_DIR, "fix8e4_coarse_off_fix.npz"))["states"],
         np.load(os.path.join(STATES_DIR, "fix8e4_coarse_off_fix.npz"))["time"], "#ff7f0e", ":", 1.8),
    ]
    for label, st, tm, col, ls, lw in curves_a:
        an = analyze_full_history(pre_s, pre_t, st.astype(np.float64), tm.astype(np.float64))
        t_kyr = an["full_t"][1230:] / 1000.0
        dth = an["dtheta_deg"][1230:]
        ax_a.plot(t_kyr, dth, label=label, color=col, ls=ls, lw=lw)

    ax_a.axhline(180.0, color="k", ls="--", lw=0.9, alpha=0.7)
    ax_a.axhline(-180.0, color="k", ls="--", lw=0.9, alpha=0.7)
    ax_a.set_xlim(19.05, 23.28)
    ax_a.set_ylim(-240.0, 720.0)
    ax_a.set_xlabel("Time $t$ (kyr)")
    ax_a.set_ylabel(r"Evection Angle $\Delta\theta$ (deg)")
    ax_a.set_title("(a) Part 1A.1/1A.3: Long-Range Arrival Sensitivity (seg 1,230 -> 1,500)")
    ax_a.legend(loc="upper left", framealpha=0.92)
    ax_a.text(
        0.98, 0.05,
        "Identical C source; seg 1,231 diff = 6.9e-11 AU\nAll 14 local-VM off runs stay locked to 23.25 kyr",
        transform=ax_a.transAxes, ha="right", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.88, edgecolor="#cccccc"),
    )

    # --- Panel (b): Part 1A.2 Local dense restart from coarse_off_12.npz states[258] (seg 1,488 -> 1,500) ---
    df_loc = pd.read_csv(os.path.join(DATA_DIR, "p1a_local_dense.csv"))
    d12 = np.load(os.path.join(STATES_DIR, "local_off12_s1488_tol12.npz"))
    el_c = extract_elements_from_states(d12["can_states_eval"])
    el_p = extract_elements_from_states(d12["phys_states_eval"])
    off12_an = analyze_full_history(pre_s, pre_t, off12_ref["states"].astype(np.float64), off12_ref["time"].astype(np.float64))
    dth0_1488 = float(off12_an["dtheta_deg"][1488])

    b_mask = (d12["eval_idxs"] % 1600 == 0)
    t_b = d12["t_dense"][d12["eval_idxs"][b_mask]]
    th_c_b = np.degrees(np.unwrap(el_c["theta_wrap"][b_mask]))
    th_p_b = np.degrees(np.unwrap(el_p["theta_wrap"][b_mask]))
    th_c_b = th_c_b - th_c_b[0] + dth0_1488
    th_p_b = th_p_b - th_p_b[0] + dth0_1488

    loc12 = df_loc[df_loc["rtag"] == "tol12"]
    loc13 = df_loc[df_loc["rtag"] == "tol13"]

    ax_b.axvspan(23129.0 - 15.5, 23129.0 + 15.5, color="#ffe5b4", alpha=0.55, label="Frozen gate: 23,129 +/- 15.5 yr")
    ax_b.axvline(23129.0, color="#b8860b", ls=":", lw=1.1)
    ax_b.plot(loc12["t_mid"], loc12["dtheta_hann_deg"], "o-", color="#d62728", lw=2.0, ms=4.5, label="Hann-smoothed tol12 (cross 23,118.2 yr)")
    ax_b.plot(loc13["t_mid"], loc13["dtheta_hann_deg"], "s--", color="#1f77b4", lw=1.4, ms=3.8, label="Hann-smoothed tol13 (cross 23,118.2 yr)")
    ax_b.plot(t_b, th_c_b, "^:", color="#2ca02c", lw=1.1, ms=3.8, alpha=0.85, label="Seg-boundary canonical p (23,121.3 yr)")
    ax_b.plot(t_b, th_p_b, "x:", color="#555555", lw=1.0, ms=4.2, alpha=0.85, label="Seg-boundary physical dq/dt (same seg)")
    ax_b.axhline(180.0, color="k", ls="--", lw=0.9, alpha=0.7)
    ax_b.set_xlim(23055.0, 23248.0)
    ax_b.set_xlabel("Time $t$ (yr)")
    ax_b.set_ylabel(r"Evection Angle $\Delta\theta$ (deg)")
    ax_b.set_title("(b) Part 1A.2: Local Dense Restart (seg 1,488 -> 1,500) — PASS")
    ax_b.legend(loc="upper left", framealpha=0.92)
    ax_b.text(
        0.98, 0.05,
        "guard_hits = 0, e_max = 0.4260 < 0.44\nLocal unlock reproduced at both tol12 & tol13",
        transform=ax_b.transAxes, ha="right", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.88, edgecolor="#cccccc"),
    )

    # --- Panel (c): Part 1B Four-clock error audit across 250 checkpoints ---
    df_250 = pd.read_csv(os.path.join(DATA_DIR, "p1b_whfast_250checkpoints_rt.csv"))
    df_six = pd.read_csv(os.path.join(DATA_DIR, "p1b_six_checkpoints.csv"))
    ias_six = df_six[df_six["run"] == "kepler_ias15_rt"]

    ax_c.semilogy(df_250["seg"], df_250["err_t_target"], color="#bbbbbb", lw=1.1, label="t_target (Stage 5 FAIL: max 2.67e-4)")
    ax_c.semilogy(df_250["seg"], df_250["err_sim_t"], color="#ff7f0e", lw=1.2, alpha=0.85, label="sim.t (Stage 6: max 1.53e-4)")
    ax_c.semilogy(df_250["seg"], df_250["err_t_est"], color="#d62728", lw=1.4, label="round(sim.t/dt)*dt (Stage 6 FAIL: 1.80e-4)")
    ax_c.semilogy(df_250["seg"], df_250["err_t_counted"], color="#1f77b4", lw=1.7, label="sim.steps_done*dt (Stage 7 PASS: 6.38e-8)")
    ax_c.semilogy(ias_six["seg"], ias_six["err_t_target"], "D", color="#2ca02c", ms=5.0, label="kepler_ias15 t_target (PASS: 1.03e-8)")
    ax_c.axhline(1e-6, color="k", ls="--", lw=1.0, label="Frozen Gate (1e-6)")
    ax_c.axvline(960, color="#d62728", ls=":", lw=1.0, alpha=0.8)
    ax_c.text(972, 2.5e-6, "seg 960:\nfirst -1 undercount", color="#b01818", fontsize=7.8)
    ax_c.set_xlim(0, 1520)
    ax_c.set_ylim(1e-10, 1e-3)
    ax_c.set_xlabel("Segment Index (every 6 segments, 250 checkpoints)")
    ax_c.set_ylabel(r"$|L_6 - L_{\mathrm{analytic}}(t_{\mathrm{clock}})|$")
    ax_c.set_title("(c) Part 1B: Four-Clock Kepler Tangent Audit (REBOUND 5.2.5)")
    ax_c.legend(loc="lower right", framealpha=0.92, fontsize=7.5)

    # --- Panel (d): Part 1B Float64 sim.t drift and delta_N transition ---
    drift_steps = (df_250["sim_t"] - df_250["t_counted"]) / 1.25e-4
    ax_d.plot(df_250["seg"], drift_steps, color="#1f77b4", lw=1.7, label=r"Clock drift $(\mathrm{sim.t} - N_{\mathrm{true}}\Delta t)/\Delta t$")
    ax_d.axhline(-0.5, color="#d62728", ls="--", lw=1.0, label="Rounding flip threshold (-0.5 step)")
    ax_d.step(df_250["seg"], df_250["delta_N"], where="mid", color="#d62728", lw=1.6, label=r"$\Delta N = \mathrm{round}(\mathrm{sim.t}/\Delta t) - \mathrm{steps\_done}$")
    ax_d.axvline(960, color="#d62728", ls=":", lw=1.0, alpha=0.8)
    ax_d.axvline(1224, color="#2ca02c", ls=":", lw=1.0, alpha=0.8)
    ax_d.text(1210, -0.18, "seg 1,224:\nsteps_done=151,745,123\nn_est=151,745,122 (-1)", color="#1b6b1b", fontsize=7.8, ha="right",
              bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.85, edgecolor="#cccccc"))
    ax_d.set_xlim(0, 1520)
    ax_d.set_ylim(-1.25, 0.20)
    ax_d.set_xlabel("Segment Index (250 checkpoints)")
    ax_d.set_ylabel("Discrepancy (in WHFast steps $\\Delta t = 1.25\\times 10^{-4}$ yr)")
    ax_d.set_title("(d) Part 1B: Float64 Accumulation Drift Causing 91/250 Undercounts")
    ax_d.legend(loc="lower left", framealpha=0.92, fontsize=7.8)

    fig.suptitle(
        "Round 05 Stage 7 (Part 1: 1A + 1B, Neon Independent) — Late-Unlock Counterexample & WHFast Direct Step-Count Audit",
        fontsize=12.0, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    out_png = os.path.join(FIG_DIR, "fig1_s7_p1_late_unlock_and_whfast_clock.png")
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"Saved {out_png}", flush=True)


if __name__ == "__main__":
    main()
