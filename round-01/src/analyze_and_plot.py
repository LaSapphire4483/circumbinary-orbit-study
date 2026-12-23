"""
Analysis & Publication-Quality Figure Generator for Round 01: Circumbinary Orbit Study.

Reads CSV outputs in round-01/data/ and produces:
  - round-01/figures/fig1_validation_convergence.png
  - round-01/figures/fig2_baseline_eccentricity_curves.png
  - round-01/figures/fig3_ab_regime_map.png
  - round-01/figures/fig4_inclination_and_laplace_transition.png
  - round-01/figures/fig5_counterexamples_and_extensions.png
  - round-01/data/summary_tables.txt (human-readable verified numerical summary for report)
"""

from __future__ import annotations

import os
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Configure Chinese font cleanly
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "WenQuanYi Zen Hei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 180
plt.rcParams["savefig.dpi"] = 220
plt.rcParams["axes.grid"] = True
plt.rcParams["grid.alpha"] = 0.28
plt.rcParams["grid.linestyle"] = "--"

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT_DIR, "data")
TS_DIR = os.path.join(DATA_DIR, "timeseries")
FIG_DIR = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def load_ts(run_id: str) -> pd.DataFrame:
    return pd.read_csv(os.path.join(TS_DIR, f"{run_id}.csv"))


def make_fig1_validation() -> None:
    df_val = pd.read_csv(os.path.join(DATA_DIR, "validation_results.csv"))
    df_ias = pd.read_csv(os.path.join(DATA_DIR, "convergence_ias15_bin65.csv"))
    df_wh = pd.read_csv(os.path.join(DATA_DIR, "convergence_whfast_bin65.csv"))
    df_hier = pd.read_csv(os.path.join(DATA_DIR, "model_hierarchy_bin65_60kyr.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))

    # (a) IAS15 tolerance convergence
    ax = axes[0, 0]
    ax.semilogy(df_ias["t_yr"] / 1e3, np.maximum(df_ias["diff_1e-7_vs_1e-11"], 1e-16),
                label=r"IAS15 $\epsilon=10^{-7}$ vs $10^{-11}$", color="#d95f02", lw=1.2, alpha=0.85)
    ax.semilogy(df_ias["t_yr"] / 1e3, np.maximum(df_ias["diff_1e-9_vs_1e-11"], 1e-16),
                label=r"IAS15 $\epsilon=10^{-9}$ vs $10^{-11}$", color="#1b9e77", lw=1.2, alpha=0.9)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel(r"瞬时偏心率轨迹差 $|\Delta e(t)|$")
    ax.set_title("(a) 双星 65° 四体直接积分：IAS15 容差收敛（10 kyr）")
    ax.set_ylim(1e-16, 1e-8)
    ax.legend(loc="lower right", fontsize=9)

    # (b) WHFast step-halving convergence
    ax = axes[0, 1]
    for col, lbl, clr in [
        ("diff_dt_2.0e-03", r"WHFast $\Delta t=2\times 10^{-3}\,\mathrm{yr}$", "#e7298a"),
        ("diff_dt_1.0e-03", r"WHFast $\Delta t=1\times 10^{-3}\,\mathrm{yr}$", "#7570b3"),
        ("diff_dt_5.0e-04", r"WHFast $\Delta t=5\times 10^{-4}\,\mathrm{yr}$", "#1b9e77"),
    ]:
        ax.semilogy(df_wh["t_yr"] / 1e3, np.maximum(df_wh[col], 1e-16), label=lbl, color=clr, lw=1.1, alpha=0.85)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel(r"与 IAS15 ($\epsilon=10^{-11}$) 之差 $|\Delta e(t)|$")
    ax.set_title("(b) 层级雅可比 WHFast 步长减半检验（2 kyr）")
    ax.set_ylim(1e-10, 1e-3)
    ax.legend(loc="lower right", fontsize=8.5)

    # (c) Three-tier model hierarchy over 60 kyr
    ax = axes[1, 0]
    ax.plot(df_hier["t_yr"] / 1e3, df_hier["e_4body_dt5e-4"], color="#9ecae1", lw=0.7, alpha=0.75, label="全四体 N 体原始曲线 (WHFast)")
    ax.plot(df_hier["t_yr"] / 1e3, df_hier["e_4body_smooth"], color="#08519c", lw=1.6, label="全四体 N 体 100 yr 平滑")
    ax.plot(df_hier["t_yr"] / 1e3, df_hier["e_binary_j2_smooth"], color="#d95f02", lw=1.4, ls="--", label="混合 N 体+$J_2$ (IAS15, 100 yr 平滑)")
    ax.plot(df_hier["t_yr"] / 1e3, df_hier["e_secular_prec"], color="#1b9e77", lw=1.5, ls=":", label="双平均四极矩长期模型 (含进动)")
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("内测试行星偏心率 $e_p$")
    ax.set_title(r"(c) 三层模型交叉校验（双星 $a_b=0.1\,\mathrm{AU}, i_{\mathrm{out}}=65^\circ$, 60 kyr）")
    ax.set_ylim(0.015, 0.023)
    ax.legend(loc="lower left", fontsize=8.5)

    # (d) Test-particle invariant & reversibility summary bar chart
    ax = axes[1, 1]
    checks = [
        ("V1 单星解析解\n$|\\Delta e|$ (10 kyr)", df_val.loc[df_val["check_id"]=="V1_analytical_kepler_10kyr", "metric_primary_val"].values[0]),
        ("V2a 双星雅可比常数\nIAS15 (5 kyr)", df_val.loc[df_val["check_id"]=="V2a_binary_no_outer_jacobi_ias15_5kyr", "tp_conserved_err_rel"].values[0]),
        ("V2b 双星雅可比常数\nWHFast (60 kyr)", df_val.loc[df_val["check_id"]=="V2b_binary_no_outer_jacobi_whfast_60kyr", "tp_conserved_err_rel"].values[0]),
        ("V3 单星65° 3D雅可比\nIAS15 (60 kyr)", df_val.loc[df_val["check_id"]=="V3_single_65deg_3D_jacobi_60kyr", "tp_conserved_err_rel"].values[0]),
        ("V6 全四体时间可逆\n$|\\Delta e|$ (2 kyr)", df_val.loc[df_val["check_id"]=="V6_time_reversibility_bin65_2kyr", "metric_primary_val"].values[0]),
        ("V7a 全四体60 kyr\n步长减半 $|\\Delta e_{\\max}|$", df_val.loc[df_val["check_id"]=="V7a_binary_65deg_whfast_step_halving_60kyr", "metric_primary_val"].values[0]),
    ]
    labels = [c[0] for c in checks]
    vals = [max(c[1], 1e-16) for c in checks]
    colors = ["#2b8cbe", "#2b8cbe", "#7570b3", "#2b8cbe", "#1b9e77", "#d95f02"]
    bars = ax.barh(range(len(labels)), vals, color=colors, alpha=0.85, edgecolor="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(1e-16, 1e-5)
    ax.set_xlabel("测试粒子专属数值误差（对数坐标）")
    ax.set_title("(d) 测试粒子误差与守恒量独立校验汇总")
    for bar, v in zip(bars, vals):
        ax.text(v * 1.4, bar.get_y() + bar.get_height()/2, f"{v:.1e}", va="center", fontsize=8)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_validation_convergence.png"))
    plt.close(fig)


def make_fig2_baseline(df_res: pd.DataFrame) -> None:
    b1 = load_ts("B01_single_no_outer")
    b2 = load_ts("B02_binary_no_outer")
    b3 = load_ts("B03_single_inc0")
    b4 = load_ts("B04_binary_inc0")
    b5 = load_ts("B05_single_inc65")
    b6 = load_ts("B06_binary_inc65")
    df_lt = pd.read_csv(os.path.join(DATA_DIR, "secular_longterm_500kyr.csv"))
    lt60 = df_lt[df_lt["t_yr"] <= 60000.0]

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5))

    # (a) Full 60 kyr comparison (Single 65 deg vs Binary 65 deg vs controls)
    ax = axes[0, 0]
    ax.plot(b5["t_yr"] / 1e3, b5["e_osc"], color="#d62728", lw=1.1, alpha=0.85, label=r"单星 $i_{\mathrm{out}}=65^\circ$（全 N 体，原始）")
    ax.plot(lt60["t_yr"] / 1e3, lt60["e_single_65"], color="#111111", lw=1.1, ls="--", alpha=0.8, label=r"单星 $65^\circ$（四极矩长期理论）")
    ax.plot(b6["t_yr"] / 1e3, b6["e_osc"], color="#1f77b4", lw=1.4, label=r"双星 $a_b=0.1\,\mathrm{AU}, i_{\mathrm{out}}=65^\circ$（全四体）")
    ax.plot(b3["t_yr"] / 1e3, b3["e_osc"], color="#2ca02c", lw=1.0, ls=":", label=r"单星 $i_{\mathrm{out}}=0^\circ$")
    ax.axhline(0.10, color="gray", ls="-.", lw=0.9, label="近圆判据阈值 $e=0.10$")
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("质心瞬时偏心率 $e_p(t)$")
    ax.set_title("(a) 基准 60 kyr 演化：单星组剧烈 ZLK 振荡 vs 双星组完全抑制")
    ax.set_ylim(-0.02, 0.92)
    ax.legend(loc="upper right", fontsize=8.3)

    # (b) Zoomed-in low-eccentricity panel showing raw + 100 yr smoothed curves
    ax = axes[0, 1]
    ax.plot(b6["t_yr"] / 1e3, b6["e_osc"], color="#a6cee3", lw=0.6, alpha=0.7, label=r"双星 $65^\circ$ 原始曲线")
    ax.plot(b6["t_yr"] / 1e3, b6["e_smooth"], color="#1f78b4", lw=1.6, label=r"双星 $65^\circ$ 100 yr 平滑")
    ax.plot(b4["t_yr"] / 1e3, b4["e_osc"], color="#b2df8a", lw=0.6, alpha=0.65, label=r"双星 $0^\circ$ 原始曲线")
    ax.plot(b4["t_yr"] / 1e3, b4["e_smooth"], color="#33a02c", lw=1.4, ls="--", label=r"双星 $0^\circ$ 100 yr 平滑")
    ax.plot(b3["t_yr"] / 1e3, b3["e_osc"], color="#ff7f00", lw=1.1, alpha=0.9, label=r"单星 $0^\circ$ 原始曲线")
    ax.plot(b1["t_yr"] / 1e3, b1["e_osc"], color="#333333", lw=1.0, ls=":", label=r"单星无外行星（$e\equiv 0.02$）")
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("质心瞬时偏心率 $e_p(t)$")
    ax.set_title("(b) 低偏心率放大图：原始短周期波动与 100 yr 滑动平均对比")
    ax.set_ylim(0.0155, 0.0230)
    ax.legend(loc="lower left", fontsize=8, ncol=2)

    # (c) Early high-cadence zoom [0, 1.5 yr] resolving binary synodic & planetary orbital oscillations
    ax = axes[1, 0]
    m1 = b1["t_yr"] <= 1.5
    m2 = b2["t_yr"] <= 1.5
    m4 = b4["t_yr"] <= 1.5
    m6 = b6["t_yr"] <= 1.5
    m3 = b3["t_yr"] <= 1.5
    ax.plot(b2.loc[m2, "t_yr"], b2.loc[m2, "e_osc"], color="#6a3d9a", lw=1.1, label="双星无外行星（仅双星四极+会合项）")
    ax.plot(b6.loc[m6, "t_yr"], b6.loc[m6, "e_osc"], color="#1f78b4", lw=1.1, ls="--", label=r"双星 $i_{\mathrm{out}}=65^\circ$")
    ax.plot(b4.loc[m4, "t_yr"], b4.loc[m4, "e_osc"], color="#33a02c", lw=1.0, ls=":", label=r"双星 $i_{\mathrm{out}}=0^\circ$")
    ax.plot(b3.loc[m3, "t_yr"], b3.loc[m3, "e_osc"], color="#ff7f00", lw=1.2, label=r"单星 $i_{\mathrm{out}}=0^\circ$")
    ax.plot(b1.loc[m1, "t_yr"], b1.loc[m1, "e_osc"], color="#222222", lw=1.0, ls="-.", label="单星无外行星")
    ax.set_xlabel("时间 $t$ (yr)")
    ax.set_ylabel("质心瞬时偏心率 $e_p(t)$")
    ax.set_title(r"(c) 高频早期采样（$0$–$1.5\,\mathrm{yr}$）：分辨双星公转会合微扰（$P_b=0.0316\,\mathrm{yr}$）")
    ax.legend(loc="lower right", fontsize=8)

    # (d) Paired phase & binary-phase ensemble summary
    ax = axes[1, 1]
    sub_65_s = df_res[(df_res["suite"].isin(["baseline", "phase_pair"])) & (df_res["group"]=="single") & (df_res["i_out0_deg"]==65.0)]
    sub_65_b = df_res[(df_res["suite"].isin(["baseline", "phase_pair", "binary_phase"])) & (df_res["group"]=="binary") & (df_res["i_out0_deg"]==65.0)]
    sub_0_s = df_res[(df_res["suite"].isin(["baseline", "phase_pair"])) & (df_res["group"]=="single") & (df_res["i_out0_deg"]==0.0) & (df_res["has_outer"])]
    sub_0_b = df_res[(df_res["suite"].isin(["baseline", "phase_pair", "binary_phase"])) & (df_res["group"]=="binary") & (df_res["i_out0_deg"]==0.0) & (df_res["has_outer"])]

    cats = ["单星 $0^\\circ$\n(配对相位 $N=7$)", "双星 $0^\\circ$\n(配对+双星相位 $N=10$)",
            "单星 $65^\\circ$\n(配对相位 $N=7$)", "双星 $65^\\circ$\n(配对+双星相位 $N=10$)"]
    datasets = [sub_0_s["e_max"].values, sub_0_b["e_max"].values, sub_65_s["e_max"].values, sub_65_b["e_max"].values]
    bar_colors = ["#ff7f00", "#33a02c", "#d62728", "#1f78b4"]
    x_pos = np.arange(len(cats))
    means = [np.mean(d) for d in datasets]
    ax.bar(x_pos, means, color=bar_colors, alpha=0.55, width=0.55, edgecolor="k", lw=0.8)
    for i, d in enumerate(datasets):
        jitter = np.linspace(-0.14, 0.14, len(d))
        ax.scatter(np.full_like(d, i, dtype=float) + jitter, d, color=bar_colors[i], edgecolor="k", s=32, zorder=5)
        ax.text(i, max(d) + 0.025, f"均值 {np.mean(d):.4f}\n[{np.min(d):.4f}, {np.max(d):.4f}]",
                ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax.set_title("(d) 配对初始近心方向/轨道相位与双星额外相位检验")
    ax.set_ylim(0.0, 0.98)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_baseline_eccentricity_curves.png"))
    plt.close(fig)


def make_fig3_ab_regime(df_res: pd.DataFrame) -> None:
    df_sec = pd.read_csv(os.path.join(DATA_DIR, "secular_ab_scan.csv"))
    sec65 = df_sec[df_sec["i_out_deg"] == 65.0].sort_values("a_b")

    # Gather a_b sweep data (including baseline B06 at a_b=0.10)
    j2_df = df_res[(df_res["suite"] == "ab_sweep") & (df_res["group"] == "binary_j2")].sort_values("a_b")
    b4_df = df_res[((df_res["suite"] == "ab_sweep") | (df_res["run_id"] == "B06_binary_inc65")) & (df_res["group"] == "binary")].sort_values("a_b")
    ctrl_df = df_res[(df_res["suite"] == "ab_sweep_control") & (df_res["group"] == "binary")].sort_values("a_b")
    s65_emax = float(df_res.loc[df_res["run_id"] == "B05_single_inc65", "e_max"].values[0])
    s65_qmin = float(df_res.loc[df_res["run_id"] == "B05_single_inc65", "q_min_osc_au"].values[0])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 9.2), sharex=True, gridspec_kw={"height_ratios": [1.3, 1.0]})

    # Regime shading
    # Laplace radius R=1 is at a_b = 0.1 / sqrt(54) = 0.01361 AU; HW critical is 1.0/2.3875 = 0.4188 AU
    ab_R1 = 0.1 / math.sqrt(54.0)
    ab_HW = 1.0 / 2.3875

    for ax in (ax1, ax2):
        ax.axvspan(0.003, 0.021, color="#fee0d2", alpha=0.45, label=None)
        ax.axvspan(0.021, 0.43, color="#e5f5e0", alpha=0.45, label=None)
        ax.axvspan(0.43, 0.62, color="#deebf7", alpha=0.45, label=None)
        ax.axvline(ab_R1, color="#e6550d", ls="--", lw=1.1, alpha=0.8)
        ax.axvline(ab_HW, color="#756bb1", ls="--", lw=1.1, alpha=0.8)

    # Top panel: e_max vs a_b
    ax1.axhline(s65_emax, color="#d62728", ls="-.", lw=1.4, label=f"单星对照 $i_{{\\mathrm{{out}}}}=65^\\circ$ ($e_{{\\max}}={s65_emax:.3f}$)")
    ax1.axhline(0.10, color="gray", ls=":", lw=1.0, label="近圆阈值 $e=0.10$")
    ax1.plot(sec65["a_b"], sec65["e_max_sec"], color="#2ca02c", lw=1.8, alpha=0.85, label="双平均四极矩长期理论")
    ax1.plot(j2_df["a_b"], j2_df["e_max"], "o-", color="#ff7f00", ms=5, lw=1.1, label="混合 N 体+$J_2$ (IAS15)")

    b4_ok = b4_df[~b4_df["escaped"]]
    b4_esc = b4_df[b4_df["escaped"]]
    ax1.plot(b4_ok["a_b"], b4_ok["e_max"], "s-", color="#1f78b4", ms=6.5, lw=1.4, label="全四体 N 体（束缚）")
    if len(b4_esc) > 0:
        ax1.scatter(b4_esc["a_b"], np.minimum(b4_esc["e_max"], 1.03), marker="X", s=95, color="#cb181d", zorder=10, label="全四体 N 体（逃逸失稳 $e\\geq 1$）")
    ax1.plot(ctrl_df["a_b"], np.minimum(ctrl_df["e_max"], 1.03), "^--", color="#6a3d9a", ms=6, lw=1.0, alpha=0.85, label="无外行星双星对照（隔离内失稳）")

    ax1.text(0.0042, 0.95, "区域 I：弱双星区\n($\\mathcal{R}\\leq 2$，ZLK 激活)", fontsize=8.3, color="#a63603")
    ax1.text(0.036, 0.24, "区域 II：近圆保护窗口\n($a_b \\in [0.022, 0.42]\\,\\mathrm{AU}$)\n双星四极进动淬灭 ZLK ($e_{\\max}<0.10$)", fontsize=8.6, color="#006d2c", bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.90, ec="#74c476"))
    ax1.text(0.432, 0.36, "区域 III：\n内双星\n失稳/逃逸", fontsize=8.0, color="#54278f")
    ax1.text(ab_R1 * 1.08, 0.46, r"$\mathcal{R}=1$ ($a_b\approx 0.0136$)", fontsize=8, color="#e6550d", rotation=90, va="bottom")
    ax1.text(ab_HW * 0.92, 0.14, r"HW 经验拟合 $0.419$", fontsize=8, color="#54278f", rotation=90, va="bottom", ha="right")

    ax1.set_xscale("log")
    ax1.set_xlim(0.004, 0.60)
    ax1.set_ylim(-0.03, 1.12)
    ax1.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax1.set_title(r"双星半长轴 $a_b$ 扫描相图（$a_p=1\,\mathrm{AU}, a_{\mathrm{out}}=6\,\mathrm{AU}, i_{\mathrm{out}}=65^\circ$）：近圆保护窗口与双侧失稳边界")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.49, 0.81), fontsize=7.9, framealpha=0.94, ncol=2)

    # Top secondary x-axis for dimensionless torque ratio R = 54*(a_b/0.1)^2
    ax1_top = ax1.twiny()
    ax1_top.set_xscale("log")
    ax1_top.set_xlim(54.0 * (0.004 / 0.1) ** 2, 54.0 * (0.60 / 0.1) ** 2)
    ax1_top.set_xlabel(r"无量纲长期力矩比 $\mathcal{R} = (a_L / a_p)^5 = \frac{\eta M_b}{m_{\mathrm{out}}}\frac{a_b^2 a_{\mathrm{out}}^3}{a_p^5}$")
    ax1_top.grid(False)

    # Bottom panel: minimum pericenter distance q_min vs a_b
    ax2.axhline(s65_qmin, color="#d62728", ls="-.", lw=1.4, label=f"单星对照 $65^\\circ$ 最小近心距 $q_{{\\min}}={s65_qmin:.3f}\\,\\mathrm{{AU}}$")
    ax2.plot(j2_df["a_b"], j2_df["q_min_osc_au"], "o-", color="#ff7f00", ms=5, lw=1.1, label="混合 N 体+$J_2$ 最小近心距 $q_{\\min}$")
    ax2.plot(b4_ok["a_b"], b4_ok["q_min_osc_au"], "s-", color="#1f78b4", ms=6.5, lw=1.4, label="全四体 N 体 $q_{\\min}$（束缚）")
    ax2.plot(b4_ok["a_b"], b4_ok["r_min_phys_au"], "d:", color="#08519c", ms=4.5, lw=1.0, alpha=0.75, label="全四体最小物理径向距 $r_{\\min}$")
    if len(b4_esc) > 0:
        ax2.scatter(b4_esc["a_b"], b4_esc["r_min_phys_au"], marker="X", s=90, color="#cb181d", zorder=10, label="逃逸前最小径向距 $r_{\\min}$")
    ax2.set_xlabel("双星半长轴 $a_b$ (AU，对数坐标)")
    ax2.set_ylabel("最小近心距 / 最小径向距 (AU)")
    ax2.set_ylim(0.0, 1.08)
    ax2.legend(loc="lower left", fontsize=8.3, ncol=2)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_ab_regime_map.png"))
    plt.close(fig)


def make_fig4_inclination_and_laplace(df_res: pd.DataFrame) -> None:
    df_sec = pd.read_csv(os.path.join(DATA_DIR, "secular_ab_scan.csv"))
    sec65 = df_sec[df_sec["i_out_deg"] == 65.0].sort_values("a_b")
    sec80 = df_sec[df_sec["i_out_deg"] == 80.0].sort_values("a_b")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4))

    # (a) Paired inclination sweep Single vs Binary (a_b = 0.1 AU)
    inc_s = df_res[((df_res["suite"] == "inc_sweep") | (df_res["run_id"].isin(["B03_single_inc0", "B05_single_inc65"]))) & (df_res["group"] == "single")].sort_values("i_out0_deg")
    inc_b = df_res[((df_res["suite"] == "inc_sweep") | (df_res["run_id"].isin(["B04_binary_inc0", "B06_binary_inc65"]))) & (df_res["group"] == "binary")].sort_values("i_out0_deg")

    i_grid = np.linspace(39.232, 89.0, 200)
    e_zlk_ana = np.sqrt(np.maximum(0.0, 1.0 - (5.0 / 3.0) * np.cos(np.radians(i_grid)) ** 2))
    ax1.plot(i_grid, e_zlk_ana, color="#888888", ls="--", lw=1.4, label=r"经典四极 ZLK 解析式 $\sqrt{1-\frac{5}{3}\cos^2 i_0}$")
    ax1.axvline(39.23, color="gray", ls=":", lw=1.0)
    ax1.text(40.2, 0.12, r"$i_{\mathrm{crit}}=39.23^\circ$", fontsize=8.5, color="#444444")

    ax1.plot(inc_s["i_out0_deg"], inc_s["e_max"], "o-", color="#d62728", ms=6.5, lw=1.6, label="单星对照组（全 N 体 IAS15）")
    ax1.plot(inc_b["i_out0_deg"], inc_b["e_max"], "s-", color="#1f78b4", ms=6.5, lw=1.6, label=r"双星组 $a_b=0.1\,\mathrm{AU}$（全四体 WHFast）")
    ax1.axhline(0.10, color="#2ca02c", ls="-.", lw=0.9, alpha=0.8, label="近圆阈值 $e=0.10$")
    ax1.set_xlabel(r"外侧巨行星初始互倾角 $i_{\mathrm{out},0}$ (度)")
    ax1.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax1.set_title(r"(a) 外行星倾角扫描（$a_b=0.1\,\mathrm{AU}, \mathcal{R}=54$）：单星 ZLK 悬崖 vs 双星全程抑制")
    ax1.set_xlim(-3, 88)
    ax1.set_ylim(-0.02, 1.05)
    ax1.legend(loc="upper left", fontsize=8.3)

    # (b) Laplace-surface transition at i_out=80 deg (>68.875 deg) vs 65 deg
    j2_65 = df_res[(df_res["suite"] == "ab_sweep") & (df_res["group"] == "binary_j2")].sort_values("a_b")
    j2_80 = df_res[(df_res["suite"] == "inc_sweep") & (df_res["group"] == "binary_j2") & (df_res["i_out0_deg"] == 80.0)].sort_values("a_b")
    s80_emax = float(df_res.loc[df_res["run_id"] == "INC_single_inc80_laplace_ref", "e_max"].values[0])

    ax2.plot(sec65["a_b"], sec65["e_max_sec"], color="#1f78b4", lw=1.6, label=r"$i_{\mathrm{out}}=65^\circ$（长期理论）")
    ax2.plot(j2_65["a_b"], j2_65["e_max"], "o", color="#1f78b4", ms=4.5, alpha=0.85, label=r"$i_{\mathrm{out}}=65^\circ$（混合 N 体+$J_2$）")
    ax2.plot(sec80["a_b"], sec80["e_max_sec"], color="#e31a1c", lw=1.8, label=r"$i_{\mathrm{out}}=80^\circ > 68.875^\circ$（长期理论）")
    ax2.plot(j2_80["a_b"], j2_80["e_max"], "D", color="#e31a1c", ms=6.5, mec="k", mew=0.7, label=r"$i_{\mathrm{out}}=80^\circ$（混合 N 体+$J_2$）")
    ax2.axhline(s80_emax, color="#e31a1c", ls=":", lw=1.1, alpha=0.75, label=f"单星 $80^\\circ$ ($e_{{\\max}}={s80_emax:.3f}$)")
    ax2.axvline(0.1 / math.sqrt(54.0), color="#666666", ls="--", lw=1.0)
    ax2.text(0.0145, 0.56, r"$\mathcal{R}=1$" + "\n($a_b=0.0136$)", fontsize=8.3, color="#555555")
    ax2.set_xscale("log")
    ax2.set_xlim(0.004, 0.15)
    ax2.set_ylim(-0.02, 1.06)
    ax2.set_xlabel("双星半长轴 $a_b$ (AU，对数坐标)")
    ax2.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax2.set_title(r"(b) 拉普拉斯面高倾角失稳检验（Tremaine et al. 2009: $80^\circ$ vs $65^\circ$）")
    ax2.legend(loc="upper right", bbox_to_anchor=(0.99, 0.89), fontsize=8.0, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig4_inclination_and_laplace_transition.png"))
    plt.close(fig)


def make_fig5_counterexamples(df_res: pd.DataFrame) -> None:
    df_lt = pd.read_csv(os.path.join(DATA_DIR, "secular_longterm_500kyr.csv"))
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.4))

    # (a) Counterexample F1: Eccentric unequal-mass binary (e_b=0.3, m1=0.7, m2=0.3)
    # Plot faint raw envelope + bold 100 yr smoothed curve so all 5 trajectories remain clearly legible
    ax = axes[0, 0]
    for rid, lbl, clr, ls in [
        ("B04_binary_inc0", r"圆等质量双星 $a_b=0.1, i=0^\circ$", "#33a02c", ":"),
        ("CE_eccbin_ab0.10_eb0.3_inc0", r"偏心不等质量 $a_b=0.1, e_b=0.3, i=0^\circ$", "#1f78b4", "-"),
        ("CE_eccbin_ab0.10_eb0.3_inc65", r"偏心不等质量 $a_b=0.1, e_b=0.3, i=65^\circ$", "#ff7f00", "--"),
        ("CE_eccbin_ab0.25_eb0.3_inc0", r"偏心不等质量 $a_b=0.25, e_b=0.3, i=0^\circ$", "#d62728", "-"),
        ("CE_eccbin_ab0.25_eb0.3_inc65", r"偏心不等质量 $a_b=0.25, e_b=0.3, i=65^\circ$", "#6a3d9a", "-."),
    ]:
        ts = load_ts(rid)
        ax.plot(ts["t_yr"] / 1e3, ts["e_osc"], color=clr, lw=0.45, alpha=0.22)
        ax.plot(ts["t_yr"] / 1e3, ts["e_smooth"], label=lbl, color=clr, ls=ls, lw=1.6, alpha=0.95)
    ax.axhline(0.10, color="gray", ls=":", lw=0.9, label="近圆阈值 $e=0.10$")
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("偏心率 $e_p(t)$（淡色原始，粗线 100 yr 平滑）")
    ax.set_title(r"(a) 反例 F1：偏心不等质量双星 ($m_1=0.7, m_2=0.3, e_b=0.3$) 自身强迫偏心率")
    ax.set_ylim(0.0, 0.145)
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92, ncol=2)

    # (b) Extension F2: Eccentric outer giant planet (e_out = 0.3)
    ax = axes[0, 1]
    for rid, lbl, clr, ls in [
        ("CE_eccout_single_inc0_eout0.3", r"单星 $e_{\mathrm{out}}=0.3, i=0^\circ$（共面强迫）", "#ff7f00", "-"),
        ("CE_eccout_binary_inc0_eout0.3", r"双星 $e_{\mathrm{out}}=0.3, i=0^\circ$（强迫被抑制）", "#33a02c", "-"),
        ("CE_eccout_single_inc65_eout0.3", r"单星 $e_{\mathrm{out}}=0.3, i=65^\circ$（偏心 EKL）", "#d62728", "-"),
        ("CE_eccout_binary_inc65_eout0.3", r"双星 $e_{\mathrm{out}}=0.3, i=65^\circ$（EKL 被淬灭）", "#1f78b4", "--"),
    ]:
        ts = load_ts(rid)
        ax.plot(ts["t_yr"] / 1e3, ts["e_osc"], label=lbl, color=clr, ls=ls, lw=1.25, alpha=0.9)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("偏心率 $e_p(t)$")
    ax.set_title(r"(b) 拓展 F2：偏心外巨行星 ($e_{\mathrm{out}}=0.3$) 下的共面强迫与 EKL 抑制")
    ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="upper right", fontsize=8.0)

    # (c) Counterexample F3: Evection resonance probe (a_p near 0.358 AU)
    ax = axes[1, 0]
    ev_sub = df_res[df_res["run_id"].str.startswith("CE_evection_")].sort_values(["a_p", "group"])
    aps = sorted(ev_sub["a_p"].unique())
    s_vals = [float(ev_sub[(ev_sub["a_p"]==ap) & (ev_sub["group"]=="single")]["e_max"].values[0]) for ap in aps]
    b_vals = [float(ev_sub[(ev_sub["a_p"]==ap) & (ev_sub["group"]=="binary")]["e_max"].values[0]) for ap in aps]
    x = np.arange(len(aps))
    w = 0.34
    ax.bar(x - w/2, s_vals, width=w, color="#ff7f00", edgecolor="k", lw=0.7, label="单星对照组")
    ax.bar(x + w/2, b_vals, width=w, color="#1f78b4", edgecolor="k", lw=0.7, label=r"双星组 ($a_b=0.1\,\mathrm{AU}$)")
    for i, (sv, bv) in enumerate(zip(s_vals, b_vals)):
        ax.text(i - w/2, sv + 0.002, f"{sv:.3f}", ha="center", va="bottom", fontsize=8)
        ax.text(i + w/2, bv + 0.002, f"{bv:.3f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels([f"$a_p={ap:.3f}$ AU" + ("\n(出差共振附近)" if abs(ap-0.358)<0.01 else "\n(非共振对照)") for ap in aps], fontsize=8.2)
    ax.set_ylabel("20 kyr 最大偏心率 $e_{\\max}$")
    ax.set_title(r"(c) 反例 F3：共面出差共振探测（$\dot{\varpi}_{\mathrm{bin}}\approx n_{\mathrm{out}}$，$a_p\approx 0.358\,\mathrm{AU}$）")
    ax.set_ylim(0.0, max(max(s_vals), max(b_vals)) * 1.25)
    ax.legend(loc="upper right", fontsize=8.5)

    # (d) Long-term 500 kyr secular check (with & without binary-outer precession) + F4 tilted planet
    ax = axes[1, 1]
    ax.plot(df_lt["t_yr"] / 1e3, df_lt["e_single_65"], color="#d62728", lw=0.9, alpha=0.55, label=r"单星 $65^\circ$（500 kyr 长期）")
    ax.plot(df_lt["t_yr"] / 1e3, df_lt["e_bin_ab0.02_fixed"], color="#ff7f00", lw=1.2, ls="-", label=r"双星 $a_b=0.02$（固定平面）")
    ax.plot(df_lt["t_yr"] / 1e3, df_lt["e_bin_ab0.02_prec"], color="#984ea3", lw=1.1, ls="--", label=r"双星 $a_b=0.02$（含双星-外行星进动）")
    ax.plot(df_lt["t_yr"] / 1e3, df_lt["e_bin_ab0.10_prec"], color="#1f78b4", lw=1.8, label=r"双星 $a_b=0.10$（500 kyr 含进动）")
    # Also overlay F4 tilted planet (60 kyr)
    ts_f4_b = load_ts("CE_tilted_planet_binary_ip65_iout0")
    ax.plot(ts_f4_b["t_yr"] / 1e3, ts_f4_b["e_osc"], color="#33a02c", lw=1.3, ls=":", label=r"拓展 F4：共面外行星+倾斜内行星 $i_{p0}=65^\circ$（双星，60 kyr）")
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("偏心率 $e_p(t)$")
    ax.set_title("(d) 500 kyr 超长时标长期检验（含双星-外行星互进动）与共面三体构型 F4")
    ax.set_ylim(-0.02, 0.95)
    ax.legend(loc="upper right", fontsize=7.6)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig5_counterexamples_and_extensions.png"))
    plt.close(fig)


def write_summary_report_tables(df_res: pd.DataFrame) -> None:
    lines = []
    lines.append("=== ROUND 01 NUMERICAL SUMMARY TABLES ===\n")
    for suite in ["baseline", "phase_pair", "binary_phase", "ab_sweep", "ab_sweep_control", "inc_sweep", "counterexample"]:
        sub = df_res[df_res["suite"] == suite]
        lines.append(f"\n--- SUITE: {suite} (N={len(sub)}) ---")
        cols = ["run_id", "group", "a_b", "e_b", "a_p", "e_out0", "i_out0_deg", "status",
                "e_max", "e_smooth_max", "e_short_rms", "q_min_osc_au", "r_min_phys_au",
                "i_bin_max_deg", "near_circular_005", "near_circular_010", "remains_bound", "dynamically_stable"]
        lines.append(sub[cols].to_string(index=False))

    out_txt = os.path.join(DATA_DIR, "summary_tables.txt")
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"Wrote numerical summary tables to {out_txt}")


def main() -> None:
    df_res = pd.read_csv(os.path.join(DATA_DIR, "experiment_results.csv"))
    make_fig1_validation()
    print("Generated fig1_validation_convergence.png")
    make_fig2_baseline(df_res)
    print("Generated fig2_baseline_eccentricity_curves.png")
    make_fig3_ab_regime(df_res)
    print("Generated fig3_ab_regime_map.png")
    make_fig4_inclination_and_laplace(df_res)
    print("Generated fig4_inclination_and_laplace_transition.png")
    make_fig5_counterexamples(df_res)
    print("Generated fig5_counterexamples_and_extensions.png")
    write_summary_report_tables(df_res)


if __name__ == "__main__":
    main()
