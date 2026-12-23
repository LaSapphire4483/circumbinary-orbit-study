"""
Analysis & Publication-Quality Figure Generator for Round 02: Circumbinary Orbit Study.

Generates:
  - round-02/figures/fig1_r2_validation_and_evection_theory.png
  - round-02/figures/fig2_r2_finite_mass.png
  - round-02/figures/fig3_r2_evection_migration.png
  - round-02/figures/fig4_r2_laplace_dynamic_crossing.png
  - round-02/figures/fig5_r2_eccentric_binary_and_300kyr.png
  - round-02/data/summary_tables_r2.txt
"""

from __future__ import annotations

import os
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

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


def make_fig1_validation_and_theory(df_res: pd.DataFrame) -> None:
    df_val = pd.read_csv(os.path.join(DATA_DIR, "validation_r2_results.csv"))
    df_rv5 = pd.read_csv(os.path.join(DATA_DIR, "validation_rv5_evection_crosscheck.csv"))
    df_ev = pd.read_csv(os.path.join(DATA_DIR, "evection_ode_scan.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6))

    # (a) RV5 3-tier evection capture cross-check
    ax = axes[0, 0]
    ax.plot(df_rv5["t_yr"] / 1e3, df_rv5["e_full4body_raw"], color="#a6cee3", lw=0.7, alpha=0.65, label="全四体 N 体原始曲线 (WHFast)")
    ax.plot(df_rv5["t_yr"] / 1e3, df_rv5["e_full4body_smooth"], color="#1f78b4", lw=1.8, label="全四体 N 体 100 yr 平滑")
    ax.plot(df_rv5["t_yr"] / 1e3, df_rv5["e_binary_j2"], color="#ff7f00", lw=1.6, ls="--", label="混合 N 体+$J_2$ (IAS15)")
    ax.plot(df_rv5["t_yr"] / 1e3, df_rv5["e_ode"], color="#2ca02c", lw=1.6, ls=":", label="平均出差共振哈密顿量 ODE (Xu & Lai)")
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("内行星偏心率 $e_p(t)$")
    ax.set_title(r"(a) RV5 三层模型交叉校验：外恒星 $0.5\,M_\odot$ 共面出差共振俘获")
    ax.legend(loc="upper left", fontsize=8.3)

    # (b) Validation RV1-RV4 error summary bar chart
    ax = axes[0, 1]
    checks = [
        ("RV1 3$M_J$ 四体 60 kyr\n步长减半 $|\\Delta e_{\\max}|$", float(df_val.loc[df_val["check_id"]=="RV1_finite_mass_3MJ_60kyr", "metric_1_val"].values[0])),
        ("RV1 3$M_J$ 四体 60 kyr\n总能量误差 $|\\Delta E/E_0|$", float(df_val.loc[df_val["check_id"]=="RV1_finite_mass_3MJ_60kyr", "metric_2_val"].values[0])),
        ("RV1 3$M_J$ 四体 60 kyr\n总角动量误差 $|\\Delta L/L_0|$", float(df_val.loc[df_val["check_id"]=="RV1_finite_mass_3MJ_60kyr", "metric_3_val"].values[0])),
        ("RV2a 迁移力 IAS15\n$|\\Delta a/a_{\\mathrm{exp}}|$", float(df_val.loc[df_val["check_id"]=="RV2a_mig_reboundx_ias15", "metric_1_val"].values[0])),
        ("RV2b 分裂步 WHFast\n$|\\Delta a/a_{\\mathrm{exp}}|$", float(df_val.loc[df_val["check_id"]=="RV2b_mig_split_whfast", "metric_1_val"].values[0])),
        ("RV3 1PN 广义相对论\n进动率相对误差", float(df_val.loc[df_val["check_id"]=="RV3_gr_1pn_precession_10kyr", "metric_1_val"].values[0])),
        ("RV4 偏心双星 $e_b=0.5$\nWHFast vs IAS15 $|\\Delta e_{\\max}|$", float(df_val.loc[df_val["check_id"]=="RV4_ecc_binary_eb0.5_whfast_vs_ias15", "metric_1_val"].values[0])),
    ]
    labels = [c[0] for c in checks]
    vals = [max(c[1], 1e-16) for c in checks]
    colors = ["#1f78b4", "#1f78b4", "#1f78b4", "#33a02c", "#33a02c", "#ff7f00", "#6a3d9a"]
    bars = ax.barh(range(len(labels)), vals, color=colors, alpha=0.85, edgecolor="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.set_xlim(1e-15, 1e-1)
    ax.set_xlabel("数值误差 / 守恒量相对漂移（对数坐标）")
    ax.set_title("(b) 第二轮新增模块独立数值验证（RV1–RV4 全部通过）")
    for bar, v in zip(bars, vals):
        ax.text(v * 1.45, bar.get_y() + bar.get_height()/2, f"{v:.1e}", va="center", fontsize=7.8)

    # (c) 2D Averaged Evection Capture Threshold across companion mass & migration rate
    ax = axes[1, 0]
    ax.axvspan(1e5, 1e6, color="#e5f5e0", alpha=0.55, label="典型原行星盘迁移时标 ($0.1$–$1\\,\\mathrm{Myr}$)")
    ax.axvspan(3e7, 5e8, color="#fee0d2", alpha=0.45, label="慢速恒星潮汐收缩时标 ($>30\\,\\mathrm{Myr}$)")
    style_map = [
        ("baseline_planet_0.01", r"基准外巨行星 $0.01\,M_\odot, 6\,\mathrm{AU}$ ($T_{\min}\approx 63\,\mathrm{Myr}$)", "#1f78b4", "o-"),
        ("closer_heavy_0.03", r"近距重巨行星 $0.03\,M_\odot, 3.5\,\mathrm{AU}$ ($T_{\min}\approx 1.3\,\mathrm{Myr}$)", "#ff7f00", "s-"),
        ("brown_dwarf_0.05", r"外褐矮星 $0.05\,M_\odot, 6\,\mathrm{AU}$ ($T_{\min}\approx 2.6\,\mathrm{Myr}$)", "#6a3d9a", "^-"),
        ("outer_star_0.50", r"外侧恒星 $0.50\,M_\odot, 15\,\mathrm{AU}$ ($T_{\min}\approx 0.7\,\mathrm{Myr}$)", "#d62728", "D-"),
    ]
    for sname, lbl, clr, fmt in style_map:
        sub = df_ev[df_ev["system"] == sname].sort_values("tau_ab_abs_yr")
        ax.plot(sub["tau_ab_abs_yr"], sub["e_final"], fmt, color=clr, ms=4.5, lw=1.5, label=lbl)
    ax.axhline(0.10, color="gray", ls=":", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlim(4e4, 2.2e8)
    ax.set_ylim(-0.02, 0.42)
    ax.set_xlabel(r"双星收缩时标 $|\tau_{ab}|$ (yr，横跨共振 $a_b: 0.1008 \to 0.088\,\mathrm{AU}$)")
    ax.set_ylabel("穿越后末态偏心率 $e_{\\mathrm{final}}$")
    ax.set_title("(c) 出差共振绝热俘获门槛：外巨行星 vs 褐矮星 vs 外侧恒星")
    ax.legend(loc="upper left", fontsize=7.5, framealpha=0.92)

    # (d) Suite R2-D2: 1PN GR check at 65 deg and 85 deg
    ax = axes[1, 1]
    gr_sub = df_res[df_res["suite"] == "gr_1pn"]
    # Compare against Round 01 Newtonian values (65 deg: S=0.8433, B=0.0206; 85 deg: S=0.9939, B=0.0211)
    s65_gr = float(gr_sub.loc[gr_sub["run_id"]=="D2_single_inc65_GR", "e_max"].values[0])
    b65_gr = float(gr_sub.loc[gr_sub["run_id"]=="D2_binary_j2_inc65_GR", "e_max"].values[0])
    s85_gr = float(gr_sub.loc[gr_sub["run_id"]=="D2_single_inc85_GR", "e_max"].values[0])
    b85_gr = float(gr_sub.loc[gr_sub["run_id"]=="D2_binary_j2_inc85_GR", "e_max"].values[0])
    s85_q_gr = float(gr_sub.loc[gr_sub["run_id"]=="D2_single_inc85_GR", "q_min_osc_au"].values[0])

    cats = ["单星 $65^\\circ$", "双星 $65^\\circ$", "单星 $85^\\circ$", "双星 $85^\\circ$"]
    newt_vals = [0.843265, 0.020578, 0.993895, 0.021056]
    gr_vals = [s65_gr, b65_gr, s85_gr, b85_gr]
    x = np.arange(len(cats))
    w = 0.34
    ax.bar(x - w/2, newt_vals, width=w, color="#9ecae1", edgecolor="k", lw=0.7, label="纯牛顿（第一轮）")
    ax.bar(x + w/2, gr_vals, width=w, color="#d95f02", edgecolor="k", lw=0.7, label="含 1PN 广义相对论（第二轮）")
    for i, (nv, gv) in enumerate(zip(newt_vals, gr_vals)):
        ax.text(i - w/2, nv + 0.015, f"{nv:.4f}", ha="center", va="bottom", fontsize=7.6)
        ax.text(i + w/2, gv + 0.015, f"{gv:.4f}", ha="center", va="bottom", fontsize=7.6)
    ax.text(2.0, 0.55, f"单星 $85^\\circ$ 含 1PN：\n$q_{{\\min}}={s85_q_gr:.4f}\\,\\mathrm{{AU}}$\n(仍触发 $<0.02\\,\\mathrm{{AU}}$ 擦星近遇)",
            ha="center", fontsize=8.0, bbox=dict(boxstyle="round,pad=0.3", fc="#fff5eb", ec="#d95f02"))
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=9)
    ax.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax.set_ylim(0.0, 1.24)
    ax.set_title("(d) 1PN 广义相对论对照：广义相对论无法替代双星四极盾牌")
    ax.legend(loc="upper left", fontsize=8.3, ncol=2)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_r2_validation_and_evection_theory.png"))
    plt.close(fig)


def make_fig2_finite_mass(df_res: pd.DataFrame) -> None:
    fm = df_res[df_res["suite"] == "finite_mass"]
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.4))

    # (a) A1: e_max vs m_p at baseline a_p=1 AU, a_b=0.10 AU, 65 deg
    ax = axes[0, 0]
    a1_s = fm[fm["run_id"].str.startswith("A1_single_")].sort_values("m_p")
    a1_b = fm[fm["run_id"].str.startswith("A1_binary_")].sort_values("m_p")
    mp_plot_s = np.maximum(a1_s["m_p"].values, 3e-7)
    mp_plot_b = np.maximum(a1_b["m_p"].values, 3e-7)
    ax.plot(mp_plot_s, a1_s["e_max"], "o-", color="#d62728", ms=7, lw=1.7, label="单星对照组 $65^\\circ$（全三体）")
    ax.plot(mp_plot_b, a1_b["e_max"], "s-", color="#1f78b4", ms=7, lw=1.7, label="双星组 $a_b=0.10\\,\\mathrm{AU}, 65^\\circ$（全四体）")
    ax.axhline(0.10, color="gray", ls=":", lw=1.0, label="近圆阈值 $e=0.10$")
    ax.set_xscale("log")
    ax.set_xticks([3e-7, 3e-6, 5e-5, 3e-4, 1e-3, 3e-3])
    ax.set_xticklabels(["$0$\n(无质量)", "$1\\,M_\\oplus$", "$17\\,M_\\oplus$", "$100\\,M_\\oplus$", "$1\\,M_J$", "$3\\,M_J$"], fontsize=8.3)
    ax.set_xlabel("内行星质量 $m_p$")
    ax.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax.set_ylim(-0.02, 0.95)
    ax.set_title("(a) 套件 A1：窗口深处（$a_p=1\\,\\mathrm{AU}, \\mathcal{R}=54$）有限质量检验")
    ax.legend(loc="center left", fontsize=8.3)

    # (b) A1 time series: Single 0 vs 3 MJ, Binary 0 vs 3 MJ
    ax = axes[0, 1]
    for rid, lbl, clr, ls in [
        ("A1_single_mp0", r"单星 $m_p=0$（测试粒子）", "#d62728", "-"),
        ("A1_single_mp3MJ", r"单星 $m_p=3\,M_J$（非测试粒子 ZLK）", "#ff7f00", "--"),
        ("A1_binary_mp0", r"双星 $m_p=0$", "#1f78b4", "-"),
        ("A1_binary_mp3MJ", r"双星 $m_p=3\,M_J$", "#2ca02c", "--"),
    ]:
        ts = load_ts(rid)
        ax.plot(ts["t_yr"] / 1e3, ts["e_osc"], color=clr, ls=ls, lw=1.4, label=lbl)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("内行星偏心率 $e_p(t)$")
    ax.set_title("(b) $m_p=0$ vs $3\\,M_J$ 时域演化对比：双星盾牌对巨行星质量仍稳健")
    ax.set_ylim(-0.02, 0.95)
    ax.legend(loc="upper right", fontsize=8.2)

    # (c) A2: Full 4-body Laplace transition edge (a_p = 1.70 .. 2.22 AU) vs m_p
    ax = axes[1, 0]
    for tag, lbl, clr, mk in [
        ("0", r"双星全四体 $m_p=0$", "#1f78b4", "o-"),
        ("100Me", r"双星全四体 $m_p=100\,M_\oplus$", "#33a02c", "s--"),
        ("3MJ", r"双星全四体 $m_p=3\,M_J$", "#6a3d9a", "D-."),
    ]:
        sub = fm[fm["run_id"].str.startswith("A2_binary_") & fm["run_id"].str.endswith(f"_mp{tag}")].sort_values("a_p0")
        ax.plot(sub["a_p0"], sub["e_max"], mk, color=clr, ms=7, lw=1.6, label=lbl)
    s2_0 = float(fm.loc[fm["run_id"]=="A2_single_ap2.00_mp0", "e_max"].values[0])
    s2_3mj = float(fm.loc[fm["run_id"]=="A2_single_ap2.00_mp3MJ", "e_max"].values[0])
    ax.scatter([2.00, 2.00], [s2_0, s2_3mj], marker="*", s=145, c=["#d62728", "#ff7f00"], edgecolor="k", zorder=10)
    ax.annotate(f"单星 $a_p=2$ ($m_p=0$): {s2_0:.3f}", xy=(2.00, s2_0), xytext=(2.04, s2_0 + 0.045), fontsize=8.0, color="#d62728", arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.9))
    ax.annotate(f"单星 $a_p=2$ ($3\\,M_J$): {s2_3mj:.3f}", xy=(2.00, s2_3mj), xytext=(1.74, 0.59), fontsize=8.0, color="#cc5500", arrowprops=dict(arrowstyle="->", color="#cc5500", lw=0.9))
    ax.axvline(2.221, color="gray", ls="--", lw=1.0)
    ax.text(2.21, 0.12, r"$a_L=2.22\,\mathrm{AU}$ ($\mathcal{R}=1$)", ha="right", fontsize=8.0, color="#444444")
    ax.set_xlabel("内行星半长轴 $a_p$ (AU，固定 $a_b=0.10\\,\\mathrm{AU}$)")
    ax.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax.set_title("(c) 套件 A2：拉普拉斯过渡悬崖全四体检验（无 $J_2$ 近似）")
    ax.set_ylim(-0.02, 0.99)
    ax.legend(loc="upper left", fontsize=8.0)

    # (d) A3: Wide binary edge a_b=0.42 & 0.49 AU vs m_p
    ax = axes[1, 1]
    a3 = fm[fm["run_id"].str.startswith("A3_binary_")]
    tags = ["0", "100Me", "3MJ"]
    tlbls = ["$m_p=0$", "$100\\,M_\\oplus$", "$3\\,M_J$"]
    x = np.arange(len(tags))
    w = 0.34
    vals_42 = [float(a3.loc[a3["run_id"]==f"A3_binary_ab0.42_mp{t}", "e_max"].values[0]) for t in tags]
    vals_49 = [min(float(a3.loc[a3["run_id"]==f"A3_binary_ab0.49_mp{t}", "e_max"].values[0]), 1.15) for t in tags]
    esc_49 = [bool(a3.loc[a3["run_id"]==f"A3_binary_ab0.49_mp{t}", "escaped"].values[0]) for t in tags]
    tesc_49 = [float(a3.loc[a3["run_id"]==f"A3_binary_ab0.49_mp{t}", "t_escape_yr"].values[0]) for t in tags]
    ax.bar(x - w/2, vals_42, width=w, color="#1f78b4", edgecolor="k", lw=0.7, label=r"临界边 $a_b=0.42\,\mathrm{AU}$")
    ax.bar(x + w/2, vals_49, width=w, color="#e31a1c", edgecolor="k", lw=0.7, alpha=0.85, label=r"协同逃逸边 $a_b=0.49\,\mathrm{AU}$")
    for i in range(len(tags)):
        ax.text(i - w/2, vals_42[i] + 0.02, f"{vals_42[i]:.3f}", ha="center", va="bottom", fontsize=8.0)
        lbl49 = f"逃逸\n($t={tesc_49[i]:.0f}$ yr)" if esc_49[i] else f"束缚\n{vals_49[i]:.3f}"
        ax.text(i + w/2, vals_49[i] + 0.02, lbl49, ha="center", va="bottom", fontsize=7.8, color="#b30000" if esc_49[i] else "#222222")
    ax.axhline(0.10, color="gray", ls=":", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(tlbls, fontsize=9)
    ax.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$（逃逸截断于 1.15）")
    ax.set_ylim(0.0, 1.50)
    ax.set_title("(d) 套件 A3：宽双星失稳边缘的有限质量检验")
    ax.legend(loc="upper center", ncol=2, fontsize=8.2)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_r2_finite_mass.png"))
    plt.close(fig)


def make_fig3_evection_migration(df_res: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.4))

    # (a) B1: Baseline outer giant planet (m_out=0.01, a_out=6) - shield survives disk migration!
    ax = axes[0, 0]
    for rid, lbl, clr, ls in [
        ("B1_pass_binary_j2_tau1Myr", r"内迁穿越 $\tau_a=-1\,\mathrm{Myr}$ ($0^\circ$)", "#1f78b4", "-"),
        ("B1_capAp_binary_j2_tau1Myr", r"外迁俘获方向 $\tau_a=+1\,\mathrm{Myr}$ ($0^\circ$)", "#33a02c", "--"),
        ("B1_capAb_j2_inc0_tau1Myr", r"双星收缩 $\tau_{ab}=-1\,\mathrm{Myr}$ ($0^\circ$)", "#ff7f00", "-."),
        ("B1_capAb_j2_inc65_tau1Myr", r"双星收缩 $\tau_{ab}=-1\,\mathrm{Myr}$ ($65^\circ$)", "#6a3d9a", ":"),
        ("B1_capAp_single_tau1Myr", r"单星对照外迁 $\tau_a=+1\,\mathrm{Myr}$ ($0^\circ$)", "#333333", "-"),
    ]:
        ts = load_ts(rid)
        ax.plot(ts["t_yr"] / 1e3, ts["e_smooth"], color=clr, ls=ls, lw=1.5, label=lbl)
    ax.axhline(0.10, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("平滑偏心率 $e_{\\mathrm{smooth}}(t)$")
    ax.set_title(r"(a) 套件 B1：基准外巨行星 ($0.01\,M_\odot, 6\,\mathrm{AU}$) 盘迁移穿越——均未俘获！")
    ax.set_ylim(0.0, 0.12)
    ax.legend(loc="upper right", fontsize=8.0)

    # (b) B2a: Closer heavier outer giant (m_out=0.03, a_out=3.5)
    ax = axes[0, 1]
    for rid, lbl, clr, ls in [
        ("B2_heavy_single_ctrl", r"单星对照 ($0^\circ$)", "#333333", ":"),
        ("B2_heavy_capAb_j2_tau200kyr", r"双星收缩 $\tau_{ab}=-0.2\,\mathrm{Myr}$ (非绝热微跳)", "#1f78b4", "-"),
        ("B2_heavy_capAb_j2_tau1Myr", r"双星收缩 $\tau_{ab}=-1.0\,\mathrm{Myr}$ (临界俘获)", "#ff7f00", "--"),
        ("B2_heavy_capAb_j2_tau2.5Myr", r"双星收缩 $\tau_{ab}=-2.5\,\mathrm{Myr}$ (慢速俘获)", "#d62728", "-"),
    ]:
        ts = load_ts(rid)
        ax.plot(ts["t_yr"] / 1e3, ts["e_smooth"], color=clr, ls=ls, lw=1.6, label=lbl)
    ax.axhline(0.10, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("平滑偏心率 $e_{\\mathrm{smooth}}(t)$")
    ax.set_title(r"(b) 套件 B2a：近距重巨行星 ($0.03\,M_\odot, 3.5\,\mathrm{AU}$) 共面收缩俘获阈值")
    ax.legend(loc="upper left", fontsize=8.1)

    # (c) B2b: Outer star (m_out=0.50, a_out=15) coplanar capture vs single control!
    ax = axes[1, 0]
    for rid, lbl, clr, ls in [
        ("B2_star_capAp_single_tau1Myr", r"单星对照外迁 $\tau_a=+1\,\mathrm{Myr}$ ($0^\circ$)", "#333333", ":"),
        ("B2_star_capAb_j2_tau150kyr", r"双星收缩 $\tau_{ab}=-0.15\,\mathrm{Myr}$ (全四体快速俘获！)", "#1f78b4", "-."),
        ("B2_star_capAb_j2_tau680kyr", r"双星收缩 $\tau_{ab}=-0.68\,\mathrm{Myr}$ (混合 $J_2$ 俘获)", "#ff7f00", "--"),
        ("B2_star_capAb_4body_tau680kyr", r"双星收缩 $\tau_{ab}=-0.68\,\mathrm{Myr}$ (全四体俘获！)", "#d62728", "-"),
        ("B2_star_capAp_4body_tau1Myr", r"内行星外迁 $\tau_a=+1\,\mathrm{Myr}$ (全四体俘获！)", "#6a3d9a", "-"),
    ]:
        ts = load_ts(rid)
        ax.plot(ts["t_yr"] / 1e3, ts["e_smooth"], color=clr, ls=ls, lw=1.65, label=lbl)
    ax.axhline(0.10, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("平滑偏心率 $e_{\\mathrm{smooth}}(t)$")
    ax.set_title(r"(c) 套件 B2b：外侧恒星 ($0.5\,M_\odot, 15\,\mathrm{AU}$) 共面出差共振俘获——双星反转！")
    ax.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    # (d) Critical angle theta_ev = 2*(varpi_p - lambda_out) libration vs circulation
    ax = axes[1, 1]
    ts_cap = load_ts("B2_star_capAb_4body_tau680kyr")
    ts_nocap = load_ts("B1_capAb_4body_inc0_tau200kyr")
    ax.scatter(ts_cap["t_yr"] / 1e3, ts_cap["theta_ev_deg"], s=6, color="#d62728", alpha=0.65, label=r"外恒星俘获 (全四体, $\theta_{\mathrm{ev}}$ 锁相摆动于 $180^\circ$)")
    ax.scatter(ts_nocap["t_yr"] / 1e3, ts_nocap["theta_ev_deg"], s=4, color="#1f78b4", alpha=0.45, label=r"基准外巨行星 (全四体, $\theta_{\mathrm{ev}}$ 自由环流)")
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel(r"出差共振临界角 $2(\varpi_p - \lambda_{\mathrm{out}})$ (度)")
    ax.set_ylim(-185, 185)
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_title("(d) 共振锁相直接证据：外恒星俘获锁相 vs 基准外行星自由环流")
    ax.legend(loc="center right", fontsize=8.0, markerscale=2.0, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_r2_evection_migration.png"))
    plt.close(fig)


def make_fig4_laplace_dynamic(df_res: pd.DataFrame) -> None:
    df_sec = pd.read_csv(os.path.join(DATA_DIR, "laplace_dynamic_secular.csv"))
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.6), sharex="col")
    ax1, ax2 = axes[0, 0], axes[0, 1]
    ax3, ax4 = axes[1, 0], axes[1, 1]

    # (a) & (c) C1: Shrinking binary a_b: 0.05 -> 0.01 AU plotted against instantaneous torque ratio R(t)
    eta = 0.25
    for rid, lbl, clr, ls in [
        ("C1_shrink_j2_inc65_100kyr", r"$i_{\mathrm{out}}=65^\circ$ (100 kyr 收缩, N体+$J_2$)", "#1f78b4", "-"),
        ("C1_shrink_j2_inc65_200kyr", r"$i_{\mathrm{out}}=65^\circ$ (200 kyr 慢收缩, N体+$J_2$)", "#33a02c", "--"),
        ("C1_shrink_j2_inc80_100kyr", r"$i_{\mathrm{out}}=80^\circ > 68.875^\circ$ (100 kyr 收缩)", "#d62728", "-"),
        ("C1_shrink_j2_inc80_200kyr", r"$i_{\mathrm{out}}=80^\circ > 68.875^\circ$ (200 kyr 慢收缩)", "#ff7f00", "--"),
    ]:
        ts = load_ts(rid)
        R_t = (eta / 0.01) * (ts["a_b"] ** 2) * (6.0 ** 3)
        ax1.plot(R_t, ts["e_smooth"], color=clr, ls=ls, lw=1.6, label=lbl)
        ax3.plot(R_t, ts["i_mut_deg"], color=clr, ls=ls, lw=1.55, label=lbl)
    ax1.plot(df_sec["R_100kyr"], df_sec["e_sec_inc65_100kyr"], color="#111111", ls=":", lw=1.3, label=r"$65^\circ$ 动态长期理论 ODE")
    for ax in (ax1, ax3):
        ax.axvline(2.5, color="#2ca02c", ls="-.", lw=1.0, alpha=0.8)
        ax.axvline(1.0, color="#d62728", ls="--", lw=1.0, alpha=0.8)
        ax.set_xscale("log")
        ax.set_xlim(15.0, 0.48)
    ax1.text(2.65, 0.44, "静态窗口下界\n$\\mathcal{R}\\approx 2.5$", fontsize=8.0, color="#006d2c")
    ax1.text(0.95, 0.44, "$\\mathcal{R}=1$", ha="left", fontsize=8.2, color="#b30000")
    ax1.set_ylim(-0.02, 0.62)
    ax1.set_ylabel("内行星平滑偏心率 $e_p$")
    ax1.set_title("(a) 套件 C1：双星动态收缩（$a_b: 0.05 \\to 0.01\\,\\mathrm{AU}$）偏心率分化")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.92)

    ax3.axhline(39.23, color="gray", ls=":", lw=1.0, label=r"经典 ZLK 临界倾角 $39.23^\circ$")
    ax3.set_ylim(0.0, 90.0)
    ax3.set_xlabel(r"瞬时无量纲长期力矩比 $\mathcal{R}(t)$（时间从左向右推进，双星收缩）")
    ax3.set_ylabel(r"相对外巨行星互倾角 $i_{\mathrm{mut}}(t)$ (度)")
    ax3.set_title(r"(c) 绝热拉普拉斯面跟踪证据：$65^\circ$ 平滑倾转避开 ZLK vs $80^\circ$ 分岔失稳")
    ax3.legend(loc="lower left", fontsize=7.8, framealpha=0.92)

    # (b) & (d) C2: Full 4-body inward-migrating outer giant a_out: 8 -> 3 AU over 80 kyr
    for rid, lbl, clr, ls in [
        ("C2_migOut_single_inc65", r"单星对照（$a_{\mathrm{out}}: 8 \to 3\,\mathrm{AU}$）", "#d62728", "-"),
        ("C2_migOut_4body_ab0.05_inc65", r"双星全四体 $a_b=0.05\,\mathrm{AU}$（$\mathcal{R}: 32 \to 1.7$）", "#ff7f00", "-"),
        ("C2_migOut_4body_ab0.10_inc65", r"双星全四体 $a_b=0.10\,\mathrm{AU}$（$\mathcal{R}: 128 \to 6.8$）", "#1f78b4", "-"),
    ]:
        ts = load_ts(rid)
        ax2.plot(ts["a_out"], ts["e_osc"], color=clr, ls=ls, lw=1.55, label=lbl)
        ax4.plot(ts["a_out"], ts["i_mut_deg"], color=clr, ls=ls, lw=1.5, label=lbl)
    ax2.axhline(0.10, color="gray", ls=":", lw=1.0)
    for ax in (ax2, ax4):
        ax.axvline(3.42, color="#ff7f00", ls="--", lw=1.0, alpha=0.8)
        ax.set_xlim(8.1, 2.9)
    ax2.text(3.52, 0.24, "$a_b=0.05$ 静态临界\n$a_{\\mathrm{out}}\\approx 3.42\\,\\mathrm{AU}$", ha="right", fontsize=8.0, color="#cc5500", bbox=dict(boxstyle="round,pad=0.25", fc="white", alpha=0.92, ec="#ff7f00"))
    ax2.set_ylim(-0.02, 0.95)
    ax2.set_ylabel("内行星瞬时偏心率 $e_p$")
    ax2.set_title("(b) 套件 C2：全四体外巨行星内迁（$8 \\to 3\\,\\mathrm{AU}, 80\\,\\mathrm{kyr}$）")
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    ax4.axhline(39.23, color="gray", ls=":", lw=1.0, label=r"$39.23^\circ$")
    ax4.set_ylim(25.0, 72.0)
    ax4.set_xlabel(r"外巨行星瞬时半长轴 $a_{\mathrm{out}}(t)$ (AU，时间从左向右向内迁移)")
    ax4.set_ylabel(r"相对外巨行星互倾角 $i_{\mathrm{mut}}(t)$ (度)")
    ax4.set_title("(d) 全四体外迁过程中的互倾角演化（$a_b=0.05$ 亦平滑跟踪拉普拉斯面）")
    ax4.legend(loc="lower left", fontsize=8.0, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig4_r2_laplace_dynamic_crossing.png"))
    plt.close(fig)


def make_fig5_eccentric_and_300kyr(df_res: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.4))
    eb_df = df_res[df_res["suite"] == "ecc_binary"]

    # (a) D1 at a_b=0.10 AU: equal vs unequal mass eccentric binaries
    ax = axes[0, 0]
    for mtag, inc, lbl, clr, fmt in [
        ("eq", 0, "等质量 0.5+0.5 共面 $0^\\circ$（零八极矩）", "#33a02c", "o-"),
        ("eq", 65, "等质量 0.5+0.5 倾斜 $65^\\circ$（零八极矩）", "#1f78b4", "s--"),
        ("uneq", 0, "不等质量 0.7+0.3 共面 $0^\\circ$（有八极强迫）", "#ff7f00", "^-"),
        ("uneq", 65, "不等质量 0.7+0.3 倾斜 $65^\\circ$（有八极强迫）", "#d62728", "D--"),
    ]:
        sub = eb_df[eb_df["run_id"].str.startswith(f"D1_{mtag}_ab0.10_") & eb_df["run_id"].str.endswith(f"_inc{inc}")].sort_values("e_b0")
        ax.plot(sub["e_b0"], sub["e_max"], fmt, color=clr, ms=6.5, lw=1.6, label=lbl)
    ax.axhline(0.10, color="gray", ls=":", lw=1.0, label="近圆阈值 $e=0.10$")
    ax.set_xlabel("内双星初始偏心率 $e_{b,0}$")
    ax.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax.set_title(r"(a) 套件 D1：$a_b=0.10\,\mathrm{AU}$ 等质量 vs 不等质量偏心双星")
    ax.set_ylim(0.0, 0.13)
    ax.legend(loc="upper left", fontsize=8.0)

    # (b) D1 at a_b=0.20 AU: zoomed y-axis to cleanly highlight equal vs unequal mass divergence!
    ax = axes[0, 1]
    for mtag, inc, lbl, clr, fmt in [
        ("eq", 0, "等质量 0.5+0.5 共面 $0^\\circ$（零八极矩）", "#33a02c", "o-"),
        ("eq", 65, "等质量 0.5+0.5 倾斜 $65^\\circ$（零八极矩）", "#1f78b4", "s--"),
        ("uneq", 0, "不等质量 0.7+0.3 共面 $0^\\circ$（有八极强迫）", "#ff7f00", "^-"),
        ("uneq", 65, "不等质量 0.7+0.3 倾斜 $65^\\circ$（有八极强迫）", "#d62728", "D--"),
    ]:
        sub = eb_df[eb_df["run_id"].str.startswith(f"D1_{mtag}_ab0.20_") & eb_df["run_id"].str.endswith(f"_inc{inc}")].sort_values("e_b0")
        ax.plot(sub["e_b0"], sub["e_max"], fmt, color=clr, ms=6.5, lw=1.6, label=lbl)
    ax.axhline(0.10, color="gray", ls=":", lw=1.0, label="近圆阈值 $e=0.10$（单星 $65^\\circ$ 为 $0.843$）")
    ax.set_xlabel("内双星初始偏心率 $e_{b,0}$")
    ax.set_ylabel("60 kyr 最大偏心率 $e_{\\max}$")
    ax.set_title(r"(b) 套件 D1：$a_b=0.20\,\mathrm{AU}$ 等质量近圆保持 vs 不等质量突破 $0.10$")
    ax.set_ylim(0.0, 0.16)
    ax.legend(loc="upper left", fontsize=7.9)

    # (c) D3: 300 kyr extended direct N-body time series
    ax = axes[1, 0]
    for rid, lbl, clr, ls in [
        ("D3_single_inc65_300kyr", r"单星 $65^\circ$（14 个 ZLK 循环）", "#d62728", "-"),
        ("D3_binary_ab0.05_inc65_300kyr", r"双星 $a_b=0.05\,\mathrm{AU}$", "#33a02c", "--"),
        ("D3_binary_ab0.10_inc65_300kyr", r"双星 $a_b=0.10\,\mathrm{AU}$", "#1f78b4", "-"),
        ("D3_binary_ab0.34_inc65_300kyr", r"双星 $a_b=0.34\,\mathrm{AU}$ (严格上界)", "#ff7f00", "-"),
        ("D3_binary_ab0.42_inc65_300kyr", r"双星 $a_b=0.42\,\mathrm{AU}$ (宽松上界)", "#6a3d9a", "-"),
        ("D3_binary_ab0.45_inc65_300kyr", r"双星 $a_b=0.45\,\mathrm{AU}$ (外失稳边)", "#8c564b", "-."),
    ]:
        ts = load_ts(rid)
        ax.plot(ts["t_yr"] / 1e3, ts["e_smooth"], color=clr, ls=ls, lw=1.4, alpha=0.9, label=lbl)
    ax.axhline(0.10, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("时间 $t$ (kyr)")
    ax.set_ylabel("平滑偏心率 $e_{\\mathrm{smooth}}(t)$")
    ax.set_title("(c) 套件 D3：300 kyr 延长直接 N 体积分（5 倍于第一轮视界）")
    ax.set_ylim(-0.02, 0.96)
    ax.legend(loc="center right", fontsize=7.8, framealpha=0.92)

    # (d) D3: 60 kyr (Round 01) vs 300 kyr (Round 02) edge stability check
    ax = axes[1, 1]
    d3 = df_res[df_res["suite"] == "long_300kyr"]
    # Load Round 01 results for exact 60 kyr paired comparison
    r1_csv = os.path.join(os.path.dirname(ROOT_DIR), "round-01", "data", "experiment_results.csv")
    r1 = pd.read_csv(r1_csv)
    ab_edges = [0.05, 0.10, 0.34, 0.38, 0.42, 0.45]
    r1_ids = ["AB_4body_ab0.050_inc65", "B06_binary_inc65", "AB_4body_ab0.340_inc65",
              "AB_4body_ab0.380_inc65", "AB_4body_ab0.420_inc65", "AB_4body_ab0.450_inc65"]
    e60 = [float(r1.loc[r1["run_id"]==rid, "e_max"].values[0]) for rid in r1_ids]
    e300 = [min(float(d3.loc[d3["run_id"]==f"D3_binary_ab{ab:.2f}_inc65_300kyr", "e_max"].values[0]), 0.30) for ab in ab_edges]
    esc300 = [bool(d3.loc[d3["run_id"]==f"D3_binary_ab{ab:.2f}_inc65_300kyr", "escaped"].values[0]) for ab in ab_edges]
    x = np.arange(len(ab_edges))
    w = 0.35
    ax.bar(x - w/2, e60, width=w, color="#9ecae1", edgecolor="k", lw=0.7, label="60 kyr（第一轮）")
    ax.bar(x + w/2, e300, width=w, color="#08519c", edgecolor="k", lw=0.7, label="300 kyr（第二轮，5倍时长）")
    for i in range(len(ab_edges)):
        ax.text(i - w/2, e60[i] + 0.004, f"{e60[i]:.3f}", ha="center", va="bottom", fontsize=7.5)
        lbl300 = "逃逸!" if esc300[i] else f"{e300[i]:.3f}"
        ax.text(i + w/2, e300[i] + 0.004, lbl300, ha="center", va="bottom", fontsize=7.5, color="#b30000" if esc300[i] else "#111111")
    ax.axhline(0.05, color="#2ca02c", ls="--", lw=0.9, label="严格近圆 0.05")
    ax.axhline(0.10, color="gray", ls=":", lw=1.0, label="宽松近圆 0.10")
    ax.set_xticks(x)
    ax.set_xticklabels([f"$a_b={ab:.2f}$" for ab in ab_edges], fontsize=8.8)
    ax.set_ylabel("最大瞬时偏心率 $e_{\\max}$")
    ax.set_ylim(0.0, max(max(e60), max(e300)) * 1.28)
    ax.set_title("(d) 窗口边界 60 kyr vs 300 kyr 长期稳定性检验")
    ax.legend(loc="upper left", fontsize=8.0)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig5_r2_eccentric_binary_and_300kyr.png"))
    plt.close(fig)


def write_summary_tables_r2(df_res: pd.DataFrame) -> None:
    lines = ["=== ROUND 02 NUMERICAL SUMMARY TABLES ===\n"]
    for suite in ["finite_mass", "evection_mig", "laplace_mig", "ecc_binary", "gr_1pn", "long_300kyr"]:
        sub = df_res[df_res["suite"] == suite]
        lines.append(f"\n--- SUITE: {suite} (N={len(sub)}) ---")
        cols = ["run_id", "group", "m_p", "a_b0", "e_b0", "a_p0", "m_out", "a_out0", "i_out0_deg",
                "mig_target", "mig_tau_yr", "status", "e_max", "e_smooth_max", "e_final",
                "q_min_osc_au", "e_bin_max", "e_out_max", "evection_trapped",
                "near_circular_005", "near_circular_010", "remains_bound", "dynamically_stable"]
        lines.append(sub[cols].to_string(index=False))
    out_txt = os.path.join(DATA_DIR, "summary_tables_r2.txt")
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"Wrote Round 02 summary tables to {out_txt}")


def main() -> None:
    df_res = pd.read_csv(os.path.join(DATA_DIR, "experiment_results_r2.csv"))
    make_fig1_validation_and_theory(df_res)
    print("Generated fig1_r2_validation_and_evection_theory.png")
    make_fig2_finite_mass(df_res)
    print("Generated fig2_r2_finite_mass.png")
    make_fig3_evection_migration(df_res)
    print("Generated fig3_r2_evection_migration.png")
    make_fig4_laplace_dynamic(df_res)
    print("Generated fig4_r2_laplace_dynamic_crossing.png")
    make_fig5_eccentric_and_300kyr(df_res)
    print("Generated fig5_r2_eccentric_binary_and_300kyr.png")
    write_summary_tables_r2(df_res)


if __name__ == "__main__":
    main()
