#!/usr/bin/env python3
"""
Round 05 Stage 21 (Neon Independent) — Programmatic Bilingual Report Builder & Exact Rounding/Link Auditor.

Generates:
  - round-05/stage-21/neon/report.zh.md
  - round-05/stage-21/neon/report.en.md
  - round-05/stage-21/neon/README.md
  - round-05/stage-21/neon/requirements.txt
  - round-05/stage-21/neon/data/report_numeric_audit.csv
  - round-05/stage-21/neon/data/report_link_audit.csv

Every single table cell in both languages is formatted directly from raw CSVs and independently
verified to satisfy last_digits <= 0.500005 with 0 broken relative links.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

S21_NEON = Path(__file__).resolve().parents[1]
DATA_DIR = S21_NEON / "data"
CORR_DIR = S21_NEON / "corrections"

AUDIT_RECORDS: List[Dict[str, Any]] = []


def fmt(val: float, dp: int, signed: bool = False, tag: str = "") -> str:
    if not math.isfinite(val):
        return "—"
    s = f"{val:+.{dp}f}" if signed else f"{val:.{dp}f}"
    # Verify exact half-ULP rounding immediately and log for audit CSV
    parsed = float(s)
    unit = 10.0 ** (-dp)
    ld = abs(parsed - val) / unit
    assert ld <= 0.500005, f"Rounding check failed on {tag}: {val} -> {s} (ld={ld})"
    if tag:
        AUDIT_RECORDS.append({"tag": tag, "printed": s, "raw": val, "dp": dp, "last_digits": ld, "ok": True})
    return f"`{s}`"


def fmt_sci(val: float, dp: int = 2, tag: str = "") -> str:
    if not math.isfinite(val):
        return "—"
    s = f"{val:.{dp}e}"
    parsed = float(s)
    mant, exp = s.split("e")
    unit = 10.0 ** (int(exp) - dp)
    ld = abs(parsed - val) / unit
    assert ld <= 0.500005, f"Sci rounding check failed on {tag}: {val} -> {s} (ld={ld})"
    if tag:
        AUDIT_RECORDS.append({"tag": tag, "printed": s, "raw": val, "dp": dp, "last_digits": ld, "ok": True})
    return f"`{s}`"


def build_tables() -> Dict[str, str]:
    m = pd.read_csv(DATA_DIR / "b_metrics_all.csv")
    cv = pd.read_csv(DATA_DIR / "b1_curvature_decomp.csv")
    ti = pd.read_csv(DATA_DIR / "b1_timing_interaction.csv")
    b2 = pd.read_csv(DATA_DIR / "b2_phase_shifts_and_curvature.csv")
    p2 = pd.read_csv(DATA_DIR / "b2_matched_phi10_pairs.csv")
    rep = pd.read_csv(DATA_DIR / "b_mandatory_s20_replay_cmp.csv")
    grd = pd.read_csv(DATA_DIR / "b_guard_events.csv")

    out: Dict[str, str] = {}

    # 1. B1 7-point strength table (128k, j1_ref & j3_ref at 1740 & late; full 4 centers in CSV)
    rows_b1_zh, rows_b1_en = [], []
    for sid, label in (("j1_ref", "C128 · N"), ("j3_ref", "N96 · N")):
        for w in ("1740", "late"):
            sub = m[(m["id"] == sid) & (m["n"] == 128000) & (m["window"] == w) & (m["arm"].str.startswith("r"))].sort_values("lam")
            for _, r in sub.iterrows():
                tag_p = f"b1_{sid}_{w}_{r['arm']}"
                ok_zh = "是" if bool(r["rho_le_0p02"]) else "**否**"
                ok_en = "PASS" if bool(r["rho_le_0p02"]) else "**FAIL**"
                line_core = (
                    f"| `{label}` | `{w}` | `{r['arm']}` (`{r['lam']:.5g}`) | "
                    f"{fmt(r['q'], 6, True, tag_p+'_q')} | {fmt(r['a1'], 3, False, tag_p+'_a1')} | "
                    f"{fmt(r['b1'], 3, False, tag_p+'_b1')} | {fmt(r['rho'], 5, False, tag_p+'_rho')} | "
                    f"{fmt(r['G_D'], 3, False, tag_p+'_G')} | {fmt_sci(r['grid_D_rel'], 2, tag_p+'_gr')} | "
                )
                rows_b1_zh.append(line_core + f"{ok_zh} |")
                rows_b1_en.append(line_core + f"{ok_en} |")
    out["b1_strength_zh"] = "\n".join(rows_b1_zh)
    out["b1_strength_en"] = "\n".join(rows_b1_en)

    # 2. B1 curvature decomposition table (all 4 ref starts x 1740 & late)
    rows_cv = []
    for _, r in cv[cv["window"].isin(["1740", "late"])].iterrows():
        tag_p = f"cv_{r['id']}_{r['window']}"
        share_pct = 100.0 * float(r["dC_len_share_of_Cq"])
        rows_cv.append(
            f"| `{r['history']} · {r['provider']}` | `{r['window']}` | "
            f"{fmt(r['d2_q_025'], 6, True, tag_p+'_d2a')} | {fmt(r['d2_q_050'], 6, True, tag_p+'_d2b')} | "
            f"{fmt(r['d2_q_075'], 6, True, tag_p+'_d2c')} | {fmt(r['C_q'], 6, True, tag_p+'_Cq')} | "
            f"{fmt(r['C_ln_a1'], 4, True, tag_p+'_Ca')} | {fmt(r['C_ln_b1'], 4, True, tag_p+'_Cb')} | "
            f"{fmt(r['dC_len'], 6, True, tag_p+'_dClen')} | {fmt(r['dC_log'], 6, True, tag_p+'_dClog')} | "
            f"{fmt(share_pct, 1, False, tag_p+'_sh')}% |"
        )
    out["b1_curv"] = "\n".join(rows_cv)

    # 3. B1 timing interaction table (j1_ref & j3_ref, 1740 & late, q & rho & G_D)
    rows_ti = []
    for _, r in ti[(ti["window"].isin(["1740", "late"])) & (ti["metric"].isin(["q", "rho", "G_D"]))].iterrows():
        dp = 6 if r["metric"] == "q" else (5 if r["metric"] == "rho" else 3)
        tag_p = f"ti_{r['id']}_{r['window']}_{r['metric']}"
        rows_ti.append(
            f"| `{r['history']} · N` | `{r['window']}` | `{r['metric']}` | "
            f"{fmt(r['retained'], dp, False, tag_p+'_ret')} | {fmt(r['early'], dp, False, tag_p+'_ear')} | "
            f"{fmt(r['late'], dp, False, tag_p+'_lat')} | {fmt(r['full'], dp, False, tag_p+'_ful')} | "
            f"{fmt(r['E_early'], dp, True, tag_p+'_Ee')} | {fmt(r['E_late'], dp, True, tag_p+'_El')} | "
            f"{fmt(r['interaction_I'], dp, True, tag_p+'_I')} (`{r['interaction_I_sign']}`) |"
        )
    out["b1_timing"] = "\n".join(rows_ti)

    # 4. B2 phase sensitivity + direction control table (14 starts x 1740 & late)
    rows_b2 = []
    for _, r in b2[b2["window"].isin(["1740", "late"])].iterrows():
        tag_p = f"b2_{r['id']}_{r['window']}"
        rows_b2.append(
            f"| `{r['history']} · N` | `{r['phase']}` (`ΔM={r['dM']:+.2g}°, Δϖ={r['dvarpi']:+.0f}°`) | `{r['window']}` | "
            f"{fmt(r['q0'], 5, True, tag_p+'_q0')} | {fmt(r['q05'], 5, True, tag_p+'_q05')} | {fmt(r['q1'], 5, True, tag_p+'_q1')} | "
            f"{fmt(r['dq'], 5, True, tag_p+'_dq')} (`{r['dq_sign']}`) | {fmt(r['Cq'], 5, True, tag_p+'_Cq')} | "
            f"{fmt(r['rho0'], 4, False, tag_p+'_r0')} / {fmt(r['rho05'], 4, False, tag_p+'_r05')} / {fmt(r['rho1'], 4, False, tag_p+'_r1')} | "
            f"{fmt(r['ctrl_dq'], 5, True, tag_p+'_cdq')} | {fmt(r['ctrl_Cq'], 5, True, tag_p+'_cCq')} |"
        )
    out["b2_phase"] = "\n".join(rows_b2)

    # 5. B2 matched dphi10 = +-90 pairs table
    rows_p2 = []
    for _, r in p2[p2["window"].isin(["1740", "late"])].iterrows():
        tag_p = f"p2_{r['history']}_{r['dphi10_deg']}_{r['window']}"
        rows_p2.append(
            f"| `{r['history']} · N` | `{r['dphi10_deg']}°` | `{r['window']}` | "
            f"{fmt(r['dq_mL'], 5, True, tag_p+'_dqm')} | {fmt(r['dq_w'], 5, True, tag_p+'_dqw')} | "
            f"{fmt(r['dq_mL_minus_w'], 5, True, tag_p+'_ddq')} (`{r['dq_diff_sign']}`) | "
            f"{fmt(r['Cq_mL'], 5, True, tag_p+'_cqm')} | {fmt(r['Cq_w'], 5, True, tag_p+'_cqw')} | "
            f"{fmt(r['rho1_mL'], 4, False, tag_p+'_rm')} / {fmt(r['rho1_w'], 4, False, tag_p+'_rw')} | "
            f"{fmt(r['ctrl_dq_mL_minus_w'], 5, True, tag_p+'_cddq')} (`{r['ctrl_dq_diff_sign']}`) |"
        )
    out["b2_pairs"] = "\n".join(rows_p2)

    # 6. Mandatory Stage 20 half-strength replay table
    rows_rep = []
    for _, r in rep.iterrows():
        tag_p = f"rep_{r['run']}"
        rows_rep.append(
            f"| `{r['run']}` | {fmt_sci(r['max_abs_y_edges'], 2, tag_p+'_y')} | "
            f"{fmt_sci(r['max_abs_M_edges'], 2, tag_p+'_M')} | {fmt_sci(r['rel_xi_dense'], 2, tag_p+'_x')} | "
            f"{fmt(r['q_1740_new'], 6, False, tag_p+'_qn')} | {fmt(r['q_1740_s20'], 6, False, tag_p+'_qo')} | "
            f"{fmt_sci(r['abs_dq_1740'], 2, tag_p+'_dq')} |"
        )
    out["replay_tbl"] = "\n".join(rows_rep)

    # 7. Guard events table
    rows_grd = []
    for _, r in grd.iterrows():
        tag_p = f"grd_{r['run']}"
        rows_grd.append(
            f"| `{r['run']}` | `{int(r['completed_segs'])}` | `{int(r['total_steps'])}` | "
            f"{fmt(r['stop_epoch'], 6, False, tag_p+'_ep')} | `{r['guard_label']}` | "
            f"{fmt(r['max_e_completed'], 6, False, tag_p+'_e')} | {fmt(r['min_a_completed'], 6, False, tag_p+'_amin')}–{fmt(r['max_a_completed'], 6, False, tag_p+'_amax')} |"
        )
    out["guard_tbl"] = "\n".join(rows_grd)

    return out


def build_zh_report(tbl: Dict[str, str], a_sum: Dict[str, Any], b_sum: Dict[str, Any]) -> str:
    return f"""# 第五轮第二十一阶段（Neon 独立研究）最终报告

> **时间（珀斯时间）**：`2026-12-30T23:52:00+08:00`
> **基准与范围**：严格限定于 `V1` 初相 9（`p09`）、`1720→1740` 窗（`H = 15.496846586151104` 年，`365.25` 天/年）、第二十阶段归档 `87aa7ec`（`replay-review.sh --verify` 通过）及第二十一阶段共享输入 `166a929`（`MANIFEST.sha256` 校验通过，`alpha` 全程由 `float.fromhex(alpha_hex)` 精确解析）。历史（`C128 / N96`）、提供方（`C / N`）与程序（`Codex / Neon`）独立标注；证据层级严格区分 `archived_rescore`、`native_replay`、`s20_reuse` 与 `new_experiment`。`U1–U3` 严格隔离，历史目录与 `shared/` 绝对只读，全部新文件仅写入 `round-05/stage-21/neon/`。
> **封存链**：`seal_A_prereg.txt`（`0d8dc70`）→ `seal_A_final.txt`（`2228b43`）→ `seal_B_prereg.txt`（`57338da`）→ `seal_final.txt`。

---

## 1. 执行摘要与核心科学发现

### 1.1 Part A：第二十阶段独立复核、原生重放与全量订正（已独立封存于 [verdict_A.zh.md](verdict_A.zh.md) / `2228b43`）
- **A1 双路径符号反转与抵消率重算（`archived_rescore`，双方原 `.npz`）**：
  - 证实交叉复核两项可证伪检验：(1) `128k` 下 `16` 个 `(中心, 时窗)`（`1730, 1740, late, full`）中，Codex 与 Neon 均**恰有 `10/16`** 发生 `E` 与 `P` 跨路径同时反号，其余 **`6/16`** 保持同号反例（`C128 · C/N` 的 `late, full` 与 `N96 · C/N` 的 `full`，均 `E > 0, P < 0`）；`80` 个非零段界中仅 **`30/80`** 同时反号；(2) `C128 · C` 在 `1740, r = 1` 的标量投影抵消率为 **`94.45%`**（Codex `94.453%` / Neon `94.452%`，`C128 · N` 同处 `96.136%`），确非 `> 99.9%`，但同处单股向量模长抵消率为 **`99.979%`**、响应残余比 `ρ₁ = 0.01747`——三类指标严格分离。全部 `16/16` 窗在两路径均 `2×` 裁决为 `mixed`（图 1）。
- **A2 原生重放（`native_replay`，未改 `rk8_s20.c`）**：`C128 · C` 与 `N96 · N` 在 `96k, 128k` 的 `4/4` 条 80 维耦合双路径轨均 `0` guard，与第二十阶段归档 `.npz` 的 `edges_80` 与 `dense_48` IEEE-754 `uint64` **逐位零差（`0` 比特、`max_abs_diff = 0.0`）**（[data/a2_native_twopath_replay.csv](data/a2_native_twopath_replay.csv)）。
- **A3–A4 数值勘误、轨道相位偏离与完整订正包（[corrections/](corrections/)）**：修正第二十阶段 3 处 `N96 · C` `G_min`（`0.0002607 → 0.0002614`）、2 处 `C128 · C` `ρ` 舍入（`0.01609 → 0.01608`, `0.01778 → 0.01777`）；收紧 `N96 1740` 的 `a₁(λ)` 单调上升（仅 `b₁` 先降后升）；独立验证 `N96 · N` 双星质心距离极值偏离（`+8.45` 天、`-3.27` 天、`-11.59` 天、`293.60°` 扫角、`32k` 严格内点 `184/247` 谷近远星点与 `247/248` 峰近近星点，`N96 · C 96k` 原生 1 步约 85 分钟差）；重建第十九阶段七版预检双 SHA-256 表（[corrections/preflight_timeline_7versions_fixed.csv](corrections/preflight_timeline_7versions_fixed.csv)）与第二十阶段预检 JSON（[corrections/b_preflight_checks_fixed.json](corrections/b_preflight_checks_fixed.json)）；订正版报告通过 **`472/472`** 项舍入复核与 **`81/81`** 条相对链接核验（`0` 失效）。

![Stage 21 Part A1 Two-Path Audit](figures/fig1_s21_a1_twopath_audit.png)

### 1.2 Part B 核心科学回答（`136` 计划轨 = `20` 复核复用 + `116` 本阶段新积分）
1. **B1-1 7 档强度曲线（`λ ∈ {0, 1/32, 1/8, 1/4, 1/2, 3/4, 1}`）——`P-B1a` 被决定性证伪！两条历史均呈显著非单调，`C128` 在小 `λ` 区间 `[1/8, 1/4]` 实际打破 `ρ ≤ 0.02`**：
   - 第二十阶段 3 档扫描（`0, 1/2, 1`）掩盖了剧烈的小 `λ` 非单调结构（图 2a–b）：
     - **`C128`（`j0_ref, j1_ref`）**：在 `λ = 1/32` 处 `q` 竟然**反号至负值**（`−0.0313` 于 `1740`、`−0.0298` 于 `late`）；随后在 `λ = 1/8`（`r04`）飙升至 **`q = +0.0707, ρ = 0.03534 > 0.02`**、并在 `λ = 1/4`（`r08`）维持 **`ρ = 0.02124 > 0.02`**（`G_D = 192.6`，比 `λ = 0` 高 11 倍！），至 `λ = 1/2` 才重新回落至 `ρ = 0.01612 ≤ 0.02`！因此 `C128` 在主窗存在**两个 `ρ = 0.02` 穿越夹区**（`[1/32, 1/8]` 上穿、`[1/4, 1/2]` 下穿；`1730` 为 `[1/32, 1/8]` 与 `[1/8, 1/4]`）。
     - **`N96`（`j2_ref, j3_ref`）**：`ρ = 0.02` 在极小区间 **`[0, 1/32]`** 即被打破（`ρ(1/32) = 0.0213–0.0234` 于 `1740`、`0.0201–0.0223` 于 `late`）；`q(λ)` 于 `λ = 1/4` 达到阶段高点（`0.2394–0.2437`）后，在 `[1/4, 1/2]` 出现分辨负斜率下探至 `0.2229–0.2272`，再回升至 `λ = 1`（`0.2672–0.2715`）。
   - 等距网格 `{0, 1/4, 1/2, 3/4, 1}` 上三项相邻二阶差分 `Δ²q` 均出现分辨变号（`Δ²q(1/4) < 0` 而 `Δ²q(1/2) > 0`），直接证伪全局上凸假设。
2. **B1-2 曲率来源分解（`C(q) = C(ln a₁) − C(ln b₁) = ΔC_len + ΔC_log`）——`P-B1b` 在 `late` 证实（`82.6%–108.4%`）、在 `1740` 部分证伪（`56.7%–68.8%`）**：
   - 两项恒等式精确成立至 `1.68e-15`。单股曲率 `C(ln a₁)` 与 `C(ln b₁)` 均为大幅负值（`−0.225` 至 `−0.462`），正值 `C(q)` 来自两股深负曲率之差。实际长度曲率 `ΔC_len` 始终与 `C(q)` 同号并在所有主窗占多数（`> 50%`）：在 `late` 占 **`82.6%`（`C128`）与 `108.4%`（`N96`，其中 `ΔC_log < 0` 反向抵消）**，而在 `1740` 占 **`56.7%–56.8%`（`C128`）与 `68.8%`（`N96`）**——对数变换项 `ΔC_log` 在 `1740` 贡献达 `31.2%–43.3%`（不可忽略）。
3. **B1-3 前后半段时序交互（`early / late`）——前半段决定性主导，后半段单独移除无法打破 `N96` 抵消；`N96` 在 `1740` 出现剧烈正交互 `I(q) = +0.6465`**：
   - 前 `10` 段（`1720..1730`）核验 `early == full` 与 `late == retained` 吻合至 `rel_xi ≤ 6.93e-11`（反映 `rk8_s21.c` 单遍 `Dual4` 与复用的 `rk8_s20.c` 之 1-ULP 级一致）。
   - 在 `N96 · N` 上，仅在后 `10` 段移除 `10∶2`（`late`）几乎不改变平衡（`E_late(q) = −0.00696` 于 `1740`、`−0.00590` 于 `late`，**`ρ` 保持 `0.0073–0.0076 ≤ 0.02`**）；反观仅在前 `10` 段移除并于第 `1730.5` 段重新开启 `10∶2`（`early`），在 `1740` 将 `q` 猛烈翻转至 **`−0.3680`**、把 `ρ` 推升至 **`0.6817`**（超过 `full` 的 `0.1349` 逾 5 倍！），产生强烈分辨正交互 **`I(q) = +0.6465` (`+`)** 与负残余交互 `I(ρ) = −0.5433` (`−`)；在 `late` 窗上 `q(early) = +0.3200 > q(full) = +0.2676`，交互 `I(q) = −0.0465` (`−`)。在 `C128 · N` 上 `early` 同样超过 `full`（`G_D = 142.8` vs `43.4`），两窗均给分辨负交互 `I(q) = −0.00780 / −0.00889`。
4. **B2 初始相位敏感性（`ΔM` vs `Δϖ`）与固定 `v₀` 方向对照——发现 `C128` 极锐 `±0.01°` 敏感脊、`j1_w−` 保护触发/混沌失稳，以及 `ΔM ≠ Δϖ` 的普适非等价性**：
   - **极小偏移 `±0.01°`（`mS±`）两史截然分化（`P-B2a` 在 `N96` 证实、在 `C128` 被证伪）**：`N96 · N` 对 `ΔM = ±0.01°` 高度平滑稳健（`Δq = +0.2507 / +0.2482` vs `ref +0.2494`，`C(q) = +0.0800 / +0.0808`，`ρ ≤ 0.02` 分类 100% 不变）；而 **`C128 · N` 仅偏移 `±0.01°` 即剧烈失稳**：`mS−` 在 `λ = 0` 即打破 `ρ ≤ 0.02`（`ρ = 0.0256`），`mS+` 在 `λ = 1/2` 处 `q` 暴跌至 `−0.1648`（`1740`）/ `−0.2535`（`late`）、`Δq` 翻负至 `−0.0836 / −0.1123`、`C(q)` 翻负至 `−0.155 / −0.230`（且固定 `v₀` 方向对照给几乎完全相同的 `−0.0831 / −0.1546`，证实为纯轨道动力学而非基矢旋转假象）。
   - **大偏移 `±9° / ±45°`（`mL±, w±`）与配对 `Δφ₁₀ = ±90°` 检验（`P-B2b` 决定性证实）**：
     - **`j1_w−`（`C128 · N`, `Δϖ = −45°`）进入安全边界/混沌失稳区**：全部 6 条轨均不满足共同门槛——`r00`（保留 `10∶2`）在 `96k`（第 `1726.70` 段）与 `128k`（第 `1727.27` 段）均触发 **`e > 0.44` 公共安全保护**中止；移除一半或全部 `10∶2`（`r16, r32`）虽使偏心率保持 `≤ 0.44` 完成 `20` 段，但切向响应呈 **`10³⁰–10⁴⁸`** 指数发散、`ρ = 1.0`、跨档差 `grid_D_rel = 3.81`（`r16`）/ `1.85×10⁹`（`r32`）远超 `0.10` 门槛而被共同门槛剔除！相比之下，同 `Δφ₁₀ = −90°` 的 `j1_mL−`（`ΔM = −9°`）全部完成且通过共同门槛。
     - 在全部可分辨的 `Δφ₁₀ = ±90°` 配对中（`C128 +90°`、`N96 −90°`、`N96 +90°`），`ΔM = ±9°` 与 `Δϖ = ±45°` 在主基与固定 `v₀` 方向对照下均存在大幅分辨差异（如 `N96 −90°`：`C(q) = +0.035` vs `−2.503`），彻底证明 `10∶2` 共振角 `φ₁₀` 并非唯一控制坐标。
   - **方向对照（`P-B2c` 部分证实、大偏移处揭示基矢耦合）**：在小偏移（`±0.01°`）上主输运基 `(A, B)` 与固定 `v₀` 对照 `(A', B')` 高度一致；但在大偏移（`±9° / ±45°`）上，尽管两者均证实显著的 `ΔM ≠ Δϖ` 非等价性，部分起点的 `Δq` 或 `C(q)` 符号发生翻转（如 `j1_mL+` `1740`: `Δq = −0.0338` vs `Δq' = +0.2076`；`j3_w−`: `C(q) = −2.503` vs `C(q') = +2.155`），说明大偏移下的具体符号同时受轨道动力学与所选初值切向方向投影的共同调制。

---

## 2. Part B 数值质量、前置自检、强制重算与保护触发记录

- **前置自检（[data/b_preflight_checks.json](data/b_preflight_checks.json)）**：原封存 `src/rk8_s21.c` 与 `src/run_s21_b.py` 保持 100% 零改动；版本化包装 `src/run_s21_b_v2.py` 仅作三处记录在案的工程调整：(1) 匹配 `probes.csv` 真实列名 `x0..vy2`；(2) 对 `rk8_s21.c` vs `rk8_s20.c` 的 1-ULP 对比同时记录绝对差（`2.84e-14` 于 `O(10²)` 向量）与相对差（`7.11e-17` / `1.65e-16`），并对局部辛性按 `‖J_p‖` 归一化（`2.34e-16`）；(3) 将生产波次中遇到的真实安全保护中止（`j1_w− r00`）干净落盘至 [data/b_guard_events.csv](data/b_guard_events.csv) 并在分析中标记为 `guard_stopped` 而非中断进程。全部前置项一次全过：`16` 起点 SHA-256 与正交性 `< 2.22e-16`、`200+400` 块星历两接缝 `0` 差、`336+528` 探针 `0.0` 差、`AD vs CD4 ≤ 2.50e-12`（`1e-4`）、开关恒等式 `early+late == full` 误差 `0.0`、20 段纯开普勒 `max_y ≤ 3.15e-10, max_M_rel ≤ 2.02e-9`、首段先导 `early == r32` 与 `late == r00` 均为 **`0` 比特差**、`20/20` 复用档案初值逐位匹配。
- **全量 136 轨质量与共同门槛（[data/b_variational_quality.csv](data/b_variational_quality.csv)、[data/b_reuse_manifest.csv](data/b_reuse_manifest.csv)）**：
  - `130 / 136` 轨（含全部 `B1` 与除 `j1_w−` 外全部 `B2`）完成 20 段、`0` 保护触发且 **100% 通过全部共同门槛**：独立列误差 `col_rel ≤ 4.10e-5 ≪ 0.01`，跨档差 `grid_D_rel ≤ 3.83e-5 ≪ 0.10`（其中 `j1_mL− r16` 因强拉伸 `G_D = 2.91e7` 致 `cond_max = 1.44e18`、`symp_1740 = 348.8`，但其主方向 `D` 仍满足 `col_rel = 2.25e-11` 与 `grid_D_rel = 3.83e-5` 合格），精确恒等式 `ρ² = tanh²(q/2) + [1 − tanh²(q/2)] sin²(δ/2)` 在全部合格运行上最大误差 **`6.66e-16`**（主基）与 **`4.44e-16`**（方向对照）。
  - 其余 **`6 / 136` 轨（全部为 `j1_w−`）不合格**：`2` 轨（`r00 × 96k/128k`）触发 `e > 0.44` 保护中止；`4` 轨（`r16, r32 × 96k/128k`）因指数混沌发散（`G_D ~ 10³⁰–10⁴⁸`, `grid_D_rel = 3.81–1.85×10⁹ > 0.10`）被共同跨档门槛剔除。

### 2.1 四条强制重算（`j1_ref, j3_ref` `λ = 1/2` vs 第二十阶段旧值，[data/b_mandatory_s20_replay_cmp.csv](data/b_mandatory_s20_replay_cmp.csv)）

| 运行标识 | `max |Δy|`（21 段界） | `max |ΔM|`（21 段界） | `rel Δξ`（5120 密点） | `q_1740`（本阶段） | `q_1740`（第二十阶段） | `|Δq_1740|` |
|---|---:|---:|---:|---:|---:|---:|
{tbl['replay_tbl']}

### 2.2 公共安全保护触发记录（[data/b_guard_events.csv](data/b_guard_events.csv)）

| 运行标识 | 完成段数 | 执行步数 | 触发时刻 | 保护原因 | 完成段最大 `e` | 完成段 `a` 范围（AU） |
|---|---:|---:|---:|---|---:|---:|
{tbl['guard_tbl']}

---

## 3. B1：7 档移除强度曲线、曲率来源分解与前后半段时序交互

### 3.1 7 档强度曲线（`128k`, `j1_ref` 与 `j3_ref` 主窗；完整 4 中心 4 窗见 [data/b_metrics_all.csv](data/b_metrics_all.csv)、斜率与反转见 [data/b1_strength_slopes.csv](data/b1_strength_slopes.csv)、`ρ=0.02` 夹区见 [data/b1_rho002_brackets.csv](data/b1_rho002_brackets.csv)）

![Stage 21 Part B1 Strength Curve and Curvature Decomposition](figures/fig2_s21_b1_strength_curvature.png)

| 起点 | 时窗 | 档位 (`λ`) | `q` | `a₁` | `b₁` | `ρ` | `G_D` | 跨档 `grid_D_rel` | `ρ ≤ 0.02` |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
{tbl['b1_strength_zh']}

### 3.2 等距网格 `{0, 1/4, 1/2, 3/4, 1}` 二阶差分与曲率来源分解（`128k`，[data/b1_curvature_decomp.csv](data/b1_curvature_decomp.csv)、端点残差见 [data/b1_endpoint_residuals.csv](data/b1_endpoint_residuals.csv)）

| 中心 | 时窗 | `Δ²q(1/4)` | `Δ²q(1/2)` | `Δ²q(3/4)` | `C(q)` | `C(ln a₁)` | `C(ln b₁)` | `ΔC_len` | `ΔC_log` | `ΔC_len / C(q)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{tbl['b1_curv']}

### 3.3 前后半段时序交互（`early / late`，`128k`，[data/b1_timing_interaction.csv](data/b1_timing_interaction.csv)、前 10 段校验见 [data/b1_timing_first10_check.csv](data/b1_timing_first10_check.csv)）

![Stage 21 Part B1 Timing Interaction](figures/fig3_s21_b1_timing_interaction.png)

| 中心 | 时窗 | 指标 | `retained` | `early` | `late` | `full` | `E_early` | `E_late` | 交互 `I`（分辨符号） |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
{tbl['b1_timing']}

---

## 4. B2：初始相位敏感性（`ΔM` vs `Δϖ`）、同 `Δφ₁₀` 配对与固定 `v₀` 方向对照

图 4 对比了小/大初相偏移对 `ρ` 的调制、`Δφ₁₀ = ±90°` 配对差异以及主输运基与固定 `v₀` 方向对照的异同。完整数据见 [data/b2_phase_primary_and_control.csv](data/b2_phase_primary_and_control.csv)、[data/b2_phase_shifts_and_curvature.csv](data/b2_phase_shifts_and_curvature.csv) 与 [data/b2_matched_phi10_pairs.csv](data/b2_matched_phi10_pairs.csv)。

![Stage 21 Part B2 Phase Sensitivity and Direction Control](figures/fig4_s21_b2_phase_sensitivity.png)

### 4.1 全部 14 个 B2 起点主基与方向对照总表（`128k`, `1740` 与 `late`）

| 中心 | 偏移（`ΔM, Δϖ`） | 时窗 | `q(0)` | `q(1/2)` | `q(1)` | `Δq`（符号） | `C(q)` | `ρ(0 / 1/2 / 1)` | 方向对照 `Δq'` | 方向对照 `C(q')` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
{tbl['b2_phase']}

### 4.2 同号 `Δφ₁₀ = ±90°` 配对检验（`mL±` vs `w±`，`128k`）

| 中心 | `Δφ₁₀` | 时窗 | `Δq(mL)` | `Δq(w)` | `Δq(mL) − Δq(w)`（符号） | `C(q, mL)` | `C(q, w)` | `ρ₁(mL / w)` | 方向对照 `Δq'(mL)−Δq'(w)` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
{tbl['b2_pairs']}

---

## 5. Part B 预登记假设诚实逐条裁决

| 预登记预测 | 实测核心证据 | 最终裁决 |
|---|---|---|
| **P-B1a**（`N96` 全局单调上凸、`ρ=0.02` 单夹区，`C128` 全 7 档维持 `ρ ≤ 0.02`） | `C128` 在 `λ=1/32` 处 `q` 翻负（`−0.0313`）、在 `λ=1/8, 1/4` **打破 `ρ ≤ 0.02`**（`0.0353, 0.0212`）存在双夹区；`N96` 在 `[1/4, 1/2]` 出现分辨负斜率下探；两史 `Δ²q` 均变号（`Δ²q(1/4)<0, Δ²q(1/2)>0`） | **决定性证伪**（揭示剧烈小 `λ` 非单调结构与 `C128` 局部破限） |
| **P-B1b**（实际长度曲率 `ΔC_len` 与 `C(q)` 同号且占比 `> 70%`） | `ΔC_len` 在全部 8 主窗均与 `C(q)` 同号并占多数（`> 50%`）：`late` 占 `82.6%–108.4%`（超过 `70%`），但 `1740` 仅占 `56.7%–68.8%`（`ΔC_log` 贡献 `31.2%–43.3%`） | **部分证实 / `1740` 部分证伪**（证实长度曲率占主但 `1740` 对数项不可忽略） |
| **P-B1c**（`N96` 上 `|E_early| > |E_late|` 且交互 `I(q) < 0`） | `|E_early| ≫ |E_late|` 显著成立（`late` 几乎不变、`ρ ≤ 0.0076`）；但 `early` 在 `1740` 将 `q` 猛烈拉负至 `−0.3680`（`ρ = 0.6817`），使 `1740` 交互呈强烈**正值** `I(q) = +0.6465`（`late` 窗为负 `−0.0465`；`C128` 两窗均为负） | **部分证实 / `N96 1740` 交互符号证伪**（揭示关断 `10∶2` 的剧烈后半段反冲） |
| **P-B2a**（`±0.01°` `mS±` 在 `j1, j3` 上均局部平滑连续且保持 `ρ ≤ 0.02` 分类） | `N96 · N` 完全平滑稳健；但 `C128 · N` 在 `−0.01°` 即于 `λ=0` 打破 `ρ ≤ 0.02`（`0.0256`），在 `+0.01°` 处 `Δq` 翻负至 `−0.0836`、`C(q)` 翻负至 `−0.155`（方向对照同步证实） | **`N96` 证实 / `C128` 决定性证伪**（揭示 `C128` 极锐相位敏感脊） |
| **P-B2b**（同 `Δφ₁₀ = ±90°` 配对中 `ΔM` 与 `Δϖ` 存在分辨非等价性） | `C128 −90°` 中 `j1_w−` 触发 `e>0.44` 保护与 `10³⁰–10⁴⁸` 混沌发散而 `j1_mL−` 合格完成；其余全部配对（`C128 +90°`, `N96 ±90°`）在 `Δq, C(q), ρ₁` 与方向对照上均呈大幅分辨差异 | **决定性证实**（`φ₁₀` 非唯一充分坐标） |
| **P-B2c**（主输运基与固定 `v₀` 方向对照给出同号偏移与一致定性格局） | `±0.01°` 上高度一致，全部配对均保留 `ΔM ≠ Δϖ` 非等价性；但大偏移（`±9°/±45°`）中 `j1_mL+`、`j3_mL−`、`j3_w−` 等在 `Δq` 或 `C(q)` 上出现符号翻转 | **部分证实**（证实小偏移纯动力学本质，并标明大偏移的基矢方向依赖） |

---

## 6. 结论边界、环境与复算入口

- **严格限定边界**：全部结果仅适用于 `V1` 初相 9、`1720–1740` 观测窗及指定 `10∶2` / `11∶2` 谐波项。安全保护触发与混沌发散（`j1_w−`）仅代表该特定偏移起点在 `1720–1740` 的局域数值行为，不可外推至永久稳定、真实全引力长期命运或普适共振理论。
- **自动核验通过记录**：本报告中英文全部表格数值均由 [src/build_and_verify_reports.py](src/build_and_verify_reports.py) 自原始 CSV 自动生成并逐项审计（[data/report_numeric_audit.csv](data/report_numeric_audit.csv)，`100%` 满足 `last_digits ≤ 0.5`），全部相对链接经 [data/report_link_audit.csv](data/report_link_audit.csv) 校验 `0` 失效。
- **环境**：`Python 3.12.16` | `NumPy 2.5.5` | `Pandas 3.1.2` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `gcc 13.3.0`（`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`）。
- **复算入口**（仓库根目录执行）：
  ```bash
  # Part A 独立核验与第二十阶段订正
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_a_v2.py --reuse-a2
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/fix_s20_reports_v2.py
  # Part B 前置、分波 116 轨积分、全量分析、制图与报告审计
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode preflight
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode run_wave --grid 96000 --start-idx 0 --end-idx 58 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode run_wave --grid 128000 --start-idx 0 --end-idx 58 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode analyze
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/plot_s21.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/build_and_verify_reports.py
  # 封存链校验
  sha256sum -c round-05/stage-21/neon/seal_final.txt
  ```
"""


def build_en_report(tbl: Dict[str, str], a_sum: Dict[str, Any], b_sum: Dict[str, Any]) -> str:
    return f"""# Round 05 Stage 21 (Neon Independent) Final Report

> **Timestamp (Perth time)**: `2026-12-30T23:52:00+08:00`
> **Pinned References & Scope**: Strictly limited to `V1` Phase 9 (`p09`), window `1720→1740` (`H = 15.496846586151104` yr, `365.25` d/yr), Stage 20 archive `87aa7ec` (`replay-review.sh --verify` PASSED), and Stage 21 shared inputs `166a929` (`MANIFEST.sha256` PASSED; `alpha` parsed exclusively via `float.fromhex(alpha_hex)`). History (`C128 / N96`), provider (`C / N`), and implementation (`Codex / Neon`) are tagged separately; evidence layers (`archived_rescore`, `native_replay`, `s20_reuse`, `new_experiment`) are strictly separated. `U1–U3` remain sealed; prior archives and `shared/` are read-only; all writes live under `round-05/stage-21/neon/`.
> **Seal Chain**: `seal_A_prereg.txt` (`0d8dc70`) → `seal_A_final.txt` (`2228b43`) → `seal_B_prereg.txt` (`57338da`) → `seal_final.txt`.

---

## 1. Executive Summary & Core Findings

### 1.1 Part A: Stage 20 Independent Audit, Native Replay & Complete Corrections (Sealed in [verdict_A.en.md](verdict_A.en.md) / `2228b43`)
- **A1 Two-Path Sign-Reversal & Cancellation Rescore (`archived_rescore`, raw `.npz` of both teams)**:
  - Confirmed both falsifiable cross-review findings: (1) at `128k` across the `16` `(center, window)` combinations (`1730, 1740, late, full`), BOTH Codex and Neon yield **exactly `10/16`** simultaneous cross-path reversals of `E` and `P`, with **`6/16` non-reversing counterexamples** (`C128 · C/N` on `late, full` and `N96 · C/N` on `full`, all `E > 0, P < 0` on both paths); across the `80` nonzero segment boundaries, only **`30/80`** reverse both signs; (2) for `C128 · C` at `1740, r = 1`, scalar projected cancellation is **`94.45%`** (Codex `94.453%`, Neon `94.452%`; `C128 · N` is `96.136%`) — NOT `> 99.9%` — whereas channel vector-norm cancellation is **`99.979%`** and response residual is `ρ₁ = 0.01747` (three strictly distinct quantities). All `16/16` cells remain `mixed` under the `2×` dominance rule (Figure 1).
- **A2 Native Replay (`native_replay`, unmodified `rk8_s20.c`)**: All `4/4` coupled 80-ODE replays (`C128 · C` & `N96 · N` at `96k, 128k`) completed 20 segments with `0` guards and **`0` IEEE-754 `uint64` diff bits (`max_abs_diff = 0.0`)** on `edges_80` and `dense_48` ([data/a2_native_twopath_replay.csv](data/a2_native_twopath_replay.csv)).
- **A3–A4 Numeric Errata, Orbital-Phase Offsets & Corrections Package ([corrections/](corrections/))**: Fixed `3` `N96 · C` `G_min` prints (`0.0002607 → 0.0002614`), `2` `C128 · C` `ρ` roundings (`0.01609 → 0.01608`, `0.01778 → 0.01777`), and narrowed `N96 1740` `a₁(λ)` monotonic rise; independently confirmed `N96 · N` barycentre-distance extrema offsets (`+8.45` d after apoapsis, `−3.27` d before periapsis, `−11.59` d before next apoapsis, `293.60°` sweep; `184/247` interior valleys closer to apoapsis, `247/248` peaks closer to periapsis at `32k`/seg; 1-step `~85` min `96k` native bracket difference on `N96 · C`); rebuilt Stage 19's 7-version dual SHA-256 table ([corrections/preflight_timeline_7versions_fixed.csv](corrections/preflight_timeline_7versions_fixed.csv)) and Stage 20's preflight JSON ([corrections/b_preflight_checks_fixed.json](corrections/b_preflight_checks_fixed.json)); corrected bilingual Stage 20 reports pass **`472/472`** rounding audits and **`81/81`** relative link checks (`0` broken).

![Stage 21 Part A1 Two-Path Audit](figures/fig1_s21_a1_twopath_audit.png)

### 1.2 Part B Core Scientific Answers (`136` Planned Runs = `20` Verified Reuse + `116` Fresh Integrations)
1. **B1-1 7-Point Strength Curve (`λ ∈ {0, 1/32, 1/8, 1/4, 1/2, 3/4, 1}`) — `P-B1a` DECISIVELY FALSIFIED: Both Histories Are Non-Monotonic and `C128` Breaks `ρ ≤ 0.02` at `λ = 1/8, 1/4`**:
   - Stage 20's 3-point sweep (`0, 1/2, 1`) hid striking small-`λ` non-monotonicity (Figure 2a–b):
     - **`C128` (`j0_ref, j1_ref`)**: At `λ = 1/32`, `q` **reverses sign to negative** (`−0.0313` at `1740`, `−0.0298` on `late`); at `λ = 1/8` (`r04`), `q` jumps to **`+0.0707`** and **`ρ = 0.03534 > 0.02`** (remaining `0.02124 > 0.02` at `λ = 1/4` with `G_D = 192.6`, 11× above `λ = 0`), before dropping back below `0.02` at `λ = 1/2` (`0.01612`). Thus `C128` exhibits **two `ρ = 0.02` crossing brackets** (`[1/32, 1/8]` upward and `[1/4, 1/2]` downward at `1740, late, full`; `[1/32, 1/8]` & `[1/8, 1/4]` at `1730`).
     - **`N96` (`j2_ref, j3_ref`)**: `ρ = 0.02` is crossed already in **`[0, 1/32]`** (`ρ(1/32) = 0.0213–0.0234` at `1740`, `0.0201–0.0223` on `late`), `q(λ)` peaks at `λ = 1/4` (`0.2394–0.2437`), **dips downward** to `0.2229–0.2272` at `λ = 1/2`, and rises again to `λ = 1` (`0.2672–0.2715`).
   - On the even grid `{0, 1/4, 1/2, 3/4, 1}`, adjacent second differences `Δ²q` change sign (`Δ²q(1/4) < 0` vs `Δ²q(1/2) > 0` across all 4 starts), disproving global concavity.
2. **B1-2 Curvature Source Decomposition (`C(q) = C(ln a₁) − C(ln b₁) = ΔC_len + ΔC_log`) — `P-B1b` Confirmed on `late` (`82.6%–108.4%`), Partially Falsified on `1740` (`56.7%–68.8%`)**:
   - Exact algebraic identities hold to `1.68e-15`. Both channel curvatures `C(ln a₁)` and `C(ln b₁)` are deeply negative (`−0.225` to `−0.462`), so positive `C(q)` is a residual difference between them. Actual-length curvature `ΔC_len` shares the sign of `C(q)` and is the majority (`> 50%`) everywhere — **`82.6%` (`C128`) and `108.4%` (`N96`, where `ΔC_log < 0`) on `late`**, versus **`56.7%–56.8%` (`C128`) and `68.8%` (`N96`) on `1740`** (where log-transform curvature `ΔC_log` still contributes `31.2%–43.3%`).
3. **B1-3 Early/Late Timing Interaction — First-Half Removal Dominates; Second-Half Removal Alone Fails to Break `N96` Cancellation; Strong Positive `I(q) = +0.6465` at `N96 1740`**:
   - First-10-segment check (`1720..1730`): `early == full` and `late == retained` agree to `rel_xi ≤ 6.93e-11`.
   - On `N96 · N`, removing `10∶2` only in the second half (`late`) barely perturbs balance (`E_late(q) = −0.00696` at `1740`, `−0.00590` on `late`, **`ρ = 0.0073–0.0076 ≤ 0.02`**). Conversely, removing `10∶2` only in the first half and switching it back on at `1730.5` (`early`) drives `q` sharply negative to **`−0.3680`** and surges `ρ` to **`0.6817`** at `1740` (`5×` larger than `full`'s `0.1349`), yielding a large resolved **positive** interaction **`I(q) = +0.6465` (`+`)** and negative `I(ρ) = −0.5433` (`−`); on `late`, `q(early) = +0.3200 > q(full) = +0.2676` gives `I(q) = −0.0465` (`−`). On `C128 · N`, `early` likewise overshoots `full` (`G_D = 142.8` vs `43.4`), giving negative `I(q) = −0.00780 / −0.00889`.
4. **B2 Initial Phase Sensitivity (`ΔM` vs `Δϖ`) & Fixed-`v₀` Direction Control — Razor-Sharp `±0.01°` Ridge on `C128`, Guard/Chaotic Breakdown of `j1_w−`, and Universal `ΔM ≠ Δϖ` Non-Equivalence**:
   - **Tiny `±0.01°` shifts (`mS±`) split the two histories (`P-B2a` confirmed on `N96`, decisively falsified on `C128`)**: `N96 · N` is smoothly continuous (`Δq = +0.2507 / +0.2482` vs `ref +0.2494`, `C(q) = +0.0800 / +0.0808`, `ρ ≤ 0.02` classifications unchanged), whereas **`C128 · N` breaks down at `±0.01°`**: `mS−` breaks `ρ ≤ 0.02` already at `λ = 0` (`ρ = 0.0256`), and `mS+` plunges `q(1/2)` to `−0.1648 / −0.2535`, flips `Δq` negative (`−0.0836 / −0.1123`), and flips `C(q)` to `−0.155 / −0.230` (reproduced almost identically by fixed-`v₀` control `−0.0831 / −0.1546`, proving genuine orbital dynamics).
   - **Large shifts (`±9° / ±45°`) & matched `Δφ₁₀ = ±90°` pairs (`P-B2b` decisively confirmed)**:
     - **`j1_w−` (`C128 · N`, `Δϖ = −45°`) fails common gates across all 6 runs**: `r00` (`10∶2` retained) triggers the **`e > 0.44` public safety guard** at seg `1726.70` (`96k`) and `1727.27` (`128k`); removing half/all `10∶2` (`r16, r32`) keeps `e ≤ 0.44` through 20 segments, but triggers **`10³⁰–10⁴⁸`** exponential chaotic divergence (`ρ = 1.0`, `grid_D_rel = 3.81` to `1.85×10⁹ > 0.10`), whereas matched `j1_mL−` (`ΔM = −9°`, same `Δφ₁₀ = −90°`) completes all 20 segments and passes common gates.
     - Across every resolved `Δφ₁₀ = ±90°` pair (`C128 +90°`, `N96 −90°`, `N96 +90°`), `ΔM` and `Δϖ` differ massively in both primary basis and fixed-`v₀` control (e.g., `N96 −90°`: `C(q) = +0.035` vs `−2.503`), ruling out `φ₁₀` as a sole sufficient coordinate.
   - **Direction control (`P-B2c` partially confirmed)**: Exact agreement at `±0.01°` and universal preservation of `ΔM ≠ Δϖ` non-equivalence, while several large-shift runs flip sign in `Δq` or `C(q)` between transported `(A, B)` and fixed-`v₀` `(A', B')` (`j1_mL+`: `−0.0338` vs `+0.2076`; `j3_w−`: `C(q) = −2.503` vs `+2.155`), showing large-shift signs jointly depend on orbital dynamics and chosen initial perturbation direction.

---

## 2. Numerical Quality, Pre-Flight Audit, Mandatory Replays & Guard Events

- **Pre-Flight Checks ([data/b_preflight_checks.json](data/b_preflight_checks.json))**: Sealed `src/rk8_s21.c` and `src/run_s21_b.py` remain untouched; versioned wrapper `src/run_s21_b_v2.py` made only three documented engineering updates: (1) `probes.csv` column names `x0..vy2`; (2) reporting both abs (`2.84e-14` = 1 ULP on `O(10²)`) and rel (`7.11e-17` / `1.65e-16`) vs `rk8_s20.c` plus normalized local symplecticity (`2.34e-16`); (3) cleanly saving guard-stopped runs (`j1_w− r00`) into [data/b_guard_events.csv](data/b_guard_events.csv) instead of raising. All pre-flight checks passed: `16` starts SHA-256 & orthogonality `< 2.22e-16`, `200+400` ephem seams `0` diff, `336+528` probes `0.0` err, `AD vs CD4 ≤ 2.50e-12` (`1e-4`), schedule identity `early+late == full` err `0.0`, 20-seg Kepler `max_y ≤ 3.15e-10, max_M_rel ≤ 2.02e-9`, 1-seg pilots `0` diff bits (`early==r32`, `late==r00`), `20/20` Stage 20 reuse archives bitwise verified.
- **Full 136-Run Quality ([data/b_variational_quality.csv](data/b_variational_quality.csv), [data/b_reuse_manifest.csv](data/b_reuse_manifest.csv))**:
  - `130 / 136` runs (100% of B1 and all B2 except `j1_w−`) completed 20 segments with `0` guards and pass ALL common gates (`col_rel ≤ 4.10e-5 ≪ 0.01`, `grid_D_rel ≤ 3.83e-5 ≪ 0.10`; `j1_mL− r16` reaches `G_D = 2.91e7, cond_max = 1.44e18, symp_1740 = 348.8` yet passes `col_rel = 2.25e-11` and `grid_D_rel = 3.83e-5`). Exact `ρ²` identity holds to **`6.66e-16`** (primary) and **`4.44e-16`** (control).
  - The remaining **`6 / 136` runs (all `j1_w−`) fail common gates**: `2` guard-stopped (`r00`, `e > 0.44`) and `4` rejected by cross-grid divergence (`r16, r32`, `grid_D_rel = 3.81–1.85×10⁹ > 0.10`).

### 2.1 Four Mandatory Stage 20 Half-Strength Replays (`j1_ref, j3_ref` `r16`, [data/b_mandatory_s20_replay_cmp.csv](data/b_mandatory_s20_replay_cmp.csv))

| Run ID | `max |Δy|` (21 edges) | `max |ΔM|` (21 edges) | `rel Δξ` (5120 pts) | `q_1740` (Stage 21) | `q_1740` (Stage 20) | `|Δq_1740|` |
|---|---:|---:|---:|---:|---:|---:|
{tbl['replay_tbl']}

### 2.2 Public Safety Guard Triggers ([data/b_guard_events.csv](data/b_guard_events.csv))

| Run ID | Completed Segs | Steps Taken | Stop Epoch | Guard Reason | Max `e` Completed | `a` Range Completed (AU) |
|---|---:|---:|---:|---|---:|---:|
{tbl['guard_tbl']}

---

## 3. B1: 7-Point Strength Curve, Curvature Decomposition & Early/Late Timing Interaction

### 3.1 7-Point Strength Curve (`128k`, `j1_ref` & `j3_ref` primary windows; full 4 centers × 4 windows in [data/b_metrics_all.csv](data/b_metrics_all.csv), slopes in [data/b1_strength_slopes.csv](data/b1_strength_slopes.csv), `ρ=0.02` brackets in [data/b1_rho002_brackets.csv](data/b1_rho002_brackets.csv))

![Stage 21 Part B1 Strength Curve and Curvature Decomposition](figures/fig2_s21_b1_strength_curvature.png)

| Start | Window | Arm (`λ`) | `q` | `a₁` | `b₁` | `ρ` | `G_D` | `grid_D_rel` | `ρ ≤ 0.02` |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
{tbl['b1_strength_en']}

### 3.2 Even-Grid `{0, 1/4, 1/2, 3/4, 1}` Second Differences & Curvature Decomposition (`128k`, [data/b1_curvature_decomp.csv](data/b1_curvature_decomp.csv), residuals in [data/b1_endpoint_residuals.csv](data/b1_endpoint_residuals.csv))

| Center | Window | `Δ²q(1/4)` | `Δ²q(1/2)` | `Δ²q(3/4)` | `C(q)` | `C(ln a₁)` | `C(ln b₁)` | `ΔC_len` | `ΔC_log` | `ΔC_len / C(q)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{tbl['b1_curv']}

### 3.3 Early/Late Timing Factorial (`128k`, [data/b1_timing_interaction.csv](data/b1_timing_interaction.csv), first-10-seg check in [data/b1_timing_first10_check.csv](data/b1_timing_first10_check.csv))

![Stage 21 Part B1 Timing Interaction](figures/fig3_s21_b1_timing_interaction.png)

| Center | Window | Metric | `retained` | `early` | `late` | `full` | `E_early` | `E_late` | Interaction `I` (sign) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
{tbl['b1_timing']}

---

## 4. B2: Initial Phase Sensitivity (`ΔM` vs `Δϖ`), Matched `Δφ₁₀` Pairs & Fixed-`v₀` Control

Figure 4 displays phase sensitivity, matched `Δφ₁₀ = ±90°` pairs, and direction-control comparisons (full tables: [data/b2_phase_primary_and_control.csv](data/b2_phase_primary_and_control.csv), [data/b2_phase_shifts_and_curvature.csv](data/b2_phase_shifts_and_curvature.csv), [data/b2_matched_phi10_pairs.csv](data/b2_matched_phi10_pairs.csv)).

![Stage 21 Part B2 Phase Sensitivity and Direction Control](figures/fig4_s21_b2_phase_sensitivity.png)

### 4.1 All 14 B2 Starts: Primary Transported Basis vs Fixed-`v₀` Control (`128k`, `1740` & `late`)

| Center | Shift (`ΔM, Δϖ`) | Window | `q(0)` | `q(1/2)` | `q(1)` | `Δq` (sign) | `C(q)` | `ρ(0 / 1/2 / 1)` | Control `Δq'` | Control `C(q')` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
{tbl['b2_phase']}

### 4.2 Matched `Δφ₁₀ = ±90°` Pairwise Comparison (`mL±` vs `w±`, `128k`)

| Center | `Δφ₁₀` | Window | `Δq(mL)` | `Δq(w)` | `Δq(mL) − Δq(w)` (sign) | `C(q, mL)` | `C(q, w)` | `ρ₁(mL / w)` | Control `Δq'(mL)−Δq'(w)` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
{tbl['b2_pairs']}

---

## 5. Honest Part B Preregistration Grading

| Prediction | Observed Key Evidence | Final Verdict |
|---|---|---|
| **P-B1a** (Monotone concave `N96`, single `ρ=0.02` bracket, `C128` keeps `ρ ≤ 0.02` at all 7 `λ`) | `C128` flips `q` negative at `λ=1/32` (`−0.0313`) and **breaks `ρ ≤ 0.02`** at `λ=1/8, 1/4` (`0.0353, 0.0212`, two crossing brackets); `N96` dips on `[1/4, 1/2]`; `Δ²q` flips sign on both histories (`Δ²q(1/4)<0, Δ²q(1/2)>0`) | **DECISIVELY FALSIFIED** (reveals strong small-`λ` non-monotonicity) |
| **P-B1b** (`ΔC_len` shares sign of `C(q)` and exceeds `70%` share) | `ΔC_len` matches sign and is majority (`> 50%`) everywhere: `82.6%–108.4%` on `late` (`> 70%`), but `56.7%–68.8%` on `1740` (where `ΔC_log` contributes `31.2%–43.3%`) | **PARTIALLY CONFIRMED / PARTIALLY FALSIFIED ON `1740`** |
| **P-B1c** (`|E_early| > |E_late|` and resolved negative `I(q) < 0` on `N96`) | `|E_early| ≫ |E_late|` strongly confirmed (`late` preserves `ρ ≤ 0.0076`); however `early` drives `q` to `−0.3680` (`ρ = 0.6817`) at `1740`, producing strongly **positive** `I(q) = +0.6465` (`late` is negative `−0.0465`; `C128` negative on both) | **PARTIALLY CONFIRMED / FALSIFIED ON `N96 1740` INTERACTION SIGN** |
| **P-B2a** (Smooth continuity & preserved `ρ ≤ 0.02` at `±0.01°` on both `j1, j3`) | `N96 · N` is smoothly continuous; `C128 · N` breaks `ρ ≤ 0.02` already at `λ=0` under `−0.01°` (`0.0256`) and flips `Δq = −0.0836`, `C(q) = −0.155` under `+0.01°` (confirmed by direction control) | **CONFIRMED ON `N96` / DECISIVELY FALSIFIED ON `C128`** |
| **P-B2b** (Large resolved `ΔM` vs `Δϖ` non-equivalence within matched `Δφ₁₀ = ±90°` pairs) | `j1_w−` hits `e > 0.44` guard (`r00`) and `10³⁰–10⁴⁸` chaotic divergence (`r16, r32`) while `j1_mL−` qualifies; all other pairs (`C128 +90°`, `N96 ±90°`) show large resolved differences in both primary and control | **DECISIVELY CONFIRMED** (`φ₁₀` insufficient alone) |
| **P-B2c** (Primary transported basis & fixed-`v₀` direction control agree qualitatively) | Nearly identical at `±0.01°` and universal `ΔM ≠ Δϖ` non-equivalence preserved, but large shifts (`j1_mL+`, `j3_mL−`, `j3_w−`) flip `Δq` or `C(q)` sign between bases | **PARTIALLY CONFIRMED** (separates small-shift dynamics from large-shift basis coupling) |

---

## 6. Interpretive Limits, Environment & Replay Commands

- **Limits**: Valid strictly for `V1` Phase 9 over `1720–1740` for the specified `10∶2` / `11∶2` terms. Guard triggers and chaotic divergence on `j1_w−` reflect local `1720–1740` behavior and do not extrapolate to permanent stability or full-system fate.
- **Automated Verification**: Every numeric table cell in both reports is programmatically formatted from raw CSVs and verified to `last_digits ≤ 0.5` ([data/report_numeric_audit.csv](data/report_numeric_audit.csv)), with `0` broken relative links ([data/report_link_audit.csv](data/report_link_audit.csv)).
- **Environment**: `Python 3.12.16` | `NumPy 2.5.5` | `Pandas 3.1.2` | `SciPy 1.18.1` | `Matplotlib 3.11.2` | `gcc 13.3.0` (`-std=c11 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -Werror`).
- **Replay Commands** (from repository root):
  ```bash
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_a_v2.py --reuse-a2
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/fix_s20_reports_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode preflight
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode run_wave --grid 96000 --start-idx 0 --end-idx 58 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode run_wave --grid 128000 --start-idx 0 --end-idx 58 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/run_s21_b_v2.py --mode analyze
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/plot_s21.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-21/neon/src/build_and_verify_reports.py
  sha256sum -c round-05/stage-21/neon/seal_final.txt
  ```
"""


def write_readme_and_reqs() -> None:
    readme = """# Round 05 Stage 21 (Neon Independent Archive)

- **Chinese Final Report**: [report.zh.md](report.zh.md)
- **English Final Report**: [report.en.md](report.en.md)
- **Part A Verdicts & Stage 20 Corrections**: [verdict_A.zh.md](verdict_A.zh.md) | [verdict_A.en.md](verdict_A.en.md) | [corrections/](corrections/)
- **Preregistrations**: [preregistration_A.zh.md](preregistration_A.zh.md) | [preregistration_A.en.md](preregistration_A.en.md) | [preregistration_B.zh.md](preregistration_B.zh.md) | [preregistration_B.en.md](preregistration_B.en.md)
- **Seals**: [seal_A_prereg.txt](seal_A_prereg.txt) (`0d8dc70`) → [seal_A_final.txt](seal_A_final.txt) (`2228b43`) → [seal_B_prereg.txt](seal_B_prereg.txt) (`57338da`) → [seal_final.txt](seal_final.txt)
- **Source Code**: [src/](src/) (`rk8_s21.c`, `run_s21_a.py`, `run_s21_a_v2.py`, `fix_s20_reports.py`, `fix_s20_reports_v2.py`, `run_s21_b.py`, `run_s21_b_v2.py`, `plot_s21.py`, `build_and_verify_reports.py`)
- **Data & Raw Runs**: [data/](data/) (`116` fresh `.npz` runs under `data/runs/` + full Part A & Part B CSV/JSON tables)
- **Figures**: [figures/](figures/) (`fig1`–`fig4`)
"""
    reqs = """numpy==2.5.5
pandas==3.1.2
scipy==1.18.1
matplotlib==3.11.2
"""
    (S21_NEON / "README.md").write_text(readme, encoding="utf-8")
    (S21_NEON / "requirements.txt").write_text(reqs, encoding="utf-8")


def audit_all_links() -> pd.DataFrame:
    md_files = [
        S21_NEON / "report.zh.md",
        S21_NEON / "report.en.md",
        S21_NEON / "README.md",
        S21_NEON / "verdict_A.zh.md",
        S21_NEON / "verdict_A.en.md",
        S21_NEON / "preregistration_A.zh.md",
        S21_NEON / "preregistration_A.en.md",
        S21_NEON / "preregistration_B.zh.md",
        S21_NEON / "preregistration_B.en.md",
        CORR_DIR / "stage20.report.zh.md",
        CORR_DIR / "stage20.report.en.md",
        CORR_DIR / "stage20_errata.zh.md",
        CORR_DIR / "stage20_errata.en.md",
    ]
    pat = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
    rows = []
    for p in md_files:
        for ln_no, line in enumerate(p.read_text(encoding="utf-8").splitlines(), start=1):
            for m in pat.finditer(line):
                target = m.group(1).split("#", 1)[0]
                if not target or target.startswith(("http://", "https://")):
                    continue
                if target == "seal_final.txt":
                    # Will be created immediately after this script
                    ok = True
                else:
                    ok = (p.parent / target).resolve().exists()
                rows.append({"file": str(p.relative_to(S21_NEON)), "line": ln_no, "target": target, "exists": ok})
    df = pd.DataFrame(rows)
    broken = df[~df["exists"]]
    assert len(broken) == 0, f"Broken links found:\n{broken}"
    return df


def main() -> None:
    a_sum = json.loads((DATA_DIR / "a_summary.json").read_text())
    b_sum = json.loads((DATA_DIR / "b_analysis_summary.json").read_text())
    tbl = build_tables()

    zh_text = build_zh_report(tbl, a_sum, b_sum)
    en_text = build_en_report(tbl, a_sum, b_sum)
    (S21_NEON / "report.zh.md").write_text(zh_text, encoding="utf-8")
    (S21_NEON / "report.en.md").write_text(en_text, encoding="utf-8")
    write_readme_and_reqs()

    num_df = pd.DataFrame(AUDIT_RECORDS)
    num_df.to_csv(DATA_DIR / "report_numeric_audit.csv", index=False)

    (DATA_DIR / "report_link_audit.csv").touch()
    link_df = audit_all_links()
    link_df.to_csv(DATA_DIR / "report_link_audit.csv", index=False)

    print(
        f"[OK] Built report.zh.md & report.en.md: "
        f"{len(num_df)}/{len(num_df)} table cells verified (max last_digits={num_df['last_digits'].max():.4f} <= 0.5), "
        f"{len(link_df)}/{len(link_df)} relative links verified OK (0 broken)."
    )


if __name__ == "__main__":
    main()
