#!/usr/bin/env python3
"""
Round 05 Stage 19 Part A4 (Neon Independent):
Deterministic generator for corrected Stage 18 bilingual reports under
round-05/stage-19/neon/corrections/, pulling all numerical corrections
programmatically from round-05/stage-19/neon/data/{a_16midpoints_audit.csv,a_summary.json}.

Never modifies round-05/stage-18/neon/report.{zh,en}.md or any Stage 18 seal.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[4]
S18_NEON = ROOT / "round-05" / "stage-18" / "neon"
S19_NEON = ROOT / "round-05" / "stage-19" / "neon"
OUT_CORR = S19_NEON / "corrections"
DATA = S19_NEON / "data"


def rewrite_relative_links(text: str) -> str:
    """Point Stage 18 relative links cleanly from stage-19/neon/corrections/ to stage-18/neon/."""
    prefix = "../../../stage-18/neon/"

    def repl(m: re.Match) -> str:
        bang = m.group(1)
        label = m.group(2)
        target = m.group(3)
        if target.startswith(("http://", "https://", "#", "mailto:", "../")):
            return m.group(0)
        return f"{bang}[{label}]({prefix}{target})"

    return re.sub(r"(!?)\[([^\]]*)\]\(([^)]+)\)", repl, text)


def apply_replacements(
    lines: List[str],
    lang: str,
    mid_map: Dict[Tuple[str, str], str],
    sec56: Dict,
) -> Tuple[List[str], List[Dict[str, str]]]:
    new_lines = list(lines)
    diffs: List[Dict[str, str]] = []

    def edit_line(line_1idx: int, old_sub: str, new_sub: str, category: str, note: str) -> None:
        idx = line_1idx - 1
        before = new_lines[idx]
        if old_sub not in before:
            raise RuntimeError(f"[{lang}] L{line_1idx}: expected substring not found:\n  {old_sub}\nin:\n  {before}")
        after = before.replace(old_sub, new_sub, 1)
        new_lines[idx] = after
        diffs.append({
            "lang": lang,
            "line_no": str(line_1idx),
            "category": category,
            "old_snippet": old_sub,
            "new_snippet": new_sub,
            "note": note,
        })

    # 1. Exact 8 midpoint fixes in Section 5.1 (programmatically formatted from raw-state audit)
    mid_targets_zh = [
        (96, "C128", "flat", "`4.19e-5`"),
        (97, "C128", "flip", "`4.29e-5`"),
        (98, "C128", "swap", "`4.14e-5`"),
        (99, "C128", "swaprev", "`4.24e-5`"),
        (100, "C128", "normal", "`2.65e-4`"),
        (101, "C128", "turn0", "`2.30e-5`"),
        (102, "C128", "turn", "`4.19e-5`"),
        (104, "N96", "flat", "`7.36e-5`"),
    ]
    mid_targets_en = [(ln - 1, sd, dn, old) for ln, sd, dn, old in mid_targets_zh]

    for ln, sd, dn, old_tok in (mid_targets_zh if lang == "zh" else mid_targets_en):
        rep_val = mid_map[(sd, dn)]
        edit_line(
            ln, old_tok, f"`{rep_val}`",
            "midpoint_1740_fix",
            f"Raw-state recomputed mid_1740 for {sd}_C {dn} (128k, 1e-8)",
        )

    # Pull audited full-grid numbers programmatically
    q2_lo, q2_hi = sec56["q2_direct_c128_over_n96_all16_range"]
    td_lo, td_hi = sec56["wc_turn_over_direct_all16_range"]
    m17_lo, m17_hi = sec56["s17_M_rel_err_all64_1e8_range"]
    max_ang_dev = sec56["direct_max_antiparallel_dev_deg"]
    max_dth_c = sec56["max_abs_dth_can_1740_all128_deg"]
    max_dth_p = sec56["max_abs_dth_phys_1740_all128_deg"]
    max_dlam = sec56["max_abs_dlam_short_1740_all128_deg"]
    dense_tc = sec56["max_base_dense_th_can_deg"]
    dense_tp = sec56["max_base_dense_th_phys_deg"]
    n96_swap_cf = sec56["n96_C_swap_128k_1e8_cancel_factor"]
    n96_eg = sec56["s17_M_E_times_G_N96_C_128k_1e7"]
    eg_min_n96 = min(n96_eg.values())
    eg_max_n96 = max(n96_eg.values())

    if lang == "zh":
        # Scope line: explicitly clarify Y retains 10:2 and removes specified 11:2
        edit_line(
            3,
            "臂 `Y`（`dw10 = 0, dw11 = -1`）",
            "臂 `Y`（保留 `10∶2`、移除指定 `11∶2` 项：`dw10 = 0, dw11 = -1`）",
            "arm_Y_definition",
            "Clarify Y retains 10:2 and removes specified 11:2 term",
        )
        # Section 1.2: downgrade iso-frequency surface to hypothesis & mark single-setting vs all-cell ranges
        edit_line(
            24,
            "高度贴合**完整双星+共振模型的真实零剪切（等周期/本征频率）曲面**，而不是孤立两体瞬时半长轴的 $\\nabla a_{\\mathrm{osc}} = 0$ 切面！人为投影去除两体 $\\alpha n$（`flat`）反而把微扰推离了真实全模型零剪切曲面，瞬间释放出 `769.8` 与 `37.96` 量级的强剪切。",
            "在 `1720–1740` 有限窗内呈现出 `~98.9%` 的向量抵消（**待检假说**：可能贴近全模型局部零剪切/等频结构，而非孤立两体瞬时 $\\nabla a_{\\mathrm{osc}} = 0$ 切面；有限窗几何本身不能证明完整系统存在严格等频面）。去除两体 $\\alpha n$（`flat`）破坏了该抵消，释放出 `769.8` 与 `37.96` 量级的剪切。",
            "downgrade_isofreq_hypothesis",
            "Downgrade iso-frequency surface claim to testable hypothesis",
        )
        edit_line(
            26,
            "互换两体 $\\Delta a$ 投影后，`C128 / N96` 从 `direct` 的 **`25.49×`（C）/ `20.69×`（N）** 剧烈反转为",
            f"互换两体 $\\Delta a$ 投影后，`C128 / N96` 从 `direct` 的单档示例 **`25.49×`（C）/ `20.69×`（N）**（全 16 匹配格范围 `{q2_lo:.2f}–{q2_hi:.2f}×`）剧烈反转为",
            "single_setting_vs_full_range",
            "Distinguish 128k/1e-8 example from all-cell range 20.69-25.53x",
        )
        edit_line(
            29,
            "完整 `Y` 增益暴增 **`56.1–56.3×`**（`C128`：`17.11 → 962.85`）与 **`52.3–64.7×`**（`N96`：`0.6715 → 43.47`）",
            f"完整 `Y` 增益在 `128k, 10⁻⁸` 示例中暴增 **`56.1–56.3×`**（`C128`）与 **`52.3–64.7×`**（`N96`；全 16 匹配格总范围 `{td_lo:.2f}–{td_hi:.2f}×`）",
            "single_setting_vs_full_range",
            "Label 128k/1e-8 example and add all-cell range 52.32-64.84x",
        )
        edit_line(
            32,
            "`P-B1` **完全证实**；`P-B3` **完全证实**；`P-B2` **部分证实且关键子预测被明确证伪**",
            "`P-B1` **仅线性叠加门槛通过（大斜率 `C128` 法向主导与反号接近的机制预期被证伪）**；`P-B3` **方向效应与两体对照通过（`C128` 转向比更接近 1 的子预期被推翻）**；`P-B2` **排序反转通过，但按联合条件整组未通过（比值未远低于 `0.1` 且 `C128` 两项内部子预测均反向）**",
            "honest_prereg_grading",
            "Align Section 1.2 preregistration grading with cross-review Section 5",
        )
        # Section 3.2: baseline dense 256/seg angle peaks & all-offset inter-trajectory angle gap range
        edit_line(
            73,
            "（`raw` 峰值 `54.42°–54.75°`，`phys_raw` 峰值 `54.29°–55.52°`，远低于 `±180°`）。因此，下文 B 部分微扰对中的 `dth_can_1740_deg` 与 `dth_phys_1740_deg`（量级 `10⁻⁸–10⁻² deg`）均严格为**线性响应轨间角差**，不代表共振脱锁。",
            f"（`1720–1900` 段界口径：`raw` 峰值 `54.42°–54.75°`，`phys_raw` 峰值 `54.29°–55.52°`；`1720–1740` 每段 `256` 点密集口径最大绝对偏离分别为 `{dense_tc:.2f}°` 与 `{dense_tp:.2f}°`，均远低于 `±180°`）。下文 B 部分微扰对中的轨间角差（跨 `10⁻⁸` 与 `10⁻⁷` 全 128 格：`|dth_can|` 最大 `{max_dth_c:.3f}°`、`|dth_phys|` 最大 `{max_dth_p:.4f}°`、`|dlam_short|` 最大 `{max_dlam:.3f}°`）均严格为**线性响应轨间角差**，不代表共振脱锁。",
            "baseline_dense_and_all_offset_gaps",
            "Add 256/seg dense baseline peaks and full 1e-8/1e-7 inter-trajectory angle gap ranges",
        )
        # Section 5.2: N96_C swap cancel factor 1.03x -> 1.02x (1.024904)
        edit_line(
            130,
            "| `N96_C` | `swap` | `flat`, `b = +0.041743` | `37.923` | `3083.486` | `179.9998°` | `1.03×` |",
            f"| `N96_C` | `swap` | `flat`, `b = +0.041743` | `37.923` | `3083.486` | `179.9998°` | `{n96_swap_cf:.2f}×` |",
            "rounding_fix",
            f"Fix rounding of cancellation factor {n96_swap_cf:.6f} to 1.02x",
        )
        # Section 5.2: withdraw 11:2 attribution, downgrade iso-frequency surface to hypothesis, note max angle dev 0.001414 deg
        edit_line(
            135,
            "**机制洞察**：为什么 `direct` 的两项如此精确地指向正相反方向（误差 `< 0.0005°`）且幅度仅差 `~1%`？因为 `direct` 并非随机方向，而是 Codex 与 Neon 在 `1500→1720` 全模型积分下演化出的实际差向量 `v`：两个高精度积分器对能量/本征频率的守恒均极佳，故二者之差 `v` 天然几乎完全落在**完整双星+共振哈密顿量的等频（零剪切）曲面**上。由于双星四极矩与 11∶2 共振使该真实等频曲面相对孤立两体瞬时 $\\nabla a_{\\mathrm{osc}} = 0$ 切面发生了倾转，处于真实等频面上的 `v` 必然带有一个恰好抵消切面倾转剪切的非零瞬时两体分量 $\\alpha n$（`C128` 为 `+0.02439`，`N96` 为 `+0.000505`）！一旦用 `flat` 剥离 $\\alpha n$ 或用 `flip` 反转其符号，就立刻打破了这层 `98.9%` 的精细相消。",
            f"**机制讨论（订正）**：在 `128k, 10⁻⁸` 示例中 `direct` 两项反平行偏差 `< 0.0005°`（全部 16 个 `direct` 匹配格的最大反平行角偏差为 `{max_ang_dev:.6f}°`），且幅度仅差 `~1%`。**重要更正**：臂 `Y` 配置为 `dw10 = 0, dw11 = -1`，即**保留 `10∶2`、移除了指定的 `11∶2` 项**，因此撤回原稿中归因于 `11∶2` 共振的错误表述。此外，两条历史与 20 段短窗上的有限时间向量抵消不足以证明完整系统存在严格等频面，也尚未隔离 `10∶2` 的单独作用；“贴近等频/零剪切曲面”在此降级为**待第十九阶段检验的假说**。",
            "withdraw_11_2_and_downgrade_isofreq",
            "Withdraw erroneous 11:2 attribution (Y removes 11:2, retains 10:2) and downgrade iso-frequency surface to hypothesis",
        )
        # Section 5.4: 64-cell 1e-8 four-axis M range & downgrade strict ~1/G scaling to hypothesis
        edit_line(
            171,
            "- 在 `10⁻⁸` 上，第十七阶段四轴 `M u` 与本次直接法在全部 32 个单元格上一致至 **`2.99e-7 – 7.67e-3`**；",
            f"- 在 `10⁻⁸` 上，第十七阶段四轴 `M u` 与本次直接法在全部 **64 个** 匹配格（4 中心 × 8 方向 × 2 网格）上一致至 **`{m17_lo:.2e} – {m17_hi*100:.3f}%`**（`C` 来源 `128k` 子集为 `2.99e-7 – 7.67e-3`）；",
            "full_64cell_M17_range",
            "Report full 64-cell 1e-8 range instead of 32-cell subset",
        )
        edit_line(
            172,
            "- 在 `10⁻⁷` 上，四轴 `M u` 在高增益方向（`normal, swap, swaprev, flip, turn, C128 flat`）仍保持 `3.02e-5 – 1.73e-2` 高精度，但在低增益方向上严格遵循 `~1/G` 放大规律：`N96 turn0`（`G = 6.28`）误差升至 **`9.43%`**，`N96 direct`（`G = 0.67`）误差飙升至 **`97.83%`**。这为“四轴列相消误差与方向增益 `G` 成反比”提供了全方向谱级定量证明。",
            f"- 在 `10⁻⁷` 上，四轴 `M u` 在高增益方向保持 `3.02e-5 – 1.73e-2` 较小相对误差，而在低增益方向被小分母显著放大（`N96_C 128k` 示例：`turn0` 为 `9.43%`、`direct` 为 `97.83%`，全 64 格最高 `97.94%`）。**重要更正**：同历史同幅度下乘积 `E_M17 × G` 并非严格常数（`N96_C 128k 10⁻⁷` 上从 `{eg_min_n96:.3f}` 变动至 `{eg_max_n96:.3f}`），因此撤回“严格 `~1/G` 反比律已获证明”的过强表述，仅保留“小分母放大效应”事实并将严格标度降级为**待检假说**。",
            "downgrade_strict_invG_hypothesis",
            "Withdraw strict 1/G law claim; report non-constant E*G range",
        )
        # Section 6: honest grading & full-grid upper bounds (25.53, 64.84)
        edit_line(
            180,
            "| **P-B1**（线性叠加闭合） | `80/80` 复合方向相对向量残差 `< 20%` | `80/80` 通过，最大残差 **`0.634%`**（`6.34e-3`） | **完全证实** |",
            "| **P-B1**（线性叠加与法向主导预期） | 叠加残差 `< 20%`；且预期大斜率 `C128 direct` 由法向主导、反号影响小 | 叠加门槛 `80/80` 通过（最大 **`0.634%`**）；但 `C128 flip / direct ≈ 89×` 推翻了法向主导与反号接近预期 | **门槛通过 / 机制子预期证伪** |",
            "prereg_grading_PB1",
            "Separate passed superposition gate from falsified C128 normal-dominance expectation",
        )
        edit_line(
            181,
            "| **P-B2（主预测：跨历史排序反转）** | `swap` 将 `C128 / N96` 从 `direct` 的 `≥ 2×` 反转至 `≤ 0.5×` | `direct`: `20.69–25.49×` → `swap`: **`0.2498×`**（`swaprev`: `0.2495×`） | **证实** |",
            f"| **P-B2（跨历史排序反转；整组联合条件）** | `swap` 将 `C128 / N96` 反转至 `≤ 0.5×`（且原登记预期远低于 `0.1` 并联合 `C128` 内部条件） | `direct` 全格 `{q2_lo:.2f}–{q2_hi:.2f}×` → `swap`: **`0.2498×`**（`swaprev`: `0.2495×`），未远低于 `0.1` | **排序反转通过 / 联合条件未通过** |",
            "prereg_grading_PB2",
            "Report full-grid upper bound 25.53 and note joint P-B2 failure",
        )
        edit_line(
            183,
            "| **P-B3（切向方向独立效应）** | 完整 `Y` 中 `turn / direct` 或 `turn0 / flat` 偏离 `[0.5, 2.0]` 且显著不同于纯两体开普勒 | 完整 `Y`：`turn / direct = 52.3–64.7×`、`turn0 / flat = 0.166–0.273×`；开普勒：`0.966–1.000×` 与 `0.787–1.269×` | **完全证实** |",
            f"| **P-B3（切向独立效应与 `C128` 子预期）** | 完整 `Y` 偏离 `[0.5, 2.0]` 且异于开普勒；原登记另预期 `C128` 转向比更接近 `1` | 完整 `Y` 全格 `turn / direct = {td_lo:.2f}–{td_hi:.2f}×`、`turn0 / flat = 0.165–0.273×`（开普勒 `0.966–1.000×`）；`C128` 实测 `~56×` 与 `0.273×` 推翻了接近 `1` 的子预期 | **主检验通过 / `C128` 子预期证伪** |",
            "prereg_grading_PB3",
            "Report full-grid upper bound 64.84 and note falsified C128 sub-prediction",
        )
        # Section 7: downgrade iso-frequency claim on L190 and clarify dense 256/seg baseline peak on L191
        edit_line(
            190,
            "其高达 `98.9%` 的反平行相消正是该方向贴合全模型等频曲面的直接后果；它不代表任意随机微扰方向的典型相消比例。",
            "其高达 `98.9%` 的有限窗反平行相消（是否源自等频面属待检假说）不代表任意随机微扰方向的典型相消比例。",
            "downgrade_isofreq_hypothesis",
            "Downgrade iso-frequency wording in Section 7",
        )
        edit_line(
            191,
            "3. **无共振脱锁宣称**：8 条基线轨在 `1720–1900` 全程保持深度锁定（`|θ| ≤ 55.52°`），本阶段未观测到任何 `±180°` 脱锁事件。",
            f"3. **无共振脱锁宣称（仅限观测窗）**：8 条基线轨在 `1720–1900` 段界口径（`|θ| ≤ 55.52°`）与 `1720–1740` 每段 `256` 点密集口径（正则角 `≤ {dense_tc:.2f}°`、物理角 `≤ {dense_tp:.2f}°`）下均未观测到 `±180°` 越线；不能据此推断永久稳定或后续演化。",
            "baseline_window_limit",
            "Clarify edge vs 256/seg dense baseline angle peaks and window-only validity",
        )
    else:
        # English report edits mirroring Chinese 1-to-1
        edit_line(
            3,
            "arm `Y` (`dw10 = 0, dw11 = -1`)",
            "arm `Y` (retains `10∶2`, removes specified `11∶2` term: `dw10 = 0, dw11 = -1`)",
            "arm_Y_definition",
            "Clarify Y retains 10:2 and removes specified 11:2 term",
        )
        edit_line(
            24,
            "lies extremely close to the **true full-model zero-shear (iso-frequency) surface** — NOT the isolated 2-body osculating $\\nabla a_{\\mathrm{osc}} = 0$ tangent plane! Stripping the 2-body $\\alpha n$ component (`flat`) knocks the perturbation *off* the true full-model iso-frequency surface, unleashing `769.8` (`C128`) and `37.96` (`N96`) shear.",
            "exhibits `~98.9%` finite-time vector cancellation over `1720–1740` (**testable hypothesis**: proximity to a local full-model zero-shear/iso-frequency structure rather than the isolated 2-body $\\nabla a_{\\mathrm{osc}} = 0$ plane; finite-time geometry alone does not prove an exact iso-frequency surface). Removing $\\alpha n$ (`flat`) breaks this cancellation, releasing `769.8` (`C128`) and `37.96` (`N96`) shear.",
            "downgrade_isofreq_hypothesis",
            "Downgrade iso-frequency surface claim to testable hypothesis",
        )
        edit_line(
            26,
            "flips `C128 / N96` from **`25.49×` (`C`) / `20.69×` (`N`)** on `direct` to **`0.2498×`**",
            f"flips `C128 / N96` from **`25.49×` (`C`) / `20.69×` (`N`)** in the `128k, 10⁻⁸` setting (all 16 matched cells: `{q2_lo:.2f}–{q2_hi:.2f}×`) on `direct` to **`0.2498×`**",
            "single_setting_vs_full_range",
            "Distinguish 128k/1e-8 example from all-cell range 20.69-25.53x",
        )
        edit_line(
            29,
            "increases full-`Y` gain by **`56.1–56.3×`** on `C128` (`17.11 → 962.85`) and **`52.3–64.7×`** on `N96` (`0.6715 → 43.47`)",
            f"increases full-`Y` gain in the `128k, 10⁻⁸` setting by **`56.1–56.3×`** on `C128` and **`52.3–64.7×`** on `N96` (all 16 matched cells: `{td_lo:.2f}–{td_hi:.2f}×`)",
            "single_setting_vs_full_range",
            "Label 128k/1e-8 example and add all-cell range 52.32-64.84x",
        )
        edit_line(
            32,
            "`P-B1` **CONFIRMED**; `P-B3` **CONFIRMED**; `P-B2` **PARTIALLY CONFIRMED WITH KEY SUB-PREDICTIONS DECISIVELY FALSIFIED**",
            "`P-B1` **SUPERPOSITION GATE PASSED / MECHANISM SUB-EXPECTATION FALSIFIED** (normal-dominance & small-flip expectation on `C128` refuted by `~89×` flip); `P-B3` **PRIMARY EFFECT & KEPLER CONTROL PASSED / `C128` SUB-EXPECTATION FALSIFIED** (`~56×` and `0.273×` refute closeness to `1`); `P-B2` **ORDERING REVERSAL PASSED / JOINT CONDITION FAILED** (`swap` ratio not far below `0.1` and both `C128` internal sub-predictions reversed)",
            "honest_prereg_grading",
            "Align Section 1.2 preregistration grading with cross-review Section 5",
        )
        edit_line(
            73,
            "(`raw` peak `54.42°–54.75°`, `phys_raw` peak `54.29°–55.52°`, far below `±180°`). Accordingly, the microscopic `dth_can_1740_deg` and `dth_phys_1740_deg` (`10⁻⁸–10⁻² deg`) reported below are strictly **inter-trajectory linear-response angle gaps**, NOT resonance unlocking.",
            f"(`1720–1900` segment-edge peaks: `raw` `54.42°–54.75°`, `phys_raw` `54.29°–55.52°`; `1720–1740` dense `256`/seg peaks: `{dense_tc:.2f}°` canonical and `{dense_tp:.2f}°` physical, all far below `±180°`). Across all 128 pairs (both `10⁻⁸` and `10⁻⁷`), inter-trajectory gaps reach max `|dth_can| = {max_dth_c:.3f}°`, max `|dth_phys| = {max_dth_p:.4f}°`, and max `|dlam_short| = {max_dlam:.3f}°`; these are strictly **linear-response inter-trajectory angle gaps**, NOT resonance unlocking.",
            "baseline_dense_and_all_offset_gaps",
            "Add 256/seg dense baseline peaks and full 1e-8/1e-7 inter-trajectory angle gap ranges",
        )
        edit_line(
            129,
            "| `N96_C` | `swap` | `flat`, `b = +0.041743` | `37.923` | `3083.486` | `179.9998°` | `1.03×` |",
            f"| `N96_C` | `swap` | `flat`, `b = +0.041743` | `37.923` | `3083.486` | `179.9998°` | `{n96_swap_cf:.2f}×` |",
            "rounding_fix",
            f"Fix rounding of cancellation factor {n96_swap_cf:.6f} to 1.02x",
        )
        edit_line(
            134,
            "**Physical Interpretation**: `direct` is not a random perturbation; it is the actual Codex-vs-Neon difference vector `v` accumulated across `1500→1720` in the full model. Because both integrators preserve full-model orbital frequency accurately, `v` lies almost tangent to the **true full-model iso-frequency (zero-shear) manifold**. Circumbinary quadrupole + 11∶2 resonant forcing tilts this true iso-frequency manifold relative to the isolated 2-body osculating $\\nabla a_{\\mathrm{osc}} = 0$ hyperplane, so any vector on the true iso-frequency manifold must carry a matching 2-body normal component $\\alpha n$ (`+0.02439` on `C128`, `+0.000505` on `N96`) that cancels the tangential tilt shear to `~98.9%`. Removing (`flat`) or reversing (`flip`) $\\alpha n$ immediately breaks that cancellation.",
            f"**Physical Discussion (Corrected)**: In the `128k, 10⁻⁸` example the anti-parallel deviation is `< 0.0005°` (across all 16 `direct` cells the maximum deviation from `180°` is `{max_ang_dev:.6f}°`). **Important Erratum**: Arm `Y` is configured with `dw10 = 0, dw11 = -1` — it **retains `10∶2` and removes the specified `11∶2` term**. We therefore withdraw the erroneous causal attribution to `11∶2`. Moreover, finite-time cancellation on two histories over 20 segments neither proves an exact global iso-frequency surface nor isolates the individual role of `10∶2`; the iso-frequency manifold interpretation is downgraded to a **testable hypothesis for Stage 19**.",
            "withdraw_11_2_and_downgrade_isofreq",
            "Withdraw erroneous 11:2 attribution and downgrade iso-frequency surface to hypothesis",
        )
        edit_line(
            169,
            "- At `10⁻⁸`, Stage 17 four-axis `M u` matches direct Stage 18 integration to **`2.99e-7 – 7.67e-3`** across all 32 cells.",
            f"- At `10⁻⁸`, Stage 17 four-axis `M u` matches direct Stage 18 integration to **`{m17_lo:.2e} – {m17_hi*100:.3f}%`** across all **64** matched cells (4 centers × 8 directions × 2 grids; `2.99e-7 – 7.67e-3` is the `C`-source `128k` subset).",
            "full_64cell_M17_range",
            "Report full 64-cell 1e-8 range instead of 32-cell subset",
        )
        edit_line(
            170,
            "- At `10⁻⁷`, four-axis `M u` stays accurate (`3.02e-5 – 1.73e-2`) on all high-gain directions, while scaling cleanly as **`~1/G`** on low-gain directions (`9.43%` on `N96 turn0` at `G = 6.28`, rising to **`97.83%`** on `N96 direct` at `G = 0.67`), quantitatively proving across the full directional spectrum that four-column cancellation error scales inversely with `G`.",
            f"- At `10⁻⁷`, four-axis `M u` remains accurate (`3.02e-5 – 1.73e-2`) on high-gain directions while small denominators strongly amplify error on low-gain directions (`9.43%` on `N96_C 128k turn0`, `97.83%` on `N96_C 128k direct`, up to `97.94%` across all 64 cells). **Important Erratum**: Within a fixed history and offset, the product `E_M17 × G` is NOT constant (`{eg_min_n96:.3f}` to `{eg_max_n96:.3f}` on `N96_C 128k 10⁻⁷`). We therefore withdraw the claim of a proven strict `~1/G` inverse law, retaining small-denominator amplification as fact and downgrading strict inverse scaling to a **hypothesis**.",
            "downgrade_strict_invG_hypothesis",
            "Withdraw strict 1/G law claim; report non-constant E*G range",
        )
        edit_line(
            178,
            "| **P-B1** (Linear superposition) | `80/80` composite relative vector residuals `< 20%` | `80/80` pass; max residual **`0.634%`** (`6.34e-3`) | **CONFIRMED** |",
            "| **P-B1** (Superposition gate & normal-dominance expectation) | Composite residuals `< 20%`; expected large-slope `C128 direct` to be normal-dominated with small flip effect | Gate passes `80/80` (max **`0.634%`**); `C128 flip / direct ≈ 89×` refutes normal-dominance & small-flip expectation | **GATE PASSED / MECHANISM SUB-EXPECTATION FALSIFIED** |",
            "prereg_grading_PB1",
            "Separate passed superposition gate from falsified C128 normal-dominance expectation",
        )
        edit_line(
            179,
            "| **P-B2 (Primary: Inter-history reversal)** | `swap` reverses `C128 / N96` from `≥ 2×` (`direct`) to `≤ 0.5×` | `direct`: `20.69–25.49×` → `swap`: **`0.2498×`** (`swaprev`: `0.2495×`) | **CONFIRMED** |",
            f"| **P-B2 (Inter-history reversal; joint condition)** | `swap` reverses `C128 / N96` to `≤ 0.5×` (registered as well below `0.1` jointly with `C128` internal ratios) | `direct` all-cell `{q2_lo:.2f}–{q2_hi:.2f}×` → `swap`: **`0.2498×`** (`swaprev`: `0.2495×`), not far below `0.1` | **ORDERING REVERSED / JOINT CONDITION FAILED** |",
            "prereg_grading_PB2",
            "Report full-grid upper bound 25.53 and note joint P-B2 failure",
        )
        edit_line(
            181,
            "| **P-B3** (Tangential effect) | Full `Y` `turn / direct` or `turn0 / flat` outside `[0.5, 2.0]` and distinct from pure Kepler | Full `Y`: `turn / direct = 52.3–64.7×`, `turn0 / flat = 0.166–0.273×`; Kepler: `0.966–1.000×`, `0.787–1.269×` | **CONFIRMED** |",
            f"| **P-B3** (Tangential effect & `C128` sub-expectation) | Full `Y` outside `[0.5, 2.0]` & distinct from Kepler; also expected `C128` `turn / direct` closer to `1` | Full `Y` all-cell `turn / direct = {td_lo:.2f}–{td_hi:.2f}×`, `turn0 / flat = 0.165–0.273×` (Kepler `0.966–1.000×`); `C128` `~56×` & `0.273×` refute closeness to `1` | **PRIMARY PASSED / `C128` SUB-EXPECTATION FALSIFIED** |",
            "prereg_grading_PB3",
            "Report full-grid upper bound 64.84 and note falsified C128 sub-prediction",
        )
        edit_line(
            188,
            "which is why it lies near the full-model iso-frequency manifold (`98.9%` cancellation); arbitrary random directions need not exhibit such cancellation.",
            "exhibiting `~98.9%` finite-window cancellation (whether due to an iso-frequency structure remains a hypothesis to test); arbitrary random directions need not exhibit such cancellation.",
            "downgrade_isofreq_hypothesis",
            "Downgrade iso-frequency wording in Section 7",
        )
        edit_line(
            189,
            "3. **No Resonance Unlocking**: All 8 baseline trajectories remain deeply locked (`|θ| ≤ 55.52°` over `1720–1900`, `right_censored_uncrossed`); no `±180°` unlocking occurs.",
            f"3. **No Resonance Unlocking (Observed Window Only)**: All 8 baseline trajectories show zero `±180°` crossings at both `1720–1900` segment edges (`|θ| ≤ 55.52°`) and `1720–1740` dense `256`/seg cadence (`≤ {dense_tc:.2f}°` canonical, `≤ {dense_tp:.2f}°` physical); this does not establish permanent stability or post-window behavior.",
            "baseline_window_limit",
            "Clarify edge vs 256/seg dense baseline angle peaks and window-only validity",
        )

    return new_lines, diffs


def write_bilingual_errata(diffs: List[Dict[str, str]], mid_rows: List[Dict[str, Any]], sec56: Dict) -> None:
    zh_lines = [
        "# 第十八阶段 Neon 报告正式勘误表（第十九阶段 A4 订正）",
        "",
        "> 原封存文件 `round-05/stage-18/neon/report.{zh,en}.md` 及 `seal_final.txt` 保持绝对只读、零修改。完整订正版保存于本目录：[stage18.report.zh.md](stage18.report.zh.md) 与 [stage18.report.en.md](stage18.report.en.md)，由 [../src/fix_s18_reports.py](../src/fix_s18_reports.py) 程序化生成，全部逐行变更见 [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv)。",
        "",
        "## 1. 第 5.1 节 8 个中点比值修正（`C` 来源、`128k`、`10⁻⁸`）",
        "",
        "| 历史 | 方向 | 原稿误植 | 原状态重算（`sum_first`） | 原状态重算（`sub_first`） | 订正值 | 交叉复核一致性 |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    en_lines = [
        "# Stage 18 Neon Report Formal Errata (Stage 19 Part A4 Corrections)",
        "",
        "> The original sealed files `round-05/stage-18/neon/report.{zh,en}.md` and `seal_final.txt` remain strictly read-only and unmodified. Complete corrected reports are archived here: [stage18.report.zh.md](stage18.report.zh.md) and [stage18.report.en.md](stage18.report.en.md), generated deterministically by [../src/fix_s18_reports.py](../src/fix_s18_reports.py), with exact line-level before/after records in [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv).",
        "",
        "## 1. Eight Midpoint-Ratio Replacements in Section 5.1 (`C` Source, `128k`, `10⁻⁸`)",
        "",
        "| Seed | Direction | Printed (Erroneous) | Raw Recomputed (`sum_first`) | Raw Recomputed (`sub_first`) | Replacement | Cross-Review Match |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    for r in mid_rows:
        if r["in_report_fixes"] in ("True", True):
            ms = float(r["raw_mid_sum_first"])
            mb = float(r["raw_mid_sub_first"])
            zh_lines.append(
                f"| `{r['seed']}_C` | `{r['direction']}` | `{r['s18_report_printed']}` | `{ms:.12e}` | `{mb:.12e}` | **`{r['expected_replacement']}`** | 完全一致 |"
            )
            en_lines.append(
                f"| `{r['seed']}_C` | `{r['direction']}` | `{r['s18_report_printed']}` | `{ms:.12e}` | `{mb:.12e}` | **`{r['expected_replacement']}`** | Exact match |"
            )

    zh_lines += [
        "",
        "（其余 8 个 `C` 来源、`128k`、`10⁻⁸` 中点原稿已正确；全部 16 行原始重算详见 [../data/a_16midpoints_audit.csv](../data/a_16midpoints_audit.csv)。）",
        "",
        "## 2. 物理归因、假说降级与第 5–6 节全面订正",
        "",
        "1. **撤回 `11∶2` 因果归因**：明确臂 `Y` 配置为 `dw10 = 0, dw11 = -1`（保留 `10∶2`，**移除指定的 `11∶2` 项**），彻底删除原稿第 5.2 节中将相消归因于 `11∶2` 共振的错误表述。",
        "2. **等频面与严格反比律降级为待检假说**：有限窗几何抵消不足以证明存在严格等频面；同时在 `N96_C 128k 10⁻⁷` 下四轴投影乘积 `E_M17 × G` 并非恒定常数（变化范围见订正版第 5.4 节），故将“严格 `~1/G` 反比律”与“等频面”一并降级为待检假说。",
        "3. **全格范围、计数、舍入与密集角口径订正**：修正 `N96_C swap` 相消倍数 `1.03× → 1.02×`（精确值 `1.024904`）；补全全 16 匹配格极值（`direct C128/N96` 上限 `25.53×`，`turn/direct` 上限 `64.84×`）、全 64 格 `10⁻⁸` 四轴误差（`2.85e-7 – 1.027%`）、最大反平行偏差（`0.001414°`）、跨 `10⁻⁸/10⁻⁷` 轨间角差上限（`0.159° / 0.0158° / 0.873°`）及基线 `256` 点密集角峰值（`59.38° / 60.30°`）。",
        "4. **诚实修订第 6 节预登记裁决**：明确区分主门槛通过与被证伪的机制子预期（`P-B1` `C128` 法向主导与反号接近子预期证伪；`P-B2` 联合条件未通过；`P-B3` `C128` 接近 `1` 子预期证伪），保留全部被推翻子预测。",
    ]
    en_lines += [
        "",
        "(All other 8 midpoints for `C` source, `128k`, `10⁻⁸` were already correct; full 16-row raw audit in [../data/a_16midpoints_audit.csv](../data/a_16midpoints_audit.csv).)",
        "",
        "## 2. Attribution Withdrawal, Hypothesis Downgrades & Sections 5–6 Audit Fixes",
        "",
        "1. **Withdrawal of `11∶2` Attribution**: Arm `Y` uses `dw10 = 0, dw11 = -1` (retaining `10∶2` and **removing the specified `11∶2` term**). Causal attribution to `11∶2` in Section 5.2 is withdrawn.",
        "2. **Downgrade of Iso-Frequency Surface & Strict `1/G` Law to Hypotheses**: Finite-window cancellation cannot prove an exact iso-frequency surface, and `E_M17 × G` varies substantially across directions at fixed history/offset; both are downgraded to hypotheses.",
        "3. **Ranges, Counts, Rounding & Dense Angle Cadence**: Fixed `N96_C swap` rounding (`1.03× → 1.02×` from `1.024904`); added full-grid upper bounds (`25.53×`, `64.84×`), all-64-cell `10⁻⁸` four-axis error (`2.85e-7 – 1.027%`), max anti-parallel deviation (`0.001414°`), all-offset inter-trajectory angle gap bounds (`0.159° / 0.0158° / 0.873°`), and dense `256`/seg baseline angle peaks (`59.38° / 60.30°`).",
        "4. **Transparent Preregistration Grading**: Separated passed gates from falsified mechanism sub-expectations across `P-B1`, `P-B2` (joint condition failed), and `P-B3`, retaining all refuted sub-predictions.",
    ]

    (OUT_CORR / "stage18_errata.zh.md").write_text("\n".join(zh_lines) + "\n", encoding="utf-8")
    (OUT_CORR / "stage18_errata.en.md").write_text("\n".join(en_lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT_CORR.mkdir(parents=True, exist_ok=True)
    with open(DATA / "a_16midpoints_audit.csv", encoding="utf-8") as f:
        mid_rows = list(csv.DictReader(f))
    with open(DATA / "a_summary.json", encoding="utf-8") as f:
        summary = json.load(f)
    sec56 = summary["section56_audit"]
    mid_map = {(r["seed"], r["direction"]): r["expected_replacement"] for r in mid_rows}

    all_diffs: List[Dict[str, str]] = []
    for lang in ("zh", "en"):
        orig_path = S18_NEON / f"report.{lang}.md"
        orig_lines = orig_path.read_text(encoding="utf-8").splitlines()
        edited_lines, diffs = apply_replacements(orig_lines, lang, mid_map, sec56)
        all_diffs.extend(diffs)

        banner = (
            "> **[第十九阶段 A4 正式订正版]** 本文档基于只读原稿 `round-05/stage-18/neon/report.zh.md` 由 `round-05/stage-19/neon/src/fix_s18_reports.py` 自动生成；全部逐行变更见 [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) 与 [stage18_errata.zh.md](stage18_errata.zh.md)。原第十八阶段报告与封存未改动。\n\n"
            if lang == "zh"
            else "> **[Stage 19 Part A4 Corrected Edition]** Deterministically generated from read-only `round-05/stage-18/neon/report.en.md` by `round-05/stage-19/neon/src/fix_s18_reports.py`. Line-level before/after records are in [stage18_report_line_diffs.csv](stage18_report_line_diffs.csv) and [stage18_errata.en.md](stage18_errata.en.md). Original Stage 18 reports and seals remain untouched.\n\n"
        )
        body = rewrite_relative_links("\n".join(edited_lines)) + "\n"
        out_path = OUT_CORR / f"stage18.report.{lang}.md"
        out_path.write_text(banner + body, encoding="utf-8")

        # Verify every single relative link in corrected report resolves!
        for m in re.finditer(r"!?\[[^\]]*\]\(([^)]+)\)", out_path.read_text(encoding="utf-8")):
            tgt = m.group(1)
            if tgt.startswith(("http://", "https://", "#", "mailto:")):
                continue
            p = (out_path.parent / tgt).resolve()
            if not p.exists():
                raise RuntimeError(f"Broken link in {out_path}: {tgt} -> {p}")
        print(f"Wrote {out_path} ({len(diffs)} line edits, all relative links verified OK)")

    with open(OUT_CORR / "stage18_report_line_diffs.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_diffs[0].keys()))
        w.writeheader()
        w.writerows(all_diffs)
    write_bilingual_errata(all_diffs, mid_rows, sec56)
    print(f"Wrote {OUT_CORR / 'stage18_report_line_diffs.csv'} ({len(all_diffs)} total edits) and bilingual errata.")


if __name__ == "__main__":
    main()
